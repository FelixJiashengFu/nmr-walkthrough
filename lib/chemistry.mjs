// ---------- chemistry consistency & graph-theoretic NMR proof checker ----------
// Real numbers can still be stitched into a wrong picture. These checks compare
// the parts with each other: formula vs drawn structure, valence, 2D vs 1D
// projections, molecular graph shortest-path bond distances (HSQC/COSY/HMBC),
// DEPT multiplicity vs graph H count, Weisfeiler-Lehman (1-WL) symmetry orbits,
// potential stereocenters / diastereotopic CH2 flags, and optional HRMS/IR checks.
import { detectSolventImpurities, hrmsExactMass } from './algorithms.mjs';

const VAL = {
  C: [4],
  N: [3],
  O: [2],
  S: [2, 4, 6],
  P: [3, 5],
  F: [1],
  Cl: [1],
  Br: [1],
  I: [1],
  B: [3],
  Si: [4],
  H: [1],
};
const SUBSCRIPT_DIGITS = '₀₁₂₃₄₅₆₇₈₉';
const SUB_LATEX_RE = /_\{(\d+)\}/g;
const SUB_UNI_RE = /[₀-₉]/g;
const FORMULA_VALID_RE = /^([A-Z][a-z]?\d*)+$/;
const FORMULA_PART_RE = /([A-Z][a-z]?)(\d*)/g;
const NON_ALNUM_RE = /[^A-Za-z0-9]/g;
const SOLVENT_RE = /CDCl|DMSO|CD3OD|C6D6|acetone|solvent|溶剂/i;
const COMPOSITE_CARBON_RE = /[\/,，、]/;
const CARBON_LABEL_RE = /^C-?([A-Za-z0-9']+)(?:\s*\(|$)/;
const DQ_2D_RE = /^(INADEQUATE|DOSY)$/i;

const clean = s => {
  const str = String(s ?? '');
  if (!str) return '';
  return str
    .replace(SUB_LATEX_RE, '$1')
    .replace(SUB_UNI_RE, c => SUBSCRIPT_DIGITS.indexOf(c));
};

export function parseFormula(f) {
  const t = clean(f).replace(/\s/g, '');
  if (!t || !FORMULA_VALID_RE.test(t)) return null;
  const out = {};
  FORMULA_PART_RE.lastIndex = 0;
  let m;
  while ((m = FORMULA_PART_RE.exec(t)) !== null) {
    const el = m[1];
    out[el] = (out[el] || 0) + (m[2] ? +m[2] : 1);
  }
  return out;
}

export function computeDBE(formula) {
  const f = typeof formula === 'string' ? parseFormula(formula) : formula;
  if (!f) return null;
  const halogens = (f.F || 0) + (f.Cl || 0) + (f.Br || 0) + (f.I || 0);
  return (f.C || 0) - ((f.H || 0) + halogens) / 2 + (f.N || 0) / 2 + 1;
}

function parseLabelParts(label) {
  const alnum = label.replace(NON_ALNUM_RE, '');
  FORMULA_PART_RE.lastIndex = 0;
  const parts = [];
  let matchedLen = 0;
  let valid = true;
  let m;
  while ((m = FORMULA_PART_RE.exec(label)) !== null) {
    const el = m[1];
    const cntStr = m[2];
    if (!VAL[el]) valid = false;
    matchedLen += m[0].length;
    parts.push([el, cntStr ? +cntStr : 1, cntStr]);
  }
  if (!parts.length || matchedLen !== alnum.length || !valid) return null;
  return parts;
}

// Parse an atom entry into its heavy element, explicit/implicit H count, and bond order sum.
export function inspectMoleculeGraph(mol) {
  if (!mol || !Array.isArray(mol.atoms) || !mol.atoms.length) return null;
  const atoms = mol.atoms;
  const n = atoms.length;

  const idToIdx = new Map();
  const atomIds = new Array(n);
  const adj = new Map();
  const bondOrder = new Map();
  const adjTo = new Array(n);
  const adjOrd = new Array(n);
  const adjArom = new Array(n);
  const bondOrdSum = new Float64Array(n);

  for (let i = 0; i < n; i++) {
    const id = atoms[i].id;
    idToIdx.set(id, i);
    atomIds[i] = id;
    adj.set(id, []);
    bondOrder.set(id, 0);
    adjTo[i] = [];
    adjOrd[i] = [];
    adjArom[i] = [];
  }

  const bonds = mol.bonds || [];
  for (let i = 0; i < bonds.length; i++) {
    const b = bonds[i];
    const u = idToIdx.get(b.a);
    const v = idToIdx.get(b.b);
    if (u === undefined || v === undefined) continue;
    const ord = b.order || 1;
    const stereo = b.stereo || null;
    const isArom = stereo === 'aromatic' ? 1 : 0;
    adj.get(b.a).push({ to: b.b, order: ord, stereo });
    adj.get(b.b).push({ to: b.a, order: ord, stereo });
    adjTo[u].push(v);
    adjOrd[u].push(ord);
    adjArom[u].push(isArom);
    adjTo[v].push(u);
    adjOrd[v].push(ord);
    adjArom[v].push(isArom);
    bondOrdSum[u] += ord;
    bondOrdSum[v] += ord;
  }
  for (let i = 0; i < n; i++) bondOrder.set(atomIds[i], bondOrdSum[i]);

  const info = new Map();
  const infoArr = new Array(n);
  for (let i = 0; i < n; i++) {
    const a = atoms[i];
    const id = atomIds[i];
    const label = clean(a.label);
    const ord = bondOrdSum[i];
    let rec;
    if (!label) {
      const el = a.el || 'C';
      const v = VAL[el]?.[0] ?? null;
      const h = v !== null ? Math.max(0, v - ord) : null;
      rec = { id, el, h, order: ord, singleCenter: true, atom: a };
    } else {
      const parts = parseLabelParts(label);
      if (!parts) {
        rec = { id, el: a.el || null, h: null, order: ord, singleCenter: false, atom: a };
      } else {
        let heavyCount = 0;
        let heavyEl = null;
        let heavyMult = 0;
        let hSum = 0;
        for (let k = 0; k < parts.length; k++) {
          const [el, cnt] = parts[k];
          if (el === 'H') hSum += cnt;
          else {
            heavyCount++;
            if (heavyCount === 1) {
              heavyEl = el;
              heavyMult = cnt;
            }
          }
        }
        if (heavyCount === 1 && heavyMult === 1) {
          rec = { id, el: heavyEl, h: hSum, order: ord, singleCenter: true, atom: a };
        } else if (heavyCount === 0) {
          rec = { id, el: 'H', h: Math.max(0, hSum - 1), order: ord, singleCenter: true, atom: a };
        } else {
          // Multi-heavy-atom group label (e.g. "CHO", "COOH", "OCH3")
          rec = {
            id,
            el: heavyEl,
            h: hSum,
            order: ord,
            singleCenter: false,
            groupLabel: label,
            atom: a,
          };
        }
      }
    }
    info.set(id, rec);
    infoArr[i] = rec;
  }

  // All-pairs shortest path via integer-indexed BFS with reusable Int32Array queue + stamp array.
  const dist = new Map();
  const distMat = new Int32Array(n * n).fill(-1);
  const queue = new Int32Array(n);
  const seen = new Int32Array(n);
  const compVisited = new Uint8Array(n);
  let components = 0;

  for (let s = 0; s < n; s++) {
    const stamp = s + 1;
    const base = s * n;
    seen[s] = stamp;
    distMat[base + s] = 0;
    let head = 0;
    let tail = 0;
    queue[tail++] = s;

    while (head < tail) {
      const u = queue[head++];
      const du1 = distMat[base + u] + 1;
      const nbrs = adjTo[u];
      for (let k = 0; k < nbrs.length; k++) {
        const v = nbrs[k];
        if (seen[v] !== stamp) {
          seen[v] = stamp;
          distMat[base + v] = du1;
          queue[tail++] = v;
        }
      }
    }

    if (!compVisited[s]) {
      components++;
      for (let k = 0; k < tail; k++) compVisited[queue[k]] = 1;
    }

    const rowMap = new Map();
    for (let k = 0; k < tail; k++) {
      const v = queue[k];
      rowMap.set(atomIds[v], distMat[base + v]);
    }
    dist.set(atomIds[s], rowMap);
  }

  // Detect Kekule aromatic 6-rings (alternating single/double bonds) on integer indices
  // so resonance-equivalent ring bonds get canonical order 1.5 during 1-WL refinement.
  const path6 = new Int32Array(6);
  const inPath = new Uint8Array(n);

  const markEdgeArom = (u, v) => {
    const nu = adjTo[u];
    for (let k = 0; k < nu.length; k++) {
      if (nu[k] === v) adjArom[u][k] = 1;
    }
    const nv = adjTo[v];
    for (let k = 0; k < nv.length; k++) {
      if (nv[k] === u) adjArom[v][k] = 1;
    }
  };

  // Iterative 2-core pruning so acyclic branches skip Kekule DFS completely.
  const coreDeg = new Int32Array(n);
  let qTail = 0;
  for (let i = 0; i < n; i++) {
    coreDeg[i] = adjTo[i].length;
    if (coreDeg[i] < 2) queue[qTail++] = i;
  }
  let qHead = 0;
  while (qHead < qTail) {
    const u = queue[qHead++];
    const nbrs = adjTo[u];
    for (let k = 0; k < nbrs.length; k++) {
      const v = nbrs[k];
      if (--coreDeg[v] === 1) queue[qTail++] = v;
    }
  }

  function dfsKekule6(startIdx, u, depth, prevOrd, firstOrd) {
    const nbrs = adjTo[u];
    const ords = adjOrd[u];
    if (depth === 5) {
      for (let k = 0; k < nbrs.length; k++) {
        if (nbrs[k] === startIdx) {
          const lastOrd = ords[k];
          if ((lastOrd === 1 || lastOrd === 2) && lastOrd !== prevOrd && lastOrd !== firstOrd) {
            for (let p = 0; p < 6; p++) markEdgeArom(path6[p], path6[(p + 1) % 6]);
          }
          return;
        }
      }
      return;
    }
    for (let k = 0; k < nbrs.length; k++) {
      const v = nbrs[k];
      if (v <= startIdx || inPath[v] || coreDeg[v] < 2) continue;
      const ord = ords[k];
      if (ord !== 1 && ord !== 2) continue;
      if (depth > 0 && ord === prevOrd) continue;
      path6[depth + 1] = v;
      inPath[v] = 1;
      dfsKekule6(startIdx, v, depth + 1, ord, depth === 0 ? ord : firstOrd);
      inPath[v] = 0;
    }
  }

  for (let s = 0; s < n; s++) {
    if (coreDeg[s] < 2) continue;
    path6[0] = s;
    inPath[s] = 1;
    dfsKekule6(s, s, 0, 0, 0);
    inPath[s] = 0;
  }

  // Weisfeiler-Lehman (1-WL) canonical color refinement using Int32Array + early convergence.
  let colors = new Int32Array(n);
  let nextColors = new Int32Array(n);
  const initPalette = new Map();
  let numColors = 0;
  for (let i = 0; i < n; i++) {
    const inf = infoArr[i];
    const sig = `${inf.el || '?'}|${inf.groupLabel || ''}|H${inf.h ?? '?'}|D${adjTo[i].length}|O${inf.order}`;
    let c = initPalette.get(sig);
    if (c === undefined) {
      c = numColors++;
      initPalette.set(sig, c);
    }
    colors[i] = c;
  }

  const rounds = Math.min(8, Math.max(4, n));
  const nbrCodeBuf = [];
  for (let r = 0; r < rounds; r++) {
    if (numColors === n) break;
    const palette = new Map();
    let nextNumColors = 0;
    for (let i = 0; i < n; i++) {
      const nbrs = adjTo[i];
      const ords = adjOrd[i];
      const aroms = adjArom[i];
      const deg = nbrs.length;
      let sig;
      if (deg === 0) {
        sig = String(colors[i]);
      } else {
        nbrCodeBuf.length = deg;
        for (let k = 0; k < deg; k++) {
          const ord = aroms[k] ? 1.5 : ords[k];
          const bCode = ord === 1 ? 1 : ord === 1.5 ? 2 : ord === 2 ? 3 : ord === 3 ? 4 : 5 + ord;
          nbrCodeBuf[k] = bCode * 65536 + colors[nbrs[k]];
        }
        // Fast insertion sort for small degrees (almost always <= 4)
        for (let a = 1; a < deg; a++) {
          const key = nbrCodeBuf[a];
          let b = a - 1;
          while (b >= 0 && nbrCodeBuf[b] > key) {
            nbrCodeBuf[b + 1] = nbrCodeBuf[b];
            b--;
          }
          nbrCodeBuf[b + 1] = key;
        }
        if (deg === 1) sig = `${colors[i]}:${nbrCodeBuf[0]}`;
        else if (deg === 2) sig = `${colors[i]}:${nbrCodeBuf[0]},${nbrCodeBuf[1]}`;
        else if (deg === 3) sig = `${colors[i]}:${nbrCodeBuf[0]},${nbrCodeBuf[1]},${nbrCodeBuf[2]}`;
        else sig = `${colors[i]}:${nbrCodeBuf.join(',')}`;
      }
      let c = palette.get(sig);
      if (c === undefined) {
        c = nextNumColors++;
        palette.set(sig, c);
      }
      nextColors[i] = c;
    }
    const tmp = colors;
    colors = nextColors;
    nextColors = tmp;
    if (nextNumColors === numColors) break;
    numColors = nextNumColors;
  }

  const orbitsByColor = new Array(numColors);
  const orbits = [];
  for (let i = 0; i < n; i++) {
    const col = colors[i];
    let grp = orbitsByColor[col];
    if (!grp) {
      grp = [];
      orbitsByColor[col] = grp;
      orbits.push(grp);
    }
    grp.push(atomIds[i]);
  }
  const carbonOrbits = [];
  for (let i = 0; i < orbits.length; i++) {
    const first = info.get(orbits[i][0]);
    if (first?.el === 'C' && first?.singleCenter) carbonOrbits.push(orbits[i]);
  }

  // Detect potential stereocenters (sp3 C with 4 distinct substituents in 1-WL color space).
  const stereocenters = [];
  const stereocenterIdxs = [];
  const diastereotopicCH2 = [];
  for (let i = 0; i < n; i++) {
    const inf = infoArr[i];
    if (!inf.singleCenter || inf.el !== 'C') continue;
    const nbrs = adjTo[i];
    const ords = adjOrd[i];
    const deg = nbrs.length;
    const hCnt = inf.h || 0;
    if (deg + hCnt !== 4) continue;
    let allSingle = true;
    for (let k = 0; k < deg; k++) {
      if (ords[k] !== 1) {
        allSingle = false;
        break;
      }
    }
    if (!allSingle) continue;
    // At most 1 H can be present if all 4 substituents are distinct.
    if (hCnt > 1) continue;
    const s0 = deg > 0 ? colors[nbrs[0]] : -1;
    const s1 = deg > 1 ? colors[nbrs[1]] : -1;
    const s2 = deg > 2 ? colors[nbrs[2]] : -1;
    const s3 = deg > 3 ? colors[nbrs[3]] : -1;
    if (s0 !== s1 && s0 !== s2 && s0 !== s3 && s1 !== s2 && s1 !== s3 && s2 !== s3) {
      stereocenters.push(atomIds[i]);
      stereocenterIdxs.push(i);
    }
  }
  if (stereocenterIdxs.length) {
    for (let i = 0; i < n; i++) {
      const inf = infoArr[i];
      if (!inf.singleCenter || inf.el !== 'C' || inf.h !== 2) continue;
      // Any CH2 in a chiral molecule (especially within 3 bonds of a stereocenter) is diastereotopic.
      const base = i * n;
      let near = false;
      for (let k = 0; k < stereocenterIdxs.length; k++) {
        const d = distMat[base + stereocenterIdxs[k]];
        if (d >= 0 && d <= 3) {
          near = true;
          break;
        }
      }
      if (near) diastereotopicCH2.push(atomIds[i]);
    }
  }

  const out = { adj, bondOrder, info, dist, components, orbits, carbonOrbits, stereocenters, diastereotopicCH2 };
  Object.defineProperties(out, {
    _idToIdx: { value: idToIdx },
    _distMat: { value: distMat },
    _n: { value: n },
  });
  return out;
}

function matchCarbonAtom(labelStr, mol) {
  if (!labelStr || !mol?.atoms?.length) return null;
  const s = String(labelStr).trim();
  // Do not match composite multi-carbon assignments like "C-2/C-6" or "C-3, C-5"
  if (COMPOSITE_CARBON_RE.test(s)) return null;
  const m = s.match(CARBON_LABEL_RE);
  if (!m) return null;
  const key = m[1];
  const cKey = 'C' + key;
  let matchId = null;
  let matchCount = 0;
  for (let i = 0; i < mol.atoms.length; i++) {
    const a = mol.atoms[i];
    if (a.id === cKey || a.id === key) {
      matchId = a.id;
      if (++matchCount > 1) break;
    }
  }
  if (matchCount === 1) return matchId;
  matchId = null;
  matchCount = 0;
  for (let i = 0; i < mol.atoms.length; i++) {
    const a = mol.atoms[i];
    if (a.num != null && String(a.num) === key) {
      matchId = a.id;
      if (++matchCount > 1) break;
    }
  }
  return matchCount === 1 ? matchId : null;
}

export function chemistry(spec) {
  const issues = [],
    warn = (msg, extra = {}) => issues.push({ level: 'warn', msg, ...extra });
  const mol = spec.molecule,
    formula = parseFormula(spec.formula);
  const graph = inspectMoleculeGraph(mol);
  const summary = {
    dbe: computeDBE(formula),
    components: graph?.components ?? null,
    carbonOrbits: graph?.carbonOrbits?.length ?? null,
    stereocenters: graph?.stereocenters ?? [],
    diastereotopicCH2: graph?.diastereotopicCH2 ?? [],
    solventHits: [],
    graphChecks: { arrowsChecked: 0, deptChecked: 0 },
  };

  if (mol && Array.isArray(mol.atoms) && mol.atoms.length) {
    const order = graph.bondOrder;
    const count = {};
    let readable = true;
    const add = (el, n) => {
      count[el] = (count[el] || 0) + n;
    };
    for (let i = 0; i < mol.atoms.length; i++) {
      const a = mol.atoms[i];
      const label = clean(a.label);
      const ord = order.get(a.id);
      if (!label) {
        const el = a.el || 'C',
          v = VAL[el]?.[0];
        if (!v) {
          readable = false;
          continue;
        }
        const h = v - ord;
        if (h < 0)
          warn(`atom ${a.id} (${el}) has bonds of total order ${ord}, more than its valence ${v}`, {
            code: 'VALENCE_EXCEEDED',
            pointer: `/molecule/atoms`,
          });
        add(el, 1);
        add('H', Math.max(0, h));
        continue;
      }
      const parts = parseLabelParts(label);
      if (!parts) {
        readable = false;
        continue;
      }
      let heavyCount = 0;
      let heavyEl = null;
      let heavyMult = 0;
      let hSum = 0;
      for (let k = 0; k < parts.length; k++) {
        const [el, cnt] = parts[k];
        add(el, cnt);
        if (el === 'H') hSum += cnt;
        else {
          heavyCount++;
          if (heavyCount === 1) {
            heavyEl = el;
            heavyMult = cnt;
          }
        }
      }
      if (heavyCount === 1 && heavyMult === 1) {
        const got = hSum + ord;
        if (!VAL[heavyEl].includes(got))
          warn(
            `atom ${a.id} (${label}): ${hSum} H + bonds of order ${ord} = ${got}, but ${heavyEl} takes ${VAL[heavyEl].join(' or ')}. Check the bond orders`,
            { code: 'VALENCE_MISMATCH', pointer: `/molecule/atoms` }
          );
      }
    }
    if (formula && readable) {
      const els = [...new Set([...Object.keys(formula), ...Object.keys(count)])].sort();
      const show = c =>
        els
          .filter(e => c[e])
          .map(e => e + (c[e] > 1 ? c[e] : ''))
          .join('');
      if (els.some(e => (formula[e] || 0) !== (count[e] || 0)))
        warn(
          `the drawn structure is ${show(count)} but the formula is ${show(formula)}: the answer and the formula disagree`,
          { code: 'FORMULA_MISMATCH', pointer: `/formula` }
        );
    }
  }

  const assignedMap = Object.create(null);
  const steps = spec.steps || [];
  for (let i = 0; i < steps.length; i++) {
    const asg = steps[i]?.assign;
    if (asg) Object.assign(assignedMap, asg);
  }
  const assignText = id => {
    const v = assignedMap[id];
    return typeof v === 'string' ? v : [v?.zh, v?.en].filter(Boolean).join(' ');
  };

  const spectra = spec.spectra || [];
  if (formula) {
    for (let si = 0; si < spectra.length; si++) {
      const sp = spectra[si];
      if (sp.kind !== '2d' && sp.kind !== 'ir' && sp.kind !== 'ms') {
        if (sp.nucleus === '1H') {
          let sum = 0;
          for (let pi = 0; pi < sp.peaks.length; pi++) sum += Number(sp.peaks[pi].nH) || 0;
          if (sum > (formula.H || 0))
            warn(`spectrum ${sp.id}: integrals add up to ${sum} H but the formula has ${formula.H || 0}`, {
              code: 'INTEGRAL_EXCEEDS_FORMULA',
              pointer: `/spectra`,
            });
        } else if (sp.nucleus === '13C') {
          let cnt = 0;
          for (let pi = 0; pi < sp.peaks.length; pi++) {
            if (!SOLVENT_RE.test(assignText(sp.peaks[pi].id))) cnt++;
          }
          if (cnt > (formula.C || 0))
            warn(`spectrum ${sp.id}: ${cnt} carbon signals but the formula has only ${formula.C || 0} C`, {
              code: 'CARBON_COUNT_EXCEEDS_FORMULA',
              pointer: `/spectra`,
            });
        }
      } else if (sp.kind === 'ms') {
        const peaks = sp.peaks || [];
        for (let pi = 0; pi < peaks.length; pi++) {
          const p = peaks[pi];
          if (!Number.isFinite(p.mz) || !p.adduct) continue;
          try {
            const check = hrmsExactMass(spec.formula, { adduct: p.adduct, observedMz: p.mz });
            if (check.ppmError !== null && Math.abs(check.ppmError) > (p.tolPpm ?? 15))
              warn(
                `spectrum ${sp.id}: HRMS peak ${p.id} (${p.adduct} m/z ${p.mz}) differs from ${spec.formula} (${check.exactMass}) by ${check.ppmError} ppm`,
                { code: 'HRMS_MASS_MISMATCH', pointer: `/spectra` }
              );
          } catch {}
        }
      }
    }
  }

  // Every 2D cross peak should sit on a peak of each 1D spectrum it projects onto.
  let oneDCache = null;
  const oneD = nuc => {
    if (!oneDCache) oneDCache = new Map();
    let arr = oneDCache.get(nuc);
    if (!arr) {
      arr = [];
      for (let i = 0; i < spectra.length; i++) {
        const s = spectra[i];
        if ((s.kind === undefined || s.kind === '1d') && s.nucleus === nuc) {
          for (let j = 0; j < s.peaks.length; j++) arr.push(s.peaks[j]);
        }
      }
      oneDCache.set(nuc, arr);
    }
    return arr;
  };
  let specById = null;
  for (let si = 0; si < spectra.length; si++) {
    const sp = spectra[si];
    if (sp.kind !== '2d') continue;
    if (!specById) {
      specById = new Map();
      for (let i = 0; i < spectra.length; i++) specById.set(spectra[i].id, spectra[i]);
    }
    for (let ai = 0; ai < 2; ai++) {
      const ax = ai === 0 ? 'x' : 'y';
      if (ax === 'y' && (sp.doubleQuantum || DQ_2D_RE.test(sp.type || ''))) continue;
      const { nucleus: nuc, ref } = sp[ax];
      const list = ref ? specById.get(ref)?.peaks : oneD(nuc);
      if (!list?.length) continue;
      const tol = nuc === '1H' ? 0.03 : 0.6;
      const tolEps = tol + 1e-9;
      const peaks2d = sp.peaks || [];
      for (let pi = 0; pi < peaks2d.length; pi++) {
        const p = peaks2d[pi];
        const v = p[ax];
        if (!Number.isFinite(v)) continue;
        let hit = false;
        for (let qi = 0; qi < list.length; qi++) {
          const q = list[qi];
          if (Array.isArray(q.span)) {
            const s0 = q.span[0], s1 = q.span[1];
            const hi = s0 >= s1 ? s0 : s1;
            const lo = s0 <= s1 ? s0 : s1;
            if (v <= hi + tol && v >= lo - tol) {
              hit = true;
              break;
            }
          } else if (Number.isFinite(q.ppm) && Math.abs(q.ppm - v) <= tolEps) {
            hit = true;
            break;
          }
        }
        if (!hit)
          warn(
            `spectrum ${sp.id}: cross peak ${p.id} at ${nuc} ${v} lines up with no ${nuc} peak (±${tol} ppm). Check the projection, solvent and acquisition conditions`,
            { code: 'CROSS_PEAK_PROJECTION_MISS', pointer: `/spectra` }
          );
      }
    }
  }

  // Graph-theoretic NMR correlation path verification (HSQC / COSY / HMBC).
  if (graph) {
    const idToIdx = graph._idToIdx;
    const distMat = graph._distMat;
    const gn = graph._n;
    for (let si = 0; si < steps.length; si++) {
      const arrows = steps[si]?.arrows;
      if (!arrows?.length) continue;
      for (let ai = 0; ai < arrows.length; ai++) {
        const ar = arrows[ai];
        const fi = idToIdx.get(ar.from);
        const ti = idToIdx.get(ar.to);
        const rawD = fi !== undefined && ti !== undefined ? distMat[fi * gn + ti] : -1;
        if (rawD < 0) {
          warn(`step ${si + 1}: ${ar.kind} arrow ${ar.from}→${ar.to} connects atoms in disconnected components`, {
            code: 'ARROW_DISCONNECTED',
            pointer: `/steps/${si}/arrows/${ai}`,
          });
          continue;
        }
        const d = rawD;
        summary.graphChecks.arrowsChecked++;
        const fromInfo = graph.info.get(ar.from);
        const toInfo = graph.info.get(ar.to);
        const kind = ar.kind;
        if (kind === 'hsqc') {
          if (d > 1 || (d === 1 && fromInfo?.el !== 'H' && toInfo?.el !== 'H'))
            warn(
              `step ${si + 1}: HSQC arrow ${ar.from}→${ar.to} spans ${d} heavy-atom bond(s), but HSQC is a one-bond C–H correlation`,
              { code: 'HSQC_PATH_INVALID', pointer: `/steps/${si}/arrows/${ai}` }
            );
          if (d === 0 && fromInfo?.singleCenter && fromInfo.h === 0)
            warn(`step ${si + 1}: HSQC arrow on ${ar.from} has 0 attached hydrogens in the drawn structure`, {
              code: 'HSQC_QUATERNARY_CARBON',
              pointer: `/steps/${si}/arrows/${ai}`,
            });
        } else if (kind === 'cosy') {
          if (d >= 3)
            warn(
              `step ${si + 1}: COSY arrow ${ar.from}→${ar.to} spans ${d} heavy-atom bonds (${d + 2}J_HH), unusually long-range for COSY`,
              { code: 'COSY_PATH_TOO_LONG', pointer: `/steps/${si}/arrows/${ai}` }
            );
        } else if (kind === 'hmbc') {
          if (d === 0)
            warn(
              `step ${si + 1}: HMBC arrow ${ar.from}→${ar.to} points to the same atom (1-bond HSQC, not 2–3 bond HMBC)`,
              { code: 'HMBC_SAME_ATOM', pointer: `/steps/${si}/arrows/${ai}` }
            );
          else if (d >= 4)
            warn(
              `step ${si + 1}: HMBC arrow ${ar.from}→${ar.to} spans ${d} heavy-atom bonds (${d + 1}J_CH), beyond normal 2–4 bond HMBC range`,
              { code: 'HMBC_PATH_TOO_LONG', pointer: `/steps/${si}/arrows/${ai}`, details: { from: ar.from, to: ar.to, bondDist: d } }
            );
        } else if (kind === 'h2bc' || kind === 'adequate' || kind === 'inadequate') {
          if (d !== 1)
            warn(
              `step ${si + 1}: ${kind.toUpperCase()} arrow ${ar.from}→${ar.to} spans ${d} heavy-atom bond(s), but ${kind.toUpperCase()} expects a direct 1-bond heavy-atom connection`,
              { code: 'CC_PATH_INVALID', pointer: `/steps/${si}/arrows/${ai}`, details: { from: ar.from, to: ar.to, bondDist: d } }
            );
        }
      }
    }

    // DEPT / HSQC-ME carbon type consistency vs molecular graph H count.
    const TYPE_H = { C: 0, CQ: 0, CH: 1, CH2: 2, CH3: 3 };
    for (let si = 0; si < spectra.length; si++) {
      const sp = spectra[si];
      if ((sp.kind && sp.kind !== '1d') || sp.nucleus !== '13C') continue;
      const peaks = sp.peaks || [];
      for (let pi = 0; pi < peaks.length; pi++) {
        const p = peaks[pi];
        if (!p.type) continue;
        const expectedH = TYPE_H[String(p.type).toUpperCase()];
        if (expectedH === undefined) continue;
        const atomId = matchCarbonAtom(assignText(p.id), mol);
        if (!atomId) continue;
        const inf = graph.info.get(atomId);
        if (!inf || !inf.singleCenter || inf.el !== 'C' || inf.h === null) continue;
        summary.graphChecks.deptChecked++;
        if (inf.h !== expectedH)
          warn(
            `spectrum ${sp.id}: peak ${p.id} is typed ${p.type} (${expectedH} H) and assigned to ${atomId}, which carries ${inf.h} H in the drawn structure`,
            { code: 'DEPT_TYPE_MISMATCH', pointer: `/spectra` }
          );
      }
    }
  }

  // Solvent & impurity diagnostics (informational in chemistry summary; never false-warns valid specs).
  for (let si = 0; si < spectra.length; si++) {
    const sp = spectra[si];
    if (sp.kind && sp.kind !== '1d') continue;
    if (!sp.solvent) continue;
    const hits = detectSolventImpurities(sp.peaks, { nucleus: sp.nucleus, solvent: sp.solvent });
    if (hits.length) summary.solventHits.push({ spectrum: sp.id, solvent: sp.solvent, hits });
  }

  issues.summary = summary;
  return issues;
}

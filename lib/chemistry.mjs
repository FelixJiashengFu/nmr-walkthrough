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
const clean = s =>
  String(s ?? '')
    .replace(/_\{(\d+)\}/g, '$1')
    .replace(/[₀-₉]/g, c => '₀₁₂₃₄₅₆₇₈₉'.indexOf(c));

export function parseFormula(f) {
  const t = clean(f).replace(/\s/g, '');
  if (!t || !/^([A-Z][a-z]?\d*)+$/.test(t)) return null;
  const out = {};
  for (const [, el, n] of t.matchAll(/([A-Z][a-z]?)(\d*)/g)) out[el] = (out[el] || 0) + (n ? +n : 1);
  return out;
}

export function computeDBE(formula) {
  const f = typeof formula === 'string' ? parseFormula(formula) : formula;
  if (!f) return null;
  const halogens = (f.F || 0) + (f.Cl || 0) + (f.Br || 0) + (f.I || 0);
  return (f.C || 0) - ((f.H || 0) + halogens) / 2 + (f.N || 0) / 2 + 1;
}

// Parse an atom entry into its heavy element, explicit/implicit H count, and bond order sum.
export function inspectMoleculeGraph(mol) {
  if (!mol || !Array.isArray(mol.atoms) || !mol.atoms.length) return null;
  const adj = new Map(mol.atoms.map(a => [a.id, []]));
  const bondOrder = new Map(mol.atoms.map(a => [a.id, 0]));
  for (const b of mol.bonds || []) {
    if (!adj.has(b.a) || !adj.has(b.b)) continue;
    const ord = b.order || 1;
    adj.get(b.a).push({ to: b.b, order: ord, stereo: b.stereo || null });
    adj.get(b.b).push({ to: b.a, order: ord, stereo: b.stereo || null });
    bondOrder.set(b.a, bondOrder.get(b.a) + ord);
    bondOrder.set(b.b, bondOrder.get(b.b) + ord);
  }
  const info = new Map();
  for (const a of mol.atoms) {
    const label = clean(a.label);
    const ord = bondOrder.get(a.id) || 0;
    if (!label) {
      const el = a.el || 'C';
      const v = VAL[el]?.[0] ?? null;
      const h = v !== null ? Math.max(0, v - ord) : null;
      info.set(a.id, { id: a.id, el, h, order: ord, singleCenter: true, atom: a });
      continue;
    }
    const parts = [...label.matchAll(/([A-Z][a-z]?)(\d*)/g)];
    const valid =
      parts.length > 0 &&
      parts.map(m => m[0]).join('') === label.replace(/[^A-Za-z0-9]/g, '') &&
      parts.every(m => VAL[m[1]]);
    if (!valid) {
      info.set(a.id, { id: a.id, el: a.el || null, h: null, order: ord, singleCenter: false, atom: a });
      continue;
    }
    const heavy = parts.filter(m => m[1] !== 'H');
    if (heavy.length === 1 && (heavy[0][2] || '1') === '1') {
      const el = heavy[0][1];
      const h = parts.filter(m => m[1] === 'H').reduce((s, m) => s + (m[2] ? +m[2] : 1), 0);
      info.set(a.id, { id: a.id, el, h, order: ord, singleCenter: true, atom: a });
    } else if (heavy.length === 0) {
      const h = parts.reduce((s, m) => s + (m[2] ? +m[2] : 1), 0);
      info.set(a.id, { id: a.id, el: 'H', h: Math.max(0, h - 1), order: ord, singleCenter: true, atom: a });
    } else {
      // Multi-heavy-atom group label (e.g. "CHO", "COOH", "OCH3")
      const totalH = parts.filter(m => m[1] === 'H').reduce((s, m) => s + (m[2] ? +m[2] : 1), 0);
      info.set(a.id, {
        id: a.id,
        el: heavy[0][1],
        h: totalH,
        order: ord,
        singleCenter: false,
        groupLabel: label,
        atom: a,
      });
    }
  }

  // All-pairs shortest path via BFS.
  const dist = new Map();
  for (const a of mol.atoms) {
    const d = new Map([[a.id, 0]]);
    const q = [a.id];
    for (let head = 0; head < q.length; head++) {
      const u = q[head],
        du = d.get(u);
      for (const e of adj.get(u) || []) {
        if (!d.has(e.to)) {
          d.set(e.to, du + 1);
          q.push(e.to);
        }
      }
    }
    dist.set(a.id, d);
  }

  // Connected components count.
  const visited = new Set();
  let components = 0;
  for (const a of mol.atoms) {
    if (visited.has(a.id)) continue;
    components++;
    for (const id of dist.get(a.id).keys()) visited.add(id);
  }

  // Detect Kekule aromatic 6-rings (alternating single/double bonds) so resonance-equivalent
  // ring bonds get canonical order 1.5 during Weisfeiler-Lehman symmetry refinement.
  const aromEdge = new Set();
  const edgeKey = (u, v) => (u < v ? `${u}\0${v}` : `${v}\0${u}`);
  const bondMap = new Map();
  for (const b of mol.bonds || []) {
    const k = edgeKey(b.a, b.b);
    bondMap.set(k, b.order || 1);
    if (b.stereo === 'aromatic') aromEdge.add(k);
  }
  const atomList = mol.atoms.map(a => a.id);
  for (const start of atomList) {
    const stack = [[start, [start]]];
    while (stack.length) {
      const [u, path] = stack.pop();
      if (path.length === 6) {
        const lastOrd = bondMap.get(edgeKey(u, start));
        if (lastOrd) {
          const orders = [];
          for (let i = 0; i < 6; i++) orders.push(bondMap.get(edgeKey(path[i], path[(i + 1) % 6])));
          const alternating =
            (orders.every((o, i) => o === (i % 2 === 0 ? 1 : 2)) ||
              orders.every((o, i) => o === (i % 2 === 0 ? 2 : 1)));
          if (alternating) {
            for (let i = 0; i < 6; i++) aromEdge.add(edgeKey(path[i], path[(i + 1) % 6]));
          }
        }
        continue;
      }
      for (const e of adj.get(u) || []) {
        if (e.to < start || path.includes(e.to)) continue;
        if (path.length > 1) {
          const prevOrd = bondMap.get(edgeKey(path[path.length - 2], u));
          if (e.order === prevOrd || (e.order !== 1 && e.order !== 2)) continue;
        } else if (e.order !== 1 && e.order !== 2) continue;
        stack.push([e.to, [...path, e.to]]);
      }
    }
  }

  // Weisfeiler-Lehman (1-WL) canonical color refinement for topological symmetry.
  let colors = new Map();
  for (const a of mol.atoms) {
    const inf = info.get(a.id);
    colors.set(a.id, `${inf.el || '?'}|${inf.groupLabel || ''}|H${inf.h ?? '?'}|D${adj.get(a.id).length}|O${inf.order}`);
  }
  const rounds = Math.min(8, Math.max(4, mol.atoms.length));
  for (let r = 0; r < rounds; r++) {
    const next = new Map();
    const palette = new Map();
    let seq = 0;
    const raw = [];
    for (const a of mol.atoms) {
      const neigh = adj
        .get(a.id)
        .map(e => `${aromEdge.has(edgeKey(a.id, e.to)) ? 1.5 : e.order}:${colors.get(e.to)}`)
        .sort()
        .join(',');
      const sig = `${colors.get(a.id)}[${neigh}]`;
      raw.push([a.id, sig]);
    }
    for (const [, sig] of [...raw].sort((x, y) => (x[1] < y[1] ? -1 : x[1] > y[1] ? 1 : 0))) {
      if (!palette.has(sig)) palette.set(sig, 'c' + ++seq);
    }
    for (const [id, sig] of raw) next.set(id, palette.get(sig));
    colors = next;
  }
  const orbitsMap = new Map();
  for (const [id, col] of colors.entries()) {
    if (!orbitsMap.has(col)) orbitsMap.set(col, []);
    orbitsMap.get(col).push(id);
  }
  const orbits = [...orbitsMap.values()];
  const carbonOrbits = orbits.filter(o => info.get(o[0])?.el === 'C' && info.get(o[0])?.singleCenter);

  // Detect potential stereocenters (sp3 C with 4 distinct substituents in 1-WL color space).
  const stereocenters = [];
  const diastereotopicCH2 = [];
  for (const a of mol.atoms) {
    const inf = info.get(a.id);
    if (!inf.singleCenter || inf.el !== 'C') continue;
    const edges = adj.get(a.id);
    if (!edges.every(e => e.order === 1)) continue;
    const subs = edges.map(e => colors.get(e.to));
    for (let k = 0; k < (inf.h || 0); k++) subs.push('__H__');
    if (subs.length === 4 && new Set(subs).size === 4) stereocenters.push(a.id);
  }
  if (stereocenters.length) {
    for (const a of mol.atoms) {
      const inf = info.get(a.id);
      if (!inf.singleCenter || inf.el !== 'C' || inf.h !== 2) continue;
      // Any CH2 in a chiral molecule (especially within 3 bonds of a stereocenter) is diastereotopic.
      const near = stereocenters.some(sc => (dist.get(a.id)?.get(sc) ?? 99) <= 3);
      if (near) diastereotopicCH2.push(a.id);
    }
  }

  return { adj, bondOrder, info, dist, components, orbits, carbonOrbits, stereocenters, diastereotopicCH2 };
}

function matchCarbonAtom(labelStr, mol) {
  if (!labelStr || !mol?.atoms?.length) return null;
  const s = String(labelStr).trim();
  // Do not match composite multi-carbon assignments like "C-2/C-6" or "C-3, C-5"
  if (/[\/,，、]/.test(s)) return null;
  const m = s.match(/^C-?([A-Za-z0-9']+)(?:\s*\(|$)/);
  if (!m) return null;
  const key = m[1];
  const byId = mol.atoms.filter(a => a.id === 'C' + key || a.id === key);
  if (byId.length === 1) return byId[0].id;
  const byNum = mol.atoms.filter(a => a.num != null && String(a.num) === key);
  if (byNum.length === 1) return byNum[0].id;
  return null;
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
    for (const a of mol.atoms) {
      const label = clean(a.label);
      if (!label) {
        const el = a.el || 'C',
          v = VAL[el]?.[0];
        if (!v) {
          readable = false;
          continue;
        }
        const h = v - order.get(a.id);
        if (h < 0)
          warn(`atom ${a.id} (${el}) has bonds of total order ${order.get(a.id)}, more than its valence ${v}`, {
            code: 'VALENCE_EXCEEDED',
            pointer: `/molecule/atoms`,
          });
        add(el, 1);
        add('H', Math.max(0, h));
        continue;
      }
      const parts = [...label.matchAll(/([A-Z][a-z]?)(\d*)/g)];
      if (
        !parts.length ||
        parts.map(m => m[0]).join('') !== label.replace(/[^A-Za-z0-9]/g, '') ||
        parts.some(m => !VAL[m[1]])
      ) {
        readable = false;
        continue;
      }
      for (const [, el, n] of parts) add(el, n ? +n : 1);
      const heavy = parts.filter(m => m[1] !== 'H');
      if (heavy.length === 1 && (heavy[0][2] || '1') === '1') {
        const el = heavy[0][1],
          h = parts.filter(m => m[1] === 'H').reduce((s, m) => s + (m[2] ? +m[2] : 1), 0),
          got = h + order.get(a.id);
        if (!VAL[el].includes(got))
          warn(
            `atom ${a.id} (${label}): ${h} H + bonds of order ${order.get(a.id)} = ${got}, but ${el} takes ${VAL[el].join(' or ')}. Check the bond orders`,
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

  const assignedMap = Object.assign(Object.create(null), ...(spec.steps || []).map(s => s.assign || {}));
  const assignText = id => {
    const v = assignedMap[id];
    return typeof v === 'string' ? v : [v?.zh, v?.en].filter(Boolean).join(' ');
  };

  if (formula) {
    for (const sp of spec.spectra || [])
      if (sp.kind !== '2d' && sp.kind !== 'ir' && sp.kind !== 'ms' && sp.nucleus === '1H') {
        const sum = sp.peaks.reduce((s, p) => s + (Number(p.nH) || 0), 0);
        if (sum > (formula.H || 0))
          warn(`spectrum ${sp.id}: integrals add up to ${sum} H but the formula has ${formula.H || 0}`, {
            code: 'INTEGRAL_EXCEEDS_FORMULA',
            pointer: `/spectra`,
          });
      }
    for (const sp of spec.spectra || [])
      if (sp.kind !== '2d' && sp.kind !== 'ir' && sp.kind !== 'ms' && sp.nucleus === '13C') {
        const solvent = /CDCl|DMSO|CD3OD|C6D6|acetone|solvent|溶剂/i;
        const n = sp.peaks.filter(p => !solvent.test(assignText(p.id))).length;
        if (n > (formula.C || 0))
          warn(`spectrum ${sp.id}: ${n} carbon signals but the formula has only ${formula.C || 0} C`, {
            code: 'CARBON_COUNT_EXCEEDS_FORMULA',
            pointer: `/spectra`,
          });
      }
    // Optional HRMS exact mass verification against formula.
    for (const sp of spec.spectra || [])
      if (sp.kind === 'ms') {
        for (const p of sp.peaks || []) {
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

  // Every 2D cross peak should sit on a peak of each 1D spectrum it projects onto.
  const oneD = nuc =>
    (spec.spectra || []).filter(s => (s.kind === undefined || s.kind === '1d') && s.nucleus === nuc).flatMap(s => s.peaks);
  for (const sp of spec.spectra || [])
    if (sp.kind === '2d')
      for (const ax of ['x', 'y']) {
        const { nucleus: nuc, ref } = sp[ax];
        const list = ref ? spec.spectra.find(s => s.id === ref)?.peaks : oneD(nuc);
        if (!list?.length) continue;
        const tol = nuc === '1H' ? 0.03 : 0.6;
        for (const p of sp.peaks || []) {
          const v = p[ax];
          if (!Number.isFinite(v)) continue;
          const hit = list.some(q =>
            Array.isArray(q.span)
              ? v <= Math.max(...q.span) + tol && v >= Math.min(...q.span) - tol
              : Number.isFinite(q.ppm) && Math.abs(q.ppm - v) <= tol + 1e-9
          );
          if (!hit)
            warn(
              `spectrum ${sp.id}: cross peak ${p.id} at ${nuc} ${v} lines up with no ${nuc} peak (±${tol} ppm). Check the projection, solvent and acquisition conditions`,
              { code: 'CROSS_PEAK_PROJECTION_MISS', pointer: `/spectra` }
            );
        }
      }

  // Graph-theoretic NMR correlation path verification (HSQC / COSY / HMBC).
  if (graph) {
    (spec.steps || []).forEach((step, si) => {
      (step.arrows || []).forEach((ar, ai) => {
        const d = graph.dist.get(ar.from)?.get(ar.to);
        if (d === undefined) {
          warn(`step ${si + 1}: ${ar.kind} arrow ${ar.from}→${ar.to} connects atoms in disconnected components`, {
            code: 'ARROW_DISCONNECTED',
            pointer: `/steps/${si}/arrows/${ai}`,
          });
          return;
        }
        summary.graphChecks.arrowsChecked++;
        const fromInfo = graph.info.get(ar.from);
        const toInfo = graph.info.get(ar.to);
        if (ar.kind === 'hsqc') {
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
        } else if (ar.kind === 'cosy') {
          if (d >= 3)
            warn(
              `step ${si + 1}: COSY arrow ${ar.from}→${ar.to} spans ${d} heavy-atom bonds (${d + 2}J_HH), unusually long-range for COSY`,
              { code: 'COSY_PATH_TOO_LONG', pointer: `/steps/${si}/arrows/${ai}` }
            );
        } else if (ar.kind === 'hmbc') {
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
        }
      });
    });

    // DEPT / HSQC-ME carbon type consistency vs molecular graph H count.
    const TYPE_H = { C: 0, CQ: 0, CH: 1, CH2: 2, CH3: 3 };
    for (const sp of spec.spectra || []) {
      if ((sp.kind && sp.kind !== '1d') || sp.nucleus !== '13C') continue;
      for (const p of sp.peaks || []) {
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
  for (const sp of spec.spectra || []) {
    if (sp.kind && sp.kind !== '1d') continue;
    if (!sp.solvent) continue;
    const hits = detectSolventImpurities(sp.peaks, { nucleus: sp.nucleus, solvent: sp.solvent });
    if (hits.length) summary.solventHits.push({ spectrum: sp.id, solvent: sp.solvent, hits });
  }

  issues.summary = summary;
  return issues;
}

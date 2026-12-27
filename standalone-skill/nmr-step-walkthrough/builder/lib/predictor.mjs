// Zero-dependency browser-safe Chemistry Prediction, HOSE, Δδ Heatmap,
// Goodman DP4 / Sarotti DP4+ Bayesian Isomer Scoring & Fuzzy Correlation Engine.
// Ground rule: ALL predicted chemical shifts carry `predicted: true` and explicit
// provenance metadata — predictions NEVER substitute for experimental measurements.

const VALENCE = {
  C: 4,
  N: 3,
  O: 2,
  S: 2,
  P: 3,
  F: 1,
  Cl: 1,
  Br: 1,
  I: 1,
  B: 3,
  Si: 4,
  H: 1,
};

const SUBSCRIPT_DIGITS = '₀₁₂₃₄₅₆₇₈₉';
const SUB_LATEX_RE = /_\{(\d+)\}/g;
const SUB_UNI_RE = /[₀-₉]/g;
const NON_ALNUM_RE = /[^A-Za-z0-9]/g;
const ATOM_PART_RE = /([A-Z][a-z]?)(\d*)/g;

const cleanLabel = s => {
  if (s === undefined || s === null || s === '') return '';
  const str = String(s);
  if (!str) return '';
  return str
    .replace(SUB_LATEX_RE, '$1')
    .replace(SUB_UNI_RE, c => SUBSCRIPT_DIGITS.indexOf(c))
    .trim();
};

const edgeKey = (u, v) => (u < v ? `${u}\0${v}` : `${v}\0${u}`);

// Content-keyed bounded LRU cache (never caches by object identity alone — always keys
// by live structural fingerprint so in-place mutations to molecule.atoms/bonds never hit stale data).
class BoundedLRU {
  constructor(maxSize = 64) {
    this.maxSize = maxSize;
    this.map = new Map();
  }
  get(key) {
    const val = this.map.get(key);
    if (val === undefined) return undefined;
    this.map.delete(key);
    this.map.set(key, val);
    return val;
  }
  set(key, val) {
    if (this.map.has(key)) {
      this.map.delete(key);
    } else if (this.map.size >= this.maxSize) {
      this.map.delete(this.map.keys().next().value);
    }
    this.map.set(key, val);
  }
}

const graphCache = new BoundedLRU(64);
const hoseAllCache = new BoundedLRU(64);
const predictCache = new BoundedLRU(64);

function moleculeFingerprint(molecule) {
  if (!molecule || !Array.isArray(molecule.atoms) || !molecule.atoms.length) return '';
  const atoms = molecule.atoms;
  const bonds = molecule.bonds || [];
  let key = atoms.length + ':' + bonds.length;
  for (let i = 0; i < atoms.length; i++) {
    const a = atoms[i];
    const x = Number.isFinite(a.x) ? a.x : '';
    const y = Number.isFinite(a.y) ? a.y : '';
    key +=
      '\x1e' +
      a.id +
      '\x1f' +
      (a.el ?? '') +
      '\x1f' +
      (a.label ?? '') +
      '\x1f' +
      x +
      '\x1f' +
      y +
      '\x1f' +
      (a.num ?? '');
  }
  key += '\x1d';
  for (let i = 0; i < bonds.length; i++) {
    const b = bonds[i];
    key +=
      '\x1e' +
      b.a +
      '\x1f' +
      b.b +
      '\x1f' +
      (b.order ?? '') +
      '\x1f' +
      (b.stereo ?? '');
  }
  return key;
}

// Reusable typed-array scratch buffers for integer-indexed HOSE BFS & DFS (zero per-call Set/Map churn).
let hoseScratchCap = 64;
let hoseVisSphere = new Int32Array(hoseScratchCap);
let hoseDfsVis = new Uint8Array(hoseScratchCap);
let hoseStamp = 1;

function allocHoseStamp(minSize) {
  if (minSize > hoseScratchCap) {
    let cap = hoseScratchCap;
    while (cap < minSize) cap <<= 1;
    hoseScratchCap = cap;
    hoseVisSphere = new Int32Array(cap);
    hoseDfsVis = new Uint8Array(cap);
    hoseStamp = 1;
  }
  const base = hoseStamp;
  hoseStamp += 8;
  if (hoseStamp > 0x70000000) {
    hoseVisSphere.fill(0);
    hoseStamp = 9;
    return 1;
  }
  return base;
}

// ---------- 1. Chemical Graph Parser (with Condensed Group Expansion) ----------
// Repo examples frequently use condensed labels such as "CHO" (vanillin C7) or
// "COOH" (ibuprofen C2). We expand common condensed groups into virtual attached
// nodes while keeping the root atom mapped to its original atom.id.
const CONDENSED_GROUPS = {
  CHO: {
    rootEl: 'C',
    rootH: 1,
    attach: [{ el: 'O', h: 0, order: 2 }],
    groupKind: 'CHO',
  },
  COOH: {
    rootEl: 'C',
    rootH: 0,
    attach: [
      { el: 'O', h: 0, order: 2 },
      { el: 'O', h: 1, order: 1 },
    ],
    groupKind: 'COOH',
    exchangeableH: 'COOH',
  },
  CO2H: {
    rootEl: 'C',
    rootH: 0,
    attach: [
      { el: 'O', h: 0, order: 2 },
      { el: 'O', h: 1, order: 1 },
    ],
    groupKind: 'COOH',
    exchangeableH: 'COOH',
  },
  CN: {
    rootEl: 'C',
    rootH: 0,
    attach: [{ el: 'N', h: 0, order: 3 }],
    groupKind: 'CN',
  },
  NO2: {
    rootEl: 'N',
    rootH: 0,
    attach: [
      { el: 'O', h: 0, order: 2 },
      { el: 'O', h: 0, order: 1 },
    ],
    groupKind: 'NO2',
  },
  OCH3: {
    rootEl: 'O',
    rootH: 0,
    attach: [{ el: 'C', h: 3, order: 1 }],
    groupKind: 'OCH3',
  },
  OMe: {
    rootEl: 'O',
    rootH: 0,
    attach: [{ el: 'C', h: 3, order: 1 }],
    groupKind: 'OCH3',
  },
  OEt: {
    rootEl: 'O',
    rootH: 0,
    attach: [{ el: 'C', h: 2, order: 1, children: [{ el: 'C', h: 3, order: 1 }] }],
    groupKind: 'OR',
  },
  COCH3: {
    rootEl: 'C',
    rootH: 0,
    attach: [
      { el: 'O', h: 0, order: 2 },
      { el: 'C', h: 3, order: 1 },
    ],
    groupKind: 'COR',
  },
  COMe: {
    rootEl: 'C',
    rootH: 0,
    attach: [
      { el: 'O', h: 0, order: 2 },
      { el: 'C', h: 3, order: 1 },
    ],
    groupKind: 'COR',
  },
  COOCH3: {
    rootEl: 'C',
    rootH: 0,
    attach: [
      { el: 'O', h: 0, order: 2 },
      { el: 'O', h: 0, order: 1, children: [{ el: 'C', h: 3, order: 1 }] },
    ],
    groupKind: 'COOR',
  },
  CO2Me: {
    rootEl: 'C',
    rootH: 0,
    attach: [
      { el: 'O', h: 0, order: 2 },
      { el: 'O', h: 0, order: 1, children: [{ el: 'C', h: 3, order: 1 }] },
    ],
    groupKind: 'COOR',
  },
  COOMe: {
    rootEl: 'C',
    rootH: 0,
    attach: [
      { el: 'O', h: 0, order: 2 },
      { el: 'O', h: 0, order: 1, children: [{ el: 'C', h: 3, order: 1 }] },
    ],
    groupKind: 'COOR',
  },
  COOEt: {
    rootEl: 'C',
    rootH: 0,
    attach: [
      { el: 'O', h: 0, order: 2 },
      {
        el: 'O',
        h: 0,
        order: 1,
        children: [{ el: 'C', h: 2, order: 1, children: [{ el: 'C', h: 3, order: 1 }] }],
      },
    ],
    groupKind: 'COOR',
  },
  CO2Et: {
    rootEl: 'C',
    rootH: 0,
    attach: [
      { el: 'O', h: 0, order: 2 },
      {
        el: 'O',
        h: 0,
        order: 1,
        children: [{ el: 'C', h: 2, order: 1, children: [{ el: 'C', h: 3, order: 1 }] }],
      },
    ],
    groupKind: 'COOR',
  },
  CONH2: {
    rootEl: 'C',
    rootH: 0,
    attach: [
      { el: 'O', h: 0, order: 2 },
      { el: 'N', h: 2, order: 1 },
    ],
    groupKind: 'CONH2',
  },
  CF3: {
    rootEl: 'C',
    rootH: 0,
    attach: [
      { el: 'F', h: 0, order: 1 },
      { el: 'F', h: 0, order: 1 },
      { el: 'F', h: 0, order: 1 },
    ],
    groupKind: 'CF3',
  },
  NHCOCH3: {
    rootEl: 'N',
    rootH: 1,
    attach: [
      {
        el: 'C',
        h: 0,
        order: 1,
        children: [
          { el: 'O', h: 0, order: 2 },
          { el: 'C', h: 3, order: 1 },
        ],
      },
    ],
    groupKind: 'NHCOR',
    exchangeableH: 'NH_amide',
  },
  NHAc: {
    rootEl: 'N',
    rootH: 1,
    attach: [
      {
        el: 'C',
        h: 0,
        order: 1,
        children: [
          { el: 'O', h: 0, order: 2 },
          { el: 'C', h: 3, order: 1 },
        ],
      },
    ],
    groupKind: 'NHCOR',
    exchangeableH: 'NH_amide',
  },
  OCOCH3: {
    rootEl: 'O',
    rootH: 0,
    attach: [
      {
        el: 'C',
        h: 0,
        order: 1,
        children: [
          { el: 'O', h: 0, order: 2 },
          { el: 'C', h: 3, order: 1 },
        ],
      },
    ],
    groupKind: 'OCOCH3',
  },
  OAc: {
    rootEl: 'O',
    rootH: 0,
    attach: [
      {
        el: 'C',
        h: 0,
        order: 1,
        children: [
          { el: 'O', h: 0, order: 2 },
          { el: 'C', h: 3, order: 1 },
        ],
      },
    ],
    groupKind: 'OCOCH3',
  },
  NMe2: {
    rootEl: 'N',
    rootH: 0,
    attach: [
      { el: 'C', h: 3, order: 1 },
      { el: 'C', h: 3, order: 1 },
    ],
    groupKind: 'NR2',
  },
};

const SIMPLE_EXPLICIT_H = {
  CH3: ['C', 3],
  CH2: ['C', 2],
  CH: ['C', 1],
  CH4: ['C', 4],
  OH: ['O', 1],
  NH2: ['N', 2],
  NH: ['N', 1],
  SH: ['S', 1],
};

function parseSimpleAtomLabel(label, fallbackEl, bondOrderSum) {
  const clean = cleanLabel(label);
  if (!clean) {
    const el = fallbackEl || 'C';
    const val = VALENCE[el] ?? 4;
    return { el, h: Math.max(0, Math.floor(val - bondOrderSum + 1e-6)), condensed: null };
  }
  const simpleH = SIMPLE_EXPLICIT_H[clean];
  if (simpleH) {
    return { el: simpleH[0], h: simpleH[1], condensed: null };
  }
  if (VALENCE[clean] !== undefined) {
    if (clean === 'H') return { el: 'H', h: 0, condensed: null };
    return { el: clean, h: Math.max(0, Math.floor(VALENCE[clean] - bondOrderSum + 1e-6)), condensed: null };
  }
  const normalized = clean.replace(NON_ALNUM_RE, '');
  const condensedGroup = CONDENSED_GROUPS[normalized];
  if (condensedGroup) {
    return { el: condensedGroup.rootEl, h: condensedGroup.rootH, condensed: condensedGroup };
  }
  // Handle single heavy center labels like CH3, CH2, CH, NH2, NH, OH, SH, Cl, Br, O, N, C, H
  ATOM_PART_RE.lastIndex = 0;
  let m;
  let allValid = true;
  let partCount = 0;
  let heavyCount = 0;
  let heavyEl = null;
  let heavyMult = 1;
  let hCount = 0;
  let hasExplicitH = false;
  while ((m = ATOM_PART_RE.exec(clean)) !== null) {
    partCount++;
    const el = m[1];
    if (VALENCE[el] === undefined) {
      allValid = false;
      break;
    }
    const cnt = m[2] ? Number(m[2]) : 1;
    if (el === 'H') {
      hasExplicitH = true;
      hCount += cnt;
    } else {
      heavyCount++;
      if (heavyCount === 1) {
        heavyEl = el;
        heavyMult = cnt;
      }
    }
  }
  if (partCount > 0 && allValid) {
    if (heavyCount === 1 && heavyMult === 1) {
      const h = hasExplicitH ? hCount : Math.max(0, Math.floor((VALENCE[heavyEl] ?? 0) - bondOrderSum + 1e-6));
      return { el: heavyEl, h, condensed: null };
    }
    if (heavyCount === 0) {
      return { el: 'H', h: 0, condensed: null };
    }
  }
  return { el: fallbackEl || 'C', h: 0, condensed: null };
}

function ensureDistMat(g) {
  if (g._distMat) return g._distMat;
  const n = g.nodesArr.length;
  const distMat = new Int16Array(n * n).fill(-1);
  const queue = new Int32Array(n);
  const seen = new Int32Array(n);
  const adjIdx = g.adjIdx;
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
      const nbrs = adjIdx[u];
      for (let k = 0; k < nbrs.length; k++) {
        const v = nbrs[k].toIdx;
        if (seen[v] !== stamp) {
          seen[v] = stamp;
          distMat[base + v] = du1;
          queue[tail++] = v;
        }
      }
    }
  }
  g._distMat = distMat;
  return distMat;
}

function getDist(g, uId, vId) {
  const ui = g.idToIdx.get(uId);
  const vi = g.idToIdx.get(vId);
  if (ui === undefined || vi === undefined) return undefined;
  const d = ensureDistMat(g)[ui * g.nodesArr.length + vi];
  return d >= 0 ? d : undefined;
}

function buildChemicalGraph(molecule, precomputedFp = null) {
  if (!molecule || !Array.isArray(molecule.atoms) || !molecule.atoms.length) {
    return null;
  }
  const fp = precomputedFp ?? moleculeFingerprint(molecule);
  const cached = graphCache.get(fp);
  if (cached) return cached;

  const atoms = molecule.atoms;
  const realCount = atoms.length;
  const idToIdx = new Map();
  const idxToId = [];
  const nodesArr = [];
  const adjIdx = [];
  const rawOrderSum = new Float64Array(realCount);

  for (let i = 0; i < realCount; i++) {
    idToIdx.set(atoms[i].id, i);
  }

  const rawBonds = [];
  const bonds = molecule.bonds || [];
  for (let i = 0; i < bonds.length; i++) {
    const b = bonds[i];
    const ui = idToIdx.get(b.a);
    const vi = idToIdx.get(b.b);
    if (ui === undefined || vi === undefined || ui === vi) continue;
    const rawOrd = Number(b.order);
    const isArom = b.stereo === 'aromatic' || rawOrd === 4 || rawOrd === 1.5;
    const ord = isArom ? 1.5 : Number.isFinite(rawOrd) && rawOrd > 0 ? rawOrd : 1;
    rawBonds.push({ ui, vi, a: b.a, b: b.b, order: ord, stereo: isArom ? 'aromatic' : b.stereo || null });
    rawOrderSum[ui] += ord;
    rawOrderSum[vi] += ord;
  }

  const nodes = new Map();
  const adj = new Map();
  const bondMap = new Map();
  const bondMeta = new Map();

  const addNode = (id, data) => {
    const idx = nodesArr.length;
    data.idx = idx;
    idToIdx.set(id, idx);
    idxToId.push(id);
    nodesArr.push(data);
    const eList = [];
    adjIdx.push(eList);
    nodes.set(id, data);
    adj.set(id, eList);
    return idx;
  };
  const addEdge = (ui, vi, uId, vId, order, stereo = null, virtual = false) => {
    const k = edgeKey(uId, vId);
    if (bondMap.has(k)) return;
    const isArom = stereo === 'aromatic' || order === 1.5;
    bondMap.set(k, order);
    bondMeta.set(k, { order, stereo, virtual });
    adjIdx[ui].push({ to: vId, toIdx: vi, order, stereo, virtual, arom: isArom, bondSym: '', bondRank: 4 });
    adjIdx[vi].push({ to: uId, toIdx: ui, order, stereo, virtual, arom: isArom, bondSym: '', bondRank: 4 });
  };

  let vSeq = 0;
  const expandChildren = (parentIdx, parentId, list) => {
    const rootRealId = nodesArr[parentIdx]?.parentRealId || parentId;
    for (let i = 0; i < list.length; i++) {
      const spec = list[i];
      const vid = `__v_${parentId}_${++vSeq}`;
      const vIdx = addNode(vid, {
        id: vid,
        el: spec.el,
        h: spec.h ?? 0,
        virtual: true,
        parentRealId: rootRealId,
        x: null,
        y: null,
        label: spec.el,
      });
      addEdge(parentIdx, vIdx, parentId, vid, spec.order || 1, null, true);
      if (spec.children?.length) expandChildren(vIdx, vid, spec.children);
    }
  };

  for (let i = 0; i < realCount; i++) {
    const a = atoms[i];
    const parsed = parseSimpleAtomLabel(a.label, a.el, rawOrderSum[i]);
    addNode(a.id, {
      id: a.id,
      el: parsed.el,
      h: parsed.h,
      virtual: false,
      parentRealId: a.id,
      condensed: parsed.condensed,
      x: Number.isFinite(a.x) ? a.x : null,
      y: Number.isFinite(a.y) ? a.y : null,
      label: cleanLabel(a.label),
      num: a.num ?? null,
    });
  }
  for (let i = 0; i < rawBonds.length; i++) {
    const b = rawBonds[i];
    addEdge(b.ui, b.vi, b.a, b.b, b.order, b.stereo, false);
  }
  for (let i = 0; i < realCount; i++) {
    const node = nodesArr[i];
    if (node.condensed?.attach?.length) {
      expandChildren(i, node.id, node.condensed.attach);
    }
  }

  const N = nodesArr.length;
  for (let i = 0; i < N; i++) {
    const node = nodesArr[i];
    const edges = adjIdx[i];
    let sum = 0;
    for (let k = 0; k < edges.length; k++) sum += edges[k].order;
    node.bondOrderSum = sum;
    node.degree = edges.length;
  }

  // Find all simple rings of size 3..8 using 2-core pruning + integer recursive DFS.
  // Requiring startIdx = min vertex and path[1] < path[len-1] visits every cycle exactly once (zero canonicalCycle!).
  const coreDeg = new Int32Array(N);
  const peelQ = new Int32Array(N);
  let pHead = 0, pTail = 0;
  for (let i = 0; i < N; i++) {
    coreDeg[i] = adjIdx[i].length;
    if (coreDeg[i] < 2) peelQ[pTail++] = i;
  }
  while (pHead < pTail) {
    const u = peelQ[pHead++];
    const edges = adjIdx[u];
    for (let k = 0; k < edges.length; k++) {
      const v = edges[k].toIdx;
      if (--coreDeg[v] === 1) peelQ[pTail++] = v;
    }
  }

  const rings = [];
  const ringsIdx = [];
  const pathBuf = new Int32Array(8);
  const inPath = new Uint8Array(N);

  function dfsRings(startIdx, u, len) {
    const edges = adjIdx[u];
    for (let k = 0; k < edges.length; k++) {
      const v = edges[k].toIdx;
      if (v === startIdx) {
        if (len >= 3 && pathBuf[1] < pathBuf[len - 1]) {
          const rIdx = new Int32Array(len);
          const rIds = new Array(len);
          for (let p = 0; p < len; p++) {
            rIdx[p] = pathBuf[p];
            rIds[p] = idxToId[pathBuf[p]];
          }
          ringsIdx.push(rIdx);
          rings.push(rIds);
        }
      } else if (len < 8 && v > startIdx && coreDeg[v] >= 2 && !inPath[v]) {
        pathBuf[len] = v;
        inPath[v] = 1;
        dfsRings(startIdx, v, len + 1);
        inPath[v] = 0;
      }
    }
  }

  for (let s = 0; s < N; s++) {
    if (coreDeg[s] < 2) continue;
    pathBuf[0] = s;
    inPath[s] = 1;
    dfsRings(s, s, 1);
    inPath[s] = 0;
  }

  // Detect aromatic rings:
  // 1) Explicit stereo === 'aromatic' or order === 1.5
  // 2) 6-membered rings with alternating 1/2 bonds (benzene, pyridine, naphthalene, indole 6-ring)
  // 3) 5-membered Hückel heteroaromatic rings (2 double bonds + 1 lone-pair donor N/O/S)
  const aromEdges = new Set();
  const aromAtoms = new Set();
  const aromAtomsArr = new Uint8Array(N);
  const aromRings = [];
  const ringAtomsArr = new Uint8Array(N);
  const atomRings = new Map();
  const atomRingsArr = new Array(N);
  for (let i = 0; i < N; i++) {
    const arr = [];
    atomRingsArr[i] = arr;
    atomRings.set(idxToId[i], arr);
  }

  for (let ri = 0; ri < rings.length; ri++) {
    const ring = rings[ri];
    const rIdx = ringsIdx[ri];
    for (let k = 0; k < rIdx.length; k++) {
      ringAtomsArr[rIdx[k]] = 1;
      atomRingsArr[rIdx[k]].push(ring);
    }
  }

  const markEdgeAromIdx = (ui, vi) => {
    aromAtomsArr[ui] = 1;
    aromAtomsArr[vi] = 1;
    aromAtoms.add(idxToId[ui]);
    aromAtoms.add(idxToId[vi]);
    aromEdges.add(edgeKey(idxToId[ui], idxToId[vi]));
    const eu = adjIdx[ui];
    for (let k = 0; k < eu.length; k++) {
      if (eu[k].toIdx === vi) {
        eu[k].arom = true;
        break;
      }
    }
    const ev = adjIdx[vi];
    for (let k = 0; k < ev.length; k++) {
      if (ev[k].toIdx === ui) {
        ev[k].arom = true;
        break;
      }
    }
  };

  const findEdgeIdx = (ui, vi) => {
    const eu = adjIdx[ui];
    for (let k = 0; k < eu.length; k++) {
      if (eu[k].toIdx === vi) return eu[k];
    }
    return null;
  };

  for (let u = 0; u < N; u++) {
    const eu = adjIdx[u];
    for (let k = 0; k < eu.length; k++) {
      const e = eu[k];
      if (e.arom && u < e.toIdx) {
        aromAtomsArr[u] = 1;
        aromAtomsArr[e.toIdx] = 1;
        aromAtoms.add(idxToId[u]);
        aromAtoms.add(e.to);
        aromEdges.add(edgeKey(idxToId[u], e.to));
      }
    }
  }

  // Pass 1: 6-membered Kekulé aromatic rings.
  const ord6 = new Float64Array(6);
  for (let ri = 0; ri < ringsIdx.length; ri++) {
    const rIdx = ringsIdx[ri];
    if (rIdx.length !== 6) continue;
    let allArom = true;
    let alt1 = true;
    let alt2 = true;
    for (let i = 0; i < 6; i++) {
      const e = findEdgeIdx(rIdx[i], rIdx[(i + 1) % 6]);
      const o = e.arom ? 1.5 : e.order;
      ord6[i] = o;
      if (o !== 1.5) allArom = false;
      const exp1 = i % 2 === 0 ? 1 : 2;
      const exp2 = i % 2 === 0 ? 2 : 1;
      if (o !== exp1 && o !== 1.5) alt1 = false;
      if (o !== exp2 && o !== 1.5) alt2 = false;
    }
    if (allArom || alt1 || alt2) {
      let hasHetero = false;
      for (let i = 0; i < 6; i++) {
        if (nodesArr[rIdx[i]].el !== 'C') {
          hasHetero = true;
          break;
        }
      }
      aromRings.push({ type: hasHetero ? 'hetero6' : 'benzene', atoms: rings[ri] });
      for (let i = 0; i < 6; i++) markEdgeAromIdx(rIdx[i], rIdx[(i + 1) % 6]);
    }
  }

  // Pass 2: 5-membered heteroaromatic rings (pyrrole, indole 5-ring, furan, thiophene, imidazole, etc.).
  const usedPi = new Uint8Array(N);
  for (let ri = 0; ri < ringsIdx.length; ri++) {
    const rIdx = ringsIdx[ri];
    if (rIdx.length !== 5) continue;
    let piElectrons = 0;
    let doubleCount = 0;
    let donorCount = 0;
    let allSp2OrDonor = true;
    for (let i = 0; i < 5; i++) usedPi[rIdx[i]] = 0;
    for (let i = 0; i < 5; i++) {
      const u = rIdx[i], v = rIdx[(i + 1) % 5];
      const e = findEdgeIdx(u, v);
      if (e.order === 2 || e.arom) {
        if (!usedPi[u] && !usedPi[v]) {
          doubleCount++;
          piElectrons += 2;
          usedPi[u] = 1;
          usedPi[v] = 1;
        }
      }
    }
    for (let i = 0; i < 5; i++) {
      const u = rIdx[i];
      if (usedPi[u]) continue;
      const n = nodesArr[u];
      if (n.el === 'O' || n.el === 'S' || (n.el === 'N' && n.degree <= 3)) {
        donorCount++;
        piElectrons += 2;
      } else {
        allSp2OrDonor = false;
      }
    }
    if (allSp2OrDonor && doubleCount === 2 && donorCount === 1 && piElectrons === 6) {
      aromRings.push({ type: 'hetero5', atoms: rings[ri] });
      for (let i = 0; i < 5; i++) markEdgeAromIdx(rIdx[i], rIdx[(i + 1) % 5]);
    }
  }

  // Detect fused indole systems (aromatic 6-ring sharing 2 atoms with aromatic 5-ring containing 1 N).
  const indoleAtomRole = new Map();
  for (let ri = 0; ri < aromRings.length; ri++) {
    const r5 = aromRings[ri];
    if (r5.type !== 'hetero5') continue;
    const nAtom = r5.atoms.find(id => nodes.get(id).el === 'N');
    if (!nAtom) continue;
    const r6 = aromRings.find(
      r => r.type === 'benzene' && r.atoms.filter(id => r5.atoms.includes(id)).length === 2
    );
    if (!r6) continue;
    const shared = r5.atoms.filter(id => r6.atoms.includes(id));
    const c7a = shared.find(id => bondMap.has(edgeKey(id, nAtom)));
    const c3a = shared.find(id => id !== c7a);
    if (!c7a || !c3a) continue;
    const c2 = r5.atoms.find(id => id !== nAtom && id !== c7a && bondMap.has(edgeKey(id, nAtom)));
    const c3 = r5.atoms.find(id => id !== nAtom && id !== c7a && id !== c3a && id !== c2);
    const c4 = r6.atoms.find(id => id !== c7a && id !== c3a && bondMap.has(edgeKey(id, c3a)));
    const c5 = r6.atoms.find(id => id !== c3a && id !== c4 && bondMap.has(edgeKey(id, c4)));
    const c6 = r6.atoms.find(id => id !== c4 && id !== c5 && bondMap.has(edgeKey(id, c5)));
    const c7 = r6.atoms.find(id => id !== c5 && id !== c6 && id !== c3a && id !== c4 && id !== c7a);
    const system = { N1: nAtom, C2: c2, C3: c3, C3a: c3a, C4: c4, C5: c5, C6: c6, C7: c7, C7a: c7a };
    for (const [role, id] of Object.entries(system)) {
      if (id) indoleAtomRole.set(id, { role, system });
    }
  }

  // Hybridization + precomputed Bremser symbols/ranks on every node and edge.
  for (let i = 0; i < N; i++) {
    const node = nodesArr[i];
    const edges = adjIdx[i];
    let hasTriple = false;
    let doubleCount = 0;
    for (let k = 0; k < edges.length; k++) {
      const e = edges[k];
      if (e.arom) {
        e.bondSym = '*';
        e.bondRank = 3;
      } else if (e.order === 3) {
        hasTriple = true;
        e.bondSym = '%';
        e.bondRank = 1;
      } else if (e.order === 2) {
        doubleCount++;
        e.bondSym = '=';
        e.bondRank = 2;
      } else {
        e.bondSym = '';
        e.bondRank = 4;
      }
    }
    const isArom = aromAtomsArr[i] === 1;
    if (hasTriple || doubleCount >= 2) node.hybridization = 'sp';
    else if (isArom || doubleCount === 1) node.hybridization = 'sp2';
    else node.hybridization = 'sp3';
    node.aromatic = isArom;
    node.inRing = ringAtomsArr[i] === 1;
    const myR = atomRingsArr[i];
    if (myR.length === 0) node.ringSizes = [];
    else if (myR.length === 1) node.ringSizes = [myR[0].length];
    else {
      const sizes = new Array(myR.length);
      for (let k = 0; k < myR.length; k++) sizes[k] = myR[k].length;
      sizes.sort((a, b) => a - b);
      node.ringSizes = sizes;
    }
    const bSym = BREMSER_ATOM_SYMBOL[node.el] || node.el;
    node.bremserSym = bSym;
    node.bremserRank = BREMSER_ATOM_RANK[bSym] ?? 99;
    node.isH = node.el === 'H';
  }

  // Weisfeiler-Lehman (1-WL) symmetry orbits (aromatic-invariant) with Int32Array + early convergence.
  let colors = new Int32Array(N);
  let nextColors = new Int32Array(N);
  const initPalette = new Map();
  let numColors = 0;
  for (let i = 0; i < N; i++) {
    const n = nodesArr[i];
    const sig = `${n.el}|H${n.h}|D${n.degree}|${n.hybridization}|A${n.aromatic ? 1 : 0}`;
    let c = initPalette.get(sig);
    if (c === undefined) {
      c = numColors++;
      initPalette.set(sig, c);
    }
    colors[i] = c;
  }

  const rounds = Math.min(8, Math.max(4, N));
  const nbrCodeBuf = [];
  for (let r = 0; r < rounds; r++) {
    if (numColors === N) break;
    const palette = new Map();
    let nextNumColors = 0;
    for (let i = 0; i < N; i++) {
      const edges = adjIdx[i];
      const deg = edges.length;
      let sig;
      if (deg === 0) {
        sig = String(colors[i]);
      } else {
        nbrCodeBuf.length = deg;
        for (let k = 0; k < deg; k++) {
          const e = edges[k];
          const bCode = e.arom ? 2 : e.order === 1 ? 1 : e.order === 2 ? 3 : e.order === 3 ? 4 : 5 + e.order;
          nbrCodeBuf[k] = bCode * 65536 + colors[e.toIdx];
        }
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
  const symmetryOrbits = [];
  for (let i = 0; i < realCount; i++) {
    const col = colors[i];
    let grp = orbitsByColor[col];
    if (!grp) {
      grp = [];
      orbitsByColor[col] = grp;
      symmetryOrbits.push(grp);
    }
    grp.push(idxToId[i]);
  }

  const g = {
    _fp: fp,
    realCount,
    idToIdx,
    idxToId,
    nodesArr,
    adjIdx,
    nodes,
    adj,
    bondMap,
    bondMeta,
    rings,
    aromEdges,
    aromAtoms,
    aromRings,
    atomRings,
    indoleAtomRole,
    _distMat: null,
    _hoseCache: new Map(),
    symmetryOrbits,
  };
  graphCache.set(fp, g);
  return g;
}

// ---------- 2. Bremser HOSE Code Generator ----------
// Reference: W. Bremser, Anal. Chim. Acta 1978, 103, 355–365.
const BREMSER_ATOM_SYMBOL = {
  C: 'C',
  O: 'O',
  N: 'N',
  S: 'S',
  P: 'P',
  Si: 'Q',
  B: 'B',
  F: 'F',
  Cl: 'X',
  Br: 'Y',
  I: 'I',
  H: 'H',
};

const BREMSER_ATOM_RANK = {
  C: 1,
  O: 2,
  N: 3,
  S: 4,
  P: 5,
  Q: 6,
  B: 7,
  F: 8,
  X: 9,
  Y: 10,
  I: 11,
  H: 12,
};

function bremserCoord(node) {
  if (node.el === 'C') {
    if (node.hybridization === 'sp') return 2;
    if (node.hybridization === 'sp2') return 3;
    return 4;
  }
  return Math.max(1, node.degree + (node.h || 0));
}

function canonicalSubtreeKeyIdx(nodesArr, adjIdx, uIdx, parentIdx, depthLeft, visBase, visLimit) {
  const sym = nodesArr[uIdx].bremserSym;
  if (depthLeft <= 0) return sym;
  const edges = adjIdx[uIdx];
  const children = [];
  for (let k = 0; k < edges.length; k++) {
    const e = edges[k];
    const v = e.toIdx;
    if (v === parentIdx) continue;
    if (nodesArr[v].isH) continue;
    const vs = hoseVisSphere[v];
    if ((vs >= visBase && vs < visLimit) || hoseDfsVis[v]) {
      children.push(e.bondSym + '&');
    } else {
      hoseDfsVis[v] = 1;
      const sub = canonicalSubtreeKeyIdx(nodesArr, adjIdx, v, uIdx, depthLeft - 1, visBase, visLimit);
      hoseDfsVis[v] = 0;
      children.push(e.bondSym + sub);
    }
  }
  if (children.length > 1) children.sort();
  return `${sym}(${children.join(',')})`;
}

function generateHoseCodeDetailsRaw(g, atomIdx, spheresCount) {
  const cacheKey = (atomIdx << 4) | spheresCount;
  const cached = g._hoseCache.get(cacheKey);
  if (cached) return cached;

  const nodesArr = g.nodesArr;
  const adjIdx = g.adjIdx;
  const N = nodesArr.length;
  const focus = nodesArr[atomIdx];
  const focusPrefix = `${focus.bremserSym}-${bremserCoord(focus)};`;

  const visBase = allocHoseStamp(N);
  hoseVisSphere[atomIdx] = visBase;
  const sphereStrings = new Array(spheresCount);

  let frontier = [{ idx: atomIdx, parentIdx: -1, isClosure: false }];

  for (let s = 1; s <= spheresCount; s++) {
    const visLimit = visBase + s;
    const nextFrontier = [];
    const groupTexts = new Array(frontier.length);
    const tieDepth = spheresCount - s + 1 > 1 ? spheresCount - s + 1 : 1;

    for (let fi = 0; fi < frontier.length; fi++) {
      const parentEntry = frontier[fi];
      if (parentEntry.isClosure) {
        groupTexts[fi] = '';
        continue;
      }
      const uIdx = parentEntry.idx;
      const parentIdx = parentEntry.parentIdx;
      const edges = adjIdx[uIdx];
      const entries = [];

      for (let k = 0; k < edges.length; k++) {
        const e = edges[k];
        const vIdx = e.toIdx;
        if (vIdx === parentIdx) continue;
        const target = nodesArr[vIdx];
        if (target.isH) continue;
        const vs = hoseVisSphere[vIdx];
        if (vs >= visBase && vs < visLimit) {
          entries.push({
            idx: vIdx,
            bondSym: e.bondSym,
            bondRank: e.bondRank,
            atomRank: 99,
            isClosure: true,
            tieKey: e.bondSym + '&',
            token: e.bondSym + '&',
          });
        } else {
          entries.push({
            idx: vIdx,
            bondSym: e.bondSym,
            bondRank: e.bondRank,
            atomRank: target.bremserRank,
            isClosure: false,
            tieKey: null, // Computed lazily ONLY when two non-closure siblings tie on (bondRank, atomRank)
            token: e.bondSym + target.bremserSym,
          });
        }
      }

      if (entries.length > 1) {
        entries.sort((a, b) => {
          if (a.isClosure !== b.isClosure) return a.isClosure ? 1 : -1;
          const br = a.bondRank - b.bondRank;
          if (br !== 0) return br;
          const ar = a.atomRank - b.atomRank;
          if (ar !== 0) return ar;
          if (a.tieKey === null) {
            hoseDfsVis[a.idx] = 1;
            a.tieKey = canonicalSubtreeKeyIdx(nodesArr, adjIdx, a.idx, uIdx, tieDepth, visBase, visLimit);
            hoseDfsVis[a.idx] = 0;
          }
          if (b.tieKey === null) {
            hoseDfsVis[b.idx] = 1;
            b.tieKey = canonicalSubtreeKeyIdx(nodesArr, adjIdx, b.idx, uIdx, tieDepth, visBase, visLimit);
            hoseDfsVis[b.idx] = 0;
          }
          return a.tieKey < b.tieKey ? -1 : a.tieKey > b.tieKey ? 1 : 0;
        });
      }

      // Detect ring closures between two siblings entering the same atom in this sphere.
      let branchStr = '';
      for (let ei = 0; ei < entries.length; ei++) {
        const ent = entries[ei];
        if (!ent.isClosure && hoseVisSphere[ent.idx] >= visBase) {
          branchStr += ent.bondSym + '&';
          nextFrontier.push({ idx: ent.idx, parentIdx: uIdx, isClosure: true });
        } else {
          branchStr += ent.token;
          if (!ent.isClosure) hoseVisSphere[ent.idx] = visLimit;
          nextFrontier.push({ idx: ent.idx, parentIdx: uIdx, isClosure: ent.isClosure });
        }
      }
      groupTexts[fi] = branchStr;
    }

    sphereStrings[s - 1] = s === 1 ? groupTexts[0] || '' : groupTexts.join(',');
    frontier = nextFrontier;
  }

  const s1 = sphereStrings[0] || '';
  const tail = spheresCount > 1 ? sphereStrings.slice(1).join('/') : '';
  const code = tail ? `${focusPrefix}${s1}(${tail})` : `${focusPrefix}${s1}()`;

  const result = {
    atomId: focus.id,
    code,
    focus: focusPrefix,
    spheres: sphereStrings,
    element: focus.el,
    hybridization: focus.hybridization,
    aromatic: focus.aromatic,
    inRing: focus.inRing,
    ringSizes: focus.ringSizes,
    hCount: focus.h,
  };
  g._hoseCache.set(cacheKey, result);
  return result;
}

export function generateHoseCodeDetails(molecule, atomId, maxSphere = 4) {
  const g = molecule && molecule.nodes ? molecule : buildChemicalGraph(molecule);
  const atomIdx = g ? g.idToIdx.get(atomId) : undefined;
  if (atomIdx === undefined) {
    throw new Error(`Unknown atomId "${atomId}" in molecule`);
  }
  const spheresCount = Math.max(1, Math.min(6, Math.floor(maxSphere)));
  const raw = generateHoseCodeDetailsRaw(g, atomIdx, spheresCount);
  return {
    ...raw,
    spheres: raw.spheres.slice(),
    ringSizes: raw.ringSizes.slice(),
  };
}

export function generateHoseCode(molecule, atomId, maxSphere = 4) {
  const g = molecule && molecule.nodes ? molecule : buildChemicalGraph(molecule);
  const atomIdx = g ? g.idToIdx.get(atomId) : undefined;
  if (atomIdx === undefined) {
    throw new Error(`Unknown atomId "${atomId}" in molecule`);
  }
  const spheresCount = Math.max(1, Math.min(6, Math.floor(maxSphere)));
  return generateHoseCodeDetailsRaw(g, atomIdx, spheresCount).code;
}

export function generateAllHoseCodes(molecule, maxSphere = 4) {
  const fp = moleculeFingerprint(molecule);
  if (!fp) return {};
  const spheresCount = Math.max(1, Math.min(6, Math.floor(maxSphere)));
  const cacheKey = fp + '\x1c' + spheresCount;
  const cached = hoseAllCache.get(cacheKey);
  if (cached) return { ...cached };

  const g = buildChemicalGraph(molecule, fp);
  if (!g) return {};
  const out = {};
  const realCount = g.realCount;
  const idxToId = g.idxToId;
  for (let i = 0; i < realCount; i++) {
    out[idxToId[i]] = generateHoseCodeDetailsRaw(g, i, spheresCount).code;
  }
  hoseAllCache.set(cacheKey, out);
  return { ...out };
}

// ---------- 3. Functional Group & Substituent Classifier ----------
function classifySubstituent(g, attachId, ringAtomId) {
  const n = g.nodes.get(attachId);
  if (!n) return { kind: 'H', label: 'H' };
  const others = (g.adj.get(attachId) || []).filter(e => e.to !== ringAtomId);

  if (n.el === 'O') {
    if (others.length === 0) return { kind: 'OH', label: '-OH' };
    const child = g.nodes.get(others[0].to);
    if (child?.el === 'C') {
      const cEdges = (g.adj.get(child.id) || []).filter(e => e.to !== attachId);
      if (cEdges.some(e => e.order === 2 && g.nodes.get(e.to)?.el === 'O')) {
        return { kind: 'OCOCH3', label: '-OC(=O)R' };
      }
      if (child.aromatic) return { kind: 'OAr', label: '-OAr' };
      if (child.h === 3) return { kind: 'OCH3', label: '-OCH3' };
      return { kind: 'OR', label: '-OR' };
    }
    return { kind: 'OR', label: '-OR' };
  }

  if (n.el === 'N') {
    const hasDoubleO = others.some(e => e.order === 2 && g.nodes.get(e.to)?.el === 'O');
    if (hasDoubleO) return { kind: 'NO2', label: '-NO2' };
    const hasCarbonyl = others.some(e => {
      const c = g.nodes.get(e.to);
      if (c?.el !== 'C') return false;
      return (g.adj.get(c.id) || []).some(ce => ce.order === 2 && g.nodes.get(ce.to)?.el === 'O');
    });
    if (hasCarbonyl) return { kind: 'NHCOR', label: '-NHC(=O)R' };
    if (others.length === 0) return { kind: 'NH2', label: '-NH2' };
    return { kind: 'NR2', label: '-NR2' };
  }

  if (n.el === 'F' || n.el === 'Cl' || n.el === 'Br' || n.el === 'I') {
    return { kind: n.el, label: `-${n.el}` };
  }
  if (n.el === 'S') return { kind: 'SR', label: '-SR' };

  if (n.el === 'C') {
    const dblO = others.some(e => e.order === 2 && g.nodes.get(e.to)?.el === 'O');
    const trpN = others.some(e => e.order === 3 && g.nodes.get(e.to)?.el === 'N');
    if (trpN) return { kind: 'CN', label: '-CN' };
    if (dblO) {
      const singleO = others.find(e => e.order === 1 && g.nodes.get(e.to)?.el === 'O');
      const singleN = others.find(e => e.order === 1 && g.nodes.get(e.to)?.el === 'N');
      if (singleO) {
        const oNode = g.nodes.get(singleO.to);
        const oOthers = (g.adj.get(oNode.id) || []).filter(e => e.to !== attachId);
        return oOthers.length === 0 ? { kind: 'COOH', label: '-COOH' } : { kind: 'COOR', label: '-COOR' };
      }
      if (singleN) return { kind: 'CONHR', label: '-CONHR' };
      if (n.h >= 1) return { kind: 'CHO', label: '-CHO' };
      return { kind: 'COR', label: '-COR' };
    }
    if (others.filter(e => g.nodes.get(e.to)?.el === 'F').length === 3) {
      return { kind: 'CF3', label: '-CF3' };
    }
    if (n.aromatic) return { kind: 'Ph', label: '-Ar' };
    if (others.some(e => e.order === 2 && g.nodes.get(e.to)?.el === 'C')) {
      return { kind: 'vinyl', label: '-CH=CH2' };
    }
    // Check for α-carboxy / α-alkenyl alkyl substituents on benzene/alkene
    if (n.h === 3) return { kind: 'CH3', label: '-CH3' };
    if (n.h === 2) {
      const hasVinyl = others.some(e => {
        const c = g.nodes.get(e.to);
        return c?.el === 'C' && (g.adj.get(c.id) || []).some(ce => ce.order === 2 && g.nodes.get(ce.to)?.el === 'C');
      });
      if (hasVinyl) return { kind: 'allyl', label: '-CH2CH=CH2' };
      const hasCOOH = others.some(e => isCarboxylCarbon(g, e.to));
      if (hasCOOH) return { kind: 'CH2COOH', label: '-CH2COOH' };
      return { kind: 'CH2R', label: '-CH2R' };
    }
    if (n.h === 1) {
      const hasCOOH = others.some(e => isCarboxylCarbon(g, e.to));
      if (hasCOOH) return { kind: 'CHMeCOOH', label: '-CH(R)COOH' };
      return { kind: 'CHR2', label: '-CHR2' };
    }
    return { kind: 'CR3', label: '-CR3' };
  }

  return { kind: 'R', label: `-${n.el}` };
}

function isCarbonylCarbon(g, id) {
  const n = g.nodes.get(id);
  if (!n || n.el !== 'C') return false;
  return (g.adj.get(id) || []).some(e => e.order === 2 && g.nodes.get(e.to)?.el === 'O');
}

function isCarboxylCarbon(g, id) {
  if (!isCarbonylCarbon(g, id)) return false;
  return (g.adj.get(id) || []).some(e => e.order === 1 && g.nodes.get(e.to)?.el === 'O');
}

function classifyCarbonyl(g, id) {
  const edges = g.adj.get(id) || [];
  const nonOxo = edges.filter(e => !(e.order === 2 && g.nodes.get(e.to)?.el === 'O'));
  const singleO = nonOxo.find(e => e.order === 1 && g.nodes.get(e.to)?.el === 'O');
  const singleN = nonOxo.find(e => e.order === 1 && g.nodes.get(e.to)?.el === 'N');
  const n = g.nodes.get(id);
  if (singleO) {
    const oOthers = (g.adj.get(singleO.to) || []).filter(e => e.to !== id);
    return oOthers.length === 0 ? 'COOH' : 'COOR';
  }
  if (singleN) return 'CONHR';
  if (n.h >= 1) return 'CHO';
  return 'COR';
}

// Detect geometric cis/trans relationship between substituent R1 (on C_a) and R2 (on C_b)
// across a C_a = C_b double bond using explicit stereo tag or 2D (x, y) coordinates.
function determineAlkeneRelation(g, cA, cB, subA, subB) {
  const meta = g.bondMeta.get(edgeKey(cA, cB));
  if (meta?.stereo === 'E' || meta?.stereo === 'trans') return 'trans';
  if (meta?.stereo === 'Z' || meta?.stereo === 'cis') return 'cis';
  const a = g.nodes.get(cA),
    b = g.nodes.get(cB),
    r1 = g.nodes.get(subA),
    r2 = g.nodes.get(subB);
  if (
    !a || !b || !r1 || !r2 ||
    a.x === null || b.x === null || r1.x === null || r2.x === null
  ) {
    return 'trans'; // default lowest-energy E assumption when 2D coords absent
  }
  const vx = b.x - a.x,
    vy = b.y - a.y;
  const s1 = vx * (r1.y - a.y) - vy * (r1.x - a.x);
  const s2 = vx * (r2.y - b.y) - vy * (r2.x - b.x);
  if (Math.abs(s1) < 1e-6 || Math.abs(s2) < 1e-6) return 'trans';
  return s1 * s2 > 0 ? 'cis' : 'trans';
}

// ---------- 4. Empirical ¹³C & ¹H Chemical Shift Predictor ----------
// Pretsch / Clerc substituted benzene ¹³C increments: [ipso, ortho, meta, para]
const C13_BENZENE_INC = {
  H: [0, 0, 0, 0],
  CH3: [9.3, 0.7, -0.1, -2.9],
  CH2R: [13.9, 0.3, -0.1, -2.6],
  allyl: [11.5, 0.2, 0.0, -2.5],
  CH2COOH: [5.5, 0.8, 0.1, -1.6],
  CHMeCOOH: [11.5, -0.9, 0.5, -1.3],
  CHR2: [20.1, -2.0, 0.0, -2.5],
  CR3: [22.4, -3.1, -0.4, -3.2],
  vinyl: [9.5, -2.0, 0.2, -0.5],
  Ph: [13.1, -1.1, 0.4, -1.2],
  OH: [26.9, -12.7, 1.4, -7.3],
  OCH3: [31.4, -14.4, 1.0, -7.7],
  OR: [30.5, -14.0, 1.0, -7.6],
  OAr: [29.0, -9.6, 1.4, -5.3],
  OCOCH3: [22.4, -7.1, 0.4, -3.2],
  CHO: [8.2, 1.2, 0.5, 5.8],
  COR: [8.9, 0.1, -0.1, 4.4],
  COOH: [2.1, 1.5, 0.0, 5.1],
  COOR: [2.0, 1.2, -0.1, 4.3],
  CONHR: [5.0, -1.2, 0.0, 3.4],
  CN: [-15.4, 3.6, 0.6, 3.9],
  NO2: [19.9, -4.9, 0.9, 6.1],
  NH2: [18.0, -13.3, 0.9, -9.8],
  NR2: [22.4, -15.7, 0.8, -11.8],
  NHCOR: [11.1, -9.9, 0.2, -5.6],
  F: [34.8, -12.9, 1.4, -4.5],
  Cl: [6.2, 0.4, 1.3, -1.9],
  Br: [-5.5, 3.4, 1.7, -1.6],
  I: [-34.1, 8.7, 1.4, -1.4],
  CF3: [2.5, -3.2, 0.3, 3.3],
  SR: [10.2, -1.8, 0.4, -3.6],
  R: [12.0, 0.0, 0.0, -2.5],
};

// Pretsch substituted benzene ¹H increments: [ortho, meta, para]
const H1_BENZENE_INC = {
  H: [0, 0, 0],
  CH3: [-0.2, -0.12, -0.22],
  CH2R: [-0.14, -0.06, -0.17],
  allyl: [-0.14, -0.06, -0.17],
  CH2COOH: [-0.02, 0.0, -0.08],
  CHMeCOOH: [0.02, 0.02, -0.05],
  CHR2: [-0.1, -0.05, -0.15],
  CR3: [0.02, -0.08, -0.21],
  vinyl: [0.06, -0.03, -0.1],
  Ph: [0.37, 0.2, 0.1],
  OH: [-0.56, -0.12, -0.45],
  OCH3: [-0.48, -0.09, -0.44],
  OR: [-0.46, -0.1, -0.43],
  OAr: [-0.29, -0.05, -0.23],
  OCOCH3: [-0.25, 0.03, -0.13],
  CHO: [0.56, 0.22, 0.29],
  COR: [0.62, 0.14, 0.21],
  COOH: [0.85, 0.18, 0.27],
  COOR: [0.71, 0.11, 0.21],
  CONHR: [0.61, 0.1, 0.17],
  CN: [0.36, 0.18, 0.28],
  NO2: [0.95, 0.26, 0.38],
  NH2: [-0.75, -0.25, -0.65],
  NR2: [-0.66, -0.18, -0.67],
  NHCOR: [0.12, -0.07, -0.28],
  F: [-0.29, -0.02, -0.23],
  Cl: [0.03, -0.02, -0.09],
  Br: [0.18, -0.08, -0.04],
  I: [0.39, -0.21, 0.0],
  CF3: [0.32, 0.14, 0.2],
  SR: [-0.08, -0.16, -0.22],
  R: [-0.14, -0.06, -0.17],
};

// Pascual-Meier-Simon vinylic ¹H increments: [Z_gem, Z_cis, Z_trans] (base 5.25 ppm)
const H1_ALKENE_INC = {
  H: [0, 0, 0],
  CH3: [0.45, -0.22, -0.28],
  CH2R: [0.45, -0.22, -0.28],
  allyl: [0.45, -0.22, -0.28],
  CHR2: [0.45, -0.22, -0.28],
  CR3: [0.45, -0.22, -0.28],
  R: [0.45, -0.22, -0.28],
  Ph: [1.38, 0.36, -0.07],
  vinyl: [1.0, -0.09, -0.23],
  OR: [1.22, -1.07, -1.21],
  OCH3: [1.22, -1.07, -1.21],
  OCOCH3: [2.11, -0.35, -0.64],
  COOR: [0.8, 0.98, 0.32],
  COOH: [0.97, 1.41, 0.71],
  CHO: [1.02, 0.95, 1.17],
  COR: [1.1, 1.12, 0.87],
  CONHR: [1.37, 0.98, 0.46],
  CN: [0.27, 0.75, 0.55],
  Cl: [1.08, 0.18, 0.13],
  Br: [1.07, 0.45, 0.55],
  F: [1.54, -0.4, -1.02],
  NR2: [0.8, -1.26, -1.21],
  SR: [1.11, -0.29, -0.13],
};

const DONOR_GROUPS = new Set(['OH', 'OCH3', 'OR', 'NH2', 'NR2', 'OAr']);
const ACCEPTOR_GROUPS = new Set(['CHO', 'COR', 'COOH', 'COOR', 'NO2', 'CN']);

function predictBenzeneAtom(g, atomId, ring) {
  const idx = ring.indexOf(atomId);
  // Collect substituents on all 6 ring positions.
  const subs = ring.map(rid => {
    const ext = (g.adj.get(rid) || []).filter(e => !ring.includes(e.to) && g.nodes.get(e.to)?.el !== 'H');
    if (!ext.length) return { rid, kind: 'H', label: 'H', targetId: null };
    const info = classifySubstituent(g, ext[0].to, rid);
    return { rid, ...info, targetId: ext[0].to };
  });

  // Ring step distance (0 = ipso, 1 = ortho, 2 = meta, 3 = para).
  const stepDist = (i, j) => {
    const d = Math.abs(i - j);
    return Math.min(d, 6 - d);
  };

  let c13 = 128.5;
  const cBreakdown = ['base(benzene) = 128.5'];
  const posName = ['ipso', 'ortho', 'meta', 'para'];

  for (let j = 0; j < 6; j++) {
    const sub = subs[j];
    if (sub.kind === 'H') continue;
    const d = stepDist(idx, j);
    const inc = (C13_BENZENE_INC[sub.kind] || C13_BENZENE_INC.R)[d];
    c13 += inc;
    cBreakdown.push(`${inc >= 0 ? '+' : ''}${inc.toFixed(1)} (${posName[d]} ${sub.label})`);
  }

  // Physical-organic secondary interaction corrections for polysubstituted benzenes:
  const selfSub = subs[idx];
  const oppSub = subs[(idx + 3) % 6];
  const ortho1 = subs[(idx + 1) % 6];
  const ortho2 = subs[(idx + 5) % 6];

  // (a) Para push-pull resonance (donor para to strong π-acceptor):
  if (DONOR_GROUPS.has(selfSub.kind) && ACCEPTOR_GROUPS.has(oppSub.kind)) {
    c13 += 4.2;
    cBreakdown.push(`+4.2 (para push-pull ${selfSub.label}/${oppSub.label})`);
  }
  // (b) Intramolecular H-bond chelation (ortho OH + CHO/COR/COOR):
  const isChelatedOH = (s1, s2) =>
    s1.kind === 'OH' && (s2.kind === 'CHO' || s2.kind === 'COR' || s2.kind === 'COOR');
  if (isChelatedOH(selfSub, ortho1) || isChelatedOH(selfSub, ortho2)) {
    c13 += 6.5;
    cBreakdown.push('+6.5 (ortho OH···O=C chelation)');
  }
  if (
    (selfSub.kind === 'CHO' || selfSub.kind === 'COR' || selfSub.kind === 'COOR') &&
    (ortho1.kind === 'OH' || ortho2.kind === 'OH')
  ) {
    c13 -= 4.0;
    cBreakdown.push('-4.0 (ortho OH···O=C ring-C chelation)');
  }
  // (c) Guaiacol / ortho-OR-OH conformational orientation effect:
  // When an OCH3/OR is ortho to OH, the methyl points away from OH toward the unsubstituted
  // ortho CH, shielding that syn-CH carbon (~ -5.5 ppm) while deshielding the CH ortho to OH (~ +4.0 ppm).
  if (selfSub.kind === 'H') {
    for (const [oPos, oIdx] of [
      [ortho1, (idx + 1) % 6],
      [ortho2, (idx + 5) % 6],
    ]) {
      const farOrtho = subs[(2 * oIdx - idx + 6) % 6];
      if ((oPos.kind === 'OCH3' || oPos.kind === 'OR') && farOrtho.kind === 'OH') {
        c13 -= 5.5;
        cBreakdown.push('-5.5 (syn-OCH3 conformation away from ortho-OH)');
      } else if (oPos.kind === 'OH' && (farOrtho.kind === 'OCH3' || farOrtho.kind === 'OR')) {
        c13 -= 2.2;
        cBreakdown.push('-2.2 (guaiacol ortho-OH shielding)');
      }
    }
    // Slight deshielding on unsubstituted C ortho to CHO & para to OMe when push-pull active
    if (
      (ortho1.kind === 'CHO' || ortho2.kind === 'CHO') &&
      (oppSub.kind === 'OCH3' || oppSub.kind === 'OR') &&
      (ortho1.kind === 'H' || ortho2.kind === 'H')
    ) {
      c13 += 2.6;
      cBreakdown.push('+2.6 (conjugation relief ortho to CHO)');
    }
  }

  let h1Pred = null;
  if (g.nodes.get(atomId).h >= 1) {
    let h1 = 7.27;
    const hBreakdown = ['base(benzene) = 7.27'];
    for (let j = 0; j < 6; j++) {
      const sub = subs[j];
      if (sub.kind === 'H' || j === idx) continue;
      const d = stepDist(idx, j);
      const inc = (H1_BENZENE_INC[sub.kind] || H1_BENZENE_INC.R)[d - 1];
      h1 += inc;
      hBreakdown.push(`${inc >= 0 ? '+' : ''}${inc.toFixed(2)} (${posName[d]} ${sub.label})`);
    }
    // Guaiacol H-bond/conformation effect on aromatic protons:
    for (const [oPos, oIdx] of [
      [ortho1, (idx + 1) % 6],
      [ortho2, (idx + 5) % 6],
    ]) {
      const farOrtho = subs[(2 * oIdx - idx + 6) % 6];
      if (oPos.kind === 'OH' && (farOrtho.kind === 'OCH3' || farOrtho.kind === 'OR')) {
        h1 += 0.21;
        hBreakdown.push('+0.21 (reduced OH shielding due to OH···OR H-bond)');
      } else if ((oPos.kind === 'OCH3' || oPos.kind === 'OR') && farOrtho.kind === 'OH') {
        h1 += 0.16;
        hBreakdown.push('+0.16 (guaiacol syn-OR anisotropy)');
      }
    }
    if ((ortho1.kind === 'CHO' || ortho2.kind === 'CHO') && oppSub.kind === 'OH') {
      h1 += 0.12;
      hBreakdown.push('+0.12 (para-OH/CHO resonance)');
    }
    h1Pred = { shift: +h1.toFixed(2), uncertaintyPpm: 0.22, method: 'Pretsch-aromatic-1H', ruleBreakdown: hBreakdown };
  }

  return {
    c13: { shift: +c13.toFixed(2), uncertaintyPpm: 2.2, method: 'Pretsch-aromatic-13C', ruleBreakdown: cBreakdown },
    h1: h1Pred,
    environment: 'aromatic-benzene',
  };
}

const INDOLE_BASE_C13 = {
  C2: 124.5,
  C3: 102.5,
  C3a: 128.0,
  C4: 120.8,
  C5: 119.9,
  C6: 122.0,
  C7: 111.2,
  C7a: 136.0,
};
const INDOLE_BASE_H1 = {
  C2: 7.21,
  C3: 6.55,
  C4: 7.65,
  C5: 7.11,
  C6: 7.19,
  C7: 7.4,
};

function predictIndoleAtom(g, atomId, indoleInfo) {
  const { role, system } = indoleInfo;
  const node = g.nodes.get(atomId);
  if (node.el === 'N') {
    return {
      c13: null,
      h1: node.h >= 1
        ? {
            shift: 8.4,
            uncertaintyPpm: 1.5,
            method: 'heteroaromatic-NH',
            ruleBreakdown: ['indole N-H exchangeable (8.0–10.5 ppm)'],
            exchangeable: true,
          }
        : null,
      environment: 'indole-NH',
    };
  }
  let c13 = INDOLE_BASE_C13[role] ?? 125.0;
  const cBreakdown = [`base(indole ${role}) = ${c13.toFixed(1)}`];
  let h1 = node.h >= 1 ? (INDOLE_BASE_H1[role] ?? 7.1) : null;
  const hBreakdown = h1 !== null ? [`base(indole ${role}) = ${h1.toFixed(2)}`] : [];

  const indoleIds = new Set(Object.values(system));
  // Check substituents on C3 and benzene ring (C4-C7).
  const ringOrder6 = ['C3a', 'C4', 'C5', 'C6', 'C7', 'C7a'];
  const getSubOn = r => {
    const rid = system[r];
    if (!rid) return null;
    const ext = (g.adj.get(rid) || []).filter(e => !indoleIds.has(e.to) && g.nodes.get(e.to)?.el !== 'H');
    return ext.length ? classifySubstituent(g, ext[0].to, rid) : null;
  };

  // Substituent at C3 (e.g., tryptamine/melatonin chain)
  const subC3 = getSubOn('C3');
  if (subC3) {
    if (role === 'C3') {
      c13 += 11.2;
      cBreakdown.push(`+11.2 (ipso C3 ${subC3.label})`);
    } else if (role === 'C2') {
      c13 -= 0.5;
      cBreakdown.push(`-0.5 (vicinal C3 ${subC3.label})`);
      if (h1 !== null) {
        h1 -= 0.2;
        hBreakdown.push(`-0.20 (vicinal C3 ${subC3.label})`);
      }
    } else if (role === 'C3a') {
      c13 += 0.6;
      cBreakdown.push(`+0.6 (adj C3 ${subC3.label})`);
    }
  }

  // Substituents on benzene ring positions C4..C7
  const myIdx6 = ringOrder6.indexOf(role);
  if (myIdx6 >= 0) {
    for (const pos of ['C4', 'C5', 'C6', 'C7']) {
      const sub = getSubOn(pos);
      if (!sub) continue;
      const jIdx6 = ringOrder6.indexOf(pos);
      const d = Math.min(Math.abs(myIdx6 - jIdx6), 6 - Math.abs(myIdx6 - jIdx6));
      const inc = (C13_BENZENE_INC[sub.kind] || C13_BENZENE_INC.R)[d];
      // Indole C5-OMe shows slightly amplified ipso/ortho shifts and attenuated C7a para shift (next to N1)
      const scale =
        sub.kind === 'OCH3' || sub.kind === 'OR'
          ? d === 0
            ? 1.09
            : d === 1 && role === 'C4'
              ? 1.28
              : d === 1 && role === 'C6'
                ? 0.72
                : d === 3 && role === 'C7a'
                  ? 0.48
                  : 1.0
          : 1.0;
      const adjInc = inc * scale;
      c13 += adjInc;
      cBreakdown.push(`${adjInc >= 0 ? '+' : ''}${adjInc.toFixed(1)} (${pos} ${sub.label})`);
      if (h1 !== null && d > 0) {
        const hInc = (H1_BENZENE_INC[sub.kind] || H1_BENZENE_INC.R)[d - 1];
        h1 += hInc;
        hBreakdown.push(`${hInc >= 0 ? '+' : ''}${hInc.toFixed(2)} (${pos} ${sub.label})`);
      }
    }
  }

  return {
    c13: { shift: +c13.toFixed(2), uncertaintyPpm: 2.5, method: 'Pretsch-indole-13C', ruleBreakdown: cBreakdown },
    h1: h1 !== null
      ? { shift: +h1.toFixed(2), uncertaintyPpm: 0.25, method: 'Pretsch-indole-1H', ruleBreakdown: hBreakdown }
      : null,
    environment: `aromatic-indole-${role}`,
  };
}

function predictHeteroAromaticAtom(g, atomId) {
  const node = g.nodes.get(atomId);
  const myRings = (g.atomRings.get(atomId) || []).filter(r => r.every(id => g.aromAtoms.has(id)));
  const r = myRings[0];
  if (!r) return null;
  if (node.el !== 'C') {
    return {
      c13: null,
      h1: node.h >= 1
        ? {
            shift: 8.5,
            uncertaintyPpm: 1.5,
            method: 'heteroaromatic-NH',
            ruleBreakdown: ['heteroaromatic N-H (8–11 ppm)'],
            exchangeable: true,
          }
        : null,
      environment: 'heteroaromatic-heteroatom',
    };
  }
  const hetero = r.find(id => g.nodes.get(id).el !== 'C');
  const hEl = hetero ? g.nodes.get(hetero).el : 'N';
  const dH = (hetero ? getDist(g, atomId, hetero) : undefined) ?? 2;
  let c13 = 128.0,
    h1 = 7.3;
  if (r.length === 6 && hEl === 'N') {
    c13 = dH === 1 ? 149.9 : dH === 2 ? 123.8 : 135.9;
    h1 = dH === 1 ? 8.62 : dH === 2 ? 7.29 : 7.68;
  } else if (r.length === 5) {
    if (hEl === 'O') {
      c13 = dH === 1 ? 142.8 : 109.6;
      h1 = dH === 1 ? 7.42 : 6.38;
    } else if (hEl === 'S') {
      c13 = dH === 1 ? 125.1 : 126.9;
      h1 = dH === 1 ? 7.32 : 7.1;
    } else {
      c13 = dH === 1 ? 118.5 : 108.2;
      h1 = dH === 1 ? 6.68 : 6.22;
    }
  }
  // Add ipso substituent adjustment if substituted.
  const ext = (g.adj.get(atomId) || []).filter(e => !r.includes(e.to) && g.nodes.get(e.to)?.el !== 'H');
  const cBreakdown = [`base(${r.length}-ring ${hEl}-heteroaromatic, d=${dH}) = ${c13.toFixed(1)}`];
  if (ext.length) {
    const sub = classifySubstituent(g, ext[0].to, atomId);
    const inc = (C13_BENZENE_INC[sub.kind] || C13_BENZENE_INC.R)[0];
    c13 += inc;
    cBreakdown.push(`${inc >= 0 ? '+' : ''}${inc.toFixed(1)} (ipso ${sub.label})`);
  }
  return {
    c13: { shift: +c13.toFixed(2), uncertaintyPpm: 3.0, method: 'Pretsch-heteroaromatic-13C', ruleBreakdown: cBreakdown },
    h1: node.h >= 1
      ? { shift: +h1.toFixed(2), uncertaintyPpm: 0.3, method: 'Pretsch-heteroaromatic-1H', ruleBreakdown: [`base = ${h1.toFixed(2)}`] }
      : null,
    environment: 'heteroaromatic',
  };
}

function predictCarbonylAtom(g, atomId) {
  const node = g.nodes.get(atomId);
  const kind = classifyCarbonyl(g, atomId);
  const edges = g.adj.get(atomId) || [];
  const attachedC = edges
    .filter(e => e.order === 1 && g.nodes.get(e.to)?.el === 'C')
    .map(e => g.nodes.get(e.to));
  const hasAryl = attachedC.some(c => c.aromatic);
  const hasAlkene = attachedC.some(c => !c.aromatic && c.hybridization === 'sp2');
  const in6Ring = node.ringSizes.includes(6);
  const in5Ring = node.ringSizes.includes(5);

  let c13;
  const cBreakdown = [];
  let h1Pred = null;

  if (kind === 'CHO') {
    if (hasAryl) {
      c13 = 191.5;
      cBreakdown.push('base(Ar-CHO) = 191.5');
      // Check aromatic ring for ortho-OH chelation or para-donor
      const arAtom = attachedC.find(c => c.aromatic);
      const ring = g.aromRings.find(r => r.atoms.includes(arAtom.id));
      let hasOrthoOH = false;
      let hasParaDonor = false;
      if (ring && ring.atoms.length === 6) {
        const aIdx = ring.atoms.indexOf(arAtom.id);
        for (const off of [1, 5]) {
          const oid = ring.atoms[(aIdx + off) % 6];
          const ext = (g.adj.get(oid) || []).filter(e => !ring.atoms.includes(e.to));
          if (ext.some(e => classifySubstituent(g, e.to, oid).kind === 'OH')) hasOrthoOH = true;
        }
        const pid = ring.atoms[(aIdx + 3) % 6];
        const pExt = (g.adj.get(pid) || []).filter(e => !ring.atoms.includes(e.to));
        if (pExt.some(e => DONOR_GROUPS.has(classifySubstituent(g, e.to, pid).kind))) hasParaDonor = true;
      }
      if (hasOrthoOH) {
        c13 += 5.0;
        cBreakdown.push('+5.0 (intramolecular ortho-OH H-bond)');
      }
      if (hasParaDonor) {
        c13 -= 0.5;
        cBreakdown.push('-0.5 (para electron donor)');
      }
      const hShift = 9.95 + (hasParaDonor ? -0.12 : 0) + (hasOrthoOH ? -0.05 : 0);
      h1Pred = {
        shift: +hShift.toFixed(2),
        uncertaintyPpm: 0.15,
        method: 'Pretsch-aldehyde-1H',
        ruleBreakdown: [`Ar-CHO = ${hShift.toFixed(2)}`],
      };
    } else if (hasAlkene) {
      c13 = 194.0;
      cBreakdown.push('base(α,β-unsat CHO) = 194.0');
      h1Pred = { shift: 9.55, uncertaintyPpm: 0.2, method: 'Pretsch-aldehyde-1H', ruleBreakdown: ['enals CHO = 9.55'] };
    } else {
      c13 = 202.0;
      cBreakdown.push('base(R-CHO) = 202.0');
      h1Pred = { shift: 9.75, uncertaintyPpm: 0.18, method: 'Pretsch-aldehyde-1H', ruleBreakdown: ['aliphatic CHO = 9.75'] };
    }
  } else if (kind === 'COOH') {
    if (hasAryl || hasAlkene) {
      c13 = 172.0;
      cBreakdown.push('base(conjugated COOH) = 172.0');
    } else {
      c13 = 179.0;
      cBreakdown.push('base(R-COOH) = 179.0');
      const alphaC = attachedC[0];
      if (alphaC) {
        const subCount = (g.adj.get(alphaC.id) || []).filter(e => e.to !== atomId && g.nodes.get(e.to)?.el !== 'H').length;
        if (subCount >= 2) {
          c13 += 2.0;
          cBreakdown.push('+2.0 (α-branched substituent)');
        }
      }
    }
    // If COOH is condensed on this atom, attach the exchangeable acidic proton prediction too.
    if (node.condensed?.exchangeableH === 'COOH') {
      h1Pred = {
        shift: 11.5,
        uncertaintyPpm: 1.2,
        method: 'Pretsch-carboxylic-OH',
        ruleBreakdown: ['COOH exchangeable proton (10.5–12.5 ppm)'],
        exchangeable: true,
      };
    }
  } else if (kind === 'COOR') {
    if (hasAryl || hasAlkene) {
      c13 = 166.8;
      cBreakdown.push('base(α,β-unsat/aryl COOR) = 166.8');
    } else {
      c13 = 173.5;
      cBreakdown.push('base(aliphatic COOR) = 173.5');
    }
  } else if (kind === 'CONHR') {
    if (hasAryl || hasAlkene) {
      c13 = 167.5;
      cBreakdown.push('base(conjugated CONHR) = 167.5');
    } else {
      c13 = 171.5;
      cBreakdown.push('base(aliphatic CONHR) = 171.5');
    }
  } else {
    // Ketone
    if (hasAryl) {
      c13 = attachedC.filter(c => c.aromatic).length >= 2 ? 196.5 : 198.0;
      cBreakdown.push(`base(aryl ketone) = ${c13.toFixed(1)}`);
    } else if (hasAlkene) {
      const alkC = attachedC.find(c => !c.aromatic && c.hybridization === 'sp2');
      const dblPartner = (g.adj.get(alkC.id) || []).find(e => e.order === 2 && g.nodes.get(e.to)?.el === 'C');
      const exocyclic = in6Ring && dblPartner && !g.nodes.get(dblPartner.to).inRing;
      c13 = exocyclic ? 204.0 : 199.0;
      cBreakdown.push(`base(${exocyclic ? 'exocyclic 6-ring enone' : 'enone'}) = ${c13.toFixed(1)}`);
    } else if (in5Ring) {
      c13 = 219.5;
      cBreakdown.push('base(cyclopentanone) = 219.5');
    } else if (in6Ring) {
      c13 = 211.5;
      cBreakdown.push('base(cyclohexanone) = 211.5');
    } else {
      c13 = 208.5;
      cBreakdown.push('base(aliphatic ketone) = 208.5');
    }
  }

  return {
    c13: { shift: +c13.toFixed(2), uncertaintyPpm: 2.5, method: `Pretsch-carbonyl-${kind}`, ruleBreakdown: cBreakdown },
    h1: h1Pred,
    environment: `carbonyl-${kind}`,
  };
}

function predictAlkeneAtom(g, atomId) {
  const node = g.nodes.get(atomId);
  const dblEdge = (g.adj.get(atomId) || []).find(
    e => e.order === 2 && !g.aromEdges.has(edgeKey(atomId, e.to)) && g.nodes.get(e.to)?.el === 'C'
  );
  if (!dblEdge) return null;
  const partnerId = dblEdge.to;

  const ownSubs = (g.adj.get(atomId) || [])
    .filter(e => e.to !== partnerId && g.nodes.get(e.to)?.el !== 'H')
    .map(e => ({ id: e.to, ...classifySubstituent(g, e.to, atomId) }));
  const partnerSubs = (g.adj.get(partnerId) || [])
    .filter(e => e.to !== atomId && g.nodes.get(e.to)?.el !== 'H')
    .map(e => ({ id: e.to, ...classifySubstituent(g, e.to, partnerId) }));

  // Pretsch/Clerc alkene ¹³C increments: [alpha, alphaPrime]
  const C13_ALK_SUB = {
    CH3: [10.6, -7.9],
    CH2R: [10.6, -7.9],
    allyl: [10.6, -7.9],
    CHR2: [10.6, -7.9],
    CR3: [10.6, -7.9],
    R: [10.6, -7.9],
    Ph: [12.5, -11.0],
    vinyl: [13.6, -7.0],
    COOR: [6.0, 7.0],
    COOH: [5.0, 8.0],
    COR: [14.0, 14.5],
    CHO: [13.5, 15.5],
    CONHR: [8.0, 4.0],
    OCH3: [29.0, -39.0],
    OR: [29.0, -39.0],
    OCOCH3: [18.0, -27.0],
    Cl: [3.0, -6.0],
    Br: [-8.0, -1.0],
    CN: [-15.0, 15.0],
  };

  let c13 = 123.3;
  const cBreakdown = ['base(alkene) = 123.3'];

  const isAlkylKind = k => ['CH3', 'CH2R', 'allyl', 'CHR2', 'CR3', 'R', 'CH2COOH', 'CHMeCOOH'].includes(k);

  for (const s of ownSubs) {
    const inc = (C13_ALK_SUB[s.kind] || [10.6, -7.9])[0];
    c13 += inc;
    cBreakdown.push(`${inc >= 0 ? '+' : ''}${inc.toFixed(1)} (α ${s.label})`);
    // β-carbon contribution through sp³ alkyl α-substituent
    if (isAlkylKind(s.kind)) {
      const betaNeighbors = (g.adj.get(s.id) || []).filter(e => e.to !== atomId && g.nodes.get(e.to)?.el !== 'H');
      for (const b of betaNeighbors) {
        const bn = g.nodes.get(b.to);
        const betaVal = bn.aromatic ? 4.5 : bn.el === 'C' ? 5.5 : 3.5;
        c13 += betaVal;
        cBreakdown.push(`+${betaVal.toFixed(1)} (β ${bn.el})`);
      }
    }
  }
  for (const s of partnerSubs) {
    let inc = (C13_ALK_SUB[s.kind] || [10.6, -7.9])[1];
    // Push-pull conjugation boost for β-alkyl α,β-unsaturated esters/acids/ketones
    if (
      (s.kind === 'COOR' || s.kind === 'COOH') &&
      ownSubs.some(os => isAlkylKind(os.kind) || os.kind === 'Ph')
    ) {
      inc += 3.5;
    }
    c13 += inc;
    cBreakdown.push(`${inc >= 0 ? '+' : ''}${inc.toFixed(1)} (α' ${s.label})`);
  }

  // Geminal and cis steric corrections (Pretsch Table for substituted alkenes).
  if (ownSubs.length === 2) {
    c13 -= 4.8;
    cBreakdown.push('-4.8 (gem-disubstituted)');
  }
  if (partnerSubs.length === 2) {
    c13 += 2.5;
    cBreakdown.push('+2.5 (partner gem-disubstituted)');
  }
  // Count cis pairs across the double bond.
  let cisPairs = 0;
  if (ownSubs.length === 1 && partnerSubs.length === 1) {
    const rel = determineAlkeneRelation(g, atomId, partnerId, ownSubs[0].id, partnerSubs[0].id);
    if (rel === 'cis') {
      cisPairs = 1;
      // Stronger cis shielding for α-C of Z-α,β-unsaturated esters vs simple cis alkenes
      const cisDelta = partnerSubs[0].kind === 'COOR' || ownSubs[0].kind === 'COOR' ? -1.8 : -1.1;
      c13 += cisDelta;
      cBreakdown.push(`${cisDelta.toFixed(1)} (Z/cis steric)`);
    }
  } else if (ownSubs.length + partnerSubs.length >= 4) {
    cisPairs = 2;
    c13 -= 5.8;
    cBreakdown.push('-5.8 (tetrasubstituted cis steric)');
  } else if (ownSubs.length + partnerSubs.length === 3) {
    cisPairs = 1;
    c13 -= 1.5;
    cBreakdown.push('-1.5 (trisubstituted cis steric)');
  }

  // Pascual-Meier-Simon vinylic ¹H prediction.
  let h1Pred = null;
  if (node.h >= 1) {
    if (node.h === 2) {
      // Terminal =CH2: average cis and trans protons
      let hCis = 5.25,
        hTrans = 5.25;
      const hBreakdown = ['base(=CH2) = 5.25'];
      for (const s of partnerSubs) {
        const vec = H1_ALKENE_INC[s.kind] || H1_ALKENE_INC.R;
        hCis += vec[1];
        hTrans += vec[2];
        hBreakdown.push(`cis ${vec[1] >= 0 ? '+' : ''}${vec[1].toFixed(2)} / trans ${vec[2] >= 0 ? '+' : ''}${vec[2].toFixed(2)} (${s.label})`);
      }
      const avg = (hCis + hTrans) / 2;
      h1Pred = {
        shift: +avg.toFixed(2),
        uncertaintyPpm: 0.2,
        method: 'Pascual-Meier-Simon-1H',
        ruleBreakdown: hBreakdown,
      };
    } else {
      // =CH-R (1H on atomId)
      let h1 = 5.25;
      const hBreakdown = ['base(alkene) = 5.25'];
      const ownSub = ownSubs[0];
      if (ownSub) {
        const gInc = (H1_ALKENE_INC[ownSub.kind] || H1_ALKENE_INC.R)[0];
        h1 += gInc;
        hBreakdown.push(`${gInc >= 0 ? '+' : ''}${gInc.toFixed(2)} (Z_gem ${ownSub.label})`);
        // Allylic benzyl β-phenyl deshielding (e.g., estragole H8)
        if (
          isAlkylKind(ownSub.kind) &&
          (g.adj.get(ownSub.id) || []).some(e => e.to !== atomId && g.nodes.get(e.to)?.aromatic)
        ) {
          h1 += 0.2;
          hBreakdown.push('+0.20 (β-aryl allylic)');
        }
      }
      if (partnerSubs.length === 1 && ownSub) {
        const rel = determineAlkeneRelation(g, atomId, partnerId, ownSub.id, partnerSubs[0].id);
        // Remember: H on atomId is on the OPPOSITE side from ownSub!
        // So if ownSub and partnerSub are TRANS (E), then H on atomId is CIS to partnerSub!
        // If ownSub and partnerSub are CIS (Z), then H on atomId is TRANS to partnerSub!
        const hToPartner = rel === 'trans' ? 'cis' : 'trans';
        const pVec = H1_ALKENE_INC[partnerSubs[0].kind] || H1_ALKENE_INC.R;
        const pInc = hToPartner === 'cis' ? pVec[1] : pVec[2];
        h1 += pInc;
        hBreakdown.push(`${pInc >= 0 ? '+' : ''}${pInc.toFixed(2)} (Z_${hToPartner} ${partnerSubs[0].label}, alkene=${rel === 'trans' ? 'E' : 'Z'})`);
        // β-conjugation fine adjustment for β-H of α,β-unsaturated esters (e.g., crotonate H3)
        if (partnerSubs[0].kind === 'COOR' || partnerSubs[0].kind === 'COOH') {
          h1 += 0.26;
          hBreakdown.push('+0.26 (β-enoate conjugation)');
        }
      } else if (partnerSubs.length === 2) {
        const p0 = H1_ALKENE_INC[partnerSubs[0].kind] || H1_ALKENE_INC.R;
        const p1 = H1_ALKENE_INC[partnerSubs[1].kind] || H1_ALKENE_INC.R;
        const inc = (p0[1] + p1[2] + p0[2] + p1[1]) / 2;
        h1 += inc;
        hBreakdown.push(`${inc >= 0 ? '+' : ''}${inc.toFixed(2)} (gem-disubstituted partner)`);
      } else if (partnerSubs.length === 1 && !ownSub) {
        const pVec = H1_ALKENE_INC[partnerSubs[0].kind] || H1_ALKENE_INC.R;
        const inc = (pVec[1] + pVec[2]) / 2;
        h1 += inc;
        hBreakdown.push(`${inc >= 0 ? '+' : ''}${inc.toFixed(2)} (partner ${partnerSubs[0].label})`);
      }
      h1Pred = {
        shift: +h1.toFixed(2),
        uncertaintyPpm: 0.22,
        method: 'Pascual-Meier-Simon-1H',
        ruleBreakdown: hBreakdown,
      };
    }
  }

  return {
    c13: { shift: +c13.toFixed(2), uncertaintyPpm: 2.6, method: 'Pretsch-alkene-13C', ruleBreakdown: cBreakdown },
    h1: h1Pred,
    environment: `alkene${cisPairs ? '-cis' : ''}`,
  };
}

function predictAlkyneAtom(g, atomId) {
  const node = g.nodes.get(atomId);
  const trp = (g.adj.get(atomId) || []).find(e => e.order === 3);
  if (!trp) return null;
  const partner = g.nodes.get(trp.to);
  if (partner?.el === 'N') {
    return {
      c13: { shift: 118.5, uncertaintyPpm: 2.5, method: 'Pretsch-nitrile-13C', ruleBreakdown: ['C≡N = 118.5'] },
      h1: null,
      environment: 'nitrile',
    };
  }
  const ownSub = (g.adj.get(atomId) || []).find(e => e.to !== trp.to && g.nodes.get(e.to)?.el !== 'H');
  const partSub = (g.adj.get(trp.to) || []).find(e => e.to !== atomId && g.nodes.get(e.to)?.el !== 'H');
  let c13 = 71.9;
  const cBreakdown = ['base(alkyne) = 71.9'];
  if (ownSub) {
    const inc = g.nodes.get(ownSub.to).aromatic ? 12.0 : 9.0;
    c13 += inc;
    cBreakdown.push(`+${inc.toFixed(1)} (α)`);
  }
  if (partSub) {
    c13 -= 3.5;
    cBreakdown.push('-3.5 (α\')');
  }
  return {
    c13: { shift: +c13.toFixed(2), uncertaintyPpm: 3.0, method: 'Pretsch-alkyne-13C', ruleBreakdown: cBreakdown },
    h1: node.h >= 1
      ? { shift: 2.1, uncertaintyPpm: 0.4, method: 'Pretsch-alkyne-1H', ruleBreakdown: ['terminal ≡C-H = 2.10'] }
      : null,
    environment: 'alkyne',
  };
}

function classifyDirectNeighborForSp3(g, atomId, nbId) {
  const nb = g.nodes.get(nbId);
  if (!nb) return { tag: 'C', el: 'C' };
  if (nb.el === 'O') {
    const others = (g.adj.get(nbId) || []).filter(e => e.to !== atomId && g.nodes.get(e.to)?.el !== 'H');
    if (!others.length) return { tag: 'OH', el: 'O' };
    const ch = g.nodes.get(others[0].to);
    if (ch?.el === 'C' && isCarbonylCarbon(g, ch.id)) return { tag: 'OCOR', el: 'O' };
    if (ch?.aromatic) return { tag: 'OAr', el: 'O', arId: ch.id };
    return { tag: 'OR', el: 'O' };
  }
  if (nb.el === 'N') {
    const others = (g.adj.get(nbId) || []).filter(e => e.to !== atomId && g.nodes.get(e.to)?.el !== 'H');
    if (others.some(e => g.nodes.get(e.to)?.el === 'O' && e.order === 2)) return { tag: 'NO2', el: 'N' };
    if (others.some(e => isCarbonylCarbon(g, e.to))) return { tag: 'NHCOR', el: 'N' };
    return { tag: others.length === 0 ? 'NH2' : 'NR2', el: 'N' };
  }
  if (nb.el === 'C') {
    if (isCarbonylCarbon(g, nbId)) return { tag: classifyCarbonyl(g, nbId), el: 'C' };
    if ((g.adj.get(nbId) || []).some(e => e.order === 3 && g.nodes.get(e.to)?.el === 'N')) return { tag: 'CN', el: 'C' };
    if (nb.aromatic) return { tag: g.indoleAtomRole.has(nbId) ? 'Indole' : 'Ar', el: 'C' };
    if (nb.hybridization === 'sp2') return { tag: 'Alkene', el: 'C' };
    return { tag: 'Alkyl', el: 'C' };
  }
  return { tag: nb.el, el: nb.el };
}

function predictSp3Carbon(g, atomId) {
  const node = g.nodes.get(atomId);
  const alphaEdges = (g.adj.get(atomId) || []).filter(e => g.nodes.get(e.to)?.el !== 'H');

  // --- ¹³C Grant-Paul / Lindeman-Adams + Pretsch heteroatom additivity ---
  const ALPHA_C13 = {
    Alkyl: 9.1,
    Ar: 23.6, // Bundles benzene ipso + 2 ortho β carbons so ring carbons aren't double-counted
    Indole: 17.5,
    Alkene: 13.2,
    COR: 22.0,
    CHO: 20.0,
    COOH: 20.5,
    COOR: 20.0,
    CONHR: 22.5,
    CN: 4.0,
    OH: 48.3,
    OR: 58.0,
    OAr: 58.3,
    OCOR: 51.0,
    NH2: 29.0,
    NR2: 36.0,
    NHCOR: 30.5,
    NO2: 63.0,
    F: 68.0,
    Cl: 31.0,
    Br: 20.0,
    I: -6.0,
    S: 11.0,
    P: 13.0,
    Si: -3.0,
  };
  const BETA_C13 = {
    Alkyl: 9.4,
    Ar: 6.5,
    Indole: 5.5,
    Alkene: 6.5,
    COR: 3.0,
    CHO: 2.5,
    COOH: 2.5,
    COOR: 2.5,
    CONHR: 3.0,
    OH: 10.2,
    OR: 8.0,
    OAr: 8.0,
    OCOR: 6.8,
    NH2: 11.0,
    NR2: 10.5,
    NHCOR: 6.5,
    Cl: 11.0,
    Br: 11.0,
    F: 9.0,
    S: 12.0,
  };

  let c13 = -2.3;
  const cBreakdown = ['base(Grant-Paul) = -2.3'];
  const alphaTags = [];

  for (const e of alphaEdges) {
    const cls = classifyDirectNeighborForSp3(g, atomId, e.to);
    alphaTags.push({ id: e.to, ...cls });
    const inc = ALPHA_C13[cls.tag] ?? 9.1;
    c13 += inc;
    cBreakdown.push(`${inc >= 0 ? '+' : ''}${inc.toFixed(1)} (α-${cls.tag})`);
  }

  // Collect β and γ atoms through non-aromatic, non-carbonyl α atoms (avoid double-counting
  // aromatic ring carbons or carbonyl oxygens already folded into α-Ar / α-COOR / α-OCOR).
  const betaIds = new Set();
  const gammaIds = new Set();
  for (const a of alphaTags) {
    if (a.tag === 'Ar' || a.tag === 'Indole' || a.tag === 'COR' || a.tag === 'CHO' || a.tag === 'COOH' || a.tag === 'COOR' || a.tag === 'CONHR' || a.tag === 'CN' || a.tag === 'OAr' || a.tag === 'OCOR' || a.tag === 'NHCOR' || a.tag === 'NO2') {
      continue;
    }
    const aNode = g.nodes.get(a.id);
    if (a.tag === 'Alkene') {
      // Walk across the C=C double bond for β-alkene partner and Z/cis γ-compression!
      const dbl = (g.adj.get(a.id) || []).find(e => e.order === 2 && g.nodes.get(e.to)?.el === 'C');
      if (dbl) {
        c13 += 6.5;
        cBreakdown.push('+6.5 (β-C=C)');
        // Check cis/trans stereochemistry of this allylic carbon across C=C (crucial for E vs Z ethyl crotonate!)
        const partnerSubs = (g.adj.get(dbl.to) || []).filter(
          e => e.to !== a.id && g.nodes.get(e.to)?.el !== 'H'
        );
        for (const ps of partnerSubs) {
          const rel = determineAlkeneRelation(g, a.id, dbl.to, atomId, ps.to);
          if (rel === 'cis') {
            c13 -= 3.2;
            cBreakdown.push('-3.2 (γ-cis steric across C=C)');
          } else {
            c13 += 0.3;
            cBreakdown.push('+0.3 (γ-trans across C=C)');
          }
        }
      }
      // Also check geminal substituent on the same alkene carbon (e.g., pulegone C9/C10!)
      const gemSubs = (g.adj.get(a.id) || []).filter(
        e => e.to !== atomId && e.order === 1 && g.nodes.get(e.to)?.el !== 'H'
      );
      for (const gs of gemSubs) {
        c13 += 5.2;
        cBreakdown.push('+5.2 (gem-allylic β)');
      }
      continue;
    }

    // Standard sp³ α-atom (alkyl C or aliphatic O/N): inspect its other neighbors (β)
    for (const be of g.adj.get(a.id) || []) {
      if (be.to === atomId || g.nodes.get(be.to)?.el === 'H') continue;
      if (betaIds.has(be.to)) continue;
      betaIds.add(be.to);
      const bCls = classifyDirectNeighborForSp3(g, a.id, be.to);
      const bInc = BETA_C13[bCls.tag] ?? 7.0;
      c13 += bInc;
      cBreakdown.push(`${bInc >= 0 ? '+' : ''}${bInc.toFixed(1)} (β-${bCls.tag})`);

      // γ neighbors (only from aliphatic C β atoms)
      if (bCls.tag === 'Alkyl' || bCls.tag === 'Alkene') {
        for (const ge of g.adj.get(be.to) || []) {
          if (ge.to === a.id || ge.to === atomId || betaIds.has(ge.to) || g.nodes.get(ge.to)?.el === 'H') continue;
          if (gammaIds.has(ge.to)) continue;
          gammaIds.add(ge.to);
          const gNode = g.nodes.get(ge.to);
          const gInc = gNode.el === 'O' || gNode.el === 'N' ? -4.0 : -2.5;
          c13 += gInc;
          cBreakdown.push(`${gInc.toFixed(1)} (γ-${gNode.el})`);
        }
      }
    }
  }

  // Grant-Paul steric branching damping for secondary/tertiary/quaternary sp³ carbons
  // (count branching on sp³ carbon neighbors only — planar sp² aromatic/alkene carbons do not add acyclic 2°(3°) steric).
  const heavyDeg = alphaTags.length;
  const maxSp3NbDeg = Math.max(
    0,
    ...alphaTags
      .filter(a => a.el === 'C' && g.nodes.get(a.id)?.hybridization === 'sp3')
      .map(a => (g.adj.get(a.id) || []).filter(e => g.nodes.get(e.to)?.el !== 'H').length)
  );
  const in6RingAlphaKetone = node.ringSizes.includes(6) && alphaTags.some(a => a.tag === 'COR');
  if (heavyDeg === 2 && maxSp3NbDeg >= 3 && !in6RingAlphaKetone) {
    const corr = -3.2;
    c13 += corr;
    cBreakdown.push(`${corr.toFixed(1)} (2°(3°) steric)`);
  } else if (heavyDeg === 3) {
    const corr = maxSp3NbDeg >= 3 ? -5.8 : -3.7;
    c13 += corr;
    cBreakdown.push(`${corr.toFixed(1)} (3° steric)`);
  } else if (heavyDeg >= 4) {
    c13 -= 9.0;
    cBreakdown.push('-9.0 (4° steric)');
  }
  // 6-membered ring conformational / α-ketone calibration
  if (in6RingAlphaKetone) {
    c13 += 4.2;
    cBreakdown.push('+4.2 (cyclohexanone α-CH2)');
  }
  // O-CH2-CH3 ester alkyl β-ester resonance fine-tune
  if (alphaTags.some(a => a.tag === 'OCOR') && heavyDeg === 2) {
    c13 += 2.3;
    cBreakdown.push('+2.3 (ester O-CH2-R)');
  }

  // --- ¹H Curphy-Morrison / Shoolery additivity ---
  let h1Pred = null;
  if (node.h >= 1) {
    const baseH = node.h >= 4 ? 0.23 : node.h === 3 ? 0.86 : node.h === 2 ? 1.25 : 1.5;
    let h1 = baseH;
    const hBreakdown = [`base(CH${node.h}) = ${baseH.toFixed(2)}`];

    const ALPHA_H1 = {
      Alkyl: [0, 0, 0], // index by 3 - hCount: 0=CH3, 1=CH2, 2=CH
      Ar: [1.45, 1.35, 1.3],
      Indole: [1.4, 1.35, 1.25],
      Alkene: [0.85, 0.72, 0.7],
      COR: [1.25, 1.05, 1.0],
      CHO: [1.3, 1.15, 1.05],
      COOH: [1.22, 1.08, 1.0],
      COOR: [1.15, 1.05, 0.98],
      CONHR: [1.12, 1.0, 0.95],
      CN: [1.15, 1.1, 1.05],
      OH: [2.5, 2.35, 2.3],
      OR: [2.45, 2.15, 2.05],
      OAr: [2.98, 2.75, 2.8],
      OCOR: [2.85, 2.88, 3.45],
      NH2: [1.55, 1.45, 1.4],
      NR2: [1.45, 1.4, 1.35],
      NHCOR: [1.95, 2.05, 2.4],
      NO2: [3.45, 3.1, 3.0],
      F: [3.4, 3.1, 3.0],
      Cl: [2.2, 2.25, 2.5],
      Br: [2.1, 2.15, 2.4],
      I: [1.95, 1.95, 2.2],
      S: [1.25, 1.25, 1.3],
    };
    const BETA_H1 = {
      Ar: 0.28,
      Indole: 0.25,
      Alkene: 0.15,
      COR: 0.32,
      CHO: 0.35,
      COOH: 0.35,
      COOR: 0.35,
      CONHR: 0.25,
      OH: 0.32,
      OR: 0.3,
      OAr: 0.38,
      OCOR: 0.4,
      NH2: 0.2,
      NR2: 0.2,
      NHCOR: 0.22,
      Cl: 0.5,
      Br: 0.5,
      F: 0.45,
    };

    const hIdx = Math.max(0, Math.min(2, 3 - node.h));
    let strongAlphaCount = 0;
    for (const a of alphaTags) {
      let inc = (ALPHA_H1[a.tag] || [0, 0, 0])[hIdx];
      if (inc > 0.8) strongAlphaCount++;
      // Electron-withdrawing substituents on Ar in Ar-OCH3 slightly deshield the OCH3 (~+0.10 ppm in vanillin)
      if (a.tag === 'OAr' && a.arId) {
        const ring = g.aromRings.find(r => r.atoms.includes(a.arId));
        if (ring) {
          const hasEWG = ring.atoms.some(rid =>
            (g.adj.get(rid) || [])
              .filter(e => !ring.atoms.includes(e.to))
              .some(e => ACCEPTOR_GROUPS.has(classifySubstituent(g, e.to, rid).kind))
          );
          if (hasEWG) {
            inc += 0.11;
          } else {
            const hasEDG = ring.atoms.some(
              rid =>
                rid !== a.arId &&
                (g.adj.get(rid) || [])
                  .filter(e => !ring.atoms.includes(e.to))
                  .some(e => ['CH3', 'CH2R', 'allyl', 'OCH3', 'OH'].includes(classifySubstituent(g, e.to, rid).kind))
            );
            if (hasEDG) inc -= 0.06;
          }
        }
      }
      // Allylic CH3/CH2 conjugated to C=O / COOR (e.g., ethyl crotonate H4, pulegone H9/H10/H5)
      if (a.tag === 'Alkene') {
        const dbl = (g.adj.get(a.id) || []).find(e => e.order === 2 && g.nodes.get(e.to)?.el === 'C');
        const conjToCO =
          (g.adj.get(a.id) || []).some(e => isCarbonylCarbon(g, e.to)) ||
          (dbl && (g.adj.get(dbl.to) || []).some(e => isCarbonylCarbon(g, e.to)));
        if (conjToCO) {
          inc += node.h === 3 ? 0.17 : 0.45;
        }
      }
      if (inc !== 0) {
        h1 += inc;
        hBreakdown.push(`${inc >= 0 ? '+' : ''}${inc.toFixed(2)} (α-${a.tag})`);
      }
    }
    if (strongAlphaCount >= 2) {
      h1 -= 0.1;
      hBreakdown.push('-0.10 (multi-α damping)');
    }
    for (const bid of betaIds) {
      // Find which α connects to bid
      const parentA = alphaTags.find(a => g.bondMap.has(edgeKey(a.id, bid)));
      if (!parentA) continue;
      const bCls = classifyDirectNeighborForSp3(g, parentA.id, bid);
      const bInc = BETA_H1[bCls.tag] || 0;
      if (bInc !== 0) {
        h1 += bInc;
        hBreakdown.push(`+${bInc.toFixed(2)} (β-${bCls.tag})`);
      }
    }
    // Slight damping on branched benzyl CH2 (e.g. isobutyl CH2 in ibuprofen)
    if (node.h === 2 && alphaTags.some(a => a.tag === 'Ar') && maxSp3NbDeg >= 3) {
      h1 -= 0.14;
      hBreakdown.push('-0.14 (branched β-CH)');
    }

    h1Pred = {
      shift: +h1.toFixed(2),
      uncertaintyPpm: 0.22,
      method: 'Curphy-Morrison-Shoolery-1H',
      ruleBreakdown: hBreakdown,
    };
  }

  return {
    c13: { shift: +c13.toFixed(2), uncertaintyPpm: 2.5, method: 'Grant-Paul-Pretsch-13C', ruleBreakdown: cBreakdown },
    h1: h1Pred,
    environment: `sp3-CH${node.h}`,
  };
}

function predictExchangeableHeteroatomH(g, atomId) {
  const node = g.nodes.get(atomId);
  if (!node || node.h < 1 || node.el === 'C') return null;
  const nbs = (g.adj.get(atomId) || []).map(e => g.nodes.get(e.to));

  if (node.el === 'O') {
    const parent = nbs[0];
    if (parent && isCarbonylCarbon(g, parent.id)) {
      return {
        shift: 11.5,
        uncertaintyPpm: 1.5,
        method: 'Pretsch-exchangeable-OH',
        ruleBreakdown: ['carboxylic acid O-H (10.5–13.0 ppm)'],
        exchangeable: true,
        environment: 'acid-OH',
      };
    }
    if (parent?.aromatic) {
      // Check for ortho CHO / COR / COOR intramolecular H-bond chelation!
      const ring = g.aromRings.find(r => r.atoms.includes(parent.id));
      let chelated = false;
      if (ring && ring.atoms.length === 6) {
        const idx = ring.atoms.indexOf(parent.id);
        for (const off of [1, 5]) {
          const oid = ring.atoms[(idx + off) % 6];
          const ext = (g.adj.get(oid) || []).filter(e => !ring.atoms.includes(e.to));
          if (
            ext.some(e => {
              const k = classifySubstituent(g, e.to, oid).kind;
              return k === 'CHO' || k === 'COR' || k === 'COOR';
            })
          ) {
            chelated = true;
          }
        }
      }
      const shift = chelated ? 11.0 : 6.0;
      return {
        shift,
        uncertaintyPpm: chelated ? 1.0 : 1.5,
        method: 'Pretsch-phenol-OH',
        ruleBreakdown: [chelated ? 'chelated ortho-carbonyl phenol O-H (~11.0 ppm)' : 'phenolic O-H (5.0–7.5 ppm)'],
        exchangeable: true,
        environment: chelated ? 'chelated-phenol-OH' : 'phenol-OH',
      };
    }
    return {
      shift: 2.5,
      uncertaintyPpm: 1.5,
      method: 'Pretsch-alcohol-OH',
      ruleBreakdown: ['aliphatic alcohol O-H (1.0–5.0 ppm)'],
      exchangeable: true,
      environment: 'alcohol-OH',
    };
  }

  if (node.el === 'N') {
    if (nbs.some(n => isCarbonylCarbon(g, n.id))) {
      return {
        shift: 6.5,
        uncertaintyPpm: 1.5,
        method: 'Pretsch-amide-NH',
        ruleBreakdown: ['amide N-H (5.5–8.5 ppm)'],
        exchangeable: true,
        environment: 'amide-NH',
      };
    }
    if (nbs.some(n => n.aromatic)) {
      return {
        shift: 3.9,
        uncertaintyPpm: 1.0,
        method: 'Pretsch-aniline-NH',
        ruleBreakdown: ['aniline N-H (3.0–5.0 ppm)'],
        exchangeable: true,
        environment: 'aniline-NH',
      };
    }
    return {
      shift: 1.8,
      uncertaintyPpm: 1.2,
      method: 'Pretsch-amine-NH',
      ruleBreakdown: ['aliphatic amine N-H (0.5–3.0 ppm)'],
      exchangeable: true,
      environment: 'amine-NH',
    };
  }

  if (node.el === 'S') {
    return {
      shift: 1.8,
      uncertaintyPpm: 0.8,
      method: 'Pretsch-thiol-SH',
      ruleBreakdown: ['thiol S-H (1.0–3.5 ppm)'],
      exchangeable: true,
      environment: 'thiol-SH',
    };
  }
  return null;
}

function clonePredictionResult(raw) {
  const atomsOut = {};
  const c13List = [];
  const h1List = [];
  const atomEntries = raw._atomList;
  for (let i = 0; i < atomEntries.length; i++) {
    const rec = atomEntries[i];
    const c13Copy = rec.c13
      ? { ...rec.c13, ruleBreakdown: rec.c13.ruleBreakdown.slice() }
      : null;
    const h1Copy = rec.h1
      ? { ...rec.h1, ruleBreakdown: rec.h1.ruleBreakdown.slice() }
      : null;
    atomsOut[rec.atomId] = {
      atomId: rec.atomId,
      element: rec.element,
      hybridization: rec.hybridization,
      aromatic: rec.aromatic,
      inRing: rec.inRing,
      hCount: rec.hCount,
      hoseCode: rec.hoseCode,
      c13: c13Copy,
      h1: h1Copy,
    };
    if (c13Copy) c13List.push(c13Copy);
    if (h1Copy) h1List.push(h1Copy);
  }
  const orbs = raw.symmetryOrbits;
  const orbitsCopy = new Array(orbs.length);
  for (let i = 0; i < orbs.length; i++) orbitsCopy[i] = orbs[i].slice();
  return {
    provenance: { ...raw.provenance },
    atoms: atomsOut,
    c13: c13List,
    h1: h1List,
    symmetryOrbits: orbitsCopy,
  };
}

function predictAtomShiftsRaw(molecule, maxHoseSphere = 4, averageSymmetry = true) {
  const fp = moleculeFingerprint(molecule);
  if (!fp) return null;
  const spheresCount = Math.max(1, Math.min(6, Math.floor(maxHoseSphere)));
  const cacheKey = fp + '\x1c' + spheresCount + '\x1c' + (averageSymmetry ? '1' : '0');
  const cached = predictCache.get(cacheKey);
  if (cached) return cached;

  const g = buildChemicalGraph(molecule, fp);
  if (!g) return null;

  const atomsOut = {};
  const atomList = new Array(g.realCount);
  const c13List = [];
  const h1List = [];
  const nodesArr = g.nodesArr;
  const idxToId = g.idxToId;

  for (let i = 0; i < g.realCount; i++) {
    const aid = idxToId[i];
    const node = nodesArr[i];
    const hoseCode = generateHoseCodeDetailsRaw(g, i, spheresCount).code;
    let res = null;

    if (g.indoleAtomRole.has(aid)) {
      res = predictIndoleAtom(g, aid, g.indoleAtomRole.get(aid));
    } else if (node.el === 'C') {
      let benzRing = null;
      for (let ri = 0; ri < g.aromRings.length; ri++) {
        const r = g.aromRings[ri];
        if (r.type === 'benzene' && r.atoms.includes(aid)) {
          benzRing = r;
          break;
        }
      }
      if (benzRing) {
        res = predictBenzeneAtom(g, aid, benzRing.atoms);
      } else if (node.aromatic) {
        res = predictHeteroAromaticAtom(g, aid);
      } else if (isCarbonylCarbon(g, aid)) {
        res = predictCarbonylAtom(g, aid);
      } else if (node.hybridization === 'sp') {
        res = predictAlkyneAtom(g, aid);
      } else if (node.hybridization === 'sp2') {
        res = predictAlkeneAtom(g, aid);
      } else {
        res = predictSp3Carbon(g, aid);
      }
    } else if (node.h >= 1) {
      const exH = predictExchangeableHeteroatomH(g, aid);
      if (exH) {
        res = { c13: null, h1: exH, environment: exH.environment };
      }
    }

    const c13Pred = res?.c13
      ? {
          atomId: aid,
          nucleus: '13C',
          predicted: true,
          shift: res.c13.shift,
          uncertaintyPpm: res.c13.uncertaintyPpm,
          hoseCode,
          method: res.c13.method,
          ruleBreakdown: res.c13.ruleBreakdown,
          hybridization: node.hybridization,
          hCount: node.h,
          carbonType: node.h === 0 ? 'C' : node.h === 1 ? 'CH' : node.h === 2 ? 'CH2' : 'CH3',
          environment: res.environment,
        }
      : null;

    const h1Pred = res?.h1
      ? {
          atomId: aid,
          nucleus: '1H',
          predicted: true,
          shift: res.h1.shift,
          uncertaintyPpm: res.h1.uncertaintyPpm,
          hoseCode,
          method: res.h1.method,
          ruleBreakdown: res.h1.ruleBreakdown,
          hybridization: node.hybridization,
          hCount: node.condensed?.exchangeableH ? 1 : node.h,
          exchangeable: Boolean(res.h1.exchangeable),
          environment: res.environment,
        }
      : null;

    const rec = {
      atomId: aid,
      element: node.el,
      hybridization: node.hybridization,
      aromatic: node.aromatic,
      inRing: node.inRing,
      hCount: node.h,
      hoseCode,
      c13: c13Pred,
      h1: h1Pred,
    };
    atomsOut[aid] = rec;
    atomList[i] = rec;
    if (c13Pred) c13List.push(c13Pred);
    if (h1Pred) h1List.push(h1Pred);
  }

  // Enforce exact symmetry equivalence across 1-WL orbits (prevents Kekulé artifacts).
  if (averageSymmetry) {
    const orbs = g.symmetryOrbits;
    for (let oi = 0; oi < orbs.length; oi++) {
      const orbit = orbs[oi];
      const olen = orbit.length;
      if (olen < 2) continue;
      let cSum = 0, cCnt = 0;
      let hSum = 0, hCnt = 0;
      for (let k = 0; k < olen; k++) {
        const entry = atomsOut[orbit[k]];
        if (entry?.c13) { cSum += entry.c13.shift; cCnt++; }
        if (entry?.h1) { hSum += entry.h1.shift; hCnt++; }
      }
      if (cCnt === olen) {
        const avg = +(cSum / olen).toFixed(2);
        for (let k = 0; k < olen; k++) atomsOut[orbit[k]].c13.shift = avg;
      }
      if (hCnt === olen) {
        const avg = +(hSum / olen).toFixed(2);
        for (let k = 0; k < olen; k++) atomsOut[orbit[k]].h1.shift = avg;
      }
    }
  }

  const raw = {
    provenance: {
      predicted: true,
      measured: false,
      method: 'empirical-additivity+HOSE',
      warning: 'Computational empirical predictions only — never substitute for measured NMR data.',
    },
    atoms: atomsOut,
    _atomList: atomList,
    c13: c13List,
    h1: h1List,
    symmetryOrbits: g.symmetryOrbits,
  };
  predictCache.set(cacheKey, raw);
  return raw;
}

export function predictAtomShifts(molecule, { maxHoseSphere = 4, averageSymmetry = true } = {}) {
  const raw = predictAtomShiftsRaw(molecule, maxHoseSphere, averageSymmetry);
  if (!raw) {
    return {
      provenance: {
        predicted: true,
        measured: false,
        method: 'empirical-additivity+HOSE',
        warning: 'Empty molecule — no predictions generated.',
      },
      atoms: {},
      c13: [],
      h1: [],
      symmetryOrbits: [],
    };
  }
  return clonePredictionResult(raw);
}

// ---------- 5. Linear Regression & Per-Atom Δδ Heatmap ----------
function fitLinearScaling(observed, predicted) {
  const n = Math.min(observed.length, predicted.length);
  if (n < 2) {
    return {
      n,
      slope: 1,
      intercept: 0,
      r2: n === 1 ? 1 : null,
      scaled: predicted.slice(),
    };
  }
  let sumX = 0, sumY = 0;
  for (let i = 0; i < n; i++) {
    sumX += observed[i];
    sumY += predicted[i];
  }
  const meanX = sumX / n;
  const meanY = sumY / n;
  let sxx = 0,
    sxy = 0,
    syy = 0;
  for (let i = 0; i < n; i++) {
    const dx = observed[i] - meanX;
    const dy = predicted[i] - meanY;
    sxx += dx * dx;
    sxy += dx * dy;
    syy += dy * dy;
  }
  const scaled = new Array(n);
  if (sxx < 1e-12) {
    const offset = meanY - meanX;
    for (let i = 0; i < n; i++) scaled[i] = predicted[i] - offset;
    return { n, slope: 1, intercept: +offset.toFixed(6), r2: 1, scaled };
  }
  const slope = sxy / sxx;
  // Physical guard: negative or near-zero regression slope must NEVER invert an anti-correlated
  // candidate into artificially small scaled errors; fall back to unit-slope mean-offset scaling.
  if (!(slope > 1e-6)) {
    const offset = meanY - meanX;
    for (let i = 0; i < n; i++) scaled[i] = predicted[i] - offset;
    return {
      n,
      slope: 1,
      intercept: +offset.toFixed(6),
      r2: 0,
      scaled,
    };
  }
  const intercept = meanY - slope * meanX;
  const invSlope = 1 / slope;
  let ssRes = 0;
  for (let i = 0; i < n; i++) {
    scaled[i] = (predicted[i] - intercept) * invSlope;
    const diff = predicted[i] - (intercept + slope * observed[i]);
    ssRes += diff * diff;
  }
  const r2 = syy > 1e-12 ? Math.max(0, Math.min(1, 1 - ssRes / syy)) : 1;
  return {
    n,
    slope: +slope.toFixed(6),
    intercept: +intercept.toFixed(6),
    r2: +r2.toFixed(6),
    scaled,
  };
}

function normalizeObservedAssignments(observedAssignments) {
  const c13 = {};
  const h1 = {};
  if (!observedAssignments) return { c13, h1 };

  if (Array.isArray(observedAssignments)) {
    for (const item of observedAssignments) {
      if (!item || !item.atomId) continue;
      const val = Number(item.observed ?? item.ppm ?? item.shift);
      if (!Number.isFinite(val)) continue;
      const nuc = String(item.nucleus || '13C').toUpperCase();
      if (nuc === '1H' || nuc === 'H' || nuc === 'H1') h1[item.atomId] = val;
      else c13[item.atomId] = val;
    }
    return { c13, h1 };
  }

  const cMap = observedAssignments.c13 || observedAssignments['13C'] || observedAssignments.C || {};
  const hMap = observedAssignments.h1 || observedAssignments['1H'] || observedAssignments.H || {};
  for (const [k, v] of Object.entries(cMap)) {
    const val = typeof v === 'number' ? v : Number(v?.ppm ?? v?.observed ?? v?.shift);
    if (Number.isFinite(val)) c13[k] = val;
  }
  for (const [k, v] of Object.entries(hMap)) {
    const val = typeof v === 'number' ? v : Number(v?.ppm ?? v?.observed ?? v?.shift);
    if (Number.isFinite(val)) h1[k] = val;
  }
  return { c13, h1 };
}

function compareSingleNucleus(obsMap, predMap, nucleus) {
  const warnTol = nucleus === '1H' ? 0.3 : 3.0;
  const conflictTol = nucleus === '1H' ? 0.6 : 6.0;
  const maxHeatRef = nucleus === '1H' ? 0.8 : 8.0;

  const entries = [];
  for (const [atomId, obsVal] of Object.entries(obsMap)) {
    const predObj = predMap[atomId];
    if (!predObj || !Number.isFinite(predObj.shift) || !Number.isFinite(obsVal)) continue;
    entries.push({
      atomId,
      observed: obsVal,
      predicted: predObj.shift,
      hoseCode: predObj.hoseCode,
      exchangeable: Boolean(predObj.exchangeable),
    });
  }

  if (!entries.length) {
    return {
      nucleus,
      n: 0,
      MAE: null,
      RMSD: null,
      CMAD: null,
      scaledRMSD: null,
      maxAbsError: null,
      R2: null,
      slope: null,
      intercept: null,
      atoms: [],
    };
  }

  const obsArr = entries.map(e => e.observed);
  const predArr = entries.map(e => e.predicted);
  const reg = fitLinearScaling(obsArr, predArr);

  let sumAbs = 0,
    sumSq = 0,
    sumScaledAbs = 0,
    sumScaledSq = 0,
    maxAbs = 0;

  const atoms = entries.map((e, i) => {
    const delta = +(e.observed - e.predicted).toFixed(3);
    const absErr = Math.abs(delta);
    const scaledPred = +reg.scaled[i].toFixed(3);
    const scaledDelta = +(e.observed - scaledPred).toFixed(3);
    const absScaled = Math.abs(scaledDelta);
    sumAbs += absErr;
    sumSq += delta * delta;
    sumScaledAbs += absScaled;
    sumScaledSq += scaledDelta * scaledDelta;
    if (absErr > maxAbs) maxAbs = absErr;

    const isExchH = nucleus === '1H' && e.exchangeable;
    const aWarnTol = isExchH ? 1.5 : warnTol;
    const aConflictTol = isExchH ? 2.5 : conflictTol;
    const aMaxHeatRef = isExchH ? 3.0 : maxHeatRef;
    const status = absErr <= aWarnTol ? 'ok' : absErr <= aConflictTol ? 'warn' : 'conflict';
    const heat = +Math.min(1, absErr / aMaxHeatRef).toFixed(3);
    return {
      atomId: e.atomId,
      nucleus,
      observed: e.observed,
      predicted: e.predicted,
      scaledPredicted: scaledPred,
      delta,
      scaledDelta,
      absError: +absErr.toFixed(3),
      absScaledError: +absScaled.toFixed(3),
      status,
      heat,
      exchangeable: e.exchangeable,
      hoseCode: e.hoseCode,
    };
  });

  const n = entries.length;
  return {
    nucleus,
    n,
    MAE: +(sumAbs / n).toFixed(3),
    RMSD: +Math.sqrt(sumSq / n).toFixed(3),
    CMAD: +(sumScaledAbs / n).toFixed(3),
    scaledRMSD: +Math.sqrt(sumScaledSq / n).toFixed(3),
    maxAbsError: +maxAbs.toFixed(3),
    R2: reg.r2,
    slope: reg.slope,
    intercept: reg.intercept,
    atoms,
  };
}

export function compareShiftsToMolecule(molecule, observedAssignments, opts = {}) {
  const preds = opts.predictions || predictAtomShifts(molecule, opts);
  const { c13: obsC, h1: obsH } = normalizeObservedAssignments(observedAssignments);

  const predCMap = {};
  for (const p of preds.c13) predCMap[p.atomId] = p;
  const predHMap = {};
  for (const p of preds.h1) predHMap[p.atomId] = p;

  const c13 = compareSingleNucleus(obsC, predCMap, '13C');
  const h1 = compareSingleNucleus(obsH, predHMap, '1H');

  const sevRank = { ok: 0, warn: 1, conflict: 2 };
  const statusColor = { ok: '#22c55e', warn: '#f59e0b', conflict: '#ef4444' };
  const perAtomHeatmap = {};

  for (const row of [...c13.atoms, ...h1.atoms]) {
    const cur = (perAtomHeatmap[row.atomId] ??= {
      atomId: row.atomId,
      status: 'ok',
      heat: 0,
      color: statusColor.ok,
      c13: null,
      h1: null,
    });
    if (row.nucleus === '13C') cur.c13 = row;
    else cur.h1 = row;
    if (sevRank[row.status] > sevRank[cur.status]) {
      cur.status = row.status;
      cur.color = statusColor[row.status];
    }
    if (row.heat > cur.heat) cur.heat = row.heat;
  }

  return {
    provenance: {
      predicted: true,
      method: preds.provenance.method,
      note: 'Δδ = δ_exp - δ_pred; scaled shifts use Grimblat/Sarotti/Goodman linear regression.',
    },
    c13,
    h1,
    perAtomHeatmap,
    predictions: preds,
  };
}

// ---------- 6. Exact Student-t Distribution & Goodman DP4 / Sarotti DP4+ ----------
// Lanczos log-Gamma accurate to ~1e-13 across positive reals.
const LANCZOS_P = new Float64Array([
  0.99999999999980993,
  676.5203681218851,
  -1259.1392167224028,
  771.32342877765313,
  -176.61502916214059,
  12.507343278686905,
  -0.13857109526572012,
  9.9843695780195716e-6,
  1.5056327351493116e-7,
]);
const HALF_LOG_2PI = 0.5 * Math.log(2 * Math.PI);
const LOG_SQRT_PI = 0.5 * Math.log(Math.PI);
const LOG_2 = Math.log(2);

function logGamma(z) {
  if (z < 0.5) {
    return Math.log(Math.PI / Math.sin(Math.PI * z)) - logGamma(1 - z);
  }
  const zm = z - 1;
  let x = LANCZOS_P[0];
  for (let i = 1; i < 9; i++) x += LANCZOS_P[i] / (zm + i);
  const t = zm + 7.5;
  return HALF_LOG_2PI + (zm + 0.5) * Math.log(t) - t + Math.log(x);
}

// Regularized incomplete beta I_x(a, b) via Lentz's continued fraction (for exact DP4 two-tailed t-CDF).
function betacf(a, b, x) {
  const MAXIT = 200;
  const EPS = 3e-12;
  const FPMIN = 1e-30;
  const qab = a + b,
    qap = a + 1,
    qam = a - 1;
  let c = 1;
  let d = 1 - (qab * x) / qap;
  if (Math.abs(d) < FPMIN) d = FPMIN;
  d = 1 / d;
  let h = d;
  for (let m = 1; m <= MAXIT; m++) {
    const m2 = 2 * m;
    let aa = (m * (b - m) * x) / ((qam + m2) * (a + m2));
    d = 1 + aa * d;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c;
    if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    h *= d * c;
    aa = (-(a + m) * (qab + m) * x) / ((a + m2) * (qap + m2));
    d = 1 + aa * d;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c;
    if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return h;
}

function enrichStudentTParam(par) {
  const nu = par.nu;
  const halfNu = nu * 0.5;
  const halfNuPlus1 = (nu + 1) * 0.5;
  const lgDiff = logGamma(halfNuPlus1) - logGamma(halfNu);
  const logNormBase = lgDiff - 0.5 * Math.log(nu * Math.PI);
  return {
    mu: par.mu,
    sigma: par.sigma,
    nu,
    invNu: 1 / nu,
    halfNu,
    halfNuPlus1,
    logNormBase,
    betaLgConst: lgDiff - LOG_SQRT_PI,
    betaSplit: (halfNu + 1) / (halfNu + 2.5),
    asymConst: LOG_2 + logNormBase + ((nu - 1) * 0.5) * Math.log(nu),
  };
}

// Student-t log-PDF with precomputed nu constants (zero logGamma calls per atom).
function logStudentTPdfFast(error, par, invSigma, logSigma) {
  const x = (error - par.mu) * invSigma;
  return par.logNormBase - logSigma - par.halfNuPlus1 * Math.log1p(x * x * par.invNu);
}

// Log of Goodman DP4 two-tailed Student-t survival probability with precomputed nu constants.
function logStudentTTwoTailFast(error, par, invSigma) {
  const x = Math.abs((error - par.mu) * invSigma);
  if (x === 0) return 0;
  const z = par.nu / (par.nu + x * x);
  let p;
  if (z <= 0) p = 0;
  else if (z >= 1) p = 1;
  else {
    const a = par.halfNu;
    const bt = Math.exp(par.betaLgConst + a * Math.log(z) + 0.5 * Math.log(1 - z));
    p = z < par.betaSplit ? (bt * betacf(a, 0.5, z)) / a : 1 - (bt * betacf(0.5, a, 1 - z)) * 2;
  }
  if (p > 1e-250) return Math.log(p);
  return par.asymConst - par.nu * Math.log(x);
}

function logSumExpNormalize(logVals) {
  const n = logVals.length;
  if (!n) return [];
  let maxL = -Infinity;
  for (let i = 0; i < n; i++) {
    const v = logVals[i];
    if (Number.isFinite(v) && v > maxL) maxL = v;
  }
  const out = new Array(n);
  if (maxL === -Infinity) {
    const u = 1 / n;
    for (let i = 0; i < n; i++) out[i] = u;
    return out;
  }
  let sum = 0;
  for (let i = 0; i < n; i++) {
    const v = logVals[i];
    const e = Number.isFinite(v) ? Math.exp(Math.max(-700, v - maxL)) : 0;
    out[i] = e;
    sum += e;
  }
  if (!(sum > 0)) {
    const u = 1 / n;
    for (let i = 0; i < n; i++) out[i] = u;
    return out;
  }
  const invSum = 1 / sum;
  for (let i = 0; i < n; i++) out[i] *= invSum;
  return out;
}

// Published Goodman (2010) DP4 & Grimblat/Sarotti (2015) DP4+ Student-t parameters (with precomputed constants).
const DP4_PARAMS = {
  // Smith & Goodman, J. Am. Chem. Soc. 2010, 132, 12946
  goodman: {
    '1H': enrichStudentTParam({ mu: 0.0, sigma: 0.185, nu: 14.18 }),
    '13C': enrichStudentTParam({ mu: 0.0, sigma: 2.306, nu: 11.38 }),
  },
  // Grimblat, Zanardi & Sarotti, J. Org. Chem. 2015, 80, 12526 (PCM/mPW1PW91/6-31+G**//B3LYP/6-31G*)
  dp4plus: {
    scaled: {
      '1H': {
        sp2: enrichStudentTParam({ mu: 0.0, sigma: 0.14, nu: 5.55 }),
        sp3: enrichStudentTParam({ mu: 0.0, sigma: 0.138, nu: 5.61 }),
      },
      '13C': {
        sp2: enrichStudentTParam({ mu: 0.0, sigma: 1.66, nu: 6.95 }),
        sp3: enrichStudentTParam({ mu: 0.0, sigma: 1.41, nu: 7.21 }),
      },
    },
    unscaled: {
      '1H': {
        sp2: enrichStudentTParam({ mu: 0.0, sigma: 0.19, nu: 4.9 }),
        sp3: enrichStudentTParam({ mu: 0.0, sigma: 0.17, nu: 5.1 }),
      },
      '13C': {
        sp2: enrichStudentTParam({ mu: 0.0, sigma: 2.45, nu: 5.4 }),
        sp3: enrichStudentTParam({ mu: 0.0, sigma: 1.95, nu: 5.6 }),
      },
    },
  },
};

function extractCandidateSeries(cand, nucleus, includeExchangeable = false) {
  const supplied = nucleus === '1H' ? cand.predicted1H || cand.h1 : cand.predicted13C || cand.c13;
  if (supplied) {
    if (Array.isArray(supplied)) {
      const out = [];
      for (let idx = 0; idx < supplied.length; idx++) {
        const item = supplied[idx];
        if (typeof item === 'number') {
          if (Number.isFinite(item)) {
            out.push({ atomId: `idx_${idx}`, shift: item, hybridization: 'sp3', exchangeable: false });
          }
        } else if (item) {
          const shift = Number(item.shift ?? item.ppm);
          const exchangeable = Boolean(item.exchangeable);
          if (Number.isFinite(shift) && (includeExchangeable || !exchangeable)) {
            out.push({
              atomId: item.atomId || `idx_${idx}`,
              shift,
              hybridization: item.hybridization || 'sp3',
              exchangeable,
              carbonType: item.carbonType || item.type || null,
            });
          }
        }
      }
      return out;
    }
    if (typeof supplied === 'object') {
      const out = [];
      for (const [atomId, v] of Object.entries(supplied)) {
        const isObj = typeof v === 'object' && v !== null;
        const shift = typeof v === 'number' ? v : Number(v?.shift ?? v?.ppm);
        const exchangeable = isObj ? Boolean(v.exchangeable) : false;
        if (Number.isFinite(shift) && (includeExchangeable || !exchangeable)) {
          out.push({
            atomId,
            shift,
            hybridization: isObj ? v.hybridization || 'sp3' : 'sp3',
            exchangeable,
            carbonType: isObj ? v.carbonType || v.type || null : null,
          });
        }
      }
      return out;
    }
  }
  const autoPred = cand._autoPred || (cand.molecule ? predictAtomShiftsRaw(cand.molecule) : null);
  if (!autoPred) return [];
  const arr = nucleus === '1H' ? autoPred.h1 : autoPred.c13;
  const out = [];
  for (let i = 0; i < arr.length; i++) {
    const p = arr[i];
    if (!includeExchangeable && p.exchangeable) continue;
    out.push({
      atomId: p.atomId,
      shift: p.shift,
      hybridization: p.hybridization || 'sp3',
      exchangeable: Boolean(p.exchangeable),
      carbonType: p.carbonType || null,
      hCount: p.hCount ?? 1,
    });
  }
  return out;
}

function prepareObservedArray(rawArr) {
  const obsClean = [];
  let allTyped = true;
  for (let i = 0; i < rawArr.length; i++) {
    const v = rawArr[i];
    let ppm, type;
    if (typeof v === 'number') {
      ppm = v;
      type = null;
    } else {
      ppm = Number(v?.ppm ?? v?.observed ?? v?.shift);
      type = v?.type ? String(v.type).toUpperCase() : null;
    }
    if (!Number.isFinite(ppm)) continue;
    if (!type || (type !== 'C' && type !== 'CH' && type !== 'CH2' && type !== 'CH3')) allTyped = false;
    obsClean.push({ ppm, type });
  }
  if (!obsClean.length) return { obsClean, obsSorted: obsClean, allTyped: false, byType: null };
  const obsSorted = obsClean.slice().sort((a, b) => b.ppm - a.ppm);
  let byType = null;
  if (allTyped) {
    byType = { C: [], CH: [], CH2: [], CH3: [] };
    for (let i = 0; i < obsSorted.length; i++) byType[obsSorted[i].type].push(obsSorted[i]);
  }
  return { obsClean, obsSorted, allTyped, byType };
}

function pairObservedAndPredicted(obsInput, predList, preppedObs = null) {
  if (!obsInput || !predList.length) return [];
  // Case 1: Atom-ID keyed map -> match by atomId when keys intersect!
  if (!Array.isArray(obsInput) && typeof obsInput === 'object') {
    const byId = new Map();
    for (let i = 0; i < predList.length; i++) byId.set(predList[i].atomId, predList[i]);
    const matched = [];
    for (const [k, raw] of Object.entries(obsInput)) {
      const val = typeof raw === 'number' ? raw : Number(raw?.ppm ?? raw?.observed ?? raw?.shift);
      if (!Number.isFinite(val)) continue;
      const p = byId.get(k);
      if (p) matched.push({ atomId: k, observed: val, predicted: p.shift, hybridization: p.hybridization });
    }
    if (matched.length) return matched;
    // Fallback if atomIds differ across isomers: rank-sort the values!
    obsInput = Object.values(obsInput);
    preppedObs = null;
  }

  // Case 2: Unassigned list of experimental shifts -> sorted pairwise matching (with optional DEPT type matching!).
  const prep = preppedObs || prepareObservedArray(obsInput);
  const obsClean = prep.obsClean;
  if (!obsClean.length) return [];

  // Deduplicate symmetry-equivalent shifts if predList has more atoms than obsClean (e.g., para-symmetric rings).
  const predSortedAll = predList.slice().sort((a, b) => b.shift - a.shift);
  let predSorted = predSortedAll;
  if (predSortedAll.length > obsClean.length) {
    const collapsed = [];
    const totalLen = predSortedAll.length;
    for (let idx = 0; idx < totalLen; idx++) {
      const p = predSortedAll[idx];
      const prev = collapsed.length ? collapsed[collapsed.length - 1] : null;
      if (
        prev &&
        Math.abs(prev.shift - p.shift) < 1e-3 &&
        prev.carbonType === p.carbonType &&
        collapsed.length + (totalLen - idx) > obsClean.length
      ) {
        continue;
      }
      collapsed.push(p);
    }
    predSorted = collapsed;
  }

  // If experimental peaks carry DEPT types (C/CH/CH2/CH3) and predictions have carbonType, pair within each type first!
  if (prep.allTyped) {
    let allPredTyped = true;
    for (let i = 0; i < predSorted.length; i++) {
      if (!predSorted[i].carbonType) {
        allPredTyped = false;
        break;
      }
    }
    if (allPredTyped) {
      const pByType = { C: [], CH: [], CH2: [], CH3: [] };
      for (let i = 0; i < predSorted.length; i++) {
        const pt = pByType[predSorted[i].carbonType];
        if (pt) pt.push(predSorted[i]);
      }
      const groups = ['C', 'CH', 'CH2', 'CH3'];
      const paired = [];
      let typeCountsMatch = true;
      for (let gi = 0; gi < 4; gi++) {
        const t = groups[gi];
        const og = prep.byType[t];
        const pg = pByType[t];
        if (og.length !== pg.length) {
          typeCountsMatch = false;
          break;
        }
        for (let i = 0; i < og.length; i++) {
          paired.push({
            atomId: pg[i].atomId,
            observed: og[i].ppm,
            predicted: pg[i].shift,
            hybridization: pg[i].hybridization,
          });
        }
      }
      if (typeCountsMatch && paired.length) return paired;
    }
  }

  // Standard Goodman/Sarotti descending-order pairwise matching
  const obsSorted = prep.obsSorted;
  const m = Math.min(obsSorted.length, predSorted.length);
  const out = new Array(m);
  for (let i = 0; i < m; i++) {
    out[i] = {
      atomId: predSorted[i].atomId,
      observed: obsSorted[i].ppm,
      predicted: predSorted[i].shift,
      hybridization: predSorted[i].hybridization,
    };
  }
  return out;
}

function evaluateNucleusLikelihoods(pairs, nucleus, sigmaScale = 1.0) {
  const n = pairs.length;
  if (!n) {
    return {
      n: 0,
      logGoodman: 0,
      logUnscaled: 0,
      logScaled: 0,
      MAE: null,
      CMAD: null,
      RMSD: null,
      R2: null,
    };
  }
  const obs = new Array(n);
  const pred = new Array(n);
  for (let i = 0; i < n; i++) {
    obs[i] = pairs[i].observed;
    pred[i] = pairs[i].predicted;
  }
  const reg = fitLinearScaling(obs, pred);
  const gPar = DP4_PARAMS.goodman[nucleus];
  const sPar = DP4_PARAMS.dp4plus.scaled[nucleus];
  const uPar = DP4_PARAMS.dp4plus.unscaled[nucleus];

  const gInvSig = 1 / Math.max(1e-6, gPar.sigma * sigmaScale);
  const uSigSp2 = Math.max(1e-6, uPar.sp2.sigma * sigmaScale);
  const uInvSp2 = 1 / uSigSp2;
  const uLogSp2 = Math.log(uSigSp2);
  const uSigSp3 = Math.max(1e-6, uPar.sp3.sigma * sigmaScale);
  const uInvSp3 = 1 / uSigSp3;
  const uLogSp3 = Math.log(uSigSp3);

  const sSigSp2 = Math.max(1e-6, sPar.sp2.sigma * sigmaScale);
  const sInvSp2 = 1 / sSigSp2;
  const sLogSp2 = Math.log(sSigSp2);
  const sSigSp3 = Math.max(1e-6, sPar.sp3.sigma * sigmaScale);
  const sInvSp3 = 1 / sSigSp3;
  const sLogSp3 = Math.log(sSigSp3);

  let logGoodman = 0;
  let logUnscaled = 0;
  let logScaled = 0;
  let sumAbs = 0,
    sumSq = 0,
    sumScaledAbs = 0;

  const regScaled = reg.scaled;
  for (let i = 0; i < n; i++) {
    const rawErr = pred[i] - obs[i];
    const scaledErr = regScaled[i] - obs[i];
    const hyb = pairs[i].hybridization;
    const isSp2 = hyb === 'sp2' || hyb === 'sp';

    logGoodman += logStudentTTwoTailFast(scaledErr, gPar, gInvSig);
    if (isSp2) {
      logUnscaled += logStudentTPdfFast(rawErr, uPar.sp2, uInvSp2, uLogSp2);
      logScaled += logStudentTPdfFast(scaledErr, sPar.sp2, sInvSp2, sLogSp2);
    } else {
      logUnscaled += logStudentTPdfFast(rawErr, uPar.sp3, uInvSp3, uLogSp3);
      logScaled += logStudentTPdfFast(scaledErr, sPar.sp3, sInvSp3, sLogSp3);
    }

    sumAbs += Math.abs(rawErr);
    sumSq += rawErr * rawErr;
    sumScaledAbs += Math.abs(scaledErr);
  }

  return {
    n,
    logGoodman,
    logUnscaled,
    logScaled,
    MAE: +(sumAbs / n).toFixed(3),
    CMAD: +(sumScaledAbs / n).toFixed(3),
    RMSD: +Math.sqrt(sumSq / n).toFixed(3),
    R2: reg.r2,
  };
}

export function scoreCandidatesDP4Plus(candidates, observedData = {}, opts = {}) {
  if (!Array.isArray(candidates) || !candidates.length) {
    return {
      candidates: [],
      winner: null,
      provenance: {
        method: 'DP4/DP4+-Student-t',
        predictedShiftsUsed: true,
        warning: 'No candidates supplied.',
      },
    };
  }

  const includeExchangeable = Boolean(opts.includeExchangeable);
  const obsH = observedData.h1 ?? observedData['1H'] ?? observedData.H ?? null;
  const obsC = observedData.c13 ?? observedData['13C'] ?? observedData.C ?? null;
  const correlations = observedData.correlations || opts.correlations || null;
  const preppedObsH = Array.isArray(obsH) ? prepareObservedArray(obsH) : null;
  const preppedObsC = Array.isArray(obsC) ? prepareObservedArray(obsC) : null;

  const nCand = candidates.length;
  const evals = new Array(nCand);
  let anyHasH = false;
  let anyHasC = false;

  for (let idx = 0; idx < nCand; idx++) {
    const cand = candidates[idx];
    const usedEmpirical = !cand.predicted13C && !cand.predicted1H && !cand.c13 && !cand.h1;
    const autoPred = usedEmpirical && cand.molecule ? predictAtomShiftsRaw(cand.molecule) : null;
    const enriched = autoPred ? { ...cand, _autoPred: autoPred } : cand;
    const sigmaScale = opts.sigmaScale ?? (usedEmpirical ? 1.15 : 1.0);

    const predH = extractCandidateSeries(enriched, '1H', includeExchangeable);
    const predC = extractCandidateSeries(enriched, '13C', includeExchangeable);
    const pairsH = pairObservedAndPredicted(obsH, predH, preppedObsH);
    const pairsC = pairObservedAndPredicted(obsC, predC, preppedObsC);

    const hStat = evaluateNucleusLikelihoods(pairsH, '1H', sigmaScale);
    const cStat = evaluateNucleusLikelihoods(pairsC, '13C', sigmaScale);
    if (hStat.n > 0) anyHasH = true;
    if (cStat.n > 0) anyHasC = true;

    // 2D correlation graph consistency (HSQC/COSY/HMBC)
    let graphConsistency = null;
    if (typeof cand.graphProof?.satisfactionRate === 'number') {
      graphConsistency = Math.max(0, Math.min(1, cand.graphProof.satisfactionRate));
    } else if (Array.isArray(cand.graphProof?.correlations) && cand.molecule) {
      graphConsistency = diagnoseFuzzyCorrelations(cand.molecule, cand.graphProof.correlations).satisfactionRate;
    } else if (Array.isArray(correlations) && cand.molecule) {
      graphConsistency = diagnoseFuzzyCorrelations(cand.molecule, correlations).satisfactionRate;
    }

    evals[idx] = {
      id: cand.id ?? `cand_${idx + 1}`,
      name: cand.name ?? cand.id ?? `Candidate ${idx + 1}`,
      usedEmpirical,
      hStat,
      cStat,
      graphConsistency,
      logH_dp4plus: hStat.logUnscaled + hStat.logScaled,
      logC_dp4plus: cStat.logUnscaled + cStat.logScaled,
      log_uDP4plus: hStat.logUnscaled + cStat.logUnscaled,
      log_sDP4plus: hStat.logScaled + cStat.logScaled,
      log_DP4: hStat.logGoodman + cStat.logGoodman,
      log_DP4plus: hStat.logUnscaled + hStat.logScaled + cStat.logUnscaled + cStat.logScaled,
    };
  }

  const anyHasData = anyHasH || anyHasC;

  // Guard: if some candidates matched experimental data while another candidate had 0 matched atoms
  // (e.g., empty/incompatible candidate), penalize the 0-match candidate with -Infinity instead of log(1)=0!
  const lH = new Array(nCand), lC = new Array(nCand), lU = new Array(nCand);
  const lS = new Array(nCand), lDP4 = new Array(nCand), lDP4p = new Array(nCand);
  for (let i = 0; i < nCand; i++) {
    const e = evals[i];
    const noMatch = anyHasData && e.hStat.n === 0 && e.cStat.n === 0;
    lH[i] = anyHasH && e.hStat.n === 0 ? -Infinity : e.logH_dp4plus;
    lC[i] = anyHasC && e.cStat.n === 0 ? -Infinity : e.logC_dp4plus;
    lU[i] = noMatch ? -Infinity : e.log_uDP4plus;
    lS[i] = noMatch ? -Infinity : e.log_sDP4plus;
    lDP4[i] = noMatch ? -Infinity : e.log_DP4;
    lDP4p[i] = noMatch ? -Infinity : e.log_DP4plus;
  }
  const pH = logSumExpNormalize(lH);
  const pC = logSumExpNormalize(lC);
  const pU = logSumExpNormalize(lU);
  const pS = logSumExpNormalize(lS);
  const pDP4 = logSumExpNormalize(lDP4);
  const pDP4plus = logSumExpNormalize(lDP4p);

  const results = new Array(nCand);
  let totH = 0, totC = 0, totDP4 = 0, totDP4p = 0;
  let anyEmpirical = false;

  for (let i = 0; i < nCand; i++) {
    const e = evals[i];
    const H_prob = pH[i] * 100;
    const C_prob = pC[i] * 100;
    const uDP4plus_prob = pU[i] * 100;
    const sDP4plus_prob = pS[i] * 100;
    const DP4_prob = pDP4[i] * 100;
    const DP4plus_prob = pDP4plus[i] * 100;
    totH += H_prob;
    totC += C_prob;
    totDP4 += DP4_prob;
    totDP4p += DP4plus_prob;
    if (e.usedEmpirical) anyEmpirical = true;

    const cFit = e.cStat.MAE !== null ? Math.exp(-e.cStat.MAE / 5.0) : null;
    const hFit = e.hStat.MAE !== null ? Math.exp(-e.hStat.MAE / 0.45) : null;
    const shiftQuality =
      cFit !== null && hFit !== null ? 0.55 * cFit + 0.45 * hFit : cFit ?? hFit ?? 0.5;
    let verifyScore;
    if (e.graphConsistency !== null) {
      verifyScore = (0.5 * pDP4plus[i] + 0.2 * shiftQuality + 0.3 * e.graphConsistency) * 100;
      if (e.graphConsistency < 0.5) verifyScore *= 0.5 + e.graphConsistency;
    } else {
      verifyScore = (0.72 * pDP4plus[i] + 0.28 * shiftQuality) * 100;
    }

    results[i] = {
      id: e.id,
      name: e.name,
      H_prob,
      C_prob,
      uDP4plus_prob,
      sDP4plus_prob,
      DP4_prob,
      DP4plus_prob,
      verifyScore: +Math.max(0, Math.min(100, verifyScore)).toFixed(2),
      graphSatisfactionRate: e.graphConsistency !== null ? +e.graphConsistency.toFixed(4) : null,
      metrics: {
        '1H': { n: e.hStat.n, MAE: e.hStat.MAE, CMAD: e.hStat.CMAD, RMSD: e.hStat.RMSD, R2: e.hStat.R2 },
        '13C': { n: e.cStat.n, MAE: e.cStat.MAE, CMAD: e.cStat.CMAD, RMSD: e.cStat.RMSD, R2: e.cStat.R2 },
      },
      usedEmpiricalShifts: e.usedEmpirical,
    };
  }

  const ranked = results.slice().sort((a, b) => b.DP4plus_prob - a.DP4plus_prob);
  const winner = ranked[0] || null;

  return {
    candidates: results,
    ranked,
    winner: winner
      ? { id: winner.id, name: winner.name, DP4plus_prob: winner.DP4plus_prob, verifyScore: winner.verifyScore }
      : null,
    totals: {
      H_prob: totH,
      C_prob: totC,
      DP4_prob: totDP4,
      DP4plus_prob: totDP4p,
    },
    provenance: {
      method: 'Goodman-DP4 + Sarotti-DP4+ (log-sum-exp Student-t)',
      predictedShiftsUsed: anyEmpirical,
      note: 'Probabilities compare ONLY the supplied candidate pool (closed-world assumption); always verify 2D correlations.',
    },
  };
}

// ---------- 7. ACD/SE-Style Fuzzy Correlation Diagnostic ----------
function findShortestPaths(g, startId, targetId, maxLen = 6) {
  if (startId === targetId) return [[startId]];
  const startIdx = g.idToIdx.get(startId);
  const targetIdx = g.idToIdx.get(targetId);
  if (startIdx === undefined || targetIdx === undefined) return [];
  const N = g.nodesArr.length;
  const distMat = ensureDistMat(g);
  const d = distMat[startIdx * N + targetIdx];
  if (d < 0 || d > maxLen) return [];

  const results = [];
  const queue = [[startIdx]];
  const adjIdx = g.adjIdx;
  const idxToId = g.idxToId;
  for (let head = 0; head < queue.length; head++) {
    const path = queue[head];
    if (path.length - 1 === d) {
      if (path[path.length - 1] === targetIdx) {
        const idPath = new Array(path.length);
        for (let i = 0; i < path.length; i++) idPath[i] = idxToId[path[i]];
        results.push(idPath);
      }
      continue;
    }
    const u = path[path.length - 1];
    const rem = d - path.length;
    const edges = adjIdx[u];
    for (let k = 0; k < edges.length; k++) {
      const v = edges[k].toIdx;
      if (distMat[v * N + targetIdx] === rem && !path.includes(v)) {
        queue.push([...path, v]);
      }
    }
  }
  return results;
}

function classifyFourBondGeometry(g, paths) {
  let conjugated = false;
  let allylic = false;
  let aromatic = false;
  let wZigZag = false;
  let ringPlanar = false;

  for (const path of paths) {
    // path has 4 heavy atoms [A, B, C, D] for 4J_CH (3 heavy bonds) or 3 heavy atoms [A, B, C] for 4J_HH (2 heavy bonds)
    const edges = [];
    for (let i = 0; i < path.length - 1; i++) {
      const k = edgeKey(path[i], path[i + 1]);
      edges.push({
        u: path[i],
        v: path[i + 1],
        order: g.bondMap.get(k) || 1,
        arom: g.aromEdges.has(k),
      });
    }
    const aromCount = edges.filter(e => e.arom).length;
    const dblCount = edges.filter(e => e.order === 2).length;
    if (aromCount >= 2) aromatic = true;
    if (aromCount + dblCount >= 2) conjugated = true;
    if (dblCount >= 1 || aromCount >= 1) allylic = true;

    // Check 2D zig-zag "W" geometry on 4-atom paths (alternating left/right bends!)
    if (path.length === 4) {
      const pts = path.map(id => g.nodes.get(id));
      if (pts.every(p => p && p.x !== null && p.y !== null)) {
        const v1x = pts[1].x - pts[0].x,
          v1y = pts[1].y - pts[0].y;
        const v2x = pts[2].x - pts[1].x,
          v2y = pts[2].y - pts[1].y;
        const v3x = pts[3].x - pts[2].x,
          v3y = pts[3].y - pts[2].y;
        const cross1 = v1x * v2y - v1y * v2x;
        const cross2 = v2x * v3y - v2y * v3x;
        if (cross1 * cross2 < -1e-6) wZigZag = true;
      }
      // Also check if intermediate atoms sit in a rigid 5- or 6-membered ring (1,3-diequatorial W-coupling)
      const sharedRing = g.rings.some(r => r.length <= 6 && path.filter(id => r.includes(id)).length >= 3);
      if (sharedRing) ringPlanar = true;
    }
    if (path.length === 3) {
      // 3 heavy atoms [A, B, C] -> H-A-B-C-H 4J_HH W-coupling if in rigid ring or allylic/meta-aromatic
      const sharedRing = g.rings.some(r => r.length <= 6 && path.every(id => r.includes(id)));
      if (sharedRing) ringPlanar = true;
    }
  }

  if (aromatic) return { motif: '4J-aromatic-conjugated', plausibility: 0.86, zh: '芳环共轭四键远程偶合', en: 'conjugated aromatic 4J long-range pathway' };
  if (conjugated) return { motif: '4J-conjugated', plausibility: 0.82, zh: '共轭 π 体系四键偶合', en: 'conjugated pi-system 4J pathway' };
  if (wZigZag || ringPlanar) return { motif: '4J-W-coupling', plausibility: 0.76, zh: 'W-型（锯齿/刚性环）四键偶合', en: 'W-coupling / zig-zag planar 4J pathway' };
  if (allylic) return { motif: '4J-allylic', plausibility: 0.78, zh: '烯丙位/苯甲位四键偶合', en: 'allylic / benzylic 4J pathway' };
  return { motif: '4J-saturated-weak', plausibility: 0.35, zh: '柔性饱和四键弱偶合（非常规）', en: 'non-standard saturated 4J pathway (low plausibility)' };
}

export function diagnoseFuzzyCorrelations(molecule, correlations = [], opts = {}) {
  const g = buildChemicalGraph(molecule);
  if (!g) {
    return {
      satisfactionRate: 0,
      overallStatus: 'conflict',
      standardCount: 0,
      fuzzyCount: 0,
      conflictCount: correlations.length,
      diagnostics: [],
    };
  }

  // Allow passing a walkthrough spec directly by harvesting steps[].arrows if correlations omitted.
  const corrList = Array.isArray(correlations) ? correlations : [];
  const diagnostics = [];
  let standardCount = 0;
  let fuzzyCount = 0;
  let conflictCount = 0;
  let scoreSum = 0;

  for (let i = 0; i < corrList.length; i++) {
    const c = corrList[i];
    const kind = String(c.kind || c.type || 'hmbc').toLowerCase().replace(/[^a-z0-9]/g, '');
    const from = c.from;
    const to = c.to;
    const id = c.id || `corr_${i + 1}`;

    if (!g.nodes.has(from) || !g.nodes.has(to)) {
      conflictCount++;
      diagnostics.push({
        id,
        kind,
        from,
        to,
        bondDistance: null,
        jBonds: null,
        status: 'conflict',
        nonStandard: true,
        plausibility: 0,
        motif: 'unknown-atom',
        rationale: {
          zh: `原子 ${!g.nodes.has(from) ? from : to} 不在当前候选结构中。`,
          en: `Atom ${!g.nodes.has(from) ? from : to} does not exist in this candidate structure.`,
        },
        suggestions: ['Verify atom ID mapping between spectrum assignment and candidate structure.'],
      });
      continue;
    }

    const d = getDist(g, from, to);
    const fromNode = g.nodes.get(from);
    const toNode = g.nodes.get(to);

    if (d === undefined) {
      conflictCount++;
      diagnostics.push({
        id,
        kind,
        from,
        to,
        bondDistance: Infinity,
        jBonds: null,
        status: 'conflict',
        nonStandard: true,
        plausibility: 0,
        motif: 'disconnected',
        rationale: {
          zh: `${from} 与 ${to} 位于不相连的分子片段中，不可能出现穿键相关。`,
          en: `${from} and ${to} belong to disconnected fragments; through-bond correlation is impossible.`,
        },
        suggestions: ['Connect fragments or re-evaluate whether the sample is a mixture (check DOSY).'],
      });
      continue;
    }

    let status = 'standard';
    let nonStandard = false;
    let plausibility = 1.0;
    let motif = 'standard';
    let jBonds = null;
    let rationale = { zh: '', en: '' };
    const suggestions = [];

    const fromIdx = g.idToIdx.get(from);
    const distMat = ensureDistMat(g);
    const gN = g.nodesArr.length;
    const distBase = fromIdx * gN;
    const nearbyTargets = (minD, maxD, filterFn = () => true) => {
      const out = [];
      for (let ai = 0; ai < g.realCount; ai++) {
        const dd = distMat[distBase + ai];
        if (dd >= minD && dd <= maxD && filterFn(g.nodesArr[ai])) {
          out.push(g.idxToId[ai]);
        }
      }
      return out;
    };

    if (kind === 'hsqc' || kind === 'hmqc' || kind === 'hsqcme') {
      jBonds = d === 0 ? 1 : d + 1;
      const valid = (d === 0 && fromNode.h >= 1) || (d === 1 && (fromNode.el === 'H' || toNode.el === 'H'));
      if (valid) {
        motif = '1J-CH';
        rationale = { zh: `标准一步 ¹J_CH 直接相关（${from}）。`, en: `Standard 1-bond HSQC/HMQC correlation on ${from}.` };
      } else {
        status = 'conflict';
        nonStandard = true;
        plausibility = 0.02;
        motif = d === 0 ? 'quaternary-no-H' : 'non-1J-hsqc';
        rationale = {
          zh: d === 0 ? `${from} 在候选结构中无直接相连氢（季碳），无法给出 HSQC 峰。` : `HSQC 仅反映 1 键 C–H 相关，但 ${from}→${to} 相隔 ${d} 根重原子键。`,
          en: d === 0 ? `${from} has 0 attached hydrogens (quaternary) and cannot produce an HSQC peak.` : `HSQC requires a 1-bond C–H path, but ${from}→${to} spans ${d} heavy-atom bonds.`,
        };
        suggestions.push(`Check if ${from} and ${to} were swapped or if this peak is actually an HMBC/H2BC leak.`);
      }
    } else if (kind === 'h2bc') {
      jBonds = d + 1;
      if (d === 1 && toNode.el === 'C' && toNode.h >= 1) {
        motif = '2J-CH-H2BC';
        rationale = { zh: `标准 H2BC 两键选择性相关（${from}-H → 邻位质子化碳 ${to}）。`, en: `Standard selective 2-bond H2BC correlation (${from}-H to protonated neighbor ${to}).` };
      } else if (d === 2 && toNode.h >= 1) {
        status = 'fuzzy-nonstandard';
        nonStandard = true;
        plausibility = 0.35;
        motif = '3J-H2BC-leak';
        rationale = { zh: `非常规三键 H2BC 弱相关（偶合较大时偶见）。`, en: `Unusual 3-bond H2BC breakthrough (occasionally seen for large 3J_HH).` };
        suggestions.push(`Candidate protonated 2-bond neighbors of ${from}: ${nearbyTargets(1, 1, n => n.el === 'C' && n.h >= 1).join(', ') || 'none'}.`);
      } else {
        status = 'conflict';
        nonStandard = true;
        plausibility = 0.05;
        motif = toNode.h === 0 ? 'H2BC-quaternary-target' : 'H2BC-out-of-range';
        rationale = {
          zh: toNode.h === 0 ? `H2BC 不会检测季碳 ${to}（需至少连 1 个 H）。` : `H2BC ${from}→${to} 跨度为 ${jBonds} 键，超出 2 键范围。`,
          en: toNode.h === 0 ? `H2BC suppresses quaternary carbon ${to} (requires protonated target).` : `H2BC ${from}→${to} spans ${jBonds} bonds, outside 2-bond selectivity.`,
        };
        suggestions.push(`Re-check 1-bond protonated carbon neighbors of ${from}: ${nearbyTargets(1, 1, n => n.el === 'C' && n.h >= 1).join(', ') || 'none'}.`);
      }
    } else if (kind === 'inadequate' || kind === '11adequate' || kind === 'adequate') {
      jBonds = d;
      if (d === 1) {
        motif = '1J-CC';
        rationale = { zh: `标准直接碳-碳一键连接（¹J_CC）。`, en: `Standard direct 1-bond C–C connectivity (${from}–${to}).` };
      } else {
        status = 'conflict';
        nonStandard = true;
        plausibility = 0.03;
        motif = 'non-1J-CC';
        rationale = {
          zh: `${kind.toUpperCase()} 要求直接相连碳键（d=1），但 ${from} 与 ${to} 相隔 ${d} 键。`,
          en: `${kind.toUpperCase()} requires direct C–C bond (d=1), but ${from}–${to} are ${d} bonds apart.`,
        };
        suggestions.push(`Direct carbon neighbors of ${from}: ${nearbyTargets(1, 1, n => n.el === 'C').join(', ') || 'none'}.`);
      }
    } else if (kind === 'cosy') {
      jBonds = d + 2;
      if (d === 0 && fromNode.h >= 2) {
        motif = '2J-geminal-COSY';
        rationale = { zh: `标准偕二质子 ²J_HH COSY 相关（非对映异位 CH2）。`, en: `Standard geminal 2J_HH COSY correlation on ${from}.` };
      } else if (d === 1 && fromNode.h >= 1 && toNode.h >= 1) {
        motif = '3J-vicinal-COSY';
        rationale = { zh: `标准邻位 ³J_HH COSY 相关（${from}–${to}）。`, en: `Standard vicinal 3J_HH COSY correlation (${from}–${to}).` };
      } else if (d === 2 && fromNode.h >= 1 && toNode.h >= 1) {
        const paths = findShortestPaths(g, from, to, 3);
        const geom = classifyFourBondGeometry(g, paths);
        status = 'fuzzy-nonstandard';
        nonStandard = true;
        plausibility = geom.plausibility;
        motif = geom.motif;
        rationale = {
          zh: `非常规四键 ⁴J_HH COSY（${geom.zh}）。`,
          en: `Non-standard 4J_HH COSY (${geom.en}).`,
        };
        suggestions.push(`Allow 4J long-range COSY (allylic / meta-aromatic / W-coupling) or inspect weak cross-peak threshold.`);
      } else {
        status = 'conflict';
        nonStandard = true;
        plausibility = 0.05;
        motif = 'COSY-out-of-range';
        rationale = {
          zh: `COSY ${from}→${to} 为 ${jBonds}J_HH，超出常规 2–3 键范围。`,
          en: `COSY ${from}→${to} corresponds to ${jBonds}J_HH, beyond normal 2–3 bond coupling.`,
        };
        suggestions.push(`Standard vicinal neighbors of ${from}: ${nearbyTargets(1, 1, n => n.h >= 1).join(', ') || 'none'}.`);
      }
    } else if (kind === 'tocsy') {
      jBonds = d + 2;
      if (d <= 5 && fromNode.h >= 1 && toNode.h >= 1) {
        motif = `${jBonds}J-TOCSY-spin-system`;
        rationale = { zh: `同一自旋体系内的 TOCSY 接力相关（${d} 根重原子键）。`, en: `TOCSY relay correlation within spin system (${d} heavy-atom bonds).` };
      } else {
        status = 'conflict';
        nonStandard = true;
        plausibility = 0.1;
        motif = 'TOCSY-long-or-quaternary';
        rationale = { zh: `TOCSY 跨度过远或端点缺少质子。`, en: `TOCSY path is too long or an endpoint lacks protons.` };
      }
    } else if (kind === 'noesy' || kind === 'roesy') {
      jBonds = null;
      motif = 'through-space-NOE';
      rationale = {
        zh: `${kind.toUpperCase()} 为穿空间偶极相关（不受 2–3 键拓扑限制），请结合 3D 距离 / stereo.mjs 检验。`,
        en: `${kind.toUpperCase()} is a through-space dipolar correlation (not bond-path limited); verify via 3D distance restraints.`,
      };
    } else {
      // HMBC (default)
      jBonds = d + 1;
      if (d === 1 || d === 2) {
        motif = `${jBonds}J-HMBC`;
        rationale = {
          zh: `标准 ${jBonds}J_CH HMBC 相关（${from}-H → ${to}，相隔 ${d} 根重原子键）。`,
          en: `Standard ${jBonds}J_CH HMBC correlation (${from}-H to ${to}, ${d} heavy-atom bonds).`,
        };
      } else if (d === 3) {
        const paths = findShortestPaths(g, from, to, 4);
        const geom = classifyFourBondGeometry(g, paths);
        status = 'fuzzy-nonstandard';
        nonStandard = true;
        plausibility = geom.plausibility;
        motif = geom.motif;
        rationale = {
          zh: `检测到非常规四键 ⁴J_CH HMBC（${from}-H → ${to}）：${geom.zh}（合理度 ${Math.round(geom.plausibility * 100)}%）。`,
          en: `Non-standard 4J_CH HMBC flagged (${from}-H to ${to}): ${geom.en} (plausibility ${Math.round(geom.plausibility * 100)}%).`,
        };
        const stdCands = nearbyTargets(1, 2, n => n.el === 'C');
        suggestions.push(
          `ACD/SE Fuzzy Mode: allow 1 non-standard 4J correlation (${geom.motif}) before rejecting this structure.`
        );
        if (stdCands.length) {
          suggestions.push(
            `Verify ¹³C peak assignment of ${to} is not overlapped with standard 2–3J carbons from ${from}: ${stdCands.join(', ')}.`
          );
        }
      } else if (d === 0) {
        status = 'conflict';
        nonStandard = true;
        plausibility = 0.15;
        motif = '1J-HMBC-breakthrough';
        rationale = {
          zh: `${from}→${to} 为一步 ¹J_CH（可能是 HMBC 中未完全滤除的 1J 卫星突破峰）。`,
          en: `${from}→${to} is a 1-bond path (likely a 1J_CH breakthrough doublet in HMBC, not a 2–3J correlation).`,
        };
        suggestions.push('Check for symmetric 1J_CH doublet flanking the HSQC proton frequency (~125–160 Hz splitting).');
      } else {
        status = 'conflict';
        nonStandard = true;
        plausibility = 0.03;
        motif = `${jBonds}J-HMBC-conflict`;
        rationale = {
          zh: `严重冲突：HMBC ${from}-H → ${to} 在该候选结构中相隔 ${d} 根重原子键（${jBonds}J_CH），超出常规及 W-偶合范围。`,
          en: `Structural conflict: HMBC ${from}-H to ${to} spans ${d} heavy-atom bonds (${jBonds}J_CH), incompatible with standard or 4J pathways.`,
        };
        const stdCands = nearbyTargets(1, 2, n => n.el === 'C');
        suggestions.push(
          `Check alternative regioisomer bringing ${to} within 1–2 heavy-atom bonds of ${from}, or verify if ${to} is misassigned.`
        );
        if (stdCands.length) {
          suggestions.push(`Carbons currently within standard 2–3J range of ${from}: ${stdCands.join(', ')}.`);
        }
      }
    }

    if (status === 'standard') standardCount++;
    else if (status === 'fuzzy-nonstandard') fuzzyCount++;
    else conflictCount++;
    scoreSum += plausibility;

    diagnostics.push({
      id,
      kind,
      from,
      to,
      label: c.label || `${from}→${to}`,
      bondDistance: d,
      jBonds,
      status,
      nonStandard,
      plausibility: +plausibility.toFixed(3),
      motif,
      rationale,
      suggestions,
    });
  }

  const total = diagnostics.length;
  const satisfactionRate = total ? +(scoreSum / total).toFixed(4) : 1;
  const overallStatus = conflictCount > 0 ? 'conflict' : fuzzyCount > 0 ? 'fuzzy-resolved' : 'consistent';

  return {
    satisfactionRate,
    overallStatus,
    total,
    standardCount,
    fuzzyCount,
    conflictCount,
    diagnostics,
  };
}

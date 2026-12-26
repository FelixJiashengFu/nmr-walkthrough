// Zero-dependency physical-organic & signal-processing NMR algorithms (MIT).
// All predictions/estimates are explicitly tagged as computational helpers and
// never substitute for measured source data.

// ---------- 1. Hoye recursive first-order multiplet deconvolution ----------
// Reference: T. R. Hoye, P. R. Hanson, J. R. Vyvyan, J. Org. Chem. 1994, 59, 4096;
//            T. R. Hoye, H. Zhao, J. Org. Chem. 2002, 67, 4014.
// Given a list of peak line positions (in Hz, or ppm + mhz), recursively peels
// off doublet splittings from outermost line spacings to recover exact J values,
// center frequency, IUPAC multiplicity, residual error and roof/second-order flag.
export function deconvolveMultipletHoye(lines, { mhz = null, tolHz = 0.6, intensities = null } = {}) {
  if (!Array.isArray(lines) || !lines.length) throw new Error('lines must be a non-empty array');
  const raw = lines.map(Number);
  if (raw.some(v => !Number.isFinite(v))) throw new Error('lines must contain finite numbers');
  // Accept either ppm (when mhz is supplied and values look like ppm) or direct Hz.
  const isPpm = Number.isFinite(mhz) && mhz > 0;
  const hz = (isPpm ? raw.map(v => v * mhz) : raw.slice()).sort((a, b) => a - b);
  const nLines = hz.length;
  const centerHz = (hz[0] + hz[nLines - 1]) / 2;
  const centerPpm = isPpm ? +(centerHz / mhz).toFixed(4) : null;

  if (nLines === 1) {
    return {
      centerHz: +centerHz.toFixed(2),
      centerPpm,
      mult: 's',
      J: [],
      residualHz: 0,
      firstOrder: true,
      roofRatio: 1,
      derivation: isPpm
        ? `singlet at δ ${raw[0]} ppm (${centerHz.toFixed(1)} Hz)`
        : `singlet at ${centerHz.toFixed(1)} Hz`,
    };
  }

  // Build weighted line histogram (handles coincident/degenerate lines in triplets, quartets, etc.).
  // For intensity-weighted lines, normalize smallest outer line to 1; else estimate multiplicities.
  let weights;
  if (Array.isArray(intensities) && intensities.length === nLines && intensities.every(v => v > 0)) {
    // Pair raw with intensities and sort by frequency.
    const paired = raw
      .map((v, i) => ({ f: isPpm ? v * mhz : v, w: intensities[i] }))
      .sort((a, b) => a.f - b.f);
    const outerMin = Math.min(paired[0].w, paired[nLines - 1].w);
    weights = paired.map(p => Math.max(1, Math.round(p.w / outerMin)));
  } else {
    weights = estimateLineWeights(hz, tolHz);
  }

  // Expand weighted list into individual component frequencies.
  let pool = [];
  for (let i = 0; i < nLines; i++) {
    for (let k = 0; k < weights[i]; k++) pool.push(hz[i]);
  }
  pool.sort((a, b) => a - b);

  // If pool size is not a power of 2, try standard unweighted symmetric peel fallback.
  const peelResult = peelDoublets(pool, tolHz);
  let js = peelResult.J;
  let residualHz = peelResult.residualHz;
  let firstOrder = peelResult.ok;

  if (!firstOrder) {
    // Fallback: equal-spacing check for simple t/q/quint/sext/sept without intensity info.
    const diffs = [];
    for (let i = 1; i < nLines; i++) diffs.push(hz[i] - hz[i - 1]);
    const meanJ = diffs.reduce((s, d) => s + d, 0) / diffs.length;
    const maxDev = Math.max(...diffs.map(d => Math.abs(d - meanJ)));
    if (maxDev <= tolHz && nLines <= 8) {
      js = Array(nLines - 1).fill(meanJ);
      residualHz = maxDev;
      firstOrder = true;
    }
  }

  // Collapse identical J values (within tolHz) into t / q / quint / sext / sept.
  const sortedJ = js.slice().sort((a, b) => b - a);
  const grouped = [];
  for (const j of sortedJ) {
    const prev = grouped.at(-1);
    if (prev && Math.abs(prev.mean - j) <= tolHz) {
      prev.vals.push(j);
      prev.mean = prev.vals.reduce((a, b) => a + b, 0) / prev.vals.length;
    } else {
      grouped.push({ vals: [j], mean: j });
    }
  }
  const MULT_WORD = { 1: 'd', 2: 't', 3: 'q', 4: 'quint', 5: 'sext', 6: 'sept' };
  const mult = firstOrder
    ? grouped.map(g => MULT_WORD[g.vals.length] || 'd'.repeat(g.vals.length)).join('') || 's'
    : 'm';
  const finalJ = firstOrder ? grouped.map(g => +g.mean.toFixed(2)) : [];

  // Roof effect / second-order asymmetry metric when intensities are supplied.
  let roofRatio = 1;
  let roofDetected = false;
  if (Array.isArray(intensities) && intensities.length === nLines && intensities.every(v => v > 0)) {
    const paired = raw
      .map((v, i) => ({ f: isPpm ? v * mhz : v, w: intensities[i] }))
      .sort((a, b) => a.f - b.f);
    const left = paired[0].w,
      right = paired[nLines - 1].w;
    roofRatio = +(Math.max(left, right) / Math.min(left, right)).toFixed(2);
    if (roofRatio >= 1.25) roofDetected = true;
  }
  if (!firstOrder) roofDetected = true;

  const spanHz = hz[nLines - 1] - hz[0];
  const derivation = isPpm
    ? `Hoye deconvolution of ${nLines} lines (${Math.max(...raw)}–${Math.min(...raw)} ppm at ${mhz} MHz, span ${spanHz.toFixed(2)} Hz): ` +
      (firstOrder
        ? `${mult}, J = ${finalJ.map(v => v.toFixed(1)).join(', ')} Hz (±${Math.max(0.1, residualHz).toFixed(2)} Hz)`
        : `non-first-order / unresolved multiplet (residual ${residualHz.toFixed(2)} Hz)`)
    : `Hoye deconvolution of ${nLines} lines (${hz[0].toFixed(2)}–${hz[nLines - 1].toFixed(2)} Hz): ` +
      (firstOrder
        ? `${mult}, J = ${finalJ.map(v => v.toFixed(1)).join(', ')} Hz (±${Math.max(0.1, residualHz).toFixed(2)} Hz)`
        : `non-first-order / unresolved multiplet (residual ${residualHz.toFixed(2)} Hz)`);

  return {
    centerHz: +centerHz.toFixed(2),
    centerPpm,
    mult,
    J: finalJ,
    residualHz: +residualHz.toFixed(3),
    firstOrder,
    roofRatio,
    roofDetected,
    derivation,
  };
}

function estimateLineWeights(hz, tolHz) {
  const n = hz.length;
  // Power-of-2 distinct lines (d, dd, ddd, dddd): all weights 1.
  if ((n & (n - 1)) === 0) return Array(n).fill(1);
  // Check binomial patterns for pure t (3), q (4), quint (5), sext (6), sept (7).
  const diffs = [];
  for (let i = 1; i < n; i++) diffs.push(hz[i] - hz[i - 1]);
  const mean = diffs.reduce((a, b) => a + b, 0) / diffs.length;
  if (diffs.every(d => Math.abs(d - mean) <= tolHz)) {
    const out = [];
    const k = n - 1;
    for (let i = 0; i <= k; i++) {
      let c = 1;
      for (let j = 1; j <= i; j++) c = (c * (k - j + 1)) / j;
      out.push(c);
    }
    return out;
  }
  // Common 6-line dt (1:2:1:1:2:1) or 9-line tt (1:2:1:2:4:2:1:2:1) heuristics.
  if (n === 6) return [1, 2, 1, 1, 2, 1];
  if (n === 9) return [1, 2, 1, 2, 4, 2, 1, 2, 1];
  return Array(n).fill(1);
}

function peelDoublets(pool, tolHz) {
  let cur = pool.slice().sort((a, b) => a - b);
  const J = [];
  let maxResid = 0;
  let guard = 0;
  while (cur.length > 1 && guard++ < 8) {
    if (cur.length % 2 !== 0) return { ok: false, J, residualHz: Infinity };
    // Candidate J from smallest outer spacing (first distinct line from cur[0]).
    let jCand = 0;
    for (let i = 1; i < cur.length; i++) {
      if (cur[i] - cur[0] > 1e-6) {
        jCand = cur[i] - cur[0];
        break;
      }
    }
    if (jCand <= 0) {
      // All remaining lines coincident: done.
      break;
    }
    const used = new Uint8Array(cur.length);
    const next = [];
    const pairSpacings = [];
    let ok = true;
    for (let i = 0; i < cur.length; i++) {
      if (used[i]) continue;
      // Find closest unused partner at cur[i] + jCand.
      let best = -1,
        bestErr = Infinity;
      for (let k = i + 1; k < cur.length; k++) {
        if (used[k]) continue;
        const err = Math.abs(cur[k] - cur[i] - jCand);
        if (err < bestErr) {
          bestErr = err;
          best = k;
        }
      }
      if (best < 0 || bestErr > tolHz) {
        ok = false;
        break;
      }
      used[i] = used[best] = 1;
      pairSpacings.push(cur[best] - cur[i]);
      next.push((cur[i] + cur[best]) / 2);
      if (bestErr > maxResid) maxResid = bestErr;
    }
    if (!ok) return { ok: false, J, residualHz: maxResid || tolHz * 2 };
    const meanJ = pairSpacings.reduce((a, b) => a + b, 0) / pairSpacings.length;
    J.push(meanJ);
    cur = next.sort((a, b) => a - b);
  }
  const spread = cur.length > 1 ? cur.at(-1) - cur[0] : 0;
  return { ok: spread <= tolHz, J, residualHz: Math.max(maxResid, spread) };
}

// ---------- 2. Gottlieb (1997) & Fulmer (2010) solvent & impurity table ----------
// Reference: H. E. Gottlieb et al., J. Org. Chem. 1997, 62, 7512–7515;
//            G. R. Fulmer et al., Organometallics 2010, 29, 2176–2179.
export const SOLVENT_IMPURITIES = {
  CDCl3: {
    '1H': [
      { name: 'Residual CHCl3', zh: '残留氯仿', ppm: 7.26, mult: 's' },
      { name: 'H2O (water)', zh: '水峰', ppm: 1.56, mult: 's' },
      { name: 'Silicone grease', zh: '硅脂', ppm: 0.07, mult: 's' },
      { name: 'H grease (CH2)', zh: '烃类油脂 (CH2)', ppm: 1.26, mult: 'br' },
      { name: 'H grease (CH3)', zh: '烃类油脂 (CH3)', ppm: 0.86, mult: 'm' },
      { name: 'TMS', zh: '四甲基硅烷 (TMS)', ppm: 0.0, mult: 's' },
      { name: 'Acetone', zh: '丙酮', ppm: 2.17, mult: 's' },
      { name: 'Acetonitrile', zh: '乙腈', ppm: 2.1, mult: 's' },
      { name: 'Benzene', zh: '苯', ppm: 7.36, mult: 's' },
      { name: 'Dichloromethane (DCM)', zh: '二氯甲烷', ppm: 5.3, mult: 's' },
      { name: 'Diethyl ether (CH2)', zh: '乙醚 (CH2)', ppm: 3.48, mult: 'q', J: 7 },
      { name: 'Diethyl ether (CH3)', zh: '乙醚 (CH3)', ppm: 1.21, mult: 't', J: 7 },
      { name: 'DMF (CH)', zh: 'DMF (CHO)', ppm: 8.02, mult: 's' },
      { name: 'DMF (CH3)', zh: 'DMF (CH3)', ppm: 2.96, mult: 's' },
      { name: 'DMF (CH3)', zh: 'DMF (CH3)', ppm: 2.88, mult: 's' },
      { name: 'DMSO', zh: '二甲亚砜', ppm: 2.62, mult: 's' },
      { name: 'Ethanol (CH2)', zh: '乙醇 (CH2)', ppm: 3.72, mult: 'q', J: 7 },
      { name: 'Ethanol (CH3)', zh: '乙醇 (CH3)', ppm: 1.25, mult: 't', J: 7 },
      { name: 'Ethyl acetate (CH2)', zh: '乙酸乙酯 (CH2)', ppm: 4.12, mult: 'q', J: 7.1 },
      { name: 'Ethyl acetate (COCH3)', zh: '乙酸乙酯 (CH3CO)', ppm: 2.05, mult: 's' },
      { name: 'Ethyl acetate (CH3)', zh: '乙酸乙酯 (CH3)', ppm: 1.26, mult: 't', J: 7.1 },
      { name: 'n-Hexane (CH2)', zh: '正己烷 (CH2)', ppm: 1.26, mult: 'm' },
      { name: 'n-Hexane (CH3)', zh: '正己烷 (CH3)', ppm: 0.88, mult: 't', J: 6.9 },
      { name: 'Methanol (CH3)', zh: '甲醇 (CH3)', ppm: 3.49, mult: 's' },
      { name: 'THF (CH2O)', zh: '四氢呋喃 (CH2O)', ppm: 3.76, mult: 'm' },
      { name: 'THF (CH2)', zh: '四氢呋喃 (CH2)', ppm: 1.85, mult: 'm' },
      { name: 'Toluene (CH3)', zh: '甲苯 (CH3)', ppm: 2.36, mult: 's' },
      { name: 'Toluene (Ar)', zh: '甲苯 (Ar)', ppm: 7.17, mult: 'm' },
      { name: 'BHT (t-Bu)', zh: '抗氧剂 BHT (叔丁基)', ppm: 1.43, mult: 's' },
    ],
    '13C': [
      { name: 'CDCl3 solvent (t)', zh: 'CDCl3 溶剂三重峰', ppm: 77.16, mult: 't' },
      { name: 'Silicone grease', zh: '硅脂', ppm: 1.04, mult: 's' },
      { name: 'Dichloromethane (DCM)', zh: '二氯甲烷', ppm: 53.52, mult: 's' },
      { name: 'Acetone (CH3)', zh: '丙酮 (CH3)', ppm: 30.92, mult: 's' },
      { name: 'Acetone (CO)', zh: '丙酮 (C=O)', ppm: 207.07, mult: 's' },
      { name: 'Ethyl acetate (CO)', zh: '乙酸乙酯 (C=O)', ppm: 171.36, mult: 's' },
      { name: 'Ethyl acetate (CH2)', zh: '乙酸乙酯 (CH2)', ppm: 60.49, mult: 's' },
      { name: 'Ethyl acetate (COCH3)', zh: '乙酸乙酯 (CH3CO)', ppm: 21.04, mult: 's' },
      { name: 'Ethyl acetate (CH3)', zh: '乙酸乙酯 (CH3)', ppm: 14.19, mult: 's' },
      { name: 'Methanol', zh: '甲醇', ppm: 50.41, mult: 's' },
      { name: 'THF (CH2O)', zh: '四氢呋喃 (CH2O)', ppm: 67.97, mult: 's' },
      { name: 'THF (CH2)', zh: '四氢呋喃 (CH2)', ppm: 25.62, mult: 's' },
    ],
  },
  'DMSO-d6': {
    '1H': [
      { name: 'Residual DMSO-d5', zh: '残留 DMSO 溶剂峰', ppm: 2.5, mult: 'quint' },
      { name: 'H2O (water)', zh: '水峰', ppm: 3.33, mult: 's' },
      { name: 'Dichloromethane (DCM)', zh: '二氯甲烷', ppm: 5.76, mult: 's' },
      { name: 'Acetone', zh: '丙酮', ppm: 2.09, mult: 's' },
      { name: 'Ethyl acetate (CH2)', zh: '乙酸乙酯 (CH2)', ppm: 4.03, mult: 'q', J: 7.1 },
      { name: 'Ethyl acetate (COCH3)', zh: '乙酸乙酯 (CH3CO)', ppm: 1.99, mult: 's' },
      { name: 'Ethyl acetate (CH3)', zh: '乙酸乙酯 (CH3)', ppm: 1.17, mult: 't', J: 7.1 },
      { name: 'Methanol (CH3)', zh: '甲醇 (CH3)', ppm: 3.16, mult: 'd' },
      { name: 'Methanol (OH)', zh: '甲醇 (OH)', ppm: 4.01, mult: 'q' },
      { name: 'DMF (CH)', zh: 'DMF (CHO)', ppm: 7.95, mult: 's' },
      { name: 'THF (CH2O)', zh: '四氢呋喃 (CH2O)', ppm: 3.6, mult: 'm' },
      { name: 'THF (CH2)', zh: '四氢呋喃 (CH2)', ppm: 1.76, mult: 'm' },
      { name: 'Silicone grease', zh: '硅脂', ppm: 0.0, mult: 's' },
    ],
    '13C': [
      { name: 'DMSO-d6 solvent (sept)', zh: 'DMSO-d6 溶剂七重峰', ppm: 39.52, mult: 'sept' },
      { name: 'Dichloromethane', zh: '二氯甲烷', ppm: 54.84, mult: 's' },
      { name: 'Methanol', zh: '甲醇', ppm: 48.59, mult: 's' },
    ],
  },
  CD3OD: {
    '1H': [
      { name: 'Residual CHD2OD', zh: '残留甲醇-d3', ppm: 3.31, mult: 'quint' },
      { name: 'H2O / HDO', zh: '水峰 (HDO)', ppm: 4.87, mult: 's' },
      { name: 'Acetone', zh: '丙酮', ppm: 2.15, mult: 's' },
      { name: 'Dichloromethane', zh: '二氯甲烷', ppm: 5.49, mult: 's' },
      { name: 'Ethyl acetate (CH2)', zh: '乙酸乙酯 (CH2)', ppm: 4.09, mult: 'q' },
      { name: 'Ethyl acetate (COCH3)', zh: '乙酸乙酯 (CH3CO)', ppm: 2.01, mult: 's' },
      { name: 'Silicone grease', zh: '硅脂', ppm: 0.1, mult: 's' },
    ],
    '13C': [{ name: 'CD3OD solvent (sept)', zh: 'CD3OD 溶剂七重峰', ppm: 49.0, mult: 'sept' }],
  },
  D2O: {
    '1H': [
      { name: 'HDO (water)', zh: '重水残留 HDO 峰', ppm: 4.79, mult: 's' },
      { name: 'Acetone', zh: '丙酮', ppm: 2.22, mult: 's' },
      { name: 'Methanol', zh: '甲醇', ppm: 3.34, mult: 's' },
      { name: 'Ethanol (CH2)', zh: '乙醇 (CH2)', ppm: 3.65, mult: 'q' },
      { name: 'Ethanol (CH3)', zh: '乙醇 (CH3)', ppm: 1.17, mult: 't' },
      { name: 'DMSO', zh: 'DMSO', ppm: 2.71, mult: 's' },
      { name: 'Acetonitrile', zh: '乙腈', ppm: 2.06, mult: 's' },
    ],
    '13C': [],
  },
  C6D6: {
    '1H': [
      { name: 'Residual C6D5H', zh: '残留苯-d5', ppm: 7.16, mult: 's' },
      { name: 'H2O (water)', zh: '水峰', ppm: 0.4, mult: 's' },
      { name: 'Silicone grease', zh: '硅脂', ppm: 0.29, mult: 's' },
      { name: 'Acetone', zh: '丙酮', ppm: 1.55, mult: 's' },
      { name: 'Dichloromethane', zh: '二氯甲烷', ppm: 4.27, mult: 's' },
    ],
    '13C': [{ name: 'C6D6 solvent (t)', zh: 'C6D6 溶剂三重峰', ppm: 128.06, mult: 't' }],
  },
  'acetone-d6': {
    '1H': [
      { name: 'Residual acetone-d5', zh: '残留丙酮-d5', ppm: 2.05, mult: 'quint' },
      { name: 'H2O (water)', zh: '水峰', ppm: 2.84, mult: 's' },
      { name: 'HDO', zh: 'HDO', ppm: 2.81, mult: 't' },
      { name: 'Dichloromethane', zh: '二氯甲烷', ppm: 5.63, mult: 's' },
    ],
    '13C': [
      { name: 'Acetone-d6 (CD3)', zh: '丙酮-d6 (CD3)', ppm: 29.84, mult: 'sept' },
      { name: 'Acetone-d6 (CO)', zh: '丙酮-d6 (C=O)', ppm: 206.26, mult: 's' },
    ],
  },
  CD3CN: {
    '1H': [
      { name: 'Residual CHD2CN', zh: '残留乙腈-d2', ppm: 1.94, mult: 'quint' },
      { name: 'H2O (water)', zh: '水峰', ppm: 2.13, mult: 's' },
      { name: 'Dichloromethane', zh: '二氯甲烷', ppm: 5.44, mult: 's' },
    ],
    '13C': [
      { name: 'CD3CN (CD3)', zh: '乙腈-d3 (CD3)', ppm: 1.32, mult: 'sept' },
      { name: 'CD3CN (CN)', zh: '乙腈-d3 (CN)', ppm: 118.26, mult: 's' },
    ],
  },
  CD2Cl2: {
    '1H': [
      { name: 'Residual CHDCl2', zh: '残留二氯甲烷-d1', ppm: 5.32, mult: 't' },
      { name: 'H2O (water)', zh: '水峰', ppm: 1.52, mult: 's' },
    ],
    '13C': [{ name: 'CD2Cl2 solvent (quint)', zh: 'CD2Cl2 溶剂五重峰', ppm: 53.84, mult: 'quint' }],
  },
  'THF-d8': {
    '1H': [
      { name: 'Residual THF-d7 (CH2O)', zh: '残留 THF-d7', ppm: 3.58, mult: 'm' },
      { name: 'Residual THF-d7 (CH2)', zh: '残留 THF-d7', ppm: 1.72, mult: 'm' },
      { name: 'H2O (water)', zh: '水峰', ppm: 2.46, mult: 's' },
    ],
    '13C': [
      { name: 'THF-d8 (CD2O)', zh: 'THF-d8', ppm: 67.21, mult: 'quint' },
      { name: 'THF-d8 (CD2)', zh: 'THF-d8', ppm: 25.31, mult: 'quint' },
    ],
  },
  'toluene-d8': {
    '1H': [
      { name: 'Residual toluene-d7 (CH3)', zh: '残留甲苯-d7 (CH3)', ppm: 2.08, mult: 'quint' },
      { name: 'Residual toluene-d7 (Ar)', zh: '残留甲苯-d7 (Ar)', ppm: 7.09, mult: 'm' },
      { name: 'H2O (water)', zh: '水峰', ppm: 0.43, mult: 's' },
    ],
    '13C': [{ name: 'Toluene-d8 (CD3)', zh: '甲苯-d8 (CD3)', ppm: 20.43, mult: 'sept' }],
  },
};

const SOLVENT_ALIAS = {
  cdcl3: 'CDCl3',
  chloroform: 'CDCl3',
  'dmso-d6': 'DMSO-d6',
  dmso: 'DMSO-d6',
  cd3od: 'CD3OD',
  meod: 'CD3OD',
  'methanol-d4': 'CD3OD',
  d2o: 'D2O',
  c6d6: 'C6D6',
  'benzene-d6': 'C6D6',
  'acetone-d6': 'acetone-d6',
  cd3cn: 'CD3CN',
  'acetonitrile-d3': 'CD3CN',
  cd2cl2: 'CD2Cl2',
  'thf-d8': 'THF-d8',
  'toluene-d8': 'toluene-d8',
};

export function normalizeSolvent(s) {
  if (!s) return null;
  const k = String(s).trim().toLowerCase().replace(/₃/g, '3').replace(/₆/g, '6').replace(/₂/g, '2');
  return SOLVENT_ALIAS[k] || null;
}

export function detectSolventImpurities(peaks, { nucleus = '1H', solvent = 'CDCl3', tol = null } = {}) {
  const key = normalizeSolvent(solvent);
  if (!key || !SOLVENT_IMPURITIES[key]?.[nucleus]) return [];
  const table = SOLVENT_IMPURITIES[key][nucleus];
  const eps = tol ?? (nucleus === '1H' ? 0.04 : 0.4);
  const hits = [];
  for (const p of peaks || []) {
    const val = Number.isFinite(p.ppm) ? p.ppm : Array.isArray(p.span) ? (p.span[0] + p.span[1]) / 2 : null;
    if (val === null) continue;
    const matches = table
      .filter(entry => Math.abs(entry.ppm - val) <= eps)
      .filter(entry => !p.mult || !entry.mult || p.mult === 'm' || p.mult === 'br' || entry.mult === 'm' || p.mult === entry.mult);
    if (matches.length) {
      hits.push({
        peakId: p.id,
        ppm: val,
        solvent: key,
        candidates: matches.map(m => ({
          name: m.name,
          zh: m.zh,
          refPpm: m.ppm,
          delta: +(val - m.ppm).toFixed(3),
          mult: m.mult,
        })),
      });
    }
  }
  return hits;
}

// ---------- 3. Karplus & Haasnoot-de Leeuw-Altona (HLA) 3J_HH equation ----------
// Classical Karplus: 3J(phi) = A cos^2(phi) + B cos(phi) + C
// Default hydrocarbon/general parameters (Bothner-By / Altona): A = 9.5, B = -1.2, C = 1.6 (Hz)
export function karplusJ(deg, { A = 9.5, B = -1.2, C = 1.6, electronegativitySum = 0 } = {}) {
  const rad = (deg * Math.PI) / 180;
  const c = Math.cos(rad);
  // Simple HLA electronegativity attenuation factor (Δχ > 0 lowers 3J roughly linearly).
  const atten = Math.max(0.65, 1 - 0.06 * electronegativitySum);
  return +((A * c * c + B * c + C) * atten).toFixed(2);
}

export function karplusDihedral(jHz, { A = 9.5, B = -1.2, C = 1.6, electronegativitySum = 0, tolHz = 0.8 } = {}) {
  if (!Number.isFinite(jHz) || jHz < 0) throw new Error('jHz must be a non-negative number');
  const atten = Math.max(0.65, 1 - 0.06 * electronegativitySum);
  const target = jHz / atten;
  // Solve A*x^2 + B*x + (C - target) = 0 for x = cos(phi) in [-1, 1].
  const disc = B * B - 4 * A * (C - target);
  const solutions = [];
  if (disc >= 0) {
    for (const sign of [-1, 1]) {
      const x = (-B + sign * Math.sqrt(disc)) / (2 * A);
      if (x >= -1 && x <= 1) {
        const deg = +((Math.acos(x) * 180) / Math.PI).toFixed(1);
        solutions.push(deg);
      }
    }
  }
  solutions.sort((a, b) => a - b);
  // Also compute allowed angle bands within ±tolHz across [0, 180].
  const band = [];
  for (let d = 0; d <= 180; d += 1) {
    if (Math.abs(karplusJ(d, { A, B, C, electronegativitySum }) - jHz) <= tolHz) band.push(d);
  }
  const intervals = [];
  for (const d of band) {
    const prev = intervals.at(-1);
    if (prev && d === prev[1] + 1) prev[1] = d;
    else intervals.push([d, d]);
  }
  const regime =
    jHz >= 9.5
      ? { zh: '接近反式共平面 (anti / 轴-轴, ~150°–180°) 或顺式叠合 (~0°–25°)', en: 'anti-periplanar (trans-diaxial, ~150°–180°) or syn (~0°–25°)' }
      : jHz <= 4.0
        ? { zh: '接近正交或邻位交叉 (gauche / 轴-平伏, ~50°–125°)', en: 'gauche / axial-equatorial (~50°–125°)' }
        : { zh: '中等二面角或构象快速平均', en: 'intermediate dihedral or conformational averaging' };
  return {
    jHz,
    solutionsDeg: solutions,
    intervalsDeg: intervals,
    regime,
    note: 'Karplus/HLA estimate only; electronegative substituents and ring strain shift absolute values.',
  };
}

// ---------- 4. Pretsch / Shoolery white-box chemical shift increment calculator ----------
const AROMATIC_INC = {
  H: [0, 0, 0],
  CH3: [-0.2, -0.12, -0.22],
  R: [-0.14, -0.06, -0.17],
  OH: [-0.56, -0.12, -0.45],
  OCH3: [-0.48, -0.09, -0.44],
  OR: [-0.46, -0.1, -0.43],
  OCOCH3: [-0.25, 0.03, -0.13],
  NH2: [-0.75, -0.25, -0.65],
  NHCOCH3: [0.12, -0.07, -0.28],
  CHO: [0.56, 0.22, 0.29],
  COCH3: [0.62, 0.14, 0.21],
  COOH: [0.85, 0.18, 0.27],
  COOR: [0.71, 0.11, 0.21],
  CN: [0.36, 0.18, 0.28],
  NO2: [0.95, 0.26, 0.38],
  F: [-0.29, -0.02, -0.23],
  Cl: [0.03, -0.02, -0.09],
  Br: [0.18, -0.08, -0.04],
  I: [0.39, -0.21, 0.0],
  Ph: [0.37, 0.2, 0.1],
};
const ALKENE_INC = {
  // [Z_gem, Z_cis, Z_trans] from Pascual-Meier-Simon / Pretsch (base 5.25 ppm)
  H: [0, 0, 0],
  R: [0.45, -0.22, -0.28],
  CH3: [0.45, -0.22, -0.28],
  Ph: [1.38, 0.36, -0.07],
  OR: [1.22, -1.07, -1.21],
  OCH3: [1.22, -1.07, -1.21],
  OCOCH3: [2.11, -0.35, -0.64],
  COOR: [0.8, 0.98, 0.32],
  COOH: [0.97, 1.41, 0.71],
  CHO: [1.02, 0.95, 1.17],
  COR: [1.1, 1.12, 0.87],
  CN: [0.27, 0.75, 0.55],
  Cl: [1.08, 0.18, 0.13],
  Br: [1.07, 0.45, 0.55],
};
const SHOOLERY_CH2 = {
  // Base 0.23 ppm for CH2(X)(Y)
  H: 0,
  R: 0.47,
  CH3: 0.47,
  Ph: 1.85,
  OH: 2.56,
  OR: 2.36,
  OCH3: 2.36,
  OPh: 3.23,
  OCOCH3: 3.13,
  COR: 1.7,
  COOR: 1.55,
  COOH: 1.55,
  NR2: 1.57,
  Cl: 2.53,
  Br: 2.33,
  I: 1.82,
  CN: 1.7,
  SR: 1.64,
};

export function estimateShiftIncrement(kind, substituents) {
  if (kind === 'aromatic') {
    // substituents: [{ group: 'CHO', pos: 'ortho' | 'meta' | 'para' }, ...]
    let delta = 7.26;
    const terms = ['7.26'];
    const posIdx = { ortho: 0, o: 0, meta: 1, m: 1, para: 2, p: 2 };
    for (const s of substituents || []) {
      const vec = AROMATIC_INC[s.group];
      const idx = posIdx[String(s.pos || '').toLowerCase()];
      if (!vec || idx === undefined) throw new Error(`Unknown aromatic substituent or position: ${JSON.stringify(s)}`);
      const v = vec[idx];
      delta += v;
      terms.push(`${v >= 0 ? '+' : '−'} ${Math.abs(v).toFixed(2)} (${s.pos} ${s.group})`);
    }
    return {
      kind,
      ppm: +delta.toFixed(2),
      estimate: true,
      board: `δ_est ≈ ${terms.join(' ')} = ${delta.toFixed(2)} ppm (Pretsch increment guide only)`,
    };
  }
  if (kind === 'alkene') {
    // substituents: { gem?: 'COOR', cis?: 'CH3', trans?: 'H' }
    let delta = 5.25;
    const terms = ['5.25'];
    for (const [k, idx] of [
      ['gem', 0],
      ['cis', 1],
      ['trans', 2],
    ]) {
      const g = substituents?.[k];
      if (!g || g === 'H') continue;
      const vec = ALKENE_INC[g];
      if (!vec) throw new Error(`Unknown alkene substituent: ${g}`);
      const v = vec[idx];
      delta += v;
      terms.push(`${v >= 0 ? '+' : '−'} ${Math.abs(v).toFixed(2)} (Z_${k} ${g})`);
    }
    return {
      kind,
      ppm: +delta.toFixed(2),
      estimate: true,
      board: `δ_est ≈ ${terms.join(' ')} = ${delta.toFixed(2)} ppm (Pascual-Meier-Simon guide only)`,
    };
  }
  if (kind === 'ch2' || kind === 'shoolery') {
    // substituents: ['Ph', 'OR']
    let delta = 0.23;
    const terms = ['0.23'];
    for (const g of substituents || []) {
      const v = SHOOLERY_CH2[g];
      if (v === undefined) throw new Error(`Unknown Shoolery substituent: ${g}`);
      delta += v;
      terms.push(`+ ${v.toFixed(2)} (${g})`);
    }
    return {
      kind: 'shoolery',
      ppm: +delta.toFixed(2),
      estimate: true,
      board: `δ_est ≈ ${terms.join(' ')} = ${delta.toFixed(2)} ppm (Shoolery guide only)`,
    };
  }
  throw new Error(`Unsupported increment kind: ${kind}. Use aromatic, alkene or shoolery`);
}

// ---------- 5. Exact 2nd-order Quantum-Mechanical Spin-1/2 NMR Simulator ----------
// Diagonalizes the exact isotropic spin Hamiltonian in M_z symmetry blocks via
// Jacobi rotations (zero dependencies, runs in <2 ms for up to 6 coupled spins).
// Produces authentic roof effects, AB, AB2, ABX, ABC, AA'BB' spectra at any MHz!
export function simulateSpinSystemQM(spins, couplings, mhz = 400, { minIntensity = 1e-4 } = {}) {
  const N = spins.length;
  if (!N || N > 6) throw new Error('simulateSpinSystemQM supports 1 to 6 spins (zero-dep exact QM)');
  const freqs = spins.map(s => (typeof s === 'number' ? s : s.ppm) * mhz);
  const J = Array.from({ length: N }, () => new Float64Array(N));
  for (const c of couplings || []) {
    const [i, j, val] = Array.isArray(c) ? c : [c.a, c.b, c.J];
    if (i >= 0 && j >= 0 && i < N && j < N && i !== j) J[i][j] = J[j][i] = Number(val);
  }
  // Partition 2^N basis states by popcount (number of alpha spins, k = 0..N).
  const statesByK = Array.from({ length: N + 1 }, () => []);
  const dim = 1 << N;
  for (let s = 0; s < dim; s++) {
    let k = 0;
    for (let b = 0; b < N; b++) if ((s >> b) & 1) k++;
    statesByK[k].push(s);
  }
  // Build and diagonalize each M_z block.
  const blocks = statesByK.map(states => {
    const m = states.length;
    const H = Array.from({ length: m }, () => new Float64Array(m));
    const idxMap = new Map(states.map((s, idx) => [s, idx]));
    for (let r = 0; r < m; r++) {
      const s = states[r];
      let diag = 0;
      for (let i = 0; i < N; i++) {
        const mi = (s >> i) & 1 ? 0.5 : -0.5;
        diag += freqs[i] * mi;
        for (let j = i + 1; j < N; j++) {
          const mj = (s >> j) & 1 ? 0.5 : -0.5;
          diag += J[i][j] * mi * mj;
          // Flip-flop term: 0.5 * J_ij when spins i and j are opposite.
          if (mi !== mj && J[i][j] !== 0) {
            const flipped = s ^ (1 << i) ^ (1 << j);
            const c = idxMap.get(flipped);
            if (c !== undefined) H[r][c] += 0.5 * J[i][j];
          }
        }
      }
      H[r][r] = diag;
    }
    const { values, vectors } = jacobiSymmetric(H);
    return { states, values, vectors };
  });

  // Compute allowed ΔM_z = +1 transitions between block k and block k+1.
  const transitions = [];
  for (let k = 0; k < N; k++) {
    const lo = blocks[k],
      hi = blocks[k + 1];
    // Precompute Fx matrix between lo.states and hi.states (1 if single-bit flip).
    const flips = [];
    for (let a = 0; a < lo.states.length; a++) {
      for (let b = 0; b < hi.states.length; b++) {
        const diff = lo.states[a] ^ hi.states[b];
        if (diff && (diff & (diff - 1)) === 0) flips.push([a, b]);
      }
    }
    for (let p = 0; p < lo.values.length; p++) {
      for (let q = 0; q < hi.values.length; q++) {
        let amp = 0;
        for (const [a, b] of flips) amp += lo.vectors[a][p] * hi.vectors[b][q];
        const intensity = amp * amp;
        if (intensity >= minIntensity) {
          const freqHz = hi.values[q] - lo.values[p];
          transitions.push({ freqHz: +freqHz.toFixed(4), ppm: +(freqHz / mhz).toFixed(6), intensity: +intensity.toFixed(6) });
        }
      }
    }
  }
  // Normalize total integrated intensity to N protons and merge degenerate transitions.
  const total = transitions.reduce((s, t) => s + t.intensity, 0) || 1;
  transitions.sort((a, b) => b.ppm - a.ppm);
  const merged = [];
  for (const t of transitions) {
    const w = (t.intensity / total) * N;
    const prev = merged.at(-1);
    if (prev && Math.abs(prev.freqHz - t.freqHz) < 1e-3) {
      prev.intensity += w;
    } else {
      merged.push({ freqHz: t.freqHz, ppm: t.ppm, intensity: w });
    }
  }
  return { mhz, nSpins: N, lines: merged, simulated: 'quantum-mechanical-2nd-order' };
}

function jacobiSymmetric(A) {
  const n = A.length;
  const M = A.map(row => Float64Array.from(row));
  const V = Array.from({ length: n }, (_, i) => {
    const row = new Float64Array(n);
    row[i] = 1;
    return row;
  });
  if (n <= 1) return { values: n ? [M[0][0]] : [], vectors: V };
  const maxIter = 80 * n * n;
  for (let iter = 0; iter < maxIter; iter++) {
    let p = 0,
      q = 1,
      maxOff = 0;
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        const v = Math.abs(M[i][j]);
        if (v > maxOff) {
          maxOff = v;
          p = i;
          q = j;
        }
      }
    }
    if (maxOff < 1e-11) break;
    const diff = M[q][q] - M[p][p];
    let t;
    if (Math.abs(M[p][q]) < Math.abs(diff) * 1e-36) {
      t = M[p][q] / diff;
    } else {
      const phi = diff / (2 * M[p][q]);
      t = 1 / (Math.abs(phi) + Math.sqrt(phi * phi + 1));
      if (phi < 0) t = -t;
    }
    const c = 1 / Math.sqrt(1 + t * t),
      s = t * c,
      tau = s / (1 + c);
    const h = M[p][q];
    M[p][q] = M[q][p] = 0;
    M[p][p] -= t * h;
    M[q][q] += t * h;
    for (let r = 0; r < n; r++) {
      if (r === p || r === q) continue;
      const mp = M[r][p],
        mq = M[r][q];
      M[r][p] = M[p][r] = mp - s * (mq + tau * mp);
      M[r][q] = M[q][r] = mq + s * (mp - tau * mq);
    }
    for (let r = 0; r < n; r++) {
      const vp = V[r][p],
        vq = V[r][q];
      V[r][p] = vp - s * (vq + tau * vp);
      V[r][q] = vq + s * (vp - tau * vq);
    }
  }
  return { values: Array.from({ length: n }, (_, i) => M[i][i]), vectors: V };
}

// ---------- 6. HRMS Exact Mass & Natural Isotopic Envelope (zero-dep) ----------
const ISOTOPES = {
  C: [
    [12.0, 0.9893],
    [13.0033548, 0.0107],
  ],
  H: [
    [1.00782503, 0.999885],
    [2.01410178, 0.000115],
  ],
  N: [
    [14.003074, 0.99636],
    [15.0001089, 0.00364],
  ],
  O: [
    [15.9949146, 0.99757],
    [16.9991317, 0.00038],
    [17.9991596, 0.00205],
  ],
  F: [[18.9984032, 1.0]],
  P: [[30.973762, 1.0]],
  S: [
    [31.972071, 0.9499],
    [32.9714588, 0.0075],
    [33.967867, 0.0425],
  ],
  Cl: [
    [34.9688527, 0.7576],
    [36.9659026, 0.2424],
  ],
  Br: [
    [78.9183371, 0.5069],
    [80.9162906, 0.4931],
  ],
  I: [[126.904473, 1.0]],
  Si: [
    [27.9769265, 0.92223],
    [28.9764947, 0.04685],
    [29.9737702, 0.03092],
  ],
  B: [
    [10.012937, 0.199],
    [11.0093054, 0.801],
  ],
  Na: [[22.9897693, 1.0]],
  K: [
    [38.9637067, 0.93258],
    [40.9618258, 0.0673],
  ],
};
const ELECTRON_MASS = 0.00054858;
const ADDUCTS = {
  M: { add: {}, charge: 0 },
  '[M+H]+': { add: { H: 1 }, charge: 1 },
  '[M-H]-': { add: { H: -1 }, charge: -1 },
  '[M+Na]+': { add: { Na: 1 }, charge: 1 },
  '[M+K]+': { add: { K: 1 }, charge: 1 },
  '[M+NH4]+': { add: { N: 1, H: 4 }, charge: 1 },
  'M+.': { add: {}, charge: 1 },
};

export function hrmsExactMass(formulaStr, { adduct = '[M+H]+', observedMz = null } = {}) {
  const clean = String(formulaStr || '')
    .replace(/_\{(\d+)\}/g, '$1')
    .replace(/[₀-₉]/g, c => '₀₁₂₃₄₅₆₇₈₉'.indexOf(c))
    .replace(/\s/g, '');
  if (!clean || !/^([A-Z][a-z]?\d*)+$/.test(clean)) throw new Error('Invalid molecular formula: ' + formulaStr);
  const counts = {};
  for (const [, el, n] of clean.matchAll(/([A-Z][a-z]?)(\d*)/g)) counts[el] = (counts[el] || 0) + (n ? +n : 1);
  const ad = ADDUCTS[adduct];
  if (!ad) throw new Error(`Unknown adduct "${adduct}". Supported: ${Object.keys(ADDUCTS).join(', ')}`);
  const ion = { ...counts };
  for (const [el, delta] of Object.entries(ad.add)) ion[el] = (ion[el] || 0) + delta;

  let mono = 0;
  for (const [el, n] of Object.entries(ion)) {
    if (n < 0) throw new Error(`Adduct ${adduct} yields negative count of ${el}`);
    if (!n) continue;
    const iso = ISOTOPES[el];
    if (!iso) throw new Error('Unsupported element for exact mass: ' + el);
    mono += iso[0][0] * n;
  }
  mono -= ad.charge * ELECTRON_MASS;
  const mz = ad.charge ? mono / Math.abs(ad.charge) : mono;

  // Nominal-offset isotopic cluster (M, M+1, M+2, M+3, M+4) by polynomial convolution.
  let dist = [1];
  const MAX_OFF = 6;
  for (const [el, n] of Object.entries(ion)) {
    if (!n) continue;
    const iso = ISOTOPES[el];
    const baseMass = Math.round(iso[0][0]);
    const single = Array(MAX_OFF + 1).fill(0);
    for (const [m, p] of iso) {
      const off = Math.round(m) - baseMass;
      if (off >= 0 && off <= MAX_OFF) single[off] += p;
    }
    // Binary exponentiation of polynomial `single^n` truncated at MAX_OFF.
    const polyMul = (a, b) => {
      const out = Array(Math.min(MAX_OFF + 1, a.length + b.length - 1)).fill(0);
      for (let i = 0; i < a.length; i++)
        for (let j = 0; j < b.length && i + j <= MAX_OFF; j++) out[i + j] += a[i] * b[j];
      return out;
    };
    let base = single,
      exp = n;
    while (exp > 0) {
      if (exp & 1) dist = polyMul(dist, base);
      base = polyMul(base, base);
      exp >>= 1;
    }
  }
  const maxP = Math.max(...dist) || 1;
  const cluster = dist
    .map((p, k) => ({ offset: k, mz: +(mz + k * 1.00335).toFixed(4), relIntensity: +((p / maxP) * 100).toFixed(2) }))
    .filter(x => x.relIntensity >= 0.5);

  const ppmError =
    Number.isFinite(observedMz) && observedMz > 0 ? +(((observedMz - mz) / mz) * 1e6).toFixed(2) : null;
  const dbe =
    (counts.C || 0) -
    ((counts.H || 0) + (counts.F || 0) + (counts.Cl || 0) + (counts.Br || 0) + (counts.I || 0)) / 2 +
    (counts.N || 0) / 2 +
    1;
  return {
    formula: clean,
    adduct,
    exactMass: +mz.toFixed(4),
    dbe,
    observedMz,
    ppmError,
    within5ppm: ppmError !== null ? Math.abs(ppmError) <= 5 : null,
    cluster,
    nitrogenRule:
      (counts.N || 0) % 2 === 0
        ? 'even N → even nominal molecular weight'
        : 'odd N → odd nominal molecular weight',
  };
}

// ---------- 7. LTTB Real Experimental Trace Compression (2–4 KB in offline HTML) ----------
// Largest-Triangle-Three-Buckets preserves sharp NMR peaks much better than uniform subsampling.
export function compressTraceLTTB(xs, ys, threshold = 900) {
  const n = Math.min(xs.length, ys.length);
  if (n === 0) return { xHi: 0, xLo: 0, yMin: 0, yMax: 1, points: [] };
  // Ensure descending ppm order (hi -> lo) for standard NMR convention.
  const pts = Array.from({ length: n }, (_, i) => [Number(xs[i]), Number(ys[i])]).sort((a, b) => b[0] - a[0]);
  let sampled;
  if (n <= threshold || threshold < 3) {
    sampled = pts;
  } else {
    sampled = [pts[0]];
    const every = (n - 2) / (threshold - 2);
    let a = 0;
    for (let i = 0; i < threshold - 2; i++) {
      const avgStart = Math.floor((i + 1) * every) + 1;
      const avgEnd = Math.min(Math.floor((i + 2) * every) + 1, n);
      let avgX = 0,
        avgY = 0;
      for (let j = avgStart; j < avgEnd; j++) {
        avgX += pts[j][0];
        avgY += pts[j][1];
      }
      const avgLen = Math.max(1, avgEnd - avgStart);
      avgX /= avgLen;
      avgY /= avgLen;

      const rangeOffs = Math.floor(i * every) + 1;
      const rangeTo = Math.min(Math.floor((i + 1) * every) + 1, n - 1);
      const ax = pts[a][0],
        ay = pts[a][1];
      let maxArea = -1,
        nextA = rangeOffs;
      for (let j = rangeOffs; j < rangeTo; j++) {
        const area = Math.abs((ax - avgX) * (pts[j][1] - ay) - (ax - pts[j][0]) * (avgY - ay)) * 0.5;
        if (area > maxArea) {
          maxArea = area;
          nextA = j;
        }
      }
      sampled.push(pts[nextA]);
      a = nextA;
    }
    sampled.push(pts[n - 1]);
  }
  const xHi = sampled[0][0],
    xLo = sampled.at(-1)[0];
  let yMin = Infinity,
    yMax = -Infinity;
  for (const [, y] of sampled) {
    if (y < yMin) yMin = y;
    if (y > yMax) yMax = y;
  }
  const xSpan = xHi - xLo || 1;
  const ySpan = yMax - yMin || 1;
  // Quantize to uint16 pairs (4 bytes/point, ~3.6 KB for 900 points) -> compact base64.
  const buf = new Uint16Array(sampled.length * 2);
  for (let i = 0; i < sampled.length; i++) {
    buf[i * 2] = Math.max(0, Math.min(65535, Math.round(((xHi - sampled[i][0]) / xSpan) * 65535)));
    buf[i * 2 + 1] = Math.max(0, Math.min(65535, Math.round(((sampled[i][1] - yMin) / ySpan) * 65535)));
  }
  const b64 = Buffer.from(buf.buffer).toString('base64');
  return { xHi: +xHi.toFixed(5), xLo: +xLo.toFixed(5), yMin: +yMin.toFixed(5), yMax: +yMax.toFixed(5), n: sampled.length, q16: b64 };
}

export function decompressTraceLTTB(trace) {
  if (!trace) return { xs: [], ys: [] };
  if (Array.isArray(trace.xs) && Array.isArray(trace.ys)) return { xs: trace.xs, ys: trace.ys };
  if (!trace.q16) return { xs: [], ys: [] };
  const raw = Buffer.from(trace.q16, 'base64');
  const buf = new Uint16Array(raw.buffer, raw.byteOffset, Math.floor(raw.byteLength / 2));
  const m = Math.floor(buf.length / 2);
  const xs = new Array(m),
    ys = new Array(m);
  const xSpan = trace.xHi - trace.xLo,
    ySpan = trace.yMax - trace.yMin;
  for (let i = 0; i < m; i++) {
    xs[i] = trace.xHi - (buf[i * 2] / 65535) * xSpan;
    ys[i] = trace.yMin + (buf[i * 2 + 1] / 65535) * ySpan;
  }
  return { xs, ys };
}

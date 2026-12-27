// Zero-dependency browser-safe Stereochemistry, NOE/ROESY Distance Geometry,
// Karplus Coupling Analysis, Multi-Nucleus Reference Registry & Modern 2D / DOSY Engine.
// Ground rule: derived distances, stereo probabilities, and MW estimates are explicitly
// tagged as computational derivations — never confused with direct crystal/measured values.

const KB_SI = 1.380649e-23; // Boltzmann constant (J/K, exact SI)

// ---------- 1. Qualitative NOE Distance Bounds & ISPA r^-6 Estimator ----------
export const NOE_BINS = {
  strong: { key: 'strong', aliases: ['s', 'vs', 'strong', 'very_strong'], lowerA: 1.8, upperA: 2.5, midpointA: 2.15 },
  medium: { key: 'medium', aliases: ['m', 'med', 'medium'], lowerA: 2.5, upperA: 3.5, midpointA: 3.0 },
  weak: { key: 'weak', aliases: ['w', 'weak'], lowerA: 3.5, upperA: 5.0, midpointA: 4.25 },
  very_weak: { key: 'very_weak', aliases: ['vw', 'vweak', 'very_weak', 'very weak'], lowerA: 4.5, upperA: 6.0, midpointA: 5.25 },
  absent: { key: 'absent', aliases: ['absent', 'none', 'no', '0'], lowerA: 4.5, upperA: Infinity, midpointA: null },
};

const NOE_BIN_ALIAS_MAP = Object.create(null);
for (const bin of Object.values(NOE_BINS)) {
  for (let i = 0; i < bin.aliases.length; i++) {
    NOE_BIN_ALIAS_MAP[bin.aliases[i]] = bin;
  }
}

const PAIR_SPLIT_RE = /\s*[-–—↔,/:]\s*/;
const PHASE_ROE = Object.freeze({ type: 'ROE', zh: 'ROESY 反相交叉峰：真实穿空间偶极相关', en: 'ROESY opposite-sign cross-peak: true through-space ROE' });
const PHASE_EXSY_ARTIFACT = Object.freeze({ type: 'EXSY-or-COSY-artifact', zh: 'ROESY 同相交叉峰：化学交换 (EXSY) 或 TOCSY 伪峰，非真实 ROE', en: 'ROESY same-sign cross-peak: chemical exchange (EXSY) or TOCSY artifact, not ROE' });
const PHASE_NOE_SMALL = Object.freeze({ type: 'NOE-small-mol', zh: 'NOESY 反相交叉峰：小分子快速翻滚区 (ωτc < 1) 真实 NOE', en: 'NOESY opposite-sign cross-peak: small-molecule regime (ωτc < 1) true NOE' });
const PHASE_NOE_LARGE = Object.freeze({ type: 'NOE-large-or-EXSY', zh: 'NOESY 同相交叉峰：大分子慢翻滚 (ωτc > 1) 或化学交换 (EXSY)', en: 'NOESY same-sign cross-peak: large-molecule regime (ωτc > 1) or chemical exchange (EXSY)' });

function normalizeNoeBin(label) {
  if (!label) return null;
  const s = typeof label === 'string' ? label.trim().toLowerCase() : String(label).trim().toLowerCase();
  return NOE_BIN_ALIAS_MAP[s] || null;
}

function classifyDistanceBin(rA) {
  if (!Number.isFinite(rA)) return 'absent';
  if (rA <= 2.5) return 'strong';
  if (rA <= 3.5) return 'medium';
  if (rA <= 5.0) return 'weak';
  return 'very_weak';
}

function normalizePairKey(pair) {
  if (Array.isArray(pair) && pair.length >= 2) return [String(pair[0]), String(pair[1])];
  if (typeof pair === 'string') {
    const parts = pair.split(PAIR_SPLIT_RE);
    let a = null;
    for (let i = 0; i < parts.length; i++) {
      const part = parts[i];
      if (!part) continue;
      if (a === null) a = part;
      else return [a, part];
    }
  }
  return null;
}

function getPeakIntensity(p) {
  if (!p) return null;
  const raw = p.intensity ?? p.volume ?? p.integral;
  if (raw === undefined || raw === null) return null;
  const v = Number(raw);
  return Number.isFinite(v) && v > 0 ? v : null;
}

// Isolated Spin-Pair Approximation (ISPA): r_ij = r_ref * (I_ref / I_ij)^(1/6)
export function estimateNOEDistances(noePeaks = [], opts = {}) {
  const list = Array.isArray(noePeaks) ? noePeaks : [];
  const n = list.length;
  const tolFrac = Number.isFinite(opts.tolFrac) ? Math.max(0.02, Math.min(0.4, opts.tolFrac)) : 0.12;
  const experiment = String(opts.experiment || 'NOESY').toUpperCase();

  // Resolve reference intensity & distance in a single scan without intermediate allocations.
  let refDistance = Number.isFinite(opts.refDistance) && opts.refDistance > 0 ? opts.refDistance : null;
  let refIntensity = Number.isFinite(opts.refIntensity) && opts.refIntensity > 0 ? opts.refIntensity : null;
  let refPeakId = opts.refPeakId || null;
  let calibrationMode = 'none';

  let foundRefPeak = null;
  let markedRefPeak = null;
  let markedRefVal = null;
  let maxIntensity = -1;

  for (let i = 0; i < n; i++) {
    const p = list[i];
    if (!p) continue;
    const iv = getPeakIntensity(p);
    if (refPeakId && !foundRefPeak && p.id === refPeakId) foundRefPeak = p;
    if (iv !== null) {
      if (iv > maxIntensity) maxIntensity = iv;
      if (!markedRefPeak && p.isReference) {
        markedRefPeak = p;
        markedRefVal = iv;
      }
    }
  }

  if (foundRefPeak) {
    const iv = getPeakIntensity(foundRefPeak);
    if (iv !== null) refIntensity = iv;
    if (refDistance === null && Number.isFinite(foundRefPeak.refDistance) && foundRefPeak.refDistance > 0) {
      refDistance = foundRefPeak.refDistance;
    }
    calibrationMode = 'explicit-reference-peak';
  }
  if (refIntensity === null && markedRefPeak) {
    refPeakId = markedRefPeak.id || null;
    refIntensity = markedRefVal;
    refDistance = refDistance ?? (Number.isFinite(markedRefPeak.refDistance) ? markedRefPeak.refDistance : 1.78);
    calibrationMode = 'marked-reference-peak';
  }
  if (refIntensity !== null && refDistance === null) {
    refDistance = 1.78; // Default geminal CH2 H-H reference distance (1.78 Å)
    if (calibrationMode === 'none') calibrationMode = 'explicit-intensity-default-geminal-ref';
  } else if (refIntensity !== null && refDistance !== null && calibrationMode === 'none') {
    calibrationMode = 'explicit-reference-values';
  }
  if (refIntensity === null && maxIntensity > 0) {
    refIntensity = maxIntensity;
    refDistance = refDistance ?? (Number.isFinite(opts.defaultMaxRefDistance) ? opts.defaultMaxRefDistance : 2.2);
    calibrationMode = 'relative-strongest-peak';
  }

  const hasIspaRef = refIntensity !== null && refDistance !== null;
  const logRefIntensity = hasIspaRef ? Math.log(refIntensity) : 0;
  const oneMinusTol = 1 - tolFrac;
  const onePlusTol = 1 + tolFrac;
  const restraints = new Array(n);

  for (let idx = 0; idx < n; idx++) {
    const p = list[idx];
    const pair = normalizePairKey(p?.pair || (p?.from && p?.to ? [p.from, p.to] : null));
    const id = p?.id || (pair ? `${pair[0]}-${pair[1]}` : `noe_${idx + 1}`);
    const fromAtom = pair ? pair[0] : (p?.from ?? null);
    const toAtom = pair ? pair[1] : (p?.to ?? null);
    const inten = getPeakIntensity(p);
    const qualBin = normalizeNoeBin(p?.strength ?? p?.category ?? p?.class);

    // Phase-sensitive sign interpretation (NOESY vs ROESY vs EXSY).
    let phaseNote = null;
    const rawPhase = p?.phase;
    if (rawPhase !== undefined && rawPhase !== null && rawPhase !== '') {
      let isOpposite = rawPhase === -1;
      if (!isOpposite && typeof rawPhase === 'string') {
        const low = rawPhase.toLowerCase();
        isOpposite = low === 'opposite' || low === 'negative' || low === '-1';
      }
      const expKind = p.kind ? String(p.kind).toUpperCase() : experiment;
      if (expKind === 'ROESY') {
        phaseNote = isOpposite ? { ...PHASE_ROE } : { ...PHASE_EXSY_ARTIFACT };
      } else {
        phaseNote = isOpposite ? { ...PHASE_NOE_SMALL } : { ...PHASE_NOE_LARGE };
      }
    }

    if (inten !== null && hasIspaRef) {
      // Compute (I_ref / I_ij)^(1/6) in log space to prevent overflow for extreme intensity ratios.
      const distanceA = refDistance * Math.exp((logRefIntensity - Math.log(inten)) / 6);
      const lowerA = distanceA * oneMinusTol;
      const clampedLower = lowerA > 1.6 ? lowerA : 1.6;
      const upperA = distanceA * onePlusTol;
      const bin = classifyDistanceBin(distanceA);
      const rec = {
        id,
        pair,
        from: fromAtom,
        to: toAtom,
        mode: 'quantitative-ISPA',
        intensity: inten,
        distanceA: +distanceA.toFixed(4),
        lowerA: +clampedLower.toFixed(3),
        upperA: +upperA.toFixed(3),
        strength: bin,
        isReference: Boolean(p?.isReference || (refPeakId && id === refPeakId)),
      };
      if (phaseNote) rec.phaseInterpretation = phaseNote;
      restraints[idx] = rec;
      continue;
    }

    if (qualBin) {
      const rec = {
        id,
        pair,
        from: fromAtom,
        to: toAtom,
        mode: 'qualitative-bin',
        intensity: null,
        distanceA: qualBin.midpointA,
        lowerA: qualBin.lowerA,
        upperA: qualBin.upperA,
        strength: qualBin.key,
        isReference: false,
      };
      if (phaseNote) rec.phaseInterpretation = phaseNote;
      restraints[idx] = rec;
      continue;
    }

    if (Number.isFinite(p?.distanceA) && p.distanceA > 0) {
      const r = Number(p.distanceA);
      const bLo = Array.isArray(p.bounds) && Number.isFinite(p.bounds[0]) ? p.bounds[0] : p.lowerA;
      const bHi = Array.isArray(p.bounds) && Number.isFinite(p.bounds[1]) ? p.bounds[1] : p.upperA;
      const rec = {
        id,
        pair,
        from: fromAtom,
        to: toAtom,
        mode: 'direct-distance',
        intensity: null,
        distanceA: +r.toFixed(4),
        lowerA: +(Number.isFinite(bLo) ? bLo : Math.max(1.6, r * oneMinusTol)).toFixed(3),
        upperA: +(Number.isFinite(bHi) ? bHi : r * onePlusTol).toFixed(3),
        strength: classifyDistanceBin(r),
        isReference: false,
      };
      if (phaseNote) rec.phaseInterpretation = phaseNote;
      restraints[idx] = rec;
      continue;
    }

    if (
      Array.isArray(p?.bounds) &&
      p.bounds.length >= 2 &&
      Number.isFinite(p.bounds[0]) &&
      Number.isFinite(p.bounds[1]) &&
      p.bounds[0] > 0 &&
      p.bounds[1] > 0
    ) {
      const b0 = p.bounds[0], b1 = p.bounds[1];
      const lo = b0 < b1 ? b0 : b1;
      const hi = b0 > b1 ? b0 : b1;
      const mid = (lo + hi) * 0.5;
      const rec = {
        id,
        pair,
        from: fromAtom,
        to: toAtom,
        mode: 'explicit-bounds',
        intensity: null,
        distanceA: +mid.toFixed(4),
        lowerA: +lo.toFixed(3),
        upperA: +hi.toFixed(3),
        strength: classifyDistanceBin(mid),
        isReference: false,
      };
      if (phaseNote) rec.phaseInterpretation = phaseNote;
      restraints[idx] = rec;
      continue;
    }

    restraints[idx] = {
      id,
      pair,
      from: fromAtom,
      to: toAtom,
      mode: 'unresolved',
      intensity: null,
      distanceA: null,
      lowerA: null,
      upperA: null,
      strength: null,
      isReference: false,
    };
  }

  return {
    experiment,
    calibration: {
      mode: calibrationMode,
      refPeakId,
      refDistance,
      refIntensity,
      tolFrac,
    },
    restraints,
    provenance: {
      derived: true,
      method: 'ISPA-r^-6 / qualitative-NOE-bounds',
      note: 'ISPA assumes isolated spin pair in the linear initial-rate regime; spin diffusion or internal motion widens bounds.',
    },
  };
}

// ---------- 2. Karplus Helper & Joint Stereochemistry Verifier ----------
const DEG_TO_RAD = Math.PI / 180;
export function karplusPredictJ(dihedralDeg, { A = 9.5, B = -1.2, C = 1.6, electronegativitySum = 0 } = {}) {
  if (!Number.isFinite(dihedralDeg)) throw new RangeError('dihedralDeg must be a finite number');
  const c = Math.cos(dihedralDeg * DEG_TO_RAD);
  const en = Number.isFinite(electronegativitySum) ? electronegativitySum : 0;
  const atten = Math.max(0.65, 1 - 0.06 * en);
  return +((A * c * c + B * c + C) * atten).toFixed(2);
}

function softmaxProbabilities(scores) {
  const n = scores.length;
  if (!n) return [];
  let maxS = -Infinity;
  for (let i = 0; i < n; i++) {
    const s = scores[i];
    if (Number.isFinite(s) && s > maxS) maxS = s;
  }
  const out = new Array(n);
  if (maxS === -Infinity) {
    const u = 100 / n;
    for (let i = 0; i < n; i++) out[i] = u;
    return out;
  }
  let sum = 0;
  for (let i = 0; i < n; i++) {
    const s = scores[i];
    const e = Number.isFinite(s) ? Math.exp(Math.max(-500, s - maxS)) : 0;
    out[i] = e;
    sum += e;
  }
  const invSum = 100 / (sum || 1);
  for (let i = 0; i < n; i++) out[i] *= invSum;
  return out;
}

function analyzeAlkeneStereo(opts) {
  const jHz = Number.isFinite(opts.jHz) ? Number(opts.jHz) : null;
  const enShift = Number.isFinite(opts.electronegativityCorrection) ? Number(opts.electronegativityCorrection) : 0;
  // Literature alkene 3J_HH distributions (Pretsch / Reich):
  // E (trans): mean 15.5 Hz (typical 12–18 Hz), sigma ~1.6 Hz
  // Z (cis):   mean 10.0 Hz (typical  6–12 Hz), sigma ~1.6 Hz
  const meanE = 15.5 - enShift;
  const meanZ = 10.0 - enShift;
  const sigmaJ = 1.6;

  let logE = 0;
  let logZ = 0;
  const violations = [];
  const evidence = [];

  if (jHz !== null) {
    const zE = (jHz - meanE) / sigmaJ;
    const zZ = (jHz - meanZ) / sigmaJ;
    logE += -0.5 * zE * zE;
    logZ += -0.5 * zZ * zZ;
    evidence.push({
      type: '3J_HH',
      observedHz: jHz,
      expectedE_Hz: [+(meanE - 3.5).toFixed(1), +(meanE + 2.5).toFixed(1)],
      expectedZ_Hz: [+(meanZ - 4.0).toFixed(1), +(meanZ + 2.0).toFixed(1)],
    });
    if (jHz < meanE - 3.5) {
      violations.push({
        candidate: 'E',
        restraint: `3J_HH = ${jHz} Hz`,
        violation: +(meanE - 3.5 - jHz).toFixed(2),
        unit: 'Hz',
        detail: `Too small for typical trans-alkene (${(meanE - 3.5).toFixed(1)}–${(meanE + 2.5).toFixed(1)} Hz)`,
      });
    }
    if (jHz > meanZ + 2.0) {
      violations.push({
        candidate: 'Z',
        restraint: `3J_HH = ${jHz} Hz`,
        violation: +(jHz - (meanZ + 2.0)).toFixed(2),
        unit: 'Hz',
        detail: `Too large for typical cis-alkene (${(meanZ - 4.0).toFixed(1)}–${(meanZ + 2.0).toFixed(1)} Hz)`,
      });
    }
  }

  // Evaluate NOE restraints on alkene (vinylic H-H or allylic/substituent cross-peaks).
  const rawNoes = Array.isArray(opts.noe) ? opts.noe : Array.isArray(opts.noeRestraints) ? opts.noeRestraints : [];
  const parsedNoe = estimateNOEDistances(rawNoes, opts).restraints;

  // Shorthand support: opts.vinylicNoe = 'strong' | 'weak' | 'absent'
  if (opts.vinylicNoe) {
    const bin = normalizeNoeBin(opts.vinylicNoe);
    if (bin) {
      parsedNoe.push({
        id: 'vinylic-HH',
        pair: ['Ha', 'Hb'],
        distanceA: bin.midpointA,
        lowerA: bin.lowerA,
        upperA: bin.upperA,
        strength: bin.key,
        _meta: { relationInE: 'trans', relationInZ: 'cis' },
      });
    }
  }

  for (let i = 0; i < parsedNoe.length; i++) {
    const r = parsedNoe[i];
    const orig = rawNoes[i] || r._meta || {};
    // Default assumption for vinylic H-H cross-peak: cis in Z (~2.35 Å), trans in E (~3.05 Å).
    // For allylic/substituent cross-peaks (e.g., H_a to R2), caller can specify relationInE / relationInZ!
    const relE = orig.relationInE || 'trans';
    const relZ = orig.relationInZ || 'cis';
    const distE = Number.isFinite(orig.distInE) ? orig.distInE : relE === 'cis' ? 2.35 : 3.25;
    const distZ = Number.isFinite(orig.distInZ) ? orig.distInZ : relZ === 'cis' ? 2.35 : 3.25;

    const penFor = (cand, dCand) => {
      let viol = 0;
      if (r.lowerA !== null && dCand < r.lowerA) viol = r.lowerA - dCand;
      else if (r.upperA !== null && Number.isFinite(r.upperA) && dCand > r.upperA) viol = dCand - r.upperA;
      else if (r.strength === 'absent' && dCand < 3.0) viol = 3.0 - dCand;
      if (viol > 0.05) {
        violations.push({
          candidate: cand,
          restraint: `NOE ${r.id} (${r.strength || `${r.distanceA} Å`})`,
          violation: +viol.toFixed(2),
          unit: 'Å',
          detail: `Expected ~${dCand.toFixed(2)} Å in ${cand}-isomer vs restraint [${r.lowerA ?? '?'}–${Number.isFinite(r.upperA) ? r.upperA : '∞'} Å]`,
        });
      }
      // Smooth energy penalty (flat-bottom + soft distance target)
      const target = r.distanceA ?? (r.strength === 'absent' ? 4.5 : 3.0);
      return -0.5 * ((viol / 0.35) ** 2) - 0.15 * (((dCand - target) / 0.6) ** 2);
    };

    logE += penFor('E', distE);
    logZ += penFor('Z', distZ);
    evidence.push({ type: 'NOE', id: r.id, strength: r.strength, distanceA: r.distanceA, distInE: distE, distInZ: distZ });
  }

  const [probE, probZ] = softmaxProbabilities([logE, logZ]);
  const preferred = Math.abs(probE - probZ) < 15 ? 'ambiguous' : probE > probZ ? 'E' : 'Z';
  const confidence = +(Math.max(probE, probZ) / 100).toFixed(4);

  const rationale = {
    zh:
      preferred === 'E'
        ? `综合偶合常数${jHz !== null ? `（³J = ${jHz} Hz，落入反式烯烃 12–18 Hz 典型区）` : ''}与 NOE 约束，显著支持 (E)-反式构型（置信度 ${probE.toFixed(1)}%）。`
        : preferred === 'Z'
          ? `综合偶合常数${jHz !== null ? `（³J = ${jHz} Hz，落入顺式烯烃 6–12 Hz 典型区）` : ''}与 NOE 约束，显著支持 (Z)-顺式构型（置信度 ${probZ.toFixed(1)}%）。`
          : `现有 J 值与 NOE 约束在 E/Z 之间接近临界（E ${probE.toFixed(1)}% vs Z ${probZ.toFixed(1)}%），建议补充选择性 1D NOE/ROESY 进一步确证。`,
    en:
      preferred === 'E'
        ? `Joint ³J${jHz !== null ? ` (${jHz} Hz, characteristic of trans 12–18 Hz)` : ''} and NOE analysis strongly favors the (E)-trans geometry (${probE.toFixed(1)}%).`
        : preferred === 'Z'
          ? `Joint ³J${jHz !== null ? ` (${jHz} Hz, characteristic of cis 6–12 Hz)` : ''} and NOE analysis strongly favors the (Z)-cis geometry (${probZ.toFixed(1)}%).`
          : `Current J and NOE evidence is borderline between E (${probE.toFixed(1)}%) and Z (${probZ.toFixed(1)}%); selective 1D NOE/ROESY is recommended.`,
  };

  return {
    mode: 'alkene',
    preferred,
    probabilities: { E: probE, Z: probZ },
    confidence,
    evidence,
    violations,
    rationale,
    provenance: { derived: true, method: 'Alkene-3J+NOE-Bayesian' },
  };
}

function analyzeChairStereo(opts) {
  // Evaluate axial vs equatorial orientation of a proton (H_x) on a 6-membered chair ring
  // using vicinal Karplus 3J_HH values (3J_aa ≈ 8–13 Hz vs 3J_ae/ee ≈ 1–5 Hz) + 1,3-diaxial NOEs.
  const enSum = Number.isFinite(opts.electronegativitySum) ? opts.electronegativitySum : 0;
  const jAA = karplusPredictJ(175, { electronegativitySum: enSum }); // ~12.2 Hz
  const jAE = karplusPredictJ(60, { electronegativitySum: enSum }); // ~3.4 Hz
  const jEE = karplusPredictJ(60, { electronegativitySum: enSum }); // ~3.4 Hz

  let jVals = [];
  if (Array.isArray(opts.jValues)) jVals = opts.jValues.map(Number).filter(v => Number.isFinite(v) && v >= 0);
  else if (Array.isArray(opts.couplings))
    jVals = opts.couplings.map(c => Number(c.jHz ?? c.J ?? c)).filter(v => Number.isFinite(v) && v >= 0);
  else if (Number.isFinite(opts.jHz) && opts.jHz >= 0) jVals = [Number(opts.jHz)];

  const rawNoes = Array.isArray(opts.noe) ? opts.noe : Array.isArray(opts.noeRestraints) ? opts.noeRestraints : [];
  const parsedNoe = estimateNOEDistances(rawNoes, opts).restraints;

  let logAxial = 0;
  let logEq = 0;
  const violations = [];
  const karplusAnalysis = [];

  // For an AXIAL proton in a chair:
  //   - Vicinal neighbors on an unsubstituted CH2 provide ONE trans-diaxial (³J_aa ~ 11–12.5 Hz)
  //     and ONE gauche axial-equatorial (³J_ae ~ 2.5–4.5 Hz) per adjacent CH2!
  // For an EQUATORIAL proton in a chair:
  //   - ALL vicinal neighbors are gauche (³J_ea or ³J_ee ~ 1.5–5.0 Hz); it CANNOT have ³J >= 8.5 Hz!
  const sortedJ = jVals.slice().sort((a, b) => b - a);
  let largeCount = 0;
  for (const j of sortedJ) {
    const isLarge = j >= 8.0;
    if (isLarge) largeCount++;
    karplusAnalysis.push({
      jHz: j,
      classification: j >= 8.0 ? 'trans-diaxial (3J_aa, φ ≈ 160–180°)' : j <= 5.5 ? 'gauche (3J_ae / 3J_ee, φ ≈ 50–70°)' : 'intermediate / ring-flip averaged',
      expectedAA_Hz: jAA,
      expectedAE_Hz: jAE,
    });
    if (isLarge) {
      // Strongly favors axial, violates equatorial!
      const errAx = Math.max(0, Math.abs(j - jAA) - 1.5);
      const errEq = j - (jEE + 1.8);
      logAxial += -0.5 * ((errAx / 1.5) ** 2);
      logEq += -0.5 * ((errEq / 1.4) ** 2);
      violations.push({
        candidate: 'equatorial',
        restraint: `³J = ${j} Hz`,
        violation: +Math.max(0, j - 5.5).toFixed(2),
        unit: 'Hz',
        detail: `Equatorial protons only have gauche ³J_ea/³J_ee (1–5 Hz); ³J = ${j} Hz demands a trans-diaxial (anti-periplanar) alignment.`,
      });
    } else if (j <= 5.5) {
      // Compatible with equatorial (all small) OR with axial's gauche coupling if another large J is present!
      const errEq = Math.max(0, Math.abs(j - jAE) - 1.2);
      logEq += -0.5 * ((errEq / 1.5) ** 2);
      // If we only have small Js (no large J at all), penalize axial!
      if (sortedJ[0] < 7.5) {
        const missAx = (jAA - 3.0) - j;
        logAxial += -0.5 * ((missAx / 2.2) ** 2);
      }
    } else {
      // Intermediate 5.5..8.0 Hz
      logAxial -= 0.4;
      logEq -= 0.4;
    }
  }
  if (sortedJ.length > 0 && largeCount === 0) {
    violations.push({
      candidate: 'axial',
      restraint: `max(³J) = ${sortedJ[0]} Hz`,
      violation: +Math.max(0, 8.5 - sortedJ[0]).toFixed(2),
      unit: 'Hz',
      detail: `No large trans-diaxial coupling (8–13 Hz) observed; inconsistent with a fixed axial proton next to axial neighbors.`,
    });
  }

  // Evaluate 1,3-diaxial NOEs!
  // In a cyclohexane chair:
  //   - If H_x is AXIAL, distance to 1,3-axial partner is ~2.55 Å (strong/medium NOE!).
  //   - If H_x is EQUATORIAL, distance to 1,3-axial partner is ~3.95 Å (weak/absent!).
  for (let i = 0; i < parsedNoe.length; i++) {
    const r = parsedNoe[i];
    const orig = rawNoes[i] || {};
    const dAx = Number.isFinite(orig.distIfAxial) ? orig.distIfAxial : 2.55;
    const dEq = Number.isFinite(orig.distIfEquatorial) ? orig.distIfEquatorial : 3.95;

    const evalCand = (cand, dCand) => {
      let viol = 0;
      if (r.lowerA !== null && dCand < r.lowerA) viol = r.lowerA - dCand;
      else if (r.upperA !== null && Number.isFinite(r.upperA) && dCand > r.upperA) viol = dCand - r.upperA;
      else if (r.strength === 'absent' && dCand < 3.2) viol = 3.2 - dCand;
      if (viol > 0.05) {
        violations.push({
          candidate: cand,
          restraint: `1,3-NOE ${r.id} (${r.strength || `${r.distanceA} Å`})`,
          violation: +viol.toFixed(2),
          unit: 'Å',
          detail: `Expected ~${dCand.toFixed(2)} Å if ${cand} vs NOE bound [${r.lowerA ?? '?'}–${Number.isFinite(r.upperA) ? r.upperA : '∞'} Å].`,
        });
      }
      const target = r.distanceA ?? (r.strength === 'absent' ? 4.5 : 3.0);
      return -0.5 * ((viol / 0.35) ** 2) - 0.15 * (((dCand - target) / 0.6) ** 2);
    };

    logAxial += evalCand('axial', dAx);
    logEq += evalCand('equatorial', dEq);
  }

  const [probAxial, probEq] = softmaxProbabilities([logAxial, logEq]);
  const preferred = Math.abs(probAxial - probEq) < 15 ? 'ambiguous' : probAxial > probEq ? 'axial' : 'equatorial';
  const confidence = +(Math.max(probAxial, probEq) / 100).toFixed(4);

  const rationale = {
    zh:
      preferred === 'axial'
        ? `检测到反式双直立大偶合（³J_aa ≥ 8 Hz）和/或 1,3-双直立 NOE 增强，该质子处于椅式构象直立键（axial，置信度 ${probAxial.toFixed(1)}%），对应取代基位于平伏键（equatorial）。`
        : preferred === 'equatorial'
          ? `仅观察到邻位交叉小偶合（³J ≤ 5.5 Hz）且缺乏强 1,3-双直立 NOE，该质子处于椅式构象平伏键（equatorial，置信度 ${probEq.toFixed(1)}%），对应取代基位于直立键（axial）。`
          : `偶合常数与 NOE 信息接近构象平均/临界区（axial ${probAxial.toFixed(1)}% vs equatorial ${probEq.toFixed(1)}%），可能存在快速椅式翻转。`,
    en:
      preferred === 'axial'
        ? `Large trans-diaxial coupling (³J_aa ≥ 8 Hz) and/or 1,3-diaxial NOE confirm an AXIAL proton (${probAxial.toFixed(1)}%), placing its geminal substituent equatorial.`
        : preferred === 'equatorial'
          ? `Exclusively small gauche couplings (³J ≤ 5.5 Hz) without strong 1,3-diaxial NOE confirm an EQUATORIAL proton (${probEq.toFixed(1)}%), placing its geminal substituent axial.`
          : `Coupling and NOE restraints are borderline (axial ${probAxial.toFixed(1)}% vs equatorial ${probEq.toFixed(1)}%), suggesting conformational averaging / ring inversion.`,
  };

  return {
    mode: 'chair',
    preferred,
    probabilities: { axial: probAxial, equatorial: probEq },
    confidence,
    karplusReference: { jAA_Hz: jAA, jAE_Hz: jAE, jEE_Hz: jEE },
    karplusAnalysis,
    noeRestraints: parsedNoe,
    violations,
    rationale,
    provenance: { derived: true, method: 'Chair-Karplus+1,3-NOE' },
  };
}

function lookupPairMap(map, pair) {
  if (!map || !pair) return null;
  const a = pair[0], b = pair[1];
  let v = map[a + '-' + b];
  if (v !== undefined) { const n = Number(v); if (Number.isFinite(n)) return n; }
  v = map[b + '-' + a];
  if (v !== undefined) { const n = Number(v); if (Number.isFinite(n)) return n; }
  v = map[a + '/' + b];
  if (v !== undefined) { const n = Number(v); if (Number.isFinite(n)) return n; }
  v = map[b + '/' + a];
  if (v !== undefined) { const n = Number(v); if (Number.isFinite(n)) return n; }
  v = map[a + '_' + b];
  if (v !== undefined) { const n = Number(v); if (Number.isFinite(n)) return n; }
  v = map[b + '_' + a];
  if (v !== undefined) { const n = Number(v); if (Number.isFinite(n)) return n; }
  return null;
}

function analyzeDiastereomerSet(opts) {
  const candidates = Array.isArray(opts.candidates) ? opts.candidates : [];
  if (!candidates.length) {
    return {
      mode: 'diastereomers',
      preferred: null,
      candidates: [],
      confidence: 0,
      rationale: { zh: '未提供候选非对映异构体。', en: 'No candidate diastereomers provided.' },
    };
  }

  const noeParsed = estimateNOEDistances(opts.noeRestraints || opts.noe || [], opts);
  const noeRestraints = [];
  for (let i = 0; i < noeParsed.restraints.length; i++) {
    const r = noeParsed.restraints[i];
    if (r.pair) noeRestraints.push(r);
  }
  const rawJRestraints = Array.isArray(opts.jRestraints) ? opts.jRestraints : [];
  const parsedJRestraints = [];
  for (let ji = 0; ji < rawJRestraints.length; ji++) {
    const jr = rawJRestraints[ji];
    const pair = normalizePairKey(jr.pair || (jr.from && jr.to ? [jr.from, jr.to] : null));
    const obsJ = Number(jr.jHz ?? jr.J);
    if (!pair || !Number.isFinite(obsJ)) continue;
    parsedJRestraints.push({
      id: jr.id || `${pair[0]}-${pair[1]}`,
      pair,
      obsJ,
      tol: Number.isFinite(jr.tolHz) ? jr.tolHz : 1.5,
      enSum: jr.electronegativitySum || 0,
    });
  }

  const sigmaR = Number.isFinite(opts.sigmaR) ? opts.sigmaR : 0.4;
  const sigmaJ = Number.isFinite(opts.sigmaJ) ? opts.sigmaJ : 1.5;
  const invSigmaR = 1 / sigmaR;
  const invSigmaR15 = 1 / (sigmaR * 1.5);
  const invSigmaJ = 1 / sigmaJ;

  const nCand = candidates.length;
  const evals = new Array(nCand);
  const logScores = new Array(nCand);

  for (let idx = 0; idx < nCand; idx++) {
    const cand = candidates[idx];
    const id = cand.id || `iso_${idx + 1}`;
    const name = cand.name || id;
    const violations = [];
    let chi2 = 0;
    let nRestraints = 0;
    let noeSqErr = 0,
      noeCount = 0;
    let jSqErr = 0,
      jCount = 0;
    let maxViol = 0;

    for (let ri = 0; ri < noeRestraints.length; ri++) {
      const r = noeRestraints[ri];
      const dCand = lookupPairMap(cand.distances, r.pair);
      if (dCand === null) continue;
      nRestraints++;
      noeCount++;
      let viol = 0;
      if (r.lowerA !== null && dCand < r.lowerA) viol = r.lowerA - dCand;
      else if (r.upperA !== null && Number.isFinite(r.upperA) && dCand > r.upperA) viol = dCand - r.upperA;
      else if (r.strength === 'absent' && dCand < 4.0) viol = 4.0 - dCand;
      const targetErr = r.distanceA !== null ? dCand - r.distanceA : viol;
      noeSqErr += targetErr * targetErr;
      const vRatio = viol * invSigmaR;
      chi2 += vRatio * vRatio;
      if (r.distanceA !== null) {
        const tRatio = (dCand - r.distanceA) * invSigmaR15;
        chi2 += 0.25 * tRatio * tRatio;
      }
      if (viol > 0.05) {
        const roundedViol = +viol.toFixed(3);
        if (roundedViol > maxViol) maxViol = roundedViol;
        violations.push({
          type: 'NOE',
          restraintId: r.id,
          pair: r.pair,
          candidateValue: +dCand.toFixed(2),
          allowedRange: [r.lowerA, r.upperA],
          violation: roundedViol,
          unit: 'Å',
        });
      }
    }

    for (let ji = 0; ji < parsedJRestraints.length; ji++) {
      const jr = parsedJRestraints[ji];
      let candJ = lookupPairMap(cand.jPredicted, jr.pair);
      if (candJ === null) {
        const dih = lookupPairMap(cand.dihedrals, jr.pair);
        if (dih !== null) candJ = karplusPredictJ(dih, { electronegativitySum: jr.enSum });
      }
      if (candJ === null) continue;
      nRestraints++;
      jCount++;
      const err = Math.abs(jr.obsJ - candJ);
      const viol = err > jr.tol ? err - jr.tol : 0;
      jSqErr += err * err;
      const eRatio = err * invSigmaJ;
      chi2 += eRatio * eRatio;
      if (viol > 0.05) {
        const roundedViol = +viol.toFixed(2);
        if (roundedViol > maxViol) maxViol = roundedViol;
        violations.push({
          type: '3J_Karplus',
          restraintId: jr.id,
          pair: jr.pair,
          observedHz: jr.obsJ,
          candidateValue: +candJ.toFixed(2),
          violation: roundedViol,
          unit: 'Hz',
        });
      }
    }

    const logScore = -0.5 * chi2;
    logScores[idx] = logScore;
    evals[idx] = {
      id,
      name,
      logScore,
      chi2: +chi2.toFixed(3),
      nRestraints,
      noeRMSD_A: noeCount ? +Math.sqrt(noeSqErr / noeCount).toFixed(3) : null,
      jRMSD_Hz: jCount ? +Math.sqrt(jSqErr / jCount).toFixed(3) : null,
      violationCount: violations.length,
      maxViolation: violations.length ? +maxViol.toFixed(3) : 0,
      violations,
    };
  }

  const probs = softmaxProbabilities(logScores);
  const results = new Array(nCand);
  let totalProbability = 0;
  for (let i = 0; i < nCand; i++) {
    const e = evals[i];
    const p = probs[i];
    totalProbability += p;
    results[i] = {
      ...e,
      probability: p,
      satisfied: e.violationCount === 0,
    };
  }
  const ranked = results.slice().sort((a, b) => b.probability - a.probability);
  const top = ranked[0];
  const confidence = top ? +(top.probability / 100).toFixed(4) : 0;

  const rationale = {
    zh: top
      ? `联合 Karplus ³J 与 NOE 距离约束评分最优的立体异构体为 ${top.name}（概率 ${top.probability.toFixed(1)}%，违约 ${top.violationCount} 项，χ² = ${top.chi2}）。`
      : '未能完成立体异构体评分。',
    en: top
      ? `Joint Karplus ³J + NOE distance-restraint analysis selects ${top.name} (${top.probability.toFixed(1)}%, ${top.violationCount} violations, χ² = ${top.chi2}).`
      : 'Unable to rank diastereomers.',
  };

  return {
    mode: 'diastereomers',
    preferred: top?.id ?? null,
    winner: top ? { id: top.id, name: top.name, probability: top.probability, violationCount: top.violationCount } : null,
    candidates: results,
    ranked,
    confidence,
    totalProbability,
    rationale,
    provenance: { derived: true, method: 'StereoFitter-NOE+Karplus' },
  };
}

export function analyzeStereochemistry(opts = {}) {
  const mode =
    opts.mode ||
    (Array.isArray(opts.candidates) && opts.candidates.length
      ? 'diastereomers'
      : opts.ring || opts.chair || Array.isArray(opts.jValues) || Array.isArray(opts.couplings)
        ? 'chair'
        : 'alkene');
  if (mode === 'alkene' || mode === 'E/Z' || mode === 'ez') return analyzeAlkeneStereo(opts);
  if (mode === 'chair' || mode === 'ring' || mode === 'cyclohexane') return analyzeChairStereo(opts);
  if (mode === 'diastereomers' || mode === 'diastereomer' || mode === 'candidates') return analyzeDiastereomerSet(opts);
  throw new Error(`Unsupported stereochemistry analysis mode "${mode}". Use "alkene", "chair", or "diastereomers".`);
}

// ---------- 3. Multi-Nucleus Reference Registry (IUPAC 2001 Ξ & Pretsch/Reich) ----------
export const NUCLEI_DB = {
  '1H': {
    symbol: '1H',
    name: { zh: '氢谱 (¹H)', en: 'Proton (¹H)' },
    spin: 0.5,
    quadrupolar: false,
    naturalAbundancePct: 99.9885,
    gamma_MHzT: 42.5774785,
    freqRatio1H: 100.0,
    reference: 'TMS (0.00 ppm)',
    shiftRangePpm: [-1, 16],
    regions: [
      { label: { zh: '羧酸 OH', en: 'Carboxylic acid OH' }, range: [13.5, 10.0], typical: 11.5 },
      { label: { zh: '醛基 CHO', en: 'Aldehyde CHO' }, range: [10.5, 9.0], typical: 9.8 },
      { label: { zh: '芳氢 Ar-H', en: 'Aromatic Ar-H' }, range: [8.8, 6.4], typical: 7.3 },
      { label: { zh: '烯氢 C=C-H', en: 'Vinylic C=C-H' }, range: [7.2, 4.5], typical: 5.8 },
      { label: { zh: '连氧/卤素 CHn', en: 'O/halogen-attached CHn' }, range: [4.8, 3.1], typical: 3.8 },
      { label: { zh: '烯丙位 / α-羰基 / 苄基', en: 'Allylic / α-carbonyl / benzylic' }, range: [3.1, 1.7], typical: 2.3 },
      { label: { zh: '饱和烷基 CHn', en: 'Aliphatic alkyl CHn' }, range: [1.8, 0.5], typical: 1.2 },
    ],
    typicalCouplings: {
      '2J_HH_gem': [10, 18],
      '3J_HH_trans_alkene': [12, 18],
      '3J_HH_cis_alkene': [6, 12],
      '3J_HH_ortho_Ar': [6.5, 9.5],
      '4J_HH_meta_Ar': [1.0, 3.0],
      '3J_HH_axial_axial': [8, 13],
      '3J_HH_gauche': [1, 5],
    },
  },
  '13C': {
    symbol: '13C',
    name: { zh: '碳谱 (¹³C)', en: 'Carbon-13 (¹³C)' },
    spin: 0.5,
    quadrupolar: false,
    naturalAbundancePct: 1.07,
    gamma_MHzT: 10.7084,
    freqRatio1H: 25.14502,
    reference: 'TMS (0.00 ppm)',
    shiftRangePpm: [-10, 230],
    regions: [
      { label: { zh: '酮 / 醛羰基 C=O', en: 'Ketone / aldehyde C=O' }, range: [225, 185], typical: 200 },
      { label: { zh: '羧酸 / 酯 / 酰胺 C=O', en: 'Acid / ester / amide C=O' }, range: [185, 160], typical: 172 },
      { label: { zh: '芳碳 / 烯碳 sp²', en: 'Aromatic / alkene sp² C' }, range: [165, 100], typical: 128 },
      { label: { zh: '腈 C≡N / 炔碳 sp', en: 'Nitrile C≡N / alkyne sp C' }, range: [125, 65], typical: 118 },
      { label: { zh: '连氧/氮 sp³ 碳 (C-O / C-N)', en: 'Heteroatom-bearing sp³ C (C-O / C-N)' }, range: [90, 40], typical: 60 },
      { label: { zh: '饱和脂肪烃 sp³ 碳', en: 'Aliphatic sp³ C' }, range: [55, 0], typical: 25 },
    ],
    typicalCouplings: {
      '1J_CH_sp3': [120, 145],
      '1J_CH_sp2': [155, 175],
      '1J_CH_sp': [240, 260],
      '1J_CC': [30, 80],
    },
  },
  '19F': {
    symbol: '19F',
    name: { zh: '氟谱 (¹⁹F)', en: 'Fluorine-19 (¹⁹F)' },
    spin: 0.5,
    quadrupolar: false,
    naturalAbundancePct: 100.0,
    gamma_MHzT: 40.07757,
    freqRatio1H: 94.094011,
    reference: 'CFCl3 (0.00 ppm)',
    shiftRangePpm: [-220, 100],
    regions: [
      { label: { zh: '磺酰氟 / 酰氟 (-SO2F / -COF)', en: 'Sulfonyl / acyl fluoride (-SO2F / -COF)' }, range: [80, 15], typical: 50 },
      { label: { zh: '三氟甲基 (Ar-CF3 / R-CF3)', en: 'Trifluoromethyl (Ar-CF3 / R-CF3)' }, range: [-55, -85], typical: -63 },
      { label: { zh: '三氟乙酸 / TFA', en: 'Trifluoroacetic acid (TFA)' }, range: [-74, -78], typical: -76.5 },
      { label: { zh: '芳基氟 (Ar-F)', en: 'Aryl fluoride (Ar-F)' }, range: [-95, -145], typical: -115 },
      { label: { zh: '二氟亚甲基 (-CF2-)', en: 'Difluoromethylene (-CF2-)' }, range: [-90, -135], typical: -112 },
      { label: { zh: '脂肪族一氟代烷 (R-CH2F / R2CHF)', en: 'Aliphatic monofluoride (R-CH2F / R2CHF)' }, range: [-165, -235], typical: -210 },
    ],
    typicalCouplings: {
      '1J_CF': [230, 280],
      '2J_CF': [18, 35],
      '3J_CF': [3, 12],
      '4J_CF': [0.5, 4.0],
      '2J_HF': [45, 56],
      '3J_HF': [8, 45],
      '2J_FF_gem': [150, 300],
      '3J_FF_ortho': [18, 25],
    },
  },
  '31P': {
    symbol: '31P',
    name: { zh: '磷谱 (³¹P)', en: 'Phosphorus-31 (³¹P)' },
    spin: 0.5,
    quadrupolar: false,
    naturalAbundancePct: 100.0,
    gamma_MHzT: 17.25144,
    freqRatio1H: 40.480742,
    reference: '85% H3PO4 (0.00 ppm)',
    shiftRangePpm: [-250, 250],
    regions: [
      { label: { zh: '亚磷酸酯 P(OR)3', en: 'Phosphite P(OR)3' }, range: [160, 120], typical: 140 },
      { label: { zh: '氧化膦 R3P=O / 膦酸二酯 R-P(=O)(OR)2', en: 'Phosphine oxide / phosphonate' }, range: [60, 10], typical: 28 },
      { label: { zh: '磷酸酯 / ATP / 核酸磷酸骨架', en: 'Phosphate / diester / nucleotides' }, range: [5, -25], typical: -1 },
      { label: { zh: '三芳基/三烷基膦 PR3', en: 'Triaryl / trialkyl phosphine PR3' }, range: [10, -70], typical: -6 },
      { label: { zh: 'PF6⁻ 六氟磷酸根 (七重峰)', en: 'PF6- hexafluorophosphate (septet)' }, range: [-140, -150], typical: -144.5 },
    ],
    typicalCouplings: {
      '1J_CP': [10, 200],
      '2J_CP': [2, 25],
      '1J_HP': [180, 750],
      '2J_HP': [8, 25],
      '3J_HP': [5, 25],
      '1J_PF': [700, 1400],
      '2J_PP': [15, 45],
    },
  },
  '15N': {
    symbol: '15N',
    name: { zh: '氮谱 (¹⁵N)', en: 'Nitrogen-15 (¹⁵N)' },
    spin: 0.5,
    quadrupolar: false,
    naturalAbundancePct: 0.368,
    gamma_MHzT: -4.31727,
    freqRatio1H: 10.136767,
    reference: 'liq. NH3 (0.0 ppm; δ_NH3 = δ_CH3NO2 + 380.5)',
    shiftRangePpm: [0, 420],
    regions: [
      { label: { zh: '硝基 -NO2', en: 'Nitro -NO2' }, range: [400, 360], typical: 380 },
      { label: { zh: '吡啶 / 亚胺 sp² N', en: 'Pyridine / imine sp² N' }, range: [340, 280], typical: 317 },
      { label: { zh: '腈 -C≡N', en: 'Nitrile -C≡N' }, range: [265, 235], typical: 250 },
      { label: { zh: '吲哚 / 吡咯 NH', en: 'Indole / pyrrole NH' }, range: [160, 125], typical: 135 },
      { label: { zh: '酰胺 / 肽键 -CONH-', en: 'Amide / peptide -CONH-' }, range: [135, 100], typical: 118 },
      { label: { zh: '苯胺 Ar-NH2', en: 'Aniline Ar-NH2' }, range: [75, 45], typical: 56 },
      { label: { zh: '脂肪胺 R-NH2 / R3N', en: 'Aliphatic amine' }, range: [55, 10], typical: 30 },
    ],
    typicalCouplings: {
      '1J_NH': [70, 95],
      '2J_NH': [1, 15],
      '1J_CN': [5, 25],
    },
  },
  '11B': {
    symbol: '11B',
    name: { zh: '硼谱 (¹¹B)', en: 'Boron-11 (¹¹B)' },
    spin: 1.5,
    quadrupolar: true,
    naturalAbundancePct: 80.1,
    gamma_MHzT: 13.66297,
    freqRatio1H: 32.083974,
    reference: 'BF3·OEt2 (0.00 ppm)',
    shiftRangePpm: [-100, 100],
    regions: [
      { label: { zh: '三烷基硼 BR3', en: 'Trialkylborane BR3' }, range: [90, 65], typical: 85 },
      { label: { zh: '硼酸 / 硼酸酯 R-B(OR)2 (如 Bpin)', en: 'Boronic acid / ester R-B(OR)2 (e.g. Bpin)' }, range: [36, 24], typical: 30 },
      { label: { zh: '硼酸三酯 B(OR)3', en: 'Borate ester B(OR)3' }, range: [22, 14], typical: 18 },
      { label: { zh: '四配位硼酸盐 BF4⁻ / R-BF3⁻ / B(OH)4⁻', en: 'Tetracoordinate borate (BF4- / R-BF3-)' }, range: [10, -15], typical: 0 },
      { label: { zh: '硼氢化物 BH4⁻ / BH3·L', en: 'Borohydride BH4- / amine-borane' }, range: [-10, -50], typical: -38 },
    ],
    typicalCouplings: {
      '1J_BH': [80, 150],
      '1J_BF': [1, 70],
      '1J_CB': [40, 80],
    },
  },
  '29Si': {
    symbol: '29Si',
    name: { zh: '硅谱 (²⁹Si)', en: 'Silicon-29 (²⁹Si)' },
    spin: 0.5,
    quadrupolar: false,
    naturalAbundancePct: 4.683,
    gamma_MHzT: -8.46545,
    freqRatio1H: 19.867187,
    reference: 'TMS (0.00 ppm)',
    shiftRangePpm: [-150, 50],
    regions: [
      { label: { zh: '硅醚保护基 TMS / TBS / TIPS-OR (M 单元)', en: 'Silyl ether R3Si-OR (TMS / TBS / TIPS)' }, range: [28, 8], typical: 18 },
      { label: { zh: '四烷基硅烷 R4Si / TMS', en: 'Tetraalkylsilane R4Si / TMS' }, range: [10, -15], typical: 0 },
      { label: { zh: '二甲基硅氧烷 / 硅油 (D 单元)', en: 'Polydimethylsiloxane (D unit)' }, range: [-15, -25], typical: -22 },
      { label: { zh: '三烷氧基硅烷 R-Si(OR)3 (T 单元)', en: 'Trialkoxysilane R-Si(OR)3 (T unit)' }, range: [-40, -70], typical: -55 },
      { label: { zh: '正硅酸酯 Si(OR)4 / SiO2 (Q 单元)', en: 'Silicate Si(OR)4 / silica (Q unit)' }, range: [-80, -120], typical: -105 },
    ],
    typicalCouplings: {
      '1J_SiH': [180, 320],
      '1J_SiC': [50, 90],
      '1J_SiF': [170, 350],
      '2J_SiH': [6, 12],
    },
  },
};

// ---------- 4. Modern 2D Experiment Metadata Registry ----------
export const EXPERIMENT_2D_META = {
  HSQC: {
    id: 'HSQC',
    name: { zh: 'HSQC (异核单量子相关)', en: 'HSQC (Heteronuclear Single Quantum Coherence)' },
    axes: { f2: '1H', f1: '13C' },
    mechanism: 'through-bond',
    bondRange: [1, 1],
    phaseConvention: { zh: '标准不区分相位，所有直接 C–H 峰同相。', en: 'Unedited: all 1-bond C–H cross-peaks share the same phase.' },
    sensitivity: 'high',
    useCase: { zh: '确定每个质子直接相连的碳（¹J_CH）。', en: 'Maps every proton to its directly attached carbon (¹J_CH).' },
  },
  'HSQC-ME': {
    id: 'HSQC-ME',
    name: { zh: 'HSQC-ME / Multiplicity-Edited HSQC', en: 'Multiplicity-Edited HSQC' },
    axes: { f2: '1H', f1: '13C' },
    mechanism: 'through-bond',
    bondRange: [1, 1],
    phaseConvention: {
      zh: 'CH 与 CH₃ 为正相位（通常红色/蓝绿），CH₂ 为负相位（反相，通常蓝色/橙色）；相当于 HSQC + DEPT-135 合一。',
      en: 'CH and CH3 are positive phase; CH2 is inverted (negative phase) — combines HSQC and DEPT-135 in one experiment.',
    },
    sensitivity: 'high',
    useCase: { zh: '同步确定一步 C–H 连接与 CH/CH₃ vs CH₂ 碳级数。', en: 'Simultaneous 1-bond C–H correlation and CH/CH3 vs CH2 multiplicity editing.' },
  },
  HMQC: {
    id: 'HMQC',
    name: { zh: 'HMQC (异核多量子相关)', en: 'HMQC (Heteronuclear Multiple Quantum Coherence)' },
    axes: { f2: '1H', f1: '13C' },
    mechanism: 'through-bond',
    bondRange: [1, 1],
    phaseConvention: { zh: '不区分 CH₂ 相位，F1 维度含少量 ¹H–¹H 偶合增宽。', en: 'Unedited 1-bond C–H; F1 dimension includes slight homonuclear H–H broadening.' },
    sensitivity: 'high',
    useCase: { zh: '一步 C–H 归属（经典短脉冲序列）。', en: '1-bond C–H correlation with simple pulse sequence.' },
  },
  HMBC: {
    id: 'HMBC',
    name: { zh: 'HMBC (异核多键相关)', en: 'HMBC (Heteronuclear Multiple Bond Correlation)' },
    axes: { f2: '1H', f1: '13C' },
    mechanism: 'through-bond',
    bondRange: [2, 3],
    fuzzyRange: [4, 4],
    phaseConvention: { zh: '通常以绝对值模式显示（无相位符号）；季碳和跨杂原子连接的核心工具。', en: 'Typically magnitude-mode; bridges across quaternary carbons and heteroatoms (²J, ³J; occasional ⁴J).' },
    sensitivity: 'medium',
    useCase: { zh: '把独立自旋片段跨季碳、羰基和杂原子拼接成完整分子骨架。', en: 'Assembles spin-system fragments across quaternary carbons, carbonyls, and heteroatoms.' },
  },
  H2BC: {
    id: 'H2BC',
    name: { zh: 'H2BC (选择性两键 C–H 相关)', en: 'H2BC (Heteronuclear 2-Bond Correlation)' },
    axes: { f2: '1H', f1: '13C' },
    mechanism: 'through-bond',
    bondRange: [2, 2],
    phaseConvention: {
      zh: '严格选择 ²J_CH 且仅检出带质子的邻位碳（抑制季碳与绝大多数 ³J_CH），完美区分 HMBC 中的 2 键与 3 键歧义！',
      en: 'Selectively detects 2-bond C–H correlations to protonated carbons (suppresses quaternary C and most 3J_CH), resolving 2J vs 3J HMBC ambiguity.',
    },
    sensitivity: 'medium',
    useCase: { zh: '消除 HMBC 中 ²J vs ³J 模糊性，精准建立邻位 CHn–CHm 连接。', en: 'Eliminates 2J vs 3J ambiguity in HMBC for protonated carbon chains.' },
  },
  COSY: {
    id: 'COSY',
    name: { zh: 'COSY (同核相关谱)', en: 'COSY (Correlation Spectroscopy)' },
    axes: { f2: '1H', f1: '1H' },
    mechanism: 'through-bond',
    bondRange: [2, 3],
    fuzzyRange: [4, 4],
    phaseConvention: { zh: '对称对角阵；强峰为 ²J/³J，偶见弱 ⁴J（烯丙位、间位芳氢、W-偶合）。', en: 'Symmetric around diagonal; strong cross-peaks for ²J/³J, occasional weak ⁴J (allylic, meta-Ar, W-coupling).' },
    sensitivity: 'very-high',
    useCase: { zh: '快速构建相邻质子偶合链。', en: 'Identifies directly coupled vicinal/geminal proton pairs.' },
  },
  TOCSY: {
    id: 'TOCSY',
    name: { zh: 'TOCSY (全相关谱)', en: 'TOCSY (Total Correlation Spectroscopy)' },
    axes: { f2: '1H', f1: '1H' },
    mechanism: 'through-bond',
    bondRange: [2, 6],
    phaseConvention: { zh: '自旋锁定磁化沿整个未中断的质子自旋体系传递（受混合时间 20–120 ms 调控）。', en: 'Relays magnetization across an entire unbroken proton spin system (controlled by mixing time 20–120 ms).' },
    sensitivity: 'high',
    useCase: { zh: '在拥挤谱图中一次性划出完整氨基酸、糖环或烷基链自旋体系。', en: 'Separates complete spin systems (peptides, sugars, crowded aliphatic chains).' },
  },
  NOESY: {
    id: 'NOESY',
    name: { zh: 'NOESY (核欧沃豪泽效应谱)', en: 'NOESY (Nuclear Overhauser Effect Spectroscopy)' },
    axes: { f2: '1H', f1: '1H' },
    mechanism: 'through-space',
    bondRange: null,
    distanceRangeA: [1.8, 5.0],
    phaseConvention: {
      zh: '相位敏感：小分子 (ωτc < 1, MW < 600) NOE 交叉峰与对角峰**反相**；大分子 (ωτc > 1, MW > 2000) 与对角峰**同相**；中等分子量 (~1000 Da) NOE 过零减弱！化学交换 (EXSY) 始终与对角峰**同相**。',
      en: 'Phase-sensitive: small molecules (ωτc < 1) give cross-peaks OPPOSITE sign to diagonal; large molecules (ωτc > 1) give SAME sign as diagonal; mid-MW (~1 kDa) passes through zero! Chemical exchange (EXSY) is always SAME sign as diagonal.',
    },
    sensitivity: 'medium',
    useCase: { zh: '通过 r⁻⁶ 空间距离测定 E/Z 构型、相对构型与构象。', en: 'Measures through-space distances (∝ r⁻⁶) for E/Z geometry, relative configuration, and conformation.' },
  },
  ROESY: {
    id: 'ROESY',
    name: { zh: 'ROESY (旋转坐标系 NOE 谱)', en: 'ROESY (Rotating-Frame Overhauser Effect Spectroscopy)' },
    axes: { f2: '1H', f1: '1H' },
    mechanism: 'through-space',
    bondRange: null,
    distanceRangeA: [1.8, 5.0],
    phaseConvention: {
      zh: '相位敏感：**无论分子量大小**，真实 ROE 交叉峰始终与对角峰**反相**（不会出现过零死区！）；而化学交换 (EXSY) 与 TOCSY 伪峰与对角峰**同相**，极易区分！',
      en: 'Phase-sensitive: true ROE cross-peaks are ALWAYS OPPOSITE sign to the diagonal regardless of molecular weight (no zero-crossing!), cleanly separating ROE from same-sign EXSY/TOCSY artifacts.',
    },
    sensitivity: 'medium',
    useCase: { zh: '中等分子量天然产物/环肽 (500–2000 Da) 或需严格区分 NOE 与化学交换时首选。', en: 'Preferred for mid-MW natural products/peptides (500–2000 Da) and distinguishing dipolar transfer from chemical exchange.' },
  },
  '1,1-ADEQUATE': {
    id: '1,1-ADEQUATE',
    name: { zh: '1,1-ADEQUATE (经 ¹H 检出的直接 C–C 相关)', en: '1,1-ADEQUATE (Direct C–C via ¹H Detection)' },
    axes: { f2: '1H', f1: '13C' },
    mechanism: 'through-bond',
    bondRange: [1, 1],
    phaseConvention: {
      zh: '传递路径 H_a → C_a → C_b（¹J_CH + ¹J_CC），给出无歧义的相邻碳–碳直接键（灵敏度远高于 INADEQUATE，约 10–30×）。',
      en: 'Transfers H_a → C_a → C_b via ¹J_CH and ¹J_CC, revealing unambiguous direct C–C bonds with ~10–30× higher sensitivity than INADEQUATE.',
    },
    sensitivity: 'low',
    useCase: { zh: '缺氢稠环、复杂天然产物中确证直接 C–C 连接，区分 ²J 与 ³J HMBC。', en: 'Unambiguously proves direct C–C bonds in proton-deficient polycycles and natural products.' },
  },
  INADEQUATE: {
    id: 'INADEQUATE',
    name: { zh: 'INADEQUATE (直接 ¹³C–¹³C 双量子骨架谱)', en: 'INADEQUATE (Direct ¹³C–¹³C Double-Quantum Connectivity)' },
    axes: { f2: '13C', f1: '13C-DQ' },
    mechanism: 'through-bond',
    bondRange: [1, 1],
    phaseConvention: {
      zh: '利用自然丰度 ¹³C–¹³C 对（0.01%），成对交叉峰共享 F1 双量子频率 ω_A + ω_B，直接逐键描出整个碳骨架！',
      en: 'Exploits adjacent ¹³C–¹³C pairs (0.01% natural abundance); bonded carbons share a horizontal double-quantum frequency ω_A + ω_B, tracing the carbon skeleton directly.',
    },
    sensitivity: 'very-low',
    useCase: { zh: '终极碳骨架铁证（需高浓度样品或 ¹³C 标记/超低温探头）。', en: 'Gold-standard direct carbon-carbon bond graph (requires high concentration, cryoprobe, or ¹³C enrichment).' },
  },
  DOSY: {
    id: 'DOSY',
    name: { zh: 'DOSY (扩散排序谱)', en: 'DOSY (Diffusion-Ordered Spectroscopy)' },
    axes: { f2: '1H', f1: 'log D' },
    mechanism: 'diffusion',
    bondRange: null,
    phaseConvention: {
      zh: '非穿键/穿空间，按分子平动扩散系数 D（Stokes–Einstein 方程 r_H = k_B T / 6πηD）在虚拟色谱维分离混合物组分。',
      en: 'Virtual NMR chromatography: separates mixture components by translational diffusion coefficient D via Stokes–Einstein (r_H = k_B T / 6πηD).',
    },
    sensitivity: 'high',
    useCase: { zh: '混合物组分分离、聚集态/配合物识别、相对流体力学半径与分子量估算。', en: 'Separates mixtures without physical chromatography, detects aggregation/complexation, and estimates hydrodynamic radius / MW.' },
  },
};

// ---------- 5. Multi-Nucleus Coupling & Region Analyzer ----------
export function analyzeMultinucleusCoupling({
  nucleus = '19F',
  coupledNucleus = '13C',
  observedJHz = null,
  shiftPpm = null,
  nEquivalentSpins = 1,
} = {}) {
  const nucInfo = NUCLEI_DB[nucleus];
  if (!nucInfo) {
    throw new Error(`Unsupported nucleus "${nucleus}". Supported: ${Object.keys(NUCLEI_DB).join(', ')}`);
  }
  const cInfo = NUCLEI_DB[coupledNucleus] || null;

  const safeShift = Number.isFinite(shiftPpm) ? Number(shiftPpm) : null;
  const safeJ = Number.isFinite(observedJHz) && observedJHz > 0 ? Number(observedJHz) : null;

  // Match shift against characteristic chemical shift regions.
  const shiftMatches = [];
  if (safeShift !== null) {
    for (const reg of nucInfo.regions) {
      const hi = Math.max(reg.range[0], reg.range[1]);
      const lo = Math.min(reg.range[0], reg.range[1]);
      if (safeShift >= lo && safeShift <= hi) {
        shiftMatches.push({
          label: reg.label,
          range: reg.range,
          typical: reg.typical,
          deltaFromTypical: +(safeShift - reg.typical).toFixed(2),
        });
      }
    }
  }

  // Match observed coupling constant J against both nuclei's coupling tables.
  const pairTokens = [
    `${nucleus.replace(/\d+/g, '')}${coupledNucleus.replace(/\d+/g, '')}`,
    `${coupledNucleus.replace(/\d+/g, '')}${nucleus.replace(/\d+/g, '')}`,
  ];
  const couplingMatches = [];
  if (safeJ !== null) {
    const tables = [
      ...(nucInfo.typicalCouplings ? Object.entries(nucInfo.typicalCouplings) : []),
      ...(cInfo?.typicalCouplings ? Object.entries(cInfo.typicalCouplings) : []),
    ];
    const seen = new Set();
    for (const [key, [lo, hi]] of tables) {
      if (seen.has(key)) continue;
      seen.add(key);
      const suffix = key.split('_')[1] || '';
      if (!pairTokens.includes(suffix)) continue;
      if (safeJ >= lo * 0.85 && safeJ <= hi * 1.15) {
        const inCore = safeJ >= lo && safeJ <= hi;
        couplingMatches.push({
          couplingType: key,
          bondOrder: Number(key[0]) || null,
          expectedRangeHz: [lo, hi],
          inCoreRange: inCore,
        });
      }
    }
    couplingMatches.sort((a, b) => Number(b.inCoreRange) - Number(a.inCoreRange) || (a.bondOrder ?? 9) - (b.bondOrder ?? 9));
  }

  // Predict splitting line count = 2*n*I + 1 caused by nEquivalentSpins of `nucleus` on `coupledNucleus`!
  const nSpins = Number.isFinite(nEquivalentSpins) ? Math.max(0, Math.floor(nEquivalentSpins)) : 0;
  const nLines = Math.round(2 * nSpins * nucInfo.spin + 1);
  const multNames = { 1: 's', 2: 'd', 3: 't', 4: 'q', 5: 'quint', 6: 'sext', 7: 'sept' };
  const splitting = {
    coupledTo: nucleus,
    spin: nucInfo.spin,
    nEquivalent: nSpins,
    lineCount: nLines,
    multiplicity: multNames[nLines] || `${nLines}-line multiplet`,
    note: nucInfo.quadrupolar
      ? `Quadrupolar nucleus (I = ${nucInfo.spin}): rapid quadrupolar relaxation often broadens or collapses scalar splitting.`
      : `Spin-1/2 (I = 1/2): sharp Pascal-triangle splitting (${nLines} lines).`,
  };

  return {
    nucleus,
    coupledNucleus,
    nucleusMeta: {
      name: nucInfo.name,
      spin: nucInfo.spin,
      quadrupolar: nucInfo.quadrupolar,
      gamma_MHzT: nucInfo.gamma_MHzT,
      freqRatio1H: nucInfo.freqRatio1H,
      reference: nucInfo.reference,
    },
    shiftPpm: safeShift,
    shiftMatches,
    observedJHz: safeJ,
    couplingMatches,
    splitting,
  };
}

// ---------- 6. DOSY Mixture Clustering & Stokes–Einstein Analysis ----------
const SOLVENT_VISCOSITY_MPAS_298K = {
  cdcl3: 0.542,
  'dmso-d6': 1.996,
  dmso: 1.996,
  cd3od: 0.544,
  meod: 0.544,
  d2o: 1.095,
  h2o: 0.89,
  'acetone-d6': 0.306,
  c6d6: 0.604,
  cd3cn: 0.345,
  cd2cl2: 0.413,
  'thf-d8': 0.456,
  'toluene-d8': 0.56,
};

// 1D sorted-array Lloyd k-means using Float64Array/Int32Array with O(n + k) monotone frontier & early convergence.
function kMeans1DSorted(sortedVals, k) {
  const n = sortedVals.length;
  const centers = new Float64Array(k);
  const sums = new Float64Array(k);
  const counts = new Int32Array(k);
  const sortedLabels = new Int32Array(n);

  // Deterministic quantile initialization (monotonically non-decreasing in logD)
  for (let c = 0; c < k; c++) {
    const idx = Math.min(n - 1, Math.floor(((c + 0.5) * n) / k));
    centers[c] = sortedVals[idx];
  }

  for (let iter = 0; iter < 50; iter++) {
    let changed = false;
    sums.fill(0);
    counts.fill(0);
    let c = 0;
    for (let i = 0; i < n; i++) {
      const v = sortedVals[i];
      let bestD = Math.abs(v - centers[c]);
      while (c + 1 < k) {
        const dNext = Math.abs(v - centers[c + 1]);
        if (dNext < bestD) {
          bestD = dNext;
          c++;
        } else if (centers[c + 1] === centers[c]) {
          let j = c + 2;
          while (j < k && centers[j] === centers[c]) j++;
          if (j < k) {
            const dJump = Math.abs(v - centers[j]);
            if (dJump < bestD) {
              bestD = dJump;
              c = j;
              continue;
            }
          }
          break;
        } else {
          break;
        }
      }
      if (sortedLabels[i] !== c) {
        sortedLabels[i] = c;
        changed = true;
      }
      sums[c] += v;
      counts[c]++;
    }
    let moved = false;
    for (let j = 0; j < k; j++) {
      if (counts[j] > 0) {
        const nextC = sums[j] / counts[j];
        if (nextC !== centers[j]) {
          centers[j] = nextC;
          moved = true;
        }
      }
    }
    if (!changed || !moved) break;
  }

  // Since centers[0] <= ... <= centers[k-1], reversing index puts highest logD (fastest diffusing) first.
  for (let i = 0; i < n; i++) {
    sortedLabels[i] = k - 1 - sortedLabels[i];
  }
  return sortedLabels;
}

export function analyzeDOSY(peaks = [], opts = {}) {
  const list = Array.isArray(peaks) ? peaks : [];
  const solventRaw = String(opts.solvent || 'CDCl3');
  const solventKey = solventRaw.trim().toLowerCase();
  const tempK = Number.isFinite(opts.tempK) && opts.tempK > 0 ? opts.tempK : 298.15;
  const viscosity_mPas =
    Number.isFinite(opts.viscosity_mPas) && opts.viscosity_mPas > 0
      ? opts.viscosity_mPas
      : SOLVENT_VISCOSITY_MPAS_298K[solventKey] ?? 0.542;
  const eta_Pas = viscosity_mPas * 1e-3;
  const powerAlpha = Number.isFinite(opts.powerLawAlpha) && opts.powerLawAlpha > 0 ? opts.powerLawAlpha : 0.55;
  const invPowerAlpha = 1 / powerAlpha;
  const gapThreshold = Number.isFinite(opts.gapThresholdLogD) && opts.gapThresholdLogD > 0 ? opts.gapThresholdLogD : 0.12;

  // Normalize peak diffusion entries into log10(D in m^2/s).
  const valid = [];
  for (let i = 0; i < list.length; i++) {
    const p = list[i];
    if (!p) continue;
    let logD = null;
    if (Number.isFinite(p.logD)) {
      logD = Number(p.logD);
    } else if (Number.isFinite(p.D) && p.D > 0) {
      logD = Math.log10(Number(p.D));
    }
    if (logD === null || !Number.isFinite(logD)) continue;
    valid.push({
      id: p.id || `dosy_${i + 1}`,
      ppm: Number.isFinite(p.ppm) ? Number(p.ppm) : null,
      logD,
      label: p.label || null,
    });
  }

  const n = valid.length;
  if (!n) {
    return {
      solvent: solventRaw,
      tempK,
      viscosity_mPas,
      resolvedCount: 0,
      components: [],
      assignments: [],
      provenance: { derived: true, method: 'DOSY-Stokes-Einstein', note: 'No valid diffusion peaks provided.' },
    };
  }

  // Sort once via index permutation into Float64Array (used for both gap detection and 1D k-means).
  const logDs = new Float64Array(n);
  const order = new Int32Array(n);
  for (let i = 0; i < n; i++) {
    logDs[i] = valid[i].logD;
    order[i] = i;
  }
  order.sort((a, b) => logDs[a] - logDs[b]);
  const sortedVals = new Float64Array(n);
  for (let i = 0; i < n; i++) sortedVals[i] = logDs[order[i]];

  let k;
  if (Number.isInteger(opts.kClusters) && opts.kClusters >= 1) {
    k = Math.min(n, opts.kClusters);
  } else {
    // Auto-detect number of mixture components by counting natural gaps >= gapThreshold in sorted logD.
    let splits = 0;
    for (let i = 1; i < n; i++) {
      if (sortedVals[i] - sortedVals[i - 1] >= gapThreshold) splits++;
    }
    k = Math.min(n, splits + 1);
  }

  const labels = new Int32Array(n);
  if (k > 1) {
    const sortedLabels = kMeans1DSorted(sortedVals, k);
    for (let i = 0; i < n; i++) labels[order[i]] = sortedLabels[i];
  }

  // Group peaks in original order while accumulating cluster sums.
  const groups = new Array(k);
  const groupSums = new Float64Array(k);
  for (let c = 0; c < k; c++) groups[c] = [];
  for (let i = 0; i < n; i++) {
    const c = labels[i];
    groups[c].push(valid[i]);
    groupSums[c] += logDs[i];
  }

  const stokesPrefactor = (KB_SI * tempK * 1e10) / (6 * Math.PI * eta_Pas);
  const rawComponents = [];

  for (let c = 0; c < k; c++) {
    const g = groups[c];
    const glen = g.length;
    if (glen === 0) continue;
    const meanLogD = groupSums[c] / glen;
    let varSum = 0;
    const peaksOut = new Array(glen);
    for (let j = 0; j < glen; j++) {
      const p = g[j];
      const diff = p.logD - meanLogD;
      varSum += diff * diff;
      peaksOut[j] = { id: p.id, ppm: p.ppm, logD: +p.logD.toFixed(4), label: p.label };
    }
    const stdLogD = Math.sqrt(varSum / glen);
    const meanD_m2s = Math.pow(10, meanLogD);
    // Stokes-Einstein hydrodynamic radius: r_H = k_B * T / (6 * pi * eta * D)
    const rH_A = stokesPrefactor / meanD_m2s;
    rawComponents.push({
      _origC: c,
      componentId: '',
      peakCount: glen,
      meanLogD: +meanLogD.toFixed(4),
      stdLogD: +stdLogD.toFixed(4),
      meanD_m2s: Number(meanD_m2s.toExponential(4)),
      hydrodynamicRadiusA: +rH_A.toFixed(3),
      peaks: peaksOut,
    });
  }

  // Fastest diffusing (smallest molecule) first
  rawComponents.sort((a, b) => b.meanLogD - a.meanLogD);

  const compIdByCluster = new Array(k);
  const nComp = rawComponents.length;
  for (let idx = 0; idx < nComp; idx++) {
    const cid = `comp_${idx + 1}`;
    rawComponents[idx].componentId = cid;
    compIdByCluster[rawComponents[idx]._origC] = cid;
    delete rawComponents[idx]._origC;
  }

  const smallestR = rawComponents[0].hydrodynamicRadiusA;
  const fastestD = rawComponents[0].meanD_m2s;

  // Optional external calibrant `{ logD, mw }` or viscosity-scaled Evans/Neufeld-Stalke empirical MW estimate.
  const refCal =
    opts.reference &&
    Number.isFinite(opts.reference.mw) &&
    opts.reference.mw > 0 &&
    ((Number.isFinite(opts.reference.D) && opts.reference.D > 0) || Number.isFinite(opts.reference.logD))
      ? {
          mw: Number(opts.reference.mw),
          D:
            Number.isFinite(opts.reference.D) && opts.reference.D > 0
              ? Number(opts.reference.D)
              : Math.pow(10, Number(opts.reference.logD)),
        }
      : null;

  // Reference baseline at 298 K in CDCl3 (eta = 0.542 mPa·s): MW = 200 Da -> D ≈ 1.10e-9 m^2/s
  const refD = refCal ? refCal.D : 1.1e-9 * (0.542 / viscosity_mPas) * (tempK / 298.15);
  const refMW = refCal ? refCal.mw : 200;

  const components = new Array(nComp);
  let minSeparationLogD = nComp > 1 ? Infinity : null;
  for (let i = 0; i < nComp; i++) {
    const c = rawComponents[i];
    const relRadius = +(c.hydrodynamicRadiusA / smallestR).toFixed(3);
    const relMwSpherical = +(relRadius * relRadius * relRadius).toFixed(2);
    const relMwPowerLaw = +Math.pow(fastestD / c.meanD_m2s, invPowerAlpha).toFixed(2);
    const estMW = refMW * Math.pow(refD / c.meanD_m2s, invPowerAlpha);
    components[i] = {
      ...c,
      relativeRadius: relRadius,
      relativeMwStokesEinstein: relMwSpherical,
      relativeMwPowerLaw: relMwPowerLaw,
      estimatedMW_Da: +estMW.toFixed(1),
      mwEstimated: true,
    };
    if (i > 0) {
      const sep = +(components[i - 1].meanLogD - components[i].meanLogD).toFixed(4);
      if (sep < minSeparationLogD) minSeparationLogD = sep;
    }
  }

  const assignments = new Array(n);
  for (let i = 0; i < n; i++) {
    const v = valid[i];
    assignments[i] = {
      id: v.id,
      ppm: v.ppm,
      logD: +v.logD.toFixed(4),
      componentId: compIdByCluster[labels[i]],
    };
  }

  return {
    solvent: solventRaw,
    tempK,
    viscosity_mPas,
    resolvedCount: nComp,
    minSeparationLogD,
    resolved: nComp <= 1 || (minSeparationLogD !== null && minSeparationLogD >= gapThreshold),
    components,
    assignments,
    provenance: {
      derived: true,
      method: 'DOSY-Stokes-Einstein + Evans-power-law',
      note: 'Hydrodynamic radii use exact Stokes-Einstein (k_B*T / 6πηD); MW estimates are empirical and sensitive to molecular shape and solvent viscosity.',
    },
  };
}

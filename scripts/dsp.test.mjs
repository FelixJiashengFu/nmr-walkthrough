import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';

import {
  PHYSICAL_CONSTANTS,
  nextPow2,
  fft,
  ifft,
  fftShift,
  ifftShift,
  removeDCOffset,
  removeGroupDelay,
  apodizeFID,
  zeroFillFID,
  phaseCorrect,
  autoPhaseACME,
  baselineALS,
  processFID,
  synthesizeFIDFromPeaks,
  savitzkyGolayCoeffs,
  evalPseudoVoigt,
  deconvolveGSD,
  eyringRate,
  eyringDeltaG,
  coalescenceMetrics,
  simulateDNMRExchange,
} from '../lib/dsp.mjs';

const root = fileURLToPath(new URL('../', import.meta.url));
const loadExample = name => JSON.parse(readFileSync(join(root, 'examples', name + '.json'), 'utf8'));

// ---------- 0. Browser-safety & zero-dependency audit ----------
test('lib/dsp.mjs is pure zero-dependency browser-safe ESM (no node:* imports or Buffer)', () => {
  const src = readFileSync(join(root, 'lib/dsp.mjs'), 'utf8');
  assert.doesNotMatch(src, /from\s+['"]node:/);
  assert.doesNotMatch(src, /\brequire\s*\(/);
  assert.doesNotMatch(src, /\bBuffer\b/);
  assert.doesNotMatch(src, /\bprocess\./);
});

// ---------- 1. FFT / IFFT accuracy, Parseval identity, auto zero-pad, fftShift ----------
test('FFT/IFFT round-trip error < 1e-10 and Parseval identity holds to machine precision', () => {
  const N = 1024;
  const re = new Float64Array(N);
  const im = new Float64Array(N);
  for (let n = 0; n < N; n++) {
    const t = n / N;
    re[n] = Math.cos(2 * Math.PI * 17 * t) + 0.4 * Math.sin(2 * Math.PI * 113 * t) - 0.25 * Math.cos(2 * Math.PI * 301 * t);
    im[n] = 0.7 * Math.sin(2 * Math.PI * 17 * t) - 0.3 * Math.cos(2 * Math.PI * 229 * t);
  }

  const fwd = fft(re, im);
  assert.equal(fwd.n, N);
  const inv = ifft(fwd.re, fwd.im);

  let maxErr = 0;
  let timeEnergy = 0;
  let freqEnergy = 0;
  for (let i = 0; i < N; i++) {
    const errR = Math.abs(inv.re[i] - re[i]);
    const errI = Math.abs(inv.im[i] - im[i]);
    if (errR > maxErr) maxErr = errR;
    if (errI > maxErr) maxErr = errI;
    timeEnergy += re[i] * re[i] + im[i] * im[i];
    freqEnergy += fwd.re[i] * fwd.re[i] + fwd.im[i] * fwd.im[i];
  }
  const parsevalRelErr = Math.abs(timeEnergy - freqEnergy / N) / timeEnergy;

  assert.ok(maxErr < 1e-10, `expected round-trip maxErr < 1e-10, got ${maxErr}`);
  assert.ok(parsevalRelErr < 1e-12, `expected Parseval relative error < 1e-12, got ${parsevalRelErr}`);

  // Non-power-of-2 auto zero-pad
  assert.equal(nextPow2(300), 512);
  const nonPow2 = fft([1, 2, 3, 4, 5], [0, -1, 0.5, 2, -0.5]);
  assert.equal(nonPow2.n, 8);
  assert.equal(nonPow2.originalLength, 5);
  const backNonPow2 = ifft(nonPow2.re, nonPow2.im);
  assert.ok(Math.abs(backNonPow2.re[2] - 3) < 1e-12);
  assert.ok(Math.abs(backNonPow2.im[3] - 2) < 1e-12);
  assert.ok(Math.abs(backNonPow2.re[7]) < 1e-12);

  // fftShift / ifftShift round-trip
  const sh = fftShift(fwd.re, fwd.im);
  const unsh = ifftShift(sh.re, sh.im);
  for (let i = 0; i < N; i++) {
    assert.ok(Math.abs(unsh.re[i] - fwd.re[i]) < 1e-14);
    assert.ok(Math.abs(unsh.im[i] - fwd.im[i]) < 1e-14);
  }
});

// ---------- 2. DC offset, Apodization windows, Zero-fill ----------
test('DC offset removal, all 5 apodization windows, and zeroFillFID behave accurately', () => {
  const N = 512;
  const re = new Float64Array(N);
  const im = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    re[i] = 3.25 + Math.exp(-i / 20) * Math.cos(0.3 * i);
    im[i] = -1.75 + Math.exp(-i / 20) * Math.sin(0.3 * i);
  }
  const dc = removeDCOffset(re, im, 0.125);
  assert.ok(Math.abs(dc.dcRe - 3.25) < 1e-6);
  assert.ok(Math.abs(dc.dcIm - -1.75) < 1e-6);
  assert.ok(Math.abs(dc.re[N - 1]) < 1e-5);

  const ones = new Float64Array(256).fill(1);
  const zeros = new Float64Array(256);

  const em = apodizeFID(ones, zeros, { type: 'exponential', lbHz: 2.0, swHz: 4000 });
  assert.ok(Math.abs(em.window[0] - 1) < 1e-12);
  assert.ok(em.window[255] < em.window[0] && em.window[255] > 0);

  const gm = apodizeFID(ones, zeros, { type: 'gaussian', lbHz: -2.0, gb: 0.2, swHz: 1000 });
  assert.ok(Math.abs(gm.window[0] - 1) < 1e-12);
  assert.ok(gm.window[Math.round(255 * 0.2)] > 1.0, 'TopSpin GM with lb<0 rises to maximum at gb*aq');
  assert.ok(gm.window[255] < gm.window[Math.round(255 * 0.2)]);

  const gmPos = apodizeFID(ones, zeros, { type: 'gaussian', lbHz: 5.0, swHz: 1000 });
  assert.ok(Math.abs(gmPos.window[0] - 1) < 1e-12 && gmPos.window[255] < 0.5);

  const sb = apodizeFID(ones, zeros, { type: 'sineBell', ssb: 2 });
  assert.ok(Math.abs(sb.window[0] - 1) < 1e-12 && Math.abs(sb.window[255]) < 1e-12);

  const sb0 = apodizeFID(ones, zeros, { type: 'sineBell', ssb: 0 });
  assert.ok(Math.abs(sb0.window[0]) < 1e-12 && Math.abs(sb0.window[128] - 1) < 1e-3);

  const qs = apodizeFID(ones, zeros, { type: 'shiftedSine2', ssb: 2 });
  assert.ok(Math.abs(qs.window[0] - 1) < 1e-12 && Math.abs(qs.window[128] - 0.5) < 1e-2 && Math.abs(qs.window[255]) < 1e-12);

  const tr = apodizeFID(ones, zeros, { type: 'trapezoid', riseFrac: 0.1, fallFrac: 0.8 });
  assert.ok(Math.abs(tr.window[0]) < 1e-12);
  assert.ok(Math.abs(tr.window[128] - 1) < 1e-12);
  assert.ok(Math.abs(tr.window[255]) < 1e-12);

  const zf2 = zeroFillFID(ones, zeros, 2);
  assert.equal(zf2.length, 512);
  assert.equal(zf2.re[255], 1);
  assert.equal(zf2.re[256], 0);
  const zfLen = zeroFillFID(ones, zeros, 2048);
  assert.equal(zfLen.length, 2048);
});

// ---------- 3. Bruker GRPDLY recovery & synthesizeFIDFromPeaks -> processFID peak accuracy ----------
test('Bruker grpdly removal and synthesizeFIDFromPeaks -> processFID recover peak positions within < 0.01 ppm', () => {
  const peaks = [
    { id: 'p1', ppm: 9.83, mult: 's', nH: 1, lwHz: 1.2 },
    { id: 'p2', ppm: 7.43, mult: 'd', J: [8.0], nH: 1, lwHz: 1.2 },
    { id: 'p3', ppm: 3.97, mult: 's', nH: 3, lwHz: 1.2 },
    { id: 'p4', ppm: 1.25, mult: 't', J: [7.1], nH: 3, lwHz: 1.2 },
  ];

  // Synthesize FID with realistic Bruker digital filter group delay GRPDLY = 67.9842
  const cleanFid = synthesizeFIDFromPeaks(peaks, {
    bfMHz: 500,
    swPpm: 12,
    o1p: 5.5,
    nPoints: 4096,
    grpdly: 0,
  });
  const brukerFid = synthesizeFIDFromPeaks(peaks, {
    bfMHz: 500,
    swPpm: 12,
    o1p: 5.5,
    nPoints: 4096,
    grpdly: 67.9842,
  });

  assert.equal(brukerFid.provenance.simulated, true);

  // Direct time-domain grpdly recovery check (exact inverse to machine precision)
  const recovered = removeGroupDelay(brukerFid.re, brukerFid.im, 67.9842);
  let maxTimeErr = 0;
  for (let i = 0; i < cleanFid.nPoints; i++) {
    const err = Math.hypot(recovered.re[i] - cleanFid.re[i], recovered.im[i] - cleanFid.im[i]);
    if (err > maxTimeErr) maxTimeErr = err;
  }
  assert.ok(maxTimeErr < 1e-12, `expected exact Bruker grpdly FID recovery error < 1e-12, got ${maxTimeErr}`);

  // Also inject DC offset on top of Bruker grpdly for end-to-end processFID pipeline
  const brukerFidWithDC = synthesizeFIDFromPeaks(peaks, {
    bfMHz: 500,
    swPpm: 12,
    o1p: 5.5,
    nPoints: 4096,
    grpdly: 67.9842,
    dcRe: 0.45,
    dcIm: -0.32,
  });

  // End-to-end processFID pipeline
  const spec = processFID(brukerFidWithDC, {
    removeDC: true,
    removeGroupDelay: true,
    apodization: { type: 'exponential', lbHz: 0.5 },
    zeroFill: 2,
    autoPhase: false,
  });

  assert.equal(spec.provenance.simulated, true);
  assert.ok(spec.provenance.processingSteps.some(s => s.startsWith('removeGroupDelay')));
  assert.equal(spec.ppm.length, 8192);
  assert.ok(spec.ppm[0] > spec.ppm[spec.ppm.length - 1], 'ppm axis must be descending');

  // Verify peak positions recovered to < 0.01 ppm (including singlet, doublet center, and triplet center)
  const findMaxPpmInWindow = (lo, hi) => {
    let bestVal = -Infinity;
    let bestPpm = NaN;
    for (let i = 0; i < spec.ppm.length; i++) {
      if (spec.ppm[i] >= lo && spec.ppm[i] <= hi && spec.real[i] > bestVal) {
        bestVal = spec.real[i];
        bestPpm = spec.ppm[i];
      }
    }
    return { ppm: bestPpm, val: bestVal };
  };

  const p983 = findMaxPpmInWindow(9.7, 9.95);
  const p397 = findMaxPpmInWindow(3.85, 4.1);
  const p125 = findMaxPpmInWindow(1.18, 1.32); // central peak of triplet
  // Doublet at 7.43 with J=8.0 Hz at 500 MHz -> lines at 7.43 ± 0.008 ppm
  const p743Hi = findMaxPpmInWindow(7.431, 7.46);
  const p743Lo = findMaxPpmInWindow(7.4, 7.429);
  const doubletCenter = 0.5 * (p743Hi.ppm + p743Lo.ppm);
  const doubletJHz = (p743Hi.ppm - p743Lo.ppm) * 500;

  assert.ok(Math.abs(p983.ppm - 9.83) < 0.01, `9.83 ppm recovered at ${p983.ppm}`);
  assert.ok(Math.abs(p397.ppm - 3.97) < 0.01, `3.97 ppm recovered at ${p397.ppm}`);
  assert.ok(Math.abs(p125.ppm - 1.25) < 0.01, `1.25 ppm recovered at ${p125.ppm}`);
  assert.ok(Math.abs(doubletCenter - 7.43) < 0.01, `7.43 ppm doublet center recovered at ${doubletCenter}`);
  assert.ok(Math.abs(doubletJHz - 8.0) < 0.8, `8.0 Hz J splitting recovered as ${doubletJHz.toFixed(2)} Hz`);

  // Also test on real example walkthrough (vanillin.json 1H peaks)
  const vanillin = loadExample('vanillin');
  const h1 = vanillin.spectra.find(s => s.nucleus === '1H');
  const vanFid = synthesizeFIDFromPeaks(h1.peaks, { bfMHz: h1.mhz, swPpm: 12, o1p: 6.0, nPoints: 4096 });
  const vanSpec = processFID(vanFid, { lbHz: 0.3, zeroFill: 2 });
  let maxVal = -Infinity;
  let maxAt = NaN;
  for (let i = 0; i < vanSpec.ppm.length; i++) {
    if (vanSpec.ppm[i] > 3.8 && vanSpec.ppm[i] < 4.15 && vanSpec.real[i] > maxVal) {
      maxVal = vanSpec.real[i];
      maxAt = vanSpec.ppm[i];
    }
  }
  assert.ok(Math.abs(maxAt - 3.97) < 0.01, `Vanillin OMe peak recovered at ${maxAt}`);
});

// ---------- 4. ACME Auto-Phasing on strongly distorted (ph0=73°, ph1=-45°) spectrum ----------
test('autoPhaseACME recovers strongly distorted (ph0=73°, ph1=-45°) spectrum with > 95% positive dominance', () => {
  const peaks = [
    { ppm: 9.83, mult: 's', nH: 1, lwHz: 1.5 },
    { ppm: 7.43, mult: 'd', J: [8.2], nH: 1, lwHz: 1.5 },
    { ppm: 6.29, mult: 's', nH: 1, lwHz: 2.5 },
    { ppm: 3.97, mult: 's', nH: 3, lwHz: 1.5 },
    { ppm: 1.45, mult: 't', J: [7.0], nH: 3, lwHz: 1.5 },
  ];

  // Generate clean complex spectrum via FID -> FFT
  const cleanFid = synthesizeFIDFromPeaks(peaks, { bfMHz: 400, swPpm: 12, o1p: 5.5, nPoints: 2048 });
  const cleanSpec = processFID(cleanFid, { zeroFill: 2, lbHz: 0.5 });

  // Inject strong phase distortion: ph0 = +73°, ph1 = -45° around pivot 0.5
  const distorted = phaseCorrect(cleanSpec.real, cleanSpec.imag, 73, -45, 0.5);

  // Confirm distorted spectrum is genuinely badly out of phase before ACME
  const posDominance = arr => {
    let posArea = 0;
    let negArea = 0;
    for (let i = 0; i < arr.length; i++) {
      if (arr[i] >= 0) posArea += arr[i];
      else negArea += -arr[i];
    }
    return posArea / (posArea + negArea);
  };
  const preDom = posDominance(distorted.re);
  assert.ok(preDom < 0.75, `expected badly distorted spectrum pre-ACME dominance < 0.75, got ${preDom}`);

  // Run ACME auto-phasing
  const phased = autoPhaseACME(distorted.re, distorted.im, { pivotFrac: 0.5 });
  const postDom = posDominance(phased.real);

  assert.ok(postDom > 0.95, `expected post-ACME positive peak dominance > 0.95, got ${postDom.toFixed(4)} (ph0=${phased.ph0Deg}, ph1=${phased.ph1Deg})`);
  assert.ok(Math.abs(phased.ph0Deg - -73) < 4.0, `expected ph0Deg ≈ -73°, got ${phased.ph0Deg}°`);
  assert.ok(Math.abs(phased.ph1Deg - 45) < 6.0, `expected ph1Deg ≈ +45°, got ${phased.ph1Deg}°`);

  // Also test end-to-end FID with phase error + noise + grpdly via processFID(..., { autoPhase: true })
  const noisyFid = synthesizeFIDFromPeaks(peaks, {
    bfMHz: 400,
    swPpm: 12,
    o1p: 5.5,
    nPoints: 2048,
    ph0Deg: 73,
    ph1Deg: -45,
    grpdly: 42.35,
    noiseLevel: 0.015,
    seed: 123,
  });
  const autoSpec = processFID(noisyFid, {
    removeDC: true,
    removeGroupDelay: true,
    lbHz: 0.8,
    zeroFill: 2,
    autoPhase: true,
  });
  // Peak heights should all be strongly positive after autoPhase
  let peakMax = -Infinity;
  let peakMin = Infinity;
  for (let i = 0; i < autoSpec.real.length; i++) {
    if (autoSpec.real[i] > peakMax) peakMax = autoSpec.real[i];
    if (autoSpec.real[i] < peakMin) peakMin = autoSpec.real[i];
  }
  assert.ok(peakMax > 0 && Math.abs(peakMin) / peakMax < 0.08, `expected clean positive absorption peaks, min/max=${(peakMin / peakMax).toFixed(4)}`);
});

// ---------- 5. ALS Baseline Correction on curved quadratic + sinusoidal baseline ----------
test('baselineALS flattens quadratic+sinusoidal baseline while preserving sharp Lorentzian peak heights within < 5%', () => {
  const N = 2048;
  const x = new Float64Array(N);
  const trueBase = new Float64Array(N);
  const purePeaks = new Float64Array(N);
  const y = new Float64Array(N);

  const peakDefs = [
    { c: 8.5, h: 12.0, w: 0.018 },
    { c: 5.2, h: 8.0, w: 0.022 },
    { c: 2.1, h: 15.0, w: 0.015 },
  ];

  for (let i = 0; i < N; i++) {
    const u = i / (N - 1);
    const ppm = 10 - 10 * u;
    x[i] = ppm;
    const b = 1.8 + 2.4 * (u - 0.5) * (u - 0.5) - 0.7 * u + 0.9 * Math.sin(2 * Math.PI * 1.5 * u);
    trueBase[i] = b;
    let sig = 0;
    for (const p of peakDefs) {
      sig += evalPseudoVoigt(ppm, p.c, p.h, p.w, 0);
    }
    purePeaks[i] = sig;
    y[i] = b + sig;
  }

  const res = baselineALS(y, { lambda: 1e5, p: 0.004, maxIter: 20 });
  assert.equal(res.method, 'als');
  assert.equal(res.corrected.length, N);
  assert.equal(res.baseline.length, N);

  // Check baseline flatness in peak-free regions
  let baseRmsBefore = 0;
  let baseRmsAfter = 0;
  let baseCount = 0;
  for (let i = 0; i < N; i++) {
    if (purePeaks[i] < 0.02) {
      baseRmsBefore += y[i] * y[i];
      baseRmsAfter += res.corrected[i] * res.corrected[i];
      baseCount++;
    }
  }
  baseRmsBefore = Math.sqrt(baseRmsBefore / baseCount);
  baseRmsAfter = Math.sqrt(baseRmsAfter / baseCount);
  assert.ok(baseRmsAfter < 0.05 * baseRmsBefore, `expected >95% baseline RMS reduction: before=${baseRmsBefore.toFixed(4)}, after=${baseRmsAfter.toFixed(4)}`);

  // Check peak height preservation (< 5% error) for every sharp Lorentzian peak
  for (const p of peakDefs) {
    let bestIdx = 0;
    let bestDist = Infinity;
    for (let i = 0; i < N; i++) {
      const d = Math.abs(x[i] - p.c);
      if (d < bestDist) {
        bestDist = d;
        bestIdx = i;
      }
    }
    const relErr = Math.abs(res.corrected[bestIdx] - purePeaks[bestIdx]) / purePeaks[bestIdx];
    assert.ok(relErr < 0.05, `peak at ${p.c} ppm height error ${(relErr * 100).toFixed(2)}% exceeds 5%`);
  }

  // Also test automatic polynomial fallback when N > maxAlsLength
  const polyRes = baselineALS(y, { maxAlsLength: 512, polyOrder: 6, p: 0.005 });
  assert.equal(polyRes.method, 'polynomial-irls');
  let polyPeakIdx = 0;
  let polyDist = Infinity;
  for (let i = 0; i < N; i++) {
    const d = Math.abs(x[i] - 2.1);
    if (d < polyDist) {
      polyDist = d;
      polyPeakIdx = i;
    }
  }
  assert.ok(Math.abs(polyRes.corrected[polyPeakIdx] - purePeaks[polyPeakIdx]) / purePeaks[polyPeakIdx] < 0.08);
});

// ---------- 6. Global Spectral Deconvolution (GSD) ----------
test('deconvolveGSD resolves two overlapping peaks separated by ~0.9 FWHM with R² > 0.98 and accurate centers & areas', () => {
  // Two overlapping pseudo-Voigt peaks separated by exactly 0.9 * FWHM (FWHM = 0.040 ppm, sep = 0.036 ppm)
  const truePeaks = [
    { ppm: 7.418, height: 1.0, fwhm: 0.04, eta: 0.2 },
    { ppm: 7.382, height: 0.72, fwhm: 0.04, eta: 0.2 },
  ];
  const trueArea = p => p.height * p.fwhm * ((1 - p.eta) * (Math.PI / 2) + p.eta * 0.5 * Math.sqrt(Math.PI / Math.LN2));
  const expectedAreas = truePeaks.map(trueArea);

  const N = 600;
  const ppm = new Float64Array(N);
  const intensity = new Float64Array(N);
  const hi = 7.75;
  const lo = 7.05;
  for (let i = 0; i < N; i++) {
    const x = hi - ((hi - lo) * i) / (N - 1);
    ppm[i] = x;
    intensity[i] =
      evalPseudoVoigt(x, truePeaks[0].ppm, truePeaks[0].height, truePeaks[0].fwhm, truePeaks[0].eta) +
      evalPseudoVoigt(x, truePeaks[1].ppm, truePeaks[1].height, truePeaks[1].fwhm, truePeaks[1].eta);
  }

  const gsd = deconvolveGSD(ppm, intensity, { bfMHz: 500 });
  assert.equal(gsd.provenance.derived, true);
  assert.equal(gsd.provenance.method, 'GSD-pseudo-Voigt');
  assert.equal(gsd.components.length, 2, `expected 2 resolved components, got ${gsd.components.length}`);
  assert.ok(gsd.r2 > 0.98, `expected R² > 0.98, got ${gsd.r2}`);
  assert.ok(gsd.r2 > 0.999, `expected near-exact fit on clean overlapping peaks, got R²=${gsd.r2}`);

  // Components are sorted descending by ppm
  const [c0, c1] = gsd.components;
  assert.ok(Math.abs(c0.ppm - truePeaks[0].ppm) < 0.002, `peak 1 center ${c0.ppm} vs ${truePeaks[0].ppm}`);
  assert.ok(Math.abs(c1.ppm - truePeaks[1].ppm) < 0.002, `peak 2 center ${c1.ppm} vs ${truePeaks[1].ppm}`);
  assert.ok(Math.abs(c0.area - expectedAreas[0]) / expectedAreas[0] < 0.05, `peak 1 area ${c0.area} vs ${expectedAreas[0]}`);
  assert.ok(Math.abs(c1.area - expectedAreas[1]) / expectedAreas[1] < 0.05, `peak 2 area ${c1.area} vs ${expectedAreas[1]}`);
  assert.ok(Math.abs(c0.fwhmHz - 0.04 * 500) < 1.5);
  assert.equal(c0.curve.length, N);
  assert.equal(gsd.composite.length, N);
  assert.equal(gsd.residual.length, N);

  // Verify Savitzky-Golay filter coefficients sum property (0th deriv sums to 1; 1st/2nd deriv sum to 0)
  const sg0 = savitzkyGolayCoeffs(9, 4, 0);
  const sg1 = savitzkyGolayCoeffs(9, 4, 1);
  const sg2 = savitzkyGolayCoeffs(9, 4, 2);
  assert.ok(Math.abs(sg0.reduce((a, b) => a + b, 0) - 1) < 1e-12);
  assert.ok(Math.abs(sg1.reduce((a, b) => a + b, 0)) < 1e-12);
  assert.ok(Math.abs(sg2.reduce((a, b) => a + b, 0)) < 1e-12);

  // Also test GSD on an unequal shoulder (1.0 : 0.42 separated by 0.85 FWHM, pure Lorentzian)
  const shoulder = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    shoulder[i] =
      evalPseudoVoigt(ppm[i], 7.42, 1.0, 0.04, 0) +
      evalPseudoVoigt(ppm[i], 7.386, 0.42, 0.04, 0);
  }
  const gsdShoulder = deconvolveGSD(ppm, shoulder, { bfMHz: 500 });
  assert.equal(gsdShoulder.components.length, 2, `expected shoulder to resolve into 2 components, got ${gsdShoulder.components.length}`);
  assert.ok(gsdShoulder.r2 > 0.99, `expected shoulder R² > 0.99, got ${gsdShoulder.r2}`);
});

// ---------- 7. Dynamic NMR (DNMR) Eyring, Coalescence & McConnell-Bloch Lineshape ----------
test('Eyring equation, coalescenceMetrics, and McConnell-Bloch DNMR reproduce slow, coalescence, and fast exchange limits', () => {
  // Classic DMF N-methyl rotation benchmark: deltaNu = 80 Hz (0.20 ppm at 400 MHz), deltaG‡ = 75 kJ/mol
  const bfMHz = 400;
  const ppmA = 3.0;
  const ppmB = 2.8;
  const deltaNuHz = (ppmA - ppmB) * bfMHz; // 80 Hz
  const deltaG = 75.0; // kJ/mol

  const cm = coalescenceMetrics(deltaNuHz, deltaG);
  const expectedKc = (Math.PI * 80) / Math.SQRT2;
  assert.ok(Math.abs(cm.k_c - expectedKc) < 1e-10);
  // Eyring rate evaluated at T_c_K must equal k_c to machine precision!
  const kAtTc = eyringRate(cm.T_c_K, deltaG);
  assert.ok(Math.abs(kAtTc - cm.k_c) / cm.k_c < 1e-10, `Eyring(T_c) = ${kAtTc} vs k_c = ${cm.k_c}`);
  // Inverse Eyring round-trip
  assert.ok(Math.abs(eyringDeltaG(cm.T_c_K, kAtTc) - deltaG) < 1e-10);
  // Sanity check physical constants
  assert.ok(Math.abs(PHYSICAL_CONSTANTS.kB / PHYSICAL_CONSTANTS.h - 2.083661912e10) / 2.083661912e10 < 1e-8);

  const countLocalMaxima = (ppmArr, intArr) => {
    let maxI = 0;
    for (let i = 0; i < intArr.length; i++) if (intArr[i] > maxI) maxI = intArr[i];
    const peaks = [];
    for (let i = 1; i < intArr.length - 1; i++) {
      if (intArr[i] > intArr[i - 1] && intArr[i] >= intArr[i + 1] && intArr[i] > 0.1 * maxI) {
        peaks.push({ ppm: ppmArr[i], val: intArr[i] });
      }
    }
    return peaks;
  };

  // 1) Slow exchange: k << k_c (T = T_c - 60 K) -> 2 sharp peaks at ppmA and ppmB
  const slow = simulateDNMRExchange({
    ppmA,
    ppmB,
    pA: 0.5,
    pB: 0.5,
    T2: 0.3,
    bfMHz,
    tempK: cm.T_c_K - 60,
    deltaG_kJmol: deltaG,
    nPoints: 1024,
  });
  assert.equal(slow.provenance.simulated, true);
  assert.equal(slow.provenance.method, 'McConnell-Bloch');
  assert.equal(slow.coalescence.regime, 'slow');
  const slowPeaks = countLocalMaxima(slow.ppm, slow.intensity);
  assert.equal(slowPeaks.length, 2, `expected 2 sharp peaks in slow exchange, got ${slowPeaks.length}`);
  assert.ok(Math.abs(slowPeaks[0].ppm - ppmA) < 0.005);
  assert.ok(Math.abs(slowPeaks[1].ppm - ppmB) < 0.005);

  // 2) Coalescence: T = T_c_K -> broad flat-top single coalesced envelope centered at midpoint 2.90 ppm
  const atTc = simulateDNMRExchange({
    ppmA,
    ppmB,
    pA: 0.5,
    pB: 0.5,
    T2: 1.0, // very narrow natural linewidth so exact Gutowsky-Holm flat-top shows clearly
    bfMHz,
    tempK: cm.T_c_K,
    deltaG_kJmol: deltaG,
    nPoints: 1024,
  });
  assert.equal(atTc.coalescence.regime, 'coalescence');
  const midIdx = Math.round(atTc.ppm.length / 2);
  const maxAtTc = Math.max(...atTc.intensity);
  const maxSlow = Math.max(...slow.intensity);
  assert.ok(maxAtTc < 0.3 * maxSlow, 'coalescence lineshape should be strongly broadened and lower in peak height');
  // Flat-top verification: intensity near midpoint 2.90 ppm is within 2% of maximum (no deep valley)
  const midVal = atTc.intensity[midIdx];
  assert.ok(midVal > 0.96 * maxAtTc, `expected flat-top coalescence at midpoint: midVal/max=${(midVal / maxAtTc).toFixed(4)}`);

  // 3) Fast exchange (unequal populations pA=0.75, pB=0.25): single sharp peak at weighted shift 0.75*3.0 + 0.25*2.8 = 2.95 ppm!
  const fast = simulateDNMRExchange({
    ppmA: 3.0,
    ppmB: 2.8,
    pA: 0.75,
    pB: 0.25,
    T2: 0.3,
    bfMHz,
    kEx: cm.k_c * 40,
    nPoints: 1024,
  });
  assert.equal(fast.coalescence.regime, 'fast');
  const fastPeaks = countLocalMaxima(fast.ppm, fast.intensity);
  assert.equal(fastPeaks.length, 1, `expected 1 sharp coalesced peak in fast exchange, got ${fastPeaks.length}`);
  const expectedWeightedPpm = 0.75 * 3.0 + 0.25 * 2.8;
  assert.ok(
    Math.abs(fastPeaks[0].ppm - expectedWeightedPpm) < 0.004,
    `expected fast-exchange peak at weighted shift ${expectedWeightedPpm}, got ${fastPeaks[0].ppm}`
  );

  // 4) General N-site (3-site) exchange matrix K: slow vs fast exchange weighted shift & area conservation
  const kSlow = 0.5;
  const kFast = 20000;
  const sites3 = [
    { ppm: 4.0, p: 0.5, T2: 0.25 },
    { ppm: 3.0, p: 0.3, T2: 0.25 },
    { ppm: 2.0, p: 0.2, T2: 0.25 },
  ];
  // Detailed balance K_ij = p_i * k
  const makeK3 = rate => [
    [-0.5 * rate, 0.5 * rate, 0.5 * rate],
    [0.3 * rate, -0.7 * rate, 0.3 * rate],
    [0.2 * rate, 0.2 * rate, -0.8 * rate],
  ];
  const d3Slow = simulateDNMRExchange({ sites: sites3, exchangeMatrix: makeK3(kSlow), bfMHz: 400, nPoints: 4096 });
  const d3Fast = simulateDNMRExchange({ sites: sites3, exchangeMatrix: makeK3(kFast), bfMHz: 400, nPoints: 4096 });
  assert.equal(countLocalMaxima(d3Slow.ppm, d3Slow.intensity).length, 3, '3-site slow exchange resolves all 3 peaks');
  const d3FastPeaks = countLocalMaxima(d3Fast.ppm, d3Fast.intensity);
  assert.equal(d3FastPeaks.length, 1, '3-site fast exchange coalesces to 1 peak');
  const expected3Mean = 0.5 * 4.0 + 0.3 * 3.0 + 0.2 * 2.0; // 3.30 ppm
  assert.ok(Math.abs(d3FastPeaks[0].ppm - expected3Mean) < 0.01, `3-site fast shift ${d3FastPeaks[0].ppm} vs ${expected3Mean}`);

  // Check total integrated area conservation between slow and fast exchange (within 2.5% due to finite grid wings)
  const trapArea = (xArr, yArr) => {
    let a = 0;
    for (let i = 1; i < xArr.length; i++) a += 0.5 * (yArr[i] + yArr[i - 1]) * Math.abs(xArr[i] - xArr[i - 1]);
    return a;
  };
  const areaSlow = trapArea(d3Slow.ppm, d3Slow.intensity);
  const areaFast = trapArea(d3Fast.ppm, d3Fast.intensity);
  assert.ok(Math.abs(areaSlow - areaFast) / areaFast < 0.025, `area not conserved: slow=${areaSlow}, fast=${areaFast}`);
  // Theoretical exact area = 1 / (2 * bfMHz) = 0.00125
  assert.ok(Math.abs(areaSlow - 0.00125) / 0.00125 < 0.01);

  // Verify 3-site general complex solver matches closed-form 2-site solver when 3rd site has p=0 and no exchange
  const twoRef = simulateDNMRExchange({ ppmA: 3.0, ppmB: 2.8, pA: 0.7, pB: 0.3, T2: 0.2, bfMHz: 400, kEx: 95, nPoints: 512, ppmRange: [3.5, 2.3] });
  const k2AB = 2 * 0.3 * 95;
  const k2BA = 2 * 0.7 * 95;
  const threeDeg = simulateDNMRExchange({
    sites: [
      { ppm: 3.0, p: 0.7, T2: 0.2 },
      { ppm: 2.8, p: 0.3, T2: 0.2 },
      { ppm: 1.0, p: 0.0, T2: 0.2 },
    ],
    exchangeMatrix: [
      [-k2AB, k2BA, 0],
      [k2AB, -k2BA, 0],
      [0, 0, 0],
    ],
    bfMHz: 400,
    nPoints: 512,
    ppmRange: [3.5, 2.3],
  });
  let maxSolverDiff = 0;
  for (let i = 0; i < 512; i++) {
    const d = Math.abs(twoRef.intensity[i] - threeDeg.intensity[i]);
    if (d > maxSolverDiff) maxSolverDiff = d;
  }
  assert.ok(maxSolverDiff < 1e-12, `general N-site LU solver diverges from exact 2-site by ${maxSolverDiff}`);
});

// ---------- 8. Edge-case stress tests (empty, single-point, NaN/Inf, invalid params) ----------
test('Edge cases (empty arrays, single-point spectra, NaN/Inf, unphysical scalars) are handled safely', () => {
  // Empty arrays
  assert.equal(fft([], []).n, 0);
  assert.equal(ifft([], []).n, 0);
  assert.equal(removeDCOffset([], []).re.length, 0);
  assert.equal(removeGroupDelay([], [], 67.98).re.length, 0);
  assert.equal(apodizeFID([], [], { type: 'exponential' }).re.length, 0);
  assert.equal(zeroFillFID([], [], 2).re.length, 0);
  assert.equal(phaseCorrect([], [], 45, 10).re.length, 0);
  assert.equal(autoPhaseACME([], []).real.length, 0);
  assert.equal(baselineALS([]).corrected.length, 0);
  assert.equal(deconvolveGSD([], []).components.length, 0);
  assert.equal(processFID({ re: [], im: [] }).ppm.length, 0);

  // Single-point spectra
  const f1 = fft([3], [4]);
  assert.equal(f1.re[0], 3);
  assert.equal(f1.im[0], 4);
  const p1 = autoPhaseACME([0], [5]);
  assert.ok(Number.isFinite(p1.ph0Deg) && Math.abs(p1.real[0] - 5) < 1e-9);
  const b1 = baselineALS([42]);
  assert.equal(b1.corrected.length, 1);
  assert.ok(Number.isFinite(b1.corrected[0]));
  const g1 = deconvolveGSD([7.26], [1.0]);
  assert.equal(g1.components.length, 0);
  assert.ok(Number.isFinite(g1.rmsd));

  // NaN / Infinity sanitization (must never hang or emit NaN)
  const dirtyRe = [NaN, 1, Infinity, -Infinity, 0.5, 0.25, 0, 0];
  const dirtyIm = [0, -0.5, NaN, 0.1, Infinity, 0, 0, 0];
  const dirtyFFT = fft(dirtyRe, dirtyIm);
  assert.ok(dirtyFFT.re.every(Number.isFinite) && dirtyFFT.im.every(Number.isFinite));
  const dirtyALS = baselineALS([NaN, 1, 2, Infinity, 5, 2, 1, 0, -Infinity, 1]);
  assert.ok(dirtyALS.corrected.every(Number.isFinite) && dirtyALS.baseline.every(Number.isFinite));
  const dirtyACME = autoPhaseACME(dirtyRe, dirtyIm);
  assert.ok(Number.isFinite(dirtyACME.ph0Deg) && dirtyACME.real.every(Number.isFinite));
  const dirtyGSD = deconvolveGSD([10, 9, 8, 7, 6, 5], [0, NaN, 5, Infinity, 0, 0]);
  assert.ok(dirtyGSD.composite.every(Number.isFinite) && Number.isFinite(dirtyGSD.r2));

  // Unphysical scalar parameters throw clear RangeError
  assert.throws(() => eyringRate(0, 75), RangeError);
  assert.throws(() => eyringRate(-10, 75), RangeError);
  assert.throws(() => eyringRate(NaN, 75), RangeError);
  assert.throws(() => coalescenceMetrics(NaN, 75), RangeError);
  assert.throws(() => simulateDNMRExchange({ bfMHz: -400 }), RangeError);
  assert.throws(() => apodizeFID([1, 2], [0, 0], { type: 'bogusWindow' }), RangeError);

  // Wave 2 v3 schema aliases: fidData.sfo1MHz / fidData.params (apod, zf, alsLambda, alsP) & exchange sites[].pop/label
  const baseFid = synthesizeFIDFromPeaks([{ ppm: 7.26, nH: 1 }], { bfMHz: 500, swPpm: 10, o1p: 5, nPoints: 512 });
  const schemaFid = {
    re: baseFid.re,
    im: baseFid.im,
    swHz: baseFid.swHz,
    sfo1MHz: 500,
    o1p: 5,
    simulated: true,
    params: { apod: 'em', lbHz: 0.5, zf: 2, alsLambda: 1e5, alsP: 0.005 },
  };
  const schemaProc = processFID(schemaFid);
  assert.equal(schemaProc.ppm.length, 1024);
  assert.equal(schemaProc.provenance.simulated, true);
  assert.ok(schemaProc.provenance.processingSteps.some(s => s.startsWith('baselineALS')));

  const schemaDnmr = simulateDNMRExchange({
    sites: [
      { ppm: 3.0, pop: 0.6, label: 'cis-Me' },
      { ppm: 2.8, pop: 0.4, label: 'trans-Me' },
    ],
    kEx: 2000,
    bfMHz: 400,
    nPoints: 256,
  });
  assert.equal(schemaDnmr.sites[0].label, 'cis-Me');
  assert.ok(Math.abs(schemaDnmr.sites[0].p - 0.6) < 1e-12);

  // Regression tests for verifier #15 edge-case findings:
  // 1) Non-finite ppmRange falls back cleanly to auto-computed finite grid
  const nanRangeDnmr = simulateDNMRExchange({
    ppmA: 3.0,
    ppmB: 2.8,
    kEx: 50,
    bfMHz: 400,
    ppmRange: [NaN, 2.0],
    nPoints: 128,
  });
  assert.ok(nanRangeDnmr.ppm.every(Number.isFinite) && nanRangeDnmr.intensity.every(Number.isFinite));
  const infRangeDnmr = simulateDNMRExchange({
    ppmA: 3.0,
    ppmB: 2.8,
    kEx: 50,
    bfMHz: 400,
    ppmRange: [Infinity, -Infinity],
    nPoints: 128,
  });
  assert.ok(infRangeDnmr.ppm.every(Number.isFinite) && infRangeDnmr.intensity.every(Number.isFinite));

  // 2) Ultra-fast kEx >= kB*T/h with tempK supplied (inferred deltaG <= 0) must not throw in coalescenceMetrics
  const ultraFastDnmr = simulateDNMRExchange({
    ppmA: 3.0,
    ppmB: 2.8,
    kEx: 1e14,
    tempK: 300,
    bfMHz: 400,
    nPoints: 128,
  });
  assert.equal(ultraFastDnmr.coalescence.regime, 'fast');
  assert.equal(ultraFastDnmr.coalescence.T_c_K, null);
  assert.equal(ultraFastDnmr.coalescence.T_c_C, null);
  assert.ok(ultraFastDnmr.intensity.every(Number.isFinite));
});

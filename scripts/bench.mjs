#!/usr/bin/env node
// Zero-dependency repeatable performance benchmark suite for nmr-walkthrough (v3.0 Pro).
// Usage:
//   node scripts/bench.mjs [--browser] [--skip-test-browser] [--quick]
//                          [--save /tmp/baseline.json] [--compare /tmp/baseline.json]
import { existsSync, readFileSync, readdirSync, writeFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { performance } from 'node:perf_hooks';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { join } from 'node:path';
import { gzipSync } from 'node:zlib';

import {
  fft,
  synthesizeFIDFromPeaks,
  processFID,
  phaseCorrect,
  autoPhaseACME,
  baselineALS,
  evalPseudoVoigt,
  deconvolveGSD,
  simulateDNMRExchange,
} from '../lib/dsp.mjs';
import { simulateSpinSystemQM, compressTraceLTTB } from '../lib/algorithms.mjs';
import { predictAtomShifts, scoreCandidatesDP4Plus } from '../lib/predictor.mjs';
import { analyzeDOSY } from '../lib/stereo.mjs';
import { parseBruker1r, parseBrukerFID } from '../lib/binary-importers.mjs';
import { build, bundleBrowserModules } from '../lib/build.mjs';

const ROOT = fileURLToPath(new URL('../', import.meta.url));
const EXAMPLES_DIR = join(ROOT, 'examples');

// ---------- CLI Parsing ----------
const args = process.argv.slice(2);
const hasFlag = flag => args.includes(flag);
const getOpt = flag => {
  const idx = args.indexOf(flag);
  return idx >= 0 && idx + 1 < args.length ? args[idx + 1] : null;
};

const RUN_BROWSER = hasFlag('--browser');
const SKIP_TEST_BROWSER = hasFlag('--skip-test-browser');
const QUICK = hasFlag('--quick');
const SAVE_PATH = getOpt('--save') || getOpt('--json');
const COMPARE_PATH = getOpt('--compare');

// ---------- Load All 7 Examples ----------
const exampleFiles = readdirSync(EXAMPLES_DIR)
  .filter(f => f.endsWith('.json'))
  .sort();
const examples = Object.fromEntries(
  exampleFiles.map(f => [f.replace(/\.json$/, ''), JSON.parse(readFileSync(join(EXAMPLES_DIR, f), 'utf8'))])
);
const allExamplesList = Object.values(examples);
const vanillin = examples['vanillin'];
const fba = examples['4-fluorobenzoic-acid'];

// ---------- Benchmark Harness ----------
let sink = 0;

function stats(samples) {
  const sorted = samples.slice().sort((a, b) => a - b);
  const n = sorted.length;
  const mean = sorted.reduce((s, v) => s + v, 0) / n;
  const median = n & 1 ? sorted[n >> 1] : 0.5 * (sorted[(n >> 1) - 1] + sorted[n >> 1]);
  const p95 = sorted[Math.min(n - 1, Math.floor(n * 0.95))];
  return {
    median: +median.toFixed(4),
    mean: +mean.toFixed(4),
    min: +sorted[0].toFixed(4),
    p95: +p95.toFixed(4),
    runs: n,
  };
}

function measure(id, category, label, fn, { warmup = 5, runs = 15, batchSize = 1, unit = 'ms', meta = {} } = {}) {
  const w = QUICK ? Math.min(warmup, 2) : warmup;
  const r = QUICK ? Math.min(runs, 5) : runs;
  const b = QUICK ? Math.max(1, Math.ceil(batchSize / 2)) : batchSize;
  for (let i = 0; i < w; i++) {
    const out = fn(i);
    if (typeof out === 'number') sink += out;
  }
  const samples = [];
  for (let i = 0; i < r; i++) {
    const t0 = performance.now();
    for (let k = 0; k < b; k++) {
      const out = fn(i * b + k);
      if (typeof out === 'number') sink += out;
    }
    const dt = (performance.now() - t0) / b;
    samples.push(dt);
  }
  const st = stats(samples);
  return { id, category, label, unit, ...st, batchSize: b, meta };
}

function recordScalar(id, category, label, value, unit, meta = {}) {
  const v = +Number(value).toFixed(4);
  return { id, category, label, unit, median: v, mean: v, min: v, p95: v, runs: 1, batchSize: 1, meta };
}

const results = [];
const pushResult = r => results.push(r);

// ============================================================================
// 0. TRUE COLD MEASUREMENTS (MUST RUN FIRST BEFORE WARMUP!)
// ============================================================================

// Cold build(vanillin): bundleCache is empty on first call in this process
{
  const t0 = performance.now();
  const coldBuilt = build(vanillin, { format: 'standalone', strict: true });
  const dt = performance.now() - t0;
  sink += coldBuilt.html.length;
  pushResult(
    recordScalar('build.cold_vanillin', 'Build', 'build(vanillin) cold (empty cache)', dt, 'ms', {
      bytes: Buffer.byteLength(coldBuilt.html, 'utf8'),
    })
  );
}

// Cold predictAtomShifts across all 7 examples (first invocation before JIT warmup)
{
  const t0 = performance.now();
  let totalAtoms = 0;
  for (const ex of allExamplesList) {
    const pred = predictAtomShifts(ex.molecule);
    totalAtoms += pred.c13.length + pred.h1.length;
  }
  const dt = performance.now() - t0;
  sink += totalAtoms;
  pushResult(
    recordScalar('chem.predictAtomShifts_all7_cold', 'Chem', 'predictAtomShifts (all 7 examples, cold)', dt, 'ms', {
      examples: allExamplesList.length,
      predictedSignals: totalAtoms,
    })
  );
}

// ============================================================================
// 1. DSP BENCHMARKS (lib/dsp.mjs)
// ============================================================================
{
  // 1a. fft(4096)
  const N4096 = 4096;
  const re4096 = new Float64Array(N4096);
  const im4096 = new Float64Array(N4096);
  for (let i = 0; i < N4096; i++) {
    const t = i / N4096;
    const env = Math.exp(-3.5 * t);
    re4096[i] = env * (Math.cos(2 * Math.PI * 137 * t) + 0.5 * Math.cos(2 * Math.PI * 613 * t));
    im4096[i] = env * (Math.sin(2 * Math.PI * 137 * t) + 0.5 * Math.sin(2 * Math.PI * 613 * t));
  }
  pushResult(
    measure(
      'dsp.fft_4096',
      'DSP',
      'fft(4096)',
      () => {
        const res = fft(re4096, im4096);
        return res.re[0];
      },
      { warmup: 10, runs: 25, batchSize: 10 }
    )
  );

  // 1b. synthesizeFIDFromPeaks (vanillin 1H, N=2048)
  const van1H = vanillin.spectra.find(s => s.nucleus === '1H');
  const fidOpts = { bfMHz: van1H.mhz || 500, swPpm: 12, o1p: 5.5, nPoints: 2048, grpdly: 67.9842 };
  let vanFid2048 = null;
  pushResult(
    measure(
      'dsp.synthesizeFID_vanillin_2048',
      'DSP',
      'synthesizeFIDFromPeaks (vanillin 1H, N=2048)',
      () => {
        vanFid2048 = synthesizeFIDFromPeaks(van1H.peaks, fidOpts);
        return vanFid2048.re[0];
      },
      { warmup: 5, runs: 15, batchSize: 2 }
    )
  );

  // 1c. processFID (EM + GRPDLY + ZF2x + FFT + phase)
  const procParams = {
    removeDC: true,
    removeGroupDelay: true,
    apodization: { type: 'exponential', lbHz: 0.6 },
    zeroFill: 2,
    ph0Deg: 18,
    ph1Deg: -12,
    autoPhase: false,
  };
  let vanSpec4096 = null;
  pushResult(
    measure(
      'dsp.processFID_vanillin_2048',
      'DSP',
      'processFID (EM+GRPDLY+ZF2x+FFT+phase, 2048->4096)',
      () => {
        vanSpec4096 = processFID(vanFid2048, procParams);
        return vanSpec4096.real[100];
      },
      { warmup: 5, runs: 20, batchSize: 4 }
    )
  );

  // 1d. phaseCorrect(4096) standalone
  pushResult(
    measure(
      'dsp.phaseCorrect_4096',
      'DSP',
      'phaseCorrect(4096) standalone',
      k => {
        const res = phaseCorrect(vanSpec4096.real, vanSpec4096.imag, 65 + (k % 5), -35, 0.5);
        return res.re[0];
      },
      { warmup: 15, runs: 25, batchSize: 40 }
    )
  );

  // 1e. autoPhaseACME (twisted +65°/-35°, exact N=2048 spectrum spanning sweep width)
  const acmePeaks = [
    { ppm: 9.83, mult: 's', nH: 1, lwHz: 1.5 },
    { ppm: 7.43, mult: 'd', J: [8.2], nH: 1, lwHz: 1.5 },
    { ppm: 6.29, mult: 's', nH: 1, lwHz: 2.5 },
    { ppm: 3.97, mult: 's', nH: 3, lwHz: 1.5 },
    { ppm: 1.45, mult: 't', J: [7.0], nH: 3, lwHz: 1.5 },
  ];
  const fid1024 = synthesizeFIDFromPeaks(acmePeaks, {
    bfMHz: 400,
    swPpm: 12,
    o1p: 5.5,
    nPoints: 1024,
    grpdly: 0,
  });
  const clean2048 = processFID(fid1024, { zeroFill: 2, lbHz: 0.5, removeDC: false, removeGroupDelay: false });
  const twisted2048 = phaseCorrect(clean2048.real, clean2048.imag, 65, -35, 0.5);
  let lastAcme = null;
  pushResult(
    measure(
      'dsp.autoPhaseACME_2048',
      'DSP',
      'autoPhaseACME (+65°/-35°, N=2048)',
      () => {
        lastAcme = autoPhaseACME(twisted2048.re, twisted2048.im, { pivotFrac: 0.5 });
        return lastAcme.ph0Deg;
      },
      {
        warmup: 2,
        runs: 7,
        batchSize: 1,
        meta: { n: twisted2048.re.length },
      }
    )
  );
  results[results.length - 1].meta.ph0Deg = +lastAcme.ph0Deg.toFixed(2);
  results[results.length - 1].meta.ph1Deg = +lastAcme.ph1Deg.toFixed(2);

  // 1f. baselineALS (N=4096 & N=16384)
  function makeCurvedSpectrum(N) {
    const y = new Float64Array(N);
    const peaks = [
      { c: 9.83, h: 12.0, w: 0.015 },
      { c: 7.43, h: 10.0, w: 0.02 },
      { c: 7.05, h: 9.5, w: 0.018 },
      { c: 3.97, h: 25.0, w: 0.014 },
    ];
    for (let i = 0; i < N; i++) {
      const u = i / (N - 1);
      const ppm = 11 - 11 * u;
      let val = 1.6 + 2.2 * (u - 0.5) * (u - 0.5) - 0.6 * u + 0.8 * Math.sin(2 * Math.PI * 1.5 * u);
      for (const p of peaks) val += evalPseudoVoigt(ppm, p.c, p.h, p.w, 0);
      y[i] = val;
    }
    return y;
  }
  const alsY4096 = makeCurvedSpectrum(4096);
  const alsY16384 = makeCurvedSpectrum(16384);

  pushResult(
    measure(
      'dsp.baselineALS_4096',
      'DSP',
      'baselineALS(N=4096)',
      () => {
        const res = baselineALS(alsY4096, { lambda: 1e5, p: 0.004, maxIter: 15 });
        return res.corrected[0];
      },
      { warmup: 3, runs: 11, batchSize: 1 }
    )
  );

  pushResult(
    measure(
      'dsp.baselineALS_16384',
      'DSP',
      'baselineALS(N=16384)',
      () => {
        const res = baselineALS(alsY16384, { lambda: 1e5, p: 0.004, maxIter: 15 });
        return res.corrected[0];
      },
      { warmup: 2, runs: 7, batchSize: 1 }
    )
  );

  // 1g. deconvolveGSD (0.9-FWHM doublet & vanillin aromatic region)
  const Ngsd = 600;
  const doubletPpm = new Float64Array(Ngsd);
  const doubletY = new Float64Array(Ngsd);
  for (let i = 0; i < Ngsd; i++) {
    const x = 7.75 - ((7.75 - 7.05) * i) / (Ngsd - 1);
    doubletPpm[i] = x;
    doubletY[i] =
      evalPseudoVoigt(x, 7.418, 1.0, 0.04, 0.2) +
      evalPseudoVoigt(x, 7.382, 0.72, 0.04, 0.2);
  }
  let gsdD = null;
  pushResult(
    measure(
      'dsp.deconvolveGSD_doublet_09fwhm',
      'DSP',
      'deconvolveGSD (0.9-FWHM doublet, N=600)',
      () => {
        gsdD = deconvolveGSD(doubletPpm, doubletY, { bfMHz: 500 });
        return gsdD.r2;
      },
      { warmup: 2, runs: 9, batchSize: 1 }
    )
  );
  results[results.length - 1].meta = { components: gsdD.components.length, r2: +gsdD.r2.toFixed(5) };

  // Vanillin aromatic region (7.65 - 6.85 ppm) synthesized from vanillin 1H peaks
  const aromPpm = new Float64Array(Ngsd);
  const aromY = new Float64Array(Ngsd);
  const aromLines = [
    // H-6 (dd, 7.43, J=8.5, 1.8 Hz -> 0.017, 0.0036 ppm at 500 MHz)
    [7.43 + 0.0103, 0.25],
    [7.43 + 0.0067, 0.25],
    [7.43 - 0.0067, 0.25],
    [7.43 - 0.0103, 0.25],
    // H-2 (d, 7.43, J=1.8 Hz -> slightly offset at 7.428)
    [7.428 + 0.0018, 0.5],
    [7.428 - 0.0018, 0.5],
    // Residual CHCl3 (7.27, s)
    [7.27, 0.35],
    // H-5 (d, 7.05, J=8.5 Hz)
    [7.05 + 0.0085, 0.5],
    [7.05 - 0.0085, 0.5],
  ];
  for (let i = 0; i < Ngsd; i++) {
    const x = 7.65 - ((7.65 - 6.85) * i) / (Ngsd - 1);
    aromPpm[i] = x;
    let s = 0;
    for (const [c, h] of aromLines) s += evalPseudoVoigt(x, c, h, 0.008, 0.15);
    aromY[i] = s;
  }
  let gsdVan = null;
  pushResult(
    measure(
      'dsp.deconvolveGSD_vanillin_arom',
      'DSP',
      'deconvolveGSD (vanillin aromatic region, N=600)',
      () => {
        gsdVan = deconvolveGSD(aromPpm, aromY, { bfMHz: 500 });
        return gsdVan.r2;
      },
      { warmup: 2, runs: 7, batchSize: 1 }
    )
  );
  results[results.length - 1].meta = { components: gsdVan.components.length, r2: +gsdVan.r2.toFixed(5) };

  // 1h. simulateDNMRExchange (2-site & 3-site)
  pushResult(
    measure(
      'dsp.simulateDNMR_2site',
      'DSP',
      'simulateDNMRExchange (2-site, N=1024)',
      k => {
        const res = simulateDNMRExchange({
          ppmA: 2.9625,
          ppmB: 2.8,
          pA: 0.5,
          pB: 0.5,
          T2: 0.3,
          bfMHz: 400,
          tempK: 330 + (k % 30),
          deltaG_kJmol: 87.5,
          nPoints: 1024,
        });
        return res.intensity[512];
      },
      { warmup: 10, runs: 25, batchSize: 20 }
    )
  );

  const sites3 = [
    { ppm: 4.0, p: 0.5, T2: 0.25 },
    { ppm: 3.0, p: 0.3, T2: 0.25 },
    { ppm: 2.0, p: 0.2, T2: 0.25 },
  ];
  const rate3 = 180;
  const K3 = [
    [-0.5 * rate3, 0.5 * rate3, 0.5 * rate3],
    [0.3 * rate3, -0.7 * rate3, 0.3 * rate3],
    [0.2 * rate3, 0.2 * rate3, -0.8 * rate3],
  ];
  pushResult(
    measure(
      'dsp.simulateDNMR_3site',
      'DSP',
      'simulateDNMRExchange (3-site, N=2048)',
      () => {
        const res = simulateDNMRExchange({ sites: sites3, exchangeMatrix: K3, bfMHz: 400, nPoints: 2048 });
        return res.intensity[1024];
      },
      { warmup: 5, runs: 15, batchSize: 5 }
    )
  );
}

// ============================================================================
// 2. ALGORITHMS BENCHMARKS (lib/algorithms.mjs)
// ============================================================================
{
  // 2a. simulateSpinSystemQM (4-spin & 6-spin)
  const spins4 = [7.43, 7.41, 7.05, 7.02];
  const j4 = [
    [0, 1, 2.2],
    [0, 2, 8.4],
    [0, 3, 0.4],
    [1, 3, 8.4],
    [2, 3, 2.1],
  ];
  pushResult(
    measure(
      'algo.simulateSpinSystemQM_4spin',
      'Algo',
      'simulateSpinSystemQM (4-spin)',
      () => {
        const res = simulateSpinSystemQM(spins4, j4, 400);
        return res.lines.length;
      },
      { warmup: 5, runs: 20, batchSize: 10 }
    )
  );

  const spins6 = [7.52, 7.44, 7.31, 7.18, 7.05, 6.94];
  const j6 = [
    [0, 1, 8.1],
    [1, 2, 7.4],
    [2, 3, 7.8],
    [3, 4, 8.2],
    [4, 5, 7.1],
    [0, 2, 1.8],
    [1, 3, 1.5],
    [2, 4, 2.0],
  ];
  pushResult(
    measure(
      'algo.simulateSpinSystemQM_6spin',
      'Algo',
      'simulateSpinSystemQM (6-spin)',
      () => {
        const res = simulateSpinSystemQM(spins6, j6, 400);
        return res.lines.length;
      },
      { warmup: 3, runs: 11, batchSize: 1 }
    )
  );

  // 2b. compressTraceLTTB (16384 -> 1000)
  const N16k = 16384;
  const xs16k = new Float64Array(N16k);
  const ys16k = new Float64Array(N16k);
  for (let i = 0; i < N16k; i++) {
    const x = 12 - (12 * i) / (N16k - 1);
    xs16k[i] = x;
    ys16k[i] =
      evalPseudoVoigt(x, 9.83, 1.0, 0.008, 0) +
      evalPseudoVoigt(x, 7.43, 1.2, 0.012, 0) +
      evalPseudoVoigt(x, 3.97, 3.0, 0.007, 0);
  }
  pushResult(
    measure(
      'algo.compressTraceLTTB_16384_to_1000',
      'Algo',
      'compressTraceLTTB (16384 -> 1000)',
      () => {
        const res = compressTraceLTTB(xs16k, ys16k, 1000);
        return res.q16.length;
      },
      { warmup: 5, runs: 15, batchSize: 3 }
    )
  );
}

// ============================================================================
// 3. CHEMISTRY / PREDICTION / BINARY IMPORTERS
// ============================================================================
{
  // 3a. predictAtomShifts across all 7 examples (warm repeated)
  pushResult(
    measure(
      'chem.predictAtomShifts_all7_warm',
      'Chem',
      'predictAtomShifts (all 7 examples, warm)',
      () => {
        let count = 0;
        for (const ex of allExamplesList) {
          const pred = predictAtomShifts(ex.molecule);
          count += pred.c13.length;
        }
        return count;
      },
      { warmup: 5, runs: 20, batchSize: 3 }
    )
  );

  // 3b. scoreCandidatesDP4Plus (vanillin 3 candidates)
  const vanObs = {
    c13: [191.0, 151.7, 147.2, 129.9, 127.6, 114.4, 108.7, 56.1],
    h1: [9.83, 7.43, 7.43, 7.05, 3.97],
  };
  pushResult(
    measure(
      'chem.dp4Plus_vanillin_3cand',
      'Chem',
      'scoreCandidatesDP4Plus (vanillin 3 cands)',
      () => {
        const res = scoreCandidatesDP4Plus(vanillin.candidates, vanObs);
        return res.winner.DP4plus_prob;
      },
      { warmup: 5, runs: 15, batchSize: 3 }
    )
  );

  // 3c. scoreCandidatesDP4Plus (4-fluorobenzoic-acid 3 candidates)
  const fbaObs = {
    c13: [166.9, 165.4, 132.7, 132.7, 127.9, 116.2, 116.2],
    h1: [8.0, 8.0, 7.32, 7.32],
  };
  pushResult(
    measure(
      'chem.dp4Plus_4fba_3cand',
      'Chem',
      'scoreCandidatesDP4Plus (4-FBA 3 cands)',
      () => {
        const res = scoreCandidatesDP4Plus(fba.candidates, fbaObs);
        return res.winner.DP4plus_prob;
      },
      { warmup: 5, runs: 15, batchSize: 3 }
    )
  );

  // 3d. analyzeDOSY (realistic 3-component 24-peak mixture)
  const dosyPeaks = [
    // Component 1 (small, logD ~ -8.85)
    { id: 'p1', ppm: 9.83, logD: -8.84 },
    { id: 'p2', ppm: 7.43, logD: -8.86 },
    { id: 'p3', ppm: 7.05, logD: -8.85 },
    { id: 'p4', ppm: 6.29, logD: -8.83 },
    { id: 'p5', ppm: 3.97, logD: -8.86 },
    { id: 'p6', ppm: 2.34, logD: -8.85 },
    { id: 'p7', ppm: 1.48, logD: -8.84 },
    { id: 'p8', ppm: 0.91, logD: -8.85 },
    // Component 2 (medium, logD ~ -9.20)
    { id: 'p9', ppm: 7.82, logD: -9.19 },
    { id: 'p10', ppm: 7.12, logD: -9.21 },
    { id: 'p11', ppm: 5.41, logD: -9.20 },
    { id: 'p12', ppm: 4.18, logD: -9.18 },
    { id: 'p13', ppm: 3.45, logD: -9.22 },
    { id: 'p14', ppm: 2.75, logD: -9.20 },
    { id: 'p15', ppm: 1.92, logD: -9.21 },
    { id: 'p16', ppm: 1.24, logD: -9.19 },
    // Component 3 (oligomer, logD ~ -9.65)
    { id: 'p17', ppm: 6.85, logD: -9.64 },
    { id: 'p18', ppm: 5.15, logD: -9.66 },
    { id: 'p19', ppm: 4.42, logD: -9.65 },
    { id: 'p20', ppm: 3.62, logD: -9.63 },
    { id: 'p21', ppm: 3.12, logD: -9.67 },
    { id: 'p22', ppm: 2.15, logD: -9.65 },
    { id: 'p23', ppm: 1.56, logD: -9.64 },
    { id: 'p24', ppm: 0.88, logD: -9.66 },
  ];
  pushResult(
    measure(
      'chem.analyzeDOSY_24peaks',
      'Chem',
      'analyzeDOSY (3-comp, 24 peaks)',
      () => {
        const res = analyzeDOSY(dosyPeaks, { solvent: 'CDCl3', tempK: 298.15 });
        return res.resolvedCount;
      },
      { warmup: 10, runs: 25, batchSize: 50 }
    )
  );

  // 3e. parseBruker1r (65536 pts)
  const N1r = 65536;
  const buf1r = new ArrayBuffer(N1r * 4);
  const view1r = new DataView(buf1r);
  for (let i = 0; i < N1r; i++) {
    view1r.setInt32(i * 4, Math.round(Math.sin(i * 0.01) * 50000), true);
  }
  const procs65k = `##TITLE= Parameter file, TopSpin 4.1.4\n##$BYTORDP= 0\n##$DTYPP= 0\n##$NC_proc= -4\n##$OFFSET= 12.0\n##$SF= 500.13\n##$SI= ${N1r}\n##$SW_p= 7000.0\n##END=\n`;
  const acqus32k = `##TITLE= Parameter file, TopSpin 4.1.4\n##$BF1= 500.13\n##$BYTORDA= 0\n##$DTYPA= 0\n##$GRPDLY= 67.9842\n##$NUC1= <1H>\n##$O1= 3088.5\n##$SFO1= 500.1330885\n##$SOLVENT= <CDCl3>\n##$SW= 20.0\n##$SW_h= 10002.6\n##$TD= 65536\n##END=\n`;

  pushResult(
    measure(
      'io.parseBruker1r_65536',
      'IO',
      'parseBruker1r (65536 int32 pts)',
      () => {
        const res = parseBruker1r(buf1r, procs65k, acqus32k);
        return res.intensity[0];
      },
      { warmup: 5, runs: 15, batchSize: 5 }
    )
  );

  // 3f. parseBrukerFID (32768 complex pts = 65536 int32 samples)
  const Nfid = 32768;
  const bufFid = new ArrayBuffer(Nfid * 2 * 4);
  const viewFid = new DataView(bufFid);
  for (let i = 0; i < Nfid; i++) {
    viewFid.setInt32(i * 8, Math.round(Math.cos(i * 0.05) * 40000), true);
    viewFid.setInt32(i * 8 + 4, Math.round(Math.sin(i * 0.05) * 40000), true);
  }
  pushResult(
    measure(
      'io.parseBrukerFID_32768',
      'IO',
      'parseBrukerFID (32768 complex pts)',
      () => {
        const res = parseBrukerFID(bufFid, acqus32k);
        return res.re[0];
      },
      { warmup: 5, runs: 15, batchSize: 5 }
    )
  );
}

// ============================================================================
// 4. BUILD & BUNDLE BENCHMARKS (lib/build.mjs)
// ============================================================================
let builtVanDefault = null;
let builtVanLite = null;
let builtFbaDefault = null;
let builtFbaLite = null;
{
  // Warm build() across all 7 examples
  pushResult(
    measure(
      'build.warm_all7',
      'Build',
      'build() warm (all 7 examples)',
      () => {
        let len = 0;
        for (const ex of allExamplesList) {
          const out = build(ex, { format: 'standalone', strict: true });
          len += out.html.length;
        }
        return len;
      },
      { warmup: 3, runs: 15, batchSize: 1 }
    )
  );

  builtVanDefault = build(vanillin, { format: 'standalone', strict: true, lite: false });
  builtVanLite = build(vanillin, { format: 'standalone', strict: true, lite: true });
  builtFbaDefault = build(fba, { format: 'standalone', strict: true, lite: false });
  builtFbaLite = build(fba, { format: 'standalone', strict: true, lite: true });

  const sizes = [
    ['size.vanillin_default_bytes', 'vanillin.html (default)', builtVanDefault.html],
    ['size.vanillin_lite_bytes', 'vanillin.html (lite:true)', builtVanLite.html],
    ['size.4fba_default_bytes', '4-FBA.html (default)', builtFbaDefault.html],
    ['size.4fba_lite_bytes', '4-FBA.html (lite:true)', builtFbaLite.html],
  ];
  for (const [id, label, html] of sizes) {
    const rawBytes = Buffer.byteLength(html, 'utf8');
    const gzBytes = gzipSync(Buffer.from(html, 'utf8')).byteLength;
    pushResult(
      recordScalar(id, 'Size', label, rawBytes, 'B', {
        kb: +(rawBytes / 1024).toFixed(2),
        gzipBytes: gzBytes,
        gzipKb: +(gzBytes / 1024).toFixed(2),
      })
    );
  }

  // Extract inline executable <script> blocks (excluding application/json payload)
  const scripts = [...builtVanDefault.html.matchAll(/<script(?![^>]*application\/json)[^>]*>([\s\S]*?)<\/script>/g)].map(
    m => m[1]
  );
  const inlineScript = scripts.join('\n;\n');
  const inlineScriptBytes = Buffer.byteLength(inlineScript, 'utf8');

  // Measure new Function(inlineScript) parse+compile time (unique trailing comment defeats V8 source-string cache)
  pushResult(
    measure(
      'build.inlineScript_parse',
      'Build',
      'new Function(inlineScript) parse+compile',
      k => {
        const fn = new Function(inlineScript + '\n//#bench=' + k);
        return typeof fn === 'function' ? 1 : 0;
      },
      { warmup: 3, runs: 15, batchSize: 1, meta: { scriptBytes: inlineScriptBytes } }
    )
  );

  // Also measure bundled engines parse+init execution time via bundleBrowserModules() if available
  if (typeof bundleBrowserModules === 'function') {
    const enginesSrc = bundleBrowserModules();
    const enginesBytes = Buffer.byteLength(enginesSrc, 'utf8');
    pushResult(
      measure(
        'build.engines_parse_init',
        'Build',
        'NMR_LAB engines parse + factory init',
        k => {
          const lab = new Function(enginesSrc + '\nreturn NMR_LAB;//' + k)();
          return Object.keys(lab.dsp || {}).length;
        },
        { warmup: 3, runs: 15, batchSize: 1, meta: { enginesBytes } }
      )
    );
  }
}

// ============================================================================
// 5. BROWSER RUNTIME BENCHMARKS (--browser)
// ============================================================================
if (RUN_BROWSER) {
  const defaultPlaywright = '/opt/homebrew/lib/node_modules/playwright';
  const defaultChrome =
    '/Users/baobei/Library/Caches/ms-playwright/chromium_headless_shell-1255/chrome-headless-shell-mac-arm64/chrome-headless-shell';
  const pwModule = process.env.PLAYWRIGHT_CORE || (existsSync(defaultPlaywright) ? defaultPlaywright : 'playwright-core');
  const chromePath = process.env.CHROME_PATH || (existsSync(defaultChrome) ? defaultChrome : undefined);

  const req = createRequire(import.meta.url);
  const { chromium } = req(pwModule);
  const browser = await chromium.launch({ executablePath: chromePath });

  try {
    const page = await browser.newPage({ offline: true, reducedMotion: 'reduce', viewport: { width: 1440, height: 900 } });
    page.setDefaultTimeout(15000);

    // 5a. vanillin.html DOMContentLoaded / boot time
    const bootRuns = QUICK ? 3 : 5;
    const bootSamples = [];
    for (let i = 0; i < bootRuns; i++) {
      await page.setContent('<!doctype html><html><body></body></html>');
      const t0 = performance.now();
      await page.setContent(builtVanDefault.html, { waitUntil: 'domcontentloaded' });
      await page.waitForSelector('#stepcard h2');
      await page.waitForSelector('#dots button');
      const dt = performance.now() - t0;
      bootSamples.push(dt);
    }
    const bootStats = stats(bootSamples);
    pushResult({
      id: 'browser.vanillin_boot_ms',
      category: 'Browser',
      label: 'vanillin.html DOMContentLoaded + boot',
      unit: 'ms',
      ...bootStats,
      batchSize: 1,
      meta: { coldFirstMs: +bootSamples[0].toFixed(2) },
    });

    // Advance to the final step so all atoms & peaks are active/linked on vanillin.html
    await page.evaluate(() => {
      const dots = [...document.querySelectorAll('#dots button')];
      if (dots.length) dots[dots.length - 1].click();
      // Reveal any question if final step has one
      if (document.querySelector('#stepcard .question')) document.querySelector('#next')?.click();
      // Peek 1H spectrum so all peaks are clickable/hoverable
      document.querySelector('[data-sp="h1"]')?.click();
    });

    // 5b. 50x Molecule <-> Spectrum hover sync cycle time
    const hoverTrials = QUICK ? 3 : 5;
    const hoverSamples = [];
    let hoverMeta = {};
    for (let t = 0; t < hoverTrials; t++) {
      const res = await page.evaluate(() => {
        const atoms = [...document.querySelectorAll('#mol [data-atom-id]')];
        const peaks = [...document.querySelectorAll('#stage [data-peak-id]')];
        if (!atoms.length || !peaks.length) throw new Error('Missing hover targets');
        // Warmup 3 cycles
        for (let w = 0; w < 3; w++) {
          atoms[w % atoms.length].dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
          peaks[w % peaks.length].dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
        }
        const t0 = performance.now();
        let activeCount = 0;
        for (let k = 0; k < 50; k++) {
          const a = atoms[k % atoms.length];
          const p = peaks[k % peaks.length];
          a.dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
          activeCount += document.querySelectorAll('.link-hl').length;
          p.dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
          activeCount += document.querySelectorAll('.link-hl').length;
        }
        document.querySelector('#mol').dispatchEvent(new PointerEvent('pointerleave', { bubbles: false }));
        document.querySelector('#stage').dispatchEvent(new PointerEvent('pointerleave', { bubbles: false }));
        const dt = performance.now() - t0;
        return { dt, atoms: atoms.length, peaks: peaks.length, activeCount };
      });
      hoverSamples.push(res.dt);
      hoverMeta = { atoms: res.atoms, peaks: res.peaks, perCycleMs: +(res.dt / 50).toFixed(4) };
    }
    const hoverStats = stats(hoverSamples);
    hoverMeta.perCycleMs = +(hoverStats.median / 50).toFixed(4);
    pushResult({
      id: 'browser.hover_sync_50x_ms',
      category: 'Browser',
      label: '50x Molecule<->Spectrum hover sync',
      unit: 'ms',
      ...hoverStats,
      batchSize: 1,
      meta: hoverMeta,
    });

    // 5c. 30x 2D F1/F2 slice pointermove frames (on vanillin HMBC)
    await page.evaluate(() => {
      document.querySelector('[data-sp="hmbc"]')?.click();
    });
    await page.waitForSelector('#stage #slice2d', { state: 'attached' });
    const sliceTrials = QUICK ? 3 : 5;
    const sliceSamples = [];
    let sliceMeta = {};
    for (let t = 0; t < sliceTrials; t++) {
      const res = await page.evaluate(() => {
        const svg = document.querySelector('#stage svg');
        const rect = svg.getBoundingClientRect();
        const origRAF = window.requestAnimationFrame;
        const origCAF = window.cancelAnimationFrame;
        let rafSeq = 1;
        const rafMap = new Map();
        window.requestAnimationFrame = cb => {
          const id = rafSeq++;
          rafMap.set(id, cb);
          return id;
        };
        window.cancelAnimationFrame = id => rafMap.delete(id);
        const flushRAF = () => {
          while (rafMap.size) {
            const cbs = [...rafMap.values()];
            rafMap.clear();
            const now = performance.now();
            for (const cb of cbs) cb(now);
          }
        };
        try {
          // Warmup 2 frames
          for (let w = 0; w < 2; w++) {
            svg.dispatchEvent(
              new PointerEvent('pointermove', {
                bubbles: true,
                clientX: rect.left + rect.width * (0.25 + w * 0.1),
                clientY: rect.top + rect.height * (0.25 + w * 0.1),
              })
            );
            flushRAF();
          }
          const t0 = performance.now();
          let pathLen = 0;
          for (let k = 0; k < 30; k++) {
            const fx = 0.18 + ((k % 10) / 10) * 0.68;
            const fy = 0.2 + (Math.floor(k / 10) / 3) * 0.55 + (k % 3) * 0.04;
            svg.dispatchEvent(
              new PointerEvent('pointermove', {
                bubbles: true,
                clientX: rect.left + rect.width * fx,
                clientY: rect.top + rect.height * fy,
              })
            );
            flushRAF();
            pathLen += document.querySelector('#slice2d')?.childElementCount || 0;
          }
          const dt = performance.now() - t0;
          return { dt, pathLen };
        } finally {
          window.requestAnimationFrame = origRAF;
          window.cancelAnimationFrame = origCAF;
        }
      });
      sliceSamples.push(res.dt);
      sliceMeta = { totalChildEls: res.pathLen };
    }
    const sliceStats = stats(sliceSamples);
    sliceMeta.perFrameMs = +(sliceStats.median / 30).toFixed(4);
    pushResult({
      id: 'browser.slice2d_30x_ms',
      category: 'Browser',
      label: '30x 2D F1/F2 slice pointermove',
      unit: 'ms',
      ...sliceStats,
      batchSize: 1,
      meta: sliceMeta,
    });

    // 5d. 20x Lab Tab 1 PH0 slider drags (live TopSpin phasing frame time!)
    await page.click('#lab-btn');
    await page.waitForSelector('[data-fid-ctrl="ph0Deg"]');
    const ph0Trials = QUICK ? 3 : 5;
    const ph0Samples = [];
    let ph0Meta = {};
    for (let t = 0; t < ph0Trials; t++) {
      const res = await page.evaluate(() => {
        const slider = document.querySelector('[data-fid-ctrl="ph0Deg"]');
        if (!slider) throw new Error('Missing PH0 slider');
        const origRAF = window.requestAnimationFrame;
        const origCAF = window.cancelAnimationFrame;
        let rafSeq = 1;
        const rafMap = new Map();
        window.requestAnimationFrame = cb => {
          const id = rafSeq++;
          rafMap.set(id, cb);
          return id;
        };
        window.cancelAnimationFrame = id => rafMap.delete(id);
        const flushRAF = () => {
          let ran = false;
          while (rafMap.size) {
            ran = true;
            const cbs = [...rafMap.values()];
            rafMap.clear();
            const now = performance.now();
            for (const cb of cbs) cb(now);
          }
          return ran;
        };
        const getSig = () => {
          const paths = [...document.querySelectorAll('[data-lab-live="fid-out"] svg path, .lab-svg path')];
          return paths.map(p => p.getAttribute('d') || '').join('|');
        };
        try {
          // Warmup 2 drags
          for (let w = 0; w < 2; w++) {
            slider.value = String(-30 + w * 10);
            slider.dispatchEvent(new Event('input', { bubbles: true }));
            flushRAF();
          }
          let changedCount = 0;
          let usedRaf = false;
          const t0 = performance.now();
          for (let k = 0; k < 20; k++) {
            const before = getSig();
            slider.value = String(-90 + k * 9);
            slider.dispatchEvent(new Event('input', { bubbles: true }));
            if (flushRAF()) usedRaf = true;
            const after = getSig();
            if (after !== before) changedCount++;
          }
          const dt = performance.now() - t0;
          return { dt, changedCount, usedRaf };
        } finally {
          window.requestAnimationFrame = origRAF;
          window.cancelAnimationFrame = origCAF;
        }
      });
      ph0Samples.push(res.dt);
      ph0Meta = { updatedFrames: res.changedCount, usedRaf: res.usedRaf };
    }
    const ph0Stats = stats(ph0Samples);
    ph0Meta.perFrameMs = +(ph0Stats.median / 20).toFixed(4);
    pushResult({
      id: 'browser.lab_fid_ph0_20x_ms',
      category: 'Browser',
      label: '20x Lab Tab 1 PH0 slider drags',
      unit: 'ms',
      ...ph0Stats,
      batchSize: 1,
      meta: ph0Meta,
    });

    // 5e. 20x Lab Tab 3 DNMR T slider drags (350..445 K across coalescence zone!)
    await page.click('[data-lab-tab="dnmr"]');
    await page.waitForSelector('[data-dnmr-ctrl="tempK"]');
    const dnmrTrials = QUICK ? 3 : 5;
    const dnmrSamples = [];
    let dnmrMeta = {};
    for (let t = 0; t < dnmrTrials; t++) {
      const res = await page.evaluate(() => {
        const slider = document.querySelector('[data-dnmr-ctrl="tempK"]');
        if (!slider) throw new Error('Missing DNMR tempK slider');
        const origRAF = window.requestAnimationFrame;
        const origCAF = window.cancelAnimationFrame;
        let rafSeq = 1;
        const rafMap = new Map();
        window.requestAnimationFrame = cb => {
          const id = rafSeq++;
          rafMap.set(id, cb);
          return id;
        };
        window.cancelAnimationFrame = id => rafMap.delete(id);
        const flushRAF = () => {
          let ran = false;
          while (rafMap.size) {
            ran = true;
            const cbs = [...rafMap.values()];
            rafMap.clear();
            const now = performance.now();
            for (const cb of cbs) cb(now);
          }
          return ran;
        };
        const getSig = () => {
          const out = document.querySelector('[data-lab-live="dnmr-out"]');
          const paths = [...document.querySelectorAll('[data-lab-live="dnmr-out"] svg path, .lab-svg path')];
          return paths.map(p => p.getAttribute('d') || '').join('|') + '::' + (out?.textContent || '');
        };
        try {
          // Warmup 2 drags
          for (let w = 0; w < 2; w++) {
            slider.value = String(360 + w * 10);
            slider.dispatchEvent(new Event('input', { bubbles: true }));
            flushRAF();
          }
          let changedCount = 0;
          let usedRaf = false;
          const t0 = performance.now();
          for (let k = 0; k < 20; k++) {
            const before = getSig();
            slider.value = String(350 + k * 5);
            slider.dispatchEvent(new Event('input', { bubbles: true }));
            if (flushRAF()) usedRaf = true;
            const after = getSig();
            if (after !== before) changedCount++;
          }
          const dt = performance.now() - t0;
          return { dt, changedCount, usedRaf };
        } finally {
          window.requestAnimationFrame = origRAF;
          window.cancelAnimationFrame = origCAF;
        }
      });
      dnmrSamples.push(res.dt);
      dnmrMeta = { updatedFrames: res.changedCount, usedRaf: res.usedRaf };
    }
    const dnmrStats = stats(dnmrSamples);
    dnmrMeta.perFrameMs = +(dnmrStats.median / 20).toFixed(4);
    pushResult({
      id: 'browser.lab_dnmr_temp_20x_ms',
      category: 'Browser',
      label: '20x Lab Tab 3 DNMR T slider drags',
      unit: 'ms',
      ...dnmrStats,
      batchSize: 1,
      meta: dnmrMeta,
    });
  } finally {
    await browser.close();
  }

  // 5f. npm run test:browser total wall-clock time (recorded once)
  if (!SKIP_TEST_BROWSER) {
    const env = {
      ...process.env,
      PLAYWRIGHT_CORE: pwModule,
      ...(chromePath ? { CHROME_PATH: chromePath } : {}),
    };
    const t0 = performance.now();
    const proc = spawnSync(process.execPath, [join(ROOT, 'scripts/browser-test.mjs')], {
      cwd: ROOT,
      env,
      encoding: 'utf8',
    });
    const dt = performance.now() - t0;
    if (proc.status !== 0) {
      console.error('browser-test.mjs failed:', proc.stderr || proc.stdout);
      process.exitCode = 1;
    }
    pushResult(
      recordScalar('browser.test_browser_wall_ms', 'Browser', 'npm run test:browser wall-clock', dt, 'ms', {
        exitCode: proc.status,
        summary: (proc.stdout || '').trim(),
      })
    );
  }
}

// ============================================================================
// 6. REPORT OUTPUT + OPTIONAL SAVE & COMPARISON SCORECARD
// ============================================================================
const report = {
  version: '3.0.0',
  timestamp: new Date().toISOString(),
  node: process.version,
  platform: `${process.platform}-${process.arch}`,
  browserIncluded: RUN_BROWSER,
  sink,
  results,
};

if (SAVE_PATH) {
  writeFileSync(SAVE_PATH, JSON.stringify(report, null, 2) + '\n', 'utf8');
}

function fmtVal(val, unit) {
  if (unit === 'B') return `${(val / 1024).toFixed(1)} KB (${Math.round(val)} B)`;
  if (val >= 1000) return `${(val / 1000).toFixed(2)} s (${val.toFixed(1)} ms)`;
  if (val >= 10) return `${val.toFixed(2)} ms`;
  if (val >= 1) return `${val.toFixed(3)} ms`;
  return `${val.toFixed(4)} ms`;
}

if (COMPARE_PATH && existsSync(COMPARE_PATH)) {
  const base = JSON.parse(readFileSync(COMPARE_PATH, 'utf8'));
  const baseMap = new Map((base.results || []).map(r => [r.id, r]));
  console.log('\n=== NMR-WALKTHROUGH v3.0 PRO — BEFORE vs AFTER SCORECARD ===');
  console.log(
    `${'Cat'.padEnd(8)} ${'Benchmark'.padEnd(46)} ${'Before'.padStart(16)} ${'After'.padStart(16)} ${'Delta / Speedup'.padStart(18)}`
  );
  console.log('-'.repeat(108));
  for (const r of results) {
    const b = baseMap.get(r.id);
    const bStr = b ? fmtVal(b.median, b.unit) : 'n/a';
    const aStr = fmtVal(r.median, r.unit);
    let deltaStr = 'n/a';
    if (b && b.median > 0 && r.median > 0) {
      if (r.unit === 'B') {
        const pct = ((r.median - b.median) / b.median) * 100;
        deltaStr = `${pct >= 0 ? '+' : ''}${pct.toFixed(1)}% (${Math.round((r.median - b.median) / 1024)} KB)`;
      } else {
        const ratio = b.median / r.median;
        const pct = ((r.median - b.median) / b.median) * 100;
        deltaStr = `${ratio.toFixed(2)}x (${pct >= 0 ? '+' : ''}${pct.toFixed(1)}%)`;
      }
    }
    console.log(
      `${r.category.padEnd(8)} ${r.label.slice(0, 46).padEnd(46)} ${bStr.padStart(16)} ${aStr.padStart(16)} ${deltaStr.padStart(18)}`
    );
  }
} else {
  console.log('\n=== NMR-WALKTHROUGH v3.0 PRO — BENCHMARK REPORT ===');
  console.log(`Node ${report.node} | ${report.platform} | ${report.timestamp}`);
  console.log(
    `${'Cat'.padEnd(8)} ${'Benchmark'.padEnd(46)} ${'Median'.padStart(15)} ${'Mean'.padStart(15)} ${'p95'.padStart(15)}  Meta`
  );
  console.log('-'.repeat(118));
  for (const r of results) {
    const metaPairs = Object.entries(r.meta || {})
      .map(([k, v]) => `${k}=${v}`)
      .join(', ');
    console.log(
      `${r.category.padEnd(8)} ${r.label.slice(0, 46).padEnd(46)} ${fmtVal(r.median, r.unit).padStart(15)} ${fmtVal(r.mean, r.unit).padStart(15)} ${fmtVal(r.p95, r.unit).padStart(15)}  ${metaPairs}`
    );
  }
}
if (SAVE_PATH) console.log(`\nSaved JSON report -> ${SAVE_PATH}`);

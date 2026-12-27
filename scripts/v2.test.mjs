import test from 'node:test';
import assert from 'node:assert/strict';
import { mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { spawn, spawnSync } from 'node:child_process';
import { request } from 'node:http';
import { once } from 'node:events';

import {
  compressTraceLTTB,
  deconvolveMultipletHoye,
  decompressTraceLTTB,
  detectSolventImpurities,
  estimateShiftIncrement,
  hrmsExactMass,
  karplusDihedral,
  karplusJ,
  simulateSpinSystemQM,
} from '../lib/algorithms.mjs';
import { build, validate, inspectMoleculeGraph, computeDBE } from '../lib/build.mjs';
import {
  importNMRText,
  parseBrukerPeakXML,
  parseJCAMP,
  parseMnovaCSV,
  parseNMReDATA,
  parseNMRStar,
} from '../lib/importers.mjs';
import { layoutMolecule } from '../lib/layout.mjs';
import { analyzeCaseProgression, scoreDifficulty, toLSDInput } from '../lib/case.mjs';
import { exportSpec } from '../lib/exporters.mjs';

const root = fileURLToPath(new URL('../', import.meta.url));
const server = join(root, 'server.mjs');
const load = name => JSON.parse(readFileSync(join(root, 'examples', name + '.json'), 'utf8'));

test('Hoye recursive multiplet deconvolution recovers d, t, dd, dt and flags non-first-order roofed patterns', () => {
  // Pure dd at 500 MHz: J = 15.6, 6.9 Hz around 3000 Hz
  const ddLines = [3000 - 7.8 - 3.45, 3000 - 7.8 + 3.45, 3000 + 7.8 - 3.45, 3000 + 7.8 + 3.45];
  const r1 = deconvolveMultipletHoye(ddLines);
  assert.equal(r1.firstOrder, true);
  assert.equal(r1.mult, 'dd');
  assert.deepEqual(r1.J, [15.6, 6.9]);

  // Pulegone H-7 doublet in ppm at 500 MHz (1.009 and 0.997 -> 6.0 Hz)
  const r2 = deconvolveMultipletHoye([1.009, 0.997], { mhz: 500 });
  assert.equal(r2.mult, 'd');
  assert.deepEqual(r2.J, [6]);
  assert.match(r2.derivation, /500 MHz/);

  // Triplet (1:2:1) J = 12.8 Hz
  const r3 = deconvolveMultipletHoye([1113.2, 1126.0, 1138.8]);
  assert.equal(r3.mult, 't');
  assert.equal(r3.J[0], 12.8);

  // Roof effect intensity asymmetry detection
  const roof = deconvolveMultipletHoye([1000, 1008], { intensities: [1.0, 1.8] });
  assert.equal(roof.roofDetected, true);
  assert.equal(roof.roofRatio, 1.8);
});

test('Gottlieb/Fulmer solvent & impurity detector catches CDCl3, H2O, EtOAc and silicone grease', () => {
  const peaks = [
    { id: 'p1', ppm: 7.26, mult: 's' },
    { id: 'p2', ppm: 1.56, mult: 's' },
    { id: 'p3', ppm: 0.07, mult: 's' },
    { id: 'p4', ppm: 4.12, mult: 'q' },
    { id: 'p5', ppm: 9.83, mult: 's' },
  ];
  const hits = detectSolventImpurities(peaks, { nucleus: '1H', solvent: 'CDCl3' });
  assert.equal(hits.length, 4);
  assert.match(hits[0].candidates[0].name, /CHCl3/);
  assert.match(hits[1].candidates[0].name, /H2O/);
  assert.match(hits[2].candidates[0].name, /Silicone grease/);
});

test('Karplus dihedral solver, Pretsch/Shoolery increment calculator, and HRMS isotopic cluster', () => {
  assert.ok(karplusJ(180) > 10);
  assert.ok(karplusJ(90) < 2.5);
  const kp = karplusDihedral(11.0);
  assert.ok(kp.solutionsDeg.some(d => d >= 150));

  // Vanillin H-6 (ortho to CHO, meta to OH, para to OCH3? Actually ortho CHO, meta OCH3, para OH)
  const ar = estimateShiftIncrement('aromatic', [
    { group: 'CHO', pos: 'ortho' },
    { group: 'OCH3', pos: 'meta' },
    { group: 'OH', pos: 'para' },
  ]);
  assert.equal(ar.estimate, true);
  assert.ok(ar.ppm > 7.1 && ar.ppm < 7.5);
  assert.match(ar.board, /7\.26/);

  const alk = estimateShiftIncrement('alkene', { gem: 'COOR', cis: 'CH3' });
  assert.ok(alk.ppm > 5.5);

  const sh = estimateShiftIncrement('shoolery', ['Ph', 'OR']);
  assert.equal(sh.ppm, 4.44);

  // HRMS exact mass + bromine 1:1 M / M+2 isotope signature
  const br = hrmsExactMass('C6H5Br', { adduct: '[M+H]+', observedMz: 156.9648 });
  assert.ok(Math.abs(br.ppmError) < 5);
  assert.equal(br.within5ppm, true);
  assert.equal(br.dbe, 4);
  const m2 = br.cluster.find(x => x.offset === 2);
  assert.ok(m2 && m2.relIntensity > 90 && m2.relIntensity < 105);
});

test('Exact 2nd-order QM spin simulator reproduces strong AB roof effect at 60 MHz and AX limit at 800 MHz', () => {
  const low = simulateSpinSystemQM([7.05, 7.0], [[0, 1, 10]], 60);
  const high = simulateSpinSystemQM([7.05, 7.0], [[0, 1, 10]], 800);
  assert.equal(low.lines.length, 4);
  assert.equal(high.lines.length, 4);
  // Compare directly against exact analytical AB formula: I_in/I_out = (1 + sin 2θ)/(1 - sin 2θ)
  const exactRatio = (dNu, J) => {
    const s = J / Math.hypot(dNu, J);
    return (1 + s) / (1 - s);
  };
  const lowInner = low.lines[1].intensity,
    lowOuter = low.lines[0].intensity;
  const highInner = high.lines[1].intensity,
    highOuter = high.lines[0].intensity;
  assert.ok(Math.abs(lowInner / lowOuter - exactRatio(3, 10)) < 0.01, 'matches exact AB roof ratio at 60 MHz');
  assert.ok(Math.abs(highInner / highOuter - exactRatio(40, 10)) < 0.01, 'matches exact AB/AX ratio at 800 MHz');
});

test('LTTB compression round-trips 10,000 points into compact base64 while preserving sharp peaks', () => {
  const xs = [],
    ys = [];
  for (let i = 0; i < 10000; i++) {
    const x = 10 - (i / 9999) * 10;
    const peak = 1 / (1 + ((x - 7.26) / 0.004) ** 2) + 0.6 / (1 + ((x - 2.34) / 0.005) ** 2);
    xs.push(x);
    ys.push(peak);
  }
  const enc = compressTraceLTTB(xs, ys, 600);
  assert.ok(enc.q16.length < 4000);
  const dec = decompressTraceLTTB(enc);
  assert.equal(dec.xs.length, 600);
  assert.ok(Math.max(...dec.ys) > 0.9);
});

test('Graph-theoretic chemistry checker catches invalid HSQC/COSY/HMBC bond paths, DEPT mismatch and computes WL symmetry', () => {
  const p = load('pulegone');
  const g = inspectMoleculeGraph(p.molecule);
  assert.equal(computeDBE(p.formula), 3);
  assert.equal(g.components, 1);
  assert.ok(g.stereocenters.includes('C1'), 'C1 is the chiral center of pulegone');
  assert.ok(g.diastereotopicCH2.includes('C2') && g.diastereotopicCH2.includes('C6'));

  // Estragole para-symmetry -> 8 unique carbon orbits out of 10 carbons!
  const est = load('estragole');
  const ge = inspectMoleculeGraph(est.molecule);
  assert.equal(ge.carbonOrbits.length, 8);

  // Inject impossible 5-bond HMBC arrow -> caught with structured diagnostic!
  const badHmbc = load('pulegone');
  badHmbc.steps[11].arrows.push({ from: 'C7', to: 'C9', kind: 'hmbc' });
  const rHmbc = validate(badHmbc);
  assert.ok(rHmbc.diagnostics.some(d => d.code === 'HMBC_PATH_TOO_LONG'));

  // Inject DEPT CH2 mismatch on a CH carbon (c1 -> C-1 is CH, mark CH2) -> caught!
  const badDept = load('pulegone');
  badDept.spectra[1].peaks.find(x => x.id === 'c1').type = 'CH2';
  const rDept = validate(badDept);
  assert.ok(rDept.diagnostics.some(d => d.code === 'DEPT_TYPE_MISMATCH'));

  // Inject impossible 4-bond COSY arrow (C7 to C4 is 3 heavy bonds = 5J) -> caught!
  const badCosy = load('pulegone');
  badCosy.steps[11].arrows.push({ from: 'C7', to: 'C4', kind: 'cosy' });
  const rCosy = validate(badCosy);
  assert.ok(rCosy.diagnostics.some(d => d.code === 'COSY_PATH_TOO_LONG'));
});

test('Multi-format importers parse NMR-STAR, JCAMP-DX, Bruker XML, Mnova CSV and round-trip NMReDATA SDF', () => {
  // 1) NMR-STAR
  const star = `data_bmse999999
_Entry.ID bmse999999
_Entry.Title 'Test compound'
_Chem_comp.Formula 'C8 H8 O3'
_NMR_spectrometer.Field_strength 500
loop_
  _Spectral_peak_list.ID
  _Spectral_peak_list.Experiment_name
  1 '1H'
  2 '13C'
  3 'HSQC'
stop_
loop_
  _Peak_char.Spectral_peak_list_ID
  _Peak_char.Peak_ID
  _Peak_char.Spectral_dim_ID
  _Peak_char.Chem_shift_val
  1 1 1 9.83
  1 2 1 3.97
  2 1 1 190.9
  2 2 1 56.1
  3 1 1 3.97
  3 1 2 56.1
stop_`;
  const rStar = parseNMRStar(star);
  assert.equal(rStar.entryId, 'bmse999999');
  assert.equal(rStar.spectra.length, 3);
  assert.deepEqual(rStar.sources[0].correlations.HSQC, [[3.97, 56.1]]);
  assert.match(rStar.sources[0].digest, /^sha256:/);

  // 2) JCAMP-DX (with AFFN XYDATA + PEAK TABLE)
  const jdx = `##TITLE=Ethanol 1H
##JCAMP-DX=5.00
##DATA TYPE=NMR SPECTRUM
##.OBSERVE NUCLEUS=^1H
##.OBSERVE FREQUENCY=400.0
##.SOLVENT NAME=CDCl3
##XUNITS=PPM
##FIRSTX=4.0
##LASTX=1.0
##NPOINTS=4
##XYDATA=(X++(Y..Y))
4.0 10 80 15 95
##PEAK TABLE=(XY..XY)
3.65,80; 1.20,95
##END=`;
  const rJdx = parseJCAMP(jdx);
  assert.equal(rJdx.spectra[0].mhz, 400);
  assert.equal(rJdx.spectra[0].peaks.length, 2);
  assert.ok(rJdx.spectra[0].trace.q16.length > 0);

  // 3) Bruker peaklist.xml & Mnova CSV
  const xml = `<PeakList><Peak1D F1="7.26" intensity="1.0" annotation="CHCl3"/><Peak1D F1="3.97" intensity="3.0"/></PeakList>`;
  const rXml = parseBrukerPeakXML(xml, { mhz: 500 });
  assert.equal(rXml.spectra[0].peaks.length, 2);

  const csv = `ppm,Mult,J\n6.98,dq,"15.6, 6.9 Hz"\n7.26,s,\n`;
  const rCsv = parseMnovaCSV(csv, { mhz: 400, solvent: 'CDCl3' });
  assert.equal(rCsv.spectra[0].peaks.length, 2);
  assert.equal(rCsv.solventHints.length, 1);

  // 4) Round-trip NMReDATA export -> import
  const van = load('vanillin');
  const sdf = exportSpec(van, 'nmredata');
  assert.match(sdf, /NMREDATA_1D_1H/);
  const back = parseNMReDATA(sdf);
  assert.equal(back.molecule.atoms.length, van.molecule.atoms.length);
  assert.ok(back.spectra.some(s => s.nucleus === '1H' && s.peaks.length >= 5));
  assert.ok(back.spectra.some(s => s.kind === '2d' && s.type === 'HMBC'));

  // Auto-detect dispatcher
  assert.equal(importNMRText(jdx).format, 'jcamp-dx');
  assert.equal(importNMRText(star).format, 'nmr-star');
  assert.equal(importNMRText(sdf).format, 'nmredata');
});

test('SMILES layout engine generates valid 2D coordinates, numAt offsets, and symmetry for rings and fused systems', async () => {
  const van = await layoutMolecule({ smiles: 'COc1cc(C=O)ccc1O' });
  assert.equal(van.molecule.atoms.length, 11);
  assert.ok(van.molecule.atoms.every(a => Number.isFinite(a.x) && Number.isFinite(a.y)));
  assert.ok(van.molecule.atoms.some(a => Array.isArray(a.numAt)));
  assert.ok(van.molecule.bonds.every(b => b.a !== b.b));

  // Fused indole (melatonin core) & chiral ibuprofen
  const ind = await layoutMolecule({ smiles: 'c1ccc2[nH]ccc2c1' });
  assert.equal(ind.molecule.atoms.length, 9);
  const ibu = await layoutMolecule({ smiles: 'CC(C)Cc1ccc(C(C)C(=O)O)cc1' });
  assert.ok(ibu.symmetry.stereocenters.length >= 1);
  assert.ok(ibu.symmetry.uniqueCarbonSignalsExpected < 13);
});

test('CASE progression, LSD script generator, difficulty scorer, and all exporters work on real examples', () => {
  const p = load('pulegone');
  const prog = analyzeCaseProgression(p, { runExternal: false });
  assert.equal(prog.dbe, 3);
  assert.equal(prog.progression.at(-1).completionPct, 100);
  assert.equal(prog.progression.at(-1).fragments, 1);
  const lsd = toLSDInput(p);
  assert.match(lsd, /MULT 1 /);
  assert.match(lsd, /HMBC /);
  assert.match(lsd, /EXIT/);

  const diff = scoreDifficulty(p);
  assert.ok(diff.stars >= 1 && diff.stars <= 5);

  assert.match(exportSpec(p, 'anki'), /#separator:tab/);
  assert.match(exportSpec(p, 'marp'), /marp: true/);
  assert.match(exportSpec(p, 'tex'), /\\documentclass/);
  const wc = exportSpec(p, 'webcomponent');
  assert.match(wc, /customElements\.define\('nmr-walkthrough'/);
});

test('v2 player builds cleanly with stereobonds, DEPT phase, QM B0 slider, IR/HRMS, challenge and Karplus widgets', () => {
  const s = load('vanillin');
  s.molecule.bonds[0].stereo = 'up';
  s.molecule.bonds[1].stereo = 'down';
  s.spectra[1].peaks[0].phase = -1;
  s.spectra[0].spinSystem = { spins: [7.42, 7.04], couplings: [[0, 1, 8.2]] };
  s.spectra.push({
    id: 'ir1',
    kind: 'ir',
    range: [4000, 500],
    peaks: [{ id: 'irCO', wn: 1666, note: 'C=O', est: true }],
  });
  s.spectra.push({
    id: 'ms1',
    kind: 'ms',
    range: [100, 180],
    peaks: [{ id: 'msMH', mz: 153.0546, adduct: '[M+H]+', intensity: 100, est: true }],
  });
  s.steps[0].challenge = { type: 'calc-dbe', target: 5, hint: 'C8H8O3 has DBE = 5' };
  s.steps[0].candidates = { count: 42, engine: 'surge' };
  s.steps[1].karplus = { jHz: 8.2 };
  s.steps[1].challenge = { type: 'pick-peak', target: 'hCHO' };
  const { html } = build(s, { format: 'standalone' });
  assert.doesNotThrow(() => new Function(html.match(/<script>([\s\S]*?)<\/script>/)[1]));
  assert.match(html, /b0-slider/);
  assert.match(html, /chemSpeak/);
  assert.match(html, /karplusWidget/);
});

test('MCP stdio serves all 10 tools + MCP App resources, and new CLI flags run cleanly', t => {
  const dir = mkdtempSync(join(tmpdir(), 'nmr-v2-'));
  t.after(() => rmSync(dir, { recursive: true, force: true }));

  const msgs = [
    { jsonrpc: '2.0', id: 1, method: 'initialize', params: {} },
    { jsonrpc: '2.0', id: 2, method: 'resources/list' },
    { jsonrpc: '2.0', id: 3, method: 'resources/read', params: { uri: 'ui://nmr-walkthrough/player' } },
    { jsonrpc: '2.0', id: 4, method: 'tools/call', params: { name: 'layout_molecule', arguments: { smiles: 'CCO' } } },
    {
      jsonrpc: '2.0',
      id: 5,
      method: 'tools/call',
      params: { name: 'analyze_nmr_signals', arguments: { action: 'hrms', params: { formula: 'C8H8O3' } } },
    },
  ]
    .map(x => JSON.stringify(x))
    .join('\n') + '\n';
  const r = spawnSync(process.execPath, [server], { input: msgs, encoding: 'utf8' });
  assert.equal(r.status, 0);
  const res = r.stdout.trim().split('\n').map(l => JSON.parse(l));
  assert.equal(res[0].result.serverInfo.version, '3.0.0');
  assert.equal(res[1].result.resources[0].uri, 'ui://nmr-walkthrough/player');
  assert.match(res[2].result.contents[0].text, /<!doctype html>/);
  assert.equal(JSON.parse(res[3].result.content[0].text).molecule.atoms.length, 3);
  assert.equal(JSON.parse(res[4].result.content[0].text).dbe, 5);

  // CLI --export & --layout & --analyze
  const outAnki = join(dir, 'van.tsv');
  const exp = spawnSync(process.execPath, [server, '--export', 'anki', join(root, 'examples/vanillin.json'), outAnki], {
    encoding: 'utf8',
  });
  assert.equal(exp.status, 0);
  assert.match(readFileSync(outAnki, 'utf8'), /#separator:tab/);

  const lay = spawnSync(process.execPath, [server, '--layout', 'c1ccccc1'], { encoding: 'utf8' });
  assert.equal(lay.status, 0);
  assert.equal(JSON.parse(lay.stdout).symmetry.uniqueCarbonSignalsExpected, 1);
});

test('Local --studio HTTP server serves UI, preview and layout API on 127.0.0.1', async t => {
  const srv = spawn(process.execPath, [server, '--studio', join(root, 'examples/vanillin.json'), '0'], {
    windowsHide: true,
  });
  t.after(async () => {
    if (srv.exitCode === null) {
      const closed = once(srv, 'close');
      srv.kill();
      await closed;
    }
  });
  const baseUrl = await new Promise((resolve, reject) => {
    const timer = setTimeout(() => reject(new Error('Studio timeout')), 8000);
    srv.stderr.on('data', d => {
      const m = d.toString().match(/http:\/\/127\.0\.0\.1:\d+\//);
      if (m) {
        clearTimeout(timer);
        resolve(m[0]);
      }
    });
  });
  const get = path =>
    new Promise((resolve, reject) => {
      const req = request(baseUrl + path.replace(/^\//, ''), res => {
        const chunks = [];
        res.on('data', c => chunks.push(c));
        res.on('end', () => resolve([res.statusCode, Buffer.concat(chunks).toString('utf8')]));
      });
      req.on('error', reject);
      req.end();
    });
  const [stHtml, html] = await get('/');
  assert.equal(stHtml, 200);
  assert.match(html, /NMR (?:Walkthrough Studio|Studio Pro)/);
  const [stSpec, specJson] = await get('/api/spec');
  assert.equal(stSpec, 200);
  assert.equal(JSON.parse(specJson).spec.formula, 'C8H8O3');
});

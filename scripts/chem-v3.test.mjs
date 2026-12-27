import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';

import {
  compareShiftsToMolecule,
  diagnoseFuzzyCorrelations,
  generateAllHoseCodes,
  generateHoseCode,
  generateHoseCodeDetails,
  predictAtomShifts,
  scoreCandidatesDP4Plus,
} from '../lib/predictor.mjs';

import {
  EXPERIMENT_2D_META,
  NUCLEI_DB,
  analyzeDOSY,
  analyzeMultinucleusCoupling,
  analyzeStereochemistry,
  estimateNOEDistances,
  karplusPredictJ,
} from '../lib/stereo.mjs';

const root = fileURLToPath(new URL('../', import.meta.url));
const loadExample = name => JSON.parse(readFileSync(join(root, 'examples', `${name}.json`), 'utf8'));

// Helper: build isovanillin (3-OH, 4-OCH3) and orthovanillin (2-OH, 3-OCH3) from vanillin molecule
function makeVanillinIsomers(vanMol) {
  // Vanillin: C1-CHO, C3-OCH3, C4-OH
  const isovanillin = {
    atoms: [
      ...vanMol.atoms.slice(0, 7),
      { id: 'O4', x: 2.0, y: 0, label: 'O' },
      { id: 'C8', x: 3.0, y: 0, label: 'CH3' },
      { id: 'O3', x: 1.0, y: -1.732, label: 'OH' },
    ],
    bonds: [
      { a: 'C1', b: 'C2', order: 2 },
      { a: 'C2', b: 'C3' },
      { a: 'C3', b: 'C4', order: 2 },
      { a: 'C4', b: 'C5' },
      { a: 'C5', b: 'C6', order: 2 },
      { a: 'C6', b: 'C1' },
      { a: 'C1', b: 'C7' },
      { a: 'C4', b: 'O4' },
      { a: 'O4', b: 'C8' },
      { a: 'C3', b: 'O3' },
    ],
  };

  // Orthovanillin: C1-CHO, C2-OH, C3-OCH3
  const orthovanillin = {
    atoms: [
      ...vanMol.atoms.slice(0, 7),
      { id: 'O2', x: -1.0, y: -1.732, label: 'OH' },
      { id: 'O3', x: 1.0, y: -1.732, label: 'O' },
      { id: 'C8', x: 2.0, y: -1.732, label: 'CH3' },
    ],
    bonds: [
      { a: 'C1', b: 'C2', order: 2 },
      { a: 'C2', b: 'C3' },
      { a: 'C3', b: 'C4', order: 2 },
      { a: 'C4', b: 'C5' },
      { a: 'C5', b: 'C6', order: 2 },
      { a: 'C6', b: 'C1' },
      { a: 'C1', b: 'C7' },
      { a: 'C2', b: 'O2' },
      { a: 'C3', b: 'O3' },
      { a: 'O3', b: 'C8' },
    ],
  };

  return { isovanillin, orthovanillin };
}

// Helper: build (Z)-ethyl crotonate by flipping C4 to the same side of C3=C2 as C1
function makeZEthylCrotonate(ecMol) {
  const atoms = ecMol.atoms.map(a =>
    a.id === 'C4' ? { ...a, x: 1.0, y: -1.0 } : { ...a }
  );
  const bonds = ecMol.bonds.map(b =>
    b.a === 'C3' && b.b === 'C2' ? { ...b, stereo: 'Z' } : { ...b }
  );
  return { atoms, bonds };
}

test('Browser-safety guard: predictor.mjs and stereo.mjs have zero node:* imports or Buffer references', () => {
  for (const rel of ['lib/predictor.mjs', 'lib/stereo.mjs']) {
    const src = readFileSync(join(root, rel), 'utf8');
    assert.doesNotMatch(src, /from\s+['"]node:/, `${rel} must not import node:* builtins`);
    assert.doesNotMatch(src, /\bBuffer\b/, `${rel} must not use Node Buffer`);
    assert.doesNotMatch(src, /\bprocess\b/, `${rel} must not reference Node process`);
  }
});

test('Bremser HOSE code generator distinguishes ortho/meta/para carbons in vanillin and ibuprofen and is Kekulé-invariant', () => {
  const van = loadExample('vanillin');
  const vanCodes = generateAllHoseCodes(van.molecule, 4);

  // All 6 aromatic carbons in asymmetric vanillin must have distinct sphere-4 HOSE codes!
  const ringCodes = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].map(id => vanCodes[id]);
  assert.equal(new Set(ringCodes).size, 6, 'All 6 aromatic carbons in vanillin must have unique HOSE codes');

  // Check Bremser syntax: focus prefix, aromatic '*' symbol, carbonyl '=O', ring closure '&'
  assert.match(vanCodes.C1, /^C-3;\*C\*CC\(/, 'C1 should be sp2 aromatic C-3 with *C*CC sphere 1');
  assert.match(vanCodes.C7, /^C-3;=OC\(/, 'Aldehyde C7 (expanded from CHO) should show =OC');
  assert.match(vanCodes.C8, /^C-4;O\(/, 'Methoxy C8 should be sp3 C-4 attached to O');
  assert.ok(vanCodes.C2.includes('&'), 'Sphere-4 ring HOSE code should contain ring closure &');

  // Ibuprofen: para-disubstituted benzene -> C6 === C6b (ortho to CHMeCOOH) and C7 === C7b (ortho to i-Bu),
  // while C5, C6, C7, C8 are all distinct!
  const ibu = loadExample('ibuprofen');
  const hC5 = generateHoseCode(ibu.molecule, 'C5', 4);
  const hC6 = generateHoseCode(ibu.molecule, 'C6', 4);
  const hC6b = generateHoseCode(ibu.molecule, 'C6b', 4);
  const hC7 = generateHoseCode(ibu.molecule, 'C7', 4);
  const hC7b = generateHoseCode(ibu.molecule, 'C7b', 4);
  const hC8 = generateHoseCode(ibu.molecule, 'C8', 4);
  const hC11 = generateHoseCode(ibu.molecule, 'C11', 4);
  const hC11b = generateHoseCode(ibu.molecule, 'C11b', 4);

  assert.equal(hC6, hC6b, 'Symmetry-equivalent C6/C6b must have identical HOSE codes (Kekulé-invariant)');
  assert.equal(hC7, hC7b, 'Symmetry-equivalent C7/C7b must have identical HOSE codes');
  assert.equal(hC11, hC11b, 'Symmetry-equivalent methyls C11/C11b must have identical HOSE codes');
  assert.equal(new Set([hC5, hC6, hC7, hC8]).size, 4, 'C5, C6, C7, C8 must all be distinct');

  // Detailed HOSE output check
  const details = generateHoseCodeDetails(ibu.molecule, 'C2', 4);
  assert.equal(details.element, 'C');
  assert.equal(details.hybridization, 'sp2');
  assert.match(details.code, /^C-3;=O/, 'Expanded COOH carbonyl must start with C-3;=O');
});

test('predictAtomShifts gives accurate ¹³C and ¹H predictions on vanillin, ethyl-crotonate, ibuprofen, estragole, pulegone, melatonin', () => {
  // 1) Vanillin
  const van = loadExample('vanillin');
  const pv = predictAtomShifts(van.molecule);
  assert.equal(pv.provenance.predicted, true);
  assert.equal(pv.provenance.measured, false);
  for (const p of [...pv.c13, ...pv.h1]) {
    assert.equal(p.predicted, true);
    assert.ok(Number.isFinite(p.shift));
    assert.ok(Number.isFinite(p.uncertaintyPpm) && p.uncertaintyPpm > 0);
    assert.ok(typeof p.hoseCode === 'string' && p.hoseCode.length > 4);
    assert.ok(typeof p.method === 'string' && p.method.length > 0);
    assert.ok(Array.isArray(p.ruleBreakdown) && p.ruleBreakdown.length > 0);
  }
  assert.ok(Math.abs(pv.atoms.C7.c13.shift - 191.0) < 2.0, `Vanillin CHO 13C expected ~191, got ${pv.atoms.C7.c13.shift}`);
  assert.ok(Math.abs(pv.atoms.C7.h1.shift - 9.83) < 0.25, `Vanillin CHO 1H expected ~9.83, got ${pv.atoms.C7.h1.shift}`);
  assert.ok(Math.abs(pv.atoms.C8.c13.shift - 56.1) < 1.5, `Vanillin OMe 13C expected ~56.1, got ${pv.atoms.C8.c13.shift}`);
  assert.ok(Math.abs(pv.atoms.C8.h1.shift - 3.97) < 0.2, `Vanillin OMe 1H expected ~3.97, got ${pv.atoms.C8.h1.shift}`);

  const vanCmp = compareShiftsToMolecule(van.molecule, {
    c13: { C7: 191.0, C4: 151.7, C3: 147.2, C1: 129.9, C6: 127.6, C5: 114.4, C2: 108.7, C8: 56.1 },
    h1: { C7: 9.83, C2: 7.43, C6: 7.43, C5: 7.05, C8: 3.97 },
  });
  assert.ok(vanCmp.c13.MAE < 2.5, `Vanillin 13C MAE should be < 2.5 ppm, got ${vanCmp.c13.MAE}`);
  assert.ok(vanCmp.h1.MAE < 0.2, `Vanillin 1H MAE should be < 0.20 ppm, got ${vanCmp.h1.MAE}`);
  assert.ok(vanCmp.c13.R2 > 0.99, `Vanillin 13C R2 should be > 0.99, got ${vanCmp.c13.R2}`);
  assert.ok(vanCmp.perAtomHeatmap.C7.heat >= 0 && vanCmp.perAtomHeatmap.C7.heat <= 1);
  assert.equal(vanCmp.perAtomHeatmap.C7.status, 'ok');

  // 2) Ethyl crotonate
  const ec = loadExample('ethyl-crotonate');
  const ecCmp = compareShiftsToMolecule(ec.molecule, {
    c13: { C1: 166.6, C3: 144.5, C2: 122.8, C5: 60.1, C4: 17.9, C6: 14.3 },
    h1: { C3: 6.98, C2: 5.84, C5: 4.18, C4: 1.88, C6: 1.28 },
  });
  assert.ok(ecCmp.c13.MAE < 2.5, `Ethyl crotonate 13C MAE should be < 2.5 ppm, got ${ecCmp.c13.MAE}`);
  assert.ok(ecCmp.h1.MAE < 0.2, `Ethyl crotonate 1H MAE should be < 0.20 ppm, got ${ecCmp.h1.MAE}`);

  // 3) Ibuprofen
  const ibu = loadExample('ibuprofen');
  const ibuCmp = compareShiftsToMolecule(ibu.molecule, {
    c13: { C2: 181.4, C8: 140.9, C5: 137.2, C7: 129.5, C7b: 129.5, C6: 127.4, C6b: 127.4, C3: 45.2, C9: 45.2, C10: 30.3, C11: 22.5, C11b: 22.5, C4: 18.2 },
    h1: { C6: 7.22, C7: 7.10, C3: 3.69, C9: 2.44, C10: 1.89, C4: 1.48, C11: 0.88 },
  });
  assert.ok(ibuCmp.c13.MAE < 2.5, `Ibuprofen 13C MAE should be < 2.5 ppm, got ${ibuCmp.c13.MAE}`);
  assert.ok(ibuCmp.h1.MAE < 0.2, `Ibuprofen 1H MAE should be < 0.20 ppm, got ${ibuCmp.h1.MAE}`);
  assert.ok(ibuCmp.c13.CMAD <= ibuCmp.c13.MAE + 0.5);

  // 4) Estragole, Pulegone, Melatonin sanity checks
  const est = loadExample('estragole');
  const estCmp = compareShiftsToMolecule(est.molecule, {
    c13: { C4: 158.12, C8: 138.01, C1: 132.15, C2: 129.6, C6: 129.6, C9: 115.49, C3: 113.94, C5: 113.94, C10: 55.25, C7: 39.45 },
    h1: { C2: 7.07, C3: 6.81, C8: 5.93, C9: 5.025, C10: 3.72, C7: 3.30 },
  });
  assert.ok(estCmp.c13.MAE < 2.5, `Estragole 13C MAE should be < 2.5 ppm, got ${estCmp.c13.MAE}`);
  assert.ok(estCmp.h1.MAE < 0.2, `Estragole 1H MAE should be < 0.20 ppm, got ${estCmp.h1.MAE}`);

  const mel = loadExample('melatonin');
  const melCmp = compareShiftsToMolecule(mel.molecule, {
    c13: { C13: 173.29, C5: 154.97, C8: 133.41, C9: 129.12, C2: 124.16, C3: 113.08, C7: 112.91, C6: 112.6, C4: 101.26, C10: 56.31, C12: 41.52, C11: 26.27, C14: 22.65 },
    h1: { C7: 7.217, C4: 7.059, C2: 7.034, C6: 6.755, C10: 3.821, C12: 3.449, C11: 2.9, C14: 1.918 },
  });
  assert.ok(melCmp.c13.MAE < 3.0, `Melatonin 13C MAE should be < 3.0 ppm, got ${melCmp.c13.MAE}`);
  assert.ok(melCmp.h1.MAE < 0.25, `Melatonin 1H MAE should be < 0.25 ppm, got ${melCmp.h1.MAE}`);

  const pul = loadExample('pulegone');
  const pulCmp = compareShiftsToMolecule(pul.molecule, {
    c13: { C3: 204.4, C8: 141.8, C4: 131.9, C2: 50.9, C6: 32.8, C1: 31.7, C5: 28.7, C9: 23.03, C10: 22.12, C7: 21.8 },
  });
  assert.ok(pulCmp.c13.MAE < 4.5, `Pulegone 13C MAE should be < 4.5 ppm, got ${pulCmp.c13.MAE}`);

  // Verify heatmap catches deliberately corrupted assignment as 'conflict'
  const badCmp = compareShiftsToMolecule(van.molecule, { c13: { C8: 150.0, C7: 191.0 } });
  assert.equal(badCmp.perAtomHeatmap.C8.status, 'conflict');
  assert.equal(badCmp.perAtomHeatmap.C8.heat, 1);
});

test('scoreCandidatesDP4Plus clearly favors vanillin over isovanillin/orthovanillin and E over Z ethyl-crotonate with 100% probability sum and zero NaN', () => {
  // 1) Vanillin vs Isovanillin vs Orthovanillin (unassigned shift lists + 2D HMBC proof!)
  const van = loadExample('vanillin');
  const { isovanillin, orthovanillin } = makeVanillinIsomers(van.molecule);
  const vanObs = {
    c13: [191.0, 151.7, 147.2, 129.9, 127.6, 114.4, 108.7, 56.1],
    h1: [9.83, 7.43, 7.43, 7.05, 3.97],
  };
  // Include key vanillin HMBC: H-CHO (C7) -> C1, C2; OMe (C8) -> C3; OH (O4) -> C4, C3, C5
  const dp4Van = scoreCandidatesDP4Plus(
    [
      {
        id: 'vanillin',
        name: 'Vanillin (4-OH, 3-OMe)',
        molecule: van.molecule,
        graphProof: {
          correlations: [
            { from: 'C8', to: 'C3', kind: 'hmbc' },
            { from: 'O4', to: 'C4', kind: 'hmbc' },
            { from: 'O4', to: 'C3', kind: 'hmbc' },
            { from: 'O4', to: 'C5', kind: 'hmbc' },
            { from: 'C7', to: 'C1', kind: 'hmbc' },
            { from: 'C7', to: 'C2', kind: 'hmbc' },
          ],
        },
      },
      {
        id: 'isovanillin',
        name: 'Isovanillin (3-OH, 4-OMe)',
        molecule: isovanillin,
        graphProof: {
          // Under isovanillin, OMe is on C4 (not C3!), so C8->C3 is 4J non-standard!
          correlations: [
            { from: 'C8', to: 'C3', kind: 'hmbc' },
            { from: 'O3', to: 'C4', kind: 'hmbc' },
            { from: 'O3', to: 'C3', kind: 'hmbc' },
            { from: 'O3', to: 'C5', kind: 'hmbc' },
            { from: 'C7', to: 'C1', kind: 'hmbc' },
            { from: 'C7', to: 'C2', kind: 'hmbc' },
          ],
        },
      },
      {
        id: 'orthovanillin',
        name: 'Orthovanillin (2-OH, 3-OMe)',
        molecule: orthovanillin,
        graphProof: {
          correlations: [
            { from: 'C8', to: 'C3', kind: 'hmbc' },
            { from: 'O2', to: 'C4', kind: 'hmbc' },
            { from: 'O2', to: 'C3', kind: 'hmbc' },
            { from: 'O2', to: 'C5', kind: 'hmbc' },
            { from: 'C7', to: 'C1', kind: 'hmbc' },
            { from: 'C7', to: 'C2', kind: 'hmbc' },
          ],
        },
      },
    ],
    vanObs
  );

  assert.equal(dp4Van.winner.id, 'vanillin', `Expected vanillin to win DP4+, got ${dp4Van.winner.id}`);
  assert.ok(dp4Van.winner.DP4plus_prob > 70, `Expected vanillin DP4+ > 70%, got ${dp4Van.winner.DP4plus_prob.toFixed(2)}%`);
  const vanEntry = dp4Van.candidates.find(c => c.id === 'vanillin');
  const isoEntry = dp4Van.candidates.find(c => c.id === 'isovanillin');
  const ortEntry = dp4Van.candidates.find(c => c.id === 'orthovanillin');
  assert.ok(vanEntry.verifyScore > isoEntry.verifyScore && vanEntry.verifyScore > ortEntry.verifyScore);

  // Sum to 100.0% and zero NaN across all probability tracks
  for (const key of ['H_prob', 'C_prob', 'DP4_prob', 'DP4plus_prob']) {
    assert.ok(Math.abs(dp4Van.totals[key] - 100) < 1e-6, `${key} sum must equal 100%, got ${dp4Van.totals[key]}`);
    for (const c of dp4Van.candidates) {
      assert.ok(Number.isFinite(c[key]) && c[key] >= 0 && c[key] <= 100, `${c.id}.${key} must be finite in [0,100]`);
    }
  }

  // 2) (E)-ethyl crotonate vs (Z)-ethyl crotonate
  const ec = loadExample('ethyl-crotonate');
  const ecZ = makeZEthylCrotonate(ec.molecule);
  const ecObs = {
    c13: { C1: 166.6, C3: 144.5, C2: 122.8, C5: 60.1, C4: 17.9, C6: 14.3 },
    h1: { C3: 6.98, C2: 5.84, C5: 4.18, C4: 1.88, C6: 1.28 },
  };
  const dp4EC = scoreCandidatesDP4Plus(
    [
      { id: 'E-crotonate', name: '(E)-Ethyl crotonate', molecule: ec.molecule },
      { id: 'Z-crotonate', name: '(Z)-Ethyl crotonate', molecule: ecZ },
    ],
    ecObs
  );
  assert.equal(dp4EC.winner.id, 'E-crotonate', `Expected E-crotonate to beat Z-crotonate, got ${dp4EC.winner.id}`);
  assert.ok(dp4EC.winner.DP4plus_prob > 85, `Expected E-crotonate DP4+ > 85%, got ${dp4EC.winner.DP4plus_prob.toFixed(2)}%`);
  assert.ok(Math.abs(dp4EC.totals.DP4plus_prob - 100) < 1e-6);

  // 3) Single-candidate edge case & huge-error log-sum-exp underflow guard
  const single = scoreCandidatesDP4Plus([{ id: 'only', molecule: van.molecule }], vanObs);
  assert.equal(single.candidates.length, 1);
  assert.ok(Math.abs(single.candidates[0].DP4plus_prob - 100) < 1e-9);
  assert.ok(Number.isFinite(single.candidates[0].DP4_prob));

  const extreme = scoreCandidatesDP4Plus(
    [
      { id: 'good', predicted13C: [10, 20, 30, 40, 50, 60, 70, 80, 90, 100] },
      { id: 'terrible', predicted13C: [210, 220, 230, 240, 250, 260, 270, 280, 290, 300] },
    ],
    { c13: [10.1, 19.9, 30.2, 39.8, 50.1, 60.0, 69.9, 80.2, 89.8, 100.1] }
  );
  assert.equal(extreme.winner.id, 'good');
  assert.ok(Number.isFinite(extreme.totals.DP4plus_prob) && Math.abs(extreme.totals.DP4plus_prob - 100) < 1e-6);
});

test('diagnoseFuzzyCorrelations cleanly distinguishes 1J HSQC, 2-3J HMBC, 4J W-coupling HMBC, and conflicts', () => {
  // Build a zig-zag saturated pentane chain C1-C2-C3-C4-C5 with explicit W-shaped 2D coordinates
  const zigzag = {
    atoms: [
      { id: 'C1', x: 0, y: 0, label: 'CH3' },
      { id: 'C2', x: 1, y: 1, label: 'CH2' },
      { id: 'C3', x: 2, y: 0, label: 'CH2' },
      { id: 'C4', x: 3, y: 1, label: 'CH2' },
      { id: 'C5', x: 4, y: 0, label: 'CH3' },
    ],
    bonds: [
      { a: 'C1', b: 'C2' },
      { a: 'C2', b: 'C3' },
      { a: 'C3', b: 'C4' },
      { a: 'C4', b: 'C5' },
    ],
  };

  const diag = diagnoseFuzzyCorrelations(zigzag, [
    { id: 'q1', from: 'C1', to: 'C1', kind: 'hsqc' },
    { id: 'm2', from: 'C1', to: 'C3', kind: 'hmbc' }, // standard 3J
    { id: 'mW', from: 'C1', to: 'C4', kind: 'hmbc' }, // 4J W-coupling!
    { id: 'mBad', from: 'C1', to: 'C5', kind: 'hmbc' }, // 5J conflict!
  ]);

  const byId = Object.fromEntries(diag.diagnostics.map(d => [d.id, d]));
  assert.equal(byId.q1.status, 'standard');
  assert.equal(byId.q1.jBonds, 1);

  assert.equal(byId.m2.status, 'standard');
  assert.equal(byId.m2.jBonds, 3);

  assert.equal(byId.mW.status, 'fuzzy-nonstandard');
  assert.equal(byId.mW.nonStandard, true);
  assert.equal(byId.mW.jBonds, 4);
  assert.equal(byId.mW.motif, '4J-W-coupling');
  assert.ok(byId.mW.plausibility > 0.65);
  assert.ok(byId.mW.suggestions.length >= 1);

  assert.equal(byId.mBad.status, 'conflict');
  assert.equal(byId.mBad.jBonds, 5);
  assert.ok(byId.mBad.suggestions.length >= 1);
  assert.equal(diag.overallStatus, 'conflict');
  assert.equal(diag.standardCount, 2);
  assert.equal(diag.fuzzyCount, 1);
  assert.equal(diag.conflictCount, 1);

  // Also test H2BC quaternary suppression & disconnected molecule handling
  const disconnected = {
    atoms: [
      { id: 'A', x: 0, y: 0, label: 'CH3' },
      { id: 'B', x: 5, y: 0, label: 'CH3' },
    ],
    bonds: [],
  };
  const discDiag = diagnoseFuzzyCorrelations(disconnected, [{ from: 'A', to: 'B', kind: 'hmbc' }]);
  assert.equal(discDiag.diagnostics[0].status, 'conflict');
  assert.equal(discDiag.diagnostics[0].motif, 'disconnected');
});

test('estimateNOEDistances verifies exact ISPA r^-6 scaling and qualitative distance bins', () => {
  const res = estimateNOEDistances(
    [
      { id: 'gem', pair: ['H2a', 'H2b'], intensity: 6400, isReference: true, refDistance: 1.78 },
      { id: 'exact2x', pair: ['H2a', 'H4'], intensity: 100 }, // 64x weaker -> 64^(1/6) = 2.0 -> 3.56 Å exact!
      { id: 'qualS', pair: ['H1', 'H3'], strength: 'strong', phase: 'opposite' },
      { id: 'qualM', pair: ['H1', 'H5'], strength: 'm' },
      { id: 'qualW', pair: ['H1', 'H6'], strength: 'w' },
      { id: 'qualVW', pair: ['H1', 'H7'], strength: 'vw' },
    ],
    { experiment: 'ROESY' }
  );

  assert.equal(res.provenance.derived, true);
  const byId = Object.fromEntries(res.restraints.map(r => [r.id, r]));
  assert.ok(Math.abs(byId.gem.distanceA - 1.78) < 1e-6);
  assert.ok(Math.abs(byId.exact2x.distanceA - 3.56) < 1e-4, `Expected 3.5600 Å, got ${byId.exact2x.distanceA}`);
  assert.equal(byId.exact2x.strength, 'weak');

  assert.deepEqual([byId.qualS.lowerA, byId.qualS.upperA], [1.8, 2.5]);
  assert.deepEqual([byId.qualM.lowerA, byId.qualM.upperA], [2.5, 3.5]);
  assert.deepEqual([byId.qualW.lowerA, byId.qualW.upperA], [3.5, 5.0]);
  assert.deepEqual([byId.qualVW.lowerA, byId.qualVW.upperA], [4.5, 6.0]);
  assert.equal(byId.qualS.phaseInterpretation.type, 'ROE');
});

test('analyzeStereochemistry resolves E vs Z alkenes, axial vs equatorial chairs, and diastereomer candidates', () => {
  // 1) E vs Z alkene: ethyl crotonate (3J = 15.5 Hz + weak vinylic NOE + strong H2/CH3 cis NOE)
  const alkE = analyzeStereochemistry({
    mode: 'alkene',
    jHz: 15.5,
    noe: [
      { id: 'H2-H3', pair: ['H2', 'H3'], strength: 'weak', relationInE: 'trans', relationInZ: 'cis' },
      { id: 'H2-Me', pair: ['H2', 'Me'], strength: 'strong', relationInE: 'cis', relationInZ: 'trans' },
    ],
  });
  assert.equal(alkE.preferred, 'E');
  assert.ok(alkE.probabilities.E > 95);
  assert.ok(Math.abs(alkE.probabilities.E + alkE.probabilities.Z - 100) < 1e-6);
  assert.ok(alkE.rationale.zh.length > 10 && alkE.rationale.en.length > 10);

  const alkZ = analyzeStereochemistry({
    mode: 'alkene',
    jHz: 10.2,
    vinylicNoe: 'strong',
  });
  assert.equal(alkZ.preferred, 'Z');
  assert.ok(alkZ.probabilities.Z > 90);

  // 2) Chair cyclohexane: axial proton (dd, 12.1 and 3.8 Hz + strong 1,3-diaxial NOE) vs equatorial proton (3.2, 2.9 Hz + absent 1,3-NOE)
  const chairAx = analyzeStereochemistry({
    mode: 'chair',
    jValues: [12.1, 3.8],
    noe: [{ id: 'H1-H3ax', pair: ['H1', 'H3ax'], strength: 'strong' }],
  });
  assert.equal(chairAx.preferred, 'axial');
  assert.ok(chairAx.probabilities.axial > 95);
  assert.ok(karplusPredictJ(180) > 11 && karplusPredictJ(60) < 4);

  const chairEq = analyzeStereochemistry({
    mode: 'chair',
    jValues: [3.2, 2.9],
    noe: [{ id: 'H1-H3ax', pair: ['H1', 'H3ax'], strength: 'absent' }],
  });
  assert.equal(chairEq.preferred, 'equatorial');
  assert.ok(chairEq.probabilities.equatorial > 90);

  // 3) Candidate diastereomer ranking
  const dias = analyzeStereochemistry({
    mode: 'diastereomers',
    candidates: [
      {
        id: '1R,3R',
        name: '(1R*,3R*)-trans',
        distances: { 'H1-H3': 2.35, 'H1-H5': 2.50, 'H2-H4': 4.4 },
        dihedrals: { 'H1-H2': 176, 'H3-H4': 58 },
      },
      {
        id: '1R,3S',
        name: '(1R*,3S*)-cis',
        distances: { 'H1-H3': 4.15, 'H1-H5': 3.95, 'H2-H4': 2.4 },
        dihedrals: { 'H1-H2': 62, 'H3-H4': 175 },
      },
    ],
    noeRestraints: [
      { pair: ['H1', 'H3'], strength: 'strong' },
      { pair: ['H1', 'H5'], strength: 'strong' },
    ],
    jRestraints: [
      { pair: ['H1', 'H2'], jHz: 11.8 },
      { pair: ['H3', 'H4'], jHz: 3.5 },
    ],
  });
  assert.equal(dias.preferred, '1R,3R');
  assert.ok(dias.winner.probability > 98);
  assert.equal(dias.winner.violationCount, 0);
  assert.ok(Math.abs(dias.totalProbability - 100) < 1e-6);
});

test('NUCLEI_DB, EXPERIMENT_2D_META, and analyzeMultinucleusCoupling cover 19F, 31P, 15N, 11B, 29Si and modern 2D', () => {
  for (const nuc of ['1H', '13C', '19F', '31P', '15N', '11B', '29Si']) {
    const info = NUCLEI_DB[nuc];
    assert.ok(info, `Missing nucleus ${nuc}`);
    assert.ok(Number.isFinite(info.spin) && Number.isFinite(info.gamma_MHzT));
    assert.ok(info.reference && info.regions.length >= 4);
  }
  assert.equal(NUCLEI_DB['19F'].reference, 'CFCl3 (0.00 ppm)');
  assert.equal(NUCLEI_DB['31P'].reference, '85% H3PO4 (0.00 ppm)');
  assert.equal(NUCLEI_DB['11B'].quadrupolar, true);
  assert.equal(NUCLEI_DB['11B'].spin, 1.5);
  assert.ok(NUCLEI_DB['15N'].gamma_MHzT < 0, '15N has negative gyromagnetic ratio');

  for (const exp of ['HSQC', 'HSQC-ME', 'HMQC', 'HMBC', 'H2BC', 'COSY', 'TOCSY', 'NOESY', 'ROESY', '1,1-ADEQUATE', 'INADEQUATE', 'DOSY']) {
    assert.ok(EXPERIMENT_2D_META[exp], `Missing 2D experiment metadata for ${exp}`);
  }
  assert.deepEqual(EXPERIMENT_2D_META.H2BC.bondRange, [2, 2]);
  assert.match(EXPERIMENT_2D_META.ROESY.phaseConvention.en, /ALWAYS OPPOSITE/i);

  // 19F–13C CF3 quartet coupling (1J_CF = 272 Hz, shift = -62.5 ppm)
  const cf3 = analyzeMultinucleusCoupling({
    nucleus: '19F',
    coupledNucleus: '13C',
    observedJHz: 272,
    shiftPpm: -62.5,
    nEquivalentSpins: 3,
  });
  assert.equal(cf3.couplingMatches[0].couplingType, '1J_CF');
  assert.equal(cf3.splitting.multiplicity, 'q');
  assert.ok(cf3.shiftMatches.some(m => /CF3/i.test(m.label.en)));

  // 31P–1H phosphonate (2J_HP = 12 Hz, shift = +24 ppm)
  const phos = analyzeMultinucleusCoupling({
    nucleus: '31P',
    coupledNucleus: '1H',
    observedJHz: 12,
    shiftPpm: 24,
    nEquivalentSpins: 1,
  });
  assert.ok(phos.couplingMatches.some(m => m.couplingType === '2J_HP'));
  assert.ok(phos.shiftMatches.some(m => /phosphonate/i.test(m.label.en)));
});

test('analyzeDOSY cleanly separates a 2-component mixture and computes Stokes-Einstein radii & MW estimates', () => {
  // Component 1 (small molecule, MW ~150 Da, fast diffusion): logD ≈ -8.85 (D ≈ 1.41e-9 m^2/s)
  // Component 2 (larger oligomeric/macromolecule, MW ~1500 Da, slower): logD ≈ -9.45 (D ≈ 3.55e-10 m^2/s)
  const peaks = [
    { id: 'p1', ppm: 7.42, logD: -8.84 },
    { id: 'p2', ppm: 7.05, logD: -8.86 },
    { id: 'p3', ppm: 3.97, logD: -8.85 },
    { id: 'p4', ppm: 5.15, logD: -9.44 },
    { id: 'p5', ppm: 3.62, logD: -9.46 },
    { id: 'p6', ppm: 1.25, logD: -9.45 },
  ];

  const dosy = analyzeDOSY(peaks, { solvent: 'CDCl3', tempK: 298.15 });
  assert.equal(dosy.resolvedCount, 2);
  assert.equal(dosy.resolved, true);
  assert.equal(dosy.components.length, 2);

  const [small, large] = dosy.components;
  assert.equal(small.peakCount, 3);
  assert.equal(large.peakCount, 3);
  assert.deepEqual(small.peaks.map(p => p.id).sort(), ['p1', 'p2', 'p3']);
  assert.deepEqual(large.peaks.map(p => p.id).sort(), ['p4', 'p5', 'p6']);

  // Stokes-Einstein physical sanity: r_H ratio = D_small / D_large = 10^(0.60) ≈ 3.981
  assert.ok(Math.abs(large.relativeRadius - Math.pow(10, 0.6)) < 0.05);
  assert.ok(small.hydrodynamicRadiusA > 2.0 && small.hydrodynamicRadiusA < 5.0);
  assert.ok(large.estimatedMW_Da > small.estimatedMW_Da * 5);
  assert.equal(large.mwEstimated, true);
  assert.equal(dosy.provenance.derived, true);

  // Edge cases: empty input, NaN values, and external calibrant MW scaling
  const emptyDosy = analyzeDOSY([{ id: 'bad', ppm: 1.0, logD: NaN }], {});
  assert.equal(emptyDosy.resolvedCount, 0);
  assert.deepEqual(emptyDosy.components, []);

  const calDosy = analyzeDOSY(
    [
      { id: 'ref', ppm: 7.26, D: 1.4e-9 },
      { id: 'big', ppm: 3.5, D: 3.5e-10 },
    ],
    { solvent: 'CDCl3', reference: { D: 1.4e-9, mw: 152.15 } }
  );
  assert.equal(calDosy.resolvedCount, 2);
  assert.ok(Math.abs(calDosy.components[0].estimatedMW_Da - 152.15) < 0.2);
  assert.ok(calDosy.components[1].estimatedMW_Da > 1500);
});

test('v3 showcase & edge-case resilience: 4-fluorobenzoic acid regioisomers, NOE numeric phase/bounds, empty/NaN/CH4 inputs', () => {
  // 1) 4-fluorobenzoic acid vs 3-F vs 2-F (PMC10096038 measured shifts & J_CF ladder)
  const ringBonds = [
    { a: 'C1', b: 'C2', order: 2 },
    { a: 'C2', b: 'C3' },
    { a: 'C3', b: 'C4', order: 2 },
    { a: 'C4', b: 'C5' },
    { a: 'C5', b: 'C6', order: 2 },
    { a: 'C6', b: 'C1' },
    { a: 'C1', b: 'C7' },
  ];
  const baseAtoms = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6'].map(id => ({ id, label: '' })).concat({ id: 'C7', label: 'COOH' });
  const f4 = { atoms: [...baseAtoms, { id: 'F4', label: 'F' }], bonds: [...ringBonds, { a: 'C4', b: 'F4' }] };
  const f3 = { atoms: [...baseAtoms, { id: 'F3', label: 'F' }], bonds: [...ringBonds, { a: 'C3', b: 'F3' }] };
  const f2 = { atoms: [...baseAtoms, { id: 'F2', label: 'F' }], bonds: [...ringBonds, { a: 'C2', b: 'F2' }] };

  const dp4F = scoreCandidatesDP4Plus(
    [
      { id: '4-F', name: '4-fluorobenzoic acid', molecule: f4 },
      { id: '3-F', name: '3-fluorobenzoic acid', molecule: f3 },
      { id: '2-F', name: '2-fluorobenzoic acid', molecule: f2 },
    ],
    {
      c13: [166.9, 165.4, 132.7, 132.7, 127.9, 116.2, 116.2],
      h1: [8.0, 8.0, 7.32, 7.32],
    }
  );
  assert.equal(dp4F.winner.id, '4-F');
  assert.ok(dp4F.winner.DP4plus_prob > 95);
  assert.ok(Math.abs(dp4F.totals.DP4plus_prob - 100) < 1e-6);

  // Full 1J/2J/3J/4J_CF coupling ladder recognition
  const jLadder = [
    [249.0, '1J_CF'],
    [21.9, '2J_CF'],
    [9.4, '3J_CF'],
    [2.8, '4J_CF'],
  ];
  for (const [jHz, expected] of jLadder) {
    const res = analyzeMultinucleusCoupling({ nucleus: '19F', coupledNucleus: '13C', observedJHz: jHz, shiftPpm: -106.9 });
    assert.equal(res.couplingMatches[0].couplingType, expected, `Expected ${expected} for J=${jHz} Hz`);
    assert.ok(res.shiftMatches.some(m => /Aryl fluoride/i.test(m.label.en)));
  }

  // 2) Numeric phase (-1/+1) and explicit bounds ([lo, hi]) interop for SPEC.noe_restraints
  const noeInterop = estimateNOEDistances([
    { from: 'H1', to: 'H3', bounds: [2.1, 2.8], kind: 'ROESY', phase: -1 },
    { from: 'H2', to: 'H4', strength: 'medium', kind: 'ROESY', phase: 1 },
    { from: 'H5', to: 'H6', intensity: NaN },
    { from: 'H7', to: 'H8', intensity: -10 },
  ]);
  assert.equal(noeInterop.restraints[0].mode, 'explicit-bounds');
  assert.deepEqual([noeInterop.restraints[0].lowerA, noeInterop.restraints[0].upperA], [2.1, 2.8]);
  assert.equal(noeInterop.restraints[0].phaseInterpretation.type, 'ROE');
  assert.equal(noeInterop.restraints[1].phaseInterpretation.type, 'EXSY-or-COSY-artifact');
  assert.equal(noeInterop.restraints[2].mode, 'unresolved');
  assert.equal(noeInterop.restraints[3].mode, 'unresolved');

  // 3) Defensive handling of empty/null/CH4/NaN inputs
  assert.equal(predictAtomShifts(null).c13.length, 0);
  const ch4 = predictAtomShifts({ atoms: [{ id: 'C1', label: 'CH4' }], bonds: [] });
  assert.equal(ch4.atoms.C1.c13.shift, -2.3);
  assert.equal(ch4.atoms.C1.h1.shift, 0.23);
  assert.equal(compareShiftsToMolecule(null, null).c13.n, 0);
  assert.equal(scoreCandidatesDP4Plus([], {}).winner, null);
  assert.equal(diagnoseFuzzyCorrelations(null, []).satisfactionRate, 0);
  assert.equal(analyzeStereochemistry({}).preferred, 'ambiguous');
  assert.equal(analyzeDOSY([]).resolvedCount, 0);
});

test('Verifier regression suite: stereo:aromatic H-counts, negative-slope DP4/sDP4+ guard, and extreme-tail Student-t continuity', () => {
  // 1) Phenol & fused naphthalene with V2000-style stereo:'aromatic' (omitted order / order:4)
  const phenolArom = {
    atoms: [
      { id: 'C1', label: '' },
      { id: 'C2', label: '' },
      { id: 'C3', label: '' },
      { id: 'C4', label: '' },
      { id: 'C5', label: '' },
      { id: 'C6', label: '' },
      { id: 'O1', label: 'OH' },
    ],
    bonds: [
      { a: 'C1', b: 'C2', stereo: 'aromatic' },
      { a: 'C2', b: 'C3', stereo: 'aromatic' },
      { a: 'C3', b: 'C4', stereo: 'aromatic' },
      { a: 'C4', b: 'C5', stereo: 'aromatic' },
      { a: 'C5', b: 'C6', stereo: 'aromatic' },
      { a: 'C6', b: 'C1', stereo: 'aromatic' },
      { a: 'C1', b: 'O1', order: 1 },
    ],
  };
  const predPhenol = predictAtomShifts(phenolArom);
  assert.equal(predPhenol.atoms.C1.hCount, 0, 'Quaternary ipso C1-OH must have hCount = 0');
  assert.equal(predPhenol.atoms.C1.c13.carbonType, 'C');
  assert.equal(predPhenol.atoms.C1.h1, null, 'Quaternary ipso C1-OH must not get a bogus 1H prediction');
  for (const cid of ['C2', 'C3', 'C4', 'C5', 'C6']) {
    assert.equal(predPhenol.atoms[cid].hCount, 1, `Aromatic CH ${cid} must have hCount = 1`);
    assert.equal(predPhenol.atoms[cid].c13.carbonType, 'CH');
    assert.ok(predPhenol.atoms[cid].h1 && predPhenol.atoms[cid].h1.shift > 6.5 && predPhenol.atoms[cid].h1.shift < 7.6);
  }
  // HSQC on quaternary C1 with stereo:'aromatic' must be flagged as conflict!
  const hsqcDiag = diagnoseFuzzyCorrelations(phenolArom, [{ from: 'C1', to: 'C1', kind: 'hsqc' }]);
  assert.equal(hsqcDiag.diagnostics[0].status, 'conflict');

  // Fused bridgehead (naphthalene with order:4 aromatic bonds) -> bridgeheads must have hCount === 0 (not -0 or 1)
  const naph = {
    atoms: ['C1', 'C2', 'C3', 'C4', 'C4a', 'C5', 'C6', 'C7', 'C8', 'C8a'].map(id => ({ id, label: '' })),
    bonds: [
      ['C1', 'C2'], ['C2', 'C3'], ['C3', 'C4'], ['C4', 'C4a'], ['C4a', 'C8a'], ['C8a', 'C1'],
      ['C4a', 'C5'], ['C5', 'C6'], ['C6', 'C7'], ['C7', 'C8'], ['C8', 'C8a'],
    ].map(([a, b]) => ({ a, b, order: 4 })),
  };
  const predNaph = predictAtomShifts(naph);
  assert.equal(predNaph.atoms.C4a.hCount, 0);
  assert.equal(Object.is(predNaph.atoms.C4a.hCount, -0), false);
  assert.equal(predNaph.atoms.C8a.hCount, 0);
  assert.equal(predNaph.atoms.C1.hCount, 1);

  // 2) Negative-slope assigned spectrum must NEVER invert and beat a noisy true candidate in DP4 / sDP4+
  const obsAssigned = { c13: { C1: 190, C2: 150, C3: 110, C4: 50, C5: 20 } };
  const negSlopeTest = scoreCandidatesDP4Plus(
    [
      { id: 'noisy-true', predicted13C: { C1: 192.5, C2: 147.8, C3: 112.4, C4: 48.2, C5: 21.9 } },
      { id: 'inverted-wrong', predicted13C: { C1: 10, C2: 50, C3: 90, C4: 150, C5: 180 } },
    ],
    obsAssigned
  );
  const trueCand = negSlopeTest.candidates.find(c => c.id === 'noisy-true');
  const invCand = negSlopeTest.candidates.find(c => c.id === 'inverted-wrong');
  assert.equal(negSlopeTest.winner.id, 'noisy-true');
  assert.ok(trueCand.DP4_prob > 99, `True candidate must dominate DP4 (got ${trueCand.DP4_prob}%)`);
  assert.ok(trueCand.sDP4plus_prob > 99, `True candidate must dominate sDP4+ (got ${trueCand.sDP4plus_prob}%)`);
  assert.ok(invCand.DP4_prob < 1 && invCand.sDP4plus_prob < 1);

  // 3) Extreme-tail Student-t continuity right across the p = 1e-250 transition (nu = 11.38, sigma = 2.306)
  // Crossing occurs at x_crit ≈ 2.7579e22: xLo = 2.7e22 stays in regularizedBeta branch (p > 1e-250),
  // xHi = 2.8e22 enters the asymptotic log-tail branch (p <= 1e-250).
  const xLo = 2.7e22 * 2.306;
  const xHi = 2.8e22 * 2.306;
  const tailTest = scoreCandidatesDP4Plus(
    [
      { id: 'just-inside', predicted13C: { C1: xLo } },
      { id: 'just-beyond', predicted13C: { C1: xHi } },
    ],
    { c13: { C1: 0 } }
  );
  const pIn = tailTest.candidates[0].DP4_prob;
  const pOut = tailTest.candidates[1].DP4_prob;
  const expectedPIn = (100 * 1) / (1 + Math.pow(2.7 / 2.8, 11.38)); // 60.2055...%
  assert.ok(Math.abs(pIn - expectedPIn) < 1e-4, `Tail crossover must be continuous (expected ${expectedPIn.toFixed(4)}%, got ${pIn.toFixed(4)}%)`);
  assert.ok(Math.abs(pIn + pOut - 100) < 1e-9);

  // 4) Exchangeable OH/NH/COOH protons use relaxed tolerances (warnTol=1.5, conflictTol=2.5, maxHeatRef=3.0)
  const fba = loadExample('4-fluorobenzoic-acid');
  const cmpFba = compareShiftsToMolecule(fba.molecule, {
    c13: { C7: 166.9, C4: 165.4, C2: 132.7, C6: 132.7, C1: 127.9, C3: 116.2, C5: 116.2 },
    h1: { C7: 13.06, C2: 8.0, C6: 8.0, C3: 7.315, C5: 7.315 },
  });
  const c7Row = cmpFba.h1.atoms.find(a => a.atomId === 'C7');
  assert.equal(c7Row.exchangeable, true);
  assert.notEqual(c7Row.status, 'conflict');
  assert.notEqual(cmpFba.perAtomHeatmap.C7.status, 'conflict');

  const cmpExtreme = compareShiftsToMolecule(fba.molecule, { h1: { C7: 15.5 } });
  assert.equal(cmpExtreme.h1.atoms[0].status, 'conflict');
});

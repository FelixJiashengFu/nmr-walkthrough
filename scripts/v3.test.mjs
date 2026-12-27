import test from 'node:test';
import assert from 'node:assert/strict';
import { mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { spawn, spawnSync } from 'node:child_process';
import { request } from 'node:http';
import { once } from 'node:events';

import { audit, build, validate } from '../lib/build.mjs';
import { chemistry } from '../lib/chemistry.mjs';
import { exportNMRiumJSON, exportSpec } from '../lib/exporters.mjs';
import { importNMRFile, parseBruker1r, parseJeolJDF, parseNMRiumJSON } from '../lib/importers.mjs';

const root = fileURLToPath(new URL('../', import.meta.url));
const server = join(root, 'server.mjs');
const load = name => JSON.parse(readFileSync(join(root, 'examples', `${name}.json`), 'utf8'));

function makeBruker1rBase64(ints) {
  const buf = Buffer.alloc(ints.length * 4);
  ints.forEach((v, i) => buf.writeInt32LE(v, i * 4));
  return buf.toString('base64');
}

function makeJeolJdfBase64(reValues) {
  const buf = Buffer.alloc(1360 + reValues.length * 8);
  buf.write('JEOL.NMR', 0, 'ascii');
  buf.writeUInt8(1, 8); // little-endian data
  buf.writeUInt8(1, 9);
  buf.writeUInt8(1, 12); // 1D
  buf.writeUInt8(1, 13);
  buf.writeUInt8(1, 14); // float64 + 1D
  buf.writeUInt8(1, 24); // real
  buf.writeUInt8(26, 33); // ppm
  buf.write('Test JEOL 19F', 48, 'ascii');
  buf.writeUInt32BE(reValues.length, 176);
  buf.writeDoubleBE(-100, 272);
  buf.writeDoubleBE(-120, 336);
  buf.write('19F', 808, 'ascii');
  buf.writeDoubleBE(376.498, 1064);
  buf.writeUInt32BE(1360, 1284);
  buf.writeUInt32BE(0, 1288);
  buf.writeUInt32BE(reValues.length * 8, 1292);
  reValues.forEach((v, i) => buf.writeDoubleLE(v, 1360 + i * 8));
  return buf.toString('base64');
}

// ---------- 1. New 4-Fluorobenzoic Acid Showcase & Enriched Existing Examples ----------

test('4-fluorobenzoic-acid.json passes strict validation, 16/16 measured provenance, chemistry, and build', () => {
  const spec = load('4-fluorobenzoic-acid');
  const v = validate(spec, { strict: true });
  assert.deepEqual(v.errors, []);
  assert.deepEqual(v.warnings, []);
  assert.equal(v.chemistry.dbe, 5);
  assert.equal(v.chemistry.carbonOrbits, 4); // 4 single-center ring orbits (C1, C2/6, C3/5, C4) + condensed COOH = 5 signals

  const a = audit(spec);
  assert.equal(a.rows.length, 16);
  assert.equal(a.summary.measured, 16);
  assert.equal(a.summary.unmatched, 0);
  assert.equal(a.summary.estimate, 0);
  assert.equal(a.summary.expected, 0);

  const { html, warnings } = build(spec, { strict: true, format: 'standalone' });
  assert.deepEqual(warnings, []);
  assert.match(html, /<!doctype html>/);
  assert.doesNotThrow(() => new Function(html.match(/<script>([\s\S]*?)<\/script>/)[1]));
});

test('Enriched existing examples (vanillin, ethyl-crotonate, pulegone) stay 100% strict-clean', () => {
  for (const name of ['vanillin', 'ethyl-crotonate', 'pulegone']) {
    const spec = load(name);
    assert.ok(Array.isArray(spec.candidates) && spec.candidates.length >= 2, `${name} has candidates`);
    assert.ok(spec.candidates.every(c => c.provenance?.predicted === true));
    const v = validate(spec, { strict: true });
    assert.deepEqual(v.errors, [], `${name} errors`);
    assert.deepEqual(v.warnings, [], `${name} warnings`);
    assert.equal(audit(spec).summary.unmatched, 0, `${name} unmatched`);
  }
});

// ---------- 2. v3.0 Schema, Provenance & Chemistry Guards ----------

test('validate.mjs enforces FID_UNSOURCED and CANDIDATE_PREDICTION_UNTAGGED and accepts modern 2D & multi-nucleus', () => {
  // FID without src or simulated: true -> FID_UNSOURCED error
  const sFid = load('4-fluorobenzoic-acid');
  sFid.spectra[0].fid = { re: [1, 0.5, 0.25, 0.1], im: [0, 0.1, -0.1, 0.05], swHz: 6000 };
  const badFid = validate(sFid);
  assert.ok(badFid.diagnostics.some(d => d.code === 'FID_UNSOURCED' && d.severity === 'error'));

  // Marking simulated: true clears FID_UNSOURCED
  sFid.spectra[0].fid.simulated = true;
  assert.equal(validate(sFid, { strict: true }).errors.length, 0);

  // Or citing a known src clears FID_UNSOURCED
  delete sFid.spectra[0].fid.simulated;
  sFid.spectra[0].fid.src = 'xu2023';
  assert.equal(validate(sFid, { strict: true }).errors.length, 0);

  // Candidate with predicted13C lacking provenance.predicted: true warns
  const sCand = load('4-fluorobenzoic-acid');
  sCand.candidates[0].predicted13C = { C1: 128.0 };
  delete sCand.candidates[0].provenance;
  assert.ok(validate(sCand).diagnostics.some(d => d.code === 'CANDIDATE_PREDICTION_UNTAGGED'));

  // 1,1-ADEQUATE, INADEQUATE (doubleQuantum), DOSY, 11B/29Si/2H frequency ratios, and H2BC/INADEQUATE arrows
  const modernSpec = {
    title: { zh: '现代多维与多核测试', en: 'Modern 2D & Multi-Nucleus Test' },
    formula: 'C2H6O',
    sources: [
      {
        id: 'src1',
        label: 'Modern test (500 MHz)',
        covers: {
          zh: '1H (500 MHz): 3.65, 1.20; 13C (125 MHz): 58.0, 18.2; 11B (160 MHz): 12.0; 29Si (99 MHz): 0.0; 2H (77 MHz): 7.26; 1,1-ADEQUATE; INADEQUATE; DOSY; HSQC-ME; DQF-COSY',
          en: '1H (500 MHz): 3.65, 1.20; 13C (125 MHz): 58.0, 18.2; 11B (160 MHz): 12.0; 29Si (99 MHz): 0.0; 2H (77 MHz): 7.26; 1,1-ADEQUATE; INADEQUATE; DOSY; HSQC-ME; DQF-COSY',
        },
        correlations: {
          '1,1-ADEQUATE': [[3.65, 18.2]],
        },
      },
    ],
    molecule: {
      atoms: [
        { id: 'C1', x: 0, y: 0, label: 'CH3' },
        { id: 'C2', x: 1, y: 0, label: 'CH2' },
        { id: 'O1', x: 2, y: 0, label: 'OH' },
      ],
      bonds: [
        { a: 'C1', b: 'C2' },
        { a: 'C2', b: 'O1' },
      ],
    },
    spectra: [
      { id: 'h1', kind: '1d', nucleus: '1H', mhz: 500, range: [5, 0], peaks: [{ id: 'p1', ppm: 3.65 }, { id: 'p2', ppm: 1.2 }] },
      { id: 'c13', kind: '1d', nucleus: '13C', mhz: 125, range: [80, 0], peaks: [{ id: 'c1', ppm: 58.0 }, { id: 'c2', ppm: 18.2 }] },
      { id: 'b11', kind: '1d', nucleus: '11B', mhz: 160, range: [30, -10], peaks: [{ id: 'b1', ppm: 12.0 }] },
      { id: 'si29', kind: '1d', nucleus: '29Si', mhz: 99, range: [20, -20], peaks: [{ id: 'si1', ppm: 0.0 }] },
      { id: 'd2', kind: '1d', nucleus: '2H', mhz: 77, range: [10, 0], peaks: [{ id: 'd1', ppm: 7.26 }] },
      {
        id: 'adeq',
        kind: '2d',
        type: '1,1-ADEQUATE',
        x: { nucleus: '1H', range: [5, 0], ref: 'h1' },
        y: { nucleus: '13C', range: [80, 0], ref: 'c13' },
        peaks: [{ id: 'a1', x: 3.65, y: 18.2 }],
      },
      {
        id: 'inad',
        kind: '2d',
        type: 'INADEQUATE',
        doubleQuantum: true,
        x: { nucleus: '13C', range: [80, 0], ref: 'c13' },
        y: { nucleus: '13C', range: [100, 50] },
        peaks: [{ id: 'in1', x: 58.0, y: 76.2 }], // DQ F1 = 58.0 + 18.2 = 76.2 (must NOT fail 1D projection!)
      },
      {
        id: 'dosy1',
        kind: '2d',
        type: 'DOSY',
        x: { nucleus: '1H', range: [5, 0], ref: 'h1' },
        y: { nucleus: 'logD', range: [-8.5, -10.5] },
        peaks: [{ id: 'do1', x: 3.65, y: -9.12 }],
      },
    ],
    steps: [
      {
        title: { zh: '步 1', en: 'Step 1' },
        text: { zh: '观察', en: 'Observe' },
        so: { zh: '结论', en: 'Conclude' },
        arrows: [{ from: 'C1', to: 'C2', kind: 'inadequate' }],
        assign: { p1: 'H-2', p2: 'H-1', c1: 'C-2', c2: 'C-1', b1: 'B', si1: 'Si', d1: 'D' },
        final: true,
      },
    ],
  };
  const vMod = validate(modernSpec);
  assert.deepEqual(vMod.errors, []);
  const chemMod = chemistry(modernSpec);
  assert.equal(chemMod.some(w => w.code === 'CROSS_PEAK_PROJECTION_MISS'), false);
  assert.equal(chemMod.some(w => w.code === 'CC_PATH_INVALID'), false);
  assert.equal(audit(modernSpec).summary.unmatched, 0);

  // Invalid 2-bond INADEQUATE arrow (C1 -> O1) triggers CC_PATH_INVALID
  modernSpec.steps[0].arrows.push({ from: 'C1', to: 'O1', kind: 'inadequate' });
  assert.ok(chemistry(modernSpec).some(w => w.code === 'CC_PATH_INVALID'));
});

// ---------- 3. Unified Exporters & File Importers ----------

test('exportSpec supports all v3 publication & FAIR formats and importNMRFile handles binary & .nmrium files', t => {
  const van = load('vanillin');
  assert.match(exportSpec(van, 'acs'), /¹H NMR \(500 MHz, CDCl₃\)/);
  assert.match(exportSpec(van, 'rsc'), /δH \(500 MHz, CDCl3\)/);
  assert.match(exportSpec(van, 'angewandte'), /δ = .* ppm\./);
  assert.match(exportSpec(van, 'markdown-exp'), /\*\*¹H NMR\*\*/);
  assert.match(exportSpec(van, 'latex-exp'), /\\mathrm\{H\}/);
  assert.match(exportSpec(van, 'html-exp'), /<sup>1<\/sup>H NMR/);
  assert.equal(JSON.parse(exportSpec(van, 'nmrium')).version, 4);
  assert.equal(JSON.parse(exportSpec(van, 'quiz')).quiz.mode, 'blind');

  const dir = mkdtempSync(join(tmpdir(), 'nmr-imp-v3-'));
  t.after(() => rmSync(dir, { recursive: true, force: true }));

  // .nmrium file
  const nmriumPath = join(dir, 'vanillin.nmrium');
  writeFileSync(nmriumPath, exportNMRiumJSON(van, { stringify: true }));
  const impNmrium = importNMRFile(nmriumPath);
  assert.equal(impNmrium.format, 'nmrium');
  assert.equal(impNmrium.spectra.length, van.spectra.length);

  // JEOL .jdf file
  const jdfPath = join(dir, 'sample.jdf');
  writeFileSync(jdfPath, Buffer.from(makeJeolJdfBase64([1, 5, 2]), 'base64'));
  const impJdf = importNMRFile(jdfPath);
  assert.equal(impJdf.format, 'jeol-jdf');
  assert.equal(impJdf.nucleus, '19F');

  // Bruker directory
  const bDir = join(dir, 'bruker_exp');
  mkdirSync(join(bDir, 'pdata', '1'), { recursive: true });
  writeFileSync(join(bDir, 'acqus'), '##$NUC1= <1H>\n##$SOLVENT= <CDCl3>\n##$SFO1= 500.13\n##$SW_h= 6000\n##$TD= 8\n');
  writeFileSync(join(bDir, 'pdata', '1', 'procs'), '##$BYTORDP= 0\n##$DTYPP= 0\n##$NC_proc= -4\n##$OFFSET= 10.0\n##$SW_p= 5000\n##$SF= 500\n##$SI= 4\n');
  writeFileSync(join(bDir, 'pdata', '1', '1r'), Buffer.from(makeBruker1rBase64([16, 160, 80, 32]), 'base64'));
  const impBruker = importNMRFile(bDir);
  assert.equal(impBruker.format, 'bruker');
  assert.deepEqual([...impBruker.processed.intensity], [1, 10, 5, 2]);
});

// ---------- 4. MCP Stdio Server (All 10 Tools + CLI --verify / --export / --analyze) ----------

test('MCP stdio serves all 10 v3.0 tools (verify_nmr_structure, export_nmr_publication, binary import, DSP/chem actions) and CLI --verify', t => {
  const dir = mkdtempSync(join(tmpdir(), 'nmr-mcp-v3-'));
  t.after(() => rmSync(dir, { recursive: true, force: true }));
  const fba = load('4-fluorobenzoic-acid');
  const van = load('vanillin');

  const calls = [
    { jsonrpc: '2.0', id: 1, method: 'initialize', params: {} },
    { jsonrpc: '2.0', id: 2, method: 'tools/list' },
    {
      jsonrpc: '2.0',
      id: 3,
      method: 'tools/call',
      params: { name: 'verify_nmr_structure', arguments: { spec: fba } },
    },
    {
      jsonrpc: '2.0',
      id: 4,
      method: 'tools/call',
      params: { name: 'export_nmr_publication', arguments: { spec: van, format: 'acs' } },
    },
    {
      jsonrpc: '2.0',
      id: 5,
      method: 'tools/call',
      params: { name: 'export_nmr_publication', arguments: { spec: van, format: 'quiz' } },
    },
    {
      jsonrpc: '2.0',
      id: 6,
      method: 'tools/call',
      params: {
        name: 'import_nmr_file',
        arguments: {
          format: 'jeol-jdf',
          filename: 'fluoride.jdf',
          content_base64: makeJeolJdfBase64([0.5, 9.0, 0.5]),
        },
      },
    },
    {
      jsonrpc: '2.0',
      id: 7,
      method: 'tools/call',
      params: {
        name: 'import_nmr_file',
        arguments: {
          files: {
            acqus: '##$NUC1= <1H>\n##$SFO1= 500\n##$SW_h= 5000\n',
            procs: '##$BYTORDP= 0\n##$DTYPP= 0\n##$NC_proc= -4\n##$OFFSET= 10\n##$SW_p= 5000\n##$SF= 500\n##$SI= 4\n',
            '1r': makeBruker1rBase64([16, 320, 64, 16]),
          },
        },
      },
    },
    {
      jsonrpc: '2.0',
      id: 8,
      method: 'tools/call',
      params: {
        name: 'analyze_nmr_signals',
        arguments: {
          action: 'dnmr_exchange',
          params: { sites: [{ ppm: 3.0, pop: 0.5 }, { ppm: 2.8, pop: 0.5 }], tempK: 298, deltaG_kJmol: 75, bfMHz: 400 },
        },
      },
    },
    {
      jsonrpc: '2.0',
      id: 9,
      method: 'tools/call',
      params: {
        name: 'analyze_nmr_signals',
        arguments: {
          action: 'multinucleus_info',
          params: { nucleus: '19F', coupledNucleus: '13C', observedJHz: 249.0, shiftPpm: -106.9 },
        },
      },
    },
    {
      jsonrpc: '2.0',
      id: 10,
      method: 'tools/call',
      params: {
        name: 'analyze_nmr_signals',
        arguments: {
          action: 'stereo_verify',
          params: { mode: 'alkene', jHz: 15.5 },
        },
      },
    },
  ];

  const r = spawnSync(process.execPath, [server], {
    input: calls.map(c => JSON.stringify(c)).join('\n') + '\n',
    encoding: 'utf8',
  });
  assert.equal(r.status, 0, r.stderr);
  const res = r.stdout.trim().split('\n').map(l => JSON.parse(l));
  assert.equal(res[0].result.serverInfo.version, '3.0.0');
  assert.equal(res[1].result.tools.length, 10);

  // verify_nmr_structure on 4-fluorobenzoic acid
  const ver = JSON.parse(res[2].result.content[0].text);
  assert.equal(ver.provenance.predicted, true);
  assert.equal(ver.provenance.measured, false);
  assert.equal(ver.dp4.winner.id, 'para_4f');
  assert.ok(ver.dp4.winner.DP4plus_prob > 95);

  // export_nmr_publication (ACS & Quiz)
  const expAcs = JSON.parse(res[3].result.content[0].text);
  assert.match(expAcs.text, /¹H NMR \(500 MHz, CDCl₃\)/);
  const expQuiz = JSON.parse(res[4].result.content[0].text);
  const quizPack = JSON.parse(expQuiz.content);
  assert.equal(quizPack.quiz.mode, 'blind');
  assert.equal(JSON.stringify(quizPack.quiz).toLowerCase().includes('vanillin'), false);

  // Binary JEOL .jdf via content_base64 (TypedArrays serialized as JSON arrays!)
  const impJdf = JSON.parse(res[5].result.content[0].text);
  assert.equal(impJdf.format, 'jeol-jdf');
  assert.ok(Array.isArray(impJdf.re));
  assert.deepEqual(impJdf.re, [0.5, 9, 0.5]);

  // Multi-file Bruker dataset via files map
  const impBr = JSON.parse(res[6].result.content[0].text);
  assert.equal(impBr.format, 'bruker');
  assert.deepEqual(impBr.processed.intensity, [1, 20, 4, 1]);

  // DNMR, multi-nucleus, stereo_verify
  const dnmr = JSON.parse(res[7].result.content[0].text);
  assert.equal(dnmr.provenance.simulated, true);
  assert.ok(Array.isArray(dnmr.ppm));
  const multi = JSON.parse(res[8].result.content[0].text);
  assert.equal(multi.nucleus, '19F');
  assert.ok(multi.couplingMatches.length > 0);
  const stereo = JSON.parse(res[9].result.content[0].text);
  assert.equal(stereo.preferred, 'E');

  // CLI --verify & --export acs
  const cliVer = spawnSync(process.execPath, [server, '--verify', join(root, 'examples/4-fluorobenzoic-acid.json')], {
    encoding: 'utf8',
  });
  assert.equal(cliVer.status, 0);
  assert.equal(JSON.parse(cliVer.stdout).dp4.winner.id, 'para_4f');

  const outAcs = join(dir, 'fba.txt');
  const cliExp = spawnSync(process.execPath, [server, '--export', 'acs', join(root, 'examples/4-fluorobenzoic-acid.json'), outAcs], {
    encoding: 'utf8',
  });
  assert.equal(cliExp.status, 0);
  assert.match(readFileSync(outAcs, 'utf8'), /¹⁹F NMR \(376 MHz, DMSO-d₆\) δ -106\.9 \(s\)\./);
});

// ---------- 5. All Studio Pro v3.0 HTTP Routes ----------

test('Studio Pro HTTP server serves examples, strict audit, binary import, verify, DSP, and 14-format export routes', async t => {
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
    const timer = setTimeout(() => reject(new Error('Studio Pro startup timeout')), 8000);
    srv.stderr.on('data', d => {
      const m = d.toString().match(/http:\/\/127\.0\.0\.1:\d+\//);
      if (m) {
        clearTimeout(timer);
        resolve(m[0]);
      }
    });
  });

  const callHttp = (method, path, payload = null) =>
    new Promise((resolve, reject) => {
      const body = payload ? JSON.stringify(payload) : null;
      const req = request(
        baseUrl + path.replace(/^\//, ''),
        {
          method,
          headers: body ? { 'Content-Type': 'application/json', 'Content-Length': Buffer.byteLength(body) } : {},
        },
        res => {
          const chunks = [];
          res.on('data', c => chunks.push(c));
          res.on('end', () => resolve([res.statusCode, Buffer.concat(chunks).toString('utf8')]));
        }
      );
      req.on('error', reject);
      if (body) req.write(body);
      req.end();
    });

  // 1) GET /api/examples & /api/example?name=4-fluorobenzoic-acid (+ traversal rejection)
  const [stEx, exText] = await callHttp('GET', '/api/examples');
  assert.equal(stEx, 200);
  const exList = JSON.parse(exText).examples;
  assert.ok(exList.some(e => e.name === '4-fluorobenzoic-acid'));

  const [stLoad, loadText] = await callHttp('GET', '/api/example?name=4-fluorobenzoic-acid');
  assert.equal(stLoad, 200);
  const fbaSpec = JSON.parse(loadText).spec;
  assert.equal(fbaSpec.formula, 'C7H5FO2');

  const [stBadName] = await callHttp('GET', '/api/example?name=../package');
  assert.equal(stBadName, 400);

  // 2) POST /api/audit-strict
  const [stAudit, auditText] = await callHttp('POST', '/api/audit-strict', { spec: fbaSpec });
  assert.equal(stAudit, 200);
  const auditObj = JSON.parse(auditText);
  assert.equal(auditObj.ok, true);
  assert.equal(auditObj.errors.length, 0);
  assert.equal(auditObj.warnings.length, 0);
  assert.equal(auditObj.audit.summary.measured, 16);
  assert.ok(auditObj.difficulty.stars >= 1);

  // 3) POST /api/import-binary & POST /api/import
  const [stImp, impText] = await callHttp('POST', '/api/import-binary', {
    files: {
      acqus: '##$NUC1= <1H>\n##$SFO1= 500\n##$SW_h= 5000\n',
      procs: '##$BYTORDP= 0\n##$DTYPP= 0\n##$NC_proc= -4\n##$OFFSET= 10\n##$SW_p= 5000\n##$SF= 500\n##$SI= 4\n',
      '1r': makeBruker1rBase64([16, 160, 48, 16]),
    },
  });
  assert.equal(stImp, 200);
  const impObj = JSON.parse(impText);
  assert.equal(impObj.ok, true);
  assert.deepEqual(impObj.result.processed.intensity, [1, 10, 3, 1]);

  // 4) POST /api/smiles
  const [stSmi, smiText] = await callHttp('POST', '/api/smiles', { smiles: 'O=C(O)c1ccc(F)cc1' });
  assert.equal(stSmi, 200);
  assert.equal(JSON.parse(smiText).molecule.atoms.length, 10);

  // 5) POST /api/verify
  const [stVer, verText] = await callHttp('POST', '/api/verify', { spec: fbaSpec });
  assert.equal(stVer, 200);
  const verObj = JSON.parse(verText);
  assert.equal(verObj.ok, true);
  assert.equal(verObj.provenance.predicted, true);
  assert.equal(verObj.dp4.winner.id, 'para_4f');

  // 6) POST /api/dsp (synthesize_fid -> process_fid + lttbTrace, and dnmr)
  const [stSyn, synText] = await callHttp('POST', '/api/dsp', {
    action: 'synthesize_fid',
    payload: { peaks: [{ ppm: 7.26, intensity: 1, lwHz: 2 }], swHz: 4000, sfo1: 400, o1p: 5, nPoints: 256 },
  });
  assert.equal(stSyn, 200);
  const synObj = JSON.parse(synText);
  assert.equal(synObj.ok, true);
  assert.equal(synObj.result.provenance.simulated, true);
  assert.ok(Array.isArray(synObj.result.re));

  const [stProc, procText] = await callHttp('POST', '/api/dsp', {
    action: 'process_fid',
    payload: { fid: synObj.result, params: { apod: 'em', lbHz: 1, zf: 2, autoPhase: true } },
  });
  assert.equal(stProc, 200);
  const procObj = JSON.parse(procText);
  assert.equal(procObj.ok, true);
  assert.ok(procObj.lttbTrace.q16.length > 0);

  const [stDnmr, dnmrText] = await callHttp('POST', '/api/dsp', {
    action: 'dnmr',
    payload: { sites: [{ ppm: 3.1, pop: 0.5 }, { ppm: 2.9, pop: 0.5 }], tempK: 320, deltaG_kJmol: 70, bfMHz: 400 },
  });
  assert.equal(stDnmr, 200);
  assert.equal(JSON.parse(dnmrText).result.provenance.simulated, true);

  // 7) POST /api/export across publication & FAIR formats
  for (const fmt of ['acs', 'rsc', 'angewandte', 'markdown', 'latex', 'html-exp', 'nmrium', 'quiz', 'html']) {
    const [stExp, expText] = await callHttp('POST', '/api/export', { spec: fbaSpec, format: fmt });
    assert.equal(stExp, 200, `export ${fmt} failed: ${expText}`);
    const expObj = JSON.parse(expText);
    assert.equal(expObj.ok, true);
    assert.ok(expObj.filename);
    assert.ok(expObj.mime);
    assert.ok(expObj.content.length > 10);
    assert.equal(expObj.text, expObj.content);
  }
});

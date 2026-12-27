import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync, mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { spawn, spawnSync } from 'node:child_process';
import { request } from 'node:http';
import { once } from 'node:events';
import { audit, validate, build } from '../lib/build.mjs';
import { parsePeakList } from '../lib/peaks.mjs';

const root = fileURLToPath(new URL('../', import.meta.url));
const server = join(root, 'server.mjs');
const load = name => JSON.parse(readFileSync(join(root, 'examples', name + '.json'), 'utf8'));
const example = () => load('vanillin');
const strict = { strict: true };
const rpc = (name, args) => ({
  jsonrpc: '2.0',
  id: 1,
  method: 'tools/call',
  params: { name, arguments: args },
});

test('every example builds in strict mode with complete and disjoint provenance rows', () => {
  for (const f of readdirSync(join(root, 'examples')).filter(f => f.endsWith('.json'))) {
    const spec = load(f.slice(0, -5));
    const { rows, summary } = audit(spec);
    const count = spec.spectra.reduce(
      (n, sp) => n + Number(!!sp.mhz) + sp.peaks.reduce((k, p) => k + 1 + (p.J?.length || 0), 0),
      0
    );
    assert.equal(rows.length, count);
    assert.equal(
      Object.values(summary).reduce((a, b) => a + b, 0),
      count
    );
    assert.equal(summary.unmatched, 0);
    const { html } = build(spec, strict);
    assert.doesNotMatch(html, /__PAYLOAD__|__PLOTS__|__PANELS__|__STYLE__/);
    assert.doesNotThrow(() => new Function(html.match(/<script>([\s\S]*?)<\/script>/)[1]));
  }
});

test('malformed nested values yield diagnostics and never enter the player', () => {
  const cases = [
    s => s.spectra.push(null),
    s => (s.spectra[0].peaks = null),
    s => s.spectra[0].peaks.push(0),
    s => (s.steps[0].reveal = { atoms: 3 }),
    s => (s.steps[1].atoms = 'a'),
    s => (s.steps[0].arrows = [null]),
    s => s.steps.push(null),
    s => (s.steps[1].assign = ['bad']),
    s => (s.steps[0].board = [{}]),
    s => (s.steps[0].title = { zh: '  ', en: ' ' }),
    s => (s.title = { zh: 'a', en: false }),
    s => (s.sources = [null]),
    s => (s.sources[0].covers = '  '),
    s => (s.sources[0].correlations = { HMBC: [[3, 4, 5]] }),
    s => (s.sources[0].url = 'javascript:void(0)'),
    s => (s.sources[0].url = 'data:text/plain,no'),
    s => (s.molecule.atoms = {}),
    s => s.molecule.bonds.push({ a: 'C1', b: 'C1' }),
    s => s.molecule.bonds.push({ a: 'C2', b: 'C1' }),
    s => (s.molecule.bonds[2].order = 0),
    s => (s.molecule.bonds[0].id = s.molecule.bonds[1].id = 'duplicate'),
    s => (s.spectra[0].id = '#table'),
    s => (s.spectra[0].id = { toString: null }),
    s => (s.spectra[0].peaks[0].id = 'constructor'),
    s => (s.spectra[2].x.ref = 'c13'),
    s => (s.spectra[2].y.ref = 'hmqc'),
    s => (s.spectra[2].type = '['),
    s => (s.spectra[2].peaks[0].mirror = true),
    s => (s.spectra[0].kind = 'other'),
    s => (s.spectra[0].mhz = -400),
    s => (s.spectra[0].peaks[0].lw = 0),
    s => (s.spectra[0].peaks[0].nH = -1),
    s => (s.spectra[0].peaks[0].J = ['3']),
    s => (s.spectra[0].peaks[0].mult = 'd'.repeat(20)),
    s => (s.spectra[0].peaks[0].est = 'false'),
    s => (s.steps[7].zoom.y = [5, 5]),
  ];
  for (const change of cases) {
    const s = example();
    change(s);
    assert.ok(validate(s).errors.length, String(change));
    assert.throws(() => build(s), /Invalid walkthrough spec/);
  }
});

test('text and template markers survive a round trip as data', () => {
  const s = example();
  s.title = s.shortTitle = '</title><script>fake()</script> __PAYLOAD__';
  s.steps[0].text = '__TITLE__ </script> <x> 文字';
  const { html } = build(s);
  assert.equal(html.match(/<script\b/g).length, 2);
  const data = JSON.parse(html.match(/type="application\/json">([\s\S]*?)<\/script>/)[1]);
  assert.equal(data.steps[0].text, s.steps[0].text);
  assert.equal(data.title, s.title);
  assert.match(html, /&lt;\/title&gt;/);
});

test('negative shifts, full-width input, repeated nuclei, ranges and unread text', () => {
  const text = '  ¹⁹F NMR（３７６ MHz）δ −１１４．２（s），−119.5–−121.4 (m); 19F NMR: -127.2 (s)  ';
  const { spectra, source, unparsed } = parsePeakList(text);
  assert.equal(source.covers, text);
  assert.deepEqual(unparsed, []);
  assert.equal(spectra[0].peaks[0].ppm, -114.2);
  assert.deepEqual(spectra[0].peaks[1].span, [-119.5, -121.4]);
  assert.ok(spectra[0].range[1] < -121.4);
  assert.notEqual(spectra[0].id, spectra[1].id);
  assert.equal(audit({ spectra, sources: [source], steps: [] }).summary.unmatched, 0);
  assert.equal(parsePeakList('1H NMR: 7.2 (d, 1H, 5.2 (s)').unparsed.length, 1);
  assert.ok(parsePeakList('1H NMR: 5.2 unreadable, 3.1 (s)').unparsed.length);
});

test('Hz, MHz, labels, signs and shifts do not substitute for one another', () => {
  const spec = example();
  const p = spec.spectra[0].peaks[0];
  p.J = [7.1];
  spec.sources = [{ label: '9.83, report 500', covers: '7.1 ppm, 9.83 Hz, C6, −9.83 ppm, 500 ppm' }];
  const rows = audit(spec).rows.filter(r => r.spectrum === 'h1' && (!r.peak || r.peak === p.id));
  assert.deepEqual(
    rows.map(r => r.status),
    ['unmatched', 'unmatched', 'unmatched']
  );
  spec.sources[0].covers = '9.835, 7.1 Hz';
  assert.equal(audit(spec).rows[1].status, 'unmatched');
  spec.sources[0].covers = '9.825, 7.1 Hz';
  assert.equal(audit(spec).rows[1].status, 'measured');
});

test('an explicit attribution limits the search and does not claim a numeric match', () => {
  const s = example();
  s.sources.push({ id: 'other', label: 'Notebook', covers: 'annotated on figure' });
  s.spectra[0].peaks[0].src = 'other';
  const row = audit(s).rows.find(r => r.peak === 'hCHO');
  assert.equal(row.status, 'attributed');
  assert.deepEqual(row.src, [1]);
});

test('multiline peaks stay separate and a wrapped J list stays together', () => {
  const result = parsePeakList('1H NMR: 7.21 (s, 1H)\r\n3 (s, 3H)\n2.1 (dd, J=7.8,\n 2.1 Hz, 1H)');
  const peaks = result.spectra[0].peaks;
  assert.deepEqual(
    peaks.map(p => [p.ppm, p.nH]),
    [
      [7.21, 1],
      [3, 3],
      [2.1, 1],
    ]
  );
  assert.deepEqual(peaks[2].J, [7.8, 2.1]);
  assert.equal(parsePeakList('1H NMR: 7.21 (s, 1H) 3 (s, 3H)').unparsed.length, 1);
});

test('explicit blocks keep 1H and 13C values and frequencies separate', () => {
  const { source, spectra } = parsePeakList('1H NMR (500 MHz) δ 7.1 (s, 1H); 13C NMR (125 MHz) δ 91.0');
  const spec = { sources: [source], spectra, steps: [] };
  assert.equal(audit(spec).summary.measured, 4);
  spectra[0].mhz = 125;
  spectra[0].peaks[0].ppm = 91;
  assert.equal(audit(spec).summary.unmatched, 2);
});

test('2D fields are typed and an explicit source cannot override a denied experiment', () => {
  const s = example();
  s.spectra[2].mhz = 'nonnumeric';
  assert.ok(validate(s).errors.some(e => e.includes('mhz')));
  delete s.spectra[2].mhz;
  s.spectra[2].type = 'NOESY';
  s.spectra[2].src = s.sources[0].id = 'poster';
  assert.ok(validate(s).errors.some(e => e.includes('no source mentions a NOESY')));
});

test('both ends of a range must occur in one source', () => {
  const s = load('ibuprofen');
  s.sources = [
    { label: 'A', covers: '7.46 ppm' },
    { label: 'B', covers: '6.83 ppm' },
  ];
  assert.equal(audit(s).rows.find(r => r.peak === 'hAr').status, 'unmatched');
});

test('negative mentions and a generic NOE cannot authorize a measured NOESY map', () => {
  for (const text of ['没有 NOESY', 'NOESY 未测定', 'no NOESY', 'NOESY was not recorded', 'NOE', 'ROESY']) {
    const s = example();
    s.spectra[2].type = 'NOESY';
    s.sources[0].covers = { zh: text, en: 'No NOESY data.' };
    assert.ok(
      validate(s).errors.some(e => e.includes('no source mentions a NOESY')),
      text
    );
  }
});

test('a swapped pair can hit both 1D axes and still fail the pair audit', () => {
  const s = example();
  s.spectra[2].peaks[0].y = 114.4;
  const { warnings, provenance } = validate(s);
  assert.equal(provenance.summary.unmatched, 1);
  assert.ok(warnings.some(w => w.includes('absent from the cited HMQC pairs')));
  assert.ok(!warnings.some(w => w.includes('lines up with no')));
  assert.throws(() => build(s, strict), /strict:/);
  delete s.sources[0].correlations.HMQC;
  assert.equal(audit(s).summary.experiment, 3);
  assert.equal(audit(s).summary.expected, 2);
});

test('every supplied pair in the examples rejects an altered coordinate', () => {
  let total = 0;
  for (const name of ['vanillin', 'melatonin', 'pulegone', 'ibuprofen', 'estragole']) {
    const s = load(name);
    for (const row of audit(s).rows.filter(r => r.status === 'paired')) {
      const p = s.spectra.find(sp => sp.id === row.spectrum).peaks.find(p => p.id === row.peak);
      const old = p.x;
      p.x += 0.03123;
      assert.equal(audit(s).summary.unmatched, 1, row.what);
      p.x = old;
      total++;
    }
  }
  assert.equal(total, 51);
});

test('CLI accepts BOM, protects invalid builds and returns actionable diagnostics', t => {
  const dir = mkdtempSync(join(tmpdir(), 'nmr-cli-'));
  t.after(() => rmSync(dir, { recursive: true, force: true }));
  const run = (...args) => spawnSync(process.execPath, [server, ...args], { cwd: dir, encoding: 'utf8' });
  const file = join(dir, 'check.json');
  writeFileSync(file, '\uFEFF' + JSON.stringify(example()));
  assert.equal(run('--audit', file, '--strict').status, 0);
  assert.equal(run('--build', file, 'test.html', '--standalone', '--strict').status, 0);
  const out = join(dir, 'test.html');
  const old = readFileSync(out);
  assert.match(old.toString(), /^<!doctype html>/);
  for (const input of ['{', 'null', '{"steps":[null]}']) {
    writeFileSync(file, input);
    const r = run('--audit', file);
    assert.equal(r.status, 1);
    assert.doesNotMatch(r.stderr, /at file:\/\//);
    assert.equal(run('--build', file, 'test.html').status, 1);
    assert.deepEqual(readFileSync(out), old);
  }
});

test('stdio returns the full ledger and keeps default output files distinct', t => {
  const dir = mkdtempSync(join(tmpdir(), 'nmr-stdio-'));
  t.after(() => rmSync(dir, { recursive: true, force: true }));
  const spec = example();
  const save = rpc('build_nmr_walkthrough', { spec, strict: true });
  const input = [rpc('validate_nmr_walkthrough', { spec }), save, save]
    .map(x => JSON.stringify(x) + '\n')
    .join('');
  const r = spawnSync(process.execPath, [server], {
    encoding: 'utf8',
    input,
    env: { ...process.env, NMR_WALKTHROUGH_DIR: dir },
  });
  const [check, a, b] = r.stdout
    .trim()
    .split('\n')
    .map(line => JSON.parse(JSON.parse(line).result.content[0].text));
  assert.deepEqual(check.provenance.rows, audit(spec).rows);
  assert.notEqual(a.path, b.path);
  assert.equal(a.bytes, readFileSync(a.path).length);
});

test('HTTP is stateless, decodes split UTF-8, and rejects remote file writes', async t => {
  const dir = mkdtempSync(join(tmpdir(), 'nmr-http-'));
  const srv = spawn(process.execPath, [server, '--http', '0'], {
    cwd: dir,
    windowsHide: true,
    env: { ...process.env, NMR_MCP_TOKEN: 'local-test', NMR_MCP_ORIGIN: '' },
  });
  t.after(async () => {
    if (srv.exitCode === null && srv.signalCode === null) {
      const closed = once(srv, 'close');
      srv.kill();
      await closed;
    }
    rmSync(dir, { recursive: true, force: true });
  });
  const url = await new Promise((resolve, reject) => {
    const timeout = setTimeout(() => reject(new Error('HTTP startup timed out')), 8000);
    srv.stderr.on('data', data => {
      const addr = data.toString().match(/http:\/\/127\.0\.0\.1:\d+\/mcp/);
      if (addr) {
        clearTimeout(timeout);
        resolve(addr[0]);
      }
    });
  });
  function send(payload, extra = {}) {
    return new Promise((resolve, reject) => {
      const req = request(
        url,
        {
          method: 'POST',
          headers: { 'Content-Type': 'application/json', Authorization: 'Bearer local-test', ...extra },
        },
        res => {
          const parts = [];
          res.on('data', c => parts.push(c));
          res.on('end', () => resolve([res.statusCode, Buffer.concat(parts).toString()]));
        }
      );
      req.on('error', reject);
      const body = Buffer.from(JSON.stringify(payload));
      const split = body.indexOf('中');
      if (split < 0) req.end(body);
      else {
        req.write(body.subarray(0, split + 1));
        setTimeout(() => req.end(body.subarray(split + 1)), 25);
      }
    });
  }
  const list = { jsonrpc: '2.0', id: 1, method: 'tools/list' };
  assert.equal((await send(list, { Authorization: '' }))[0], 401);
  assert.equal((await send(list, { Origin: 'https://invalid.example' }))[0], 403);
  assert.equal(JSON.parse((await send(list))[1]).result.tools.length, 10);
  const spec = example();
  spec.title = '中文测试';
  const [status, body] = await send(rpc('build_nmr_walkthrough', { spec }));
  assert.equal(status, 200);
  assert.match(body, /中文测试/);
  assert.match(body, /<script/);
  const denied = await send(rpc('build_nmr_walkthrough', { spec, output_path: 'ignored.html' }));
  assert.equal(JSON.parse(denied[1]).result.isError, true);
  assert.deepEqual(readdirSync(dir), []);
});

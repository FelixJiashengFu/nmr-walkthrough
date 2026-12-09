#!/usr/bin/env node
// NMR walkthrough MCP server (no dependencies).
//   node server.mjs                      stdio transport (default)
//   node server.mjs --http [port]        Streamable HTTP transport on /mcp (default port 8765)
//   node server.mjs --build spec.json out.html [--standalone]   CLI
//   node server.mjs --audit spec.json    list every value and the source it was found in
//   node server.mjs --parse peaks.txt [--label "where it came from"]   peak list text -> spectra + source JSON
import { readFileSync, writeFileSync, mkdirSync, accessSync, constants } from 'node:fs';
import { homedir } from 'node:os';
import { fileURLToPath } from 'node:url';
import { dirname, join, resolve } from 'node:path';
import { createInterface } from 'node:readline';
import { audit, build, validate } from './lib/build.mjs';
import { parsePeakList } from './lib/peaks.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const read = f => readFileSync(join(here, f), 'utf8');

if (process.argv[2] === '--parse') {
  const f = process.argv[3], li = process.argv.indexOf('--label');
  if (!f) { console.error('usage: node server.mjs --parse peaks.txt [--label "where it came from"]   (use - to read stdin)'); process.exit(2); }
  const r = parsePeakList(readFileSync(f === '-' ? 0 : f, 'utf8'), { label: li > -1 ? process.argv[li + 1] : undefined });
  console.log(JSON.stringify({ sources: r.source ? [r.source] : [], spectra: r.spectra }, null, 1));
  for (const n of r.notes) console.error('note: ' + n);
  for (const u of r.unparsed) console.error('unparsed: ' + u);
  process.exit(r.spectra.length ? 0 : 1);
}

if (process.argv[2] === '--audit') {
  const specPath = process.argv[3];
  if (!specPath) { console.error('usage: node server.mjs --audit spec.json'); process.exit(2); }
  const spec = JSON.parse(readFileSync(specPath, 'utf8')), { errors, warnings } = validate(spec), a = audit(spec);
  const mark = { measured: 'ok ', estimate: '≈  ', expected: '*  ', unmatched: '?? ', unsourced: '?? ' };
  (spec.sources || []).forEach((q, k) => console.log(`[${k + 1}] ${q.label || q.url}`));
  for (const r of a.rows) console.log(`${mark[r.status]} ${r.spectrum.padEnd(6)} ${(r.peak || '').padEnd(8)} ${r.what.padEnd(24)} ${r.src.length ? r.src.map(k => `[${k + 1}]`).join('') : r.status}`);
  const m = a.summary; console.log(`\n${m.measured} found in a source · ${m.estimate} ≈ estimates · ${m.expected} * expected · ${m.unmatched} untraced`);
  for (const e of errors) console.error('error: ' + e);
  for (const w of warnings) console.error('warning: ' + w);
  process.exit(errors.length || m.unmatched ? 1 : 0);
}

if (process.argv[2] === '--build') {
  const [, , , specPath, outPath] = process.argv;
  if (!specPath || !outPath) { console.error('usage: node server.mjs --build spec.json out.html [--standalone]'); process.exit(2); }
  try {
    const { html, warnings, handover } = build(JSON.parse(readFileSync(specPath, 'utf8')), { format: process.argv.includes('--standalone') ? 'standalone' : 'artifact' });
    writeFileSync(outPath, html);
    for (const w of warnings) console.error('warning: ' + w);
    console.log(`wrote ${outPath} (${html.length} bytes)`);
    console.log(handover.zh + '\n' + handover.en);
  } catch (e) { console.error(e.message); process.exit(1); }
  process.exit(0);
}

const SPEC_SCHEMA = { type: 'object', description: 'Walkthrough spec. Call nmr_walkthrough_guide first for the full schema, the teaching method and a complete example.', additionalProperties: true };
const TOOLS = [
  { name: 'nmr_walkthrough_guide',
    description: 'Read this before writing a walkthrough. Ground rule: all data must be real, i.e. taken from the user\'s own spectra or a cited measured source, never recalled from memory. Returns the teaching method (how to order and word the steps), the spec schema, and a complete example spec.',
    inputSchema: { type: 'object', properties: {}, additionalProperties: false } },
  { name: 'parse_nmr_peak_list',
    description: 'Turn a peak list the user gave (or that you copied from a cited source) into spec spectra without retyping numbers. Reads literature style text such as "1H NMR (400 MHz, CDCl3) δ 7.26 (d, J = 8.4 Hz, 2H), 7.60-7.68 (m, 5H); 13C NMR (101 MHz, CDCl3) δ 166.6, 144.5 (CH)", in English or Chinese punctuation. Returns { sources: [source whose covers is the text verbatim], spectra: [1D spectra with peaks], notes, unparsed }. Copy the spectra and the source into the spec unchanged; add 2D spectra, molecule and steps yourself. Anything in unparsed was NOT read: check it by hand.',
    inputSchema: { type: 'object', required: ['text'], properties: {
      text: { type: 'string', description: 'The peak list exactly as given. Do not clean it up or round it.' },
      label: { type: 'string', description: 'Where it came from, e.g. "User\'s peak list (message, 2026-12-09)" or a paper reference.' },
      url: { type: 'string' } } } },
  { name: 'validate_nmr_walkthrough',
    description: 'Check a walkthrough spec without building it. Returns errors (must fix: no sources, a source without covers, a 2D spectrum no source contains), warnings (a shift or J shown as measured that no source quotes, unassigned peaks, steps without a conclusion) and a provenance ledger listing every value with the source it was found in.',
    inputSchema: { type: 'object', properties: { spec: SPEC_SCHEMA }, required: ['spec'] } },
  { name: 'build_nmr_walkthrough',
    description: 'Build a click-to-advance, bilingual (中文/English) NMR structure-solving walkthrough as one self-contained HTML page: 1D spectra drawn from the peak list and 2D maps (COSY/HSQC/HMBC...) with zoom and highlighting, a structure that grows step by step with correlation arrows, a running assignment table, read-aloud and a full transcript. Refuses specs without `sources`: every shift, J and cross peak must come from the user\'s spectra or a cited measured source; flag anything else with est / Jest / expected. Returns the file path (and the HTML if return_html is true).',
    inputSchema: { type: 'object', required: ['spec'], properties: {
      spec: SPEC_SCHEMA,
      output_path: { type: 'string', description: 'Where to write the .html file. Default: $NMR_WALKTHROUGH_DIR/<slug>.html, else ./nmr-walkthroughs/ when the working folder is writable, else ~/nmr-walkthroughs/.' },
      format: { type: 'string', enum: ['artifact', 'standalone'], description: 'artifact (default): a page fragment ready to publish as a Claude Artifact, also opens directly in a browser. standalone: a complete HTML document.' },
      return_html: { type: 'boolean', description: 'Also return the HTML text in the result.' } } } },
];

// Desktop apps often start servers with "/" or a read-only folder as the working directory.
function outputDir() {
  if (process.env.NMR_WALKTHROUGH_DIR) return process.env.NMR_WALKTHROUGH_DIR;
  const cwd = process.cwd();
  try { if (cwd !== '/' && cwd !== homedir()) { accessSync(cwd, constants.W_OK); return join(cwd, 'nmr-walkthroughs'); } } catch {}
  return join(homedir(), 'nmr-walkthroughs');
}

function call(name, args = {}) {
  if (name === 'nmr_walkthrough_guide')
    return [read('STYLE-GUIDE.md'), '# Spec schema\n\n' + read('SCHEMA.md'), '# Example spec\n\n```json\n' + read('examples/ethyl-crotonate.json') + '\n```'].join('\n\n---\n\n');
  if (name === 'parse_nmr_peak_list') {
    const r = parsePeakList(args.text, { label: args.label, url: args.url });
    return JSON.stringify({ sources: r.source ? [r.source] : [], spectra: r.spectra, notes: r.notes, unparsed: r.unparsed }, null, 1);
  }
  if (name === 'validate_nmr_walkthrough') {
    const r = validate(args.spec);
    let provenance; try { if (!r.errors.length) { const a = audit(args.spec); provenance = { summary: a.summary, untraced: a.rows.filter(x => x.status === 'unmatched' || x.status === 'unsourced') }; } } catch {}
    return JSON.stringify({ ok: !r.errors.length, ...r, provenance }, null, 2);
  }
  if (name === 'build_nmr_walkthrough') {
    const { html, warnings, provenance, handover } = build(args.spec, { format: args.format });
    const t = typeof args.spec.title === 'string' ? args.spec.title : args.spec.title.en || args.spec.title.zh;
    const slug = String(args.spec.shortTitle || t).toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '') || 'walkthrough';
    const out = resolve(args.output_path || join(outputDir(), slug + '.html'));
    mkdirSync(dirname(out), { recursive: true });
    writeFileSync(out, html);
    const head = JSON.stringify({ path: out, bytes: html.length, steps: args.spec.steps.length, warnings, provenance, handover,
      tell_the_user: 'When you hand the page over, include the handover sentence (or say the same thing). Do not call ≈ or * values measured.' }, null, 2);
    return args.return_html ? head + '\n\n' + html : head;
  }
  throw new Error('Unknown tool: ' + name);
}

// One JSON-RPC message in, one response out (null for notifications). Shared by both transports.
function handle(msg, { http = false } = {}) {
  const { id, method, params } = msg || {};
  if (id === undefined || id === null) return null; // notification
  const ok = result => ({ jsonrpc: '2.0', id, result });
  if (method === 'initialize') return ok({ protocolVersion: params?.protocolVersion || '2025-06-18', capabilities: { tools: {} }, serverInfo: { name: 'nmr-walkthrough', version: '1.5.0' },
    instructions: 'Builds click-to-advance bilingual NMR structure-solving walkthroughs. Call nmr_walkthrough_guide first. If the user gave a peak list as text, turn it into spectra with parse_nmr_peak_list instead of retyping it. Write the spec, validate_nmr_walkthrough, then build_nmr_walkthrough. All data must be real: use the user\'s own spectra or a cited measured source, list it in spec.sources with covers quoting the numbers it gives, and never present recalled or guessed values as measured. validate checks every shift and J against those quotes.' });
  if (method === 'ping') return ok({});
  if (method === 'tools/list') return ok({ tools: TOOLS });
  if (method === 'tools/call') {
    try {
      const args = { ...(params?.arguments || {}) };
      // Over HTTP the caller usually cannot read this machine's disk, so hand the page back in the result.
      if (http && params?.name === 'build_nmr_walkthrough' && args.return_html === undefined) args.return_html = true;
      return ok({ content: [{ type: 'text', text: call(params?.name, args) }] });
    } catch (e) { return ok({ content: [{ type: 'text', text: e.message }], isError: true }); }
  }
  return { jsonrpc: '2.0', id, error: { code: -32601, message: 'Method not found: ' + method } };
}

if (process.argv.includes('--http')) {
  // Streamable HTTP transport (JSON responses, stateless):  node server.mjs --http [port] [--host 0.0.0.0]
  // For agents that only accept a server URL, e.g. Doubao Work custom connectors. Endpoint: /mcp
  const { createServer } = await import('node:http');
  const arg = n => { const i = process.argv.indexOf(n); return i > -1 ? process.argv[i + 1] : undefined; };
  const port = Number(arg('--http')) || Number(process.env.PORT) || 8765;
  const host = arg('--host') || '127.0.0.1';
  const token = process.env.NMR_MCP_TOKEN || '';
  const MAX = 4 * 1024 * 1024;
  createServer((req, res) => {
    const reply = (code, body, type = 'application/json') => { res.writeHead(code, { 'content-type': type, 'access-control-allow-origin': '*', 'access-control-allow-headers': 'content-type, authorization, mcp-protocol-version, mcp-session-id', 'access-control-allow-methods': 'POST, OPTIONS' }); res.end(body); };
    const path = (req.url || '/').split('?')[0];
    if (req.method === 'OPTIONS') return reply(204, '');
    if (req.method === 'GET' && (path === '/' || path === '/health')) return reply(200, 'nmr-walkthrough MCP server. POST JSON-RPC to /mcp\n', 'text/plain; charset=utf-8');
    if (path !== '/mcp') return reply(404, '{"error":"not found"}');
    if (req.method !== 'POST') return reply(405, '{"error":"use POST"}');
    if (token && req.headers.authorization !== 'Bearer ' + token) return reply(401, '{"error":"unauthorized"}');
    let body = '', size = 0;
    req.on('data', c => { size += c.length; if (size > MAX) { reply(413, '{"error":"too large"}'); req.destroy(); } else body += c; });
    req.on('end', () => {
      if (res.writableEnded) return;
      let msg; try { msg = JSON.parse(body); } catch { return reply(400, JSON.stringify({ jsonrpc: '2.0', id: null, error: { code: -32700, message: 'Parse error' } })); }
      const out = Array.isArray(msg) ? msg.map(m => handle(m, { http: true })).filter(Boolean) : handle(msg, { http: true });
      if (!out || (Array.isArray(out) && !out.length)) return reply(202, '');
      reply(200, JSON.stringify(out));
    });
  }).listen(port, host, () => {
    console.error(`nmr-walkthrough MCP server listening on http://${host}:${port}/mcp` + (token ? ' (bearer token required)' : ''));
    if (host !== '127.0.0.1' && host !== 'localhost' && !token) console.error('warning: reachable from other machines without a token. Set NMR_MCP_TOKEN to require "Authorization: Bearer <token>".');
  });
} else {
  const send = m => process.stdout.write(JSON.stringify(m) + '\n');
  createInterface({ input: process.stdin }).on('line', line => {
    if (!line.trim()) return;
    let msg; try { msg = JSON.parse(line); } catch { return send({ jsonrpc: '2.0', id: null, error: { code: -32700, message: 'Parse error' } }); }
    const out = handle(msg);
    if (out) send(out);
  });
}

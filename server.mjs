#!/usr/bin/env node
// NMR walkthrough MCP server v2.0.0 (zero runtime dependencies; optional MIT/BSD plugins auto-detected).
//   node server.mjs                                                stdio MCP transport (default)
//   node server.mjs --http [port] [--host 127.0.0.1]               Streamable HTTP MCP on /mcp
//   node server.mjs --build spec.json out.html [--standalone] [--strict]
//   node server.mjs --audit spec.json [--strict]
//   node server.mjs --parse peaks.txt [--label "where it came from"]
//   node server.mjs --import file [--format auto|nmr-star|nmredata|jcamp-dx|bruker-xml|mnova-csv]
//   node server.mjs --fetch <bmrb|nmrxiv|nmrshiftdb2> <id-or-query>
//   node server.mjs --layout <smiles>
//   node server.mjs --analyze <case|difficulty|hrms|karplus|hoye> <arg>
//   node server.mjs --export <nmredata|anki|marp|tex|webcomponent> spec.json outFile
//   node server.mjs --studio [spec.json] [port]                    Local visual studio on 127.0.0.1
import { readFileSync, writeFileSync, mkdirSync, accessSync, constants } from 'node:fs';
import { homedir } from 'node:os';
import { fileURLToPath } from 'node:url';
import { dirname, join, resolve, extname } from 'node:path';
import { createInterface } from 'node:readline';
import { build, validate } from './lib/build.mjs';
import { parsePeakList } from './lib/peaks.mjs';
import { importNMRFile, importNMRText, fetchNMRReference } from './lib/importers.mjs';
import { layoutMolecule } from './lib/layout.mjs';
import {
  deconvolveMultipletHoye,
  detectSolventImpurities,
  estimateShiftIncrement,
  hrmsExactMass,
  karplusDihedral,
  simulateSpinSystemQM,
} from './lib/algorithms.mjs';
import { analyzeCaseProgression, scoreDifficulty, toLSDInput } from './lib/case.mjs';
import { exportSpec } from './lib/exporters.mjs';

const VERSION = '2.0.0';
const here = dirname(fileURLToPath(import.meta.url));
const read = f => readFileSync(join(here, f), 'utf8');
const strict = process.argv.includes('--strict');
const jsonFile = path => JSON.parse(readFileSync(path, 'utf8').replace(/^\uFEFF/, ''));
const sizeOf = html => Buffer.byteLength(html, 'utf8');
const argVal = name => {
  const idx = process.argv.indexOf(name);
  return idx > -1 ? process.argv[idx + 1] : undefined;
};

async function runCLI() {
  const cmd = process.argv[2];
  if (cmd === '--parse') {
    const f = process.argv[3];
    if (!f) {
      console.error('usage: node server.mjs --parse peaks.txt [--label "where it came from"]   (use - to read stdin)');
      return 2;
    }
    const r = parsePeakList(readFileSync(f === '-' ? 0 : f, 'utf8'), { label: argVal('--label') });
    console.log(JSON.stringify({ sources: r.source ? [r.source] : [], spectra: r.spectra }, null, 1));
    for (const n of r.notes) console.error('note: ' + n);
    for (const u of r.unparsed) console.error('unparsed: ' + u);
    return r.spectra.length && !(strict && r.unparsed.length) ? 0 : 1;
  }

  if (cmd === '--import') {
    const f = process.argv[3];
    if (!f) {
      console.error('usage: node server.mjs --import file [--format auto|nmr-star|nmredata|jcamp-dx|bruker-xml|mnova-csv]');
      return 2;
    }
    const res =
      f === '-'
        ? importNMRText(readFileSync(0, 'utf8'), { format: argVal('--format') || 'auto', label: argVal('--label') })
        : importNMRFile(f, { format: argVal('--format') || 'auto', label: argVal('--label') });
    console.log(JSON.stringify(res, null, 2));
    return res.spectra?.length ? 0 : 1;
  }

  if (cmd === '--fetch') {
    const db = process.argv[3],
      q = process.argv[4];
    if (!db || !q) {
      console.error('usage: node server.mjs --fetch <bmrb|nmrxiv|nmrshiftdb2> <id-or-query>');
      return 2;
    }
    const isId = db === 'bmrb' && /^bmse\d+/i.test(q);
    const res = await fetchNMRReference({ database: db, ...(isId ? { id: q } : { query: q }) });
    console.log(JSON.stringify(res, null, 2));
    return 0;
  }

  if (cmd === '--layout') {
    const input = process.argv[3];
    if (!input) {
      console.error('usage: node server.mjs --layout <smiles>');
      return 2;
    }
    const res = await layoutMolecule({ smiles: input });
    console.log(JSON.stringify(res, null, 2));
    return 0;
  }

  if (cmd === '--analyze') {
    const mode = process.argv[3],
      target = process.argv[4];
    if (!mode || !target) {
      console.error('usage: node server.mjs --analyze <case|difficulty|lsd|hrms|karplus|hoye> <file-or-value>');
      return 2;
    }
    if (mode === 'case') console.log(JSON.stringify(analyzeCaseProgression(jsonFile(target)), null, 2));
    else if (mode === 'difficulty') console.log(JSON.stringify(scoreDifficulty(jsonFile(target)), null, 2));
    else if (mode === 'lsd') console.log(toLSDInput(jsonFile(target)));
    else if (mode === 'hrms')
      console.log(JSON.stringify(hrmsExactMass(target, { adduct: argVal('--adduct') || '[M+H]+' }), null, 2));
    else if (mode === 'karplus') console.log(JSON.stringify(karplusDihedral(Number(target)), null, 2));
    else if (mode === 'hoye') {
      const vals = target.split(',').map(Number);
      const mhz = argVal('--mhz') ? Number(argVal('--mhz')) : null;
      console.log(JSON.stringify(deconvolveMultipletHoye(vals, { mhz }), null, 2));
    } else throw new Error('Unknown analyze mode: ' + mode);
    return 0;
  }

  if (cmd === '--export') {
    const [, , , format, specPath, outPath] = process.argv;
    if (!format || !specPath || !outPath) {
      console.error('usage: node server.mjs --export <nmredata|anki|marp|tex|webcomponent> spec.json outFile');
      return 2;
    }
    const content = exportSpec(jsonFile(specPath), format, { strict });
    writeFileSync(outPath, content);
    console.log(`exported ${format} -> ${outPath} (${sizeOf(content)} bytes)`);
    return 0;
  }

  if (cmd === '--audit') {
    const specPath = process.argv[3];
    if (!specPath) {
      console.error('usage: node server.mjs --audit spec.json [--strict]');
      return 2;
    }
    const spec = jsonFile(specPath);
    const { errors, warnings, provenance, chemistry } = validate(spec, { strict });
    if (provenance) {
      const mark = {
        measured: 'num',
        paired: 'pair',
        derived: 'calc',
        experiment: 'map',
        attributed: 'src',
        estimate: '≈',
        expected: '*',
        unmatched: '??',
        unsourced: '??',
      };
      (spec.sources || []).forEach((q, k) =>
        console.log(`[${k + 1}] ${typeof q.label === 'string' ? q.label : q.label?.en || q.label?.zh || q.url}`)
      );
      for (const r of provenance.rows) {
        const refs = r.src.map(k => `[${k + 1}]`).join('');
        console.log(
          `${mark[r.status].padEnd(5)} ${r.spectrum.padEnd(6)} ${(r.peak || '').padEnd(8)} ${r.what.padEnd(26)} ${refs || r.status}`
        );
      }
      console.log(
        '\n' +
          Object.entries(provenance.summary)
            .map(([key, n]) => `${key} ${n}`)
            .join(' · ')
      );
      if (chemistry) {
        console.log(
          `chemistry: DBE=${chemistry.dbe ?? '?'} · carbonOrbits=${chemistry.carbonOrbits ?? '?'} · arrowsChecked=${chemistry.graphChecks.arrowsChecked} · deptChecked=${chemistry.graphChecks.deptChecked}` +
            (chemistry.stereocenters.length ? ` · stereocenters=[${chemistry.stereocenters.join(',')}]` : '')
        );
      }
    }
    for (const e of errors) console.error('error: ' + e);
    for (const w of warnings) console.error('warning: ' + w);
    return errors.length || provenance?.summary.unmatched ? 1 : 0;
  }

  if (cmd === '--build') {
    const [, , , specPath, outPath] = process.argv;
    if (!specPath || !outPath) {
      console.error('usage: node server.mjs --build spec.json out.html [--standalone] [--strict]');
      return 2;
    }
    if (resolve(outPath) === resolve(specPath))
      throw new Error('The HTML output must differ from the input spec');
    const { html, warnings, handover } = build(jsonFile(specPath), {
      strict,
      format: process.argv.includes('--standalone') ? 'standalone' : 'artifact',
    });
    writeFileSync(outPath, html);
    for (const w of warnings) console.error('warning: ' + w);
    console.log(`wrote ${outPath} (${sizeOf(html)} bytes)`);
    console.log(handover.zh + '\n' + handover.en);
    return 0;
  }
}

const CLI_CMDS = ['--parse', '--build', '--audit', '--import', '--fetch', '--layout', '--analyze', '--export'];
if (CLI_CMDS.includes(process.argv[2])) {
  try {
    process.exitCode = await runCLI();
  } catch (e) {
    console.error('error: ' + e.message);
    process.exitCode = 1;
  }
} else if (process.argv[2] === '--studio') {
  const { createServer } = await import('node:http');
  const specFile = process.argv[3] && !/^\d+$/.test(process.argv[3]) ? resolve(process.argv[3]) : join(here, 'examples/vanillin.json');
  const port = Number(process.argv[3] && /^\d+$/.test(process.argv[3]) ? process.argv[3] : process.argv[4] || 8787);
  let currentSpec = jsonFile(specFile);
  const studioSrv = createServer(async (req, res) => {
    const send = (code, body, type = 'application/json') => {
      res.writeHead(code, { 'content-type': type });
      res.end(body);
    };
    const path = (req.url || '/').split('?')[0];
    if (req.method === 'GET' && path === '/') return send(200, read('lib/studio.html'), 'text/html; charset=utf-8');
    if (req.method === 'GET' && path === '/api/spec') return send(200, JSON.stringify({ file: specFile, spec: currentSpec }));
    if (req.method === 'POST') {
      const chunks = [];
      for await (const c of req) chunks.push(c);
      const body = JSON.parse(Buffer.concat(chunks).toString('utf8') || '{}');
      try {
        if (path === '/api/preview') {
          const check = validate(body.spec);
          let html = null;
          if (!check.errors.length) html = build(body.spec, { format: 'standalone' }).html;
          return send(200, JSON.stringify({ errors: check.errors, warnings: check.warnings, html }));
        }
        if (path === '/api/save') {
          currentSpec = body.spec;
          writeFileSync(specFile, JSON.stringify(currentSpec, null, 1) + '\n');
          return send(200, JSON.stringify({ ok: true, file: specFile }));
        }
        if (path === '/api/layout') {
          const r = await layoutMolecule({ smiles: body.smiles });
          return send(200, JSON.stringify(r));
        }
        if (path === '/api/export') {
          const fmt = body.format;
          const content = fmt === 'html' ? build(body.spec, { format: 'standalone' }).html : exportSpec(body.spec, fmt);
          const ext = { html: 'html', nmredata: 'sdf', anki: 'tsv', marp: 'md', tex: 'tex', webcomponent: 'js' }[fmt] || fmt;
          return send(200, JSON.stringify({ content, filename: `walkthrough.${ext}` }));
        }
      } catch (e) {
        return send(400, JSON.stringify({ error: e.message }));
      }
    }
    send(404, '{"error":"not found"}');
  }).listen(port, '127.0.0.1', () => {
    console.error(`NMR Walkthrough Studio listening at http://127.0.0.1:${studioSrv.address().port}/ (editing ${specFile})`);
  });
} else if (process.argv[2] && process.argv[2] !== '--http') {
  console.error(
    'usage: node server.mjs [--http [port] | --studio [spec.json] [port] | --parse | --import | --fetch | --layout | --analyze | --audit | --build | --export] [--strict]'
  );
  process.exitCode = 2;
}

const SPEC_SCHEMA = {
  type: 'object',
  description:
    'Walkthrough spec. Call nmr_walkthrough_guide first for the full schema, the teaching method and a complete example.',
  additionalProperties: true,
};
const STRICT = {
  type: 'boolean',
  description: 'Treat warnings as errors, including missing assignments and unmatched values.',
};
const TOOLS = [
  {
    name: 'nmr_walkthrough_guide',
    description:
      "Read this before writing a walkthrough. Ground rule: all data must be real, i.e. taken from the user's own spectra or a cited measured source, never recalled from memory. Returns the teaching method (how to order and word the steps), the spec schema, and a complete example spec.",
    inputSchema: { type: 'object', properties: {}, additionalProperties: false },
  },
  {
    name: 'parse_nmr_peak_list',
    description:
      'Turn a peak list the user gave (or that you copied from a cited source) into spec spectra without retyping numbers. Reads literature style text in English or Chinese punctuation, automatically checks Gottlieb/Fulmer solvent/impurity peaks, and records a SHA-256 digest. Returns { sources, spectra, notes, unparsed, solventHints }.',
    inputSchema: {
      type: 'object',
      required: ['text'],
      properties: {
        text: { type: 'string', description: 'The peak list exactly as given. Do not clean it up or round it.' },
        label: { type: 'string', description: 'Where it came from, e.g. paper reference or lab notebook.' },
        url: { type: 'string' },
      },
    },
  },
  {
    name: 'import_nmr_file',
    description:
      'Import real NMR data from NMR-STAR (.str, BMRB), NMReDATA (.sdf/.nmredata with 2D structure + 1D/2D peaks), JCAMP-DX (.jdx/.dx with LTTB real trace), Bruker peaklist.xml, or MestReNova CSV/TSV. Returns verified spectra, sources (with SHA-256 digest), and molecule when present.',
    inputSchema: {
      type: 'object',
      properties: {
        file_path: { type: 'string', description: 'Local stdio only: path to the NMR file on disk.' },
        content: { type: 'string', description: 'Raw file content (works in both stdio and HTTP mode).' },
        filename: { type: 'string', description: 'Optional filename for auto-detecting format.' },
        format: { type: 'string', enum: ['auto', 'nmr-star', 'nmredata', 'jcamp-dx', 'bruker-xml', 'mnova-csv', 'text'] },
        label: { type: 'string' },
        url: { type: 'string' },
      },
    },
  },
  {
    name: 'fetch_nmr_reference',
    description:
      'Fetch real, citable measured NMR data directly from open public databases (BMRB API v2, nmrXiv REST API, or NMRShiftDB2) with verbatim provenance covers, 2D correlations and SHA-256 digest.',
    inputSchema: {
      type: 'object',
      required: ['database'],
      properties: {
        database: { type: 'string', enum: ['bmrb', 'nmrxiv', 'nmrshiftdb2'] },
        id: { type: 'string', description: 'Entry ID, e.g. "bmse000839" for BMRB.' },
        query: { type: 'string', description: 'Compound name or SMILES search term.' },
      },
    },
  },
  {
    name: 'layout_molecule',
    description:
      'Generate clean 2D molecular coordinates, wedge/dash stereobonds, collision-free atom numbering (numAt), 1-WL topological symmetry orbits, stereocenters and diastereotopic CH2 flags from SMILES or a V2000 Molfile. Auto-uses OpenChemLib if installed, else zero-dep built-in engine.',
    inputSchema: {
      type: 'object',
      properties: {
        smiles: { type: 'string', description: 'SMILES string, e.g. "CC1CCC(=C(C)C)C(=O)C1".' },
        molfile: { type: 'string', description: 'V2000 Molfile text.' },
        numbering: { type: 'object', description: 'Optional map from atom id/index to display number.' },
      },
    },
  },
  {
    name: 'analyze_nmr_signals',
    description:
      'Run deterministic physical-organic & CASE utilities (computational helpers — never substitutes for measured data): Hoye recursive J deconvolution from raw line positions, Gottlieb/Fulmer solvent impurity detection, Karplus/HLA dihedral angle inversion, Pretsch/Shoolery shift increment estimates, HRMS exact mass & isotopic cluster, 2nd-order QM spin-system simulation, or CASE/LSD/SURGE step progression & difficulty scoring.',
    inputSchema: {
      type: 'object',
      required: ['action'],
      properties: {
        action: {
          type: 'string',
          enum: ['hoye', 'solvent', 'karplus', 'increment', 'hrms', 'qm_simulate', 'case_progression', 'difficulty'],
        },
        params: { type: 'object', description: 'Action-specific parameters.', additionalProperties: true },
      },
    },
  },
  {
    name: 'validate_nmr_walkthrough',
    description:
      'Check a walkthrough spec without building it. Returns errors, warnings, structured self-healing diagnostics (JSON Pointer + code), full provenance ledger, and graph-theoretic chemistry summary (BFS HSQC/COSY/HMBC bond-path checks, DEPT consistency, 1-WL symmetry, stereocenters).',
    inputSchema: { type: 'object', properties: { spec: SPEC_SCHEMA, strict: STRICT }, required: ['spec'] },
  },
  {
    name: 'build_nmr_walkthrough',
    description:
      "Build a click-to-advance, bilingual (中文/English) NMR structure-solving walkthrough as one self-contained offline HTML page (supporting 1D/2D/IR/HRMS, DEPT phases, J-trees, stereobonds, interactive J-ruler, B0 QM field slider, pick-peak/atom quizzes, chemistry-aware TTS, and full provenance ledger). Also supports exporting to NMReDATA, Anki, Marp, LaTeX or Web Component.",
    inputSchema: {
      type: 'object',
      required: ['spec'],
      properties: {
        spec: SPEC_SCHEMA,
        strict: STRICT,
        output_path: { type: 'string', description: 'Local stdio only. Output .html file path.' },
        format: { type: 'string', enum: ['artifact', 'standalone'] },
        export_format: {
          type: 'string',
          enum: ['nmredata', 'anki', 'marp', 'tex', 'webcomponent'],
          description: 'Optional extra export format returned alongside the build summary.',
        },
        return_html: { type: 'boolean', description: 'Also return the HTML text in the result.' },
      },
    },
    _meta: { ui: { resourceUri: 'ui://nmr-walkthrough/player' } },
  },
];

function outputDir() {
  if (process.env.NMR_WALKTHROUGH_DIR) return process.env.NMR_WALKTHROUGH_DIR;
  const cwd = process.cwd();
  try {
    if (cwd !== '/' && cwd !== homedir()) {
      accessSync(cwd, constants.W_OK);
      return join(cwd, 'nmr-walkthroughs');
    }
  } catch {}
  return join(homedir(), 'nmr-walkthroughs');
}

async function call(name, args = {}, http = false) {
  if (args.strict !== undefined && typeof args.strict !== 'boolean')
    throw new Error('strict must be a boolean');
  if (name === 'nmr_walkthrough_guide')
    return [
      read('STYLE-GUIDE.md'),
      '# Spec schema\n\n' + read('SCHEMA.md'),
      '# Example spec\n\n```json\n' + read('examples/ethyl-crotonate.json') + '\n```',
    ].join('\n\n---\n\n');
  if (name === 'parse_nmr_peak_list') {
    if (typeof args.text !== 'string') throw new Error('text must be a string');
    const r = parsePeakList(args.text, { label: args.label, url: args.url });
    return JSON.stringify(
      {
        sources: r.source ? [r.source] : [],
        spectra: r.spectra,
        notes: r.notes,
        unparsed: r.unparsed,
        solventHints: r.solventHints,
      },
      null,
      1
    );
  }
  if (name === 'import_nmr_file') {
    if (args.file_path !== undefined) {
      if (http) throw new Error('file_path is local only. Pass raw content in HTTP mode.');
      return JSON.stringify(
        importNMRFile(args.file_path, { format: args.format || 'auto', label: args.label, url: args.url }),
        null,
        2
      );
    }
    if (typeof args.content !== 'string') throw new Error('Supply content or local file_path');
    return JSON.stringify(
      importNMRText(args.content, {
        filename: args.filename || '',
        format: args.format || 'auto',
        label: args.label,
        url: args.url,
      }),
      null,
      2
    );
  }
  if (name === 'fetch_nmr_reference') {
    const res = await fetchNMRReference({ database: args.database, id: args.id, query: args.query });
    return JSON.stringify(res, null, 2);
  }
  if (name === 'layout_molecule') {
    const res = await layoutMolecule({ smiles: args.smiles, molfile: args.molfile, numbering: args.numbering });
    return JSON.stringify(res, null, 2);
  }
  if (name === 'analyze_nmr_signals') {
    const p = args.params || {};
    let out;
    if (args.action === 'hoye') out = deconvolveMultipletHoye(p.lines, { mhz: p.mhz, tolHz: p.tolHz, intensities: p.intensities });
    else if (args.action === 'solvent') out = detectSolventImpurities(p.peaks, { nucleus: p.nucleus, solvent: p.solvent, tol: p.tol });
    else if (args.action === 'karplus') out = karplusDihedral(p.jHz, p);
    else if (args.action === 'increment') out = estimateShiftIncrement(p.kind, p.substituents);
    else if (args.action === 'hrms') out = hrmsExactMass(p.formula, { adduct: p.adduct, observedMz: p.observedMz });
    else if (args.action === 'qm_simulate') out = simulateSpinSystemQM(p.spins, p.couplings, p.mhz);
    else if (args.action === 'case_progression') out = analyzeCaseProgression(p.spec, { runExternal: !http && p.runExternal !== false });
    else if (args.action === 'difficulty') out = scoreDifficulty(p.spec);
    else throw new Error('Unknown analyze action: ' + args.action);
    return JSON.stringify(out, null, 2);
  }
  if (name === 'validate_nmr_walkthrough') {
    const { errors, warnings, provenance, diagnostics, chemistry } = validate(args.spec, { strict: args.strict });
    if (provenance)
      provenance.untraced = provenance.rows.filter(x => ['unmatched', 'unsourced'].includes(x.status));
    return JSON.stringify({ ok: !errors.length, errors, warnings, diagnostics, chemistry, provenance }, null, 2);
  }
  if (name === 'build_nmr_walkthrough') {
    if (http && args.output_path !== undefined)
      throw new Error('output_path is local only. HTTP builds return HTML directly.');
    const { html, warnings, provenance, chemistry, handover } = build(args.spec, {
      format: args.format,
      strict: args.strict,
    });
    const out = http ? null : savePage(args, html);
    const exported = args.export_format ? exportSpec(args.spec, args.export_format, { strict: args.strict }) : undefined;
    const head = JSON.stringify(
      {
        path: out,
        bytes: sizeOf(html),
        steps: args.spec.steps.length,
        warnings,
        provenance,
        chemistry,
        handover,
        ...(exported !== undefined ? { exported_format: args.export_format, exported } : {}),
        tell_the_user:
          'Summarize the handover. Distinguish estimated values and experiment-level evidence from matched numbers and pairs.',
      },
      null,
      2
    );
    return http || args.return_html ? head + '\n\n' + html : head;
  }
  throw new Error('Unknown tool: ' + name);
}

function savePage(args, html) {
  if (args.output_path !== undefined) {
    const file = resolve(args.output_path);
    if (!['.htm', '.html'].includes(extname(file).toLowerCase()))
      throw new Error('output_path must be an HTML file');
    mkdirSync(dirname(file), { recursive: true });
    writeFileSync(file, html);
    return file;
  }
  const title = args.spec.shortTitle || args.spec.title;
  const text = typeof title === 'string' ? title : title.en || title.zh;
  const slug =
    text
      .toLowerCase()
      .replace(/[^a-z0-9]+/g, '-')
      .slice(0, 100)
      .replace(/^-|-$/g, '') || 'walkthrough';
  const dir = resolve(outputDir());
  mkdirSync(dir, { recursive: true });
  for (let n = 1; ; n++) {
    const file = join(dir, slug + (n === 1 ? '' : '-' + n) + '.html');
    try {
      writeFileSync(file, html, { flag: 'wx' });
      return file;
    } catch (e) {
      if (e.code !== 'EEXIST') throw e;
    }
  }
}

async function handle(msg, { http = false } = {}) {
  const { id, method, params } = msg || {};
  if (id === undefined || id === null) return null;
  const ok = result => ({ jsonrpc: '2.0', id, result });
  if (method === 'initialize')
    return ok({
      protocolVersion: params?.protocolVersion || '2025-06-18',
      capabilities: { tools: {}, resources: {} },
      serverInfo: { name: 'nmr-walkthrough', version: '2.0.0' },
      instructions:
        "Builds click-to-advance bilingual NMR structure-solving walkthroughs from real, sourced data. Call nmr_walkthrough_guide first. Ingest real data via parse_nmr_peak_list, import_nmr_file (NMR-STAR/NMReDATA/JCAMP/Bruker/Mnova) or fetch_nmr_reference (BMRB/nmrXiv/NMRShiftDB2). Generate clean 2D coordinates with layout_molecule, run deterministic checks with analyze_nmr_signals and validate_nmr_walkthrough, then build_nmr_walkthrough.",
    });
  if (method === 'ping') return ok({});
  if (method === 'tools/list') return ok({ tools: TOOLS });
  if (method === 'resources/list')
    return ok({
      resources: [
        {
          uri: 'ui://nmr-walkthrough/player',
          name: 'NMR Walkthrough Interactive Player',
          mimeType: 'text/html;profile=mcp-app',
          description: 'Self-contained bilingual NMR walkthrough viewer resource for MCP App hosts.',
        },
      ],
    });
  if (method === 'resources/read') {
    if (params?.uri === 'ui://nmr-walkthrough/player') {
      const sample = jsonFile(join(here, 'examples/vanillin.json'));
      const { html } = build(sample, { format: 'standalone' });
      return ok({ contents: [{ uri: params.uri, mimeType: 'text/html;profile=mcp-app', text: html }] });
    }
    return { jsonrpc: '2.0', id, error: { code: -32602, message: 'Unknown resource: ' + params?.uri } };
  }
  if (method === 'tools/call') {
    try {
      const args = { ...(params?.arguments || {}) };
      return ok({ content: [{ type: 'text', text: await call(params?.name, args, http) }] });
    } catch (e) {
      return ok({ content: [{ type: 'text', text: e.message }], isError: true });
    }
  }
  return { jsonrpc: '2.0', id, error: { code: -32601, message: 'Method not found: ' + method } };
}

if (process.argv[2] === '--http') {
  const { createServer } = await import('node:http');
  const port = Number(
    argVal('--http')?.startsWith('--') || !argVal('--http') ? (process.env.PORT ?? 8765) : argVal('--http')
  );
  if (!Number.isInteger(port) || port < 0 || port > 65535) throw new Error('Invalid HTTP port');
  const host = argVal('--host') || '127.0.0.1';
  const token = process.env.NMR_MCP_TOKEN || '';
  const MAX = 4 * 1024 * 1024;
  if (!['127.0.0.1', 'localhost', '::1'].includes(host) && !token.trim())
    throw new Error('Set NMR_MCP_TOKEN before binding a non-loopback HTTP host');
  const server = createServer((req, res) => {
    const reply = (code, body, type = 'application/json') => {
      res.writeHead(code, { 'content-type': type });
      res.end(body);
    };
    const origin = req.headers.origin;
    if (origin) {
      const local = ['localhost', '127.0.0.1', '[::1]'].map(h => `http://${h}:${server.address().port}`);
      if (!local.includes(origin) && origin !== process.env.NMR_MCP_ORIGIN)
        return reply(403, '{"error":"origin denied"}');
      res.setHeader('access-control-allow-origin', origin);
      res.setHeader('vary', 'Origin');
      res.setHeader(
        'access-control-allow-headers',
        'content-type, authorization, mcp-protocol-version, mcp-session-id'
      );
      res.setHeader('access-control-allow-methods', 'POST, OPTIONS');
    }
    const path = (req.url || '/').split('?')[0];
    if (req.method === 'OPTIONS') return reply(204, '');
    if (req.method === 'GET' && (path === '/' || path === '/health'))
      return reply(200, `nmr-walkthrough MCP server v${VERSION}. POST JSON-RPC to /mcp\n`, 'text/plain; charset=utf-8');
    if (path !== '/mcp') return reply(404, '{"error":"not found"}');
    if (req.method !== 'POST') return reply(405, '{"error":"use POST"}');
    if (token && req.headers.authorization !== 'Bearer ' + token) return reply(401, '{"error":"unauthorized"}');
    const chunks = [];
    let size = 0;
    req.on('data', chunk => {
      if (res.writableEnded) return;
      size += chunk.length;
      if (size > MAX) {
        reply(413, '{"error":"too large"}');
        return;
      }
      chunks.push(chunk);
    });
    req.on('end', async () => {
      if (res.writableEnded) return;
      const body = Buffer.concat(chunks).toString('utf8');
      let msg;
      try {
        msg = JSON.parse(body);
      } catch {
        return reply(
          400,
          JSON.stringify({ jsonrpc: '2.0', id: null, error: { code: -32700, message: 'Parse error' } })
        );
      }
      const out = Array.isArray(msg)
        ? (await Promise.all(msg.map(m => handle(m, { http: true })))).filter(Boolean)
        : await handle(msg, { http: true });
      if (!out || (Array.isArray(out) && !out.length)) return reply(202, '');
      reply(200, JSON.stringify(out));
    });
  }).listen(port, host, () => {
    console.error(
      `nmr-walkthrough MCP server v${VERSION} listening on http://${host}:${server.address().port}/mcp` +
        (token ? ' (bearer token required)' : '')
    );
  });
} else if (!process.argv[2]) {
  const send = m => process.stdout.write(JSON.stringify(m) + '\n');
  let chain = Promise.resolve();
  createInterface({ input: process.stdin }).on('line', line => {
    if (!line.trim()) return;
    chain = chain.then(async () => {
      let msg;
      try {
        msg = JSON.parse(line);
      } catch {
        return send({ jsonrpc: '2.0', id: null, error: { code: -32700, message: 'Parse error' } });
      }
      const out = await handle(msg);
      if (out) send(out);
    });
  });
}

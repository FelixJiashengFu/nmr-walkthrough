#!/usr/bin/env node
// NMR walkthrough MCP server v3.0.0 (zero runtime dependencies; optional MIT/BSD plugins auto-detected).
//   node server.mjs                                                stdio MCP transport (default)
//   node server.mjs --http [port] [--host 127.0.0.1]               Streamable HTTP MCP on /mcp
//   node server.mjs --build spec.json out.html [--standalone] [--strict]
//   node server.mjs --audit spec.json [--strict]
//   node server.mjs --verify spec.json
//   node server.mjs --parse peaks.txt [--label "where it came from"]
//   node server.mjs --import file [--format auto|nmr-star|nmredata|jcamp-dx|bruker-xml|mnova-csv|bruker-1r|bruker-fid|varian-fid|jeol-jdf|nmrium]
//   node server.mjs --fetch <bmrb|nmrxiv|nmrshiftdb2|np-mrd|pubchem> <id-or-query>
//   node server.mjs --layout <smiles>
//   node server.mjs --analyze <case|difficulty|lsd|hrms|karplus|hoye|predict_shifts|dp4_plus|fuzzy_hmbc|stereo_verify|dosy_analyze|multinucleus_info|process_fid|synthesize_fid|gsd_deconvolve|dnmr_exchange> <arg>
//   node server.mjs --export <nmredata|nmrium|acs|rsc|angewandte|markdown|latex|html-exp|quiz|anki|marp|tex|webcomponent> spec.json outFile
//   node server.mjs --studio [spec.json] [port]                    Local visual Studio Pro on 127.0.0.1
import { readFileSync, readdirSync, writeFileSync, mkdirSync, accessSync, constants } from 'node:fs';
import { homedir } from 'node:os';
import { fileURLToPath } from 'node:url';
import { dirname, join, resolve, extname, basename } from 'node:path';
import { createInterface } from 'node:readline';
import { audit, build, validate } from './lib/build.mjs';
import { parsePeakList } from './lib/peaks.mjs';
import {
  fetchNMRReference,
  importBrukerDataset,
  importNMRFile,
  importNMRText,
  parseBruker1r,
  parseBrukerFID,
  parseJeolJDF,
  parseNMRiumJSON,
  parseVarianFID,
} from './lib/importers.mjs';
import { layoutMolecule } from './lib/layout.mjs';
import {
  compressTraceLTTB,
  deconvolveMultipletHoye,
  decompressTraceLTTB,
  detectSolventImpurities,
  estimateShiftIncrement,
  hrmsExactMass,
  karplusDihedral,
  simulateSpinSystemQM,
} from './lib/algorithms.mjs';
import { analyzeCaseProgression, scoreDifficulty, toLSDInput } from './lib/case.mjs';
import { exportNMRiumJSON, exportQuizPack, exportSpec, formatExperimentalText } from './lib/exporters.mjs';
import { deconvolveGSD, processFID, simulateDNMRExchange, synthesizeFIDFromPeaks } from './lib/dsp.mjs';
import {
  compareShiftsToMolecule,
  diagnoseFuzzyCorrelations,
  predictAtomShifts,
  scoreCandidatesDP4Plus,
} from './lib/predictor.mjs';
import {
  EXPERIMENT_2D_META,
  NUCLEI_DB,
  analyzeDOSY,
  analyzeMultinucleusCoupling,
  analyzeStereochemistry,
  estimateNOEDistances,
} from './lib/stereo.mjs';

const VERSION = '3.0.0';
const here = dirname(fileURLToPath(import.meta.url));
const read = f => readFileSync(join(here, f), 'utf8');
const strict = process.argv.includes('--strict');
const jsonFile = path => JSON.parse(readFileSync(path, 'utf8').replace(/^\uFEFF/, ''));
const sizeOf = text => Buffer.byteLength(String(text ?? ''), 'utf8');
const argVal = name => {
  const idx = process.argv.indexOf(name);
  return idx > -1 ? process.argv[idx + 1] : undefined;
};

const jsonReplacer = (_key, val) => (ArrayBuffer.isView(val) ? Array.from(val) : val);
const toJSON = (val, indent = 2) => JSON.stringify(val, jsonReplacer, indent);

// ---------- Shared v3.0 Helpers (Import, Verify, DSP, Publication Export) ----------

const BINARY_FILE_RE = /(?:^|[/\\])(?:1r|1i|2rr|fid|ser|.*\.jdf)$/i;
const SOLVENT_ASSIGN_RE = /^(?:CHCl3|CDCl3|DMSO(?:-d6)?|CD3OD|MeOD|H2O|HDO|D2O|C6D6|CD2Cl2|acetone(?:-d6)?|TMS|solvent)$/i;

function base64ToUint8(b64) {
  const clean = String(b64 ?? '').replace(/^data:[^;]+;base64,/i, '');
  const buf = Buffer.from(clean, 'base64');
  return new Uint8Array(buf.buffer, buf.byteOffset, buf.byteLength);
}

function importUnifiedPayload(args = {}, { http = false } = {}) {
  const opts = args.options || {};
  const fmt = String(args.format || 'auto').toLowerCase();

  // 1) Multi-file map (Bruker folder/set, Varian procpar+fid, or single binary/text entry).
  if (args.files && typeof args.files === 'object' && !Array.isArray(args.files)) {
    const entries = Object.entries(args.files);
    if (!entries.length) throw new Error('files map is empty');
    const normMap = {};
    for (const [k, v] of entries) {
      if (v == null) continue;
      if (typeof v === 'string' && BINARY_FILE_RE.test(k)) {
        normMap[k] = base64ToUint8(v);
      } else {
        normMap[k] = v;
      }
    }
    const keysLower = Object.keys(normMap).map(k => basename(k.replace(/\\/g, '/')).toLowerCase());
    const hasBruker1r = keysLower.includes('1r');
    const hasAcqus = keysLower.includes('acqus') || keysLower.includes('acqu');
    const hasProcs = keysLower.includes('procs') || keysLower.includes('proc');
    const hasProcpar = keysLower.includes('procpar');
    const hasFid = keysLower.includes('fid');
    const jdfKey = Object.keys(normMap).find(k => /\.jdf$/i.test(k));

    if (fmt === 'bruker-1r' || fmt === 'bruker-fid' || hasBruker1r || (hasFid && hasAcqus) || (hasProcs && hasBruker1r)) {
      return importBrukerDataset(normMap, opts);
    }
    if (fmt === 'varian-fid' || (hasFid && hasProcpar)) {
      const fidEntry = Object.entries(normMap).find(([k]) => basename(k.replace(/\\/g, '/')).toLowerCase() === 'fid')?.[1];
      const ppEntry = Object.entries(normMap).find(([k]) => basename(k.replace(/\\/g, '/')).toLowerCase() === 'procpar')?.[1];
      return parseVarianFID(fidEntry, ppEntry);
    }
    if (jdfKey) {
      return parseJeolJDF(normMap[jdfKey], opts);
    }
    const [firstName, firstVal] = entries[0];
    return importNMRText(typeof firstVal === 'string' ? firstVal : Buffer.from(firstVal).toString('utf8'), {
      filename: firstName,
      format: fmt,
      label: args.label,
      url: args.url,
    });
  }

  // 2) Single base64-encoded binary payload (Bruker 1r/fid, Varian fid, JEOL .jdf).
  if (typeof args.content_base64 === 'string' && args.content_base64.length) {
    const bytes = base64ToUint8(args.content_base64);
    const fname = String(args.filename || '');
    const ext = extname(fname).toLowerCase();
    const base = basename(fname).toLowerCase();
    const magic = Buffer.from(bytes.subarray(0, 8)).toString('ascii');
    if (fmt === 'jeol-jdf' || (fmt === 'auto' && (ext === '.jdf' || magic === 'JEOL.NMR'))) {
      return parseJeolJDF(bytes, opts);
    }
    if (fmt === 'bruker-1r' || (fmt === 'auto' && base === '1r')) {
      return parseBruker1r(bytes, args.procs || opts.procs || {}, args.acqus || opts.acqus || null);
    }
    if (fmt === 'bruker-fid') {
      return parseBrukerFID(bytes, args.acqus || opts.acqus || {});
    }
    if (fmt === 'varian-fid' || (fmt === 'auto' && (args.procpar || opts.procpar))) {
      return parseVarianFID(bytes, args.procpar || opts.procpar || null);
    }
    if (fmt === 'nmrium' || ext === '.nmrium') {
      return parseNMRiumJSON(Buffer.from(bytes).toString('utf8'), { label: args.label || fname });
    }
    return importNMRText(Buffer.from(bytes).toString('utf8'), {
      filename: fname,
      format: fmt,
      label: args.label,
      url: args.url,
    });
  }

  // 3) Local file path (stdio / CLI only).
  if (args.file_path !== undefined) {
    if (http) throw new Error('file_path is local only. Pass raw content, content_base64, or files in HTTP mode.');
    return importNMRFile(args.file_path, {
      format: fmt,
      label: args.label,
      url: args.url,
      ...opts,
    });
  }

  // 4) Raw text content (NMRium JSON, NMR-STAR, NMReDATA, JCAMP-DX, Bruker XML, Mnova CSV, peak list).
  if (typeof args.content === 'string') {
    return importNMRText(args.content, {
      filename: args.filename || '',
      format: fmt,
      label: args.label,
      url: args.url,
      ...opts,
    });
  }
  throw new Error('Supply content, content_base64, files, or local file_path');
}

function matchAtomsFromAssignment(labelText, mol) {
  if (!labelText || !mol?.atoms?.length) return [];
  const raw = String(labelText)
    .replace(/\*\*(.+?)\*\*/g, '$1')
    .replace(/_\{(.+?)\}/g, '$1')
    .replace(/\^\{(.+?)\}/g, '$1')
    .trim();
  if (!raw || SOLVENT_ASSIGN_RE.test(raw)) return [];

  const found = new Set();
  const byId = new Map(mol.atoms.map(a => [a.id, a]));
  const byNum = new Map();
  for (const a of mol.atoms) {
    if (a.num != null) {
      const k = String(a.num);
      if (!byNum.has(k)) byNum.set(k, []);
      byNum.get(k).push(a.id);
    }
  }

  // Split multi-atom labels like "H-2 + H-6", "C-3/C-5", "H-2, H-6"
  for (const part of raw.split(/\s*(?:\+|\/|,|，|、|\band\b)\s*/i)) {
    const clean = part.replace(/\([^)]*\)/g, '').trim();
    if (!clean) continue;
    if (byId.has(clean)) {
      found.add(clean);
      continue;
    }
    const mAtom = clean.match(/^(?:[CH])-?(\d+'?|[A-Za-z0-9']+)$/);
    if (mAtom) {
      const key = mAtom[1];
      if (byId.has('C' + key)) {
        found.add('C' + key);
        continue;
      }
      if (byNum.has(key)) {
        for (const aid of byNum.get(key)) found.add(aid);
        continue;
      }
    }
    // Match functional group labels directly (e.g. "CHO", "OCH3", "OH", "COOH")
    const groupClean = clean.replace(/^[CH][–-]/, '').replace(/\s+/g, '');
    const exactLabel = mol.atoms.filter(a => a.label && a.label.replace(/_\{(.+?)\}/g, '$1') === groupClean);
    if (exactLabel.length === 1) {
      found.add(exactLabel[0].id);
      continue;
    }
    if (/^OCH3|OMe$/i.test(groupClean)) {
      const ch3OnO = mol.atoms.find(
        a =>
          /^CH3$/i.test(String(a.label || '')) &&
          (mol.bonds || []).some(b => {
            const otherId = b.a === a.id ? b.b : b.b === a.id ? b.a : null;
            const other = otherId ? byId.get(otherId) : null;
            return other && /^O/i.test(String(other.el || other.label || ''));
          })
      );
      if (ch3OnO) found.add(ch3OnO.id);
    }
  }
  return [...found];
}

function extractSpecObservations(spec) {
  const assignedMap = {};
  for (const st of spec?.steps || []) {
    if (st?.assign && typeof st.assign === 'object') {
      for (const [k, v] of Object.entries(st.assign)) {
        assignedMap[k] = typeof v === 'string' ? v : v?.en || v?.zh || '';
      }
    }
  }
  const mol = spec?.molecule || null;
  const assignedC13 = {};
  const assignedH1 = {};
  const obsC13 = [];
  const obsH1 = [];

  for (const sp of spec?.spectra || []) {
    if (sp.kind && sp.kind !== '1d') continue;
    for (const p of sp.peaks || []) {
      const assignLbl = assignedMap[p.id] || '';
      if (p.solvent === true || p.kind === 'solvent' || (assignLbl && SOLVENT_ASSIGN_RE.test(assignLbl.trim()))) continue;
      const ppm = Number.isFinite(p.ppm)
        ? p.ppm
        : Array.isArray(p.span) && p.span.length === 2
          ? (p.span[0] + p.span[1]) / 2
          : null;
      if (!Number.isFinite(ppm)) continue;

      const atomIds =
        Array.isArray(p.atoms) && p.atoms.length ? p.atoms : matchAtomsFromAssignment(assignLbl, mol);
      if (sp.nucleus === '13C') {
        obsC13.push({ id: p.id, ppm, ...(p.type ? { type: p.type } : {}), ...(p.intensity ? { intensity: p.intensity } : {}) });
        for (const aid of atomIds) if (assignedC13[aid] === undefined) assignedC13[aid] = ppm;
      } else if (sp.nucleus === '1H') {
        obsH1.push({ id: p.id, ppm, ...(p.nH ? { nH: p.nH } : {}), ...(p.mult ? { mult: p.mult } : {}) });
        for (const aid of atomIds) if (assignedH1[aid] === undefined) assignedH1[aid] = ppm;
      }
    }
  }

  const correlations = [];
  for (const st of spec?.steps || []) {
    for (const ar of st?.arrows || []) {
      if (ar?.from && ar?.to && ar?.kind) {
        correlations.push({ from: ar.from, to: ar.to, kind: ar.kind });
      }
    }
  }

  return { assignedC13, assignedH1, obsC13, obsH1, correlations };
}

function runVerificationReport(spec, opts = {}) {
  if (!spec || typeof spec !== 'object') throw new Error('verify requires a walkthrough spec object');
  const mol = spec.molecule || null;
  const obs = extractSpecObservations(spec);

  const shifts = mol ? predictAtomShifts(mol) : null;
  const comparison =
    mol && (Object.keys(obs.assignedC13).length || Object.keys(obs.assignedH1).length)
      ? compareShiftsToMolecule(mol, { c13: obs.assignedC13, h1: obs.assignedH1 }, { predictions: shifts })
      : mol
        ? compareShiftsToMolecule(mol, { c13: {}, h1: {} }, { predictions: shifts })
        : null;

  const candidates = Array.isArray(opts.candidates) && opts.candidates.length
    ? opts.candidates
    : Array.isArray(spec.candidates) && spec.candidates.length
      ? spec.candidates
      : null;

  const dp4 = candidates
    ? scoreCandidatesDP4Plus(candidates, {
        h1: obs.obsH1,
        c13: obs.obsC13,
        correlations: obs.correlations,
      })
    : null;

  const fuzzy = mol && obs.correlations.length ? diagnoseFuzzyCorrelations(mol, obs.correlations) : null;

  const noeRestraints = Array.isArray(opts.noe_restraints) && opts.noe_restraints.length
    ? opts.noe_restraints
    : Array.isArray(spec.noe_restraints) && spec.noe_restraints.length
      ? spec.noe_restraints
      : null;
  const stereo = noeRestraints
    ? {
        noe: estimateNOEDistances(noeRestraints),
        ...(opts.stereoOpts ? { stereochemistry: analyzeStereochemistry({ ...opts.stereoOpts, noePeaks: noeRestraints }) } : {}),
      }
    : opts.stereoOpts
      ? { stereochemistry: analyzeStereochemistry(opts.stereoOpts) }
      : null;

  return {
    shifts,
    comparison,
    dp4,
    fuzzy,
    stereo,
    observedCounts: {
      assigned13C: Object.keys(obs.assignedC13).length,
      assigned1H: Object.keys(obs.assignedH1).length,
      unassigned13C: obs.obsC13.length,
      unassigned1H: obs.obsH1.length,
      correlations: obs.correlations.length,
    },
    provenance: {
      predicted: true,
      derived: true,
      measured: false,
      note: 'HOSE shift predictions, Δδ metrics, DP4+ probabilities, fuzzy-correlation diagnostics, and stereo scores are computational verification aids and never replace measured experimental data.',
    },
  };
}

function runDspAction(action, payload = {}) {
  const act = String(action || '').toLowerCase();
  if (act === 'process_fid') {
    const fidInput = payload.fid || payload;
    const rawParams = payload.params || payload;
    const params = {
      ...rawParams,
      ...(rawParams.baseline === undefined && rawParams.alsBaseline !== undefined ? { baseline: rawParams.alsBaseline } : {}),
    };
    const result = processFID(fidInput, params);
    const specY = result?.real || result?.re;
    const lttbTrace =
      result?.ppm?.length && specY?.length
        ? compressTraceLTTB(Array.from(result.ppm), Array.from(specY), payload.maxTracePoints || 900)
        : null;
    return { result, lttbTrace };
  }
  if (act === 'synthesize_fid') {
    const peaks = Array.isArray(payload.peaks) ? payload.peaks : [];
    const opts = {
      ...payload,
      ...(payload.noiseLevel === undefined && payload.noise !== undefined ? { noiseLevel: payload.noise } : {}),
    };
    const result = synthesizeFIDFromPeaks(peaks, opts);
    return { result };
  }
  if (act === 'gsd' || act === 'gsd_deconvolve') {
    let ppm = payload.ppm || payload.x;
    let intensity = payload.intensity || payload.y || payload.re;
    if ((!ppm || !intensity) && payload.trace) {
      const dec = decompressTraceLTTB(payload.trace);
      ppm = dec.xs;
      intensity = dec.ys;
    }
    const opts = {
      ...payload,
      ...(payload.maxPeaks === undefined && payload.maxComponents !== undefined ? { maxPeaks: payload.maxComponents } : {}),
    };
    const result = deconvolveGSD(ppm, intensity, opts);
    return { result };
  }
  if (act === 'dnmr' || act === 'dnmr_exchange') {
    const result = simulateDNMRExchange(payload);
    return { result };
  }
  throw new Error(`Unsupported DSP action "${action}". Choose process_fid, synthesize_fid, gsd, or dnmr`);
}

function runPublicationExport(spec, format, opts = {}) {
  const fmt = String(format || 'acs').toLowerCase();
  let content;
  let ext;
  let mime;

  if (fmt === 'html' && opts.experimental !== true && !opts.forPublicationTool) {
    content = build(spec, { format: 'standalone', strict: Boolean(opts.strict) }).html;
    ext = 'html';
    mime = 'text/html; charset=utf-8';
  } else if (fmt === 'html' || fmt === 'html-exp') {
    content = formatExperimentalText(spec, { ...opts, style: 'html' });
    ext = 'html';
    mime = 'text/html; charset=utf-8';
  } else if (fmt === 'acs' || fmt === 'rsc' || fmt === 'angewandte') {
    content = formatExperimentalText(spec, { ...opts, style: fmt });
    ext = 'txt';
    mime = 'text/plain; charset=utf-8';
  } else if (fmt === 'markdown' || fmt === 'markdown-exp') {
    content = formatExperimentalText(spec, { ...opts, style: 'markdown' });
    ext = 'md';
    mime = 'text/markdown; charset=utf-8';
  } else if (fmt === 'latex' || fmt === 'latex-exp') {
    content = formatExperimentalText(spec, { ...opts, style: 'latex' });
    ext = 'tex';
    mime = 'application/x-tex; charset=utf-8';
  } else if (fmt === 'nmrium') {
    content = exportNMRiumJSON(spec, { stringify: true, pretty: true });
    ext = 'nmrium';
    mime = 'application/json; charset=utf-8';
  } else if (fmt === 'quiz') {
    content = JSON.stringify(exportQuizPack(spec, opts), null, 2) + '\n';
    ext = 'quiz.json';
    mime = 'application/json; charset=utf-8';
  } else {
    content = exportSpec(spec, fmt, opts);
    ext = { nmredata: 'sdf', sdf: 'sdf', anki: 'tsv', tsv: 'tsv', marp: 'md', md: 'md', tex: 'tex', webcomponent: 'js', wc: 'js', js: 'js' }[fmt] || fmt;
    mime =
      ext === 'sdf'
        ? 'chemical/x-mdl-sdfile; charset=utf-8'
        : ext === 'js'
          ? 'application/javascript; charset=utf-8'
          : 'text/plain; charset=utf-8';
  }

  return {
    format: fmt,
    filename: `walkthrough.${ext}`,
    mime,
    content,
    text: content,
  };
}

// ---------- CLI Dispatch ----------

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
      console.error(
        'usage: node server.mjs --import file [--format auto|nmr-star|nmredata|jcamp-dx|bruker-xml|mnova-csv|bruker-1r|bruker-fid|varian-fid|jeol-jdf|nmrium]'
      );
      return 2;
    }
    const res =
      f === '-'
        ? importNMRText(readFileSync(0, 'utf8'), { format: argVal('--format') || 'auto', label: argVal('--label') })
        : importNMRFile(f, { format: argVal('--format') || 'auto', label: argVal('--label') });
    console.log(toJSON(res));
    return res.spectra?.length || res.re?.length || res.intensity?.length ? 0 : 1;
  }

  if (cmd === '--fetch') {
    const db = process.argv[3],
      q = process.argv[4];
    if (!db || !q) {
      console.error('usage: node server.mjs --fetch <bmrb|nmrxiv|nmrshiftdb2|np-mrd|pubchem> <id-or-query>');
      return 2;
    }
    const isId = (db === 'bmrb' && /^bmse\d+/i.test(q)) || (/^np-?mrd$/i.test(db) && /^NP\d+/i.test(q));
    const res = await fetchNMRReference({ database: db, ...(isId ? { id: q } : { query: q }) });
    console.log(toJSON(res));
    return 0;
  }

  if (cmd === '--layout') {
    const input = process.argv[3];
    if (!input) {
      console.error('usage: node server.mjs --layout <smiles>');
      return 2;
    }
    const res = await layoutMolecule({ smiles: input });
    console.log(toJSON(res));
    return 0;
  }

  if (cmd === '--verify') {
    const specPath = process.argv[3];
    if (!specPath) {
      console.error('usage: node server.mjs --verify spec.json');
      return 2;
    }
    const report = runVerificationReport(jsonFile(specPath));
    console.log(toJSON(report));
    return 0;
  }

  if (cmd === '--analyze') {
    const mode = process.argv[3],
      target = process.argv[4];
    if (!mode || !target) {
      console.error(
        'usage: node server.mjs --analyze <case|difficulty|lsd|hrms|karplus|hoye|predict_shifts|dp4_plus|fuzzy_hmbc|multinucleus_info|dosy_analyze|dnmr_exchange> <file-or-value>'
      );
      return 2;
    }
    if (mode === 'case') console.log(toJSON(analyzeCaseProgression(jsonFile(target))));
    else if (mode === 'difficulty') console.log(toJSON(scoreDifficulty(jsonFile(target))));
    else if (mode === 'lsd') console.log(toLSDInput(jsonFile(target)));
    else if (mode === 'hrms')
      console.log(toJSON(hrmsExactMass(target, { adduct: argVal('--adduct') || '[M+H]+' })));
    else if (mode === 'karplus') console.log(toJSON(karplusDihedral(Number(target))));
    else if (mode === 'hoye') {
      const vals = target.split(',').map(Number);
      const mhz = argVal('--mhz') ? Number(argVal('--mhz')) : null;
      console.log(toJSON(deconvolveMultipletHoye(vals, { mhz })));
    } else if (mode === 'predict_shifts') {
      const s = jsonFile(target);
      console.log(toJSON(predictAtomShifts(s.molecule || s)));
    } else if (mode === 'dp4_plus') {
      console.log(toJSON(runVerificationReport(jsonFile(target)).dp4));
    } else if (mode === 'fuzzy_hmbc') {
      console.log(toJSON(runVerificationReport(jsonFile(target)).fuzzy));
    } else if (mode === 'multinucleus_info') {
      const jHz = argVal('--j') ? Number(argVal('--j')) : null;
      const ppm = argVal('--ppm') ? Number(argVal('--ppm')) : null;
      console.log(toJSON(analyzeMultinucleusCoupling({ nucleus: target, observedJHz: jHz, shiftPpm: ppm })));
    } else if (mode === 'dnmr_exchange') {
      console.log(toJSON(simulateDNMRExchange(jsonFile(target))));
    } else if (mode === 'dosy_analyze') {
      console.log(toJSON(analyzeDOSY(jsonFile(target))));
    } else throw new Error('Unknown analyze mode: ' + mode);
    return 0;
  }

  if (cmd === '--export') {
    const [, , , format, specPath, outPath] = process.argv;
    if (!format || !specPath || !outPath) {
      console.error(
        'usage: node server.mjs --export <nmredata|nmrium|acs|rsc|angewandte|markdown|latex|html-exp|quiz|anki|marp|tex|webcomponent> spec.json outFile'
      );
      return 2;
    }
    const { content } = runPublicationExport(jsonFile(specPath), format, { strict, forPublicationTool: true });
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

const CLI_CMDS = ['--parse', '--build', '--audit', '--verify', '--import', '--fetch', '--layout', '--analyze', '--export'];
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
  let activeFile = specFile;
  let currentSpec = jsonFile(activeFile);
  const examplesDir = join(here, 'examples');
  const MAX_STUDIO_BODY = 16 * 1024 * 1024;

  const studioSrv = createServer(async (req, res) => {
    const send = (code, body, type = 'application/json') => {
      res.writeHead(code, { 'content-type': type });
      res.end(body);
    };
    const parsedUrl = new URL(req.url || '/', 'http://127.0.0.1');
    const path = parsedUrl.pathname;

    if (req.method === 'GET' && path === '/') return send(200, read('lib/studio.html'), 'text/html; charset=utf-8');
    if (req.method === 'GET' && path === '/api/spec') return send(200, toJSON({ file: activeFile, spec: currentSpec }, 0));
    if (req.method === 'GET' && path === '/api/examples') {
      const list = readdirSync(examplesDir)
        .filter(f => f.endsWith('.json'))
        .sort()
        .map(f => {
          const name = f.slice(0, -5);
          try {
            const s = jsonFile(join(examplesDir, f));
            return { name, file: f, formula: s.formula || null, title: s.title || name, shortTitle: s.shortTitle || name };
          } catch {
            return { name, file: f, formula: null, title: name, shortTitle: name };
          }
        });
      return send(200, toJSON({ ok: true, examples: list }, 0));
    }
    if (req.method === 'GET' && path === '/api/example') {
      const name = String(parsedUrl.searchParams.get('name') || '').replace(/\.json$/i, '');
      if (!/^[a-z0-9][a-z0-9_-]*$/i.test(name)) return send(400, '{"ok":false,"error":"invalid example name"}');
      const target = join(examplesDir, `${name}.json`);
      try {
        currentSpec = jsonFile(target);
        activeFile = target;
        return send(200, toJSON({ ok: true, name, file: target, spec: currentSpec }, 0));
      } catch {
        return send(404, '{"ok":false,"error":"example not found"}');
      }
    }

    if (req.method === 'POST') {
      const chunks = [];
      let total = 0;
      for await (const c of req) {
        total += c.length;
        if (total > MAX_STUDIO_BODY) return send(413, '{"ok":false,"error":"payload too large"}');
        chunks.push(c);
      }
      let body;
      try {
        body = JSON.parse(Buffer.concat(chunks).toString('utf8') || '{}');
      } catch {
        return send(400, '{"ok":false,"error":"invalid JSON body"}');
      }
      try {
        if (path === '/api/preview') {
          const check = validate(body.spec);
          let html = null;
          if (!check.errors.length) html = build(body.spec, { format: 'standalone' }).html;
          return send(200, toJSON({ errors: check.errors, warnings: check.warnings, diagnostics: check.diagnostics, html }, 0));
        }
        if (path === '/api/audit-strict') {
          const validation = validate(body.spec, { strict: true });
          const auditResult = validation.provenance || audit(body.spec);
          let difficulty = null;
          try {
            difficulty = scoreDifficulty(body.spec);
          } catch {}
          return send(
            200,
            toJSON(
              {
                ok: validation.errors.length === 0 && (auditResult?.summary?.unmatched || 0) === 0,
                audit: auditResult,
                validation,
                chemistry: validation.chemistry || null,
                difficulty,
                errors: validation.errors,
                warnings: validation.warnings,
                diagnostics: validation.diagnostics,
              },
              0
            )
          );
        }
        if (path === '/api/save') {
          currentSpec = body.spec;
          writeFileSync(activeFile, JSON.stringify(currentSpec, null, 1) + '\n');
          return send(200, toJSON({ ok: true, file: activeFile }, 0));
        }
        if (path === '/api/layout' || path === '/api/smiles') {
          const r = await layoutMolecule({ smiles: body.smiles, molfile: body.molfile, numbering: body.numbering });
          return send(200, toJSON(r, 0));
        }
        if (path === '/api/import' || path === '/api/import-binary') {
          const result = importUnifiedPayload(body, { http: true });
          return send(200, toJSON({ ok: true, result }, 0));
        }
        if (path === '/api/fetch') {
          const db = String(body.database || 'bmrb').toLowerCase();
          const q = body.id || body.query || '';
          const isId = (db === 'bmrb' && /^bmse\d+/i.test(q)) || (/^np-?mrd$/i.test(db) && /^NP\d+/i.test(q));
          const result = await fetchNMRReference({ database: db, ...(isId ? { id: q } : { query: q }) });
          return send(200, toJSON({ ok: true, result }, 0));
        }
        if (path === '/api/verify') {
          const report = runVerificationReport(body.spec, {
            candidates: body.candidates,
            noe_restraints: body.noe_restraints,
            stereoOpts: body.stereoOpts,
          });
          return send(200, toJSON({ ok: true, ...report }, 0));
        }
        if (path === '/api/dsp') {
          const out = runDspAction(body.action, body.payload || {});
          return send(200, toJSON({ ok: true, ...out }, 0));
        }
        if (path === '/api/export') {
          const out = runPublicationExport(body.spec, body.format, body.options || {});
          return send(200, toJSON({ ok: true, ...out }, 0));
        }
      } catch (e) {
        return send(400, toJSON({ ok: false, error: e.message }, 0));
      }
    }
    send(404, '{"ok":false,"error":"not found"}');
  }).listen(port, '127.0.0.1', () => {
    console.error(`NMR Walkthrough Studio Pro v${VERSION} listening at http://127.0.0.1:${studioSrv.address().port}/ (editing ${activeFile})`);
  });
} else if (process.argv[2] && process.argv[2] !== '--http') {
  console.error(
    'usage: node server.mjs [--http [port] | --studio [spec.json] [port] | --parse | --import | --fetch | --layout | --analyze | --verify | --audit | --build | --export] [--strict]'
  );
  process.exitCode = 2;
}

// ---------- MCP Tool Definitions (10 Tools in v3.0.0) ----------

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
      'Import real NMR data from text formats (NMR-STAR .str, NMReDATA .sdf, JCAMP-DX .jdx, Bruker peaklist.xml, MestReNova CSV/TSV, NMRium .nmrium) or vendor binaries (Bruker TopSpin 1r/fid/acqus/procs, Varian/Agilent fid/procpar, JEOL .jdf). Accepts local file_path, raw text content, base64 binary content_base64, or multi-file maps.',
    inputSchema: {
      type: 'object',
      properties: {
        file_path: { type: 'string', description: 'Local stdio only: path to NMR file or Bruker/Varian dataset directory on disk.' },
        content: { type: 'string', description: 'Raw text file content (works in both stdio and HTTP mode).' },
        content_base64: { type: 'string', description: 'Base64-encoded binary payload (Bruker 1r/fid, Varian fid, JEOL .jdf).' },
        files: {
          type: 'object',
          description: 'Multi-file map (e.g. { acqus, procs, "1r": base64, fid: base64, title } or { procpar, fid: base64 }).',
          additionalProperties: { type: 'string' },
        },
        filename: { type: 'string', description: 'Optional filename for auto-detecting format.' },
        format: {
          type: 'string',
          enum: [
            'auto',
            'nmr-star',
            'nmredata',
            'jcamp-dx',
            'bruker-xml',
            'mnova-csv',
            'bruker-1r',
            'bruker-fid',
            'varian-fid',
            'jeol-jdf',
            'nmrium',
            'text',
          ],
        },
        label: { type: 'string' },
        url: { type: 'string' },
      },
    },
  },
  {
    name: 'fetch_nmr_reference',
    description:
      'Fetch real, citable NMR & molecular reference records directly from open public databases (BMRB API v2, nmrXiv REST API, NMRShiftDB2, NP-MRD, or PubChem PUG-REST) with verbatim provenance covers and SHA-256 digest.',
    inputSchema: {
      type: 'object',
      required: ['database'],
      properties: {
        database: { type: 'string', enum: ['bmrb', 'nmrxiv', 'nmrshiftdb2', 'np-mrd', 'pubchem'] },
        id: { type: 'string', description: 'Entry ID, e.g. "bmse000839" (BMRB), "NP0000001" (NP-MRD), or CID (PubChem).' },
        query: { type: 'string', description: 'Compound name, SMILES, or InChIKey search term.' },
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
      'Run deterministic physical-organic, DSP, stereochemical & CASE computational utilities (explicitly tagged predicted/simulated/derived — never substitutes for measured data): Hoye J-deconvolution, Fulmer solvent check, Karplus dihedral, Pretsch/Shoolery increments, HRMS exact mass, QM spin simulation, CASE/LSD progression, difficulty scoring, FID FFT/ACME/ALS processing, synthetic FID demo, GSD pseudo-Voigt deconvolution, McConnell-Bloch DNMR exchange, HOSE shift prediction, DP4+ isomer ranking, fuzzy HMBC diagnostics, NOE/Karplus stereochemistry, DOSY diffusion clustering, and multi-nucleus coupling/reference lookup.',
    inputSchema: {
      type: 'object',
      required: ['action'],
      properties: {
        action: {
          type: 'string',
          enum: [
            'hoye',
            'solvent',
            'karplus',
            'increment',
            'hrms',
            'qm_simulate',
            'case_progression',
            'difficulty',
            'process_fid',
            'synthesize_fid',
            'gsd_deconvolve',
            'dnmr_exchange',
            'predict_shifts',
            'dp4_plus',
            'fuzzy_hmbc',
            'stereo_verify',
            'dosy_analyze',
            'multinucleus_info',
          ],
        },
        params: { type: 'object', description: 'Action-specific parameters.', additionalProperties: true },
      },
    },
  },
  {
    name: 'verify_nmr_structure',
    description:
      'Run a unified Mnova-Verify / ACD-Spectrus style structure verification audit on a walkthrough spec: empirical HOSE ¹³C/¹H shift prediction, Δδ MAE/RMSD/R² & per-atom heatmap, DP4+/uDP4+/sDP4+ candidate isomer ranking, fuzzy 4J/HMBC correlation diagnostics, and optional NOE/Karplus stereochemistry verification. All outputs are explicitly tagged predicted/derived.',
    inputSchema: {
      type: 'object',
      required: ['spec'],
      properties: {
        spec: SPEC_SCHEMA,
        candidates: {
          type: 'array',
          description: 'Optional candidate isomers overriding spec.candidates for DP4+ scoring.',
          items: { type: 'object', additionalProperties: true },
        },
        noe_restraints: {
          type: 'array',
          description: 'Optional NOE restraints overriding spec.noe_restraints.',
          items: { type: 'object', additionalProperties: true },
        },
        stereo_opts: { type: 'object', description: 'Optional stereochemistry verification parameters.', additionalProperties: true },
      },
    },
  },
  {
    name: 'validate_nmr_walkthrough',
    description:
      'Check a walkthrough spec without building it. Returns errors, warnings, structured self-healing diagnostics (JSON Pointer + code), full provenance ledger, and graph-theoretic chemistry summary (BFS HSQC/COSY/HMBC/H2BC/ADEQUATE/INADEQUATE bond-path checks, DEPT consistency, 1-WL symmetry, stereocenters, and FID provenance guards).',
    inputSchema: { type: 'object', properties: { spec: SPEC_SCHEMA, strict: STRICT }, required: ['spec'] },
  },
  {
    name: 'build_nmr_walkthrough',
    description:
      "Build a click-to-advance, bilingual (中文/English) NMR structure-solving walkthrough as one self-contained offline HTML page (v3.0 Pro Suite: bidirectional molecule↔spectrum↔table sync, Δδ heatmap, J-arcs, interactive integral calibration, 2D contour/slice crosshairs, Detective Quiz mode, offline 5-tab NMR Lab with FID/GSD/DNMR/DP4+/Stereo, and publication experimental copy bar). Optionally returns an extra export format.",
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
          enum: ['nmredata', 'nmrium', 'acs', 'rsc', 'angewandte', 'quiz', 'anki', 'marp', 'tex', 'webcomponent'],
          description: 'Optional extra export format returned alongside the build summary.',
        },
        return_html: { type: 'boolean', description: 'Also return the HTML text in the result.' },
      },
    },
    _meta: { ui: { resourceUri: 'ui://nmr-walkthrough/player' } },
  },
  {
    name: 'export_nmr_publication',
    description:
      'Format publication-ready NMR experimental text (ACS, RSC, Angewandte, Markdown, LaTeX, HTML with ≈ estimate transparency) or export FAIR/teaching bundles (NMRium .nmrium v4, blind Student Quiz Pack with SHA-256 rubric, NMReDATA .sdf, Anki .tsv, Marp slides, LaTeX handout, or Web Component).',
    inputSchema: {
      type: 'object',
      required: ['spec', 'format'],
      properties: {
        spec: SPEC_SCHEMA,
        format: {
          type: 'string',
          enum: [
            'acs',
            'rsc',
            'angewandte',
            'markdown',
            'latex',
            'html',
            'nmrium',
            'quiz',
            'nmredata',
            'anki',
            'marp',
            'tex',
            'webcomponent',
          ],
        },
        options: { type: 'object', description: 'Optional exporter options (e.g. includeAssignments, excludeSolvent, mode, salt).', additionalProperties: true },
      },
    },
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
    return toJSON(importUnifiedPayload(args, { http }));
  }
  if (name === 'fetch_nmr_reference') {
    const res = await fetchNMRReference({ database: args.database, id: args.id, query: args.query });
    return toJSON(res);
  }
  if (name === 'layout_molecule') {
    const res = await layoutMolecule({ smiles: args.smiles, molfile: args.molfile, numbering: args.numbering });
    return toJSON(res);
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
    else if (args.action === 'process_fid') out = runDspAction('process_fid', p);
    else if (args.action === 'synthesize_fid') out = synthesizeFIDFromPeaks(p.peaks || [], p);
    else if (args.action === 'gsd_deconvolve') out = runDspAction('gsd', p).result;
    else if (args.action === 'dnmr_exchange') out = simulateDNMRExchange(p);
    else if (args.action === 'predict_shifts') out = predictAtomShifts(p.molecule || p.spec?.molecule || p, p);
    else if (args.action === 'dp4_plus') out = scoreCandidatesDP4Plus(p.candidates || p.spec?.candidates || [], p.observedData || p.observed || {}, p);
    else if (args.action === 'fuzzy_hmbc') out = diagnoseFuzzyCorrelations(p.molecule || p.spec?.molecule, p.correlations || [], p);
    else if (args.action === 'stereo_verify') {
      out = p.noePeaks && !p.mode && !p.jHz && !p.jValues && !p.candidates
        ? estimateNOEDistances(p.noePeaks, p)
        : analyzeStereochemistry(p);
    } else if (args.action === 'dosy_analyze') out = analyzeDOSY(p.peaks || [], p);
    else if (args.action === 'multinucleus_info') {
      out =
        p.observedJHz != null || p.shiftPpm != null
          ? analyzeMultinucleusCoupling(p)
          : {
              nucleus: p.nucleus ? NUCLEI_DB[p.nucleus] || null : NUCLEI_DB,
              experiments2D: EXPERIMENT_2D_META,
            };
    } else throw new Error('Unknown analyze action: ' + args.action);
    return toJSON(out);
  }
  if (name === 'verify_nmr_structure') {
    const report = runVerificationReport(args.spec, {
      candidates: args.candidates,
      noe_restraints: args.noe_restraints,
      stereoOpts: args.stereo_opts,
    });
    return toJSON(report);
  }
  if (name === 'validate_nmr_walkthrough') {
    const { errors, warnings, provenance, diagnostics, chemistry } = validate(args.spec, { strict: args.strict });
    if (provenance)
      provenance.untraced = provenance.rows.filter(x => ['unmatched', 'unsourced'].includes(x.status));
    return toJSON({ ok: !errors.length, errors, warnings, diagnostics, chemistry, provenance });
  }
  if (name === 'build_nmr_walkthrough') {
    if (http && args.output_path !== undefined)
      throw new Error('output_path is local only. HTTP builds return HTML directly.');
    const { html, warnings, provenance, chemistry, handover } = build(args.spec, {
      format: args.format,
      strict: args.strict,
    });
    const out = http ? null : savePage(args, html);
    const exported = args.export_format
      ? runPublicationExport(args.spec, args.export_format, { strict: args.strict, forPublicationTool: true }).content
      : undefined;
    const head = toJSON({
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
    });
    return http || args.return_html ? head + '\n\n' + html : head;
  }
  if (name === 'export_nmr_publication') {
    const res = runPublicationExport(args.spec, args.format, { ...(args.options || {}), forPublicationTool: true });
    return toJSON(res);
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
      serverInfo: { name: 'nmr-walkthrough', version: '3.0.0' },
      instructions:
        "Builds click-to-advance bilingual NMR structure-solving walkthroughs from real, sourced data. Call nmr_walkthrough_guide first. Ingest real data via parse_nmr_peak_list, import_nmr_file (NMR-STAR/NMReDATA/JCAMP/Bruker 1r+fid/Varian/JEOL .jdf/NMRium/Mnova) or fetch_nmr_reference (BMRB/nmrXiv/NMRShiftDB2/NP-MRD/PubChem). Generate clean 2D coordinates with layout_molecule, run deterministic DSP/chemistry/verification checks with analyze_nmr_signals, verify_nmr_structure and validate_nmr_walkthrough, build with build_nmr_walkthrough, and export journal text/NMRium/Quiz packs via export_nmr_publication.",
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
  const MAX = 8 * 1024 * 1024;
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

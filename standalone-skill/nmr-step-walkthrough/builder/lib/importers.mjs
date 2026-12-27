// Zero-dependency importers for standard NMR formats (NMR-STAR, NMReDATA, JCAMP-DX,
// Bruker TopSpin 1r/fid/acqus/procs/peaklist.xml, Varian/Agilent fid/procpar, JEOL .jdf,
// NMRium .nmrium, MestReNova CSV/TSV) + open public NMR database connectors
// (BMRB API v2, nmrXiv REST API, NMRShiftDB2 REST API, NP-MRD, PubChem). All MIT, zero runtime deps.
// Every imported record preserves verbatim provenance in `covers` + SHA-256 `digest`.
import { existsSync, readFileSync, statSync } from 'node:fs';
import { basename, dirname, extname, join } from 'node:path';
import { sha256Digest, parsePeakList } from './peaks.mjs';
import { compressTraceLTTB, deconvolveMultipletHoye, detectSolventImpurities } from './algorithms.mjs';
import { parseMolfileV2000 } from './layout.mjs';
import {
  VARIAN_STATUS,
  fetchNPMRD,
  fetchPubChemCompound,
  importBrukerDataset,
  parseBruker1r,
  parseBrukerFID,
  parseBrukerParams,
  parseJeolJDF,
  parseNMRiumJSON,
  parseVarianFID,
  parseVarianProcpar,
  readBrukerDirectory,
} from './binary-importers.mjs';

export {
  VARIAN_STATUS,
  fetchNPMRD,
  fetchPubChemCompound,
  importBrukerDataset,
  parseBruker1r,
  parseBrukerFID,
  parseBrukerParams,
  parseJeolJDF,
  parseNMRiumJSON,
  parseVarianFID,
  parseVarianProcpar,
  readBrukerDirectory,
};

// ---------- 1. NMR-STAR (.str, BMRB) zero-dep parser ----------
function tokenizeStar(text) {
  const tokens = [];
  let i = 0;
  const n = text.length;
  while (i < n) {
    const ch = text[i];
    if (ch === ' ' || ch === '\t' || ch === '\r' || ch === '\n') {
      i++;
      continue;
    }
    if (ch === '#') {
      while (i < n && text[i] !== '\n') i++;
      continue;
    }
    // Semicolon-delimited multiline value at start of line.
    if (ch === ';' && (i === 0 || text[i - 1] === '\n')) {
      i++;
      const start = i;
      while (i < n && !(text[i] === ';' && text[i - 1] === '\n')) i++;
      tokens.push(text.slice(start, i).trim());
      if (i < n) i++;
      continue;
    }
    if (ch === "'" || ch === '"') {
      const q = ch;
      i++;
      const start = i;
      while (i < n && !(text[i] === q && (i + 1 === n || /\s/.test(text[i + 1])))) i++;
      tokens.push(text.slice(start, i));
      if (i < n) i++;
      continue;
    }
    const start = i;
    while (i < n && !/\s/.test(text[i])) i++;
    tokens.push(text.slice(start, i));
  }
  return tokens;
}

export function parseNMRStar(text, { label, url } = {}) {
  const raw = String(text ?? '');
  const tokens = tokenizeStar(raw);
  const loops = [];
  const tags = {};
  let i = 0;
  while (i < tokens.length) {
    const tok = tokens[i];
    if (tok === 'loop_') {
      i++;
      const cols = [];
      while (i < tokens.length && tokens[i].startsWith('_')) cols.push(tokens[i++]);
      const rows = [];
      while (i < tokens.length && tokens[i] !== 'stop_' && !tokens[i].startsWith('save_') && tokens[i] !== 'loop_') {
        if (!cols.length) {
          i++;
          continue;
        }
        const row = {};
        for (let c = 0; c < cols.length && i < tokens.length; c++) row[cols[c]] = tokens[i++];
        rows.push(row);
      }
      if (tokens[i] === 'stop_') i++;
      loops.push({ cols, rows });
    } else if (tok.startsWith('_') && i + 1 < tokens.length) {
      tags[tok] = tokens[i + 1];
      i += 2;
    } else {
      i++;
    }
  }

  const entryId = tags['_Entry.ID'] || tags['_Chem_comp.BMRB_code'] || null;
  const title = tags['_Entry.Title'] || tags['_Chem_comp.Name'] || null;
  const formula = tags['_Chem_comp.Formula']?.replace(/\s+/g, '') || null;
  const smiles = tags['_Chem_comp_descriptor.Descriptor'] || null;
  const fieldMhz =
    Number(tags['_NMR_spectrometer.Field_strength']) ||
    Number(
      loops
        .flatMap(l => l.rows)
        .find(r => r['_NMR_spectrometer.Field_strength'] && r['_NMR_spectrometer.Field_strength'] !== '.')
        ?.['_NMR_spectrometer.Field_strength']
    ) ||
    null;

  // Map spectral peak list IDs to experiment names (1H, 13C, HSQC, HMBC, COSY, DEPT...).
  const listMeta = new Map();
  for (const l of loops) {
    for (const r of l.rows) {
      const id = r['_Spectral_peak_list.ID'] || r['_Experiment.ID'];
      const name = r['_Spectral_peak_list.Experiment_name'] || r['_Experiment.Name'] || r['_Spectral_peak_list.Sf_framecode'];
      if (id && name) listMeta.set(id, name);
    }
  }
  if (tags['_Spectral_peak_list.ID'] && (tags['_Spectral_peak_list.Experiment_name'] || tags['_Spectral_peak_list.Sf_framecode'])) {
    listMeta.set(tags['_Spectral_peak_list.ID'], tags['_Spectral_peak_list.Experiment_name'] || tags['_Spectral_peak_list.Sf_framecode']);
  }

  const h1Peaks = [],
    c13Peaks = [];
  const correlations = {};
  const spectra = [];
  const coverParts = [];

  // 1) Assigned chemical shifts (_Atom_chem_shift), grouping identical shifts (e.g. 3 equivalent methyl H -> nH: 3).
  const h1Map = new Map(),
    c13Map = new Map();
  for (const l of loops) {
    if (!l.cols.some(c => c.startsWith('_Atom_chem_shift.'))) continue;
    for (const r of l.rows) {
      const atomType = r['_Atom_chem_shift.Atom_type'];
      const val = Number(r['_Atom_chem_shift.Val']);
      const atomId = r['_Atom_chem_shift.Atom_ID'];
      const ambig = r['_Atom_chem_shift.Ambiguity_code'];
      if (!Number.isFinite(val)) continue;
      if (atomType === 'H') {
        const key = val.toFixed(4);
        if (!h1Map.has(key)) h1Map.set(key, { ppm: val, atoms: new Set() });
        if (atomId && atomId !== '.') h1Map.get(key).atoms.add(atomId);
      } else if (atomType === 'C') {
        const key = val.toFixed(4);
        if (!c13Map.has(key)) c13Map.set(key, { ppm: val, atoms: new Set(), ambig: ambig && ambig !== '1' });
        if (atomId && atomId !== '.') c13Map.get(key).atoms.add(atomId);
      }
    }
  }
  for (const entry of [...h1Map.values()].sort((a, b) => b.ppm - a.ppm)) {
    const names = [...entry.atoms];
    h1Peaks.push({
      id: `h_${h1Peaks.length + 1}`,
      ppm: entry.ppm,
      ...(names.length ? { note: names.slice(0, 4).join('/') } : {}),
    });
  }
  for (const entry of [...c13Map.values()].sort((a, b) => b.ppm - a.ppm)) {
    const names = [...entry.atoms];
    c13Peaks.push({
      id: `c_${c13Peaks.length + 1}`,
      ppm: entry.ppm,
      ...(names.length ? { note: names.slice(0, 4).join('/') } : {}),
    });
  }

  // 2) Peak list coordinates (_Peak_char / _Spectral_transition_char).
  const peaksByList = new Map();
  for (const l of loops) {
    if (!l.cols.some(c => c.startsWith('_Peak_char.'))) continue;
    for (const r of l.rows) {
      const lid = r['_Peak_char.Spectral_peak_list_ID'] || '1';
      const pid = r['_Peak_char.Peak_ID'] || String(Math.random());
      const dim = Number(r['_Peak_char.Spectral_dim_ID'] || 1);
      const val = Number(r['_Peak_char.Chem_shift_val']);
      if (!Number.isFinite(val)) continue;
      if (!peaksByList.has(lid)) peaksByList.set(lid, new Map());
      const pm = peaksByList.get(lid);
      if (!pm.has(pid)) pm.set(pid, {});
      pm.get(pid)[dim] = val;
    }
  }

  // Also collect transition lines per peak for Hoye J-extraction when available.
  const transitionsByPeak = new Map();
  for (const l of loops) {
    if (!l.cols.some(c => c.startsWith('_Spectral_transition_char.'))) continue;
    for (const r of l.rows) {
      const pid = r['_Spectral_transition_char.Peak_ID'];
      const val = Number(r['_Spectral_transition_char.Chem_shift_val']);
      if (!pid || !Number.isFinite(val)) continue;
      if (!transitionsByPeak.has(pid)) transitionsByPeak.set(pid, []);
      transitionsByPeak.get(pid).push(val);
    }
  }

  const hoyeNotes = [];
  for (const [lid, pm] of peaksByList.entries()) {
    const expName = String(listMeta.get(lid) || `List ${lid}`);
    const upper = expName.toUpperCase();
    const entries = [...pm.entries()];
    const dims = Math.max(...entries.map(([, d]) => Object.keys(d).length), 0);
    if (dims === 1) {
      const vals = entries.map(([pid, d]) => ({ pid, ppm: Object.values(d)[0] }));
      const is13C = /13C|DEPT/i.test(expName) || vals.some(v => v.ppm > 20);
      if (is13C && !c13Peaks.length) {
        for (const v of vals) c13Peaks.push({ id: `c${c13Peaks.length + 1}`, ppm: v.ppm });
      } else if (!is13C && !h1Peaks.length) {
        for (const v of vals) {
          const p = { id: `h${h1Peaks.length + 1}`, ppm: v.ppm };
          const tr = transitionsByPeak.get(v.pid);
          if (tr && tr.length >= 2 && fieldMhz) {
            const dec = deconvolveMultipletHoye(tr, { mhz: fieldMhz });
            if (dec.firstOrder && dec.J.length) {
              p.mult = dec.mult;
              p.J = dec.J;
              hoyeNotes.push(dec.derivation);
            }
          }
          h1Peaks.push(p);
        }
      }
    } else if (dims >= 2) {
      const type = /HMBC/.test(upper)
        ? 'HMBC'
        : /HSQC|HMQC/.test(upper)
          ? 'HSQC'
          : /COSY/.test(upper)
            ? 'COSY'
            : /TOCSY/.test(upper)
              ? 'TOCSY'
              : /NOESY/.test(upper)
                ? 'NOESY'
                : 'HSQC';
      const pairs = [];
      const peaks2d = [];
      for (const [, d] of entries) {
        const v1 = d[1],
          v2 = d[2];
        if (!Number.isFinite(v1) || !Number.isFinite(v2)) continue;
        // Put 1H on F2 (x) and 13C on F1 (y) for heteronuclear experiments.
        const isHet = type === 'HSQC' || type === 'HMBC';
        const [x, y] = isHet && v1 > 16 && v2 <= 16 ? [v2, v1] : [v1, v2];
        pairs.push([x, y]);
        peaks2d.push({ id: `${type.toLowerCase()}_${peaks2d.length + 1}`, x, y, label: `${x} / ${y}` });
      }
      if (pairs.length) {
        correlations[type] = (correlations[type] || []).concat(pairs);
        const xs = pairs.map(p => p[0]),
          ys = pairs.map(p => p[1]);
        const isHet = type === 'HSQC' || type === 'HMBC';
        spectra.push({
          id: type.toLowerCase(),
          kind: '2d',
          type,
          x: { nucleus: '1H', range: [Math.ceil(Math.max(...xs) + 0.5), Math.floor(Math.min(...xs) - 0.5)], ref: 'h1' },
          y: {
            nucleus: isHet ? '13C' : '1H',
            range: isHet
              ? [Math.ceil((Math.max(...ys) + 8) / 10) * 10, Math.floor((Math.min(...ys) - 8) / 10) * 10]
              : [Math.ceil(Math.max(...ys) + 0.5), Math.floor(Math.min(...ys) - 0.5)],
            ref: isHet ? 'c13' : 'h1',
          },
          peaks: peaks2d,
        });
      }
    }
  }

  const out1d = [];
  if (h1Peaks.length) {
    const xs = h1Peaks.map(p => p.ppm);
    const sp = {
      id: 'h1',
      kind: '1d',
      nucleus: '1H',
      ...(fieldMhz ? { mhz: fieldMhz } : {}),
      range: [Math.ceil((Math.max(...xs) + 0.4) * 2) / 2, Math.floor((Math.min(...xs) - 0.4) * 2) / 2],
      peaks: h1Peaks,
    };
    out1d.push(sp);
    coverParts.push(
      `1H NMR (${fieldMhz ? fieldMhz + ' MHz' : 'field unspecified'}): ` +
        h1Peaks.map(p => `${p.ppm}${p.J?.length ? ` (${p.mult}, J = ${p.J.join(', ')} Hz)` : ''}`).join(', ')
    );
  }
  if (c13Peaks.length) {
    const xs = c13Peaks.map(p => p.ppm);
    const cMhz = fieldMhz ? Math.round(fieldMhz * 0.25145) : null;
    const sp = {
      id: 'c13',
      kind: '1d',
      nucleus: '13C',
      ...(cMhz ? { mhz: cMhz } : {}),
      range: [Math.ceil((Math.max(...xs) + 8) / 10) * 10, Math.floor((Math.min(...xs) - 8) / 10) * 10],
      peaks: c13Peaks,
    };
    out1d.push(sp);
    coverParts.push(`13C NMR${cMhz ? ` (${cMhz} MHz)` : ''}: ` + c13Peaks.map(p => p.ppm).join(', '));
  }
  if (Object.keys(correlations).length) {
    coverParts.push(
      Object.entries(correlations)
        .map(([k, v]) => `${k} (${v.length} pairs)`)
        .join('; ')
    );
  }
  if (hoyeNotes.length) coverParts.push('Derived J: ' + hoyeNotes.join('; '));

  const allSpectra = [...out1d, ...spectra];
  const source = {
    id: entryId ? entryId.toLowerCase().replace(/[^a-z0-9_-]/g, '') : 'nmrstar',
    label: label || (entryId ? `BMRB ${entryId}${title ? ` (${title})` : ''}` : 'NMR-STAR file'),
    ...(url ? { url } : entryId && /^bmse/i.test(entryId) ? { url: `https://bmrb.io/metabolomics/mol_summary/show_data.php?id=${entryId}` } : {}),
    covers: coverParts.join('; ') || 'NMR-STAR entry (no shifts parsed)',
    digest: sha256Digest(raw),
    ...(Object.keys(correlations).length ? { correlations } : {}),
  };

  return {
    format: 'nmr-star',
    entryId,
    title,
    formula,
    smiles,
    sources: [source],
    spectra: allSpectra,
    notes: hoyeNotes,
  };
}

// ---------- 2. NMReDATA (.sdf / .nmredata) zero-dep parser ----------
// Extracts BOTH the 2D molecular structure (V2000 Molblock with stereo) AND
// NMReDATA_ASSIGNMENT / 1D / 2D / J / SOLVENT / LARMOR records in one pass.
export function parseNMReDATA(text, { label, url } = {}) {
  const raw = String(text ?? '').replace(/\r\n/g, '\n');
  const endIdx = raw.indexOf('M  END');
  const molblock = endIdx > -1 ? raw.slice(0, endIdx + 6) : '';
  const molecule = molblock ? parseMolfileV2000(molblock) : null;

  const tags = {};
  const tagRe = />\s*<([^>]+)>\s*\n([\s\S]*?)(?=\n>\s*<|\n\$\$\$\$|$)/g;
  for (const m of raw.matchAll(tagRe)) tags[m[1].trim().toUpperCase()] = m[2].trim();

  const solvent = tags['NMREDATA_SOLVENT']?.split(/[\n;]/)[0]?.trim() || null;
  const larmor = Number((tags['NMREDATA_LARMOR'] || '').match(/\d+(?:\.\d+)?/)?.[0]) || null;

  const h1Peaks = [],
    c13Peaks = [],
    assignments = {};
  const coverLines = [];
  if (larmor) coverLines.push(`${larmor} MHz`);
  if (solvent) coverLines.push(`solvent ${solvent}`);

  // Parse NMREDATA_ASSIGNMENT lines: "label, shift, atom1, atom2..."
  if (tags['NMREDATA_ASSIGNMENT']) {
    for (const line of tags['NMREDATA_ASSIGNMENT'].split('\n')) {
      const clean = line.replace(/\\\s*$/, '').trim();
      if (!clean || clean.startsWith(';')) continue;
      const parts = clean.split(',').map(s => s.trim());
      if (parts.length < 2) continue;
      const name = parts[0],
        ppm = Number(parts[1]);
      if (!Number.isFinite(ppm)) continue;
      const isC = /^C/i.test(name) || ppm > 18;
      if (isC) {
        const id = `c${c13Peaks.length + 1}`;
        c13Peaks.push({ id, ppm, note: name });
        assignments[id] = name;
      } else {
        const id = `h${h1Peaks.length + 1}`;
        h1Peaks.push({ id, ppm, note: name });
        assignments[id] = name;
      }
    }
  }

  // Parse NMREDATA_1D_1H / NMREDATA_1D_13C lines: "shift, S=m, J=7.2, N=3, L=H1"
  function parse1DTag(tagText, nucleus, target) {
    if (!tagText) return;
    for (const line of tagText.split('\n')) {
      const clean = line.replace(/\\\s*$/, '').trim();
      if (!clean || clean.startsWith(';') || /^Spectrum_Location=/i.test(clean)) continue;
      const m = clean.match(/^(-?\d+(?:\.\d+)?)(?:\s*-\s*(-?\d+(?:\.\d+)?))?/);
      if (!m) continue;
      const a = Number(m[1]),
        b = m[2] !== undefined ? Number(m[2]) : null;
      const mult = clean.match(/\bS\s*=\s*([a-z]+)/i)?.[1];
      const nH = Number(clean.match(/\bN\s*=\s*(\d+(?:\.\d+)?)/i)?.[1]);
      const jStr = clean.match(/\bJ\s*=\s*([0-9.,\s]+)/i)?.[1];
      const J = jStr
        ? jStr
            .split(/[,\s]+/)
            .map(Number)
            .filter(Number.isFinite)
        : undefined;
      const lbl = clean.match(/\bL\s*=\s*([^,\\]+)/i)?.[1]?.trim();
      const existing = b === null ? target.find(p => Math.abs(p.ppm - a) < 0.02) : null;
      const p = existing || { id: `${nucleus === '1H' ? 'h' : 'c'}${target.length + 1}` };
      if (b !== null) p.span = [Math.max(a, b), Math.min(a, b)];
      else p.ppm = a;
      if (mult) p.mult = mult.toLowerCase();
      if (Number.isFinite(nH) && nH > 0 && nucleus === '1H') p.nH = nH;
      if (J?.length) p.J = J;
      if (lbl) {
        p.note = lbl;
        assignments[p.id] = lbl;
      }
      if (!existing) target.push(p);
    }
  }
  parse1DTag(tags['NMREDATA_1D_1H'], '1H', h1Peaks);
  parse1DTag(tags['NMREDATA_1D_13C'], '13C', c13Peaks);

  const spectra = [];
  if (h1Peaks.length) {
    const xs = h1Peaks.flatMap(p => p.span || [p.ppm]);
    spectra.push({
      id: 'h1',
      kind: '1d',
      nucleus: '1H',
      ...(larmor ? { mhz: larmor } : {}),
      ...(solvent ? { solvent } : {}),
      range: [Math.ceil((Math.max(...xs) + 0.4) * 2) / 2, Math.floor((Math.min(...xs) - 0.4) * 2) / 2],
      peaks: h1Peaks,
    });
    coverLines.push(
      `1H NMR${larmor ? ` (${larmor} MHz)` : ''}: ` +
        h1Peaks
          .map(p => `${p.span ? p.span.join('–') : p.ppm}${p.J?.length ? ` (${p.mult || 'm'}, J = ${p.J.join(', ')} Hz)` : ''}`)
          .join(', ')
    );
  }
  if (c13Peaks.length) {
    const xs = c13Peaks.flatMap(p => p.span || [p.ppm]);
    const cMhz = larmor ? Math.round(larmor * 0.25145) : null;
    spectra.push({
      id: 'c13',
      kind: '1d',
      nucleus: '13C',
      ...(cMhz ? { mhz: cMhz } : {}),
      ...(solvent ? { solvent } : {}),
      range: [Math.ceil((Math.max(...xs) + 8) / 10) * 10, Math.floor((Math.min(...xs) - 8) / 10) * 10],
      peaks: c13Peaks,
    });
    coverLines.push(`13C NMR${cMhz ? ` (${cMhz} MHz)` : ''}: ` + c13Peaks.map(p => p.ppm).join(', '));
  }

  // Parse 2D tags: NMREDATA_2D_1H_1H_COSY, NMREDATA_2D_1H_1J_13C (HSQC), NMREDATA_2D_1H_NJ_13C (HMBC)
  const correlations = {};
  for (const [k, val] of Object.entries(tags)) {
    if (!k.startsWith('NMREDATA_2D_')) continue;
    const type = /1J_13C|HSQC|HMQC/.test(k)
      ? 'HSQC'
      : /NJ_13C|HMBC/.test(k)
        ? 'HMBC'
        : /NOESY|ROESY/.test(k)
          ? 'NOESY'
          : /TOCSY/.test(k)
            ? 'TOCSY'
            : 'COSY';
    const pairs = [];
    const peaks2d = [];
    for (const line of val.split('\n')) {
      const m = line.match(/(-?\d+(?:\.\d+)?)\s*[/,;]\s*(-?\d+(?:\.\d+)?)/);
      if (!m) continue;
      const x = Number(m[1]),
        y = Number(m[2]);
      pairs.push([x, y]);
      peaks2d.push({ id: `${type.toLowerCase()}_${peaks2d.length + 1}`, x, y, label: `${x} / ${y}` });
    }
    if (pairs.length) {
      correlations[type] = (correlations[type] || []).concat(pairs);
      const isHet = type === 'HSQC' || type === 'HMBC';
      const xs = pairs.map(p => p[0]),
        ys = pairs.map(p => p[1]);
      spectra.push({
        id: type.toLowerCase(),
        kind: '2d',
        type,
        x: { nucleus: '1H', range: [Math.ceil(Math.max(...xs) + 0.5), Math.floor(Math.min(...xs) - 0.5)], ref: 'h1' },
        y: {
          nucleus: isHet ? '13C' : '1H',
          range: isHet
            ? [Math.ceil((Math.max(...ys) + 8) / 10) * 10, Math.floor((Math.min(...ys) - 8) / 10) * 10]
            : [Math.ceil(Math.max(...ys) + 0.5), Math.floor(Math.min(...ys) - 0.5)],
          ref: isHet ? 'c13' : 'h1',
        },
        peaks: peaks2d,
      });
      coverLines.push(`${type} (${pairs.length} pairs)`);
    }
  }

  const source = {
    id: 'nmredata',
    label: label || tags['NMREDATA_ID'] || 'NMReDATA record',
    ...(url ? { url } : {}),
    covers: coverLines.join('; ') || 'NMReDATA SDF record',
    digest: sha256Digest(raw),
    ...(Object.keys(correlations).length ? { correlations } : {}),
  };

  return { format: 'nmredata', molecule, spectra, sources: [source], assignments, solvent, mhz: larmor };
}

// ---------- 3. Pure MIT JCAMP-DX (.jdx / .dx) Parser ----------
// Supports ##PEAK TABLE=(XY..XY) AND ##XYDATA=(X++(Y..Y)) including AFFN, SQZ, DIF, DUP compression.
// Avoids CC-BY-NC-SA jcampconverter completely.
const SQZ = { '@': 0, A: 1, B: 2, C: 3, D: 4, E: 5, F: 6, G: 7, H: 8, I: 9, a: -1, b: -2, c: -3, d: -4, e: -5, f: -6, g: -7, h: -8, i: -9 };
const DIF = { '%': 0, J: 1, K: 2, L: 3, M: 4, N: 5, O: 6, P: 7, Q: 8, R: 9, j: -1, k: -2, l: -3, m: -4, n: -5, o: -6, p: -7, q: -8, r: -9 };
const DUP = { S: 1, T: 2, U: 3, V: 4, W: 5, X: 6, Y: 7, Z: 8, s: 9 };

function decodeASDFLine(line) {
  const clean = line.replace(/\$\$.*$/, '').trim();
  if (!clean) return [];
  // Plain whitespace-separated AFFN numbers?
  if (/^[-+0-9.eE,\s]+$/.test(clean)) {
    return clean
      .split(/[\s,]+/)
      .filter(Boolean)
      .map(Number);
  }
  const vals = [];
  let i = 0,
    lastY = 0,
    lastDif = 0;
  const readDigits = () => {
    let s = '';
    while (i < clean.length && /[0-9.]/.test(clean[i])) s += clean[i++];
    return s;
  };
  // First token is X value.
  let xStr = '';
  if (clean[i] === '+' || clean[i] === '-') xStr += clean[i++];
  xStr += readDigits();
  if (xStr) vals.push(Number(xStr));

  while (i < clean.length) {
    const ch = clean[i];
    if (ch === ' ' || ch === '\t' || ch === ',') {
      i++;
      continue;
    }
    if (ch in SQZ) {
      i++;
      const d = readDigits();
      const sign = SQZ[ch] < 0 ? -1 : 1;
      lastY = sign * Number(Math.abs(SQZ[ch]) + d);
      lastDif = 0;
      vals.push(lastY);
    } else if (ch in DIF) {
      i++;
      const d = readDigits();
      const sign = DIF[ch] < 0 ? -1 : 1;
      lastDif = sign * Number(Math.abs(DIF[ch]) + d);
      lastY += lastDif;
      vals.push(lastY);
    } else if (ch in DUP) {
      i++;
      const d = readDigits();
      const count = Number(DUP[ch] + d) - 1;
      for (let k = 0; k < count; k++) {
        if (lastDif !== 0) lastY += lastDif;
        vals.push(lastY);
      }
    } else if (/[-+0-9.]/.test(ch)) {
      let s = clean[i++];
      s += readDigits();
      lastY = Number(s);
      lastDif = 0;
      vals.push(lastY);
    } else {
      i++;
    }
  }
  return vals;
}

export function parseJCAMP(text, { label, url, maxTracePoints = 900 } = {}) {
  const raw = String(text ?? '').replace(/\r\n/g, '\n');
  const ldrs = {};
  let mode = null;
  const xyLines = [],
    peakLines = [];
  for (const line of raw.split('\n')) {
    if (line.startsWith('##')) {
      const eq = line.indexOf('=');
      if (eq > -1) {
        const key = line.slice(2, eq).trim().toUpperCase();
        const val = line.slice(eq + 1).trim();
        ldrs[key] = val;
        if (key === 'XYDATA') mode = 'xy';
        else if (key === 'PEAK TABLE') mode = 'peaks';
        else mode = null;
      }
      continue;
    }
    if (mode === 'xy') xyLines.push(line);
    else if (mode === 'peaks') peakLines.push(line);
  }

  const title = ldrs['TITLE'] || label || 'JCAMP-DX Spectrum';
  const dataType = (ldrs['DATA TYPE'] || '').toUpperCase();
  const isIR = /INFRARED|IR\b/.test(dataType);
  const nucRaw = (ldrs['.OBSERVE NUCLEUS'] || '').replace(/\^/g, '').trim();
  const nucleus = nucRaw || (isIR ? 'IR' : '1H');
  const mhz = Number(ldrs['.OBSERVE FREQUENCY']) || null;
  const solvent = ldrs['.SOLVENT NAME'] || null;
  const xFactor = Number(ldrs['XFACTOR']) || 1;
  const yFactor = Number(ldrs['YFACTOR']) || 1;
  const xUnits = (ldrs['XUNITS'] || '').toUpperCase();
  const firstX = Number(ldrs['FIRSTX']);
  const lastX = Number(ldrs['LASTX']);
  const nPoints = Number(ldrs['NPOINTS']);
  const deltaX = Number(ldrs['DELTAX']) || (Number.isFinite(firstX) && Number.isFinite(lastX) && nPoints > 1 ? (lastX - firstX) / (nPoints - 1) : null);

  const xs = [],
    ys = [];
  for (const line of xyLines) {
    const nums = decodeASDFLine(line);
    if (nums.length < 2) continue;
    const x0 = nums[0] * xFactor;
    const step = deltaX ?? (x0 > 0 ? -0.001 : 0.001);
    for (let k = 1; k < nums.length; k++) {
      let xVal = x0 + (k - 1) * step;
      if (/HZ/.test(xUnits) && mhz) xVal /= mhz;
      xs.push(xVal);
      ys.push(nums[k] * yFactor);
    }
  }

  const peaks = [];
  for (const line of peakLines) {
    for (const pair of line.split(/[\s;]+/)) {
      const m = pair.match(/^(-?\d+(?:\.\d+)?),(-?\d+(?:\.\d+)?)/);
      if (!m) continue;
      let x = Number(m[1]) * xFactor;
      if (/HZ/.test(xUnits) && mhz) x /= mhz;
      const y = Number(m[2]) * yFactor;
      if (isIR) peaks.push({ id: `ir${peaks.length + 1}`, wn: +x.toFixed(1), intensity: Math.max(0.05, Math.abs(y)) });
      else peaks.push({ id: `${nucleus === '13C' ? 'c' : 'h'}${peaks.length + 1}`, ppm: +x.toFixed(3), intensity: Math.max(0.05, Math.abs(y)) });
    }
  }

  // Automatic simple local-maxima peak picking when only XYDATA was provided.
  if (!peaks.length && xs.length >= 5) {
    const maxY = Math.max(...ys.map(Math.abs)) || 1;
    const thr = maxY * 0.08;
    for (let i = 2; i < ys.length - 2 && peaks.length < 40; i++) {
      if (ys[i] > thr && ys[i] >= ys[i - 1] && ys[i] > ys[i + 1] && ys[i] >= ys[i - 2] && ys[i] >= ys[i + 2]) {
        if (isIR) peaks.push({ id: `ir${peaks.length + 1}`, wn: +xs[i].toFixed(1), intensity: +(ys[i] / maxY).toFixed(2) });
        else peaks.push({ id: `${nucleus === '13C' ? 'c' : 'h'}${peaks.length + 1}`, ppm: +xs[i].toFixed(3), intensity: +(ys[i] / maxY).toFixed(2) });
      }
    }
  }

  const trace = xs.length ? compressTraceLTTB(xs, ys, maxTracePoints) : null;
  const allX = xs.length ? xs : peaks.map(p => (isIR ? p.wn : p.ppm));
  const hi = allX.length ? Math.max(...allX) : isIR ? 4000 : 10;
  const lo = allX.length ? Math.min(...allX) : isIR ? 400 : 0;

  const sp = isIR
    ? { id: 'ir1', kind: 'ir', range: [Math.ceil(hi / 100) * 100, Math.floor(lo / 100) * 100], peaks, ...(trace ? { trace } : {}) }
    : {
        id: nucleus === '13C' ? 'c13' : 'h1',
        kind: '1d',
        nucleus,
        ...(mhz ? { mhz } : {}),
        ...(solvent ? { solvent } : {}),
        range: [hi, lo],
        peaks,
        ...(trace ? { trace } : {}),
      };

  const coverNums = peaks.map(p => (isIR ? p.wn : p.ppm)).join(', ');
  const source = {
    id: 'jcamp',
    label: title,
    ...(url ? { url } : {}),
    covers: `${isIR ? 'IR' : nucleus + ' NMR'}${mhz ? ` (${mhz} MHz)` : ''}${solvent ? `, ${solvent}` : ''}: ${coverNums || `${xs.length} raw XY points`}`,
    digest: sha256Digest(raw),
  };
  return { format: 'jcamp-dx', title, spectra: [sp], sources: [source], rawPoints: xs.length };
}

// ---------- 4. Bruker TopSpin peaklist.xml & MestReNova CSV/TSV ----------
export function parseBrukerPeakXML(text, { label, nucleus = '1H', mhz = null } = {}) {
  const raw = String(text ?? '');
  const peaks = [];
  for (const m of raw.matchAll(/<Peak1D\b([^>]+)\/>/gi)) {
    const attrs = m[1];
    const ppm = Number(attrs.match(/F1="([^"]+)"/i)?.[1]);
    const inten = Number(attrs.match(/intensity="([^"]+)"/i)?.[1]);
    const ann = attrs.match(/annotation="([^"]+)"/i)?.[1];
    if (!Number.isFinite(ppm)) continue;
    peaks.push({
      id: `${nucleus === '13C' ? 'c' : 'h'}${peaks.length + 1}`,
      ppm: +ppm.toFixed(nucleus === '1H' ? 3 : 2),
      ...(Number.isFinite(inten) && inten > 0 ? { intensity: +inten.toFixed(3) } : {}),
      ...(ann ? { note: ann } : {}),
    });
  }
  const xs = peaks.map(p => p.ppm);
  const sp = {
    id: nucleus === '13C' ? 'c13' : 'h1',
    kind: '1d',
    nucleus,
    ...(mhz ? { mhz } : {}),
    range: xs.length ? [Math.max(...xs) + (nucleus === '1H' ? 0.5 : 10), Math.min(...xs) - (nucleus === '1H' ? 0.5 : 10)] : [10, 0],
    peaks,
  };
  return {
    format: 'bruker-xml',
    spectra: peaks.length ? [sp] : [],
    sources: [
      {
        id: 'bruker',
        label: label || 'Bruker TopSpin peaklist.xml',
        covers: `${nucleus} NMR${mhz ? ` (${mhz} MHz)` : ''}: ${peaks.map(p => p.ppm).join(', ')}`,
        digest: sha256Digest(raw),
      },
    ],
  };
}

export function parseMnovaCSV(text, { label, nucleus = '1H', mhz = null, solvent = null } = {}) {
  const raw = String(text ?? '').replace(/\r\n/g, '\n');
  const lines = raw.split('\n').map(s => s.trim()).filter(Boolean);
  const sep = lines[0]?.includes('\t') ? '\t' : ',';
  const peaks = [];
  const header = lines[0]?.toLowerCase() || '';
  const start = /ppm|shift|delta|range/.test(header) ? 1 : 0;
  for (let i = start; i < lines.length; i++) {
    const cols = lines[i].split(sep).map(c => c.replace(/^"|"$/g, '').trim());
    const ppmCol = cols.find(c => /^-?\d+(?:\.\d+)?(?:\s*[-–]\s*-?\d+(?:\.\d+)?)?$/.test(c));
    if (!ppmCol) continue;
    const rangeM = ppmCol.match(/^(-?\d+(?:\.\d+)?)\s*[-–]\s*(-?\d+(?:\.\d+)?)$/);
    const p = { id: `${nucleus === '13C' ? 'c' : 'h'}${peaks.length + 1}` };
    if (rangeM) p.span = [Math.max(+rangeM[1], +rangeM[2]), Math.min(+rangeM[1], +rangeM[2])];
    else p.ppm = Number(ppmCol);
    const multCol = cols.find(c => /^(?:s|d|t|q|dd|dt|dq|ddd|td|m|br|quint|sext|sept)$/i.test(c));
    if (multCol) p.mult = multCol.toLowerCase();
    const jCol = cols.find(c => /\d+(?:\.\d+)?\s*Hz/i.test(c));
    if (jCol) p.J = jCol.match(/\d+(?:\.\d+)?/g).map(Number);
    peaks.push(p);
  }
  const xs = peaks.flatMap(p => p.span || [p.ppm]);
  const sp = {
    id: nucleus === '13C' ? 'c13' : 'h1',
    kind: '1d',
    nucleus,
    ...(mhz ? { mhz } : {}),
    ...(solvent ? { solvent } : {}),
    range: xs.length ? [Math.max(...xs) + (nucleus === '1H' ? 0.5 : 10), Math.min(...xs) - (nucleus === '1H' ? 0.5 : 10)] : [10, 0],
    peaks,
  };
  const solventHints = solvent ? detectSolventImpurities(peaks, { nucleus, solvent }) : [];
  return {
    format: 'mnova-csv',
    spectra: peaks.length ? [sp] : [],
    sources: [
      {
        id: 'mnova',
        label: label || 'MestReNova peak table',
        covers: `${nucleus} NMR${mhz ? ` (${mhz} MHz)` : ''}: ${peaks.map(p => (p.span ? p.span.join('–') : p.ppm)).join(', ')}`,
        digest: sha256Digest(raw),
      },
    ],
    solventHints,
  };
}

// ---------- 5. Unified Auto-Detecting File Importer (Text & Vendor Binary) ----------
export function importNMRText(text, { filename = '', format = 'auto', label, url, nucleus, mhz, solvent } = {}) {
  const raw = String(text ?? '');
  const ext = extname(filename).toLowerCase();
  const base = basename(filename).toLowerCase();
  const trimmed = raw.trimStart();
  const looksLikeNMRium =
    ext === '.nmrium' ||
    (trimmed.startsWith('{') && /"(?:spectra|version|molecules)"\s*:/.test(raw) && /"spectra"\s*:/.test(raw));
  const looksLikeBrukerParams =
    base === 'acqus' || base === 'acqu' || base === 'procs' || base === 'proc' || /^##\$[A-Za-z0-9_]+=/m.test(raw);
  const looksLikeVarianProcpar =
    base === 'procpar' || /^[A-Za-z_][\w$]*\s+\d+\s+[12]\s+[-+0-9.eE]+\s+[-+0-9.eE]+/m.test(raw);
  const fmt =
    format !== 'auto'
      ? format
      : looksLikeNMRium
        ? 'nmrium'
        : ext === '.str' || /^\s*data_[\w-]+/m.test(raw) || /_Atom_chem_shift\./.test(raw)
          ? 'nmr-star'
          : ext === '.sdf' || ext === '.nmredata' || /NMREDATA_/i.test(raw)
            ? 'nmredata'
            : ext === '.jdx' || ext === '.dx' || ( /^##TITLE=/m.test(raw) && !looksLikeBrukerParams )
              ? 'jcamp-dx'
              : looksLikeBrukerParams
                ? 'bruker-params'
                : looksLikeVarianProcpar
                  ? 'varian-procpar'
                  : ext === '.xml' || /<Peak1D\b/i.test(raw)
                    ? 'bruker-xml'
                    : ext === '.csv' || ext === '.tsv'
                      ? 'mnova-csv'
                      : 'text';
  const lbl = label || (filename ? basename(filename) : undefined);
  if (fmt === 'nmrium') return parseNMRiumJSON(raw, { label: lbl });
  if (fmt === 'bruker-params') return { format: 'bruker-params', params: parseBrukerParams(raw), spectra: [], sources: [] };
  if (fmt === 'varian-procpar') return { format: 'varian-procpar', procpar: parseVarianProcpar(raw), spectra: [], sources: [] };
  if (fmt === 'nmr-star') return parseNMRStar(raw, { label: lbl, url });
  if (fmt === 'nmredata') return parseNMReDATA(raw, { label: lbl, url });
  if (fmt === 'jcamp-dx') return parseJCAMP(raw, { label: lbl, url });
  if (fmt === 'bruker-xml') return parseBrukerPeakXML(raw, { label: lbl, nucleus, mhz });
  if (fmt === 'mnova-csv') return parseMnovaCSV(raw, { label: lbl, nucleus, mhz, solvent });
  const r = parsePeakList(raw, { label: lbl, url });
  return { format: 'text', sources: r.source ? [r.source] : [], spectra: r.spectra, notes: r.notes, unparsed: r.unparsed, solventHints: r.solventHints };
}

function readOptionalFile(p, encoding = null) {
  if (!existsSync(p)) return null;
  try {
    return encoding ? readFileSync(p, encoding) : readFileSync(p);
  } catch {
    return null;
  }
}

export function importNMRFile(filePath, opts = {}) {
  const fmt = String(opts.format || 'auto').toLowerCase();
  const stat = statSync(filePath);
  if (stat.isDirectory()) {
    const procno = String(opts.procno || 1);
    const pdataDir = join(filePath, 'pdata', procno);
    const fileMap = {};
    const candidates = [
      ['acqus', readOptionalFile(join(filePath, 'acqus'), 'utf8')],
      ['fid', readOptionalFile(join(filePath, 'fid'))],
      ['procs', readOptionalFile(join(pdataDir, 'procs'), 'utf8')],
      ['1r', readOptionalFile(join(pdataDir, '1r'))],
      ['title', readOptionalFile(join(pdataDir, 'title'), 'utf8')],
    ];
    for (const [k, v] of candidates) if (v != null) fileMap[k] = v;
    if (fileMap['1r'] || fileMap.fid) return importBrukerDataset(fileMap, opts);
    const varianFid = readOptionalFile(join(filePath, 'fid'));
    const procpar = readOptionalFile(join(filePath, 'procpar'), 'utf8');
    if (varianFid && procpar) return parseVarianFID(varianFid, procpar);
    throw new Error(`Directory "${filePath}" does not contain a recognizable Bruker or Varian dataset`);
  }

  const ext = extname(filePath).toLowerCase();
  const base = basename(filePath).toLowerCase();
  const dir = dirname(filePath);

  if (fmt === 'jeol-jdf' || (fmt === 'auto' && ext === '.jdf')) {
    return parseJeolJDF(readFileSync(filePath), opts);
  }
  if (fmt === 'bruker-1r' || (fmt === 'auto' && base === '1r')) {
    const procs = opts.procs ?? readOptionalFile(join(dir, 'procs'), 'utf8') ?? {};
    const acqus = opts.acqus ?? readOptionalFile(join(dir, '..', '..', 'acqus'), 'utf8');
    return parseBruker1r(readFileSync(filePath), procs, acqus);
  }
  if (fmt === 'bruker-fid' || (fmt === 'auto' && base === 'fid' && existsSync(join(dir, 'acqus')))) {
    const acqus = opts.acqus ?? readOptionalFile(join(dir, 'acqus'), 'utf8') ?? {};
    return parseBrukerFID(readFileSync(filePath), acqus);
  }
  if (fmt === 'varian-fid' || (fmt === 'auto' && base === 'fid' && existsSync(join(dir, 'procpar')))) {
    const procpar = opts.procpar ?? readOptionalFile(join(dir, 'procpar'), 'utf8');
    return parseVarianFID(readFileSync(filePath), procpar);
  }
  const content = readFileSync(filePath, 'utf8');
  return importNMRText(content, { filename: filePath, ...opts });
}

// ---------- 6. Live Open Public NMR Database Connectors (Node 18+ built-in fetch, 0 deps) ----------
export async function fetchNMRReference({ database = 'bmrb', id = null, query = null, timeoutMs = 15000, fetchImpl = globalThis.fetch } = {}) {
  const db = String(database).toLowerCase();
  if (db === 'np-mrd' || db === 'npmrd') {
    return fetchNPMRD(id || query, { fetchImpl, timeoutMs });
  }
  if (db === 'pubchem') {
    return fetchPubChemCompound(id || query, { fetchImpl, timeoutMs });
  }
  const ctrl = new AbortController();
  const timer = setTimeout(() => ctrl.abort(), timeoutMs);
  const get = async (u, accept = 'application/json') => {
    const res = await fetchImpl(u, { signal: ctrl.signal, headers: { Accept: accept, 'User-Agent': 'nmr-walkthrough/3.0' } });
    if (!res.ok) throw new Error(`HTTP ${res.status} from ${u}`);
    return res;
  };
  try {
    if (db === 'bmrb') {
      let entryId = id;
      if (!entryId && query) {
        const searchUrl = `https://api.bmrb.io/v2/search/chemical_shifts?comp_id=${encodeURIComponent(query)}&database=metabolomics`;
        const res = await get(`https://api.bmrb.io/v2/instant?term=${encodeURIComponent(query)}&database=metabolomics`);
        const items = await res.json();
        const hit = Array.isArray(items) ? items.find(x => x.value || x.entry_id) : null;
        if (!hit) throw new Error(`No BMRB metabolomics entry found for "${query}" (${searchUrl})`);
        entryId = hit.value || hit.entry_id;
      }
      if (!entryId) throw new Error('Supply id (e.g. bmse000839) or query (e.g. pulegone) for BMRB');
      const cleanId = String(entryId).trim().toLowerCase();
      const strUrl = `https://bmrb.io/ftp/pub/bmrb/metabolomics/entry_directories/${cleanId}/${cleanId}.str`;
      const strRes = await get(strUrl, 'text/plain');
      const strText = await strRes.text();
      const parsed = parseNMRStar(strText, {
        label: `BMRB ${cleanId}`,
        url: `https://bmrb.io/metabolomics/mol_summary/show_data.php?id=${cleanId}`,
      });
      parsed.retrievedAt = new Date().toISOString();
      parsed.rawUrl = strUrl;
      return parsed;
    }
    if (db === 'nmrxiv') {
      const q = id || query;
      if (!q) throw new Error('Supply query or study id for nmrXiv');
      const u = `https://nmrxiv.org/api/v1/search/${encodeURIComponent(q)}`;
      const res = await get(u);
      const data = await res.json();
      return {
        database: 'nmrxiv',
        query: q,
        url: u,
        retrievedAt: new Date().toISOString(),
        results: Array.isArray(data?.data) ? data.data.slice(0, 10) : data,
      };
    }
    if (db === 'nmrshiftdb' || db === 'nmrshiftdb2') {
      const q = id || query;
      if (!q) throw new Error('Supply SMILES or compound query for NMRShiftDB2');
      const u = `https://nmrshiftdb.nmr.uni-koeln.de/NmrshiftdbServlet/nmrshiftdbaction/searchorpredict/smiles/${encodeURIComponent(q)}`;
      const res = await get(u, 'text/plain');
      const body = await res.text();
      return {
        database: 'nmrshiftdb2',
        query: q,
        url: u,
        retrievedAt: new Date().toISOString(),
        raw: body.slice(0, 8000),
        digest: sha256Digest(body),
      };
    }
    throw new Error(`Unsupported database "${database}". Choose bmrb, nmrxiv, nmrshiftdb2, np-mrd or pubchem`);
  } finally {
    clearTimeout(timer);
  }
}

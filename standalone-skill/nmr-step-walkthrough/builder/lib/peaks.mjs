// Turn a literature-style peak list into walkthrough spectra, without retyping a single number.
//   "1H NMR (400 MHz, CDCl3) δ 6.98 (dq, J = 15.6, 6.9 Hz, 1H), 7.60–7.68 (m, 5H); 13C NMR (101 MHz, CDCl3) δ 166.6, 144.5 ..."
// The original text becomes the source's covers verbatim, so the provenance audit can trace every value back to it.
// Anything the parser cannot read is returned in `unparsed`, never silently dropped.
import { createHash } from 'node:crypto';
import { detectSolventImpurities } from './algorithms.mjs';

const SUPERS = {
  '⁰': '0',
  '¹': '1',
  '²': '2',
  '³': '3',
  '⁴': '4',
  '⁵': '5',
  '⁶': '6',
  '⁷': '7',
  '⁸': '8',
  '⁹': '9',
};
const SUBS = {
  '₀': '0',
  '₁': '1',
  '₂': '2',
  '₃': '3',
  '₄': '4',
  '₅': '5',
  '₆': '6',
  '₇': '7',
  '₈': '8',
  '₉': '9',
};
// Full-width punctuation (common in Chinese text) and the many dashes people use for ranges.
export function normalize(text) {
  return String(text)
    .replace(/[⁰¹²³⁴⁵⁶⁷⁸⁹]/g, c => SUPERS[c])
    .replace(/[₀₁₂₃₄₅₆₇₈₉]/g, c => SUBS[c])
    .replace(/[０-９]/g, c => String(c.charCodeAt(0) - 0xff10))
    .replace(/（/g, '(')
    .replace(/）/g, ')')
    .replace(/，/g, ', ')
    .replace(/；/g, '; ')
    .replace(/：/g, ': ')
    .replace(/．/g, '.')
    .replace(/＝/g, '=')
    .replace(/ /g, ' ')
    .replace(/(\d)\s*[–—‒−－~～至]\s*(?=[-−]?\d)/g, '$1-')
    .replace(/[−－]/g, '-');
}

const WORD = {
  singlet: 's',
  doublet: 'd',
  triplet: 't',
  quartet: 'q',
  quintet: 'quint',
  pentet: 'quint',
  sextet: 'sext',
  septet: 'sept',
  heptet: 'sept',
  hept: 'sept',
  multiplet: 'm',
  broad: 'br',
  p: 'quint',
};
const MULT =
  /^(?:app\.?\s+)?(?:br\.?\s*)?(?:(?:[sdtqm]|quint|sext|sept|hept|p){1,5}|singlet|doublet|triplet|quartet|quintet|pentet|sextet|septet|heptet|multiplet)$/i;
const SOLVENT =
  /\b(CDCl3|CD2Cl2|DMSO-d6|DMSO|CD3OD|methanol-d4|MeOD|D2O|C6D6|benzene-d6|acetone-d6|CD3CN|acetonitrile-d3|THF-d8|toluene-d8|pyridine-d5|CDCl₃)\b/i;
const HEADER =
  /(?:^|[^0-9A-Za-z(.])(1|2|11|13|15|19|29|31)\s*(H|C|N|F|B|Si|P)\s*(?:\{\s*\d*\s*[A-Z][a-z]?\s*\})?\s*(?:-?\s*NMR\b|(?=\s*:))/g;

// The importer and the evidence index must agree on where each nucleus starts.
export function spectrumHeaders(text) {
  return [...text.matchAll(HEADER)].map(m => ({
    at: m.index + m[0].indexOf(m[1]),
    end: m.index + m[0].length,
    nucleus: m[1] + m[2],
  }));
}

// Preserve wrapped J lists inside parentheses. A fresh line starting with a
// shift outside parentheses starts a new peak, even when the comma is omitted.
function topSplit(body) {
  const out = [];
  let depth = 0,
    cur = '';
  for (let i = 0; i < body.length; i++) {
    const ch = body[i];
    if (ch === '(') depth++;
    else if (ch === ')') depth = Math.max(0, depth - 1);
    if (depth === 0 && (ch === ',' || ch === ';' || (ch === '\n' && /^[ \t]*-?\d/.test(body.slice(i + 1))))) {
      out.push(cur);
      cur = '';
    } else cur += ch;
  }
  out.push(cur);
  return out.map(s => s.trim()).filter(Boolean);
}

function describe(desc, nucleus) {
  const p = {},
    left = [];
  let d = desc.replace(/\bppm\b/gi, ' ').trim();
  const J = [];
  const coupling =
    /(?:\d?J\s*(?:\([^)]*\)|[A-Z]{1,2})?\s*[=:]?\s*)?(\d+(?:\.\d+)?(?:\s*(?:,|and|&|\/|、|和)\s*\d+(?:\.\d+)?)*)\s*Hz/gi;
  d = d.replace(coupling, (_, values) => {
    J.push(...values.match(/\d+(?:\.\d+)?/g).map(Number));
    return ' ';
  });
  if (J.length) p.J = J;
  d = d.replace(/[()]/g, ' ');
  const ofs = [];
  d = d.replace(/\bof\s+([a-z]+)\b/gi, (_, w) => {
    ofs.push(WORD[w.toLowerCase()] || w.toLowerCase());
    return ' ';
  });
  const toks = [];
  for (const tok of d
    .split(/[,;]/)
    .map(s => s.trim())
    .filter(Boolean)) {
    if (read(tok, true)) toks.push(tok);
    else toks.push(...tok.split(/\s+/));
  }
  function read(tok, dry) {
    const q = {};
    let m;
    if (nucleus === '1H' && (m = tok.match(/^(\d+(?:\.\d+)?)\s*H$/))) q.nH = +m[1];
    else if (nucleus !== '1H' && (m = tok.match(/^(?:(\d+)\s*C|[x×]\s*(\d+)|(\d+)\s*[x×])$/i)))
      q.intensity = +(m[1] || m[2] || m[3]);
    else if (nucleus !== '1H' && /^(?:C|Cq|CH|CH2|CH3|quaternary)$/i.test(tok))
      q.type = /^(?:Cq|quaternary)$/i.test(tok) ? 'C' : tok.toUpperCase();
    else if (nucleus !== '1H' && /^[0-3]$/.test(tok)) q.type = ['C', 'CH', 'CH2', 'CH3'][+tok];
    else if (MULT.test(tok))
      q.mult = tok
        .toLowerCase()
        .replace(/^app\.?\s+/, '')
        .replace(/br\.?\s*/, 'br ')
        .trim()
        .replace(/^[a-z]+$/, w => WORD[w] || w)
        .replace(/^br ([a-z]+)$/, (_, w) => 'br ' + (WORD[w] || w))
        .replace(/^br s$/, 'br');
    else return null;
    if (!dry) Object.assign(p, q);
    return q;
  }
  for (const tok of toks.filter(Boolean)) if (!read(tok, false)) left.push(tok);
  if (ofs.length) p.mult = (p.mult || '') + ofs.join('');
  if (left.length) p.note = left.join(', ');
  return p;
}

export function sha256Digest(text) {
  return 'sha256:' + createHash('sha256').update(String(text ?? ''), 'utf8').digest('hex');
}

export function parsePeakList(text, { label, url, idPrefix = '' } = {}) {
  const raw = String(text ?? '');
  const t = normalize(raw);
  const heads = spectrumHeaders(t);
  const spectra = [],
    unparsed = [],
    notes = [],
    solventHints = [];
  if (!heads.length)
    return {
      spectra,
      source: null,
      unparsed: [raw],
      notes: [
        'no "1H NMR" / "13C NMR" header found: start each block with one, e.g. "1H NMR (400 MHz, CDCl3) δ ..."',
      ],
      solventHints,
    };
  if (heads[0].at && t.slice(0, heads[0].at).trim()) unparsed.push(t.slice(0, heads[0].at).trim());
  const seen = {};
  heads.forEach((h, k) => {
    let block = t.slice(h.end, k + 1 < heads.length ? heads[k + 1].at : t.length);
    let mhz, solvent;
    const hp = block.match(/^\s*\(([^()]*)\)/);
    if (hp) {
      block = block.slice(hp[0].length);
      mhz = +(hp[1].match(/(\d+(?:\.\d+)?)\s*MHz/i)?.[1] ?? NaN);
      solvent = hp[1].match(SOLVENT)?.[1];
    }
    block = block
      .replace(/^\s*[:=]?\s*(?:δ|delta)?\s*(?:\(\s*ppm\s*\))?\s*(?:ppm)?\s*[:=]?\s*/i, '')
      .replace(/[.;,\s]+$/, '');
    const nucleus = h.nucleus,
      pre =
        idPrefix +
        (nucleus === '1H'
          ? 'h'
          : nucleus === '13C'
            ? 'c'
            : nucleus === '2H'
              ? 'd'
              : nucleus.replace(/\d+/, '').toLowerCase());
    const n = (seen[nucleus] = (seen[nucleus] || 0) + 1);
    const peaks = [];
    for (const chunk of topSplit(block)) {
      if ((chunk.match(/\(/g) || []).length !== (chunk.match(/\)/g) || []).length) {
        unparsed.push(`${nucleus}: unbalanced parentheses in "${chunk}"`);
        continue;
      }
      const m = chunk.match(/^(-?\d+(?:\.\d+)?)(?:\s*-\s*(-?\d+(?:\.\d+)?))?\s*(?:ppm)?\s*([\s\S]*)$/i);
      if (!m) {
        unparsed.push(`${nucleus}: "${chunk}"`);
        continue;
      }
      const a = +m[1],
        b = m[2] !== undefined ? +m[2] : null;
      const rest = m[3].trim();
      if (
        !Number.isFinite(a) ||
        (b !== null && (!Number.isFinite(b) || a === b)) ||
        /^[.\d]|\)\s*-?\d+(?:\.\d+)?\s*\(/.test(rest)
      ) {
        unparsed.push(`${nucleus}: invalid or ambiguous shift "${chunk}"`);
        continue;
      }
      const p = { id: `${pre}${n > 1 ? n + '_' : ''}${peaks.length + 1}` };
      if (b !== null) {
        const hi = Math.max(a, b),
          lo = Math.min(a, b);
        p.span = [hi, lo];
      } else p.ppm = a;
      Object.assign(p, describe(rest, nucleus));
      if (p.note && (!/[()]/.test(rest) || /(?:\d\.\d|J\s*[=:]|Hz)/i.test(p.note)))
        unparsed.push(`${nucleus} ${m[1]}: could not read "${rest}"`);
      peaks.push(p);
    }
    if (!peaks.length) {
      notes.push(`${nucleus} block has no peaks`);
      return;
    }
    const xs = peaks.flatMap(p => p.span || [p.ppm]);
    const pad = nucleus === '1H' ? 0.4 : 8,
      hi = Math.max(...xs),
      lo = Math.min(...xs);
    const range =
      nucleus === '1H'
        ? [Math.ceil((hi + pad) * 2) / 2, Math.floor((lo - pad) * 2) / 2]
        : [Math.ceil((hi + pad) / 10) * 10, Math.floor((lo - pad) / 10) * 10];
    const sp = { id: pre + (n > 1 ? n : ''), kind: '1d', nucleus, range, peaks };
    if (Number.isFinite(mhz) && mhz > 0) sp.mhz = mhz;
    else notes.push(`${nucleus}: no field strength in the header; set mhz from the source before building`);
    if (solvent) sp.solvent = solvent;
    if (nucleus === '1H') {
      const sum = peaks.reduce((s, p) => s + (p.nH || 0), 0);
      if (sum) notes.push(`${nucleus}: integrals add up to ${sum} H`);
    }
    if (nucleus === '13C') {
      const sum = peaks.reduce((s, p) => s + (p.intensity || 1), 0);
      notes.push(`${nucleus}: ${peaks.length} signals, ${sum} carbons counting the ×n marks`);
    }
    if (solvent) {
      const hits = detectSolventImpurities(peaks, { nucleus, solvent });
      for (const h of hits) {
        solventHints.push({ spectrum: sp.id, ...h });
        const top = h.candidates[0];
        notes.push(
          `${nucleus} peak ${h.peakId} (δ ${h.ppm}) matches Fulmer/Gottlieb ${top.name} in ${h.solvent} (ref ${top.refPpm} ppm)`
        );
      }
    }
    spectra.push(sp);
  });
  const source = { id: 'given', label: label || 'Peak list as given', covers: raw, digest: sha256Digest(raw) };
  if (url) source.url = url;
  return { spectra, source, unparsed, notes, solventHints };
}

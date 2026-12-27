// Browser-safe, zero-dependency publication NMR experimental formatter,
// NMRium (.nmrium v4) JSON exporter, and blind student quiz/exam pack exporter (MIT).
// Uses pure standard Web/ES APIs only — runs identically in browsers and Node.js.

// ---------- Browser-Safe Pure-JS SHA-256 & Base64 Utilities ----------

const UTF8_ENCODER = new TextEncoder();

const SHA256_K = new Uint32Array([
  0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
  0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
  0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
  0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
  0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
  0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
  0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
  0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
]);

export function sha256Hex(input) {
  let bytes;
  if (typeof input === 'string') {
    bytes = UTF8_ENCODER.encode(input);
  } else if (input instanceof ArrayBuffer) {
    bytes = new Uint8Array(input);
  } else if (ArrayBuffer.isView(input)) {
    bytes = new Uint8Array(input.buffer, input.byteOffset, input.byteLength);
  } else {
    bytes = UTF8_ENCODER.encode(String(input ?? ''));
  }

  const bitLen = bytes.length * 8;
  const padLen = ((bytes.length + 9 + 63) >> 6) << 6;
  const padded = new Uint8Array(padLen);
  padded.set(bytes);
  padded[bytes.length] = 0x80;
  const view = new DataView(padded.buffer);
  view.setUint32(padLen - 8, Math.floor(bitLen / 0x100000000), false);
  view.setUint32(padLen - 4, bitLen >>> 0, false);

  let h0 = 0x6a09e667, h1 = 0xbb67ae85, h2 = 0x3c6ef372, h3 = 0xa54ff53a;
  let h4 = 0x510e527f, h5 = 0x9b05688c, h6 = 0x1f83d9ab, h7 = 0x5be0cd19;
  const w = new Uint32Array(64);

  for (let off = 0; off < padLen; off += 64) {
    for (let i = 0; i < 16; i++) w[i] = view.getUint32(off + i * 4, false);
    for (let i = 16; i < 64; i++) {
      const s0 = ((w[i - 15] >>> 7) | (w[i - 15] << 25)) ^ ((w[i - 15] >>> 18) | (w[i - 15] << 14)) ^ (w[i - 15] >>> 3);
      const s1 = ((w[i - 2] >>> 17) | (w[i - 2] << 15)) ^ ((w[i - 2] >>> 19) | (w[i - 2] << 13)) ^ (w[i - 2] >>> 10);
      w[i] = (w[i - 16] + s0 + w[i - 7] + s1) >>> 0;
    }
    let a = h0, b = h1, c = h2, d = h3, e = h4, f = h5, g = h6, h = h7;
    for (let i = 0; i < 64; i++) {
      const S1 = ((e >>> 6) | (e << 26)) ^ ((e >>> 11) | (e << 21)) ^ ((e >>> 25) | (e << 7));
      const ch = (e & f) ^ (~e & g);
      const t1 = (h + S1 + ch + SHA256_K[i] + w[i]) >>> 0;
      const S0 = ((a >>> 2) | (a << 30)) ^ ((a >>> 13) | (a << 19)) ^ ((a >>> 22) | (a << 10));
      const maj = (a & b) ^ (a & c) ^ (b & c);
      const t2 = (S0 + maj) >>> 0;
      h = g; g = f; f = e; e = (d + t1) >>> 0;
      d = c; c = b; b = a; a = (t1 + t2) >>> 0;
    }
    h0 = (h0 + a) >>> 0; h1 = (h1 + b) >>> 0; h2 = (h2 + c) >>> 0; h3 = (h3 + d) >>> 0;
    h4 = (h4 + e) >>> 0; h5 = (h5 + f) >>> 0; h6 = (h6 + g) >>> 0; h7 = (h7 + h) >>> 0;
  }

  return [h0, h1, h2, h3, h4, h5, h6, h7].map(x => x.toString(16).padStart(8, '0')).join('');
}

function base64ToUint8(b64) {
  if (typeof atob === 'function') {
    const bin = atob(b64);
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  }
  const alphabet = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/';
  const clean = b64.replace(/[^A-Za-z0-9+/=]/g, '');
  const len = clean.length;
  const pad = clean.endsWith('==') ? 2 : clean.endsWith('=') ? 1 : 0;
  const out = new Uint8Array((len * 3) / 4 - pad);
  let p = 0;
  for (let i = 0; i < len; i += 4) {
    const a = alphabet.indexOf(clean[i]);
    const b = alphabet.indexOf(clean[i + 1]);
    const c = clean[i + 2] === '=' ? 0 : alphabet.indexOf(clean[i + 2]);
    const d = clean[i + 3] === '=' ? 0 : alphabet.indexOf(clean[i + 3]);
    const triple = (a << 18) | (b << 12) | (c << 6) | d;
    if (p < out.length) out[p++] = (triple >> 16) & 255;
    if (p < out.length) out[p++] = (triple >> 8) & 255;
    if (p < out.length) out[p++] = triple & 255;
  }
  return out;
}

function decompressTraceLTTBBrowser(trace) {
  if (!trace) return { x: [], re: [] };
  if (Array.isArray(trace.xs) && Array.isArray(trace.ys)) {
    return { x: trace.xs.slice(), re: trace.ys.slice() };
  }
  if (!trace.q16) return { x: [], re: [] };
  const bytes = base64ToUint8(trace.q16);
  const dv = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  const m = Math.floor(bytes.byteLength / 4);
  const x = new Array(m);
  const re = new Array(m);
  const xSpan = trace.xHi - trace.xLo;
  const ySpan = trace.yMax - trace.yMin;
  for (let i = 0; i < m; i++) {
    const qx = dv.getUint16(i * 4, true);
    const qy = dv.getUint16(i * 4 + 2, true);
    x[i] = +(trace.xHi - (qx / 65535) * xSpan).toFixed(5);
    re[i] = +(trace.yMin + (qy / 65535) * ySpan).toFixed(5);
  }
  return { x, re };
}

// ---------- Shared Formatting & Metadata Helpers ----------

const SUPERS = { '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹' };
const SUBS = { '0': '₀', '1': '₁', '2': '₂', '3': '₃', '4': '₄', '5': '₅', '6': '₆', '7': '₇', '8': '₈', '9': '₉' };

const pick = (v, lang = 'en') => (typeof v === 'string' ? v : v?.[lang] || v?.en || v?.zh || '');

function cleanMarkup(s) {
  return String(s ?? '')
    .replace(/\*\*(.+?)\*\*/g, '$1')
    .replace(/_\{(.+?)\}/g, '$1')
    .replace(/\^\{(.+?)\}/g, '$1')
    .trim();
}

function escapeHtml(s) {
  return String(s ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;')
    .replace(/'/g, '&#39;');
}

function escapeLatex(s) {
  return cleanMarkup(s)
    .replace(/\\/g, '\\textbackslash{}')
    .replace(/([&%$#_{}])/g, '\\$1')
    .replace(/~/g, '\\textasciitilde{}')
    .replace(/\^/g, '\\textasciicircum{}');
}

function toSuper(s) {
  return String(s).replace(/[0-9]/g, d => SUPERS[d] || d);
}

function toSub(s) {
  return String(s).replace(/[0-9]/g, d => SUBS[d] || d);
}

const SOLVENT_PATTERN =
  /\b(CDCl3|CD2Cl2|DMSO-d6|CD3OD|methanol-d4|MeOD|D2O|C6D6|benzene-d6|acetone-d6|CD3CN|acetonitrile-d3|THF-d8|toluene-d8|pyridine-d5)\b/i;

function normalizeSolventName(raw) {
  if (!raw) return null;
  const cleaned = cleanMarkup(raw)
    .replace(/[₀₁₂₃₄₅₆₇₈₉]/g, c => String('₀₁₂₃₄₅₆₇₈₉'.indexOf(c)))
    .trim();
  const m = cleaned.match(SOLVENT_PATTERN);
  if (!m) return cleaned || null;
  const low = m[1].toLowerCase();
  const map = {
    cdcl3: 'CDCl3',
    cd2cl2: 'CD2Cl2',
    'dmso-d6': 'DMSO-d6',
    cd3od: 'CD3OD',
    'methanol-d4': 'CD3OD',
    meod: 'CD3OD',
    d2o: 'D2O',
    c6d6: 'C6D6',
    'benzene-d6': 'C6D6',
    'acetone-d6': 'acetone-d6',
    cd3cn: 'CD3CN',
    'acetonitrile-d3': 'CD3CN',
    'thf-d8': 'THF-d8',
    'toluene-d8': 'toluene-d8',
    'pyridine-d5': 'pyridine-d5',
  };
  return map[low] || m[1];
}

function inferSolvent(spec, sp, overrideSolvent = null) {
  if (overrideSolvent) return normalizeSolventName(overrideSolvent);
  if (sp?.solvent) return normalizeSolventName(sp.solvent);
  if (spec?.solvent) return normalizeSolventName(spec.solvent);
  const probes = [
    ...(spec?.sources || []).flatMap(s => [pick(s.label, 'en'), pick(s.covers, 'en'), pick(s.covers, 'zh')]),
    pick(spec?.prompt, 'en'),
    pick(spec?.prompt, 'zh'),
    pick(spec?.note, 'en'),
  ];
  for (const text of probes) {
    if (!text) continue;
    const cleaned = cleanMarkup(text).replace(/[₀₁₂₃₄₅₆₇₈₉]/g, c => String('₀₁₂₃₄₅₆₇₈₉'.indexOf(c)));
    const m = cleaned.match(SOLVENT_PATTERN);
    if (m) return normalizeSolventName(m[1]);
  }
  return null;
}

const UNSAFE_KEYS = new Set(['__proto__', 'constructor', 'prototype']);
const isSafeKey = k => typeof k === 'string' && k.length > 0 && !UNSAFE_KEYS.has(k);

function collectAssignments(spec) {
  const map = {};
  for (const st of spec?.steps || []) {
    if (st?.assign && typeof st.assign === 'object') {
      for (const [k, v] of Object.entries(st.assign)) {
        if (isSafeKey(k)) map[k] = cleanMarkup(pick(v, 'en'));
      }
    }
  }
  return map;
}

const SOLVENT_LABEL_RE = /^(?:CHCl3|CDCl3|DMSO(?:-d6)?|CD3OD|MeOD|H2O|HDO|D2O|C6D6|C6H6|CD2Cl2|CH2Cl2|CD3CN|acetone(?:-d6)?|THF(?:-d8)?|TMS|solvent)$/i;

function isSolventPeak(peak, assignedMap) {
  if (peak?.solvent === true || peak?.kind === 'solvent') return true;
  const label = assignedMap?.[peak?.id];
  if (label && SOLVENT_LABEL_RE.test(label.trim())) return true;
  return false;
}

function parseFormulaCounts(formula) {
  const s = cleanMarkup(formula)
    .replace(/[₀₁₂₃₄₅₆₇₈₉]/g, c => String('₀₁₂₃₄₅₆₇₈₉'.indexOf(c)))
    .replace(/\s+/g, '');
  if (!s || !/^([A-Z][a-z]?\d*)+$/.test(s)) return null;
  const counts = {};
  for (const [, el, n] of s.matchAll(/([A-Z][a-z]?)(\d*)/g)) {
    counts[el] = (counts[el] || 0) + (n ? Number(n) : 1);
  }
  return counts;
}

function computeDBEFromFormula(formula) {
  const counts = parseFormulaCounts(formula);
  if (!counts) return null;
  const hal = (counts.F || 0) + (counts.Cl || 0) + (counts.Br || 0) + (counts.I || 0);
  return (counts.C || 0) - ((counts.H || 0) + hal) / 2 + (counts.N || 0) / 2 + 1;
}

// ---------- 1. Publication-Ready NMR Experimental Formatter ----------

const NUCLEUS_ORDER = { '1H': 0, '13C': 1, '19F': 2, '31P': 3, '11B': 4, '15N': 5, '29Si': 6 };

function parseNucleusParts(nucleus) {
  const s = String(nucleus || '1H').trim();
  const m = s.match(/^(\d+)([A-Za-z]+)$/);
  if (m) return { mass: m[1], symbol: m[2] };
  return { mass: '', symbol: s };
}

function formatSolventForStyle(solvent, style) {
  if (!solvent) return '';
  if (style === 'html') {
    // Subscript digits in chemical formulas (CDCl3 -> CDCl<sub>3</sub>, DMSO-d6 -> DMSO-<i>d</i><sub>6</sub>)
    return escapeHtml(solvent)
      .replace(/-d(\d+)/g, '-<i>d</i><sub>$1</sub>')
      .replace(/([A-Za-z])(\d+)/g, '$1<sub>$2</sub>');
  }
  if (style === 'latex') {
    if (/-d\d+/.test(solvent)) {
      return solvent.replace(/-d(\d+)/g, '-$\\textit{d}_{$1}$');
    }
    return `$\\mathrm{${solvent.replace(/([A-Za-z])(\d+)/g, '$1_{$2}')}}$`;
  }
  if (style === 'rsc') {
    return solvent;
  }
  // ACS, Angewandte, Markdown -> Unicode subscripts
  return solvent.replace(/([A-Za-z])(\d+)/g, (_, a, d) => `${a}${toSub(d)}`);
}

function formatNucleusHeader(nucleus, mhz, solvent, style) {
  const { mass, symbol } = parseNucleusParts(nucleus);
  const parenParts = [];
  if (Number.isFinite(mhz) && mhz > 0) {
    const mhzStr = Number.isInteger(mhz) ? String(mhz) : String(+mhz.toFixed(1));
    parenParts.push(style === 'latex' ? `${mhzStr}~MHz` : `${mhzStr} MHz`);
  }
  if (solvent) {
    parenParts.push(formatSolventForStyle(solvent, style));
  }
  const paren = parenParts.length ? ` (${parenParts.join(', ')})` : '';

  if (style === 'rsc') {
    return `δ${symbol}${paren}`;
  }
  if (style === 'angewandte') {
    return `${toSuper(mass)}${symbol} NMR${paren}: δ =`;
  }
  if (style === 'markdown') {
    return `**${toSuper(mass)}${symbol} NMR**${paren}: *δ*`;
  }
  if (style === 'latex') {
    const nucTex = mass ? `$^{${mass}}\\mathrm{${symbol}}$` : `$\\mathrm{${symbol}}$`;
    return `${nucTex} NMR${paren}: $\\delta$`;
  }
  if (style === 'html') {
    const nucHtml = mass ? `<sup>${escapeHtml(mass)}</sup>${escapeHtml(symbol)}` : escapeHtml(symbol);
    return `${nucHtml} NMR${paren} δ`;
  }
  // Default: 'acs'
  return `${toSuper(mass)}${symbol} NMR${paren} δ`;
}

function peakSortKey(p) {
  if (Array.isArray(p.span) && p.span.length === 2) {
    const a = Number(p.span[0]);
    const b = Number(p.span[1]);
    if (Number.isFinite(a) && Number.isFinite(b)) return (a + b) / 2;
  }
  const v = Number(p.ppm);
  return Number.isFinite(v) ? v : -Infinity;
}

function formatShiftNumber(val, decimals) {
  const n = Number(val);
  if (!Number.isFinite(n)) return '';
  return n.toFixed(decimals);
}

function formatPeakShift(p, decimals, style) {
  const approxPrefix = p.est ? (style === 'latex' ? '$\\approx$' : '≈') : '';
  if (Array.isArray(p.span) && p.span.length === 2) {
    const hi = Math.max(Number(p.span[0]), Number(p.span[1]));
    const lo = Math.min(Number(p.span[0]), Number(p.span[1]));
    if (!Number.isFinite(hi) || !Number.isFinite(lo)) return null;
    const dash = style === 'latex' ? '--' : '–';
    return `${approxPrefix}${formatShiftNumber(hi, decimals)}${dash}${formatShiftNumber(lo, decimals)}`;
  }
  if (!Number.isFinite(Number(p.ppm))) return null;
  return `${approxPrefix}${formatShiftNumber(p.ppm, decimals)}`;
}

function formatMultToken(mult, style) {
  const m = String(mult || '').trim();
  if (!m) return '';
  if (style === 'html') return `<i>${escapeHtml(m)}</i>`;
  if (style === 'markdown') return `*${m}*`;
  if (style === 'latex') return m;
  return m;
}

function formatCouplings(J, isEst, style) {
  if (!Array.isArray(J) || !J.length) return '';
  const vals = J.map(Number)
    .filter(v => Number.isFinite(v) && v > 0)
    .sort((a, b) => b - a);
  if (!vals.length) return '';
  const formatted = vals.map(v => v.toFixed(1)).join(', ');
  if (style === 'html') {
    const op = isEst ? '≈' : '=';
    return `<i>J</i> ${op} ${formatted} Hz`;
  }
  if (style === 'markdown') {
    const op = isEst ? '≈' : '=';
    return `*J* ${op} ${formatted} Hz`;
  }
  if (style === 'latex') {
    const op = isEst ? '\\approx' : '=';
    return `$\\textit{J} ${op} ${formatted}$~Hz`;
  }
  const op = isEst ? '≈' : '=';
  return `J ${op} ${formatted} Hz`;
}

function formatIntegralH(nH) {
  if (!Number.isFinite(Number(nH)) || Number(nH) <= 0) return '';
  const n = Number(nH);
  return Number.isInteger(n) ? `${n}H` : `${+n.toFixed(1)}H`;
}

function formatSinglePeak(p, nucleus, style, { assignedLabel = null, includeAssignments = false, decimals }) {
  const shiftStr = formatPeakShift(p, decimals, style);
  if (shiftStr === null) return null;

  const isProton = nucleus === '1H';
  const multStr = p.mult ? formatMultToken(p.mult, style) : '';
  const jStr = formatCouplings(p.J, Boolean(p.Jest), style);
  const intStr = isProton ? formatIntegralH(p.nH) : '';
  const carbonCount =
    !isProton && Number.isFinite(Number(p.intensity)) && Number.isInteger(Number(p.intensity)) && Number(p.intensity) >= 2
      ? `${Number(p.intensity)}${parseNucleusParts(nucleus).symbol}`
      : '';
  const assignStr = includeAssignments && assignedLabel
    ? style === 'html'
      ? escapeHtml(assignedLabel)
      : style === 'latex'
        ? escapeLatex(assignedLabel)
        : assignedLabel
    : '';

  const details = [];
  if (style === 'rsc') {
    // RSC (Chem. Sci. / OBC): integral first, then multiplicity, then J coupling.
    if (intStr) details.push(intStr);
    if (carbonCount) details.push(carbonCount);
    if (multStr) details.push(multStr);
    if (jStr) details.push(jStr);
    if (assignStr) details.push(assignStr);
  } else {
    // ACS / Angewandte / Markdown / LaTeX / HTML: multiplicity, J coupling, integral.
    if (multStr) details.push(multStr);
    if (jStr) details.push(jStr);
    if (intStr) details.push(intStr);
    if (carbonCount) details.push(carbonCount);
    if (assignStr) details.push(assignStr);
  }

  return details.length ? `${shiftStr} (${details.join(', ')})` : shiftStr;
}

const SUPPORTED_STYLES = new Set(['acs', 'rsc', 'angewandte', 'markdown', 'latex', 'html']);

/**
 * Format publication-ready NMR experimental text from any `nmr-walkthrough` spec.
 * Styles: `'acs'` | `'rsc'` | `'angewandte'` | `'markdown'` | `'latex'` | `'html'`.
 * Automatically sorts peaks descending by δ, sorts J values descending to 1 decimal place,
 * groups ¹H, ¹³C, ¹⁹F, ³¹P spectra cleanly, and preserves `≈` & source notes transparently.
 */
export function formatExperimentalText(spec, opts = {}) {
  const style = String(opts.style || 'acs').toLowerCase();
  if (!SUPPORTED_STYLES.has(style)) {
    throw new Error(`Unsupported experimental style "${opts.style}". Choose one of: ${[...SUPPORTED_STYLES].join(', ')}`);
  }
  if (!spec || !Array.isArray(spec.spectra) || !spec.spectra.length) {
    return '';
  }

  const excludeSolvent = opts.excludeSolvent !== false;
  const includeNotes = opts.includeNotes !== false;
  const includeSources = opts.includeSources !== false;
  const includeAssignments = Boolean(opts.includeAssignments);
  const assignedMap = collectAssignments(spec);

  const oneDSpectra = spec.spectra
    .filter(s => s && (!s.kind || s.kind === '1d') && Array.isArray(s.peaks) && s.peaks.length > 0)
    .slice()
    .sort((a, b) => {
      const oa = NUCLEUS_ORDER[a.nucleus] ?? 99;
      const ob = NUCLEUS_ORDER[b.nucleus] ?? 99;
      if (oa !== ob) return oa - ob;
      return String(a.nucleus || '').localeCompare(String(b.nucleus || ''));
    });

  if (!oneDSpectra.length) return '';

  const blocks = [];
  let hasAnyEstimate = false;

  for (const sp of oneDSpectra) {
    const nucleus = sp.nucleus || '1H';
    const decimals = Number.isInteger(opts.decimals)
      ? opts.decimals
      : nucleus === '1H'
        ? 2
        : 1;
    const solvent = inferSolvent(spec, sp, opts.solvent);
    const filteredPeaks = sp.peaks
      .filter(p => p && (!excludeSolvent || !isSolventPeak(p, assignedMap)))
      .slice()
      .sort((a, b) => peakSortKey(b) - peakSortKey(a));

    if (!filteredPeaks.length) continue;

    const peakStrings = [];
    for (const p of filteredPeaks) {
      if (p.est || p.Jest) hasAnyEstimate = true;
      const formatted = formatSinglePeak(p, nucleus, style, {
        assignedLabel: assignedMap[p.id] || null,
        includeAssignments,
        decimals,
      });
      if (formatted) peakStrings.push(formatted);
    }
    if (!peakStrings.length) continue;

    const header = formatNucleusHeader(nucleus, sp.mhz, solvent, style);
    const suffix = style === 'angewandte' ? ' ppm.' : '.';
    const line = `${header} ${peakStrings.join(', ')}${suffix}`;
    blocks.push(style === 'html' ? `<p class="nmr-experimental">${line}</p>` : line);
  }

  if (!blocks.length) return '';

  // Transparent provenance & estimate notes (never silently hide estimated values!).
  if (includeNotes && hasAnyEstimate) {
    if (style === 'html') {
      blocks.push(
        '<p class="nmr-experimental-note"><em>Note:</em> Values marked ≈ denote literature or illustrative drawing estimates rather than directly reported values.</p>'
      );
    } else if (style === 'latex') {
      blocks.push(
        '\\noindent\\textit{Note:} Values marked $\\approx$ denote literature or illustrative drawing estimates rather than directly reported values.'
      );
    } else if (style === 'markdown') {
      blocks.push(
        '> *Note:* Values marked `≈` denote literature or illustrative drawing estimates rather than directly reported values.'
      );
    } else {
      blocks.push(
        'Note: Values marked ≈ denote literature or illustrative drawing estimates rather than directly reported values.'
      );
    }
  }

  if (includeSources && Array.isArray(spec.sources) && spec.sources.length) {
    const srcLabels = spec.sources
      .map(s => cleanMarkup(pick(s?.label, 'en')))
      .filter(Boolean);
    if (srcLabels.length) {
      const joined = srcLabels.join('; ');
      if (style === 'html') {
        blocks.push(`<p class="nmr-experimental-source"><em>Source:</em> ${escapeHtml(joined)}</p>`);
      } else if (style === 'latex') {
        blocks.push(`\\noindent\\textit{Source:} ${escapeLatex(joined)}`);
      } else if (style === 'markdown') {
        blocks.push(`> *Source:* ${joined}`);
      } else {
        blocks.push(`Source: ${joined}`);
      }
    }
  }

  return blocks.join('\n');
}

// ---------- 2. V2000 Molfile Serializer (Browser-Safe) & NMRium `.nmrium` v4 Exporter ----------

function padLeft(s, w) {
  return String(s).padStart(w, ' ');
}

function padRight(s, w) {
  return String(s).padEnd(w, ' ');
}

const BOND_STEREO_V2000 = { up: 1, down: 6, either: 4 };

/**
 * Serialize an `nmr-walkthrough` molecule `{ atoms, bonds }` to a standard MDL V2000 Molfile.
 */
export function moleculeToMolfileV2000(molecule, title = 'nmr-walkthrough') {
  const atoms = Array.isArray(molecule?.atoms) ? molecule.atoms : [];
  const bonds = Array.isArray(molecule?.bonds) ? molecule.bonds : [];
  if (!atoms.length) return null;

  const idx = new Map(atoms.map((a, i) => [a.id, i + 1]));
  const safeTitle = cleanMarkup(title).slice(0, 72) || 'nmr-walkthrough';
  const validBonds = bonds.filter(b => idx.has(b.a) && idx.has(b.b) && b.a !== b.b);

  const lines = [
    safeTitle,
    '  nmr-walkthrough v3.0 2D',
    '',
    `${padLeft(atoms.length, 3)}${padLeft(validBonds.length, 3)}  0  0  0  0  0  0  0  0999 V2000`,
  ];

  for (const a of atoms) {
    const elMatch = String(a.el || a.label || 'C').match(/^([A-Z][a-z]?)/);
    const el = elMatch ? elMatch[1] : 'C';
    const x = Number.isFinite(Number(a.x)) ? Number(a.x) : 0;
    const y = Number.isFinite(Number(a.y)) ? -Number(a.y) : 0; // SVG Y-down -> Molfile Y-up
    lines.push(`${padLeft(x.toFixed(4), 10)}${padLeft(y.toFixed(4), 10)}    0.0000 ${padRight(el, 3)} 0  0  0  0  0  0  0  0  0  0  0  0`);
  }

  for (const b of validBonds) {
    const a1 = idx.get(b.a);
    const a2 = idx.get(b.b);
    const ord = b.stereo === 'aromatic' ? 4 : Math.min(3, Math.max(1, Number(b.order) || 1));
    const stereo = BOND_STEREO_V2000[b.stereo] || 0;
    lines.push(`${padLeft(a1, 3)}${padLeft(a2, 3)}${padLeft(ord, 3)}${padLeft(stereo, 3)}  0  0  0`);
  }

  lines.push('M  END');
  return lines.join('\n') + '\n';
}

const NMRIUM_COLORS = ['#c10000', '#1d4ed8', '#047857', '#7c3aed', '#b45309', '#be185d'];

/**
 * Convert an `nmr-walkthrough` spec into a valid cheminfo / NMRium v4 `.nmrium` JSON object
 * (or formatted JSON string when `opts.stringify === true`).
 */
export function exportNMRiumJSON(spec, { stringify = false, pretty = true } = {}) {
  if (!spec || typeof spec !== 'object') {
    throw new TypeError('exportNMRiumJSON requires a valid walkthrough spec object');
  }

  const assignedMap = collectAssignments(spec);
  const titleEn = cleanMarkup(pick(spec.shortTitle || spec.title, 'en')) || 'nmr-walkthrough';

  const molecules = [];
  const molfile = moleculeToMolfileV2000(spec.molecule, titleEn);
  if (molfile) {
    molecules.push({
      id: 'mol_1',
      label: titleEn,
      ...(spec.formula ? { formula: cleanMarkup(spec.formula) } : {}),
      ...(spec.smiles ? { smiles: spec.smiles } : {}),
      molfile,
    });
  }

  const nmriumSpectra = [];
  const spectrumMeta = {};
  const peakMeta = {};

  (spec.spectra || []).forEach((sp, idx) => {
    if (!sp || typeof sp !== 'object') return;
    if (sp.kind === 'ir' || sp.kind === 'ms') return;

    const color = NMRIUM_COLORS[idx % NMRIUM_COLORS.length];

    if (sp.kind === '2d') {
      const xNuc = sp.x?.nucleus || '1H';
      const yNuc = sp.y?.nucleus || '13C';
      const dx = xNuc === '1H' ? 0.05 : 0.5;
      const dy = yNuc === '13C' ? 0.5 : 0.05;
      const zones = (sp.peaks || [])
        .filter(p => p && Number.isFinite(Number(p.x)) && Number.isFinite(Number(p.y)))
        .map(p => {
        peakMeta[p.id] = {
          ...(p.label ? { label: p.label } : {}),
          ...(p.weak ? { weak: true } : {}),
          ...(p.expected ? { expected: true } : {}),
          ...(p.phase != null ? { phase: p.phase } : {}),
        };
        return {
          id: `zone_${p.id}`,
          x: { from: +(p.x - dx).toFixed(4), to: +(p.x + dx).toFixed(4) },
          y: { from: +(p.y - dy).toFixed(4), to: +(p.y + dy).toFixed(4) },
          signals: [
            {
              id: p.id,
              x: { delta: p.x },
              y: { delta: p.y },
              kind: p.expected ? 'predicted' : 'signal',
              label: p.label || `${p.x} / ${p.y}`,
              ...(p.weak ? { weak: true } : {}),
              ...(p.expected ? { expected: true } : {}),
              ...(p.phase != null ? { phase: p.phase } : {}),
            },
          ],
        };
      });

      spectrumMeta[sp.id] = {
        kind: '2d',
        type: sp.type || 'HSQC',
        xRange: sp.x?.range,
        yRange: sp.y?.range,
        xRef: sp.x?.ref,
        yRef: sp.y?.ref,
      };

      nmriumSpectra.push({
        id: sp.id,
        display: {
          name: sp.name || sp.type || sp.id,
          color,
          isVisible: true,
        },
        info: {
          dimension: 2,
          nucleus: [xNuc, yNuc],
          experiment: String(sp.type || 'hsqc').toLowerCase(),
          isFid: false,
          isFt: true,
          isComplex: false,
          title: sp.type || sp.id,
        },
        data: { rr: { z: [], minX: Math.min(...(sp.x?.range || [0, 10])), maxX: Math.max(...(sp.x?.range || [0, 10])), minY: Math.min(...(sp.y?.range || [0, 200])), maxY: Math.max(...(sp.y?.range || [0, 200])) } },
        zones: { values: zones },
      });
      return;
    }

    // 1D spectrum
    const nucleus = sp.nucleus || '1H';
    const solvent = inferSolvent(spec, sp);
    const traceXY = sp.trace ? decompressTraceLTTBBrowser(sp.trace) : { x: [], re: [] };

    const rangesValues = [];
    const peaksValues = [];

    for (const p of sp.peaks || []) {
      const hasSpan = Array.isArray(p.span) && p.span.length === 2;
      const delta = Number.isFinite(Number(p.ppm))
        ? Number(p.ppm)
        : hasSpan
          ? +((Number(p.span[0]) + Number(p.span[1])) / 2).toFixed(4)
          : null;
      if (delta === null) continue;

      const assignedLabel = assignedMap[p.id] || null;
      const solventFlag = isSolventPeak(p, assignedMap);
      const js = Array.isArray(p.J)
        ? p.J.map(Number)
            .filter(v => Number.isFinite(v) && v > 0)
            .map(c => ({ coupling: c, multiplicity: '' }))
        : [];

      let from, to;
      if (hasSpan) {
        from = Math.min(Number(p.span[0]), Number(p.span[1]));
        to = Math.max(Number(p.span[0]), Number(p.span[1]));
      } else {
        const jHalfPpm = sp.mhz && js.length ? js.reduce((s, j) => s + j.coupling, 0) / (2 * sp.mhz) : 0;
        const pad = nucleus === '1H' ? Math.max(0.04, jHalfPpm + 0.02) : 0.4;
        from = +(delta - pad).toFixed(4);
        to = +(delta + pad).toFixed(4);
      }

      peakMeta[p.id] = {
        ...(hasSpan ? { span: p.span } : {}),
        ...(p.mult !== undefined ? { mult: p.mult } : {}),
        ...(p.J !== undefined ? { J: p.J } : {}),
        ...(p.nH !== undefined ? { nH: p.nH } : {}),
        ...(p.intensity !== undefined ? { intensity: p.intensity } : {}),
        ...(p.type !== undefined ? { type: p.type } : {}),
        ...(p.lw !== undefined ? { lw: p.lw } : {}),
        ...(p.note !== undefined ? { note: p.note } : {}),
        ...(p.est ? { est: true } : {}),
        ...(p.Jest ? { Jest: true } : {}),
        ...(p.phase != null ? { phase: p.phase } : {}),
      };

      rangesValues.push({
        id: `range_${p.id}`,
        from,
        to,
        integration: Number.isFinite(Number(p.nH)) ? Number(p.nH) : Number.isFinite(Number(p.intensity)) ? Number(p.intensity) : 1,
        kind: solventFlag ? 'solvent' : 'signal',
        signals: [
          {
            id: p.id,
            delta,
            multiplicity: p.mult || (nucleus === '1H' ? 's' : ''),
            js,
            diaIDs: assignedLabel ? [assignedLabel] : [],
            ...(assignedLabel ? { assignment: assignedLabel } : {}),
            ...(p.phase != null ? { sign: p.phase } : {}),
          },
        ],
      });

      peaksValues.push({
        id: p.id,
        x: delta,
        y: Number.isFinite(Number(p.intensity)) ? Number(p.intensity) : Number.isFinite(Number(p.nH)) ? Number(p.nH) : 1,
        width: Number.isFinite(Number(p.lw)) ? Number(p.lw) : 0,
        name: assignedLabel || '',
        ...(p.type !== undefined ? { type: p.type } : {}),
      });
    }

    spectrumMeta[sp.id] = {
      kind: '1d',
      range: sp.range,
      nucleus,
    };

    nmriumSpectra.push({
      id: sp.id,
      display: {
        name: sp.name || `${nucleus} NMR`,
        color,
        isVisible: true,
      },
      info: {
        dimension: 1,
        nucleus,
        ...(Number.isFinite(sp.mhz) ? { originFrequency: sp.mhz, baseFrequency: sp.mhz } : {}),
        ...(solvent ? { solvent } : {}),
        experiment: '1d',
        isFid: false,
        isFt: true,
        isComplex: false,
        title: sp.name || `${titleEn} (${nucleus})`,
      },
      data: traceXY,
      ranges: { values: rangesValues },
      peaks: { values: peaksValues },
    });
  });

  const nmriumDoc = {
    version: 4,
    data: {
      spectra: nmriumSpectra,
      molecules,
    },
    nmrWalkthroughMeta: {
      schemaVersion: '3.0',
      exportedBy: 'nmr-walkthrough',
      exportedAt: new Date().toISOString(),
      title: spec.title || null,
      shortTitle: spec.shortTitle || null,
      formula: spec.formula || null,
      note: spec.note || null,
      sources: Array.isArray(spec.sources) ? spec.sources : [],
      assignments: assignedMap,
      spectrumMeta,
      peakMeta,
      ...(spec.molecule?.atoms ? { moleculeAtoms: spec.molecule.atoms, moleculeBonds: spec.molecule.bonds || [] } : {}),
    },
  };

  if (stringify) {
    return JSON.stringify(nmriumDoc, null, pretty ? 2 : 0);
  }
  return nmriumDoc;
}

// ---------- 3. Student Quiz / Blind-Exam Pack Exporter ----------

function normalizeAnswerString(s) {
  return cleanMarkup(s)
    .toLowerCase()
    .replace(/^answer\s*[:：]\s*/i, '')
    .replace(/^答案\s*[:：]\s*/i, '')
    .replace(/\s+/g, ' ')
    .trim();
}

function extractAcceptedAnswers(spec, extraAnswers = []) {
  const candidates = new Set();
  const addText = raw => {
    if (!raw || typeof raw !== 'string') return;
    const base = normalizeAnswerString(raw);
    if (!base) return;
    candidates.add(base);
    // Split parenthetical synonym: e.g. "4-hydroxy-3-methoxybenzaldehyde (vanillin)"
    // or "4-羟基-3-甲氧基苯甲醛（香草醛）"
    const parenMatch = base.match(/^(.+?)\s*[（(]([^()（）]+)[)）]\s*$/);
    if (parenMatch) {
      const mainPart = parenMatch[1].trim();
      const altPart = parenMatch[2].trim();
      if (mainPart) candidates.add(mainPart);
      if (altPart) candidates.add(altPart);
    }
  };

  if (typeof spec.answer === 'string') {
    addText(spec.answer);
  } else if (spec.answer && typeof spec.answer === 'object') {
    addText(spec.answer.en);
    addText(spec.answer.zh);
  }
  if (typeof spec.smiles === 'string' && spec.smiles.trim()) {
    candidates.add(spec.smiles.trim());
  }
  for (const extra of extraAnswers) {
    addText(String(extra));
  }
  return [...candidates];
}

function canonicalStringify(value) {
  if (value === null || typeof value !== 'object') return JSON.stringify(value);
  if (Array.isArray(value)) return '[' + value.map(canonicalStringify).join(',') + ']';
  const keys = Object.keys(value).sort();
  return '{' + keys.map(k => JSON.stringify(k) + ':' + canonicalStringify(value[k])).join(',') + '}';
}

function buildPeakTable(sp, anonymizedPeaks) {
  if (sp.kind === '2d') {
    return {
      spectrumId: sp.id,
      kind: '2d',
      type: sp.type,
      axes: { x: sp.x?.nucleus || '1H', y: sp.y?.nucleus || '13C' },
      rows: anonymizedPeaks.map(p => ({
        id: p.id,
        x: p.x,
        y: p.y,
        ...(p.weak ? { weak: true } : {}),
        ...(p.phase != null ? { phase: p.phase } : {}),
      })),
    };
  }
  return {
    spectrumId: sp.id,
    kind: '1d',
    nucleus: sp.nucleus || '1H',
    ...(Number.isFinite(sp.mhz) ? { mhz: sp.mhz } : {}),
    ...(sp.solvent ? { solvent: sp.solvent } : {}),
    rows: anonymizedPeaks
      .slice()
      .sort((a, b) => peakSortKey(b) - peakSortKey(a))
      .map(p => ({
        id: p.id,
        ...(Array.isArray(p.span) ? { span: p.span } : { ppm: p.ppm }),
        ...(p.mult ? { mult: p.mult } : {}),
        ...(Array.isArray(p.J) && p.J.length ? { J: p.J.slice().sort((a, b) => b - a) } : {}),
        ...(Number.isFinite(p.nH) ? { nH: p.nH } : {}),
        ...(p.type ? { type: p.type } : {}),
        ...(Number.isFinite(p.intensity) ? { intensity: p.intensity } : {}),
        ...(p.phase != null ? { phase: p.phase } : {}),
        ...(p.est ? { est: true } : {}),
        ...(p.Jest ? { Jest: true } : {}),
      })),
  };
}

/**
 * Export a spoiler-stripped student quiz / blind-exam pack with a verifiable SHA-256 answer rubric.
 * In default `blind` mode:
 * - Removes compound name, `answer`, `molecule`/SMILES/InChI, step explanations, source titles/URLs,
 *   structure-predicted (`expected: true`) 2D cross peaks, and functional-group-leaking peak IDs/labels.
 * - Preserves raw spectra, molecular formula, DBE, and anonymized peak tables + SHA-256 verification hashes.
 */
export function exportQuizPack(spec, opts = {}) {
  if (!spec || typeof spec !== 'object') {
    throw new TypeError('exportQuizPack requires a valid walkthrough spec object');
  }

  const mode = opts.mode === 'guided' ? 'guided' : 'blind';
  const stripStructure = opts.stripStructure !== false;
  const stripStepExplanations = opts.stripStepExplanations !== false;
  const anonymizePeakIds = opts.anonymizePeakIds !== false;
  const includeExpected2D = Boolean(opts.includeExpected2D);
  const formula = spec.formula ? cleanMarkup(spec.formula) : null;
  const dbe = computeDBEFromFormula(formula);
  const assignedOriginal = collectAssignments(spec);

  const salt =
    typeof opts.salt === 'string' && opts.salt.trim()
      ? opts.salt.trim()
      : 'nmr-quiz-' + sha256Hex(canonicalStringify({ formula, answer: spec.answer || null, nSpectra: (spec.spectra || []).length })).slice(0, 16);

  const peakIdMap = {}; // originalId -> quizId
  const reversePeakIdMap = {}; // quizId -> originalId
  const quizSpectra = [];
  const peakTables = [];
  const solventSummary = [];

  for (const sp of spec.spectra || []) {
    if (!sp || typeof sp !== 'object') continue;
    if (sp.kind === '2d') {
      const peaks = [];
      let k = 1;
      for (const p of sp.peaks || []) {
        if (!p || !Number.isFinite(Number(p.x)) || !Number.isFinite(Number(p.y))) continue;
        if (p.expected && !includeExpected2D) continue;
        const qid = anonymizePeakIds ? `${sp.id}_p${k++}` : p.id;
        peakIdMap[p.id] = qid;
        reversePeakIdMap[qid] = p.id;
        peaks.push({
          id: qid,
          x: p.x,
          y: p.y,
          // Pure numeric coordinates only — never leak functional group labels like "OH / 151.7" or "H3/H4"!
          label: `${p.x} / ${p.y}`,
          ...(p.weak ? { weak: true } : {}),
          ...(p.phase != null ? { phase: p.phase } : {}),
        });
      }
      const cleanSp = {
        id: sp.id,
        kind: '2d',
        type: sp.type,
        x: { ...sp.x },
        y: { ...sp.y },
        peaks,
      };
      quizSpectra.push(cleanSp);
      peakTables.push(buildPeakTable(cleanSp, peaks));
    } else if (sp.kind === 'ir') {
      const peaks = [];
      let k = 1;
      for (const p of sp.peaks || []) {
        if (!p || !Number.isFinite(Number(p.wn))) continue;
        const qid = anonymizePeakIds ? `${sp.id}_p${k++}` : p.id;
        peakIdMap[p.id] = qid;
        reversePeakIdMap[qid] = p.id;
        const cleanPeak = { id: qid, wn: Number(p.wn) };
        if (Number.isFinite(Number(p.intensity))) cleanPeak.intensity = Number(p.intensity);
        if (Number.isFinite(Number(p.width))) cleanPeak.width = Number(p.width);
        if (p.est) cleanPeak.est = true;
        peaks.push(cleanPeak);
      }
      const cleanSp = {
        id: sp.id,
        kind: 'ir',
        ...(Array.isArray(sp.range) && sp.range.length === 2 && sp.range.every(v => Number.isFinite(Number(v)))
          ? { range: [Number(sp.range[0]), Number(sp.range[1])] }
          : {}),
        peaks,
        ...(sp.trace ? { trace: sp.trace } : {}),
      };
      quizSpectra.push(cleanSp);
      peakTables.push({
        spectrumId: cleanSp.id,
        kind: 'ir',
        rows: peaks.slice().sort((a, b) => b.wn - a.wn),
      });
    } else if (sp.kind === 'ms') {
      const SAFE_ADDUCT_RE = /^\[M(?:[+-][A-Za-z0-9]+)*\][+-]?\d*$/;
      const peaks = [];
      let k = 1;
      for (const p of sp.peaks || []) {
        if (!p || !Number.isFinite(Number(p.mz))) continue;
        const qid = anonymizePeakIds ? `${sp.id}_p${k++}` : p.id;
        peakIdMap[p.id] = qid;
        reversePeakIdMap[qid] = p.id;
        const cleanPeak = { id: qid, mz: Number(p.mz) };
        if (Number.isFinite(Number(p.intensity))) cleanPeak.intensity = Number(p.intensity);
        if (Number.isFinite(Number(p.relIntensity))) cleanPeak.relIntensity = Number(p.relIntensity);
        if (Number.isFinite(Number(p.charge))) cleanPeak.charge = Number(p.charge);
        if (typeof p.adduct === 'string' && SAFE_ADDUCT_RE.test(p.adduct.trim())) {
          cleanPeak.adduct = p.adduct.trim();
        }
        if (p.est) cleanPeak.est = true;
        peaks.push(cleanPeak);
      }
      const cleanSp = {
        id: sp.id,
        kind: 'ms',
        ...(Array.isArray(sp.range) && sp.range.length === 2 && sp.range.every(v => Number.isFinite(Number(v)))
          ? { range: [Number(sp.range[0]), Number(sp.range[1])] }
          : {}),
        peaks,
        ...(sp.trace ? { trace: sp.trace } : {}),
      };
      quizSpectra.push(cleanSp);
      peakTables.push({
        spectrumId: cleanSp.id,
        kind: 'ms',
        rows: peaks.slice().sort((a, b) => b.mz - a.mz),
      });
    } else {
      const solvent = inferSolvent(spec, sp);
      if (solvent && !solventSummary.includes(solvent)) solventSummary.push(solvent);
      const peaks = [];
      let k = 1;
      for (const p of sp.peaks || []) {
        const qid = anonymizePeakIds ? `${sp.id}_p${k++}` : p.id;
        peakIdMap[p.id] = qid;
        reversePeakIdMap[qid] = p.id;
        const cleanPeak = { id: qid };
        if (Array.isArray(p.span)) cleanPeak.span = p.span.slice();
        else if (Number.isFinite(Number(p.ppm))) cleanPeak.ppm = Number(p.ppm);
        if (p.mult) cleanPeak.mult = p.mult;
        if (Array.isArray(p.J) && p.J.length) cleanPeak.J = p.J.slice();
        if (Number.isFinite(Number(p.nH))) cleanPeak.nH = Number(p.nH);
        if (p.type !== undefined && p.type !== '') cleanPeak.type = p.type;
        if (Number.isFinite(Number(p.intensity))) cleanPeak.intensity = Number(p.intensity);
        if (Number.isFinite(Number(p.lw))) cleanPeak.lw = Number(p.lw);
        if (p.phase != null) cleanPeak.phase = p.phase;
        if (p.est) cleanPeak.est = true;
        if (p.Jest) cleanPeak.Jest = true;
        peaks.push(cleanPeak);
      }
      const cleanSp = {
        id: sp.id,
        kind: '1d',
        nucleus: sp.nucleus || '1H',
        ...(Number.isFinite(sp.mhz) ? { mhz: sp.mhz } : {}),
        ...(solvent ? { solvent } : {}),
        range: Array.isArray(sp.range) ? sp.range.slice() : undefined,
        peaks,
        ...(sp.trace ? { trace: sp.trace } : {}),
      };
      quizSpectra.push(cleanSp);
      peakTables.push(buildPeakTable(cleanSp, peaks));
    }
  }

  // Build anonymized assignment rubric (quizPeakId -> target label).
  const anonymizedAssignments = {};
  for (const [origId, label] of Object.entries(assignedOriginal)) {
    const qid = peakIdMap[origId];
    if (qid) anonymizedAssignments[qid] = label;
  }

  const acceptedAnswers = extractAcceptedAnswers(spec, opts.extraAnswers || []);
  const acceptedAnswerHashes = acceptedAnswers.map(ans => sha256Hex(`${salt}:${ans}`));
  const primaryAnswerHash = acceptedAnswerHashes[0] || null;
  const formulaHash = formula ? sha256Hex(`${salt}:formula:${formula.toLowerCase()}`) : null;
  const assignmentHash = sha256Hex(`${salt}:assign:${canonicalStringify(anonymizedAssignments)}`);
  const structureHash = spec.molecule?.atoms?.length
    ? sha256Hex(`${salt}:mol:${canonicalStringify(spec.molecule)}`)
    : null;

  const rubric = {
    formula,
    dbe,
    answer: spec.answer || null,
    acceptedAnswers,
    smiles: spec.smiles || null,
    molecule: spec.molecule || null,
    assignments: anonymizedAssignments,
    peakIdMap,
    sources: Array.isArray(spec.sources) ? spec.sources : [],
  };
  const rubricDigest = 'sha256:' + sha256Hex(`${salt}:rubric:${canonicalStringify(rubric)}`);

  const expSummary = quizSpectra
    .map(s =>
      s.kind === '2d'
        ? s.type
        : s.kind === 'ir'
          ? 'IR'
          : s.kind === 'ms'
            ? 'MS'
            : `${s.nucleus}${s.mhz ? ` (${s.mhz} MHz)` : ''}`
    )
    .join(', ');

  const blindPromptEn = `Determine the molecular structure and assign all NMR signals for unknown compound ${formula || '(formula omitted)'}${dbe !== null ? ` (DBE = ${dbe})` : ''} from the provided spectra: ${expSummary}${solventSummary.length ? ` in ${solventSummary.join('/')}` : ''}.`;
  const blindPromptZh = `根据提供的谱图（${expSummary}${solventSummary.length ? `，溶剂 ${solventSummary.join('/')}` : ''}），推导未知物 ${formula || ''}${dbe !== null ? `（不饱和度 DBE = ${dbe}）` : ''} 的分子结构并完成信号归属。`;

  const guidedQuestions =
    mode === 'guided' && !stripStepExplanations
      ? (spec.steps || [])
          .filter(s => s?.ask)
          .map((s, i) => ({
            step: i + 1,
            spectrum: s.spectrum || null,
            ask: s.ask,
          }))
      : [];

  const quiz = {
    quizId: 'quiz_' + sha256Hex(`${salt}:${formula || 'unknown'}:${expSummary}`).slice(0, 12),
    mode,
    title: {
      en: `NMR Structure Elucidation Exam${formula ? `: ${formula}` : ''}`,
      zh: `NMR 结构解析盲测题${formula ? `：${formula}` : ''}`,
    },
    formula,
    dbe,
    prompt: {
      en: blindPromptEn,
      zh: blindPromptZh,
    },
    spectra: quizSpectra,
    peakTables,
    ...(!stripStructure && spec.molecule ? { molecule: spec.molecule } : {}),
    ...(guidedQuestions.length ? { questions: guidedQuestions } : {}),
    sourcesRedacted: Array.isArray(spec.sources) ? spec.sources.length : 0,
    sourceDigests: (spec.sources || []).map(s =>
      s?.digest ? s.digest : 'sha256:' + sha256Hex(canonicalStringify(s || {}))
    ),
    verification: {
      algorithm: 'SHA-256',
      salt,
      rubricDigest,
      answerHash: primaryAnswerHash,
      acceptedAnswerHashes,
      formulaHash,
      assignmentHash,
      structureHash,
    },
  };

  const answerKey = {
    quizId: quiz.quizId,
    rubricDigest,
    salt,
    rubric,
    stepSolutions: (spec.steps || []).map((s, idx) => ({
      step: idx + 1,
      title: s.title || null,
      so: s.so || null,
      assign: s.assign || null,
    })),
  };

  return {
    format: 'nmr-walkthrough-quiz-pack',
    version: '3.0',
    quiz,
    answerKey,
    verification: quiz.verification,
  };
}

/**
 * Verify a student's candidate answer string (compound name / IUPAC / Chinese name / SMILES)
 * against a quiz pack or spoiler-stripped `quiz` object using its SHA-256 verification bundle.
 */
export function verifyQuizAnswer(quizOrPack, candidateAnswer) {
  const v = quizOrPack?.verification || quizOrPack?.quiz?.verification;
  if (!v || !v.salt || !Array.isArray(v.acceptedAnswerHashes)) {
    throw new TypeError('verifyQuizAnswer requires a quiz pack or quiz object with a SHA-256 verification block');
  }
  const normalized = normalizeAnswerString(String(candidateAnswer ?? ''));
  const rawTrimmed = String(candidateAnswer ?? '').trim();
  const normHash = sha256Hex(`${v.salt}:${normalized}`);
  const rawHash = sha256Hex(`${v.salt}:${rawTrimmed}`);
  const matched = v.acceptedAnswerHashes.includes(normHash) || v.acceptedAnswerHashes.includes(rawHash);
  return {
    match: matched,
    normalized,
    hash: normHash,
    algorithm: v.algorithm || 'SHA-256',
  };
}

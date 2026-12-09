// Validate a walkthrough spec and render it into one self-contained HTML page.
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

const here = dirname(fileURLToPath(import.meta.url));
const isText = v => typeof v === 'string' || (v && typeof v === 'object' && (typeof v.zh === 'string' || typeof v.en === 'string'));
const isRange = r => Array.isArray(r) && r.length === 2 && r.every(Number.isFinite) && r[0] !== r[1];
const pos = p => Number.isFinite(p.ppm) ? p.ppm : isRange(p.span) ? (p.span[0] + p.span[1]) / 2 : NaN;   // a reported range is drawn at its middle
const inRange = (v, [hi, lo]) => { const [a, b] = hi >= lo ? [lo, hi] : [hi, lo]; return v >= a && v <= b; };

// ---------- provenance audit ----------
// Every value the page shows as measured must be traceable to a listed source. A shift or J counts as
// traced when (a) some number in a source's label or covers rounds to it at the value's own precision
// (the source says 6.978, the page shows 6.98), or (b) the peak names the source explicitly with src.
// A 2D map counts as traced when a source names that experiment (HSQC also matches HMQC, gHSQC, HSQC-ME).
const flat = t => t == null ? '' : typeof t === 'string' ? t : [t.zh, t.en].filter(Boolean).join(' \n ');
// Spellings of the same experiment that a source may use.
const ALIAS = { COSY: ['COSY', 'gCOSY', 'DQF-COSY', 'H,H-COSY'], HSQC: ['HSQC', 'HMQC', 'gHSQC', 'gHMQC', 'HSQC-ME'], HMQC: ['HSQC', 'HMQC', 'gHSQC', 'gHMQC'],
  HMBC: ['HMBC', 'gHMBC'], TOCSY: ['TOCSY'], NOESY: ['NOESY', 'ROESY', 'NOE'], ROESY: ['ROESY', 'NOESY'], DEPT: ['DEPT'] };
// A value is matched when some number in the source rounds to it at the value's own precision (6.978 -> 6.98).
const decimals = v => (String(v).split('.')[1] || '').length;
const numbersIn = text => (text.match(/(?<![0-9.A-Za-z_])\d+(?:\.\d+)?(?![0-9])(?!(?!Hz|MHz|ppm)[A-Za-z])/g) || []).map(Number);
const hasNum = (text, v) => { const tol = 0.5 * 10 ** -decimals(v) + 1e-9; return numbersIn(text).some(n => Math.abs(n - v) <= tol && decimals(n) >= decimals(v)); };
export function audit(spec) {
  const srcs = (spec.sources || []).map((q, k) => ({ k, id: q.id, text: flat(q.label) + ' \n ' + flat(q.covers) }));
  const byId = new Map(srcs.filter(s => s.id).map(s => [s.id, s]));
  const find = (v, p) => { const q = srcs.filter(s => hasNum(s.text, v)).map(s => s.k); if (q.length) return q; return [].concat(p.src || []).map(id => byId.get(id)).filter(Boolean).map(s => s.k); };
  const rows = [], issues = [];
  for (const sp of spec.spectra || []) {
    if (sp.kind === '2d') {
      const names = ALIAS[String(sp.type).toUpperCase()] || [sp.type];
      const cov = [].concat(sp.src || []).map(id => byId.get(id)).filter(Boolean).map(s => s.k);
      const by = cov.length ? cov : srcs.filter(s => names.some(n => new RegExp('(^|[^A-Za-z])' + n.replace(/[-,]/g, m => '\\' + m) + '(?![A-Za-z])', 'i').test(s.text))).map(s => s.k);
      const listed = (sp.peaks || []).filter(p => !p.expected && !p.mirror);
      rows.push({ spectrum: sp.id, what: sp.type + ' spectrum', status: by.length ? 'measured' : 'unsourced', src: by });
      if (!by.length && listed.length) issues.push({ level: 'error', msg: `spectrum ${sp.id}: no source mentions a ${sp.type} experiment, but ${listed.length} of its peaks are drawn as measured. Do not draw a spectrum the source lacks; if it is real, name it in that source's covers (or set src on the spectrum)` });
      for (const p of sp.peaks || []) if (!p.mirror) rows.push({ spectrum: sp.id, peak: p.id, what: `${sp.type} ${p.x} / ${p.y}`, status: p.expected ? 'expected' : by.length ? 'measured' : 'unsourced', src: p.expected ? [] : by });
      continue;
    }
    // The field strength sets how wide multiplets are drawn, so it must match the source too.
    // 13C, 15N ... may also be implied by the proton frequency through the fixed gyromagnetic ratio.
    if (Number.isFinite(sp.mhz)) {
      const all = srcs.map(s => s.text).join(' '), RATIO = { '13C': 0.25145, '15N': 0.10137, '19F': 0.94077, '31P': 0.40481 };
      const near = (a, b) => Math.abs(a - b) <= Math.max(1, 0.02 * b);
      const ok = numbersIn(all).some(n => near(n, sp.mhz) || (RATIO[sp.nucleus] && n >= 40 && near(n * RATIO[sp.nucleus], sp.mhz)));
      if (!ok) issues.push({ level: 'warn', msg: `spectrum ${sp.id}: mhz ${sp.mhz} does not match any field strength in the sources; multiplets are drawn at this frequency, so use the measured one` });
    }
    const seen = new Map();
    for (const p of sp.peaks || []) if (Number.isFinite(p.ppm) && !p.span && !p.est) {
      if (seen.has(p.ppm)) issues.push({ level: 'warn', msg: `spectrum ${sp.id}: peaks ${seen.get(p.ppm)} and ${p.id} both sit at δ ${p.ppm}. If the source lists two signals there, quote both in covers; if not, one of them is not measured` });
      else seen.set(p.ppm, p.id); }
    for (const p of sp.peaks || []) {
      const span = Array.isArray(p.span) && p.span.length === 2 && p.span.every(Number.isFinite) ? p.span : null;
      if (!span && !Number.isFinite(p.ppm)) continue;
      const what = span ? `δ ${span[0]}–${span[1]}` : `δ ${p.ppm}`;
      if (p.est) rows.push({ spectrum: sp.id, peak: p.id, what, status: 'estimate', src: [] });
      else {
        // A reported range is traced through both of its ends; its middle is only where the picture draws it.
        const sets = (span || [p.ppm]).map(v => find(v, p)), by = sets.reduce((a, b) => a.filter(k => b.includes(k)));
        rows.push({ spectrum: sp.id, peak: p.id, what, status: by.length ? 'measured' : 'unmatched', src: by });
        if (!by.length) issues.push({ level: 'warn', msg: `spectrum ${sp.id}: ${what} (peak ${p.id}) is shown as measured but no source's covers contains ${span ? 'both ends of this range' : 'this number'}. Quote it in covers, attribute it with src, or mark it est` });
      }
      for (const j of [].concat(p.J ?? [])) {
        if (p.Jest) rows.push({ spectrum: sp.id, peak: p.id, what: `J ${j} Hz`, status: 'estimate', src: [] });
        else { const by = find(j, p); rows.push({ spectrum: sp.id, peak: p.id, what: `J ${j} Hz`, status: by.length ? 'measured' : 'unmatched', src: by });
          if (!by.length) issues.push({ level: 'warn', msg: `spectrum ${sp.id}: J ${j} Hz (peak ${p.id}) is shown as measured but no source's covers contains this number. Quote it in covers, attribute it with src, or mark it Jest` }); }
      }
    }
  }
  // The prose must not quietly upgrade an estimate: a step that states an est / Jest value needs a hedge right before it.
  const estJ = new Set(), estD = new Set();
  for (const sp of spec.spectra || []) if (sp.kind !== '2d') for (const p of sp.peaks || []) {
    if (p.Jest) for (const j of [].concat(p.J ?? [])) estJ.add(+j);
    if (p.est && Number.isFinite(p.ppm)) estD.add(p.ppm); }
  const HEDGE = /≈|~|约|大约|典型|估|通常|按|画|about|approx|typical|estimat|usual|drawn|assum/i;
  (spec.steps || []).forEach((st, n) => { for (const k of ['ask', 'text', 'so', 'check']) for (const t of [st[k]?.zh, st[k]?.en, typeof st[k] === 'string' ? st[k] : null]) {
    if (typeof t !== 'string') continue;
    for (const m of t.matchAll(/(?<![0-9.])\d+\.\d+(?![0-9])/g)) {
      const v = +m[0], before = t.slice(Math.max(0, m.index - 16), m.index), after = t.slice(m.index + m[0].length, m.index + m[0].length + 4);
      const isJ = estJ.has(v) && /Hz/.test(after), isD = estD.has(v);
      const clause = t.slice(m.index).split(/[。；;.!?](?:\s|$)|。|；/)[0];
      if ((isJ || isD) && !HEDGE.test(before) && !HEDGE.test(clause)) issues.push({ level: 'warn', msg: `step ${n + 1} ${k}: states ${m[0]}${isJ ? ' Hz' : ''} as if measured, but that value is marked ${isJ ? 'Jest' : 'est'}. Write it as ≈ ${m[0]} (or say it is a typical value)` });
    } } });
  const count = s => rows.filter(r => r.status === s).length;
  return { summary: { measured: count('measured'), estimate: count('estimate'), expected: count('expected'), unmatched: count('unmatched') + count('unsourced') }, rows, issues };
}

// ---------- chemistry consistency ----------
// Real numbers can still be stitched into a wrong picture. These checks compare the parts with each other:
// the drawn structure against the formula, each atom's valence, the 2D cross peaks against the 1D peaks.
const VAL = { C: [4], N: [3], O: [2], S: [2, 4, 6], P: [3, 5], F: [1], Cl: [1], Br: [1], I: [1], B: [3], Si: [4], H: [1] };
const clean = s => String(s ?? '').replace(/_\{(\d+)\}/g, '$1').replace(/[₀-₉]/g, c => '₀₁₂₃₄₅₆₇₈₉'.indexOf(c));
export function parseFormula(f) {
  const t = clean(f).replace(/\s/g, ''); if (!t || !/^([A-Z][a-z]?\d*)+$/.test(t)) return null;
  const out = {}; for (const [, el, n] of t.matchAll(/([A-Z][a-z]?)(\d*)/g)) out[el] = (out[el] || 0) + (n ? +n : 1);
  return out;
}
export function chemistry(spec) {
  const issues = [], warn = msg => issues.push({ level: 'warn', msg });
  const mol = spec.molecule, formula = parseFormula(spec.formula);
  if (mol && Array.isArray(mol.atoms) && mol.atoms.length) {
    const order = new Map(mol.atoms.map(a => [a.id, 0]));
    for (const b of mol.bonds || []) for (const id of [b.a, b.b]) if (order.has(id)) order.set(id, order.get(id) + (b.order || 1));
    const count = {}; let readable = true;
    const add = (el, n) => { count[el] = (count[el] || 0) + n; };
    for (const a of mol.atoms) {
      const label = clean(a.label);
      if (!label) {                                           // a bare vertex: carbon (or a.el) with implicit H
        const el = a.el || 'C', v = VAL[el]?.[0];
        if (!v) { readable = false; continue; }
        const h = v - order.get(a.id);
        if (h < 0) warn(`atom ${a.id} (${el}) has bonds of total order ${order.get(a.id)}, more than its valence ${v}`);
        add(el, 1); add('H', Math.max(0, h)); continue;
      }
      const parts = [...label.matchAll(/([A-Z][a-z]?)(\d*)/g)];
      if (!parts.length || parts.map(m => m[0]).join('') !== label.replace(/[^A-Za-z0-9]/g, '') || parts.some(m => !VAL[m[1]])) { readable = false; continue; }
      for (const [, el, n] of parts) add(el, n ? +n : 1);
      // Valence of single-centre labels such as CH3, CH, NH, OH, O, C: H count + bond orders must fit.
      const heavy = parts.filter(m => m[1] !== 'H');
      if (heavy.length === 1 && (heavy[0][2] || '1') === '1') {
        const el = heavy[0][1], h = parts.filter(m => m[1] === 'H').reduce((s, m) => s + (m[2] ? +m[2] : 1), 0), got = h + order.get(a.id);
        if (!VAL[el].includes(got)) warn(`atom ${a.id} (${label}): ${h} H + bonds of order ${order.get(a.id)} = ${got}, but ${el} takes ${VAL[el].join(' or ')}. Check the bond orders`);
      }
    }
    if (formula && readable) {
      const els = [...new Set([...Object.keys(formula), ...Object.keys(count)])].sort();
      const show = c => els.filter(e => c[e]).map(e => e + (c[e] > 1 ? c[e] : '')).join('');
      if (els.some(e => (formula[e] || 0) !== (count[e] || 0))) warn(`the drawn structure is ${show(count)} but the formula is ${show(formula)}: the answer and the formula disagree`);
    }
  }
  if (formula) {
    for (const sp of spec.spectra || []) if (sp.kind !== '2d' && sp.nucleus === '1H') {
      const sum = sp.peaks.reduce((s, p) => s + (Number(p.nH) || 0), 0);
      if (sum > (formula.H || 0)) warn(`spectrum ${sp.id}: integrals add up to ${sum} H but the formula has ${formula.H || 0}`);
    }
    for (const sp of spec.spectra || []) if (sp.kind !== '2d' && sp.nucleus === '13C') {
      const solvent = /CDCl|DMSO|CD3OD|C6D6|acetone|solvent|溶剂/i, assigned = Object.assign({}, ...(spec.steps || []).map(s => s.assign || {}));
      const label = id => { const v = assigned[id]; return typeof v === 'string' ? v : [v?.zh, v?.en].join(' '); };
      const n = sp.peaks.filter(p => !solvent.test(label(p.id))).length;
      if (n > (formula.C || 0)) warn(`spectrum ${sp.id}: ${n} carbon signals but the formula has only ${formula.C || 0} C`);
    }
  }
  // Every cross peak should sit on a peak of each 1D spectrum it projects onto.
  const oneD = nuc => (spec.spectra || []).filter(s => s.kind !== '2d' && s.nucleus === nuc).flatMap(s => s.peaks);
  for (const sp of spec.spectra || []) if (sp.kind === '2d') for (const ax of ['x', 'y']) {
    const nuc = sp[ax]?.nucleus, list = oneD(nuc); if (!list.length) continue;
    const tol = nuc === '1H' ? 0.03 : 0.6;
    for (const p of sp.peaks || []) {
      const v = p[ax]; if (!Number.isFinite(v)) continue;
      const hit = list.some(q => Array.isArray(q.span) ? v <= Math.max(...q.span) + tol && v >= Math.min(...q.span) - tol : Number.isFinite(q.ppm) && Math.abs(q.ppm - v) <= tol);
      if (!hit) warn(`spectrum ${sp.id}: cross peak ${p.id} at ${nuc} ${v} lines up with no ${nuc} peak (±${tol} ppm). A 2D peak must sit on signals of the 1D spectra`);
    }
  }
  return issues;
}

export function validate(spec) {
  const errors = [], warnings = [];
  const err = m => errors.push(m), warn = m => warnings.push(m);
  if (!spec || typeof spec !== 'object') return { errors: ['spec must be an object'], warnings };
  if (!isText(spec.title)) err('title is required (string or {zh,en})');
  if (spec.lang !== undefined && !['both', 'zh', 'en'].includes(spec.lang)) err(`lang must be "both", "zh" or "en" (got ${JSON.stringify(spec.lang)})`);
  if (!Array.isArray(spec.spectra) || !spec.spectra.length) err('spectra must be a non-empty array');
  if (!Array.isArray(spec.steps) || !spec.steps.length) err('steps must be a non-empty array');
  if (errors.length) return { errors, warnings };

  const atomIds = new Set(), bondIds = new Set(), peakOwner = new Map(), spIds = new Set();
  if (spec.molecule) {
    for (const a of spec.molecule.atoms || []) {
      if (!a.id || !Number.isFinite(a.x) || !Number.isFinite(a.y)) err(`atom ${JSON.stringify(a.id)} needs id, x, y`);
      if (atomIds.has(a.id)) err(`duplicate atom id ${a.id}`);
      atomIds.add(a.id);
    }
    for (const b of spec.molecule.bonds || []) {
      if (!atomIds.has(b.a) || !atomIds.has(b.b)) err(`bond ${b.a}-${b.b} refers to an unknown atom`);
      if (b.id) bondIds.add(b.id);
    }
  } else warn('no molecule: the structure panel will be hidden');

  for (const sp of spec.spectra) {
    if (!sp.id) { err('every spectrum needs an id'); continue; }
    if (spIds.has(sp.id)) err(`duplicate spectrum id ${sp.id}`);
    spIds.add(sp.id);
    if (!Array.isArray(sp.peaks)) { err(`spectrum ${sp.id}: peaks must be an array`); continue; }
    if (sp.kind === '2d') {
      if (!sp.type) err(`spectrum ${sp.id}: 2D spectra need a type (COSY, HSQC, HMBC, ...)`);
      for (const ax of ['x', 'y']) if (!sp[ax] || !isRange(sp[ax].range) || !sp[ax].nucleus) err(`spectrum ${sp.id}: ${ax} needs {nucleus, range:[hi,lo]}`);
      for (const p of sp.peaks) {
        if (!Number.isFinite(p.x) || !Number.isFinite(p.y)) err(`spectrum ${sp.id}: peak ${p.id} needs numeric x and y`);
        else for (const ax of ['x', 'y']) if (isRange(sp[ax]?.range) && !inRange(p[ax], sp[ax].range)) warn(`spectrum ${sp.id}: peak ${p.id} ${ax}=${p[ax]} is outside the ${ax} range [${sp[ax].range.join(', ')}] and will be drawn off the map`);
      }
    } else {
      if (!sp.nucleus) err(`spectrum ${sp.id}: nucleus is required (e.g. "1H")`);
      if (!isRange(sp.range)) err(`spectrum ${sp.id}: range must be [hi, lo] in ppm`);
      for (const p of sp.peaks) {
        if (p.span !== undefined && !isRange(p.span)) err(`spectrum ${sp.id}: peak ${p.id} span must be [hi, lo], the range the source reports`);
        if (!Number.isFinite(pos(p))) err(`spectrum ${sp.id}: peak ${p.id} needs numeric ppm (or span:[hi, lo] for a reported range)`);
        else if (isRange(sp.range) && !inRange(pos(p), sp.range)) warn(`spectrum ${sp.id}: peak ${p.id} ppm=${pos(p)} is outside the range [${sp.range.join(', ')}] and will be drawn off-screen`);
        if (isRange(p.span) && Number.isFinite(p.ppm) && !inRange(p.ppm, p.span)) warn(`spectrum ${sp.id}: peak ${p.id} ppm=${p.ppm} lies outside its own span [${p.span.join(', ')}]`);
        if (p.mult && !/^(sext|sept|quint|br|[sdtqpm]|\s)+$/.test(p.mult)) warn(`peak ${p.id}: multiplicity "${p.mult}" is not understood and is drawn as a singlet`);
      }
    }
    for (const p of sp.peaks) {
      if (!p.id) { err(`spectrum ${sp.id}: every peak needs an id`); continue; }
      if (peakOwner.has(p.id)) err(`duplicate peak id ${p.id} (ids must be unique across all spectra)`);
      peakOwner.set(p.id, sp.id);
    }
  }
  for (const sp of spec.spectra) if (sp.kind === '2d') for (const ax of ['x', 'y'])
    if (sp[ax]?.ref && !spIds.has(sp[ax].ref)) err(`spectrum ${sp.id}: ${ax}.ref "${sp[ax].ref}" is not a spectrum id`);

  spec.steps.forEach((s, n) => {
    const at = `step ${n + 1}`;
    if (!isText(s.title)) err(`${at}: title is required`);
    if (!isText(s.text) && !isText(s.ask)) err(`${at}: needs text (the observation) or ask`);
    if (s.spectrum && !spIds.has(s.spectrum)) err(`${at}: unknown spectrum "${s.spectrum}"`);
    for (const id of s.peaks || []) {
      if (!peakOwner.has(id)) err(`${at}: unknown peak "${id}"`);
      else if (s.spectrum && peakOwner.get(id) !== s.spectrum) warn(`${at}: peak "${id}" belongs to ${peakOwner.get(id)}, not to the shown spectrum ${s.spectrum}; it is highlighted only in the table`);
    }
    for (const id of [...(s.atoms || []), ...(s.reveal?.atoms || [])]) if (!atomIds.has(id)) err(`${at}: unknown atom "${id}"`);
    for (const id of s.reveal?.bonds || []) if (!bondIds.has(id)) err(`${at}: unknown bond id "${id}"`);
    for (const a of s.arrows || []) {
      if (!atomIds.has(a.from) || !atomIds.has(a.to)) err(`${at}: arrow ${a.from}→${a.to} refers to an unknown atom`);
      if (a.kind && !['cosy', 'hsqc', 'hmbc', 'noe'].includes(a.kind)) warn(`${at}: arrow kind "${a.kind}" is not one of cosy, hsqc, hmbc, noe and will not be coloured`);
    }
    for (const [id, label] of Object.entries(s.assign || {})) {
      if (!peakOwner.has(id)) err(`${at}: assign refers to unknown peak "${id}"`);
      const nonEmpty = typeof label === 'string' ? label.trim() !== '' : isText(label);
      if (!nonEmpty) err(`${at}: assign["${id}"] must be a non-empty label (string or {zh,en})`);
    }
    if (s.zoom) {
      const sp = spec.spectra.find(x => x.id === s.spectrum);
      if (sp?.kind === '2d' ? !(isRange(s.zoom.x) || isRange(s.zoom.y)) : !isRange(s.zoom)) err(`${at}: zoom must be [hi,lo] for 1D or {x:[hi,lo],y:[hi,lo]} for 2D`);
    }
    if (!s.so && !s.ask && n > 0) warn(`${at}: no "so" conclusion; every step should end in one inference`);
    for (const k of ['title', 'text', 'so']) if (s[k] && typeof s[k] === 'object' && !(s[k].zh && s[k].en)) warn(`${at}: ${k} is missing zh or en`);
  });
  if (spec.molecule && spec.steps.some(s => s.reveal)) {
    const shown = new Set(spec.steps.flatMap(s => s.reveal?.atoms || []));
    const missing = [...atomIds].filter(a => !shown.has(a));
    if (missing.length) warn(`atoms never revealed: ${missing.join(', ')}`);
    const bshown = new Set(spec.steps.flatMap(s => s.reveal?.bonds || []));
    const bmissing = [...bondIds].filter(b => !bshown.has(b));
    if (bmissing.length) warn(`bonds with an id that are never revealed: ${bmissing.join(', ')}`);
  }
  const assigned = new Set(spec.steps.flatMap(s => Object.keys(s.assign || {})));
  const unassigned = spec.spectra.filter(sp => sp.kind !== '2d').flatMap(sp => sp.peaks.map(p => p.id)).filter(id => !assigned.has(id));
  if (unassigned.length) warn(`1D peaks never assigned: ${unassigned.join(', ')} (assign every peak, or say why it is solvent/impurity)`);
  if (!Array.isArray(spec.sources) || !spec.sources.length) {
    const m = 'no sources: every shift, J value and correlation must be traceable to measured data (the user\'s own spectra or peak list, or a cited source). Add sources:[{label,url?,covers}] and mark anything the source does not give with est / Jest / expected';
    if (spec.unverified === true) warn(m + '. Built as UNVERIFIED: the page carries a red notice'); else err(m + '. Never fill in numbers from memory. Only if the user explicitly accepts unverified data, set unverified:true (the page then carries a red notice)');
  }
  else for (const q of spec.sources) {
    if (!q.label && !q.url) err('each source needs a label or url');
    else if (!isText(q.covers)) err(`source ${JSON.stringify(q.label || q.url)} has no "covers": say exactly which values it provides (quote the numbers), so every value on the page can be traced to it`);
  }
  if (Array.isArray(spec.sources) && spec.sources.length) {
    const sids = new Set();
    for (const q of spec.sources) if (q.id !== undefined) { if (sids.has(q.id)) err(`duplicate source id ${q.id}`); sids.add(q.id); }
    for (const sp of spec.spectra) for (const o of [sp, ...sp.peaks]) for (const id of [].concat(o.src ?? []))
      if (!sids.has(id)) err(`${o === sp ? 'spectrum ' + sp.id : 'peak ' + o.id}: src "${id}" is not the id of any source`);
    if (!errors.length) for (const x of audit(spec).issues) (x.level === 'error' ? err : warn)(x.msg);
  }
  const finals = spec.steps.filter(s => s.final).length;
  if (finals > 1) warn(`${finals} steps are marked final:true; only one step should be the final answer`);
  if (!spec.steps.at(-1).final) warn('last step is not marked final:true (the verification step that shows the answer)');
  if (spec.answer && !finals) warn('an answer is set but no step is marked final:true, so the answer is never shown');
  if (!errors.length) for (const x of chemistry(spec)) warn(x.msg);
  if (spec.steps.length < 6) warn('fewer than 6 steps: one click should carry one idea, so most problems need 8 to 16');
  return { errors, warnings };
}

export function build(spec, { format = 'artifact' } = {}) {
  const { errors, warnings } = validate(spec);
  if (errors.length) throw Object.assign(new Error('Invalid walkthrough spec:\n- ' + errors.join('\n- ')), { errors, warnings });
  // Hand the player a per-peak ledger so every number on the page can carry its source mark.
  const { rows, summary } = audit(spec), ledger = {};
  for (const r of rows) if (r.peak) { const e = ledger[r.peak] ??= { d: null, j: [] }; if (r.what.startsWith('J ')) e.j.push(r.src.map(k => k + 1)); else e.d = r.src.map(k => k + 1); }
  const spectra = spec.spectra.map(sp => sp.kind === '2d' ? sp : { ...sp, peaks: sp.peaks.map(p => Number.isFinite(p.ppm) ? p : { ...p, ppm: +pos(p).toFixed(4) }) });
  spec = { ...spec, spectra, _prov: { ledger, summary } };
  const t = spec.shortTitle || (typeof spec.title === 'string' ? spec.title : spec.title.en || spec.title.zh);
  const esc = s => String(s).replace(/[&<>]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;' }[c]));
  let html = readFileSync(join(here, 'player.html'), 'utf8')
    .replace('__TITLE__', () => esc(t))
    .replace('/*__SPEC__*/null', () => JSON.stringify(spec).replace(/</g, '\\u003c'));
  if (format === 'standalone')
    html = '<!doctype html>\n<html lang="zh">\n<meta name="viewport" content="width=device-width,initial-scale=1">\n<style>body{margin:0}</style>\n' + html;
  return { html, warnings, provenance: summary, handover: handover(spec, summary) };
}

// One honest sentence for the person receiving the page: where the numbers came from, and what is not measured.
export function handover(spec, m = audit(spec).summary) {
  const n = (spec.sources || []).length;
  if (!n) return { zh: '注意：这份讲解没有数据来源，页面上的数值都未经核对。', en: 'Note: this walkthrough has no data source; none of its values are verified.' };
  const names = spec.sources.map(q => q.label || q.url).slice(0, 2).join('；') + (n > 2 ? ' 等' : '');
  const zh = `数据来自 ${n} 个来源（${names}）。页面上 ${m.measured} 项数值能在来源里找到原数` + (m.estimate ? `，${m.estimate} 项是文献典型值（标 ≈）` : '') + (m.expected ? `，${m.expected} 个 2D 峰是按结构预期（标 *）` : '') + (m.unmatched ? `，另有 ${m.unmatched} 项找不到出处` : '') + '。';
  const en = `Data from ${n} source${n > 1 ? 's' : ''} (${spec.sources.map(q => q.label || q.url).slice(0, 2).join('; ')}${n > 2 ? ' and others' : ''}). ${m.measured} values on the page are found in the sources` + (m.estimate ? `; ${m.estimate} are typical literature values (marked ≈)` : '') + (m.expected ? `; ${m.expected} 2D peaks are expected from the structure (marked *)` : '') + (m.unmatched ? `; ${m.unmatched} could not be traced` : '') + '.';
  return { zh, en };
}

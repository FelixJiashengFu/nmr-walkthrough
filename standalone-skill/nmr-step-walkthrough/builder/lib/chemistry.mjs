// ---------- chemistry consistency ----------
// Real numbers can still be stitched into a wrong picture. These checks compare the parts with each other:
// the drawn structure against the formula, each atom's valence, the 2D cross peaks against the 1D peaks.
const VAL = {
  C: [4],
  N: [3],
  O: [2],
  S: [2, 4, 6],
  P: [3, 5],
  F: [1],
  Cl: [1],
  Br: [1],
  I: [1],
  B: [3],
  Si: [4],
  H: [1],
};
const clean = s =>
  String(s ?? '')
    .replace(/_\{(\d+)\}/g, '$1')
    .replace(/[₀-₉]/g, c => '₀₁₂₃₄₅₆₇₈₉'.indexOf(c));
export function parseFormula(f) {
  const t = clean(f).replace(/\s/g, '');
  if (!t || !/^([A-Z][a-z]?\d*)+$/.test(t)) return null;
  const out = {};
  for (const [, el, n] of t.matchAll(/([A-Z][a-z]?)(\d*)/g)) out[el] = (out[el] || 0) + (n ? +n : 1);
  return out;
}
export function chemistry(spec) {
  const issues = [],
    warn = msg => issues.push({ level: 'warn', msg });
  const mol = spec.molecule,
    formula = parseFormula(spec.formula);
  if (mol && Array.isArray(mol.atoms) && mol.atoms.length) {
    const order = new Map(mol.atoms.map(a => [a.id, 0]));
    for (const b of mol.bonds || [])
      for (const id of [b.a, b.b]) if (order.has(id)) order.set(id, order.get(id) + (b.order || 1));
    const count = {};
    let readable = true;
    const add = (el, n) => {
      count[el] = (count[el] || 0) + n;
    };
    for (const a of mol.atoms) {
      const label = clean(a.label);
      if (!label) {
        // a bare vertex: carbon (or a.el) with implicit H
        const el = a.el || 'C',
          v = VAL[el]?.[0];
        if (!v) {
          readable = false;
          continue;
        }
        const h = v - order.get(a.id);
        if (h < 0)
          warn(`atom ${a.id} (${el}) has bonds of total order ${order.get(a.id)}, more than its valence ${v}`);
        add(el, 1);
        add('H', Math.max(0, h));
        continue;
      }
      const parts = [...label.matchAll(/([A-Z][a-z]?)(\d*)/g)];
      if (
        !parts.length ||
        parts.map(m => m[0]).join('') !== label.replace(/[^A-Za-z0-9]/g, '') ||
        parts.some(m => !VAL[m[1]])
      ) {
        readable = false;
        continue;
      }
      for (const [, el, n] of parts) add(el, n ? +n : 1);
      // Valence of single-centre labels such as CH3, CH, NH, OH, O, C: H count + bond orders must fit.
      const heavy = parts.filter(m => m[1] !== 'H');
      if (heavy.length === 1 && (heavy[0][2] || '1') === '1') {
        const el = heavy[0][1],
          h = parts.filter(m => m[1] === 'H').reduce((s, m) => s + (m[2] ? +m[2] : 1), 0),
          got = h + order.get(a.id);
        if (!VAL[el].includes(got))
          warn(
            `atom ${a.id} (${label}): ${h} H + bonds of order ${order.get(a.id)} = ${got}, but ${el} takes ${VAL[el].join(' or ')}. Check the bond orders`
          );
      }
    }
    if (formula && readable) {
      const els = [...new Set([...Object.keys(formula), ...Object.keys(count)])].sort();
      const show = c =>
        els
          .filter(e => c[e])
          .map(e => e + (c[e] > 1 ? c[e] : ''))
          .join('');
      if (els.some(e => (formula[e] || 0) !== (count[e] || 0)))
        warn(
          `the drawn structure is ${show(count)} but the formula is ${show(formula)}: the answer and the formula disagree`
        );
    }
  }
  if (formula) {
    for (const sp of spec.spectra || [])
      if (sp.kind !== '2d' && sp.nucleus === '1H') {
        const sum = sp.peaks.reduce((s, p) => s + (Number(p.nH) || 0), 0);
        if (sum > (formula.H || 0))
          warn(`spectrum ${sp.id}: integrals add up to ${sum} H but the formula has ${formula.H || 0}`);
      }
    for (const sp of spec.spectra || [])
      if (sp.kind !== '2d' && sp.nucleus === '13C') {
        const solvent = /CDCl|DMSO|CD3OD|C6D6|acetone|solvent|溶剂/i,
          assigned = Object.assign(Object.create(null), ...(spec.steps || []).map(s => s.assign || {}));
        const label = id => {
          const v = assigned[id];
          return typeof v === 'string' ? v : [v?.zh, v?.en].join(' ');
        };
        const n = sp.peaks.filter(p => !solvent.test(label(p.id))).length;
        if (n > (formula.C || 0))
          warn(`spectrum ${sp.id}: ${n} carbon signals but the formula has only ${formula.C || 0} C`);
      }
  }
  // Every cross peak should sit on a peak of each 1D spectrum it projects onto.
  const oneD = nuc =>
    (spec.spectra || []).filter(s => s.kind !== '2d' && s.nucleus === nuc).flatMap(s => s.peaks);
  for (const sp of spec.spectra || [])
    if (sp.kind === '2d')
      for (const ax of ['x', 'y']) {
        const { nucleus: nuc, ref } = sp[ax];
        const list = ref ? spec.spectra.find(s => s.id === ref)?.peaks : oneD(nuc);
        if (!list?.length) continue;
        const tol = nuc === '1H' ? 0.03 : 0.6;
        for (const p of sp.peaks || []) {
          const v = p[ax];
          if (!Number.isFinite(v)) continue;
          const hit = list.some(q =>
            Array.isArray(q.span)
              ? v <= Math.max(...q.span) + tol && v >= Math.min(...q.span) - tol
              : Number.isFinite(q.ppm) && Math.abs(q.ppm - v) <= tol + 1e-9
          );
          if (!hit)
            warn(
              `spectrum ${sp.id}: cross peak ${p.id} at ${nuc} ${v} lines up with no ${nuc} peak (±${tol} ppm). Check the projection, solvent and acquisition conditions`
            );
        }
      }
  return issues;
}

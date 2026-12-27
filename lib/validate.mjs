import { audit } from './provenance.mjs';
import { chemistry } from './chemistry.mjs';

const object = v => v !== null && typeof v === 'object' && !Array.isArray(v);
const string = v => typeof v === 'string' && v.trim().length > 0;
const bilingual = v =>
  object(v) &&
  (string(v.zh) || string(v.en)) &&
  [v.zh, v.en].every(t => t === undefined || typeof t === 'string');
const pair = v => Array.isArray(v) && v.length === 2 && v.every(Number.isFinite);
const range = v => pair(v) && v[0] !== v[1] && Number.isFinite(v[0] - v[1]);
const within = (x, r) => x >= Math.min(...r) && x <= Math.max(...r);
const positive = v => Number.isFinite(v) && v > 0;
const id = v => string(v) && v.trim() === v && !v.startsWith('#') && !Object.hasOwn(Object.prototype, v);
const allowedUrl = value => {
  if (!string(value) || !/^https?:\/\//i.test(value)) return false;
  try {
    return !!new URL(value).hostname;
  } catch {
    return false;
  }
};
const allowedDataImage = value =>
  string(value) && /^data:image\/(?:png|jpeg|jpg|webp|svg\+xml);base64,[A-Za-z0-9+/=]+$/i.test(value);

function containsShadowedToString(value) {
  const queue = [value],
    seen = new WeakSet();
  while (queue.length) {
    const next = queue.pop();
    if (!next || typeof next !== 'object' || seen.has(next)) continue;
    seen.add(next);
    if (Object.hasOwn(next, 'toString')) return true;
    for (const child of Object.values(next)) if (child && typeof child === 'object') queue.push(child);
  }
  return false;
}

export function validate(spec, { strict = false } = {}) {
  const errors = [],
    warnings = [],
    diagnostics = [];
  const err = (m, extra = {}) => {
    errors.push(m);
    diagnostics.push({ severity: 'error', code: extra.code || 'SCHEMA_ERROR', pointer: extra.pointer || '/', message: m, ...(extra.hint ? { hint: extra.hint } : {}), ...(extra.details ? { details: extra.details } : {}) });
  };
  const warn = (m, extra = {}) => {
    warnings.push(m);
    diagnostics.push({ severity: strict ? 'error' : 'warn', code: extra.code || 'SCHEMA_WARN', pointer: extra.pointer || '/', message: m, ...(extra.hint ? { hint: extra.hint } : {}), ...(extra.details ? { details: extra.details } : {}) });
  };
  const finish = extra =>
    strict && warnings.length
      ? { errors: [...errors, ...warnings.map(w => 'strict: ' + w)], warnings, diagnostics, ...extra }
      : { errors, warnings, diagnostics, ...extra };

  function list(v, path, test = object, required = false) {
    if (!required && v === undefined) return [];
    if (!Array.isArray(v) || (required && !v.length)) {
      err(`${path} must be a ${required ? 'non-empty ' : ''}array`, { pointer: '/' + path.replace(/\./g, '/') });
      return [];
    }
    return v.filter((item, i) => {
      if (test(item)) return true;
      err(`${path}[${i}] is invalid`, { pointer: '/' + path.replace(/\./g, '/') + '/' + i });
      return false;
    });
  }
  function text(v, path, required = false) {
    if (v === undefined && !required) return;
    if (string(v)) return;
    if (!bilingual(v)) err(`${path} must be non-empty text (string or {zh,en})`, { pointer: '/' + path.replace(/\./g, '/') });
    else if (!string(v.zh) || !string(v.en))
      warn(`${path} is missing zh or en`, { code: 'MISSING_TRANSLATION', pointer: '/' + path.replace(/\./g, '/') });
  }
  function flags(item, path, keys) {
    for (const k of keys)
      if (item[k] !== undefined && typeof item[k] !== 'boolean')
        err(`${path}.${k} must be a boolean`, { pointer: '/' + path.replace(/\./g, '/') + '/' + k });
  }
  function unique(ids, value, what) {
    if (!id(value)) err(`${what} needs a non-empty, non-reserved string id`, { code: 'INVALID_ID' });
    else if (ids.has(value)) err(`duplicate ${what} id ${value}`, { code: 'DUPLICATE_ID' });
    else ids.add(value);
  }
  if (!object(spec)) return { errors: ['spec must be an object'], warnings, diagnostics };
  if (containsShadowedToString(spec)) return { errors: ['toString is a reserved field name'], warnings, diagnostics };
  text(spec.title, 'title', true);
  for (const k of ['prompt', 'note', 'answer', 'shortTitle']) text(spec[k], k);
  if (spec.formula !== undefined && !string(spec.formula)) err('formula must be a string', { pointer: '/formula' });
  flags(spec, 'spec', ['unverified']);
  if (spec.lang !== undefined && !['both', 'zh', 'en'].includes(spec.lang))
    err('lang must be "both", "zh" or "en"', { pointer: '/lang' });
  const spectra = list(spec.spectra, 'spectra', object, true);
  const steps = list(spec.steps, 'steps', object, true);
  const sources = list(spec.sources, 'sources');
  const sourceIds = new Set(),
    atomIds = new Set(),
    bondIds = new Set(),
    spIds = new Set(),
    peakIds = new Set();
  const atoms = new Map(),
    spectraById = new Map(),
    owner = new Map();
  if (!sources.length) {
    const msg = 'no sources: supply a measured peak list or a reference with covers quoting the data';
    if (spec.unverified === true) warn(msg + '. Built as UNVERIFIED', { code: 'NO_SOURCES_UNVERIFIED', pointer: '/sources' });
    else err(msg + '. Use unverified:true only with explicit consent', { code: 'NO_SOURCES', pointer: '/sources' });
  } else if (spec.unverified)
    warn('unverified:true is set. The page will still be marked unverified', { code: 'UNVERIFIED_FLAG', pointer: '/unverified' });

  for (const [i, q] of sources.entries()) {
    const at = `sources[${i}]`;
    if (q.id !== undefined) unique(sourceIds, q.id, 'source');
    if (q.url !== undefined && !allowedUrl(q.url)) err(`${at}.url must be an absolute http(s) URL`, { pointer: `/sources/${i}/url` });
    if (q.digest !== undefined && !string(q.digest)) err(`${at}.digest must be a non-empty string`, { pointer: `/sources/${i}/digest` });
    text(q.label, at + '.label', !q.url);
    if (q.covers === undefined) err(`${at} has no "covers". Quote the values it supplies`, { code: 'MISSING_COVERS', pointer: `/sources/${i}/covers` });
    else text(q.covers, at + '.covers');
    if (q.correlations !== undefined) {
      if (!object(q.correlations)) err(at + '.correlations must map experiment names to [x,y] pairs', { pointer: `/sources/${i}/correlations` });
      else
        for (const [type, pairs] of Object.entries(q.correlations)) {
          if (!/^[A-Z0-9][A-Z0-9,-]*$/.test(type)) err(`${at}.correlations needs uppercase experiment names`, { pointer: `/sources/${i}/correlations/${type}` });
          list(pairs, `${at}.correlations.${type}`, pair, true);
        }
    }
  }
  function sourceRefs(src, at) {
    if (src === undefined) return;
    for (const key of list([].concat(src), at + '.src', id, true))
      if (!sourceIds.has(key)) err(`${at}: src "${key}" is not the id of any source`, { code: 'UNKNOWN_SOURCE' });
  }
  if (spec.molecule === undefined || spec.molecule === null)
    warn('no molecule: the structure panel will be hidden', { code: 'NO_MOLECULE', pointer: '/molecule' });
  else if (!object(spec.molecule)) err('molecule must be an object', { pointer: '/molecule' });
  else {
    for (const a of list(spec.molecule.atoms, 'molecule.atoms', object, true)) {
      unique(atomIds, a.id, 'atom');
      atoms.set(a.id, a);
      if (![a.x, a.y].every(Number.isFinite)) err(`atom ${a.id} needs numeric x, y`, { pointer: '/molecule/atoms' });
      if (a.numAt !== undefined && !pair(a.numAt)) err(`atom ${a.id} needs numAt: [dx, dy]`, { pointer: '/molecule/atoms' });
      if (a.label !== undefined && typeof a.label !== 'string') err(`atom ${a.id} label must be a string`, { pointer: '/molecule/atoms' });
      if (a.el !== undefined && !string(a.el)) err(`atom ${a.id} el must be a string`, { pointer: '/molecule/atoms' });
    }
    const edges = new Set();
    for (const b of list(spec.molecule.bonds, 'molecule.bonds')) {
      if (b.id !== undefined) unique(bondIds, b.id, 'bond');
      if (b.order !== undefined && ![1, 2, 3].includes(b.order))
        err(`bond ${b.a}-${b.b}: order must be 1, 2 or 3`, { pointer: '/molecule/bonds' });
      if (b.stereo !== undefined && !['up', 'down', 'either', 'aromatic'].includes(b.stereo))
        err(`bond ${b.a}-${b.b}: stereo must be up, down, either or aromatic`, { pointer: '/molecule/bonds' });
      const a = atoms.get(b.a),
        c = atoms.get(b.b);
      if (!a || !c) {
        err(`bond ${b.a}-${b.b} refers to an unknown atom`, { pointer: '/molecule/bonds' });
        continue;
      }
      if (a.x === c.x && a.y === c.y) err(`bond ${b.a}-${b.b} has coincident endpoints`, { pointer: '/molecule/bonds' });
      const key = JSON.stringify([b.a, b.b].sort());
      if (edges.has(key)) err(`duplicate bond ${b.a}-${b.b}. Set order on a single bond`, { pointer: '/molecule/bonds' });
      edges.add(key);
    }
  }

  for (const sp of spectra) {
    unique(spIds, sp.id, 'spectrum');
    spectraById.set(sp.id, sp);
    const at = `spectrum ${sp.id}`,
      map = sp.kind === '2d',
      ir = sp.kind === 'ir',
      ms = sp.kind === 'ms';
    if (sp.kind !== undefined && !['1d', '2d', 'ir', 'ms'].includes(sp.kind))
      err(at + ': kind must be 1d, 2d, ir or ms', { pointer: '/spectra' });
    if (sp.name !== undefined) text(sp.name, at + '.name');
    sourceRefs(sp.src, at);
    if (sp.mhz !== undefined && !positive(sp.mhz)) err(at + ': mhz must be positive', { pointer: '/spectra' });
    if (sp.overlayImage !== undefined) {
      if (!object(sp.overlayImage) || !allowedDataImage(sp.overlayImage.src))
        err(at + ': overlayImage needs a base64 data:image/* src', { pointer: '/spectra' });
    }
    if (sp.spinSystem !== undefined) {
      if (!object(sp.spinSystem) || !Array.isArray(sp.spinSystem.spins) || sp.spinSystem.spins.length < 2 || sp.spinSystem.spins.length > 6)
        err(at + ': spinSystem needs 2 to 6 spins', { pointer: '/spectra' });
    }
    if (sp.reference !== undefined && !string(sp.reference))
      err(at + ': reference must be a non-empty string', { pointer: '/spectra' });
    if (sp.solvent !== undefined && !string(sp.solvent))
      err(at + ': solvent must be a non-empty string', { pointer: '/spectra' });
    if (sp.doubleQuantum !== undefined && typeof sp.doubleQuantum !== 'boolean')
      err(at + ': doubleQuantum must be a boolean', { pointer: '/spectra' });
    if (sp.fid !== undefined) {
      if (!object(sp.fid)) {
        err(at + ': fid must be an object', { pointer: '/spectra' });
      } else {
        sourceRefs(sp.fid.src, at + '.fid');
        flags(sp.fid, at + '.fid', ['simulated']);
        if (!Array.isArray(sp.fid.re) || !Array.isArray(sp.fid.im) || !sp.fid.re.length || sp.fid.re.length !== sp.fid.im.length)
          err(at + ': fid requires equal-length non-empty numeric re and im arrays', { pointer: '/spectra' });
        if (sp.fid.swHz !== undefined && !positive(sp.fid.swHz))
          err(at + ': fid.swHz must be positive', { pointer: '/spectra' });
        if (sp.fid.src === undefined && sp.src === undefined && sp.fid.simulated !== true) {
          err(
            at + ': fid without a cited src must explicitly set simulated: true',
            { code: 'FID_UNSOURCED', pointer: '/spectra' }
          );
        }
      }
    }
    if (sp.deconvolution !== undefined) {
      if (!object(sp.deconvolution) || !Array.isArray(sp.deconvolution.components))
        err(at + ': deconvolution must be an object with a components array', { pointer: '/spectra' });
      else if (sp.deconvolution.derived !== true)
        warn(at + ': deconvolution should set derived: true to distinguish fitted components from measured data', {
          code: 'DECONVOLUTION_UNTAGGED',
          pointer: '/spectra',
        });
    }
    if (sp.dosy !== undefined && !object(sp.dosy))
      err(at + ': dosy must be an object', { pointer: '/spectra' });
    if (sp.exchange !== undefined) {
      if (!object(sp.exchange) || !Array.isArray(sp.exchange.sites) || sp.exchange.sites.length < 2)
        err(at + ': exchange requires a sites array with at least 2 entries', { pointer: '/spectra' });
      else if (sp.exchange.simulated !== true)
        warn(at + ': exchange lineshape should set simulated: true', { code: 'EXCHANGE_UNTAGGED', pointer: '/spectra' });
    }
    if (map) {
      if (!string(sp.type) || !/^[A-Za-z0-9][A-Za-z0-9,-]*$/.test(sp.type))
        err(at + ': expected an experiment name such as COSY or HSQC', { pointer: '/spectra' });
      flags(sp, at, ['symmetric']);
      for (const axis of ['x', 'y'])
        if (!string(sp[axis]?.nucleus) || !range(sp[axis]?.range))
          err(`${at}: ${axis} needs {nucleus, range:[hi,lo]}`, { pointer: '/spectra' });
    } else if (ir || ms) {
      if (!range(sp.range)) err(at + `: range must be [hi, lo]`, { pointer: '/spectra' });
    } else {
      if (!string(sp.nucleus)) err(at + ': nucleus is required', { pointer: '/spectra' });
      if (!range(sp.range)) err(at + ': range must be [hi, lo] in ppm', { pointer: '/spectra' });
    }
    if (!Array.isArray(sp.peaks)) {
      err(at + ': peaks must be an array', { pointer: '/spectra' });
      continue;
    }
    for (const p of list(sp.peaks, at + '.peaks')) {
      unique(peakIds, p.id, 'peak');
      owner.set(p.id, sp.id);
      const path = `${at}: peak ${p.id}`;
      sourceRefs(p.src, path);
      if (
        sp.src !== undefined &&
        p.src !== undefined &&
        [].concat(p.src).some(key => ![].concat(sp.src).includes(key))
      )
        err(path + ': src must be within the spectrum sources');
      if (ir || ms) {
        flags(p, path, ['est']);
        const field = ir ? 'wn' : 'mz';
        if (!Number.isFinite(p[field])) err(`${path} needs numeric ${field}`);
        else if (range(sp.range) && !within(p[field], sp.range)) warn(`${path} ${field}=${p[field]} is outside the range`);
        continue;
      }
      if (map) {
        flags(p, path, ['expected', 'weak']);
        if (p.phase !== undefined && ![1, -1].includes(p.phase)) err(path + ': phase must be 1 or -1');
        if (p.mirror !== undefined) err(path + ': omit mirror, the player draws symmetric peaks');
        if (p.label !== undefined) text(p.label, path + '.label');
        for (const ax of ['x', 'y']) {
          if (!Number.isFinite(p[ax])) err(`${path} needs numeric ${ax}`);
          else if (range(sp[ax]?.range) && !within(p[ax], sp[ax].range))
            warn(`${path} ${ax}=${p[ax]} is outside the range`);
        }
        continue;
      }
      flags(p, path, ['est', 'Jest']);
      if (p.phase !== undefined && ![1, -1].includes(p.phase)) err(path + ': phase must be 1 or -1');
      if (p.span !== undefined && !range(p.span)) err(path + ': span must contain two distinct numbers');
      if ((!p.span || p.ppm !== undefined) && !Number.isFinite(p.ppm))
        err(path + ': needs numeric ppm or span:[hi,lo]');
      if (range(p.span) && Number.isFinite(p.ppm) && !within(p.ppm, p.span))
        err(path + ': ppm lies outside its own span');
      const values = range(p.span) ? p.span : [p.ppm];
      if (p.note !== undefined && typeof p.note !== 'string') err(path + ': note must be a string');
      if (p.type !== undefined && typeof p.type !== 'string') err(path + ': type must be a string');
      if (range(sp.range) && values.some(v => Number.isFinite(v) && !within(v, sp.range)))
        warn(path + ' is outside the range, check both edges');
      for (const key of ['lw', 'intensity', 'nH'])
        if (p[key] !== undefined && !positive(p[key])) err(`${path}: ${key} must be positive`);
      if (p.J !== undefined) list([].concat(p.J), path + '.J', positive, true);
      if (p.Jest && p.J === undefined) err(path + ': Jest requires J');
      if (p.atoms !== undefined) {
        for (const aid of list(p.atoms, path + '.atoms', id)) {
          if (atomIds.size && !atomIds.has(aid)) err(`${path}: atoms refers to unknown atom "${aid}"`);
        }
      }
      if (p.couplings !== undefined) {
        for (const c of list(p.couplings, path + '.couplings', object)) {
          if (!id(c.to)) err(`${path}: coupling requires a valid target peak id "to"`);
          if (!positive(c.J)) err(`${path}: coupling J must be positive`);
        }
      }
      if (p.J_labels !== undefined) list(p.J_labels, path + '.J_labels', string);
      if (p.mult !== undefined && !string(p.mult)) err(path + ': mult must be a string');
      else if (p.mult) {
        const tokens = p.mult.match(/sext|sept|quint|br|[sdtqpm]/g) || [];
        const sizes = { d: 2, t: 3, q: 4, p: 5, quint: 5, sext: 6, sept: 7 };
        const groups = tokens.filter(t => sizes[t]);
        const count = groups.length;
        if (tokens.join('') !== p.mult.replace(/\s/g, ''))
          warn(path + ': unknown multiplicity, drawn without splitting');
        if (count > 5 || groups.reduce((n, t) => n * sizes[t], 1) > 256)
          err(path + ': too many splitting groups');
        if (count && (!sp.mhz || count !== [].concat(p.J ?? []).length))
          warn(path + ': incomplete J list or missing mhz, drawn without splitting');
      }
    }
  }
  // Optional v3 top-level fields: candidates, noe_restraints, exchange.
  if (spec.candidates !== undefined) {
    for (const [ci, c] of list(spec.candidates, 'candidates', object).entries()) {
      if (c.name !== undefined) text(c.name, `candidates[${ci}].name`);
      if (c.molecule !== undefined && (!object(c.molecule) || !Array.isArray(c.molecule.atoms)))
        err(`candidates[${ci}].molecule must be an object with atoms`, { pointer: `/candidates/${ci}/molecule` });
      if ((c.predicted1H !== undefined || c.predicted13C !== undefined) && c.provenance?.predicted !== true)
        warn(`candidates[${ci}] includes predicted shifts without provenance.predicted: true`, {
          code: 'CANDIDATE_PREDICTION_UNTAGGED',
          pointer: `/candidates/${ci}/provenance`,
        });
    }
  }
  if (spec.noe_restraints !== undefined) {
    for (const [ni, r] of list(spec.noe_restraints, 'noe_restraints', object).entries()) {
      if (!string(r.from) || !string(r.to))
        err(`noe_restraints[${ni}] requires non-empty "from" and "to" labels/atom ids`, { pointer: `/noe_restraints/${ni}` });
      if (r.phase !== undefined && ![1, -1].includes(r.phase))
        err(`noe_restraints[${ni}].phase must be 1 or -1`, { pointer: `/noe_restraints/${ni}/phase` });
      if (r.bounds !== undefined && !pair(r.bounds))
        err(`noe_restraints[${ni}].bounds must be a numeric [lo, hi] pair`, { pointer: `/noe_restraints/${ni}/bounds` });
      sourceRefs(r.src, `noe_restraints[${ni}]`);
    }
  }
  if (spec.exchange !== undefined) {
    if (!object(spec.exchange) || !Array.isArray(spec.exchange.sites) || spec.exchange.sites.length < 2)
      err('exchange requires a sites array with at least 2 entries', { pointer: '/exchange' });
    else if (spec.exchange.simulated !== true)
      warn('exchange lineshape should set simulated: true', { code: 'EXCHANGE_UNTAGGED', pointer: '/exchange' });
  }

  for (const sp of spectra.filter(s => s.kind === '2d')) {
    for (const ax of ['x', 'y']) {
      const ref = sp[ax]?.ref;
      if (ref === undefined) continue;
      const projected = spectraById.get(ref);
      if (!projected || (projected.kind && projected.kind !== '1d') || projected.nucleus !== sp[ax].nucleus)
        err(`spectrum ${sp.id}: ${ax}.ref must point to a 1D spectrum of ${sp[ax].nucleus}`);
    }
  }

  const assigned = new Set(),
    shown = new Set(),
    bonds = new Set();
  const usesReveal = steps.some(s => s.reveal);
  for (const [i, step] of steps.entries()) {
    const at = `step ${i + 1}`;
    text(step.title, at + ' title', true);
    if (!step.text && !step.ask) err(at + ': needs text (the observation) or ask', { pointer: `/steps/${i}` });
    for (const k of ['text', 'ask', 'rule', 'so', 'check']) text(step[k], at + ' ' + k);
    flags(step, at, ['final']);
    if (step.board !== undefined) list([].concat(step.board), at + '.board', string, true);
    const sp = spectraById.get(step.spectrum);
    if (step.spectrum !== undefined && !sp) err(`${at}: unknown spectrum "${step.spectrum}"`, { pointer: `/steps/${i}/spectrum` });
    const z = step.zoom;
    if (z !== undefined) {
      const valid2D =
        object(z) &&
        (z.x !== undefined || z.y !== undefined) &&
        [z.x, z.y].every(v => v === undefined || range(v));
      if (!sp || !(sp.kind === '2d' ? valid2D : range(z)))
        err(at + ': zoom must match the selected spectrum and have valid ranges', { pointer: `/steps/${i}/zoom` });
    }
    for (const key of list(step.peaks, at + '.peaks', id)) {
      if (!owner.has(key)) err(`${at}: unknown peak "${key}"`, { pointer: `/steps/${i}/peaks` });
      else if (sp && owner.get(key) !== step.spectrum)
        warn(`${at}: peak "${key}" belongs to ${owner.get(key)}, only highlighted in the table`);
    }
    if (step.reveal !== undefined && !object(step.reveal)) err(at + ': reveal must be an object');
    for (const a of list(step.reveal?.atoms, at + '.reveal.atoms', id)) {
      if (!atomIds.has(a)) err(`${at}: unknown atom "${a}"`);
      shown.add(a);
    }
    for (const b of list(step.reveal?.bonds, at + '.reveal.bonds', id)) {
      if (!bondIds.has(b)) err(`${at}: unknown bond id "${b}"`);
      bonds.add(b);
    }
    for (const a of list(step.atoms, at + '.atoms', id)) if (!atomIds.has(a)) err(`${at}: unknown atom "${a}"`);
    for (const a of list(step.arrows, at + '.arrows')) {
      if (!atomIds.has(a.from) || !atomIds.has(a.to))
        err(`${at}: arrow ${a.from}→${a.to} refers to an unknown atom`);
      else if (usesReveal && (!shown.has(a.from) || !shown.has(a.to)))
        warn(`${at}: arrow points to an unrevealed atom`);
      if (a.bend !== undefined && ![1, -1].includes(a.bend)) err(at + ': bend must be 1 or -1');
      if (!['cosy', 'hsqc', 'hmbc', 'noe', 'h2bc', 'adequate', 'inadequate'].includes(a.kind))
        warn(`${at}: unknown arrow kind "${a.kind}" will be omitted`);
    }
    if (step.challenge !== undefined) {
      const ch = step.challenge;
      if (!object(ch) || !['pick-peak', 'pick-atom', 'calc-dbe'].includes(ch.type))
        err(at + ': challenge.type must be pick-peak, pick-atom or calc-dbe', { pointer: `/steps/${i}/challenge` });
      else if (ch.type === 'pick-peak') {
        const targets = list([].concat(ch.target ?? []), at + '.challenge.target', id, true);
        for (const t of targets) if (!owner.has(t)) err(`${at}: challenge target peak "${t}" does not exist`);
      } else if (ch.type === 'pick-atom') {
        const targets = list([].concat(ch.target ?? []), at + '.challenge.target', id, true);
        for (const t of targets) if (!atomIds.has(t)) err(`${at}: challenge target atom "${t}" does not exist`);
      } else if (ch.type === 'calc-dbe' && !Number.isFinite(ch.target)) {
        err(at + ': calc-dbe challenge needs numeric target', { pointer: `/steps/${i}/challenge/target` });
      }
      if (ch.hint !== undefined) text(ch.hint, at + '.challenge.hint');
    }
    if (step.candidates !== undefined) {
      if (!object(step.candidates) || !Number.isInteger(step.candidates.count) || step.candidates.count < 0)
        err(at + ': candidates.count must be a non-negative integer', { pointer: `/steps/${i}/candidates` });
    }
    if (step.karplus !== undefined) {
      if (!object(step.karplus) || !positive(step.karplus.jHz))
        err(at + ': karplus needs positive numeric jHz', { pointer: `/steps/${i}/karplus` });
    }
    if (step.assign !== undefined && !object(step.assign)) err(at + ': assign must be an object');
    else
      for (const [key, label] of Object.entries(step.assign || {})) {
        if (!owner.has(key)) err(`${at}: assign refers to unknown peak "${key}"`);
        if (!string(label) && !bilingual(label)) err(`${at}: assign["${key}"] must be a non-empty label`);
        else text(label, `${at}.assign.${key}`);
        assigned.add(key);
      }
    if (!step.so && i > 0) warn(at + ': no "so" conclusion', { code: 'MISSING_CONCLUSION', pointer: `/steps/${i}/so` });
  }
  if (errors.length) return finish({});

  function missing(ids, seen, label, code) {
    const diff = [...ids].filter(key => !seen.has(key));
    if (diff.length) warn(`${label}: ${diff.join(', ')}`, { code, details: { missing: diff } });
  }
  if (usesReveal) {
    missing(atomIds, shown, 'atoms never revealed', 'ATOMS_UNREVEALED');
    missing(bondIds, bonds, 'bonds with an id that are never revealed', 'BONDS_UNREVEALED');
  }
  missing(
    [...peakIds].filter(key => {
      const k = spectraById.get(owner.get(key)).kind;
      return !k || k === '1d';
    }),
    assigned,
    '1D peaks never assigned',
    'PEAKS_UNASSIGNED'
  );
  const finals = steps.filter(s => s.final).length;
  if (finals > 1) warn(`${finals} steps are marked final:true, only the last step should be final`, { code: 'MULTIPLE_FINALS' });
  if (!steps.at(-1).final) warn('last step is not marked final:true', { code: 'LAST_NOT_FINAL' });
  if (spec.answer && !finals)
    warn('an answer is set but no step is marked final:true, so the answer is never shown', { code: 'ANSWER_HIDDEN' });
  if (steps.length < 6) warn('fewer than 6 steps: most problems need 8 to 16', { code: 'TOO_FEW_STEPS' });

  const provenance = audit(spec);
  if (sources.length)
    for (const x of provenance.issues) (x.level === 'error' ? err : warn)(x.msg, { code: x.code, pointer: x.pointer });
  const chemIssues = chemistry(spec);
  for (const x of chemIssues) warn(x.msg, { code: x.code, pointer: x.pointer, details: x.details });
  return finish({ provenance, chemistry: chemIssues.summary });
}

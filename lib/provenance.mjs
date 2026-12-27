// A text match, an author's attribution and a reported 2D pair are different evidence.
// Work only from the supplied records. No network, paper retrieval or assignment inference.
import { normalize, spectrumHeaders, sha256Digest } from './peaks.mjs';

const flat = v => (typeof v === 'string' ? v : [v?.zh, v?.en].filter(Boolean).join('\n'));
const ids = sources => sources.map(s => s.index);
const refs = src => new Set([].concat(src ?? []));
function selected(sources, src) {
  if (src === undefined) return sources;
  const keys = refs(src);
  return sources.filter(s => keys.has(s.id));
}

function matches(number, target) {
  if (number === target) return true;
  if (Number.isInteger(target) || Math.sign(number) !== Math.sign(target)) return false;
  const digits = (String(target).split('.')[1] || '').length;
  if (!digits || /e/i.test(String(target))) return false;
  const scale = 10 ** digits;
  const mag = Math.abs(number) * scale;
  return Math.round(mag + Number.EPSILON * mag) === Math.round(Math.abs(target) * scale);
}

const DEC = String.raw`\d+(?:\.\d+)?`;
const FIELD = new RegExp(`(${DEC})\\s*MHz(?![a-z])`, 'gi');
const COUPLING = new RegExp(
  String.raw`(?:\b\d?J(?:\([^)]*\)|[A-Z]{1,2})?\s*[:=≈~]?\s*${DEC}(?:\s*(?:,|、|and|和|&|\/)\s*${DEC})*|${DEC}(?:\s*(?:and|和|&)\s*${DEC})*)\s*Hz(?![a-z])`,
  'gi'
);
const SHIFT = /(?<![\d.A-Za-z_])-?\d+(?:\.\d+)?(?!\d|\.\d|[A-Za-z]|\s*(?:H\b|C\b|mM\b|K\b|%|°|个|组|条))/g;

function quantities(covers) {
  const fields = Array.from(covers.matchAll(FIELD), m => Number(m[1]));
  const couplings = [];
  const shifts =
    covers
      .replace(FIELD, ' ')
      .replace(COUPLING, group => {
        const list = group.replace(/^.*?J(?:\([^)]*\)|[A-Z]{1,2})?/i, '');
        couplings.push(...list.match(/\d+(?:\.\d+)?/g).map(Number));
        return ' ';
      })
      .replace(/(?:[CH]-|\^\{|_\{|[×#])\d+\}?/g, ' ')
      .replace(/(\d)\s*-\s*(?=-?\d)/g, '$1 ')
      .replace(/(\d)ppm\b/gi, '$1 ')
      .match(SHIFT)
      ?.map(Number) ?? [];
  return { fields, shifts, couplings };
}

function indexSource(q, index) {
  const covers = normalize(flat(q.covers));
  const label = normalize(flat(q.label));
  const heads = spectrumHeaders(covers);
  const blocks = heads.map(({ nucleus, end }, i) => ({
    nucleus,
    ...quantities(covers.slice(end, heads[i + 1]?.at)),
  }));
  const untyped = quantities(heads.length ? '' : covers);
  const allNumbers = quantities(covers).shifts;
  const labelFields = Array.from(label.matchAll(FIELD), m => Number(m[1]));
  function forNucleus(nucleus, kind) {
    const values = blocks.filter(b => b.nucleus === nucleus).flatMap(b => b[kind]);
    if (kind === 'fields' && !values.length) return untyped.fields.concat(labelFields);
    return values.concat(untyped[kind]);
  }
  return {
    id: q.id,
    index,
    text: label + '\n' + covers,
    forNucleus,
    allNumbers,
    correlations: q.correlations || {},
    rawCovers: typeof q.covers === 'string' ? q.covers : null,
    digest: q.digest || null,
  };
}

const ALIASES = {
  COSY: ['COSY', 'gCOSY', 'DQF-COSY'],
  'DQF-COSY': ['DQF-COSY', 'COSY', 'gCOSY'],
  HSQC: ['HSQC', 'gHSQC', 'HSQC-ME', 'HMQC', 'gHMQC'],
  'HSQC-ME': ['HSQC-ME', 'HSQC', 'gHSQC', 'HMQC', 'gHMQC'],
  HMQC: ['HMQC', 'gHMQC', 'HSQC', 'gHSQC', 'HSQC-ME'],
  HMBC: ['HMBC', 'gHMBC'],
  NOESY: ['NOESY'],
  ROESY: ['ROESY', 'T-ROESY'],
  TOCSY: ['TOCSY', 'gTOCSY'],
  EXSY: ['EXSY', 'NOESY'],
  H2BC: ['H2BC'],
  INADEQUATE: ['INADEQUATE', '2D-INADEQUATE'],
  ADEQUATE: ['ADEQUATE', '1,1-ADEQUATE', '1,n-ADEQUATE'],
  '1,1-ADEQUATE': ['1,1-ADEQUATE', 'ADEQUATE'],
  DOSY: ['DOSY'],
};
const negativeBefore =
  /(?:\b(?:no|without|neither|nor|lacks?|missing|not|not\s+(?:run|recorded|include|have))\b\s*(?:an?\s+|the\s+)?|没有|未(?:见|给出|记录|测量|测定|提供|做|列出|采集|进行)?|无|不含|缺少)\s*$/i;
const negativeAfter =
  /^\s*(?:(?:data|experiments?|spectr(?:um|a))\s*)?(?:(?:is|was|were|are)\s+)?(?:not\b|absent\b|missing\b|unavailable\b|未|缺失|没有|未做)/i;
function mentions(text, type) {
  const names = Object.hasOwn(ALIASES, type) ? ALIASES[type] : [type];
  let found = false;
  for (const m of text.matchAll(/[a-z0-9]+(?:[.,-][a-z0-9]+)*/gi)) {
    if (!names.some(n => n.toUpperCase() === m[0].toUpperCase())) continue;
    const before = text.slice(Math.max(0, m.index - 60), m.index);
    const after = text.slice(m.index + m[0].length, m.index + m[0].length + 60);
    if (negativeBefore.test(before) || negativeAfter.test(after)) return 'denied';
    found = true;
  }
  return found ? 'listed' : 'unknown';
}

function checkMap(sp, sources, rows, issues) {
  const type = sp.type.toUpperCase();
  const candidates = selected(sources, sp.src).filter(s => {
    const evidence = mentions(s.text, type);
    if (evidence === 'denied') return false;
    return sp.src !== undefined || Object.hasOwn(s.correlations, type) || evidence === 'listed';
  });
  let missing = 0;
  for (const p of sp.peaks) {
    const row = { spectrum: sp.id, peak: p.id, what: `${sp.type} ${p.x} / ${p.y}` };
    if (p.expected) {
      rows.push({ ...row, status: 'expected', src: [] });
      continue;
    }
    const by = selected(candidates, p.src);
    if (!by.length) {
      missing++;
      rows.push({ ...row, status: 'unsourced', src: [] });
      continue;
    }
    const withPairs = by.filter(s => Object.hasOwn(s.correlations, type));
    if (!withPairs.length) {
      rows.push({ ...row, status: 'experiment', src: ids(by) });
      continue;
    }
    const same = (x, y) => matches(x, p.x) && matches(y, p.y);
    const symmetric =
      sp.x.nucleus === sp.y.nucleus &&
      sp.symmetric !== false &&
      ['COSY', 'DQF-COSY', 'NOESY', 'TOCSY', 'ROESY', 'EXSY'].includes(type);
    const hit = withPairs.filter(s =>
      s.correlations[type].some(([x, y]) => same(x, y) || (symmetric && same(y, x)))
    );
    rows.push({ ...row, status: hit.length ? 'paired' : 'unmatched', src: ids(hit) });
    if (!hit.length)
      issues.push({
        level: 'warn',
        code: 'PAIR_UNMATCHED',
        msg: `spectrum ${sp.id}: peak ${p.id} (${p.x} / ${p.y}) is absent from the cited ${type} pairs. Check both coordinates or mark it expected`,
      });
  }
  if (missing)
    issues.push({
      level: 'error',
      code: 'EXPERIMENT_UNSOURCED',
      msg: `spectrum ${sp.id}: no source mentions a ${sp.type} experiment for ${missing} reported peak(s). Check the source, src and expected flags`,
    });
}

function checkModal1D(sp, sources, rows, issues) {
  // Support IR (cm^-1 bands) and MS/HRMS (m/z peaks) provenance tracing.
  const pool = selected(sources, sp.src);
  const unit = sp.kind === 'ir' ? 'cm⁻¹' : 'm/z';
  const field = sp.kind === 'ir' ? 'wn' : 'mz';
  for (const p of sp.peaks || []) {
    const val = p[field];
    const row = { spectrum: sp.id, peak: p.id, what: `${val} ${unit}` };
    if (p.est) {
      rows.push({ ...row, status: 'estimate', src: [] });
      continue;
    }
    const allowed = selected(pool, p.src);
    const by = allowed.filter(s => s.allNumbers.some(n => matches(n, val)));
    if (by.length) rows.push({ ...row, status: 'measured', src: ids(by) });
    else if (p.src !== undefined && allowed.length) rows.push({ ...row, status: 'attributed', src: ids(allowed) });
    else {
      rows.push({ ...row, status: 'unmatched', src: [] });
      issues.push({
        level: 'warn',
        code: 'VALUE_UNMATCHED',
        msg: `spectrum ${sp.id}: ${val} ${unit} (peak ${p.id}) is shown as measured but no source's covers quotes this value`,
      });
    }
  }
}

const RATIO = {
  '13C': 0.25145,
  '15N': 0.10137,
  '19F': 0.94077,
  '31P': 0.40481,
  '11B': 0.32084,
  '29Si': 0.19867,
  '2H': 0.15351,
};
function check1D(sp, sources, rows, issues) {
  const warn = (msg, code = 'PROVENANCE_WARN') => issues.push({ level: 'warn', code, msg: `spectrum ${sp.id}: ${msg}` });
  const pool = selected(sources, sp.src);
  if (sp.mhz) {
    const near = n => Math.abs(n - sp.mhz) <= Math.max(1, 0.02 * sp.mhz);
    const ratio = RATIO[sp.nucleus];
    const direct = pool.filter(s => s.forNucleus(sp.nucleus, 'fields').some(near));
    const implied = pool.filter(s =>
      s.forNucleus('1H', 'fields').some(n => ratio && n >= 40 && near(n * ratio))
    );
    const by = direct.length ? direct : implied;
    rows.push({
      spectrum: sp.id,
      what: `${sp.mhz} MHz`,
      status: direct.length ? 'measured' : implied.length ? 'derived' : 'unmatched',
      src: ids(by),
    });
    if (!by.length) warn(`mhz ${sp.mhz} does not match a frequency stated in MHz in the sources`, 'MHZ_UNMATCHED');
  }
  const seen = new Map();
  for (const p of sp.peaks) {
    if (!p.span && !p.est) {
      if (seen.has(p.ppm))
        warn(
          `peaks ${seen.get(p.ppm)} and ${p.id} both sit at δ ${p.ppm}. Check overlap against the source`,
          'DUPLICATE_SHIFT'
        );
      seen.set(p.ppm, p.id);
    }
    const allowed = selected(pool, p.src);
    function record(what, values, kind, estimated) {
      const row = { spectrum: sp.id, peak: p.id, what };
      if (estimated) {
        rows.push({ ...row, status: 'estimate', src: [] });
        return;
      }
      const by = allowed.filter(s =>
        values.every(v => s.forNucleus(sp.nucleus, kind).some(n => matches(n, v)))
      );
      if (by.length) rows.push({ ...row, status: 'measured', src: ids(by) });
      else if (p.src !== undefined && allowed.length) {
        rows.push({ ...row, status: 'attributed', src: ids(allowed) });
      } else {
        rows.push({ ...row, status: 'unmatched', src: [] });
        const needs =
          kind === 'couplings'
            ? 'this coupling in Hz'
            : values.length === 2
              ? 'both ends of this range'
              : 'this shift';
        warn(
          `${what} (peak ${p.id}) is shown as measured but no source's covers contains ${needs}. Check the quotation or mark it ${kind === 'couplings' ? 'Jest' : 'est'}`,
          kind === 'couplings' ? 'J_UNMATCHED' : 'SHIFT_UNMATCHED'
        );
      }
    }
    const shifts = p.span || [p.ppm];
    record(`δ ${shifts.join('–')}`, shifts, 'shifts', p.est);
    for (const j of [].concat(p.J ?? [])) record(`J ${j} Hz`, [j], 'couplings', p.Jest);
  }
}

function checkProse(spec, issues) {
  const estJ = new Set(),
    estD = new Set();
  for (const sp of spec.spectra) {
    if (sp.kind === '2d' || sp.kind === 'ir' || sp.kind === 'ms') continue;
    for (const p of sp.peaks) {
      if (p.Jest) for (const j of [].concat(p.J ?? [])) estJ.add(j);
      if (p.est) for (const v of p.span || [p.ppm]) estD.add(v);
    }
  }
  const hedge = /≈|~|约|典型|估|通常|示意|绘图|about|approx|typical|estimat|usual|drawn|assum|illustrat/i;
  spec.steps.forEach((step, i) => {
    for (const k of ['ask', 'text', 'rule', 'so', 'check']) {
      for (const clause of flat(step[k]).split(/[\n。；;!?！？]|\.\s/)) {
        if (hedge.test(clause)) continue;
        for (const m of clause.matchAll(/(?<![0-9.A-Za-z])\d+(?:\.\d+)?(?![0-9]|\.\d)/g)) {
          const v = Number(m[0]),
            after = clause.slice(m.index + m[0].length);
          const isJ = estJ.has(v) && /^\s*Hz/i.test(after);
          const isD = estD.has(v) && (m[0].includes('.') || /^\s*ppm/i.test(after));
          if (isJ || isD)
            issues.push({
              level: 'warn',
              code: 'UNHEDGED_ESTIMATE',
              pointer: `/steps/${i}/${k}`,
              msg: `step ${i + 1} ${k}: states ${m[0]}${isJ ? ' Hz' : ''} as if measured, but it is marked ${isJ ? 'Jest' : 'est'}. Use ≈ or say it is an estimate`,
            });
        }
      }
    }
  });
}

export function audit(spec) {
  const sources = (spec.sources || []).map(indexSource);
  const rows = [],
    issues = [];
  // Verify optional SHA-256 digest when raw string covers is present.
  sources.forEach((s, idx) => {
    if (s.digest && s.rawCovers && s.digest.startsWith('sha256:')) {
      const actual = sha256Digest(s.rawCovers);
      if (actual !== s.digest)
        issues.push({
          level: 'warn',
          code: 'DIGEST_MISMATCH',
          pointer: `/sources/${idx}/digest`,
          msg: `sources[${idx}]: covers text does not match recorded SHA-256 digest`,
        });
    }
  });
  for (const sp of spec.spectra) {
    if (sp.kind === '2d') checkMap(sp, sources, rows, issues);
    else if (sp.kind === 'ir' || sp.kind === 'ms') checkModal1D(sp, sources, rows, issues);
    else check1D(sp, sources, rows, issues);
  }
  checkProse(spec, issues);
  const summary = {
    measured: 0,
    derived: 0,
    attributed: 0,
    paired: 0,
    experiment: 0,
    estimate: 0,
    expected: 0,
    unmatched: 0,
  };
  for (const r of rows) summary[r.status === 'unsourced' ? 'unmatched' : r.status]++;
  return { summary, rows, issues };
}

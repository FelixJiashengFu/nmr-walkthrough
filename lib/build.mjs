// Public entry point for CLI, MCP and standalone builds.
import { readFileSync } from 'node:fs';
import { audit } from './provenance.mjs';
import { validate } from './validate.mjs';
export { audit, validate };
export { chemistry, parseFormula, computeDBE, inspectMoleculeGraph } from './chemistry.mjs';

const read = file => readFileSync(new URL(file, import.meta.url), 'utf8');
const inLang = (v, lang) => (typeof v === 'string' ? v : v?.[lang] || v?.zh || v?.en || '');
const esc = s => s.replace(/[&<>]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;' })[c]);

function ledgerFor(rows) {
  const ledger = Object.create(null);
  for (const row of rows) {
    if (!row.peak) continue;
    const entry = (ledger[row.peak] ??= { shift: null, j: [] });
    const mark = { status: row.status, sources: row.src.map(index => index + 1) };
    if (row.what.startsWith('J ')) entry.j.push(mark);
    else entry.shift = mark;
  }
  return ledger;
}

function forPlayer(sp) {
  if (sp.kind === '2d' || sp.kind === 'ir' || sp.kind === 'ms') return sp;
  const peaks = sp.peaks.map(p => {
    if (!p.span) return p;
    const span = [Math.max(...p.span), Math.min(...p.span)];
    return { ...p, span, ppm: p.ppm ?? (span[0] + span[1]) / 2 };
  });
  return { ...sp, peaks };
}

export function build(spec, { format = 'artifact', strict = false } = {}) {
  if (!['standalone', 'artifact'].includes(format)) throw new Error('format must be standalone or artifact');
  const { errors, warnings, provenance, diagnostics, chemistry: chemSummary } = validate(spec, { strict });
  if (errors.length)
    throw Object.assign(new Error('Invalid walkthrough spec:\n- ' + errors.join('\n- ')), {
      errors,
      warnings,
      diagnostics,
    });
  const { rows, summary } = provenance;
  const data = {
    ...spec,
    spectra: spec.spectra.map(forPlayer),
    _prov: { ledger: ledgerFor(rows), summary, fields: rows.filter(r => !r.peak), warnings },
  };
  const title = inLang(spec.shortTitle || spec.title, spec.lang === 'zh' ? 'zh' : 'en');
  const serialized = JSON.stringify(data).replace(/</g, '\\u003c');
  let html = read('player.html')
    .replace('/*__STYLE__*/', () => read('player.css'))
    .replace('/*__PLOTS__*/', () => read('plots.js'))
    .replace('/*__PANELS__*/', () => read('panels.js'))
    .replace(/__TITLE__|__PAYLOAD__/g, marker => (marker === '__TITLE__' ? esc(title) : serialized));
  if (format === 'standalone') {
    const lang = spec.lang === 'en' ? 'en' : 'zh';
    html = `<!doctype html>\n<html lang="${lang}">\n` + html + '\n</html>\n';
  }
  return { html, warnings, provenance: summary, chemistry: chemSummary, handover: handover(spec, summary) };
}

export function handover(spec, summary = audit(spec).summary) {
  if (!spec.sources?.length)
    return {
      zh: '这份讲解没有列出数据来源，所有数值均待核对。',
      en: 'No sources were supplied. All values need review.',
    };
  const names = lang =>
    spec.sources
      .slice(0, 2)
      .map(q => inLang(q.label || q.url, lang))
      .join(lang === 'zh' ? '、' : ' and ');
  const labels = {
    measured: ['项数字匹配', 'numeric matches'],
    derived: ['项频率换算', 'inferred frequencies'],
    paired: ['对二维坐标匹配', 'matched 2D pairs'],
    experiment: ['个相关峰仅注明实验', '2D peaks with experiment-level evidence only'],
    attributed: ['项仅指定来源', 'manual attributions'],
    estimate: ['项估计值（≈）', 'estimates (≈)'],
    expected: ['个预期峰（*）', 'expected peaks (*)'],
    unmatched: ['项未匹配', 'unmatched entries'],
  };
  const counts = lang =>
    Object.keys(labels)
      .filter(k => summary[k])
      .map(k => {
        let name = labels[k][lang === 'zh' ? 0 : 1];
        if (lang === 'en' && summary[k] === 1)
          name = name
            .replace('matches', 'match')
            .replace('frequencies', 'frequency')
            .replace('pairs', 'pair')
            .replace('peaks', 'peak')
            .replace('attributions', 'attribution')
            .replace('estimates', 'estimate')
            .replace('entries', 'entry');
        return summary[k] + ' ' + name;
      })
      .join(lang === 'zh' ? '，' : ', ');
  const n = spec.sources.length;
  return {
    zh:
      (spec.unverified ? '数据未经核实。' : '') +
      `依据 ${names('zh')}${n > 2 ? ' 等' : ''}（共 ${n} 个来源）。${counts('zh') || '没有可核对的条目'}。归属仍需人工判断。`,
    en:
      (spec.unverified ? 'Unverified data. ' : '') +
      `Using ${names('en')}${n > 2 ? ' and others' : ''} (${n} source${n > 1 ? 's' : ''}). ${counts('en') || 'No entries to check'}. Review assignments separately.`,
  };
}

/* Reading views share the same evidence marks as the active spectrum. */
const TAGS = {
  ask: { zh: '想一想', en: 'Think' },
  text: { zh: '观察', en: 'Observe' },
  rule: { zh: '依据', en: 'Rule' },
  so: { zh: '结论', en: 'Inference' },
  check: { zh: '核对', en: 'Check' },
};
const evidence = {
  measured: { zh: '数字匹配', en: 'Numeric match' },
  paired: { zh: '坐标匹配', en: 'Matched pair' },
  derived: { zh: '频率换算', en: 'Inferred frequency' },
  attributed: { zh: '手动指定来源', en: 'Manual attribution' },
  experiment: { zh: '只核对到实验', en: 'Experiment only' },
  estimate: { zh: '≈ 估计值', en: '≈ Estimated' },
  expected: { zh: '* 预期峰', en: '* Expected' },
  unmatched: { zh: '? 未匹配', en: '? Unmatched' },
  unsourced: { zh: '? 未列来源', en: '? Unsourced' },
};
function mark(entry) {
  if (!entry) return '';
  const { status, sources } = entry;
  if (status === 'expected' || status === 'estimate') return '';
  if (!sources.length) return `<strong class="warn" title="${pick(evidence[status])}"> ?</strong>`;
  const label = pick(evidence[status]);
  return (
    sources
      .map(
        n => `<button type="button" class="ref" data-source="${n}" title="${label} · ${n}"
    aria-label="${tr('查看来源', 'View source')} ${n} · ${label}">[${n}]</button>`
      )
      .join('') + (status === 'attributed' ? ` <small>${label}</small>` : '')
  );
}
function sourcesHtml() {
  const sources = SPEC.sources || [];
  const summary = Object.entries(PV.summary)
    .filter(([, count]) => count)
    .map(
      ([key, count]) =>
        `<li class="${key === 'unmatched' ? 'warn' : ''}"><b>${count}</b> ${bi(evidence[key])}</li>`
    )
    .join('');
  const fields = PV.fields
    .map(
      r =>
        `<div>${esc(spName(spById.get(r.spectrum)))} · ${esc(r.what)} · ${pick(evidence[r.status])} ${mark({ status: r.status, sources: r.src.map(k => k + 1) })}</div>`
    )
    .join('');
  return `<h2>${tr('来源与核对范围', 'Sources and evidence')}</h2>
    ${!sources.length || SPEC.unverified ? `<p class="warn">${tr('数据未经核实。', 'These data are unverified.')}</p>` : ''}
    ${
      PV.warnings.length
        ? `<details class="warning-list"><summary>${tr('待核对', 'Review warnings')} · ${PV.warnings.length}</summary>
      <ul>${PV.warnings.map(w => `<li>${esc(w)}</li>`).join('')}</ul></details>`
        : ''
    }
    <ul class="ledger">${summary}</ul>
    <p class="note">${bi({ zh: '数字匹配只检查录入的文字。二维坐标按来源中的配对表检查，只有实验名称时需自行核对交叉峰。积分、峰形和结构归属需另行核实。', en: 'Numeric matches use the supplied text. A matched 2D pair uses a supplied coordinate list. Check individual peaks if only the experiment is cited. Review integrals, line shapes and assignments separately.' })}</p>
    <div class="fields">${fields}</div>
    <ol class="src">${sources
      .map(
        (q, k) => `<li tabindex="-1" id="source-${k + 1}">
      ${q.url ? `<a href="${esc(q.url)}" target="_blank" rel="noopener noreferrer">${bi(q.label || q.url)} ↗</a>` : bi(q.label)}
      ${q.digest ? `<div class="digest mono">${esc(q.digest.slice(0, 23))}…</div>` : ''}
      <div>${bi(q.covers)}</div>
      ${Object.entries(q.correlations || {})
        .map(
          ([
            type,
            pairs,
          ]) => `<details><summary>${esc(type)} · ${pairs.length} ${tr('对坐标', 'pairs')}</summary>
        <div class="pairs">${pairs.map(v => `<span>${v.join(' / ')}</span>`).join('')}</div></details>`
        )
        .join('')}
      </li>`
      )
      .join('')}</ol>
    ${SPEC.note ? `<div class="note">${bi(SPEC.note)}</div>` : ''}`;
}
function splitting(p) {
  const js = [].concat(p.J ?? []);
  const refs = PV.ledger[p.id]?.j || [];
  const j = js.map((v, k) => decimal(v, 1) + mark(refs[k])).join(', ');
  return esc(p.mult || p.type || '—') + (j ? `<div class="j">J ${p.Jest ? '≈' : '='} ${j} Hz</div>` : '');
}
const table = (
  cols,
  rows
) => `<div class="tw"><table><thead><tr>${cols.map(c => `<th scope="col">${c}</th>`).join('')}</tr></thead>
  <tbody>${rows.join('')}</tbody></table></div>`;

function assignmentTable(sp, on, assigned) {
  if (sp.kind === 'ir' || sp.kind === 'ms') {
    const unit = sp.kind === 'ir' ? 'ν̃ / cm⁻¹' : 'm/z';
    const cols = [unit, tr('标注', 'Annotation'), tr('归属', 'Assignment')];
    const rows = sp.peaks.map(p => {
      const entry = PV.ledger[p.id]?.shift;
      const val = sp.kind === 'ir' ? p.wn : p.mz;
      return `<tr class="${on.has(p.id) ? 'on' : ''}"><td class="num">${esc(val)}${mark(entry)}</td>
        <td>${esc(p.adduct || p.note || '—')}</td><td class="as">${bi(assigned[p.id]) || '—'}</td></tr>`;
    });
    return table(cols, rows);
  }
  const proton = sp.nucleus === '1H';
  const cols = [
    'δ / ppm',
    tr('峰形或类型', 'Pattern / type'),
    ...(proton ? ['∫'] : []),
    tr('归属', 'Assignment'),
  ];
  const rows = [...sp.peaks]
    .sort((a, b) => b.ppm - a.ppm)
    .map(p => {
      const entry = PV.ledger[p.id]?.shift;
      return `<tr class="${on.has(p.id) ? 'on' : ''}">
      <td class="num">${esc(shiftText(p, proton ? 2 : 1))}${mark(entry)}</td>
      <td>${splitting(p)}${p.note ? `<small class="annotation">${tr('原注', 'Source')} ${esc(p.note)}</small>` : ''}</td>
      ${proton ? `<td>${p.nH ? p.nH + 'H' : '—'}</td>` : ''}
      <td class="as">${bi(assigned[p.id]) || '—'}</td></tr>`;
    });
  return table(cols, rows);
}

function crossTable(sp, on, assigned) {
  const cols = [
    `F2 · ${esc(nuc(sp.x.nucleus))}`,
    `F1 · ${esc(nuc(sp.y.nucleus))}`,
    tr('相关', 'Correlation'),
    tr('依据', 'Evidence'),
  ];
  return table(
    cols,
    sp.peaks.map(p => {
      const entry = PV.ledger[p.id]?.shift;
      return `<tr class="${on.has(p.id) ? 'on' : ''}"><td class="num">${p.x}</td><td class="num">${p.y}</td>
      <td>${bi(assigned[p.id] || (hidden ? null : p.label)) || '—'}</td><td>${entry ? pick(evidence[entry.status]) + mark(entry) : '—'}</td></tr>`;
    })
  );
}

function tablePanel() {
  const current = steps[i];
  const on = new Set(current.peaks || []),
    assigned = state().assign;
  const intro = tr(
    '归属随解题进度更新。点击编号查看来源。',
    'Assignments follow your progress. Select a number to see its source.'
  );
  const sections = [...SPEC.spectra].sort(
    (a, b) => Number(b.id === current.spectrum) - Number(a.id === current.spectrum)
  );
  return (
    `<h2>${tr('信号归属', 'Signal assignments')}</h2><p class="note">${intro}</p>` +
    sections
      .map(
        sp =>
          `<h3>${esc(spName(sp))} ${sp.kind === '2d' ? '· ppm' : ''}</h3>` +
          (sp.kind === '2d' ? crossTable(sp, on, assigned) : assignmentTable(sp, on, assigned))
      )
      .join('') +
    sourcesHtml()
  );
}
function scriptPanel() {
  return (
    `<h2>${tr('完整讲解', 'Full walkthrough')}</h2>
    ${SPEC.prompt ? `<div class="note">${bi(SPEC.prompt)}</div>` : ''}
    <ol class="script">${steps
      .map(
        (s, k) => `<li class="${k === i ? 'now' : ''}">
      <button type="button" data-step="${k}">${bi(s.title)}</button>
      ${['ask', 'text', 'rule', 'so', 'check'].map(q => (s[q] ? part(s, q) : '') + (q === 'text' ? board(s) : '')).join('')}
      ${s.final && SPEC.answer ? `<p class="answer">${bi(SPEC.answer)}</p>` : ''}
      </li>`
      )
      .join('')}</ol>` + sourcesHtml()
  );
}
function renderPanel(kind, source) {
  cancelAnimationFrame(raf);
  cur = null;
  stage.className = 'stage panel';
  stage.removeAttribute('role');
  stage.removeAttribute('aria-label');
  stage.innerHTML = kind === '#table' ? tablePanel() : kind === '#sources' ? sourcesHtml() : scriptPanel();
  stage.scrollTop = 0;
  const target = source ? document.getElementById('source-' + source) : stage.querySelector('.script .now');
  if (target) {
    stage.scrollTop = target.getBoundingClientRect().top - stage.getBoundingClientRect().top - 12;
    if (source) target.focus({ preventScroll: true });
  }
}

// Multi-format FAIR scientific, publication & teaching exporters (zero dependencies, MIT).
// Supports: NMReDATA (.sdf), NMRium (.nmrium v4), Publication Experimental (ACS/RSC/Angewandte/Markdown/LaTeX/HTML),
// Blind Quiz/Exam Pack (.quiz.json), Anki bilingual flashcards (.tsv), Marp slides (.md),
// LaTeX handout (.tex), and standalone <nmr-walkthrough> Web Component (.js).
import { build } from './build.mjs';
import {
  exportNMRiumJSON,
  exportQuizPack,
  formatExperimentalText,
  moleculeToMolfileV2000,
  verifyQuizAnswer,
} from './journal-exporters.mjs';

export {
  exportNMRiumJSON,
  exportQuizPack,
  formatExperimentalText,
  moleculeToMolfileV2000,
  verifyQuizAnswer,
};

const pick = (v, lang = 'zh') => (typeof v === 'string' ? v : v?.[lang] || v?.zh || v?.en || '');
const cleanText = s =>
  String(s || '')
    .replace(/\*\*(.+?)\*\*/g, '$1')
    .replace(/_\{(.+?)\}/g, '$1')
    .replace(/\^\{(.+?)\}/g, '$1');

function padLeft(s, w) {
  return String(s).padStart(w, ' ');
}
function padRight(s, w) {
  return String(s).padEnd(w, ' ');
}

// ---------- 1. Round-trip FAIR NMReDATA (.sdf) Exporter ----------
export function exportNMReDATA(spec) {
  const mol = spec.molecule || { atoms: [], bonds: [] };
  const atoms = mol.atoms || [];
  const bonds = mol.bonds || [];
  const idx = new Map(atoms.map((a, i) => [a.id, i + 1]));
  const title = cleanText(pick(spec.shortTitle || spec.title, 'en')).slice(0, 72);

  const lines = [title || 'nmr-walkthrough', '  nmr-walkthrough v2.0 2D', ''];
  lines.push(`${padLeft(atoms.length, 3)}${padLeft(bonds.length, 3)}  0  0  0  0  0  0  0  0999 V2000`);
  for (const a of atoms) {
    const elMatch = String(a.el || a.label || 'C').match(/^([A-Z][a-z]?)/);
    const el = elMatch ? elMatch[1] : 'C';
    const x = padLeft(Number(a.x || 0).toFixed(4), 10);
    const y = padLeft((-Number(a.y || 0)).toFixed(4), 10); // Back to Molfile Y-up convention
    lines.push(`${x}${y}    0.0000 ${padRight(el, 3)} 0  0  0  0  0  0  0  0  0  0  0  0`);
  }
  const STEREO_CODE = { up: 1, down: 6, either: 4 };
  for (const b of bonds) {
    const a1 = idx.get(b.a),
      a2 = idx.get(b.b);
    if (!a1 || !a2) continue;
    const ord = b.stereo === 'aromatic' ? 4 : b.order || 1;
    const st = STEREO_CODE[b.stereo] || 0;
    lines.push(`${padLeft(a1, 3)}${padLeft(a2, 3)}${padLeft(ord, 3)}${padLeft(st, 3)}  0  0  0`);
  }
  lines.push('M  END');

  const assigned = Object.assign(Object.create(null), ...(spec.steps || []).map(s => s.assign || {}));
  const h1 = (spec.spectra || []).find(s => (!s.kind || s.kind === '1d') && s.nucleus === '1H');
  const c13 = (spec.spectra || []).find(s => (!s.kind || s.kind === '1d') && s.nucleus === '13C');

  lines.push('> <NMREDATA_VERSION>', '1.1\\', '');
  lines.push('> <NMREDATA_LEVEL>', '0\\', '');
  lines.push('> <NMREDATA_ID>', `${title}\\`, '');
  if (h1?.solvent || c13?.solvent) lines.push('> <NMREDATA_SOLVENT>', `${h1?.solvent || c13?.solvent}\\`, '');
  if (h1?.mhz) lines.push('> <NMREDATA_LARMOR>', `${h1.mhz}\\`, '');

  // NMREDATA_ASSIGNMENT
  const asRows = [];
  for (const sp of [h1, c13].filter(Boolean)) {
    for (const p of sp.peaks || []) {
      const ppm = Number.isFinite(p.ppm) ? p.ppm : Array.isArray(p.span) ? +((p.span[0] + p.span[1]) / 2).toFixed(3) : null;
      if (ppm === null) continue;
      const lbl = cleanText(pick(assigned[p.id], 'en')) || p.id;
      asRows.push(`${lbl}, ${ppm}\\`);
    }
  }
  if (asRows.length) lines.push('> <NMREDATA_ASSIGNMENT>', ...asRows, '');

  if (h1?.peaks?.length) {
    lines.push('> <NMREDATA_1D_1H>');
    for (const p of h1.peaks) {
      const shift = Array.isArray(p.span) ? `${p.span[0]}-${p.span[1]}` : String(p.ppm);
      const parts = [shift];
      if (p.mult) parts.push(`S=${p.mult}`);
      if (p.J?.length) parts.push(`J=${p.J.join(', ')}`);
      if (p.nH) parts.push(`N=${p.nH}`);
      const lbl = cleanText(pick(assigned[p.id], 'en'));
      if (lbl) parts.push(`L=${lbl}`);
      lines.push(parts.join(', ') + '\\');
    }
    lines.push('');
  }
  if (c13?.peaks?.length) {
    lines.push('> <NMREDATA_1D_13C>');
    for (const p of c13.peaks) {
      const shift = Array.isArray(p.span) ? `${p.span[0]}-${p.span[1]}` : String(p.ppm);
      const parts = [shift];
      const lbl = cleanText(pick(assigned[p.id], 'en'));
      if (lbl) parts.push(`L=${lbl}`);
      lines.push(parts.join(', ') + '\\');
    }
    lines.push('');
  }

  for (const sp of (spec.spectra || []).filter(s => s.kind === '2d')) {
    const t = sp.type.toUpperCase();
    const tag =
      t === 'HSQC' || t === 'HMQC'
        ? 'NMREDATA_2D_1H_1J_13C'
        : t === 'HMBC'
          ? 'NMREDATA_2D_1H_NJ_13C'
          : `NMREDATA_2D_1H_1H_${t}`;
    lines.push(`> <${tag}>`);
    for (const p of sp.peaks || []) {
      if (p.expected) continue;
      lines.push(`${p.x}/${p.y}\\`);
    }
    lines.push('');
  }

  lines.push('$$$$', '');
  return lines.join('\n');
}

// ---------- 2. Anki Bilingual Spaced-Repetition Deck (.tsv) ----------
export function exportAnkiTSV(spec) {
  const esc = s => String(s || '').replace(/\t/g, ' ').replace(/\r?\n/g, '<br>');
  const title = cleanText(pick(spec.shortTitle || spec.title, 'zh'));
  const formula = spec.formula ? cleanText(spec.formula) : '';
  const tag = 'nmr-walkthrough ' + (formula || 'nmr').replace(/\s+/g, '_');
  const rows = ['#separator:tab', '#html:true', '#columns:Front\tBack\tTags'];
  (spec.steps || []).forEach((s, idx) => {
    if (!s.ask && !s.so && !s.challenge) return;
    const qZh = pick(s.ask || s.title, 'zh');
    const qEn = pick(s.ask || s.title, 'en');
    const obsZh = s.ask ? '' : pick(s.text, 'zh');
    const front = [
      `<b>[${title}${formula ? ' · ' + formula : ''} · Step ${idx + 1}]</b>`,
      cleanText(qZh),
      qEn && qEn !== qZh ? `<i>${cleanText(qEn)}</i>` : '',
      obsZh ? `<small>${cleanText(obsZh)}</small>` : '',
    ]
      .filter(Boolean)
      .join('<br>');
    const back = [
      s.so ? `<b>结论 / Inference:</b> ${cleanText(pick(s.so, 'zh'))} / ${cleanText(pick(s.so, 'en'))}` : '',
      s.rule ? `<b>依据 / Rule:</b> ${cleanText(pick(s.rule, 'zh'))}` : '',
      s.check ? `<b>核对 / Check:</b> ${cleanText(pick(s.check, 'zh'))}` : '',
      s.board ? `<pre>${[].concat(s.board).map(cleanText).join('\n')}</pre>` : '',
      s.final && spec.answer ? `<b>${cleanText(pick(spec.answer, 'zh'))}</b>` : '',
    ]
      .filter(Boolean)
      .join('<br>');
    rows.push(`${esc(front)}\t${esc(back)}\t${esc(tag)}`);
  });
  return rows.join('\n') + '\n';
}

// ---------- 3. Marp / Reveal.js Bilingual Slide Deck (.md) ----------
export function exportMarpMarkdown(spec) {
  const out = [
    '---',
    'marp: true',
    'theme: default',
    'paginate: true',
    '---',
    '',
    `# ${cleanText(pick(spec.title, 'zh'))}`,
    `### ${cleanText(pick(spec.title, 'en'))}`,
    '',
    spec.formula ? `**分子式 / Formula:** \`${cleanText(spec.formula)}\`` : '',
    spec.prompt ? `\n${cleanText(pick(spec.prompt, 'zh'))}\n\n*${cleanText(pick(spec.prompt, 'en'))}*` : '',
  ];
  (spec.steps || []).forEach((s, idx) => {
    out.push('', '---', '', `## Step ${idx + 1}: ${cleanText(pick(s.title, 'zh'))}`);
    if (pick(s.title, 'en') !== pick(s.title, 'zh')) out.push(`*${cleanText(pick(s.title, 'en'))}*`);
    if (s.ask) out.push('', `> **想一想 / Think:** ${cleanText(pick(s.ask, 'zh'))} — *${cleanText(pick(s.ask, 'en'))}*`);
    if (s.text) out.push('', `- **观察 / Observe:** ${cleanText(pick(s.text, 'zh'))} (${cleanText(pick(s.text, 'en'))})`);
    if (s.board) out.push('', '```text', ...[].concat(s.board).map(cleanText), '```');
    if (s.rule) out.push(`- **依据 / Rule:** ${cleanText(pick(s.rule, 'zh'))}`);
    if (s.so) out.push(`- **结论 / Inference:** **${cleanText(pick(s.so, 'zh'))}**`);
    if (s.check) out.push(`- **核对 / Check:** ${cleanText(pick(s.check, 'zh'))}`);
    if (s.final && spec.answer) out.push('', `### ${cleanText(pick(spec.answer, 'zh'))}`);
  });
  out.push('', '---', '', '## 数据来源 / Sources', '');
  (spec.sources || []).forEach((q, k) => {
    out.push(`${k + 1}. **${cleanText(pick(q.label, 'zh'))}**${q.url ? ` (${q.url})` : ''}: ${cleanText(pick(q.covers, 'zh'))}`);
  });
  return out.filter(x => x !== undefined).join('\n') + '\n';
}

// ---------- 4. LaTeX Bilingual Handout (.tex) ----------
export function exportLaTeX(spec) {
  const texEsc = s =>
    cleanText(s)
      .replace(/\\/g, '\\textbackslash{}')
      .replace(/([&%$#_{}])/g, '\\$1')
      .replace(/~/g, '\\textasciitilde{}')
      .replace(/\^/g, '\\textasciicircum{}');
  const out = [
    '\\documentclass[11pt,a4paper]{article}',
    '\\usepackage{xeCJK}',
    '\\usepackage{booktabs,geometry,hyperref}',
    '\\geometry{margin=2cm}',
    `\\title{${texEsc(pick(spec.title, 'zh'))} \\\\ \\large ${texEsc(pick(spec.title, 'en'))}}`,
    '\\date{}',
    '\\begin{document}',
    '\\maketitle',
    spec.formula ? `\\noindent\\textbf{Formula:} ${texEsc(spec.formula)}\\par\\medskip` : '',
    spec.prompt ? `${texEsc(pick(spec.prompt, 'zh'))}\\\\[2pt]\\emph{${texEsc(pick(spec.prompt, 'en'))}}\\par\\bigskip` : '',
    '\\section*{Step-by-Step Elucidation}',
    '\\begin{enumerate}',
  ];
  for (const s of spec.steps || []) {
    out.push(`\\item \\textbf{${texEsc(pick(s.title, 'zh'))}} (${texEsc(pick(s.title, 'en'))})\\\\`);
    if (s.text) out.push(`\\textbf{Observe:} ${texEsc(pick(s.text, 'zh'))}\\\\`);
    if (s.rule) out.push(`\\textbf{Rule:} ${texEsc(pick(s.rule, 'zh'))}\\\\`);
    if (s.so) out.push(`\\textbf{So:} ${texEsc(pick(s.so, 'zh'))}\\\\`);
    if (s.check) out.push(`\\textbf{Check:} ${texEsc(pick(s.check, 'zh'))}`);
  }
  out.push('\\end{enumerate}', '\\section*{Data Sources}', '\\begin{enumerate}');
  for (const q of spec.sources || []) {
    out.push(`\\item \\textbf{${texEsc(pick(q.label, 'en'))}}: ${texEsc(pick(q.covers, 'en'))}`);
  }
  out.push('\\end{enumerate}', '\\end{document}', '');
  return out.join('\n');
}

// ---------- 5. Standalone <nmr-walkthrough> Web Component (.js) ----------
// Embeds into Quarto, Obsidian, Jupyter, Reveal.js or any static page in 1 tag!
export function exportWebComponent(spec, { strict = false } = {}) {
  const { html } = build(spec, { format: 'standalone', strict });
  const encoded = JSON.stringify(html);
  return `// Self-contained <nmr-walkthrough> Web Component (generated by nmr-walkthrough v2.0)
// Usage: <script src="./walkthrough-widget.js"></script><nmr-walkthrough style="height:680px"></nmr-walkthrough>
(() => {
  const DOC = ${encoded};
  class NmrWalkthroughElement extends HTMLElement {
    connectedCallback() {
      if (this.shadowRoot) return;
      const root = this.attachShadow({ mode: 'open' });
      const iframe = document.createElement('iframe');
      iframe.setAttribute('sandbox', 'allow-scripts allow-same-origin');
      iframe.setAttribute('title', 'NMR Walkthrough');
      iframe.style.cssText = 'width:100%;height:100%;min-height:560px;border:0;border-radius:12px;display:block;';
      iframe.srcdoc = DOC;
      root.appendChild(iframe);
    }
  }
  if (!customElements.get('nmr-walkthrough')) customElements.define('nmr-walkthrough', NmrWalkthroughElement);
})();
`;
}

export function exportSpec(spec, format, opts = {}) {
  const f = String(format || '').toLowerCase();
  if (f === 'nmredata' || f === 'sdf') return exportNMReDATA(spec);
  if (f === 'nmrium') return exportNMRiumJSON(spec, { stringify: true, ...opts });
  if (f === 'acs' || f === 'rsc' || f === 'angewandte') return formatExperimentalText(spec, { ...opts, style: f });
  if (f === 'markdown-exp' || (f === 'markdown' && opts.experimental))
    return formatExperimentalText(spec, { ...opts, style: 'markdown' });
  if (f === 'latex-exp' || (f === 'latex' && opts.experimental))
    return formatExperimentalText(spec, { ...opts, style: 'latex' });
  if (f === 'html-exp' || (f === 'html' && opts.experimental))
    return formatExperimentalText(spec, { ...opts, style: 'html' });
  if (f === 'quiz') return JSON.stringify(exportQuizPack(spec, opts), null, 2) + '\n';
  if (f === 'anki' || f === 'tsv') return exportAnkiTSV(spec);
  if (f === 'marp' || f === 'md' || f === 'markdown') return exportMarpMarkdown(spec);
  if (f === 'tex' || f === 'latex') return exportLaTeX(spec);
  if (f === 'webcomponent' || f === 'wc' || f === 'js') return exportWebComponent(spec, opts);
  throw new Error(
    `Unsupported export format "${format}". Choose nmredata, nmrium, acs, rsc, angewandte, markdown-exp, latex-exp, html-exp, quiz, anki, marp, tex or webcomponent`
  );
}

/* ---------- 1D line shapes ---------- */
const SPLIT = { d: 1, t: 2, q: 3, p: 4, quint: 4, sext: 5, sept: 6 };
const binom = (n, k) => {
  let r = 1;
  for (let i = 1; i <= k; i++) r = (r * (n - k + i)) / i;
  return r;
};
const cache = new WeakMap();
function lines(sp) {
  if (cache.has(sp)) return cache.get(sp).lines;
  const mhz = sp.mhz || (sp.nucleus === '1H' ? 400 : 100),
    out = [];
  for (const p of sp.peaks) {
    if (Array.isArray(p.span)) {
      // a reported range with no detail: a featureless lump across it, no invented lines
      const [hi, lo] = p.span,
        k = 24,
        step = (hi - lo) / k,
        g = Math.max(step * 1.2, 0.6 / mhz),
        area = (p.nH ?? p.intensity ?? 1) / k;
      for (let j = 0; j < k; j++)
        out.push({ ppm: lo + step * (j + 0.5), a: (area * (1.1 / 400 / 2)) / g, g, id: p.id });
      continue;
    }
    const toks = String(p.mult || 's').match(/sext|sept|quint|br|[sdtqpm]/g) || ['s'];
    const J = [].concat(p.J ?? []);
    const groups = toks.filter(t => SPLIT[t]);
    const resolved =
      sp.mhz && groups.length === J.length && toks.join('') === (p.mult || 's').replace(/\s/g, '');
    let ji = 0,
      ls = [{ o: 0, w: 1 }];
    for (const t of resolved ? groups : []) {
      const n = SPLIT[t],
        j = J[ji++],
        nl = [];
      if (ls.length * (n + 1) > 256) {
        ls = [{ o: 0, w: 1 }];
        break;
      }
      for (const l of ls)
        for (let k = 0; k <= n; k++) nl.push({ o: l.o + (k - n / 2) * j, w: (l.w * binom(n, k)) / 2 ** n });
      ls = nl;
    }
    const broad = toks.includes('br') || toks.includes('m');
    const g = (p.lw ?? (broad ? 6 : sp.nucleus === '1H' ? 1.1 : 1.6)) / mhz / 2;
    const area = p.nH ?? p.intensity ?? 1;
    for (const l of ls)
      out.push({ ppm: p.ppm + l.o / mhz, a: (area * l.w * (1.1 / 400 / 2)) / g, g, id: p.id });
  }
  cache.set(sp, { lines: out });
  return out;
}
function trace(sp, hi, lo, n) {
  const L = lines(sp),
    xs = [];
  for (let k = 0; k <= n; k++) xs.push(lo + ((hi - lo) * k) / n);
  for (const l of L)
    for (const m of [-8, -4, -2, -1, -0.5, 0, 0.5, 1, 2, 4, 8]) {
      const x = l.ppm + m * l.g;
      if (x > lo && x < hi) xs.push(x);
    }
  xs.sort((a, b) => a - b);
  const ys = xs.map(x => {
    let y = 0;
    for (const l of L) {
      const d = x - l.ppm;
      y += (l.a * l.g * l.g) / (d * d + l.g * l.g);
    }
    return y;
  });
  return { xs, ys, max: ys.reduce((m, y) => Math.max(m, y), 0) };
}
function gmax(sp) {
  const all = lines(sp),
    entry = cache.get(sp);
  return (entry.max ??= all.reduce((max, l) => Math.max(max, valAt(sp, l.ppm)), 0));
}
const valAt = (sp, x) => {
  let y = 0;
  for (const l of lines(sp)) {
    const d = x - l.ppm;
    y += (l.a * l.g * l.g) / (d * d + l.g * l.g);
  }
  return y;
};
function ticks(hi, lo, target) {
  const raw = (hi - lo) / target,
    p = 10 ** Math.floor(Math.log10(raw)),
    m = raw / p,
    st = (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * p,
    out = [];
  const dec = Math.max(0, Math.min(10, -Math.floor(Math.log10(st) + 1e-9)));
  const start = Math.ceil(lo / st - 1e-9);
  for (let k = 0; k < target * 3; k++) {
    const v = (start + k) * st;
    if (v > hi + st * 1e-8) break;
    out.push(+v.toFixed(dec));
  }
  return { out, dec };
}
const decimal = (value, min) =>
  value.toFixed(Math.max(min, Math.min(8, (String(value).split('.')[1] || '').length)));
function shiftText(p, digits) {
  const values = p.span || [p.ppm];
  return (p.est ? '≈' : '') + values.map(v => decimal(v, digits)).join('–');
}

/* ---------- stage drawing ---------- */
const hi2 = r => [Math.max(...r), Math.min(...r)];
function targetView(step) {
  const sp = spById.get(step.spectrum);
  if (!sp) return null;
  if (sp.kind === '2d') {
    const z = step.zoom || {};
    return { sp, x: hi2(z.x || sp.x.range), y: hi2(z.y || sp.y.range) };
  }
  return { sp, x: hi2(step.zoom || sp.range) };
}
function go(view, hl) {
  cancelAnimationFrame(raf);
  if (!view) {
    cur = null;
    overview();
    return;
  }
  if (stage.querySelector('.overview')) {
    stage.replaceChildren();
    cur = null;
  }
  if (reduced || !cur || cur.sp !== view.sp) {
    cur = view;
    draw(hl);
    return;
  }
  const from = cur,
    t0 = performance.now(),
    mix = (a, b, k) => a.map((v, j) => v + (b[j] - v) * k);
  const tick = t => {
    let k = Math.min(1, (t - t0) / 650);
    k = k < 0.5 ? 2 * k * k : 1 - 2 * (1 - k) * (1 - k);
    cur = { sp: view.sp, x: mix(from.x, view.x, k), y: view.y ? mix(from.y, view.y, k) : undefined };
    draw(hl, k < 1);
    if (k < 1) raf = requestAnimationFrame(tick);
  };
  raf = requestAnimationFrame(tick);
}
function overview() {
  const preview =
    SPEC.spectra.find(sp => sp.kind !== '2d' && sp.nucleus === '1H') ||
    SPEC.spectra.find(sp => sp.kind !== '2d');
  const formula = SPEC.formula ? `<div class="big">${formulaHtml(SPEC.formula)}</div>` : '';
  const question = SPEC.prompt ? `<div class="q">${bi(SPEC.prompt)}</div>` : '';
  const given = SPEC.spectra.map(sp => esc(spName(sp))).join(' · ');
  stage.innerHTML = `<div class="overview"><div class="brief">
    <div class="eyebrow">${tr('解谱任务', 'Structure problem')}</div>
    ${formula}${question}<div class="given">${given}</div></div>
    ${preview ? '<div class="preview"></div>' : ''}</div>`;
  if (preview) {
    cur = targetView({ spectrum: preview.id });
    draw([]);
  }
}
function draw(hl) {
  const host = stage.querySelector('.preview') || stage;
  const W = Math.max(250, host.clientWidth - (host === stage ? 16 : 0));
  const H = Math.max(host === stage ? 215 : 150, host.clientHeight - 8);
  const { sp } = cur;
  const old = host.querySelector('svg');
  const html = sp.kind === '2d' ? draw2d(W, H, hl) : draw1d(W, H, hl);
  const name = [
    spName(sp),
    ...sp.peaks
      .filter(p => (!hidden || sp.kind !== '2d') && hl?.includes(p.id))
      .map(p => (sp.kind === '2d' ? `${p.x} / ${p.y}` : shiftText(p, 1) + ' ppm')),
  ].join(', ');
  if (old && old.dataset.sp === sp.id) {
    old.setAttribute('viewBox', html.vb);
    old.setAttribute('aria-label', name);
    old.innerHTML = html.inner;
  } else
    host.innerHTML = `<svg data-sp="${esc(sp.id)}" viewBox="${html.vb}" role="img" aria-label="${esc(name)}">${html.inner}</svg>`;
}
function axisX(hi, lo, X, y, label, W) {
  const t = ticks(hi, lo, Math.max(3, Math.floor((W - 50) / 75)));
  let o = `<line x1="${X(hi)}" x2="${X(lo)}" y1="${y}" y2="${y}" stroke="var(--ink)"/>`;
  for (const v of t.out)
    o += `<line x1="${X(v)}" x2="${X(v)}" y1="${y}" y2="${y + 5}" stroke="var(--ink)"/><text class="mono" x="${X(v)}" y="${y + 18}" font-size="11" text-anchor="middle">${v.toFixed(t.dec)}</text>`;
  return (
    o +
    `<text x="${X(lo)}" y="${y + 34}" font-size="11.5" text-anchor="end" style="fill:var(--muted)">${esc(label)}</text>`
  );
}
const ruler = document.createElement('canvas').getContext('2d');
function labelWidth(txt, size) {
  if (!ruler) return size * txt.length;
  ruler.font = '650 ' + size + 'px ' + getComputedStyle(document.body).fontFamily;
  return ruler.measureText(txt).width + 6;
}
function draw1d(W, H, hl) {
  const {
    sp,
    x: [hi, lo],
  } = cur;
  const l = 24,
    r = 24,
    t = Math.min(88, H * 0.27),
    b = 42,
    X = p => l + ((hi - p) / (hi - lo)) * (W - l - r),
    base = H - b;
  const tr = trace(sp, hi, lo, Math.round(W * 1.6)),
    ymax = Math.max(tr.max, gmax(sp) * 0.03, 1e-15),
    Y = v => base - (v / ymax) * (base - t) * 0.96;
  const as = state().assign,
    on = new Set(hl || []);
  let o = '',
    lab = '';
  const labs = [];
  for (const p of [...sp.peaks].sort((a, b) => b.ppm - a.ppm)) {
    const ls = lines(sp).filter(q => q.id === p.id),
      pmax = Math.max(...ls.map(q => q.ppm + 3 * q.g)),
      pmin = Math.min(...ls.map(q => q.ppm - 3 * q.g));
    if (pmin > hi || pmax < lo) continue;
    const cx = X(p.ppm),
      top = Math.max(t - 6, Y(Math.max(...ls.map(q => valAt(sp, q.ppm))))),
      hot = on.has(p.id);
    if (hot) {
      const x1 = Math.min(X(pmax), cx - 8),
        x2 = Math.max(X(pmin), cx + 8);
      o += `<rect class="pop" x="${x1}" y="${t - 8}" width="${x2 - x1}" height="${base - t + 8}" rx="4" fill="var(--hot-soft)"/>`;
    }
    const assignment = pick(as[p.id])
      .replace(/[_^]\{([^}]+)\}/g, '$1')
      .replace(/\*\*/g, '');
    if ((hot || assignment) && cx >= l && cx <= W - r) {
      const delta = 'δ ' + shiftText(p, sp.nucleus === '1H' ? 2 : 1);
      const info = [assignment, delta, p.mult, p.nH ? p.nH + 'H' : ''].filter(Boolean);
      const txt = hot ? (W < 540 ? delta : info.join(' · ')) : assignment;
      labs.push({ cx, top, txt, hot, w: labelWidth(txt, hot ? 13 : 12) });
    }
  }
  // Pack active labels first. The full precision and all assignments remain in
  // the table when the overlay cannot accommodate every background label.
  const lanes = Array.from({ length: Math.max(1, Math.floor((t - 6) / 17)) }, () => []);
  for (const a of labs.sort((a, b) => Number(b.hot) - Number(a.hot))) {
    if (a.w > W - 16) continue;
    const x = Math.min(W - 8 - a.w / 2, Math.max(8 + a.w / 2, a.cx));
    const row = lanes.findIndex(lane => lane.every(b => Math.abs(b.x - x) > (b.w + a.w) / 2 + 8));
    if (row < 0) continue;
    lanes[row].push({ x, w: a.w });
    const ty = 15 + row * 17,
      color = a.hot ? 'var(--hot)' : 'var(--ok)';
    lab += `<path d="M${x} ${ty + 4} L${a.cx} ${Math.max(ty + 6, a.top - 4)}" stroke="${color}" opacity=".4" stroke-dasharray="2 3"/>
      <text x="${x}" y="${ty}" font-size="${a.hot ? 13 : 12}" font-weight="650" text-anchor="middle" class="plot-label" style="fill:${color}">${esc(a.txt)}</text>`;
  }
  let d = '';
  tr.xs.forEach(
    (x, k) => (d += (k ? 'L' : 'M') + X(x).toFixed(1) + ' ' + Math.max(t - 10, Y(tr.ys[k])).toFixed(1))
  );
  o +=
    `<path d="${d}L${X(tr.xs.at(-1)).toFixed(1)} ${base}L${X(tr.xs[0]).toFixed(1)} ${base}Z" fill="var(--trace-fill)" stroke="none"/><path d="${d}" fill="none" stroke="var(--trace)" stroke-width="1.5" stroke-linejoin="round"/>` +
    lab +
    axisX(hi, lo, X, base, `δ(${nuc(sp.nucleus)}) / ppm`, W);
  return { vb: `0 0 ${W} ${H}`, inner: o };
}
function draw2d(W, H, hl) {
  const {
    sp,
    x: [xh, xl],
    y: [yh, yl],
  } = cur;
  const L = W < 480 ? 28 : 46,
    T = 40,
    R = 54,
    B = 42,
    pw = W - L - R,
    ph = H - T - B;
  const X = p => L + ((xh - p) / (xh - xl)) * pw,
    Y = p => T + ((p - yl) / (yh - yl)) * ph,
    on = new Set(hl || []),
    xr = spById.get(sp.x.ref),
    yr = spById.get(sp.y.ref);
  let o = `<defs><clipPath id="clip2d"><rect x="${L}" y="${T}" width="${pw}" height="${ph}"/></clipPath></defs><rect x="${L}" y="${T}" width="${pw}" height="${ph}" fill="none" stroke="var(--line)"/>`;
  if (xr) {
    const tr = trace(xr, xh, xl, Math.round(pw)),
      m = Math.max(tr.max, gmax(xr) * 0.03, 1e-15);
    let d = '';
    tr.xs.forEach(
      (x, k) =>
        (d +=
          (k ? 'L' : 'M') + X(x).toFixed(1) + ' ' + (T - 3 - Math.min(1, tr.ys[k] / m) * (T - 8)).toFixed(1))
    );
    o += `<path d="${d}" fill="none" stroke="var(--trace)" stroke-width="1.1"/>`;
  }
  if (yr) {
    const tr = trace(yr, yh, yl, Math.round(ph)),
      m = Math.max(tr.max, gmax(yr) * 0.03, 1e-15);
    let d = '';
    tr.xs.forEach(
      (y, k) =>
        (d +=
          (k ? 'L' : 'M') + (L - 3 - Math.min(1, tr.ys[k] / m) * (L - 8)).toFixed(1) + ' ' + Y(y).toFixed(1))
    );
    o += `<path d="${d}" fill="none" stroke="var(--trace)" stroke-width="1.1"/>`;
  }
  const sym =
    sp.x.nucleus === sp.y.nucleus && ['COSY', 'TOCSY', 'NOESY', 'ROESY'].includes(sp.type.toUpperCase());
  let pk = sp.peaks.map(p => ({ ...p }));
  if (sym && sp.symmetric !== false)
    pk = pk.concat(sp.peaks.map(p => ({ ...p, x: p.y, y: p.x, mirror: true })));
  let g = `<g clip-path="url(#clip2d)">`;
  if (sym) {
    g += `<line x1="${X(Math.max(xh, yh))}" y1="${Y(Math.max(xh, yh))}" x2="${X(Math.min(xl, yl))}" y2="${Y(Math.min(xl, yl))}" stroke="var(--line)" stroke-dasharray="4 4"/>`;
    for (const p of xr?.peaks || []) g += blob(X(p.ppm), Y(p.ppm), 'var(--muted)', false);
  }
  let guides = '',
    labels = '';
  const placed = [];
  for (const p of pk) {
    const hot = on.has(p.id),
      cx = X(p.x),
      cy = Y(p.y);
    if (hot) {
      guides += `<path class="pop" d="M${cx} ${T}V${cy}H${L}" fill="none" stroke="var(--hot)" stroke-width="1" stroke-dasharray="3 3"/>`;
      if (!hidden && !p.mirror && cx > L && cx < L + pw && cy > T && cy < T + ph) {
        const txt = (pick(p.label) || `${p.x} / ${p.y}`) + (p.expected ? ' *' : ''),
          w = labelWidth(txt, 12.5);
        let best = null;
        for (const [dx, dy] of [
          [1, -1],
          [-1, -1],
          [1, 1],
          [-1, 1],
        ]) {
          const x0 = dx > 0 ? cx + 12 : cx - 12 - w,
            y0 = dy < 0 ? cy - 22 : cy + 9,
            r = [x0, y0, x0 + w, y0 + 14];
          if (
            x0 < L + 2 ||
            x0 + w > L + pw - 2 ||
            y0 < T + 2 ||
            y0 + 14 > T + ph - 2 ||
            placed.some(q => r[0] < q[2] && r[2] > q[0] && r[1] < q[3] && r[3] > q[1])
          )
            continue;
          best = r;
          break;
        }
        if (best) {
          placed.push(best);
          labels += `<text class="plot-label" x="${best[0]}" y="${best[1] + 12}" font-size="12.5" font-weight="700" style="fill:var(--hot)">${esc(txt)}</text>`;
        }
      }
    }
    g += blob(
      cx,
      cy,
      hot ? 'var(--hot)' : p.expected ? 'var(--muted)' : 'var(--trace)',
      p.weak || p.expected,
      hot,
      p.expected
    );
  }
  o += g + guides + `</g>` + labels + axisX(xh, xl, X, T + ph, `F2 δ(${nuc(sp.x.nucleus)}) / ppm`, W);
  const t = ticks(yh, yl, Math.min(8, Math.max(3, Math.floor(ph / 38))));
  for (const v of t.out)
    o += `<line x1="${L + pw}" x2="${L + pw + 5}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--ink)"/><text class="mono" x="${L + pw + 8}" y="${Y(v) + 4}" font-size="11">${v.toFixed(t.dec)}</text>`;
  o += `<text x="${W - 2}" y="${T - 10}" font-size="11.5" text-anchor="end" style="fill:var(--muted)">F1 δ(${esc(nuc(sp.y.nucleus))})</text><text x="${L + 4}" y="${T + ph + 34}" font-size="12" font-weight="700" style="fill:var(--muted)">${esc(sp.type)}</text>`;
  return { vb: `0 0 ${W} ${H}`, inner: o };
}
function blob(cx, cy, col, weak, hot, predicted) {
  let o = '';
  for (const s of weak ? [1] : [1, 0.62, 0.28])
    o += `<ellipse cx="${cx}" cy="${cy}" rx="${7.5 * s}" ry="${5.5 * s}" fill="none" stroke="${col}" stroke-width="${hot ? 2 : 1.2}"${predicted ? ' stroke-dasharray="2.5 2"' : ''}/>`;
  return hot ? `<g class="pulse">${o}</g>` : o;
}

/* ---------- structure ---------- */
function drawMol() {
  const m = SPEC.molecule,
    box = $('#mol');
  const visible = m && (!usesReveal || state().atoms.size > 0);
  box.parentElement.hidden = !visible;
  if (!visible) {
    box.replaceChildren();
    $('#legend').replaceChildren();
    return;
  }
  const W = Math.max(240, box.clientWidth - 12),
    H = Math.max(120, box.clientHeight - 4),
    s = stepNow(),
    st = state();
  const visibleAtoms = usesReveal ? m.atoms.filter(a => st.atoms.has(a.id)) : m.atoms;
  const xs = visibleAtoms.map(a => a.x),
    ys = visibleAtoms.map(a => a.y),
    x0 = Math.min(...xs),
    x1 = Math.max(...xs),
    y0 = Math.min(...ys),
    y1 = Math.max(...ys);
  const sc = Math.min((W - 80) / (x1 - x0 || 1), (H - 58) / (y1 - y0 || 1), 62),
    fs = Math.max(11.5, Math.min(15, sc * 0.3)),
    P = a => [W / 2 + (a.x - (x0 + x1) / 2) * sc, H / 2 - 2 + (a.y - (y0 + y1) / 2) * sc];
  const A = Object.fromEntries(m.atoms.map(a => [a.id, a])),
    shown = id => !usesReveal || st.atoms.has(id),
    isNew = id => usesReveal && (s.reveal?.atoms || []).includes(id);
  const lbl = a => a.label ?? (a.el && a.el !== 'C' ? a.el : '');
  let o = `<defs>${Object.keys(KINDS)
    .map(
      k =>
        `<marker id="ah-${k}" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0 0L10 5L0 10z" fill="var(--k-${k})"/></marker>`
    )
    .join('')}</defs>`;
  for (const b of m.bonds || []) {
    if (!shown(b.a) || !shown(b.b) || (usesReveal && b.id && !st.bonds.has(b.id))) continue;
    const [ax, ay] = P(A[b.a]),
      [bx, by] = P(A[b.b]),
      len = Math.hypot(bx - ax, by - ay),
      ux = (bx - ax) / len,
      uy = (by - ay) / len;
    const ga = lbl(A[b.a]) ? ((6 + 4.2 * lbl(A[b.a]).length) * fs) / 15 : 0,
      gb = lbl(A[b.b]) ? ((6 + 4.2 * lbl(A[b.b]).length) * fs) / 15 : 0;
    const fresh = isNew(b.a) || isNew(b.b) || (s.reveal?.bonds || []).includes(b.id);
    for (const off of b.order === 2 ? [-2.6, 2.6] : b.order === 3 ? [-4, 0, 4] : [0])
      o += `<line${fresh ? ' class="pop"' : ''} x1="${ax + ux * ga - uy * off}" y1="${ay + uy * ga + ux * off}" x2="${bx - ux * gb - uy * off}" y2="${by - uy * gb + ux * off}" stroke="${fresh ? 'var(--hot)' : 'var(--ink)'}" stroke-width="1.7" stroke-linecap="round"/>`;
  }
  const hot = new Set(s.atoms || []);
  let atomNumbers = '';
  for (const a of m.atoms) {
    if (!shown(a.id)) continue;
    const [x, y] = P(a),
      t = lbl(a);
    o += `<g${isNew(a.id) ? ' class="pop"' : ''}>`;
    if (hot.has(a.id))
      o += `<circle class="pulse" cx="${x}" cy="${y}" r="${(Math.max(15, 8 + 4.4 * t.length) * fs) / 15}" fill="var(--hot-soft)" stroke="var(--hot)" stroke-width="1.6"/>`;
    if (t)
      o += `<text x="${x}" y="${y + fs / 3}" font-size="${fs}" font-weight="600" text-anchor="middle">${esc(t).replace(/(\d+)/g, '<tspan dy="4" font-size="' + fs * 0.7 + '">$1</tspan><tspan dy="-4" font-size="0"> </tspan>')}</text>`;
    if (a.num != null && a.numAt)
      atomNumbers += `<text class="mono plot-label" x="${x + a.numAt[0]}" y="${y + a.numAt[1] + 3.5}" font-size="11" text-anchor="middle" style="fill:var(--muted)">${esc(a.num)}</text>`;
    else if (a.num != null)
      atomNumbers += `<text class="mono" x="${x}" y="${y + (a.numBelow ? (hot.has(a.id) ? 32 : 25) : hot.has(a.id) ? -22 : -14)}" font-size="10.5" text-anchor="middle" style="fill:var(--muted)">${esc(a.num)}</text>`;
    o += `</g>`;
  }
  const kinds = new Set();
  (s.arrows || []).forEach((ar, k) => {
    if (!shown(ar.from) || !shown(ar.to) || !Object.hasOwn(KINDS, ar.kind)) return;
    const kind = ar.kind;
    kinds.add(kind);
    const [ax, ay] = P(A[ar.from]),
      [bx, by] = P(A[ar.to]),
      len = Math.hypot(bx - ax, by - ay) || 1,
      ux = (bx - ax) / len,
      uy = (by - ay) / len,
      sg = ar.bend ?? (k % 2 ? 1 : -1),
      h = Math.min(46, 18 + len * 0.22) * sg;
    const sx = ax + ux * 14 - uy * h * 0.3,
      sy = ay + uy * 14 + ux * h * 0.3,
      ex = bx - ux * 14 - uy * h * 0.3,
      ey = by - uy * 14 + ux * h * 0.3;
    o += `<path class="draw" pathLength="1" d="M${sx} ${sy}Q${(ax + bx) / 2 - uy * h * 1.45} ${(ay + by) / 2 + ux * h * 1.45} ${ex} ${ey}" fill="none" stroke="var(--k-${kind})" stroke-width="2" marker-end="url(#ah-${kind})"${kind === 'cosy' || kind === 'noe' ? ` marker-start="url(#ah-${kind})"` : ''}/>`;
  });
  box.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${tr('已推出的结构', 'Structure so far')}">${o}${atomNumbers}</svg>`;
  const LG = {
    cosy: { zh: 'COSY：H–H 偶合', en: 'COSY: H–H coupling' },
    hsqc: { zh: 'HSQC：H 直接连 C', en: 'HSQC: one-bond H–C' },
    hmbc: { zh: 'HMBC：H→C，2–3 键', en: 'HMBC: H→C, 2–3 bonds' },
    noe: { zh: 'NOE：空间接近', en: 'NOE: close in space' },
  };
  $('#legend').innerHTML = [...kinds]
    .map(k => `<span class="inl"><i style="border-color:var(--k-${k})"></i>${bi(LG[k])}</span>`)
    .join('');
}

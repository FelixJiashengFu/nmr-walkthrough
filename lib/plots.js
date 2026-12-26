/* ---------- 1D / 2D / IR / MS / QM line shapes & interactive canvas ---------- */
const SPLIT = { d: 1, t: 2, q: 3, p: 4, quint: 4, sext: 5, sept: 6 };
const binom = (n, k) => {
  let r = 1;
  for (let i = 1; i <= k; i++) r = (r * (n - k + i)) / i;
  return r;
};
const cache = new WeakMap();
let showRawTrace = true,
  showOverlayImg = false,
  showJTree = true,
  liveMhz = null,
  rulerDrag = null,
  hoverAtom = null;

function decodeQ16(tr) {
  if (!tr) return null;
  if (Array.isArray(tr.xs) && Array.isArray(tr.ys)) return tr;
  if (!tr.q16) return null;
  if (tr._decoded) return tr._decoded;
  const bin = atob(tr.q16);
  const bytes = new Uint8Array(bin.length);
  for (let k = 0; k < bin.length; k++) bytes[k] = bin.charCodeAt(k);
  const u16 = new Uint16Array(bytes.buffer);
  const m = Math.floor(u16.length / 2);
  const xs = new Array(m),
    ys = new Array(m);
  const xSpan = tr.xHi - tr.xLo,
    ySpan = tr.yMax - tr.yMin;
  for (let k = 0; k < m; k++) {
    xs[k] = tr.xHi - (u16[k * 2] / 65535) * xSpan;
    ys[k] = tr.yMin + (u16[k * 2 + 1] / 65535) * ySpan;
  }
  return (tr._decoded = { xs, ys });
}

/* ---------- Exact 2nd-order QM spin-1/2 diagonalizer (N <= 6, zero-dep) ---------- */
function jacobiSym(A) {
  const n = A.length;
  const M = A.map(r => Float64Array.from(r));
  const V = Array.from({ length: n }, (_, k) => {
    const row = new Float64Array(n);
    row[k] = 1;
    return row;
  });
  if (n <= 1) return { values: n ? [M[0][0]] : [], vectors: V };
  for (let it = 0; it < 60 * n * n; it++) {
    let p = 0,
      q = 1,
      mx = 0;
    for (let r = 0; r < n; r++)
      for (let c = r + 1; c < n; c++) {
        const v = Math.abs(M[r][c]);
        if (v > mx) {
          mx = v;
          p = r;
          q = c;
        }
      }
    if (mx < 1e-10) break;
    const diff = M[q][q] - M[p][p];
    let t;
    if (Math.abs(M[p][q]) < Math.abs(diff) * 1e-30) t = M[p][q] / diff;
    else {
      const phi = diff / (2 * M[p][q]);
      t = 1 / (Math.abs(phi) + Math.sqrt(phi * phi + 1));
      if (phi < 0) t = -t;
    }
    const c = 1 / Math.sqrt(1 + t * t),
      s = t * c,
      tau = s / (1 + c),
      h = M[p][q];
    M[p][q] = M[q][p] = 0;
    M[p][p] -= t * h;
    M[q][q] += t * h;
    for (let r = 0; r < n; r++) {
      if (r === p || r === q) continue;
      const mp = M[r][p],
        mq = M[r][q];
      M[r][p] = M[p][r] = mp - s * (mq + tau * mp);
      M[r][q] = M[q][r] = mq + s * (mp - tau * mq);
    }
    for (let r = 0; r < n; r++) {
      const vp = V[r][p],
        vq = V[r][q];
      V[r][p] = vp - s * (vq + tau * vp);
      V[r][q] = vq + s * (vp - tau * vq);
    }
  }
  return { values: Array.from({ length: n }, (_, k) => M[k][k]), vectors: V };
}
function simQM(sys, mhz) {
  const N = sys.spins.length;
  const freqs = sys.spins.map(s => (typeof s === 'number' ? s : s.ppm) * mhz);
  const J = Array.from({ length: N }, () => new Float64Array(N));
  for (const c of sys.couplings || []) {
    const [a, b, v] = Array.isArray(c) ? c : [c.a, c.b, c.J];
    if (a >= 0 && b >= 0 && a < N && b < N && a !== b) J[a][b] = J[b][a] = +v;
  }
  const byK = Array.from({ length: N + 1 }, () => []);
  for (let s = 0; s < 1 << N; s++) {
    let k = 0;
    for (let b = 0; b < N; b++) if ((s >> b) & 1) k++;
    byK[k].push(s);
  }
  const blocks = byK.map(st => {
    const m = st.length,
      H = Array.from({ length: m }, () => new Float64Array(m)),
      idx = new Map(st.map((s, k) => [s, k]));
    for (let r = 0; r < m; r++) {
      const s = st[r];
      let diag = 0;
      for (let a = 0; a < N; a++) {
        const ma = (s >> a) & 1 ? 0.5 : -0.5;
        diag += freqs[a] * ma;
        for (let b = a + 1; b < N; b++) {
          const mb = (s >> b) & 1 ? 0.5 : -0.5;
          diag += J[a][b] * ma * mb;
          if (ma !== mb && J[a][b]) {
            const c = idx.get(s ^ (1 << a) ^ (1 << b));
            if (c !== undefined) H[r][c] += 0.5 * J[a][b];
          }
        }
      }
      H[r][r] = diag;
    }
    return { st, ...jacobiSym(H) };
  });
  const out = [];
  let sum = 0;
  for (let k = 0; k < N; k++) {
    const lo = blocks[k],
      hi = blocks[k + 1],
      flips = [];
    for (let a = 0; a < lo.st.length; a++)
      for (let b = 0; b < hi.st.length; b++) {
        const d = lo.st[a] ^ hi.st[b];
        if (d && (d & (d - 1)) === 0) flips.push([a, b]);
      }
    for (let p = 0; p < lo.values.length; p++)
      for (let q = 0; q < hi.values.length; q++) {
        let amp = 0;
        for (const [a, b] of flips) amp += lo.vectors[a][p] * hi.vectors[b][q];
        const w = amp * amp;
        if (w > 1e-4) {
          sum += w;
          out.push({ ppm: (hi.values[q] - lo.values[p]) / mhz, w });
        }
      }
  }
  const g = (sys.lw || 1.1) / mhz / 2;
  return out.map(l => ({ ppm: l.ppm, a: ((l.w / (sum || 1)) * N * (1.1 / 400 / 2)) / g, g, phase: 1, id: '__qm__' }));
}

function activeMhz(sp) {
  return sp.spinSystem && liveMhz ? liveMhz : sp.mhz || (sp.nucleus === '1H' ? 400 : 100);
}

function lines(sp) {
  const mhz = activeMhz(sp);
  const hit = cache.get(sp);
  if (hit && hit.mhz === mhz) return hit.lines;
  const out = [];
  if (sp.spinSystem && sp.spinSystem.spins?.length >= 2 && sp.spinSystem.spins.length <= 6) {
    out.push(...simQM(sp.spinSystem, mhz));
  }
  for (const p of sp.peaks) {
    if (sp.spinSystem && p.qmMember) continue;
    const phase = p.phase === -1 ? -1 : 1;
    if (Array.isArray(p.span)) {
      const [hi, lo] = p.span,
        k = 24,
        step = (hi - lo) / k,
        g = Math.max(step * 1.2, 0.6 / mhz),
        area = (p.nH ?? p.intensity ?? 1) / k;
      for (let j = 0; j < k; j++)
        out.push({ ppm: lo + step * (j + 0.5), a: (phase * area * (1.1 / 400 / 2)) / g, g, phase, id: p.id });
      continue;
    }
    const toks = String(p.mult || 's').match(/sext|sept|quint|br|[sdtqpm]/g) || ['s'];
    const J = [].concat(p.J ?? []);
    const groups = toks.filter(t => SPLIT[t]);
    const resolved =
      (sp.mhz || liveMhz) && groups.length === J.length && toks.join('') === (p.mult || 's').replace(/\s/g, '');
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
      out.push({ ppm: p.ppm + l.o / mhz, a: (phase * area * l.w * (1.1 / 400 / 2)) / g, g, phase, id: p.id });
  }
  cache.set(sp, { mhz, lines: out });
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
  let max = 0,
    min = 0;
  const ys = xs.map(x => {
    let y = 0;
    for (const l of L) {
      const d = x - l.ppm;
      y += (l.a * l.g * l.g) / (d * d + l.g * l.g);
    }
    if (y > max) max = y;
    if (y < min) min = y;
    return y;
  });
  return { xs, ys, max, min };
}
function gmax(sp) {
  const all = lines(sp),
    entry = cache.get(sp);
  return (entry.max ??= all.reduce((max, l) => Math.max(max, Math.abs(valAt(sp, l.ppm))), 0));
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
  const raw = Math.abs(hi - lo) / target,
    p = 10 ** Math.floor(Math.log10(raw || 1)),
    m = raw / p,
    st = (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * p,
    out = [];
  const dec = Math.max(0, Math.min(10, -Math.floor(Math.log10(st) + 1e-9)));
  const minV = Math.min(hi, lo),
    maxV = Math.max(hi, lo);
  const start = Math.ceil(minV / st - 1e-9);
  for (let k = 0; k < target * 3; k++) {
    const v = (start + k) * st;
    if (v > maxV + st * 1e-8) break;
    out.push(+v.toFixed(dec));
  }
  return { out, dec };
}
const decimal = (value, min) =>
  value.toFixed(Math.max(min, Math.min(8, (String(value).split('.')[1] || '').length)));
function shiftText(p, digits) {
  if (p.wn !== undefined) return decimal(p.wn, 0) + ' cm⁻¹';
  if (p.mz !== undefined) return 'm/z ' + decimal(p.mz, 2);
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
  if (sp.kind === 'ms') {
    const r = step.zoom || sp.range;
    return { sp, x: [Math.min(...r), Math.max(...r)] };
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
    SPEC.spectra.find(sp => (!sp.kind || sp.kind === '1d') && sp.nucleus === '1H') ||
    SPEC.spectra.find(sp => !sp.kind || sp.kind === '1d');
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
  const html =
    sp.kind === '2d'
      ? draw2d(W, H, hl)
      : sp.kind === 'ir'
        ? drawIR(W, H, hl)
        : sp.kind === 'ms'
          ? drawMS(W, H, hl)
          : draw1d(W, H, hl);
  const name = [
    spName(sp),
    ...sp.peaks
      .filter(p => (!hidden || sp.kind !== '2d') && hl?.includes(p.id))
      .map(p => (sp.kind === '2d' ? `${p.x} / ${p.y}` : shiftText(p, 1) + (sp.kind ? '' : ' ppm'))),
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

/* ---------- Automatic SVG Splitting Tree (J-Tree) for zoomed 1H multiplets ---------- */
function drawSplittingTree(p, sp, X, tTop) {
  const mhz = activeMhz(sp);
  if (!mhz || !p.J?.length || !p.mult || Array.isArray(p.span)) return '';
  const toks = String(p.mult).match(/sext|sept|quint|[dtqp]/g) || [];
  if (!toks.length || toks.length !== p.J.length || toks.length > 3) return '';
  const topY = tTop + 4;
  const levelH = 14;
  let nodes = [p.ppm];
  let svg = `<g class="jtree" opacity="0.9">`;
  for (let lv = 0; lv < toks.length; lv++) {
    const n = SPLIT[toks[lv]];
    const jHz = p.J[lv];
    const jPpm = jHz / mhz;
    const y0 = topY + lv * levelH;
    const y1 = y0 + levelH - 2;
    const next = [];
    for (const c of nodes) {
      for (let k = 0; k <= n; k++) {
        const nx = c + (k - n / 2) * jPpm;
        svg += `<line x1="${X(c).toFixed(1)}" y1="${y0}" x2="${X(nx).toFixed(1)}" y2="${y1}" stroke="var(--k-cosy)" stroke-width="1.15"/>`;
        next.push(nx);
      }
    }
    const labelX = Math.max(...next.map(X)) + 6;
    svg += `<text class="mono plot-label" x="${labelX.toFixed(1)}" y="${(y0 + y1) / 2 + 3}" font-size="10" style="fill:var(--k-cosy)">J=${jHz} Hz</text>`;
    nodes = next;
  }
  return svg + `</g>`;
}

function draw1d(W, H, hl) {
  const {
    sp,
    x: [hi, lo],
  } = cur;
  const hasNeg = sp.peaks.some(p => p.phase === -1);
  const l = 24,
    r = 24,
    t = Math.min(88, H * 0.27),
    b = 42,
    X = p => l + ((hi - p) / (hi - lo)) * (W - l - r);
  const plotH = H - b - t;
  const base = hasNeg ? t + plotH * 0.56 : H - b;
  const tr = trace(sp, hi, lo, Math.round(W * 1.6));
  const absMax = Math.max(tr.max, Math.abs(tr.min), gmax(sp) * 0.03, 1e-15);
  const upScale = hasNeg ? plotH * 0.52 : plotH * 0.96;
  const dnScale = hasNeg ? plotH * 0.38 : 0;
  const Y = v => (v >= 0 ? base - (v / absMax) * upScale : base - (v / absMax) * dnScale);
  const as = state().assign,
    on = new Set(hl || []),
    challengeMode = !!(hidden && steps[i].challenge?.type === 'pick-peak');
  let o = '',
    lab = '';
  // Optional calibrated original spectrum screenshot underlay.
  if (showOverlayImg && sp.overlayImage?.src) {
    o += `<image href="${esc(sp.overlayImage.src)}" x="${l}" y="${t}" width="${W - l - r}" height="${H - b - t}" preserveAspectRatio="none" opacity="0.34"/>`;
  }
  const labs = [];
  const visibleHot = [];
  for (const p of [...sp.peaks].sort((a, b) => b.ppm - a.ppm)) {
    const ls = lines(sp).filter(q => q.id === p.id);
    if (!ls.length && !p.qmMember) continue;
    const pmax = ls.length ? Math.max(...ls.map(q => q.ppm + 3 * q.g)) : p.ppm + 0.05;
    const pmin = ls.length ? Math.min(...ls.map(q => q.ppm - 3 * q.g)) : p.ppm - 0.05;
    if (pmin > hi || pmax < lo) continue;
    const cx = X(p.ppm);
    const extremeY = ls.length
      ? p.phase === -1
        ? Math.min(H - b - 4, Y(Math.min(...ls.map(q => valAt(sp, q.ppm)))))
        : Math.max(t - 6, Y(Math.max(...ls.map(q => valAt(sp, q.ppm)))))
      : base - 30;
    const hot = on.has(p.id) && !challengeMode;
    const x1 = Math.min(X(pmax), cx - 10),
      x2 = Math.max(X(pmin), cx + 10);
    if (hot) {
      visibleHot.push(p);
      o += `<rect class="pop" x="${x1}" y="${t - 8}" width="${x2 - x1}" height="${H - b - t + 8}" rx="4" fill="var(--hot-soft)"/>`;
    }
    // Transparent hit zone for hover linking & interactive pick-peak challenges.
    o += `<rect class="peak-hit" data-peak-id="${esc(p.id)}" x="${x1}" y="${t - 4}" width="${Math.max(18, x2 - x1)}" height="${H - b - t + 4}" fill="transparent"/>`;

    const assignment = pick(as[p.id])
      .replace(/[_^]\{([^}]+)\}/g, '$1')
      .replace(/\*\*/g, '');
    if ((hot || assignment) && cx >= l && cx <= W - r) {
      const delta = 'δ ' + shiftText(p, sp.nucleus === '1H' ? 2 : 1);
      const info = [assignment, delta, p.mult, p.nH ? p.nH + 'H' : ''].filter(Boolean);
      const txt = hot ? (W < 540 ? delta : info.join(' · ')) : assignment;
      labs.push({ cx, top: p.phase === -1 ? base - 8 : extremeY, txt, hot, w: labelWidth(txt, hot ? 13 : 12), phase: p.phase });
    }
  }
  const lanes = Array.from({ length: Math.max(1, Math.floor((t - 6) / 17)) }, () => []);
  for (const a of labs.sort((a, b) => Number(b.hot) - Number(a.hot))) {
    if (a.w > W - 16) continue;
    const x = Math.min(W - 8 - a.w / 2, Math.max(8 + a.w / 2, a.cx));
    const row = lanes.findIndex(lane => lane.every(b => Math.abs(b.x - x) > (b.w + a.w) / 2 + 8));
    if (row < 0) continue;
    lanes[row].push({ x, w: a.w });
    const ty = 15 + row * 17,
      color = a.hot ? 'var(--hot)' : a.phase === -1 ? 'var(--neg)' : 'var(--ok)';
    lab += `<path d="M${x} ${ty + 4} L${a.cx} ${Math.max(ty + 6, a.top - 4)}" stroke="${color}" opacity=".4" stroke-dasharray="2 3"/>
      <text x="${x}" y="${ty}" font-size="${a.hot ? 13 : 12}" font-weight="650" text-anchor="middle" class="plot-label" style="fill:${color}">${esc(a.txt)}</text>`;
  }

  // Optional real LTTB experimental trace vs schematic trace.
  const raw = showRawTrace && sp.trace ? decodeQ16(sp.trace) : null;
  if (raw && raw.xs.length) {
    let rMax = 0;
    for (let k = 0; k < raw.xs.length; k++)
      if (raw.xs[k] <= hi && raw.xs[k] >= lo) rMax = Math.max(rMax, Math.abs(raw.ys[k]));
    rMax = rMax || 1;
    let rd = '',
      started = false;
    for (let k = 0; k < raw.xs.length; k++) {
      if (raw.xs[k] > hi || raw.xs[k] < lo) continue;
      const py = base - (raw.ys[k] / rMax) * upScale;
      rd += (started ? 'L' : 'M') + X(raw.xs[k]).toFixed(1) + ' ' + Math.max(t - 8, Math.min(H - b, py)).toFixed(1);
      started = true;
    }
    if (rd) o += `<path d="${rd}" fill="none" stroke="var(--trace)" stroke-width="1.45" stroke-linejoin="round"/>`;
  } else {
    let d = '';
    tr.xs.forEach(
      (x, k) =>
        (d +=
          (k ? 'L' : 'M') +
          X(x).toFixed(1) +
          ' ' +
          Math.max(t - 10, Math.min(H - b - 2, Y(tr.ys[k]))).toFixed(1))
    );
    if (hasNeg) {
      o += `<line x1="${l}" x2="${W - r}" y1="${base}" y2="${base}" stroke="var(--line)" stroke-dasharray="3 3"/>`;
      o += `<path d="${d}" fill="none" stroke="var(--trace)" stroke-width="1.5" stroke-linejoin="round"/>`;
      o += `<text x="${l + 4}" y="${t + 12}" font-size="10.5" style="fill:var(--muted)">↑ CH / CH₃</text><text x="${l + 4}" y="${H - b - 6}" font-size="10.5" style="fill:var(--neg)">↓ CH₂</text>`;
    } else {
      o += `<path d="${d}L${X(tr.xs.at(-1)).toFixed(1)} ${base}L${X(tr.xs[0]).toFixed(1)} ${base}Z" fill="var(--trace-fill)" stroke="none"/><path d="${d}" fill="none" stroke="var(--trace)" stroke-width="1.5" stroke-linejoin="round"/>`;
    }
  }

  // Splitting tree when zoomed tightly onto a single resolved 1H multiplet.
  if (showJTree && !peek && visibleHot.length === 1 && sp.nucleus === '1H' && hi - lo <= 1.2) {
    o += drawSplittingTree(visibleHot[0], sp, X, t);
  }

  // Interactive J-Ruler overlay in peek mode.
  if (peek && rulerDrag && rulerDrag.spId === sp.id) {
    const xA = X(rulerDrag.p1),
      xB = X(rulerDrag.p2);
    const dPpm = Math.abs(rulerDrag.p1 - rulerDrag.p2);
    const mhz = activeMhz(sp);
    const dHz = dPpm * mhz;
    const mid = (xA + xB) / 2;
    o += `<g class="jruler">
      <line x1="${xA}" x2="${xA}" y1="${t}" y2="${H - b}" stroke="var(--k-cosy)" stroke-width="1.3" stroke-dasharray="3 2"/>
      <line x1="${xB}" x2="${xB}" y1="${t}" y2="${H - b}" stroke="var(--k-cosy)" stroke-width="1.3" stroke-dasharray="3 2"/>
      <line x1="${xA}" x2="${xB}" y1="${t + 26}" y2="${t + 26}" stroke="var(--k-cosy)" stroke-width="2"/>
      <text class="mono plot-label" x="${mid}" y="${t + 20}" font-size="11.5" font-weight="700" text-anchor="middle" style="fill:var(--k-cosy)">Δδ ${dPpm.toFixed(3)} ppm · J = ${dHz.toFixed(1)} Hz</text>
    </g>`;
  }

  o += lab + axisX(hi, lo, X, H - b, `δ(${nuc(sp.nucleus)}) / ppm`, W);
  return { vb: `0 0 ${W} ${H}`, inner: o };
}

/* ---------- IR (cm^-1 transmittance) & HRMS (m/z stick) Renderers ---------- */
function drawIR(W, H, hl) {
  const {
    sp,
    x: [hi, lo],
  } = cur;
  const l = 28,
    r = 24,
    t = 42,
    b = 42,
    X = v => l + ((hi - v) / (hi - lo)) * (W - l - r),
    topLine = t + 8,
    bot = H - b - 6;
  const on = new Set(hl || []);
  const n = Math.round(W * 1.4);
  let d = '';
  for (let k = 0; k <= n; k++) {
    const w = lo + ((hi - lo) * k) / n;
    let abs = 0;
    for (const p of sp.peaks) {
      const bw = p.lw || (p.broad ? 140 : 32);
      const inten = p.intensity ?? 0.7;
      const diff = (w - p.wn) / bw;
      abs += inten / (1 + diff * diff);
    }
    const T = Math.exp(-Math.min(3.5, abs * 1.8));
    const y = bot - T * (bot - topLine);
    d += (k ? 'L' : 'M') + X(w).toFixed(1) + ' ' + y.toFixed(1);
  }
  let o = `<line x1="${l}" x2="${W - r}" y1="${topLine}" y2="${topLine}" stroke="var(--line)" stroke-dasharray="3 3"/>`;
  for (const p of sp.peaks) {
    if (p.wn > hi || p.wn < lo) continue;
    const cx = X(p.wn),
      hot = on.has(p.id);
    if (hot) o += `<rect class="pop" x="${cx - 14}" y="${topLine}" width="28" height="${bot - topLine}" rx="4" fill="var(--hot-soft)"/>`;
    if (hot || p.note) {
      o += `<text class="mono plot-label" x="${cx}" y="${topLine - 8}" font-size="11.5" font-weight="650" text-anchor="middle" style="fill:${hot ? 'var(--hot)' : 'var(--muted)'}">${esc(Math.round(p.wn) + (p.note ? ' ' + p.note : ''))}</text>`;
    }
  }
  o += `<path d="${d}" fill="none" stroke="var(--trace)" stroke-width="1.6"/>` + axisX(hi, lo, X, H - b, 'ν̃ / cm⁻¹ (IR)', W);
  return { vb: `0 0 ${W} ${H}`, inner: o };
}

function drawMS(W, H, hl) {
  const {
    sp,
    x: [lo, hi],
  } = cur;
  const l = 34,
    r = 24,
    t = 44,
    b = 42,
    X = v => l + ((v - lo) / (hi - lo)) * (W - l - r),
    base = H - b;
  const on = new Set(hl || []);
  const maxI = Math.max(...sp.peaks.map(p => p.intensity ?? 100), 1);
  let o = '';
  for (const p of sp.peaks) {
    if (p.mz < lo || p.mz > hi) continue;
    const cx = X(p.mz),
      h = ((p.intensity ?? 100) / maxI) * (base - t - 8),
      y = base - h,
      hot = on.has(p.id);
    if (hot) o += `<rect class="pop" x="${cx - 10}" y="${t}" width="20" height="${base - t}" rx="4" fill="var(--hot-soft)"/>`;
    o += `<line x1="${cx}" x2="${cx}" y1="${base}" y2="${y}" stroke="${hot ? 'var(--hot)' : 'var(--trace)'}" stroke-width="${hot ? 2.6 : 1.8}"/>`;
    if (hot || (p.intensity ?? 100) >= maxI * 0.2) {
      const lbl = p.adduct ? `${p.adduct} ${p.mz}` : String(p.mz);
      o += `<text class="mono plot-label" x="${cx}" y="${y - 6}" font-size="11.5" font-weight="${hot ? 700 : 500}" text-anchor="middle" style="fill:${hot ? 'var(--hot)' : 'var(--ink)'}">${esc(lbl)}</text>`;
    }
  }
  o += axisX(lo, hi, X, base, 'm/z (HRMS)', W);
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
          (k ? 'L' : 'M') + X(x).toFixed(1) + ' ' + (T - 3 - Math.min(1, Math.abs(tr.ys[k]) / m) * (T - 8)).toFixed(1))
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
          (k ? 'L' : 'M') + (L - 3 - Math.min(1, Math.abs(tr.ys[k]) / m) * (L - 8)).toFixed(1) + ' ' + Y(y).toFixed(1))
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
    const col = hot ? 'var(--hot)' : p.expected ? 'var(--muted)' : p.phase === -1 ? 'var(--neg)' : 'var(--trace)';
    g += `<g data-peak-id="${esc(p.id)}">` + blob(cx, cy, col, p.weak || p.expected, hot, p.expected) + `</g>`;
  }
  o += g + guides + `</g>` + labels + axisX(xh, xl, X, T + ph, `F2 δ(${nuc(sp.x.nucleus)}) / ppm`, W);
  const t = ticks(yh, yl, Math.min(8, Math.max(3, Math.floor(ph / 38))));
  for (const v of t.out)
    o += `<line x1="${L + pw}" x2="${L + pw + 5}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--ink)"/><text class="mono" x="${L + pw + 8}" y="${Y(v) + 4}" font-size="11">${v.toFixed(t.dec)}</text>`;
  const hasPhase2d = sp.peaks.some(p => p.phase === -1);
  o += `<text x="${W - 2}" y="${T - 10}" font-size="11.5" text-anchor="end" style="fill:var(--muted)">F1 δ(${esc(nuc(sp.y.nucleus))})</text><text x="${L + 4}" y="${T + ph + 34}" font-size="12" font-weight="700" style="fill:var(--muted)">${esc(sp.type)}${hasPhase2d ? ' (CH/CH₃ · CH₂)' : ''}</text>`;
  return { vb: `0 0 ${W} ${H}`, inner: o };
}
function blob(cx, cy, col, weak, hot, predicted) {
  let o = '';
  for (const s of weak ? [1] : [1, 0.62, 0.28])
    o += `<ellipse cx="${cx}" cy="${cy}" rx="${7.5 * s}" ry="${5.5 * s}" fill="none" stroke="${col}" stroke-width="${hot ? 2 : 1.2}"${predicted ? ' stroke-dasharray="2.5 2"' : ''}/>`;
  return hot ? `<g class="pulse">${o}</g>` : o;
}

/* ---------- structure (with wedge/dash/wavy stereobonds & click targets) ---------- */
function drawBondSvg(x1, y1, x2, y2, ux, uy, b, col, cls) {
  if (b.stereo === 'up') {
    const hw = 4.2;
    return `<polygon${cls} points="${x1.toFixed(1)},${y1.toFixed(1)} ${(x2 - uy * hw).toFixed(1)},${(y2 + ux * hw).toFixed(1)} ${(x2 + uy * hw).toFixed(1)},${(y2 - ux * hw).toFixed(1)}" fill="${col}"/>`;
  }
  if (b.stereo === 'down') {
    let o = `<g${cls}>`;
    for (let k = 1; k <= 5; k++) {
      const f = k / 5,
        hw = 4.2 * f,
        px = x1 + (x2 - x1) * f,
        py = y1 + (y2 - y1) * f;
      o += `<line x1="${(px - uy * hw).toFixed(1)}" y1="${(py + ux * hw).toFixed(1)}" x2="${(px + uy * hw).toFixed(1)}" y2="${(py - ux * hw).toFixed(1)}" stroke="${col}" stroke-width="1.4" stroke-linecap="round"/>`;
    }
    return o + `</g>`;
  }
  if (b.stereo === 'either') {
    const steps = 6;
    let d = `M${x1.toFixed(1)} ${y1.toFixed(1)}`;
    for (let k = 1; k <= steps; k++) {
      const f = (k - 0.5) / steps,
        fe = k / steps,
        amp = (k % 2 ? 1 : -1) * 3.2;
      d += `Q${(x1 + (x2 - x1) * f - uy * amp).toFixed(1)} ${(y1 + (y2 - y1) * f + ux * amp).toFixed(1)} ${(x1 + (x2 - x1) * fe).toFixed(1)} ${(y1 + (y2 - y1) * fe).toFixed(1)}`;
    }
    return `<path${cls} d="${d}" fill="none" stroke="${col}" stroke-width="1.6" stroke-linecap="round"/>`;
  }
  if (b.stereo === 'aromatic') {
    return (
      `<line${cls} x1="${(x1 - uy * 1.5).toFixed(1)}" y1="${(y1 + ux * 1.5).toFixed(1)}" x2="${(x2 - uy * 1.5).toFixed(1)}" y2="${(y2 + ux * 1.5).toFixed(1)}" stroke="${col}" stroke-width="1.7" stroke-linecap="round"/>` +
      `<line${cls} x1="${(x1 + uy * 2.4).toFixed(1)}" y1="${(y1 - ux * 2.4).toFixed(1)}" x2="${(x2 + uy * 2.4).toFixed(1)}" y2="${(y2 - ux * 2.4).toFixed(1)}" stroke="${col}" stroke-width="1.3" stroke-dasharray="3 2.5"/>`
    );
  }
  let o = '';
  for (const off of b.order === 2 ? [-2.6, 2.6] : b.order === 3 ? [-4, 0, 4] : [0])
    o += `<line${cls} x1="${x1 - uy * off}" y1="${y1 + ux * off}" x2="${x2 - uy * off}" y2="${y2 + ux * off}" stroke="${col}" stroke-width="1.7" stroke-linecap="round"/>`;
  return o;
}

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
      len = Math.hypot(bx - ax, by - ay) || 1,
      ux = (bx - ax) / len,
      uy = (by - ay) / len;
    const ga = lbl(A[b.a]) ? ((6 + 4.2 * lbl(A[b.a]).length) * fs) / 15 : 0,
      gb = lbl(A[b.b]) ? ((6 + 4.2 * lbl(A[b.b]).length) * fs) / 15 : 0;
    const fresh = isNew(b.a) || isNew(b.b) || (s.reveal?.bonds || []).includes(b.id);
    o += drawBondSvg(ax + ux * ga, ay + uy * ga, bx - ux * gb, by - uy * gb, ux, uy, b, fresh ? 'var(--hot)' : 'var(--ink)', fresh ? ' class="pop"' : '');
  }
  const hot = new Set(s.atoms || []);
  let atomNumbers = '';
  for (const a of m.atoms) {
    if (!shown(a.id)) continue;
    const [x, y] = P(a),
      t = lbl(a),
      isHov = hoverAtom === a.id;
    o += `<g class="atom-node${isNew(a.id) ? ' pop' : ''}" data-atom-id="${esc(a.id)}">`;
    if (hot.has(a.id) || isHov)
      o += `<circle class="pulse" cx="${x}" cy="${y}" r="${(Math.max(15, 8 + 4.4 * t.length) * fs) / 15}" fill="var(--hot-soft)" stroke="${isHov ? 'var(--k-cosy)' : 'var(--hot)'}" stroke-width="1.6"/>`;
    // Invisible hit target for pick-atom challenges and hover cross-highlighting.
    o += `<circle cx="${x}" cy="${y}" r="14" fill="transparent"/>`;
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

/* ---------- Interactive Karplus / Newman SVG Widget ---------- */
function karplusWidget(kp) {
  if (!kp || !Number.isFinite(kp.jHz)) return '';
  const A = kp.A ?? 9.5,
    B = kp.B ?? -1.2,
    C = kp.C ?? 1.6;
  const W = 250,
    H = 92,
    l = 24,
    r = 10,
    t = 12,
    b = 20;
  const X = deg => l + (deg / 180) * (W - l - r);
  const Y = j => H - b - (Math.min(14, Math.max(0, j)) / 14) * (H - t - b);
  let d = '';
  for (let deg = 0; deg <= 180; deg += 4) {
    const c = Math.cos((deg * Math.PI) / 180);
    const j = A * c * c + B * c + C;
    d += (deg ? 'L' : 'M') + X(deg).toFixed(1) + ' ' + Y(j).toFixed(1);
  }
  const jy = Y(kp.jHz);
  return `<div class="karplus-box"><div class="karplus-head"><strong>Karplus ³J(φ)</strong> · 实测 ${kp.jHz} Hz</div>
    <svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Karplus curve">
      <line x1="${l}" x2="${W - r}" y1="${H - b}" y2="${H - b}" stroke="var(--line)"/>
      <line x1="${l}" x2="${W - r}" y1="${jy.toFixed(1)}" y2="${jy.toFixed(1)}" stroke="var(--hot)" stroke-dasharray="3 2"/>
      <path d="${d}" fill="none" stroke="var(--k-cosy)" stroke-width="1.8"/>
      <text class="mono" x="${X(0)}" y="${H - 6}" font-size="9.5" text-anchor="middle">0°</text>
      <text class="mono" x="${X(60)}" y="${H - 6}" font-size="9.5" text-anchor="middle">60°</text>
      <text class="mono" x="${X(90)}" y="${H - 6}" font-size="9.5" text-anchor="middle">90°</text>
      <text class="mono" x="${X(180)}" y="${H - 6}" font-size="9.5" text-anchor="middle">180°</text>
      <text class="mono" x="${W - r}" y="${jy - 3}" font-size="9.5" text-anchor="end" style="fill:var(--hot)">${kp.jHz} Hz</text>
    </svg></div>`;
}

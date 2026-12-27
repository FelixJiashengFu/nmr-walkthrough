/* ---------- 1D / 2D / IR / MS / QM / DOSY / INADEQUATE renderers & Molecule overlays ---------- */
const SPLIT = { d: 1, t: 2, q: 3, p: 4, quint: 4, sext: 5, sept: 6 };
const binom = (n, k) => {
  let r = 1;
  for (let i = 1; i <= k; i++) r = (r * (n - k + i)) / i;
  return r;
};
const cache = new WeakMap();
const noeCache = new WeakMap();
const dosyCache = new WeakMap();

function decodeQ16(trObj) {
  if (!trObj) return null;
  if (Array.isArray(trObj.xs) && Array.isArray(trObj.ys)) return trObj;
  if (!trObj.q16) return null;
  if (trObj._decoded) return trObj._decoded;
  const bin = atob(trObj.q16);
  const bytes = new Uint8Array(bin.length);
  for (let k = 0; k < bin.length; k++) bytes[k] = bin.charCodeAt(k);
  const u16 = new Uint16Array(bytes.buffer);
  const m = Math.floor(u16.length / 2);
  const xs = new Array(m),
    ys = new Array(m);
  const xSpan = trObj.xHi - trObj.xLo,
    ySpan = trObj.yMax - trObj.yMin;
  for (let k = 0; k < m; k++) {
    xs[k] = trObj.xHi - (u16[k * 2] / 65535) * xSpan;
    ys[k] = trObj.yMin + (u16[k * 2 + 1] / 65535) * ySpan;
  }
  return (trObj._decoded = { xs, ys });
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
  if (!sp) return 400;
  const live = sp.spinSystem ? liveMhzBySpec[sp.id] : null;
  if (Number.isFinite(live) && live > 0) return live;
  if (Number.isFinite(sp.mhz) && sp.mhz > 0) return sp.mhz;
  const nucDefaults = { '1H': 400, '13C': 100, '19F': 376, '31P': 162, '15N': 40, '11B': 128, '29Si': 79 };
  return nucDefaults[sp.nucleus] || 400;
}

function linesEntry(sp) {
  const mhz = activeMhz(sp);
  const hit = cache.get(sp);
  if (hit && hit.mhz === mhz) return hit;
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
      (sp.mhz || liveMhzBySpec[sp.id]) &&
      groups.length === J.length &&
      toks.join('') === (p.mult || 's').replace(/\s/g, '');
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
  const L = out.length;
  const lPpm = new Float64Array(L);
  const lG2 = new Float64Array(L);
  const lAg2 = new Float64Array(L);
  const linesByPeak = new Map();
  for (let k = 0; k < L; k++) {
    const l = out[k];
    const g2 = l.g * l.g;
    lPpm[k] = l.ppm;
    lG2[k] = g2;
    lAg2[k] = l.a * g2;
    let arr = linesByPeak.get(l.id);
    if (!arr) linesByPeak.set(l.id, (arr = []));
    arr.push(l);
  }
  const entry = { mhz, lines: out, lPpm, lG2, lAg2, linesByPeak, peakBounds: null, max: undefined, traces: new Map() };
  cache.set(sp, entry);
  return entry;
}
function lines(sp) {
  return linesEntry(sp).lines;
}
function evalAtEntry(entry, x) {
  const { lPpm, lG2, lAg2 } = entry;
  const L = lPpm.length;
  let y = 0;
  for (let k = 0; k < L; k++) {
    const d = x - lPpm[k];
    y += lAg2[k] / (d * d + lG2[k]);
  }
  return y;
}
function peakBoundsOf(sp) {
  const entry = linesEntry(sp);
  if (entry.peakBounds) return entry.peakBounds;
  const map = new Map();
  for (const [pid, ls] of entry.linesByPeak) {
    let pmax = -Infinity,
      pmin = Infinity,
      maxVal = -Infinity,
      minVal = Infinity;
    for (let k = 0; k < ls.length; k++) {
      const q = ls[k];
      const hi = q.ppm + 3 * q.g;
      const lo = q.ppm - 3 * q.g;
      if (hi > pmax) pmax = hi;
      if (lo < pmin) pmin = lo;
      const v = evalAtEntry(entry, q.ppm);
      if (v > maxVal) maxVal = v;
      if (v < minVal) minVal = v;
    }
    map.set(pid, { pmax, pmin, maxVal, minVal });
  }
  entry.peakBounds = map;
  return map;
}
function trace(sp, hi, lo, n) {
  const entry = linesEntry(sp);
  const key = `${sp.id}|${lo}|${hi}|${entry.mhz}|${n}`;
  const cached = entry.traces.get(key);
  if (cached) return cached;
  const { lines: L, lPpm, lG2, lAg2 } = entry;
  const nL = L.length;
  const rawXs = new Array(n + 1 + nL * 11);
  let count = 0;
  const span = hi - lo;
  for (let k = 0; k <= n; k++) rawXs[count++] = lo + (span * k) / n;
  const mults = [-8, -4, -2, -1, -0.5, 0, 0.5, 1, 2, 4, 8];
  for (let iL = 0; iL < nL; iL++) {
    const l = L[iL];
    const lp = l.ppm,
      lg = l.g;
    for (let j = 0; j < 11; j++) {
      const x = lp + mults[j] * lg;
      if (x > lo && x < hi) rawXs[count++] = x;
    }
  }
  const xs = new Float64Array(count);
  for (let k = 0; k < count; k++) xs[k] = rawXs[k];
  xs.sort();
  const ys = new Float64Array(count);
  let max = 0,
    min = 0;
  for (let k = 0; k < count; k++) {
    const x = xs[k];
    let y = 0;
    for (let iL = 0; iL < nL; iL++) {
      const d = x - lPpm[iL];
      y += lAg2[iL] / (d * d + lG2[iL]);
    }
    ys[k] = y;
    if (y > max) max = y;
    if (y < min) min = y;
  }
  const res = { xs, ys, max, min };
  if (entry.traces.size >= 32) {
    entry.traces.delete(entry.traces.keys().next().value);
  }
  entry.traces.set(key, res);
  return res;
}
function gmax(sp) {
  const entry = linesEntry(sp);
  if (entry.max !== undefined) return entry.max;
  const { lPpm } = entry;
  let max = 0;
  for (let k = 0; k < lPpm.length; k++) {
    const v = Math.abs(evalAtEntry(entry, lPpm[k]));
    if (v > max) max = v;
  }
  return (entry.max = max);
}
const valAt = (sp, x) => evalAtEntry(linesEntry(sp), x);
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
  cancelInteractionRafs();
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
  } else {
    refreshStageDomCache();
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
  let activeSvg;
  if (old && old.dataset.sp === sp.id) {
    old.setAttribute('viewBox', html.vb);
    old.setAttribute('aria-label', name);
    old.innerHTML = html.inner;
    activeSvg = old;
  } else {
    host.innerHTML = `<svg data-sp="${esc(sp.id)}" viewBox="${html.vb}" role="img" aria-label="${esc(name)}">${html.inner}</svg>`;
    activeSvg = host.querySelector('svg');
  }
  cur._svg2d = sp.kind === '2d' ? activeSvg : null;
  if (cur._geo2d) {
    cur._geo2d._layer = null;
    cur._geo2d._els = null;
  }
  refreshStageDomCache();
  if (hoverAtom || hoverPeak || quizSelPeak) applyLinkHighlight(hoverAtom, hoverPeak);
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

/* ---------- J-Coupling Partner Arcs (NMRium J-Graph / Mnova J-arcs) ---------- */
function collectJPartnerPairs(sp, hi, lo) {
  const vis = sp.peaks.filter(p => Number.isFinite(p.ppm) && p.ppm <= hi && p.ppm >= lo);
  const byId = new Map(vis.map(p => [p.id, p]));
  const hasExplicit = sp.peaks.some(p => Array.isArray(p.couplings) && p.couplings.length > 0);
  const seen = new Set();
  const pairs = [];
  // 1. Explicit curated peak.couplings (authoritative when present)
  if (hasExplicit) {
    for (const p of vis) {
      for (const c of p.couplings || []) {
        const q = byId.get(c.to);
        if (!q || q.id === p.id || !Number.isFinite(c.J)) continue;
        const key = [p.id, q.id].sort().join('|') + ':' + c.J.toFixed(1);
        if (seen.has(key)) continue;
        seen.add(key);
        pairs.push({ a: p, b: q, J: c.J, label: c.label || null });
      }
    }
    return pairs.sort((u, v) => Math.abs(u.a.ppm - u.b.ppm) - Math.abs(v.a.ppm - v.b.ppm));
  }
  // 2. Fallback heuristic: auto-match shared J within ±0.35 Hz when no explicit couplings exist
  for (let a = 0; a < vis.length; a++) {
    const pA = vis[a];
    const jsA = [].concat(pA.J ?? []).filter(Number.isFinite);
    if (!jsA.length) continue;
    for (let b = a + 1; b < vis.length; b++) {
      const pB = vis[b];
      const jsB = [].concat(pB.J ?? []).filter(Number.isFinite);
      if (!jsB.length) continue;
      let best = null;
      for (const ja of jsA) {
        for (const jb of jsB) {
          const diff = Math.abs(ja - jb);
          if (diff <= 0.35 && (!best || diff < best.diff)) best = { diff, J: (ja + jb) / 2 };
        }
      }
      if (!best) continue;
      const baseKey = [pA.id, pB.id].sort().join('|');
      if ([...seen].some(k => k.startsWith(baseKey + '|') || k.startsWith(baseKey + ':'))) continue;
      seen.add(baseKey + ':' + best.J.toFixed(1));
      pairs.push({ a: pA, b: pB, J: best.J, label: null });
    }
  }
  return pairs.sort((u, v) => Math.abs(u.a.ppm - u.b.ppm) - Math.abs(v.a.ppm - v.b.ppm));
}

function drawJArcs(sp, hi, lo, X, tTop, W, usedLabelBoxes = []) {
  const pairs = collectJPartnerPairs(sp, hi, lo);
  if (!pairs.length) return '';
  let o = `<g class="j-arcs">`;
  const anchorY = tTop + 8;
  const maxSpanPx = Math.max(1, W - 48);
  const placed = usedLabelBoxes.map(b => [...b]);
  const overlaps = (a, b) => a[0] < b[2] + 4 && a[2] + 4 > b[0] && a[1] < b[3] + 2 && a[3] + 2 > b[1];
  const minY = 12;
  const availH = Math.max(24, anchorY - 22);
  pairs.forEach((pair, idx) => {
    const x1 = X(pair.a.ppm),
      x2 = X(pair.b.ppm);
    const spanPx = Math.abs(x2 - x1);
    if (spanPx < 12) return;
    const xm = (x1 + x2) / 2;
    // Shorter arcs sit lower; wider arcs arch cleanly higher over inner arcs
    const frac = Math.min(1, spanPx / maxSpanPx);
    const tierStep = Math.min(18, availH / Math.max(pairs.length, 2));
    const apexLift = Math.min(availH - 4, 14 + idx * tierStep * 0.72 + frac * 14);
    const apexY = Math.max(minY + 4, anchorY - apexLift);
    const ctrlY = 2 * apexY - anchorY; // exact quadratic Bezier midpoint y(0.5) = apexY
    const lbl = pair.label ? `${pair.label} ${pair.J.toFixed(1)} Hz` : `J=${pair.J.toFixed(1)} Hz`;
    const lw = labelWidth(lbl, 10);
    const lh = 12;
    const clampX = cx => Math.min(W - 8 - lw / 2, Math.max(8 + lw / 2, cx));
    const clampY = cy => Math.max(minY, Math.min(anchorY - 3, cy));
    let lx = clampX(xm),
      ly = clampY(apexY - 3);
    let chosen = null;
    // Try candidate offsets along/above the arc to guarantee zero label collisions
    const candidates = [
      [0, -3],
      [0, -15],
      [0, 11],
      [-Math.min(36, spanPx * 0.25), -3],
      [Math.min(36, spanPx * 0.25), -3],
      [-Math.min(48, spanPx * 0.34), -14],
      [Math.min(48, spanPx * 0.34), -14],
      [0, -27],
      [0, 22],
    ];
    for (const [dx, dy] of candidates) {
      const tx = clampX(xm + dx);
      const ty = clampY(apexY + dy);
      const box = [tx - lw / 2, ty - lh + 2, tx + lw / 2, ty + 2];
      if (!placed.some(b => overlaps(box, b))) {
        lx = tx;
        ly = ty;
        chosen = box;
        break;
      }
    }
    if (!chosen) chosen = [lx - lw / 2, ly - lh + 2, lx + lw / 2, ly + 2];
    placed.push(chosen);
    o += `<g class="j-arc" data-j-from="${esc(pair.a.id)}" data-j-to="${esc(pair.b.id)}">
      <path d="M${x1.toFixed(1)} ${anchorY.toFixed(1)} Q${xm.toFixed(1)} ${ctrlY.toFixed(1)} ${x2.toFixed(1)} ${anchorY.toFixed(1)}" fill="none" stroke="var(--k-cosy)" stroke-width="1.45" stroke-dasharray="3 2"/>
      <circle cx="${x1.toFixed(1)}" cy="${anchorY.toFixed(1)}" r="2.3" fill="var(--k-cosy)"/>
      <circle cx="${x2.toFixed(1)}" cy="${anchorY.toFixed(1)}" r="2.3" fill="var(--k-cosy)"/>
      <text class="mono plot-label" x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" font-size="10" font-weight="650" text-anchor="middle" style="fill:var(--k-cosy)">${esc(lbl)}</text>
    </g>`;
  });
  return o + `</g>`;
}

/* ---------- Interactive 1H Integral Step-Curves & Calibrated Pills ---------- */
function drawIntegrals(sp, hi, lo, X, base, plotH, W) {
  const cal = integralScaleBySpec[sp.id];
  const scale = cal?.scale || 1;
  const vis = sp.peaks.filter(p => Number.isFinite(p.nH) && p.nH > 0 && p.ppm <= hi && p.ppm >= lo);
  if (!vis.length) return '';
  const maxStep = Math.max(...vis.map(p => p.nH * scale), 1);
  const stepMaxH = Math.min(plotH * 0.42, 72);
  let o = `<g class="integrals">`;
  const linesMap = linesEntry(sp).linesByPeak;
  for (const p of vis) {
    const ls = linesMap.get(p.id) || [];
    const pHi = ls.length ? Math.max(...ls.map(q => q.ppm + 4 * q.g)) : p.ppm + 0.08;
    const pLo = ls.length ? Math.min(...ls.map(q => q.ppm - 4 * q.g)) : p.ppm - 0.08;
    const xL = Math.max(24, X(pHi) - 4);
    const xR = Math.min(W - 24, X(pLo) + 4);
    const cx = X(p.ppm);
    const val = p.nH * scale;
    const h = Math.max(10, (val / maxStep) * stepMaxH);
    const yBot = base - 4;
    const yTop = yBot - h;
    // Smooth sigmoidal step integral curve (left-to-right rises across peak)
    const d = `M${xL.toFixed(1)} ${yBot.toFixed(1)} C${(xL + (cx - xL) * 0.7).toFixed(1)} ${yBot.toFixed(1)} ${(cx - (cx - xL) * 0.15).toFixed(1)} ${yTop.toFixed(1)} ${cx.toFixed(1)} ${((yBot + yTop) / 2).toFixed(1)} C${(cx + (xR - cx) * 0.15).toFixed(1)} ${yTop.toFixed(1)} ${(xL + (xR - xL) * 0.85).toFixed(1)} ${yTop.toFixed(1)} ${xR.toFixed(1)} ${yTop.toFixed(1)}`;
    const txt = (Math.abs(val - Math.round(val)) < 0.04 ? Math.round(val) : val.toFixed(2)) + 'H';
    const isRef = cal?.refPeakId === p.id;
    const bw = Math.max(28, txt.length * 6.8 + 8);
    const pillY = Math.max(22, yTop - 18);
    o += `<path d="${d}" fill="none" stroke="var(--ok)" stroke-width="1.35" opacity="0.82" pointer-events="none"/>
      <g class="int-pill" data-int-peak="${esc(p.id)}">
        <rect x="${(cx - bw / 2).toFixed(1)}" y="${pillY.toFixed(1)}" width="${bw.toFixed(1)}" height="15" rx="4" fill="var(--panel)" stroke="${isRef ? 'var(--hot)' : 'var(--ok)'}" stroke-width="${isRef ? 1.5 : 1}"/>
        <text class="mono" x="${cx.toFixed(1)}" y="${(pillY + 11).toFixed(1)}" font-size="10" font-weight="650" text-anchor="middle" style="fill:${isRef ? 'var(--hot)' : 'var(--ok)'}">${esc(txt)}</text>
      </g>`;
  }
  return o + `</g>`;
}

function draw1d(W, H, hl) {
  const {
    sp,
    x: [hi, lo],
  } = cur;
  const raw = showRawTrace && sp.trace ? decodeQ16(sp.trace) : null;
  let rMaxPos = 0,
    rMaxNeg = 0;
  if (raw && raw.xs.length) {
    for (let k = 0; k < raw.xs.length; k++) {
      if (raw.xs[k] <= hi && raw.xs[k] >= lo) {
        if (raw.ys[k] > rMaxPos) rMaxPos = raw.ys[k];
        if (raw.ys[k] < rMaxNeg) rMaxNeg = raw.ys[k];
      }
    }
  }
  const hasNeg = sp.peaks.some(p => p.phase === -1) || (raw && Math.abs(rMaxNeg) > rMaxPos * 0.12);
  const l = 24,
    r = 24,
    t = showJArcs && sp.nucleus === '1H' ? Math.min(134, Math.max(104, H * 0.31)) : Math.min(92, H * 0.28),
    b = 42,
    X = p => l + ((hi - p) / (hi - lo)) * (W - l - r);
  const plotH = H - b - t;
  const base = hasNeg ? t + plotH * 0.56 : H - b;
  const trData = trace(sp, hi, lo, Math.round(W * 1.6));
  const absMax = Math.max(trData.max, Math.abs(trData.min), gmax(sp) * 0.03, 1e-15);
  const upScale = hasNeg ? plotH * 0.52 : plotH * 0.96;
  const dnScale = hasNeg ? plotH * 0.38 : 0;
  const Y = v => (v >= 0 ? base - (v / absMax) * upScale : base - (v / absMax) * dnScale);
  const rawMax = Math.max(rMaxPos, Math.abs(rMaxNeg), 1e-15);
  const Yraw = v => (v >= 0 ? base - (v / rawMax) * upScale : base - (v / rawMax) * (hasNeg ? dnScale : upScale));
  const as = state().assign,
    on = new Set(hl || []),
    challengeMode = !!(hidden && steps[i].challenge?.type === 'pick-peak');
  let o = '',
    lab = '',
    hits = '';
  if (showOverlayImg && sp.overlayImage?.src) {
    o += `<image href="${esc(sp.overlayImage.src)}" x="${l}" y="${t}" width="${W - l - r}" height="${H - b - t}" preserveAspectRatio="none" opacity="0.34"/>`;
  }
  const labs = [];
  const visibleHot = [];
  const pBounds = peakBoundsOf(sp);
  for (const p of [...sp.peaks].sort((a, b) => b.ppm - a.ppm)) {
    const pb = pBounds.get(p.id);
    if (!pb && !p.qmMember) continue;
    const pmax = pb ? pb.pmax : p.ppm + 0.05;
    const pmin = pb ? pb.pmin : p.ppm - 0.05;
    if (pmin > hi || pmax < lo) continue;
    const cx = X(p.ppm);
    let extremeY;
    if (raw && raw.xs.length) {
      let bestVal = 0;
      const win = Math.max((hi - lo) * 0.015, pmax - pmin);
      for (let k = 0; k < raw.xs.length; k++) {
        if (Math.abs(raw.xs[k] - p.ppm) <= win) {
          if (p.phase === -1 ? raw.ys[k] < bestVal : raw.ys[k] > bestVal) bestVal = raw.ys[k];
        }
      }
      extremeY =
        p.phase === -1
          ? Math.min(H - b - 4, Yraw(bestVal))
          : Math.max(t - 6, Yraw(bestVal));
    } else {
      extremeY = pb
        ? p.phase === -1
          ? Math.min(H - b - 4, Y(pb.minVal))
          : Math.max(t - 6, Y(pb.maxVal))
        : base - 30;
    }
    const hot = on.has(p.id) && !challengeMode && !quizMode;
    const x1 = Math.min(X(pmax), cx - 10),
      x2 = Math.max(X(pmin), cx + 10);
    if (hot) {
      visibleHot.push(p);
      o += `<rect class="pop" x="${x1}" y="${t - 8}" width="${x2 - x1}" height="${H - b - t + 8}" rx="4" fill="var(--hot-soft)"/>`;
    }
    const qSel = quizMode && quizSelPeak === p.id;
    hits += `<rect class="peak-hit${qSel ? ' quiz-sel' : ''}" data-peak-id="${esc(p.id)}" x="${x1}" y="${t - 4}" width="${Math.max(18, x2 - x1)}" height="${H - b - t + 4}" fill="transparent"/>`;

    const assignment = pick(as[p.id])
      .replace(/[_^]\{([^}]+)\}/g, '$1')
      .replace(/\*\*/g, '');
    if ((hot || assignment || quizMode) && cx >= l && cx <= W - r) {
      const delta = 'δ ' + shiftText(p, sp.nucleus === '1H' ? 2 : 1);
      const info = [assignment, delta, p.mult, p.nH ? p.nH + 'H' : ''].filter(Boolean);
      const txt = quizMode
        ? assignment || (qSel ? '?' : '')
        : hot
          ? W < 540
            ? delta
            : info.join(' · ')
          : assignment;
      if (txt)
        labs.push({
          cx,
          top: p.phase === -1 ? base - 8 : extremeY,
          txt,
          hot: hot || qSel,
          w: labelWidth(txt, hot ? 13 : 12),
          phase: p.phase,
        });
    }
  }
  const lanes = Array.from({ length: Math.max(1, Math.floor((t - 6) / 17)) }, () => []);
  const usedLabelBoxes = [];
  for (const a of labs.sort((a, b) => Number(b.hot) - Number(a.hot))) {
    if (a.w > W - 16) continue;
    const x = Math.min(W - 8 - a.w / 2, Math.max(8 + a.w / 2, a.cx));
    const row = lanes.findIndex(lane => lane.every(b => Math.abs(b.x - x) > (b.w + a.w) / 2 + 8));
    if (row < 0) continue;
    lanes[row].push({ x, w: a.w });
    const ty = 15 + row * 17,
      color = a.hot ? 'var(--hot)' : a.phase === -1 ? 'var(--neg)' : 'var(--ok)';
    usedLabelBoxes.push([x - a.w / 2, ty - 12, x + a.w / 2, ty + 3]);
    lab += `<path d="M${x} ${ty + 4} L${a.cx} ${Math.max(ty + 6, a.top - 4)}" stroke="${color}" opacity=".4" stroke-dasharray="2 3"/>
      <text x="${x}" y="${ty}" font-size="${a.hot ? 13 : 12}" font-weight="650" text-anchor="middle" class="plot-label" style="fill:${color}">${esc(a.txt)}</text>`;
  }

  // Real LTTB experimental trace vs schematic trace (with proper negative DEPT handling)
  if (raw && raw.xs.length) {
    let rd = '',
      started = false;
    for (let k = 0; k < raw.xs.length; k++) {
      if (raw.xs[k] > hi || raw.xs[k] < lo) continue;
      const py = Yraw(raw.ys[k]);
      rd += (started ? 'L' : 'M') + X(raw.xs[k]).toFixed(1) + ' ' + Math.max(t - 8, Math.min(H - b - 2, py)).toFixed(1);
      started = true;
    }
    if (hasNeg) o += `<line x1="${l}" x2="${W - r}" y1="${base}" y2="${base}" stroke="var(--line)" stroke-dasharray="3 3"/>`;
    if (rd) o += `<path d="${rd}" fill="none" stroke="var(--trace)" stroke-width="1.45" stroke-linejoin="round"/>`;
  } else {
    let d = '';
    const txs = trData.xs,
      tys = trData.ys,
      tLen = txs.length;
    for (let k = 0; k < tLen; k++) {
      d += (k ? 'L' : 'M') + X(txs[k]).toFixed(1) + ' ' + Math.max(t - 10, Math.min(H - b - 2, Y(tys[k]))).toFixed(1);
    }
    if (hasNeg) {
      o += `<line x1="${l}" x2="${W - r}" y1="${base}" y2="${base}" stroke="var(--line)" stroke-dasharray="3 3"/>`;
      o += `<path d="${d}" fill="none" stroke="var(--trace)" stroke-width="1.5" stroke-linejoin="round"/>`;
      o += `<text x="${l + 4}" y="${t + 12}" font-size="10.5" style="fill:var(--muted)">↑ CH / CH₃</text><text x="${l + 4}" y="${H - b - 6}" font-size="10.5" style="fill:var(--neg)">↓ CH₂</text>`;
    } else {
      o += `<path d="${d}L${X(txs[tLen - 1]).toFixed(1)} ${base}L${X(txs[0]).toFixed(1)} ${base}Z" fill="var(--trace-fill)" stroke="none"/><path d="${d}" fill="none" stroke="var(--trace)" stroke-width="1.5" stroke-linejoin="round"/>`;
    }
  }

  // Peak hit rects sit above trace so hover/click always hits; J-arcs & integral pills sit above hit rects
  o += hits;
  // J-Coupling Partner Arcs (1H)
  if (showJArcs && sp.nucleus === '1H') {
    o += drawJArcs(sp, hi, lo, X, t, W, usedLabelBoxes);
  }
  // Splitting tree when zoomed tightly onto a single resolved 1H multiplet
  if (showJTree && !showJArcs && !peek && visibleHot.length === 1 && sp.nucleus === '1H' && hi - lo <= 1.2) {
    o += drawSplittingTree(visibleHot[0], sp, X, t);
  }

  // Interactive J-Ruler overlay in peek mode
  if (peek && rulerDrag && rulerDrag.spId === sp.id) {
    const xA = X(rulerDrag.p1),
      xB = X(rulerDrag.p2);
    const dPpm = Math.abs(rulerDrag.p1 - rulerDrag.p2);
    const mhz = activeMhz(sp);
    const dHz = dPpm * mhz;
    const mid = (xA + xB) / 2;
    o += `<g class="jruler" pointer-events="none">
      <line x1="${xA}" x2="${xA}" y1="${t}" y2="${H - b}" stroke="var(--k-cosy)" stroke-width="1.3" stroke-dasharray="3 2"/>
      <line x1="${xB}" x2="${xB}" y1="${t}" y2="${H - b}" stroke="var(--k-cosy)" stroke-width="1.3" stroke-dasharray="3 2"/>
      <line x1="${xA}" x2="${xB}" y1="${t + 26}" y2="${t + 26}" stroke="var(--k-cosy)" stroke-width="2"/>
      <text class="mono plot-label" x="${mid}" y="${t + 20}" font-size="11.5" font-weight="700" text-anchor="middle" style="fill:var(--k-cosy)">Δδ ${dPpm.toFixed(3)} ppm · J = ${dHz.toFixed(1)} Hz</text>
    </g>`;
  }

  const axisLabel = sp.reference
    ? `δ(${nuc(sp.nucleus)}) / ppm (ref: ${sp.reference})`
    : `δ(${nuc(sp.nucleus)}) / ppm`;
  o += lab + axisX(hi, lo, X, H - b, axisLabel, W);
  // Interactive Integral Step-Curves & Calibrated Pills (1H) drawn topmost so clicks always hit
  if (showIntegrals && sp.nucleus === '1H') {
    o += drawIntegrals(sp, hi, lo, X, base, plotH, W);
  }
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
    o += `<rect class="peak-hit" data-peak-id="${esc(p.id)}" x="${cx - 14}" y="${topLine}" width="28" height="${bot - topLine}" fill="transparent"/>`;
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
    o += `<rect class="peak-hit" data-peak-id="${esc(p.id)}" x="${cx - 10}" y="${t}" width="20" height="${base - t}" fill="transparent"/>`;
    o += `<line x1="${cx}" x2="${cx}" y1="${base}" y2="${y}" stroke="${hot ? 'var(--hot)' : 'var(--trace)'}" stroke-width="${hot ? 2.6 : 1.8}"/>`;
    if (hot || (p.intensity ?? 100) >= maxI * 0.2) {
      const lbl = p.adduct ? `${p.adduct} ${p.mz}` : String(p.mz);
      o += `<text class="mono plot-label" x="${cx}" y="${y - 6}" font-size="11.5" font-weight="${hot ? 700 : 500}" text-anchor="middle" style="fill:${hot ? 'var(--hot)' : 'var(--ink)'}">${esc(lbl)}</text>`;
    }
  }
  o += axisX(lo, hi, X, base, 'm/z (HRMS)', W);
  return { vb: `0 0 ${W} ${H}`, inner: o };
}

function getDosyClusters(sp) {
  if (!NMR_LAB?.stereo?.analyzeDOSY) return null;
  if (dosyCache.has(sp)) return dosyCache.get(sp);
  try {
    const pts = (sp.peaks || [])
      .filter(p => Number.isFinite(p.x) && Number.isFinite(p.y))
      .map(p => ({ id: p.id, ppm: p.x, logD: p.y, label: pick(p.label) || null }));
    if (!pts.length) return null;
    const res = NMR_LAB.stereo.analyzeDOSY(pts, {
      solvent: sp.dosy?.solvent || sp.solvent || 'CDCl3',
      tempK: sp.dosy?.tempK || 298.15,
    });
    dosyCache.set(sp, res);
    return res;
  } catch {
    return null;
  }
}

function draw2d(W, H, hl) {
  const {
    sp,
    x: [xh, xl],
    y: [yh, yl],
  } = cur;
  const typeUp = String(sp.type || '').toUpperCase();
  const isDOSY = typeUp === 'DOSY';
  const isINADEQUATE = typeUp === 'INADEQUATE' || sp.doubleQuantum === true;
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
  const floorPct = contourFloorBySpec[sp.id] ?? 20;
  const floor = Math.max(0.1, Math.min(1, floorPct / 100));
  let o = `<defs><clipPath id="clip2d"><rect x="${L}" y="${T}" width="${pw}" height="${ph}"/></clipPath></defs><rect x="${L}" y="${T}" width="${pw}" height="${ph}" fill="none" stroke="var(--line)"/>`;
  if (xr) {
    const trData = trace(xr, xh, xl, Math.round(pw)),
      m = Math.max(trData.max, gmax(xr) * 0.03, 1e-15);
    let d = '';
    const txs = trData.xs,
      tys = trData.ys;
    for (let k = 0; k < txs.length; k++) {
      d += (k ? 'L' : 'M') + X(txs[k]).toFixed(1) + ' ' + (T - 3 - Math.min(1, Math.abs(tys[k]) / m) * (T - 8)).toFixed(1);
    }
    o += `<path d="${d}" fill="none" stroke="var(--trace)" stroke-width="1.1"/>`;
  }
  if (yr && !isDOSY) {
    const trData = trace(yr, yh, yl, Math.round(ph)),
      m = Math.max(trData.max, gmax(yr) * 0.03, 1e-15);
    let d = '';
    const txs = trData.xs,
      tys = trData.ys;
    for (let k = 0; k < txs.length; k++) {
      d += (k ? 'L' : 'M') + (L - 3 - Math.min(1, Math.abs(tys[k]) / m) * (L - 8)).toFixed(1) + ' ' + Y(txs[k]).toFixed(1);
    }
    o += `<path d="${d}" fill="none" stroke="var(--trace)" stroke-width="1.1"/>`;
  }
  const sym =
    !isDOSY &&
    !isINADEQUATE &&
    sp.x.nucleus === sp.y.nucleus &&
    ['COSY', 'DQF-COSY', 'TOCSY', 'NOESY', 'ROESY', 'EXSY'].includes(typeUp);
  let pk = sp.peaks.map(p => ({ ...p }));
  if (sym && sp.symmetric !== false)
    pk = pk.concat(sp.peaks.map(p => ({ ...p, x: p.y, y: p.x, mirror: true })));
  const nPk = pk.length;
  const pkByX = pk.slice().sort((a, b) => a.x - b.x);
  const pkByY = pk.slice().sort((a, b) => a.y - b.y);
  const bxX = new Float64Array(nPk),
    bxY = new Float64Array(nPk),
    bxW = new Float64Array(nPk);
  const byX = new Float64Array(nPk),
    byY = new Float64Array(nPk),
    byW = new Float64Array(nPk);
  for (let k = 0; k < nPk; k++) {
    bxX[k] = pkByX[k].x;
    bxY[k] = pkByX[k].y;
    bxW[k] = pkByX[k].weak ? 0.45 : 1;
    byX[k] = pkByY[k].x;
    byY[k] = pkByY[k].y;
    byW[k] = pkByY[k].weak ? 0.45 : 1;
  }
  const stepsX = Math.min(140, Math.max(48, Math.round(pw / 4)));
  const stepsY = Math.min(110, Math.max(40, Math.round(ph / 4)));
  cur._geo2d = {
    L,
    T,
    pw,
    ph,
    xh,
    xl,
    yh,
    yl,
    pk,
    sp,
    isDOSY,
    bxX,
    bxY,
    bxW,
    byX,
    byY,
    byW,
    stepsX,
    stepsY,
    valsX: new Float64Array(stepsX + 1),
    valsY: new Float64Array(stepsY + 1),
    _layer: null,
    _els: null,
  };

  let g = `<g clip-path="url(#clip2d)">`;
  if (sym) {
    g += `<line x1="${X(Math.max(xh, yh))}" y1="${Y(Math.max(xh, yh))}" x2="${X(Math.min(xl, yl))}" y2="${Y(Math.min(xl, yl))}" stroke="var(--line)" stroke-dasharray="4 4"/>`;
    for (const p of xr?.peaks || []) g += blob(X(p.ppm), Y(p.ppm), 'var(--muted)', false, false, false, floor);
  }
  if (isINADEQUATE) {
    // Double-quantum diagonal F1 = 2 * F2
    const xA = Math.min(xh, yh / 2),
      xB = Math.max(xl, yl / 2);
    g += `<line x1="${X(xA).toFixed(1)}" y1="${Y(2 * xA).toFixed(1)}" x2="${X(xB).toFixed(1)}" y2="${Y(2 * xB).toFixed(1)}" stroke="var(--line)" stroke-dasharray="4 4"/>`;
    // Horizontal C-C bond bridges connecting DQ pairs sharing F1 (y ≈ x1 + x2)
    const used = new Set();
    for (let a = 0; a < pk.length; a++) {
      if (used.has(a)) continue;
      for (let b = a + 1; b < pk.length; b++) {
        if (used.has(b)) continue;
        if (Math.abs(pk[a].y - pk[b].y) <= 0.35 && Math.abs(pk[a].x - pk[b].x) > 0.1) {
          used.add(a);
          used.add(b);
          const ym = (Y(pk[a].y) + Y(pk[b].y)) / 2;
          g += `<line x1="${X(pk[a].x).toFixed(1)}" y1="${ym.toFixed(1)}" x2="${X(pk[b].x).toFixed(1)}" y2="${ym.toFixed(1)}" stroke="var(--k-inadequate)" stroke-width="1.35" stroke-dasharray="3 2" opacity="0.75"/>`;
          break;
        }
      }
    }
  }
  if (isDOSY) {
    const dosyRes = getDosyClusters(sp);
    const palette = ['var(--k-cosy)', 'var(--ok)', 'var(--k-hmbc)', 'var(--k-noe)'];
    (dosyRes?.components || []).forEach((comp, idx) => {
      const cy = Y(comp.meanLogD);
      const col = palette[idx % palette.length];
      g += `<line x1="${L}" y1="${cy.toFixed(1)}" x2="${L + pw}" y2="${cy.toFixed(1)}" stroke="${col}" stroke-width="1.25" stroke-dasharray="4 3" opacity="0.65"/>`;
      if (cy > T + 10 && cy < T + ph - 6) {
        const tag = Number.isFinite(comp.hydrodynamicRadiusA)
          ? `C${idx + 1} · r_H ${comp.hydrodynamicRadiusA.toFixed(1)} Å`
          : `C${idx + 1}`;
        g += `<text class="mono plot-label" x="${L + 6}" y="${(cy - 4).toFixed(1)}" font-size="10.5" style="fill:${col}">${esc(tag)}</text>`;
      }
    });
  }

  let guides = '',
    labels = '';
  const placed = [];
  for (const p of pk) {
    const hot = on.has(p.id) && !quizMode,
      cx = X(p.x),
      cy = Y(p.y);
    // Contour threshold hides weak non-highlighted cross-peaks at high floor
    if (!hot && p.weak && floor > 0.65) continue;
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
    g += `<g data-peak-id="${esc(p.id)}"><circle cx="${cx}" cy="${cy}" r="11" fill="transparent"/>` + blob(cx, cy, col, p.weak || p.expected, hot, p.expected, floor) + `</g>`;
  }
  o += g + guides + `</g><g id="slice2d" pointer-events="none"></g>` + labels + axisX(xh, xl, X, T + ph, `F2 δ(${nuc(sp.x.nucleus)}) / ppm`, W);
  const t = ticks(yh, yl, Math.min(8, Math.max(3, Math.floor(ph / 38))));
  for (const v of t.out)
    o += `<line x1="${L + pw}" x2="${L + pw + 5}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--ink)"/><text class="mono" x="${L + pw + 8}" y="${Y(v) + 4}" font-size="11">${v.toFixed(t.dec)}</text>`;
  const hasPhase2d = sp.peaks.some(p => p.phase === -1);
  const f1Title = isDOSY
    ? `F1 ${sp.y.unit || 'log D (m²/s)'}`
    : isINADEQUATE
      ? `F1 DQ δ(${nuc(sp.y.nucleus)})`
      : `F1 δ(${nuc(sp.y.nucleus)})`;
  const phaseNote = hasPhase2d ? (W < 420 ? ' ±' : ' (CH/CH₃ · CH₂)') : '';
  o += `<text x="${W - 2}" y="${T - 10}" font-size="11.5" text-anchor="end" style="fill:var(--muted)">${esc(f1Title)}</text><text x="${L + 4}" y="${T + ph + 34}" font-size="12" font-weight="700" style="fill:var(--muted)">${esc(sp.type)}${phaseNote}</text>`;
  return { vb: `0 0 ${W} ${H}`, inner: o };
}

function blob(cx, cy, col, weak, hot, predicted, floor = 0.2) {
  const allLevels = weak ? [1] : [1, 0.72, 0.48, 0.28];
  const keepCount = weak ? 1 : Math.max(1, Math.min(allLevels.length, Math.round((1.15 - floor) * allLevels.length)));
  const levels = allLevels.slice(allLevels.length - keepCount);
  const scale = Math.max(0.55, 1.12 - floor * 0.45);
  let o = '';
  for (const s of levels)
    o += `<ellipse cx="${cx}" cy="${cy}" rx="${(7.5 * s * scale).toFixed(2)}" ry="${(5.5 * s * scale).toFixed(2)}" fill="none" stroke="${col}" stroke-width="${hot ? 2 : 1.2}"${predicted ? ' stroke-dasharray="2.5 2"' : ''}/>`;
  return hot ? `<g class="pulse">${o}</g>` : o;
}

/* ---------- Live 2D F1/F2 Crosshair Trace Slice Overlay (O(log N + k), zero innerHTML churn) ---------- */
function lowerBoundF64(arr, target) {
  let lo = 0,
    hi = arr.length;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (arr[mid] < target) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

const SVG_NS = 'http://www.w3.org/2000/svg';
function svgEl(tag, attrs) {
  const el = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
  return el;
}

function update2DSlice(svg, ptX, ptY) {
  const geo = cur?._geo2d;
  const layer = geo?._layer || svg?.querySelector('#slice2d');
  if (!layer) return;
  if (geo) geo._layer = layer;
  if (!geo || ptX === null || ptY === null) {
    if (geo) geo._els = null;
    if (layer.firstChild) layer.replaceChildren();
    return;
  }
  const { L, T, pw, ph, xh, xl, yh, yl, isDOSY, bxX, bxY, bxW, byX, byY, byW, stepsX, stepsY, valsX, valsY } = geo;
  if (ptX < L || ptX > L + pw || ptY < T || ptY > T + ph) {
    geo._els = null;
    if (layer.firstChild) layer.replaceChildren();
    return;
  }
  const f2 = xh - ((ptX - L) / pw) * (xh - xl);
  const f1 = yl + ((ptY - T) / ph) * (yh - yl);
  const gx = Math.max(Math.abs(xh - xl) * 0.012, 0.02);
  const gy = Math.max(Math.abs(yh - yl) * 0.015, isDOSY ? 0.04 : 0.25);
  const invGx = 1 / gx,
    invGy = 1 / gy;

  // Horizontal F2 slice at fixed f1: binary-search peaks near f1 and pre-factor y Lorentzian!
  const yBand = 35 * gy;
  const yStart = lowerBoundF64(byY, f1 - yBand);
  const yEnd = lowerBoundF64(byY, f1 + yBand);
  valsX.fill(0);
  let maxX = 0;
  if (yStart < yEnd) {
    const xStep = (xh - xl) / stepsX;
    for (let j = yStart; j < yEnd; j++) {
      const dy = (f1 - byY[j]) * invGy;
      const amp = byW[j] / (1 + dy * dy);
      if (amp < 1e-4) continue;
      const px = byX[j];
      for (let k = 0; k <= stepsX; k++) {
        const dx = (xh - k * xStep - px) * invGx;
        const v = (valsX[k] += amp / (1 + dx * dx));
        if (v > maxX) maxX = v;
      }
    }
  }

  // Vertical F1 slice at fixed f2: binary-search peaks near f2 and pre-factor x Lorentzian!
  let maxY = 0;
  if (!isDOSY) {
    const xBand = 35 * gx;
    const xStart = lowerBoundF64(bxX, f2 - xBand);
    const xEnd = lowerBoundF64(bxX, f2 + xBand);
    valsY.fill(0);
    if (xStart < xEnd) {
      const yStep = (yh - yl) / stepsY;
      for (let j = xStart; j < xEnd; j++) {
        const dx = (f2 - bxX[j]) * invGx;
        const amp = bxW[j] / (1 + dx * dx);
        if (amp < 1e-4) continue;
        const py = bxY[j];
        for (let k = 0; k <= stepsY; k++) {
          const dy = (yl + k * yStep - py) * invGy;
          const v = (valsY[k] += amp / (1 + dy * dy));
          if (v > maxY) maxY = v;
        }
      }
    }
  }

  let els = geo._els;
  if (!els) {
    const lineV = svgEl('line', { y1: T, y2: T + ph, stroke: 'var(--hot)', 'stroke-width': '0.95', 'stroke-dasharray': '3 3', opacity: '0.72' });
    const lineH = svgEl('line', { x1: L, x2: L + pw, stroke: 'var(--hot)', 'stroke-width': '0.95', 'stroke-dasharray': '3 3', opacity: '0.72' });
    const pathX = svgEl('path', { fill: 'none', stroke: 'var(--hot)', 'stroke-width': '1.35', opacity: '0.92' });
    const pathY = svgEl('path', { fill: 'none', stroke: 'var(--hot)', 'stroke-width': '1.35', opacity: '0.92' });
    const coord = svgEl('text', {
      class: 'mono plot-label',
      x: (L + pw - 6).toFixed(1),
      y: (T + 14).toFixed(1),
      'font-size': '11',
      'font-weight': '650',
      'text-anchor': 'end',
      style: 'fill:var(--hot)',
    });
    layer.replaceChildren(lineV, lineH, pathX, pathY, coord);
    els = geo._els = { lineV, lineH, pathX, pathY, coord };
  }

  const sxStr = ptX.toFixed(1);
  const syStr = ptY.toFixed(1);
  els.lineV.setAttribute('x1', sxStr);
  els.lineV.setAttribute('x2', sxStr);
  els.lineH.setAttribute('y1', syStr);
  els.lineH.setAttribute('y2', syStr);

  if (maxX > 0.02) {
    let dX = '';
    const normX = Math.max(maxX, 0.25);
    const invNormX = 1 / normX;
    const scaleX = T - 9;
    const pxStep = pw / stepsX;
    for (let k = 0; k <= stepsX; k++) {
      const px = L + k * pxStep;
      const frac = valsX[k] * invNormX;
      const py = T - 2 - (frac < 1 ? frac : 1) * scaleX;
      dX += (k ? 'L' : 'M') + px.toFixed(1) + ' ' + py.toFixed(1);
    }
    els.pathX.setAttribute('d', dX);
  } else {
    els.pathX.removeAttribute('d');
  }

  if (maxY > 0.02 && !isDOSY) {
    let dY = '';
    const normY = Math.max(maxY, 0.25);
    const invNormY = 1 / normY;
    const scaleY = L - 7;
    const pyStep = ph / stepsY;
    for (let k = 0; k <= stepsY; k++) {
      const py = T + k * pyStep;
      const frac = valsY[k] * invNormY;
      const px = L - 2 - (frac < 1 ? frac : 1) * scaleY;
      dY += (k ? 'L' : 'M') + px.toFixed(1) + ' ' + py.toFixed(1);
    }
    els.pathY.setAttribute('d', dY);
  } else {
    els.pathY.removeAttribute('d');
  }

  els.coord.textContent = `F2 ${f2.toFixed(2)} · F1 ${f1.toFixed(isDOSY ? 2 : 1)}`;
}

/* ---------- structure (with stereobonds, Δδ heatmap, NOE distance arcs & bidirectional link rings) ---------- */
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

function resolveNoeRestraints() {
  if (!SPEC.noe_restraints?.length) return [];
  if (noeCache.has(SPEC)) return noeCache.get(SPEC);
  let out = SPEC.noe_restraints;
  if (NMR_LAB?.stereo?.estimateNOEDistances) {
    try {
      const est = NMR_LAB.stereo.estimateNOEDistances(SPEC.noe_restraints);
      if (Array.isArray(est?.restraints)) {
        out = est.restraints.map((r, idx) => {
          const orig = SPEC.noe_restraints[idx];
          return Number.isFinite(orig?.distanceA) ? { ...r, distanceA: orig.distanceA } : r;
        });
      }
    } catch {}
  }
  noeCache.set(SPEC, out);
  return out;
}

function renderMolBar() {
  const bar = $('#mol-bar');
  if (!bar) return;
  const m = SPEC.molecule;
  if (!m?.atoms?.length) {
    bar.innerHTML = '';
    return;
  }
  const btns = [];
  const hasPredictor = NMR_LAB?._has ? NMR_LAB._has.predictor : Boolean(NMR_LAB?.predictor?.compareShiftsToMolecule);
  if (hasPredictor && !quizMode) {
    btns.push(
      `<button type="button" class="mol-pill" data-mol-toggle="heatmap" aria-pressed="${heatmapOn}" title="${tr('切换预测 Δδ 热力图（预测值）', 'Toggle predicted Δδ heatmap')}">Δδ</button>`
    );
  }
  if (SPEC.noe_restraints?.length) {
    btns.push(
      `<button type="button" class="mol-pill" data-mol-toggle="noe" aria-pressed="${noeOverlayOn}" title="${tr('切换 NOE 空间距离弧', 'Toggle NOE distance arcs')}">NOE</button>`
    );
  }
  bar.innerHTML = btns.join('');
}

function updateMolLegend(kinds) {
  const LG = {
    cosy: { zh: 'COSY：H–H 偶合', en: 'COSY: H–H coupling' },
    hsqc: { zh: 'HSQC：H 直接连 C', en: 'HSQC: one-bond H–C' },
    hmbc: { zh: 'HMBC：H→C，2–3 键', en: 'HMBC: H→C, 2–3 bonds' },
    noe: { zh: 'NOE：空间接近', en: 'NOE: close in space' },
    h2bc: { zh: 'H2BC：选择性 2 键 H–C', en: 'H2BC: selective 2-bond H–C' },
    adequate: { zh: 'ADEQUATE：直接 C–C', en: 'ADEQUATE: direct C–C' },
    inadequate: { zh: 'INADEQUATE：C–C 骨架', en: 'INADEQUATE: C–C skeleton' },
  };
  const parts = [...kinds]
    .filter(k => LG[k])
    .map(k => `<span class="inl"><i style="border-color:var(--k-${k})"></i>${bi(LG[k])}</span>`);
  if (heatmapOn && heatmapCmp?.perAtomHeatmap) {
    const entry = hoverAtom ? heatmapCmp.perAtomHeatmap[hoverAtom] : null;
    if (entry && (entry.c13 || entry.h1)) {
      const segs = [];
      if (entry.c13) segs.push(`¹³C ${entry.c13.observed} vs ${entry.c13.predicted} (Δδ ${entry.c13.delta >= 0 ? '+' : ''}${entry.c13.delta.toFixed(1)})`);
      if (entry.h1) segs.push(`¹H ${entry.h1.observed} vs ${entry.h1.predicted} (Δδ ${entry.h1.delta >= 0 ? '+' : ''}${entry.h1.delta.toFixed(2)})`);
      parts.push(`<span class="mono" style="color:${esc(entry.color)}">${esc(hoverAtom)}: ${esc(segs.join(' · '))} (${tr('预测', 'predicted')})</span>`);
    } else {
      const maeC = heatmapCmp.c13?.MAE;
      const maeH = heatmapCmp.h1?.MAE;
      const stats = [
        Number.isFinite(maeC) ? `¹³C MAE ${maeC.toFixed(2)}` : '',
        Number.isFinite(maeH) ? `¹H MAE ${maeH.toFixed(2)}` : '',
      ].filter(Boolean).join(' · ');
      parts.push(
        `<span>Δδ (${tr('预测对比', 'predicted')}): <b style="color:#22c55e">●</b> ok <b style="color:#f59e0b">●</b> warn <b style="color:#ef4444">●</b> conflict${stats ? ' · ' + esc(stats) : ''}</span>`
      );
    }
  }
  $('#legend').innerHTML = parts.join('');
}

let lastMolKinds = new Set();

function drawMol() {
  const m = SPEC.molecule,
    box = $('#mol');
  const visible = m && (!usesReveal || quizMode || state().atoms.size > 0);
  box.parentElement.hidden = !visible;
  renderMolBar();
  if (!visible) {
    box.replaceChildren();
    $('#legend').replaceChildren();
    refreshMolDomCache();
    return;
  }
  if (heatmapOn && !heatmapCmp) heatmapCmp = computeHeatmapCmp(false);
  const W = Math.max(240, box.clientWidth - 12),
    H = Math.max(120, box.clientHeight - 4),
    s = stepNow(),
    st = state();
  const visibleAtoms = usesReveal && !quizMode ? m.atoms.filter(a => st.atoms.has(a.id)) : m.atoms;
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
    shown = id => !usesReveal || quizMode || st.atoms.has(id),
    isNew = id => usesReveal && !quizMode && (s.reveal?.atoms || []).includes(id);
  const lbl = a => a.label ?? (a.el && a.el !== 'C' ? a.el : '');
  let o = `<defs>${Object.keys(KINDS)
    .map(
      k =>
        `<marker id="ah-${k}" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0 0L10 5L0 10z" fill="var(--k-${k})"/></marker>`
    )
    .join('')}</defs>`;

  // Δδ Heatmap halos drawn underneath bonds so structure stays razor sharp
  if (heatmapOn && heatmapCmp?.perAtomHeatmap) {
    for (const a of m.atoms) {
      if (!shown(a.id)) continue;
      const hm = heatmapCmp.perAtomHeatmap[a.id];
      if (!hm || (!hm.c13 && !hm.h1)) continue;
      const [x, y] = P(a);
      const rad = ((13 + (hm.heat || 0) * 4) * fs) / 15;
      o += `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${rad.toFixed(1)}" fill="${esc(hm.color)}" fill-opacity="0.26" stroke="${esc(hm.color)}" stroke-width="1.8" stroke-opacity="0.78"/>`;
    }
  }

  for (const b of m.bonds || []) {
    if (!shown(b.a) || !shown(b.b) || (usesReveal && !quizMode && b.id && !st.bonds.has(b.id))) continue;
    const [ax, ay] = P(A[b.a]),
      [bx, by] = P(A[b.b]),
      len = Math.hypot(bx - ax, by - ay) || 1,
      ux = (bx - ax) / len,
      uy = (by - ay) / len;
    const ga = lbl(A[b.a]) ? ((6 + 4.2 * lbl(A[b.a]).length) * fs) / 15 : 0,
      gb = lbl(A[b.b]) ? ((6 + 4.2 * lbl(A[b.b]).length) * fs) / 15 : 0;
    const fresh = isNew(b.a) || isNew(b.b) || (!quizMode && (s.reveal?.bonds || []).includes(b.id));
    o += drawBondSvg(ax + ux * ga, ay + uy * ga, bx - ux * gb, by - uy * gb, ux, uy, b, fresh ? 'var(--hot)' : 'var(--ink)', fresh ? ' class="pop"' : '');
  }
  const hot = new Set(s.atoms || []);
  let atomNumbers = '';
  for (const a of m.atoms) {
    if (!shown(a.id)) continue;
    const [x, y] = P(a),
      t = lbl(a),
      rRing = (Math.max(15, 8 + 4.4 * t.length) * fs) / 15,
      qSel = quizMode && quizSelAtom === a.id;
    o += `<g class="atom-node${isNew(a.id) ? ' pop' : ''}${qSel ? ' quiz-sel' : ''}" data-atom-id="${esc(a.id)}">`;
    if (hot.has(a.id))
      o += `<circle class="pulse" cx="${x}" cy="${y}" r="${rRing}" fill="var(--hot-soft)" stroke="var(--hot)" stroke-width="1.6"/>`;
    // Always include lightweight .link-ring for zero-re-render bidirectional hover & quiz selection
    o += `<circle class="link-ring" cx="${x}" cy="${y}" r="${(rRing + 1).toFixed(1)}" fill="var(--linked-soft)" stroke="var(--linked)" stroke-width="1.8"/>`;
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
    const bidir = kind === 'cosy' || kind === 'noe' || kind === 'inadequate';
    const dashed = kind === 'noe' ? ' stroke-dasharray="4 2.5"' : '';
    o += `<path class="draw" pathLength="1" d="M${sx} ${sy}Q${(ax + bx) / 2 - uy * h * 1.45} ${(ay + by) / 2 + ux * h * 1.45} ${ex} ${ey}" fill="none" stroke="var(--k-${kind})" stroke-width="2"${dashed} marker-end="url(#ah-${kind})"${bidir ? ` marker-start="url(#ah-${kind})"` : ''}/>`;
  });

  // NOE Distance-Geometry Arcs from SPEC.noe_restraints
  if (noeOverlayOn && SPEC.noe_restraints?.length) {
    const restraints = resolveNoeRestraints();
    restraints.forEach((nr, k) => {
      const fId = nr.from || nr.pair?.[0],
        tId = nr.to || nr.pair?.[1];
      if (!A[fId] || !A[tId] || !shown(fId) || !shown(tId)) return;
      kinds.add('noe');
      const [ax, ay] = P(A[fId]),
        [bx, by] = P(A[tId]),
        len = Math.hypot(bx - ax, by - ay) || 1,
        ux = (bx - ax) / len,
        uy = (by - ay) / len,
        sg = k % 2 ? 1 : -1,
        h = Math.min(44, 18 + len * 0.24) * sg;
      const sx = ax + ux * 13 - uy * h * 0.25,
        sy = ay + uy * 13 + ux * h * 0.25,
        ex = bx - ux * 13 - uy * h * 0.25,
        ey = by - uy * 13 + ux * h * 0.25;
      const qx = (ax + bx) / 2 - uy * h * 1.4,
        qy = (ay + by) / 2 + ux * h * 1.4;
      const str = String(nr.strength || 'medium').toLowerCase();
      const sw = str === 'strong' || str === 's' ? 2.5 : str === 'weak' || str === 'w' || str === 'very_weak' ? 1.2 : 1.8;
      o += `<path d="M${sx.toFixed(1)} ${sy.toFixed(1)}Q${qx.toFixed(1)} ${qy.toFixed(1)} ${ex.toFixed(1)} ${ey.toFixed(1)}" fill="none" stroke="var(--k-noe)" stroke-width="${sw}" stroke-dasharray="4 2.5" marker-start="url(#ah-noe)" marker-end="url(#ah-noe)"/>`;
      const mx = 0.25 * sx + 0.5 * qx + 0.25 * ex;
      const my = 0.25 * sy + 0.5 * qy + 0.25 * ey;
      const distLbl = Number.isFinite(nr.distanceA) ? nr.distanceA.toFixed(1) + ' Å' : str.slice(0, 1).toUpperCase();
      atomNumbers += `<text class="mono plot-label" x="${mx.toFixed(1)}" y="${(my + 3).toFixed(1)}" font-size="10" font-weight="700" text-anchor="middle" style="fill:var(--k-noe)">${esc(distLbl)}</text>`;
    });
  }

  box.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${tr('已推出的结构', 'Structure so far')}">${o}${atomNumbers}</svg>`;
  lastMolKinds = kinds;
  updateMolLegend(kinds);
  refreshMolDomCache();
  if (hoverAtom || hoverPeak || quizSelAtom) applyLinkHighlight(hoverAtom, hoverPeak);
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

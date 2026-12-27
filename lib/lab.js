/* ---------- Interactive NMR Lab Drawer (v3.0 Pro) ---------- */
/* Classic browser JS snippet inlined inside player.html's single script tag.
   STRICT INVARIANTS: zero top-level import/export, zero network calls, NEVER emit table/tbody/tr. */

const LAB_PALETTE = [
  '#2563eb',
  '#0d9488',
  '#d97706',
  '#9333ea',
  '#e11d48',
  '#059669',
  '#4f46e5',
  '#ca8a04',
  '#0284c7',
  '#db2777',
];

const LAB_STATE = {
  _spec: null,
  tab: 'fid',
  fid: {
    specId: null,
    scenario: null,
    apod: 'em',
    lbHz: 0.6,
    zf: 2,
    removeGrpdly: true,
    ph0Deg: 0,
    ph1Deg: 0,
    baselineOn: false,
    cacheKey: null,
    cachedFid: null,
    cachedFidSvg: null,
    prePhaseKey: null,
    prePhase: null,
    lastAcme: null,
  },
  gsd: {
    specId: null,
    region: 'full',
    model: 'pseudo-voigt',
    hoverIdx: -1,
    cache: new Map(),
  },
  dnmr: {
    preset: null,
    tempK: 340,
    deltaG: 87.5,
    pA: 0.5,
    bfMHz: 400,
    ppmA: 2.96,
    ppmB: 2.8,
    slowRefKey: null,
    slowMax: 1e-9,
  },
  verify: {
    heatmapOn: false,
    useAllFinal: false,
    expandedAtom: null,
    selfCheck: false,
    predCache: null,
    resultCache: new Map(),
  },
  stereo: {
    mode: 'alkene',
    jHz: null,
    enSum: 0,
    noeStrength: 'weak',
    noeRatio: 0.35,
    noeRefDist: 2.5,
    activeNuc: null,
    coupledNuc: '13C',
    jMatchHz: null,
    shiftMatchPpm: null,
    dosyDemo: true,
  },
};

const labTraceCache = new WeakMap();
let labActiveContainer = null;
let labPatchRaf = 0;
let labPendingPatch = null;

function cancelLabPatchRaf() {
  if (labPatchRaf) {
    cancelAnimationFrame(labPatchRaf);
    labPatchRaf = 0;
  }
  labPendingPatch = null;
}

function scheduleLabPatch(fn) {
  labPendingPatch = fn;
  if (typeof requestAnimationFrame !== 'function') {
    const f = labPendingPatch;
    labPendingPatch = null;
    if (f && labActiveContainer) f();
    return;
  }
  if (labPatchRaf) return;
  labPatchRaf = requestAnimationFrame(() => {
    labPatchRaf = 0;
    const f = labPendingPatch;
    labPendingPatch = null;
    if (f && labActiveContainer) f();
  });
}

function cleanupLabPanel() {
  cancelLabPatchRaf();
  labActiveContainer = null;
}

function renderLabPanel(containerEl, ctx) {
  if (!containerEl || !ctx) return;
  cancelLabPatchRaf();
  labActiveContainer = containerEl;

  const S = ctx.SPEC || {};
  if (LAB_STATE._spec !== S) {
    LAB_STATE._spec = S;
    LAB_STATE.fid.cacheKey = null;
    LAB_STATE.fid.cachedFid = null;
    LAB_STATE.fid.cachedFidSvg = null;
    LAB_STATE.fid.prePhaseKey = null;
    LAB_STATE.fid.prePhase = null;
    LAB_STATE.gsd.cache.clear();
    LAB_STATE.dnmr.slowRefKey = null;
    LAB_STATE.verify.predCache = null;
    LAB_STATE.verify.resultCache.clear();
  }
  const LAB = ctx.NMR_LAB || {};
  const E =
    typeof ctx.esc === 'function'
      ? ctx.esc
      : v => String(v ?? '').replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]);
  const getLang = () => (typeof ctx.lang === 'function' ? ctx.lang() : 'zh');
  const T = (zh, en) => (typeof ctx.t === 'function' ? ctx.t(zh, en) : getLang() === 'en' ? en : zh);
  const pickBi = v => (typeof v === 'string' ? v : getLang() === 'en' ? v?.en || v?.zh || '' : v?.zh || v?.en || '');
  const spectra1D = (S.spectra || []).filter(sp => sp && sp.kind === '1d');

  // Helper: decode LTTB q16 trace in browser (cached via WeakMap)
  function decodeLabTrace(tr) {
    if (!tr) return null;
    if (Array.isArray(tr.xs) && Array.isArray(tr.ys) && tr.xs.length > 2) return { xs: tr.xs, ys: tr.ys };
    if (!tr.q16) return null;
    const hit = labTraceCache.get(tr);
    if (hit) return hit;
    try {
      const bin = atob(tr.q16);
      const bytes = new Uint8Array(bin.length);
      for (let k = 0; k < bin.length; k++) bytes[k] = bin.charCodeAt(k);
      const u16 = new Uint16Array(bytes.buffer);
      const m = Math.floor(u16.length / 2);
      const xs = new Float64Array(m);
      const ys = new Float64Array(m);
      const xSpan = tr.xHi - tr.xLo;
      const ySpan = tr.yMax - tr.yMin;
      for (let k = 0; k < m; k++) {
        xs[k] = tr.xHi - (u16[k * 2] / 65535) * xSpan;
        ys[k] = tr.yMin + (u16[k * 2 + 1] / 65535) * ySpan;
      }
      const res = { xs, ys };
      labTraceCache.set(tr, res);
      return res;
    } catch {
      return null;
    }
  }

  // Helper: downsample polyline into SVG path for crisp, lightweight DOM
  function buildSvgPath(xs, ys, xMap, yMap, maxPts) {
    const n = Math.min(xs.length, ys.length);
    if (!n) return '';
    const limit = maxPts || 680;
    if (n <= limit) {
      let d = '';
      for (let k = 0; k < n; k++) {
        d += (k === 0 ? 'M' : 'L') + xMap(xs[k]).toFixed(1) + ',' + yMap(ys[k]).toFixed(1);
      }
      return d;
    }
    // Min-max envelope per pixel bucket preserves sharp NMR spikes without aliasing!
    const buckets = Math.floor(limit / 2);
    const step = n / buckets;
    let d = '';
    let first = true;
    for (let b = 0; b < buckets; b++) {
      const i0 = Math.floor(b * step);
      const i1 = Math.min(n, Math.floor((b + 1) * step));
      if (i0 >= i1) continue;
      let minIdx = i0;
      let maxIdx = i0;
      for (let k = i0 + 1; k < i1; k++) {
        if (ys[k] < ys[minIdx]) minIdx = k;
        if (ys[k] > ys[maxIdx]) maxIdx = k;
      }
      const order = minIdx <= maxIdx ? [minIdx, maxIdx] : [maxIdx, minIdx];
      for (const idx of order) {
        d += (first ? 'M' : 'L') + xMap(xs[idx]).toFixed(1) + ',' + yMap(ys[idx]).toFixed(1);
        first = false;
      }
    }
    return d;
  }

  // Helper: map walkthrough peak assignments -> { c13: { atomId: ppm }, h1: { atomId: ppm } }
  function collectObservedAssignments(useAllFinal) {
    const hasQ = Boolean(document.querySelector('.question'));
    const useFinal = Boolean(useAllFinal) && !hasQ;
    let assignMap;
    let arrows = [];
    if (useFinal && Array.isArray(S.steps) && S.steps.length) {
      assignMap = Object.create(null);
      for (const st of S.steps) {
        if (st.assign) Object.assign(assignMap, st.assign);
        if (Array.isArray(st.arrows)) arrows.push(...st.arrows);
      }
    } else {
      const curState = typeof ctx.state === 'function' ? ctx.state() : { assign: {} };
      assignMap = curState?.assign || {};
      const assignedIds = new Set(Object.keys(assignMap));
      for (const st of S.steps || []) {
        if (!Array.isArray(st.arrows)) continue;
        // Include arrows whose atoms are already revealed or step has assigned peaks
        const stAssignKeys = Object.keys(st.assign || {});
        if (!stAssignKeys.length || stAssignKeys.every(k => assignedIds.has(k))) {
          arrows.push(...st.arrows);
        }
      }
    }

    const atoms = S.molecule?.atoms || [];
    const atomIds = new Set(atoms.map(a => a.id));
    const numToAtom = new Map();
    const labelToAtoms = new Map();
    for (const a of atoms) {
      if (a.num != null && a.num !== '') numToAtom.set(String(a.num), a.id);
      const mId = String(a.id).match(/^[A-Za-z]+(\d+[a-z]?)$/);
      if (mId && !numToAtom.has(mId[1])) numToAtom.set(mId[1], a.id);
      const lb = String(a.label || '')
        .replace(/[^A-Za-z0-9]/g, '')
        .toUpperCase();
      if (lb) {
        if (!labelToAtoms.has(lb)) labelToAtoms.set(lb, []);
        labelToAtoms.get(lb).push(a.id);
      }
    }

    function resolvePeakAtoms(peak, labelText) {
      if (Array.isArray(peak.atoms) && peak.atoms.length) {
        return peak.atoms.filter(id => atomIds.has(id));
      }
      const raw = String(labelText || '').trim();
      if (!raw) return [];
      const found = [];
      const pushUnique = id => {
        if (id && atomIds.has(id) && !found.includes(id)) found.push(id);
      };
      // Direct atom IDs (e.g. C1, C2, O4)
      for (const m of raw.matchAll(/\b([A-Z][a-z]?\d+[a-z]?)\b/g)) {
        if (atomIds.has(m[1])) pushUnique(m[1]);
      }
      // Carbon/Proton numbered refs like C-3, H-5, H-2/H-6, C3/C5
      for (const m of raw.matchAll(/\b[CH][-\s]?(\d+[a-z]?)(?:\s*[,/]\s*(?:[CH][-\s]?)?(\d+[a-z]?))?/gi)) {
        if (numToAtom.has(m[1])) pushUnique(numToAtom.get(m[1]));
        if (m[2] && numToAtom.has(m[2])) pushUnique(numToAtom.get(m[2]));
      }
      // Functional group labels: CHO, OCH3/OMe, OH, COOH
      const upper = raw.replace(/[^A-Za-z0-9]/g, '').toUpperCase();
      if (/CHO|ALDEHYDE/.test(upper)) (labelToAtoms.get('CHO') || []).forEach(pushUnique);
      if (/OCH3|OME|METHOXY/.test(upper)) {
        (labelToAtoms.get('OCH3') || labelToAtoms.get('OME') || labelToAtoms.get('CH3') || []).forEach(pushUnique);
      }
      if (/\bOH\b|PHENOL|HYDROX/.test(upper)) (labelToAtoms.get('OH') || []).forEach(pushUnique);
      if (/COOH|CO2H/.test(upper)) (labelToAtoms.get('COOH') || labelToAtoms.get('CO2H') || []).forEach(pushUnique);
      return found;
    }

    const c13 = Object.create(null);
    const h1 = Object.create(null);
    const allC13 = [];
    const allH1 = [];

    // Identify solvent peaks (from peak flags, IDs, notes, or step labels) so DP4+ fallback never includes them
    const SOLV_RE = /\b(CDCl3|CHCl3|CDCl_\{3\}|DMSO|DMSO-d6|H2O|D2O|HDO|CD3OD|CD2Cl2|C6D6|CD3CN|THF-d8|TMS|solvent)\b|溶剂|氯仿|水峰/i;
    const solventPeakIds = new Set();
    for (const st of S.steps || []) {
      for (const [pid, label] of Object.entries(st.assign || {})) {
        if (SOLV_RE.test(String(label || ''))) solventPeakIds.add(pid);
      }
    }
    const isSolventPeak = pk =>
      Boolean(
        pk.solvent ||
          pk.kind === 'solvent' ||
          solventPeakIds.has(pk.id) ||
          /^(cS|hS|solv\d*)$/i.test(String(pk.id || '')) ||
          SOLV_RE.test(String(pk.note || '')) ||
          SOLV_RE.test(String(pk.label || ''))
      );

    for (const sp of spectra1D) {
      for (const pk of sp.peaks || []) {
        const ppmVal = Number.isFinite(pk.ppm)
          ? pk.ppm
          : Array.isArray(pk.span) && pk.span.length >= 2
            ? 0.5 * (pk.span[0] + pk.span[1])
            : null;
        if (!Number.isFinite(ppmVal)) continue;
        if (!isSolventPeak(pk)) {
          if (sp.nucleus === '13C') allC13.push(ppmVal);
          if (sp.nucleus === '1H') allH1.push(ppmVal);
        }

        const lbl = assignMap[pk.id];
        if (!lbl && !(useFinal && Array.isArray(pk.atoms) && pk.atoms.length)) continue;
        const matched = resolvePeakAtoms(pk, lbl);
        for (const aid of matched) {
          if (sp.nucleus === '13C' && c13[aid] === undefined) c13[aid] = ppmVal;
          if (sp.nucleus === '1H' && h1[aid] === undefined) h1[aid] = ppmVal;
        }
      }
    }

    // Deduplicate correlations
    const seenArr = new Set();
    const uniqueArrows = [];
    for (const ar of arrows) {
      if (!ar || !ar.from || !ar.to) continue;
      const key = `${ar.kind || 'hmbc'}:${ar.from}:${ar.to}`;
      if (seenArr.has(key)) continue;
      seenArr.add(key);
      uniqueArrows.push(ar);
    }

    return {
      c13,
      h1,
      allC13,
      allH1,
      correlations: uniqueArrows,
      assignedCount: Object.keys(c13).length + Object.keys(h1).length,
      hasQuestion: hasQ,
    };
  }

  // Helper: render clean synthetic Lorentzian envelope for GSD when raw trace is absent
  function synthesizeEnvelopeFromPeaks(sp, loPpm, hiPpm, nPts) {
    const mhz = sp.mhz || (sp.nucleus === '13C' ? 100 : 400);
    const ppm = new Float64Array(nPts);
    const y = new Float64Array(nPts);
    const SPLIT = { d: 1, t: 2, q: 3, p: 4, quint: 4, sext: 5, sept: 6 };
    const binom = (n, k) => {
      let r = 1;
      for (let i = 1; i <= k; i++) r = (r * (n - k + i)) / i;
      return r;
    };
    const lines = [];
    for (const p of sp.peaks || []) {
      const area = p.nH ?? p.intensity ?? 1;
      if (Array.isArray(p.span) && p.span.length >= 2) {
        const pHi = Math.max(p.span[0], p.span[1]);
        const pLo = Math.min(p.span[0], p.span[1]);
        const nSub = 3;
        const step = (pHi - pLo) / nSub;
        const fwhm = Math.max(step * 1.1, 2.5 / mhz);
        for (let k = 0; k < nSub; k++) {
          lines.push({ ppm: pLo + step * (k + 0.5), h: area / nSub, fwhm });
        }
        continue;
      }
      if (!Number.isFinite(p.ppm)) continue;
      const multStr = String(p.mult || 's');
      const toks = multStr.match(/sext|sept|quint|br|[sdtqpm]/g) || ['s'];
      const J = Array.isArray(p.J) ? p.J.map(Number).filter(Number.isFinite) : [];
      const groups = toks.filter(tk => SPLIT[tk]);
      let ls = [{ o: 0, w: 1 }];
      if (groups.length && groups.length === J.length) {
        let ji = 0;
        for (const tk of groups) {
          const ns = SPLIT[tk];
          const jv = J[ji++];
          if (ls.length * (ns + 1) > 64) {
            ls = [{ o: 0, w: 1 }];
            break;
          }
          const nl = [];
          for (const l of ls) {
            for (let k = 0; k <= ns; k++) nl.push({ o: l.o + (k - ns / 2) * jv, w: (l.w * binom(ns, k)) / 2 ** ns });
          }
          ls = nl;
        }
      }
      const lwHz = p.lw ?? (toks.includes('br') || toks.includes('m') ? 6 : sp.nucleus === '13C' ? 2.0 : 1.4);
      const fwhm = Math.max((hiPpm - loPpm) / 140, lwHz / mhz);
      for (const l of ls) {
        const c = p.ppm + l.o / mhz;
        if (c >= loPpm - fwhm * 3 && c <= hiPpm + fwhm * 3) {
          lines.push({ ppm: c, h: area * l.w, fwhm });
        }
      }
    }

    const denom = Math.max(1, nPts - 1);
    for (let i = 0; i < nPts; i++) {
      const x = hiPpm - ((hiPpm - loPpm) * i) / denom;
      ppm[i] = x;
      let val = 0;
      for (const l of lines) {
        const u = (2 * (x - l.ppm)) / l.fwhm;
        val += l.h / (1 + u * u);
      }
      y[i] = val;
    }
    return { ppm, y };
  }

  // ==================== TAB 1: FID LAB (Split Pre-Phase FFT Cache) ====================
  function getFidApodSpec(st) {
    return st.apod === 'none'
      ? { type: 'none' }
      : st.apod === 'em'
        ? { type: 'exponential', lbHz: st.lbHz }
        : st.apod === 'gm'
          ? { type: 'gaussian', lbHz: Math.max(0.2, st.lbHz), gb: 0.18 }
          : st.apod === 'sine'
            ? { type: 'sineBell', ssb: 2 }
            : { type: 'shiftedSine2', ssb: 2 };
  }

  function ensureFidPrePhase(sp, st) {
    const hasSpecFid = Boolean(sp.fid && (sp.fid.re?.length || sp.fid.real?.length));
    if (!st.scenario || (st.scenario === 'spec-fid' && !hasSpecFid)) {
      st.scenario = hasSpecFid ? 'spec-fid' : 'phase';
    }
    const cacheKey = `${sp.id}|${st.scenario}`;
    let fidObj = st.cacheKey === cacheKey ? st.cachedFid : null;
    if (!fidObj) {
      if (st.scenario === 'spec-fid' && hasSpecFid) {
        fidObj = {
          re: sp.fid.re || sp.fid.real,
          im: sp.fid.im || sp.fid.imag || new Float64Array((sp.fid.re || sp.fid.real).length),
          swHz: sp.fid.swHz,
          bfMHz: sp.fid.sfo1MHz || sp.fid.bfMHz || sp.mhz || 400,
          o1p: sp.fid.o1p,
          grpdly: sp.fid.grpdly || 0,
          provenance: { simulated: Boolean(sp.fid.simulated || !sp.fid.src) },
        };
      } else {
        const bfMHz = sp.mhz || (sp.nucleus === '13C' ? 100.6 : 400);
        const nPoints = 2048;
        const isC13 = sp.nucleus === '13C';
        const lbHz = isC13 ? Math.max(3.5, Math.round((bfMHz * 220) / nPoints)) : 2.5;
        const synOpts = { bfMHz, nucleus: sp.nucleus || '1H', nPoints, lbHz };
        if (st.scenario === 'phase') {
          synOpts.ph0Deg = 65;
          synOpts.ph1Deg = -35;
        } else if (st.scenario === 'bruker') {
          synOpts.grpdly = 67.98;
          synOpts.dcRe = 0.25;
          synOpts.dcIm = -0.18;
        } else if (st.scenario === 'noisy') {
          synOpts.noiseLevel = 0.14;
          synOpts.ph0Deg = 38;
          synOpts.ph1Deg = -18;
          synOpts.seed = 42;
        }
        fidObj = LAB.dsp.synthesizeFIDFromPeaks(sp.peaks || [], synOpts);
      }
      // Pre-build time-domain FID SVG paths once per (spId, scenario)
      const fidN = fidObj.re.length;
      const fidIdx = new Float64Array(fidN);
      let fidAbsMax = 1e-9;
      for (let k = 0; k < fidN; k++) {
        fidIdx[k] = k;
        const ar = Math.abs(fidObj.re[k]);
        const ai = Math.abs(fidObj.im[k]);
        if (ar > fidAbsMax) fidAbsMax = ar;
        if (ai > fidAbsMax) fidAbsMax = ai;
      }
      const fw = 640,
        fh = 114;
      const fx = k => 12 + (k / Math.max(1, fidN - 1)) * (fw - 24);
      const fy = v => 54 - (v / fidAbsMax) * 42;
      const fidPathRe = buildSvgPath(fidIdx, fidObj.re, fx, fy, 640);
      const fidPathIm = buildSvgPath(fidIdx, fidObj.im, fx, fy, 420);
      const aqMs = ((fidObj.aqTimeSec || fidN / (fidObj.swHz || 4000)) * 1000).toFixed(0);
      const grpdlyVal = Number(fidObj.grpdly || 0);
      const grpdlyMarker =
        grpdlyVal > 0 && grpdlyVal < fidN
          ? `<line x1="${fx(grpdlyVal).toFixed(1)}" y1="10" x2="${fx(grpdlyVal).toFixed(1)}" y2="98" stroke="var(--lab-warn)" stroke-dasharray="3 2" stroke-width="1.2"/><text x="${(fx(grpdlyVal) + 4).toFixed(1)}" y="20" font-size="9.5" fill="var(--lab-warn)">GRPDLY=${grpdlyVal.toFixed(1)}</text>`
          : '';
      st.cacheKey = cacheKey;
      st.cachedFid = fidObj;
      st.cachedFidSvg = { fw, fh, fidN, aqMs, fidPathRe, fidPathIm, grpdlyMarker };
      st.prePhaseKey = null;
      st.prePhase = null;
      st.lastAcme = null;
    }

    const gbVal = st.apod === 'gm' ? 0.18 : 0;
    const prePhaseKey = `${sp.id}|${st.scenario}|${st.apod}|${st.lbHz}|${gbVal}|${st.zf}|${st.removeGrpdly ? 1 : 0}`;
    if (st.prePhaseKey !== prePhaseKey || !st.prePhase) {
      const baseProc = LAB.dsp.processFID(fidObj, {
        removeDC: true,
        removeGroupDelay: st.removeGrpdly,
        apodization: getFidApodSpec(st),
        zeroFill: st.zf,
        ph0Deg: 0,
        ph1Deg: 0,
        pivotFrac: 0.5,
        baseline: false,
      });
      const sw = 640,
        sh = 186;
      const pHi = baseProc.ppm[0];
      const pLo = baseProc.ppm[baseProc.ppm.length - 1];
      const pSpan = Math.max(1e-6, pHi - pLo);
      const sx = p => 14 + ((pHi - p) / pSpan) * (sw - 28);
      let ticksHtml = '';
      for (let ti = 0; ti <= 5; ti++) {
        const pv = pHi - (pSpan * ti) / 5;
        const tx = sx(pv);
        ticksHtml += `<line x1="${tx.toFixed(1)}" y1="${sh - 24}" x2="${tx.toFixed(1)}" y2="${sh - 19}" stroke="var(--line)"/><text x="${tx.toFixed(1)}" y="${sh - 7}" font-size="10" text-anchor="${ti === 0 ? 'start' : ti === 5 ? 'end' : 'middle'}">${pv.toFixed(1)}</text>`;
      }
      st.prePhaseKey = prePhaseKey;
      st.prePhase = {
        ppm: baseProc.ppm,
        reFFT: baseProc.real,
        imFFT: baseProc.imag,
        fid: fidObj,
        paramsBase: baseProc.paramsApplied,
        baseSteps: baseProc.provenance?.processingSteps || [],
        simulated: Boolean(baseProc.provenance?.simulated),
        sw,
        sh,
        pHi,
        pLo,
        pSpan,
        ticksHtml,
      };
    }
    return { fidObj, pre: st.prePhase, fidSvg: st.cachedFidSvg, hasSpecFid };
  }

  function computeFidPhased(pre, st) {
    // Fast path: skip DC -> GRPDLY -> apod -> ZF -> FFT completely when only PH0/PH1/ALS changes!
    let phasedRe = pre.reFFT;
    const steps = pre.baseSteps.slice();
    if (st.ph0Deg !== 0 || st.ph1Deg !== 0) {
      const ph = LAB.dsp.phaseCorrect(pre.reFFT, pre.imFFT, st.ph0Deg, st.ph1Deg, 0.5);
      phasedRe = ph.re;
      steps.push(`phaseCorrect(ph0=${st.ph0Deg}deg, ph1=${st.ph1Deg}deg, pivot=0.5)`);
    }
    let finalReal = phasedRe;
    let baseline = null;
    if (st.baselineOn) {
      const als = LAB.dsp.baselineALS(phasedRe, { lambda: 1e5, p: 0.005, maxIter: 14 });
      finalReal = als.corrected;
      baseline = als.baseline;
      steps.push(`baselineALS(method=${als.method}, iter=${als.iterations})`);
    }
    const len = finalReal.length;
    let posArea = 0,
      negArea = 0,
      maxReal = -Infinity,
      minReal = Infinity;
    for (let k = 0; k < len; k++) {
      const v = finalReal[k];
      if (v >= 0) posArea += v;
      else negArea += -v;
      if (v > maxReal) maxReal = v;
      if (v < minReal) minReal = v;
    }
    const posPct = posArea + negArea > 0 ? (posArea / (posArea + negArea)) * 100 : 100;
    const edgeN = Math.min(64, Math.floor(len / 8));
    let edgeSq = 0;
    for (let k = 0; k < edgeN; k++) edgeSq += finalReal[k] * finalReal[k];
    const edgeRms = Math.sqrt(edgeSq / Math.max(1, edgeN));
    const snr = edgeRms > 1e-9 ? Math.min(9999, maxReal / edgeRms) : 9999;

    const { sw, sh, pHi, pSpan } = pre;
    const yHi = Math.max(maxReal, 1e-6);
    const yLo = Math.min(minReal, -0.08 * yHi);
    const ySpan = Math.max(1e-9, yHi - yLo);
    const sx = p => 14 + ((pHi - p) / pSpan) * (sw - 28);
    const sy = v => 14 + ((yHi - v) / ySpan) * (sh - 38);
    const specPath = buildSvgPath(pre.ppm, finalReal, sx, sy, 760);
    const basePath = baseline ? buildSvgPath(pre.ppm, baseline, sx, sy, 320) : '';
    const zeroY = sy(0);
    return { posPct, snr, specPath, basePath, zeroY, steps };
  }

  function patchFidFast() {
    if (!LAB.dsp || !spectra1D.length || LAB_STATE.tab !== 'fid') return;
    const st = LAB_STATE.fid;
    const sp = spectra1D.find(s => s.id === st.specId) || spectra1D[0];
    const { pre } = ensureFidPrePhase(sp, st);
    const res = computeFidPhased(pre, st);
    const specPathEl = containerEl.querySelector('[data-fid-el="spec"]');
    if (!specPathEl) {
      draw();
      return;
    }
    specPathEl.setAttribute('d', res.specPath);
    const zeroEl = containerEl.querySelector('[data-fid-el="zero"]');
    if (zeroEl) {
      const zy = res.zeroY.toFixed(1);
      zeroEl.setAttribute('y1', zy);
      zeroEl.setAttribute('y2', zy);
    }
    const baseEl = containerEl.querySelector('[data-fid-el="base"]');
    if (baseEl) {
      if (res.basePath) baseEl.setAttribute('d', res.basePath);
      else baseEl.removeAttribute('d');
    }
    const setTxt = (sel, txt) => {
      const el = containerEl.querySelector(sel);
      if (el) el.textContent = txt;
    };
    setTxt('[data-lab-live="fid-lb"]', `${st.lbHz.toFixed(1)} Hz`);
    setTxt('[data-lab-live="fid-ph0"]', `${st.ph0Deg.toFixed(1)}°`);
    setTxt('[data-lab-live="fid-ph1"]', `${st.ph1Deg.toFixed(1)}°`);
    setTxt('[data-fid-el="kpi-ph"]', `${st.ph0Deg.toFixed(1)}° / ${st.ph1Deg.toFixed(1)}°`);
    setTxt('[data-fid-el="kpi-pos"]', `${res.posPct.toFixed(1)}%`);
    setTxt('[data-fid-el="kpi-snr"]', res.snr >= 999 ? '>1000' : res.snr.toFixed(1));
    setTxt('[data-fid-el="kpi-grp"]', pre.paramsBase.grpdlyRemoved ? pre.paramsBase.grpdlyRemoved.toFixed(2) : '0');
    const stepsEl = containerEl.querySelector('[data-fid-el="steps"]');
    if (stepsEl) {
      const stepStr = res.steps.join('\x00');
      if (stepsEl.dataset.sig !== stepStr) {
        stepsEl.dataset.sig = stepStr;
        stepsEl.innerHTML = res.steps.map(step => `<span class="lab-step-chip">${E(step)}</span>`).join('');
      }
    }
  }

  function renderFidTab() {
    if (!LAB.dsp) {
      return `<div class="lab-note warn">${E(T('当前精简构建未包含 DSP 引擎。', 'DSP engine is unavailable in this lite build.'))}</div>`;
    }
    if (!spectra1D.length) {
      return `<div class="lab-note">${E(T('当前案例没有 1D 谱图可用于 FID 实验。', 'No 1D spectra available in this walkthrough for FID Lab.'))}</div>`;
    }
    const st = LAB_STATE.fid;
    const defaultSp = (ctx.activeSpec && ctx.activeSpec.kind === '1d' ? ctx.activeSpec : spectra1D[0]) || spectra1D[0];
    if (!st.specId || !spectra1D.some(s => s.id === st.specId)) st.specId = defaultSp.id;
    const sp = spectra1D.find(s => s.id === st.specId) || defaultSp;

    const { pre, fidSvg, hasSpecFid } = ensureFidPrePhase(sp, st);
    const res = computeFidPhased(pre, st);
    const { fw, fh, fidN, aqMs, fidPathRe, fidPathIm, grpdlyMarker } = fidSvg;
    const { sw, sh, ticksHtml } = pre;

    const isSim = pre.simulated;
    const badgeHtml = isSim
      ? `<span class="lab-badge lab-badge-sim">SIMULATED · FID</span>`
      : `<span class="lab-badge lab-badge-meas">MEASURED FID</span>`;

    const specOpts = spectra1D
      .map(s => `<option value="${E(s.id)}"${s.id === sp.id ? ' selected' : ''}>${E(s.nucleus || '1D')} (${E(s.id)})</option>`)
      .join('');

    const scenarioOpts = [
      hasSpecFid ? ['spec-fid', T('载入谱图原始 FID', 'Loaded Spectrum FID')] : null,
      ['phase', T('相位扭曲练习 FID (+65°/-35°)', 'Phase-Twisted Practice FID (+65°/-35°)')],
      ['bruker', T('Bruker 数字滤波 (GRPDLY=67.98)', 'Bruker Digital Filter (GRPDLY=67.98)')],
      ['noisy', T('低信噪比含噪 FID', 'Low-SNR Noisy FID')],
      ['clean', T('干净参考合成 FID', 'Clean Synthetic FID')],
    ]
      .filter(Boolean)
      .map(([v, label]) => `<option value="${v}"${st.scenario === v ? ' selected' : ''}>${E(label)}</option>`)
      .join('');

    const apodOpts = [
      ['em', T('指数加宽 (EM)', 'Exponential (EM)')],
      ['gm', T('高斯窗 (GM)', 'Gaussian (GM)')],
      ['sine', T('正弦钟 (SINE)', 'Sine-Bell (SINE)')],
      ['qsine', T('移位正弦平方 (QSINE)', 'Shifted Sine² (QSINE)')],
      ['none', T('无窗函数 (None)', 'None (Boxcar)')],
    ]
      .map(([v, label]) => `<option value="${v}"${st.apod === v ? ' selected' : ''}>${E(label)}</option>`)
      .join('');

    const zfPills = [1, 2, 4]
      .map(z => `<button type="button" class="lab-pill${st.zf === z ? ' active' : ''}" data-fid-zf="${z}">${z}×</button>`)
      .join('');

    const stepsHtml = res.steps.map(step => `<span class="lab-step-chip">${E(step)}</span>`).join('');

    return `
      <div class="lab-card">
        <div class="lab-card-head">
          <span class="lab-card-title">${E(T('TopSpin 风格 FID 交互处理台', 'TopSpin-Style FID Processing Sandbox'))}</span>
          ${badgeHtml}
        </div>
        <div class="lab-controls">
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('来源谱图', 'Spectrum'))}</span></label>
            <select class="lab-select" data-fid-ctrl="specId">${specOpts}</select>
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('练习场景', 'FID Scenario'))}</span></label>
            <select class="lab-select" data-fid-ctrl="scenario">${scenarioOpts}</select>
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('窗函数 (Apod)', 'Apodization'))}</span></label>
            <select class="lab-select" data-fid-ctrl="apod">${apodOpts}</select>
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>LB (Hz)</span><span class="lab-ctrl-val" data-lab-live="fid-lb">${st.lbHz.toFixed(1)} Hz</span></label>
            <input type="range" class="lab-range" min="0" max="10" step="0.1" value="${st.lbHz}" data-fid-ctrl="lbHz" />
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>PH0 (°)</span><span class="lab-ctrl-val" data-lab-live="fid-ph0">${st.ph0Deg.toFixed(1)}°</span></label>
            <input type="range" class="lab-range" min="-180" max="180" step="1" value="${st.ph0Deg}" data-fid-ctrl="ph0Deg" />
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>PH1 (°)</span><span class="lab-ctrl-val" data-lab-live="fid-ph1">${st.ph1Deg.toFixed(1)}°</span></label>
            <input type="range" class="lab-range" min="-180" max="180" step="1" value="${st.ph1Deg}" data-fid-ctrl="ph1Deg" />
          </div>
        </div>
        <div class="lab-actions">
          <span class="lab-ctrl-label">ZF:</span>
          <div class="lab-pill-row">${zfPills}</div>
          <button type="button" class="lab-btn${st.removeGrpdly ? ' active' : ''}" data-fid-action="toggle-grpdly">GRPDLY: ${st.removeGrpdly ? 'ON' : 'OFF'}</button>
          <button type="button" class="lab-btn primary" data-fid-action="acme">${E(T('自动相位 (ACME)', 'Auto-Phase (ACME)'))}</button>
          <button type="button" class="lab-btn${st.baselineOn ? ' active' : ''}" data-fid-action="toggle-als">${E(T('ALS 基线校正', 'ALS Baseline'))}</button>
          <button type="button" class="lab-btn" data-fid-action="reset">${E(T('重置', 'Reset'))}</button>
        </div>
        <div class="lab-body" data-lab-live="fid-out">
          <div class="lab-plot-box">
            <div class="lab-plot-head">
              <span>${E(T('时域 FID（实部 / 虚部）', 'Time-Domain FID (Re / Im)'))}</span>
              <span>N=${fidN} · AQ=${aqMs} ms · SW=${(pre.paramsBase.swHz / 1000).toFixed(2)} kHz</span>
            </div>
            <svg class="lab-svg" viewBox="0 0 ${fw} ${fh}" role="img" aria-label="Time-domain FID">
              <line x1="12" y1="54" x2="${fw - 12}" y2="54" stroke="var(--line)" stroke-dasharray="2 3"/>
              <path d="${fidPathIm}" fill="none" stroke="var(--muted)" stroke-width="0.9" opacity="0.4"/>
              <path d="${fidPathRe}" fill="none" stroke="var(--lab-acc)" stroke-width="1.25"/>
              ${grpdlyMarker}
              <text x="14" y="${fh - 4}" font-size="9.5">t = 0 ms</text>
              <text x="${fw - 14}" y="${fh - 4}" font-size="9.5" text-anchor="end">t = ${aqMs} ms</text>
            </svg>
          </div>
          <div class="lab-plot-box">
            <div class="lab-plot-head">
              <span>${E(T('频域 FFT 处理谱图（δ ppm 右→左）', 'Frequency-Domain Processed Spectrum (δ ppm)'))}</span>
              <span>${E(sp.nucleus || '1H')} · ${pre.paramsBase.bfMHz.toFixed(1)} MHz · SI=${pre.ppm.length}</span>
            </div>
            <svg class="lab-svg" viewBox="0 0 ${sw} ${sh}" role="img" aria-label="Processed NMR spectrum">
              <line data-fid-el="zero" x1="14" y1="${res.zeroY.toFixed(1)}" x2="${sw - 14}" y2="${res.zeroY.toFixed(1)}" stroke="var(--line)" stroke-dasharray="2 3"/>
              <path data-fid-el="base" ${res.basePath ? `d="${res.basePath}" ` : ''}fill="none" stroke="var(--lab-warn)" stroke-width="1.2" stroke-dasharray="4 3"/>
              <path data-fid-el="spec" d="${res.specPath}" fill="none" stroke="var(--trace, var(--lab-acc))" stroke-width="1.4"/>
              <line x1="14" y1="${sh - 24}" x2="${sw - 14}" y2="${sh - 24}" stroke="var(--line)"/>
              ${ticksHtml}
            </svg>
          </div>
          <div class="lab-kpis">
            <div class="lab-kpi"><span class="lab-kpi-k">PH0 / PH1</span><span class="lab-kpi-v" data-fid-el="kpi-ph">${st.ph0Deg.toFixed(1)}° / ${st.ph1Deg.toFixed(1)}°</span></div>
            <div class="lab-kpi"><span class="lab-kpi-k">${E(T('正吸收占比', 'Pos Dominance'))}</span><span class="lab-kpi-v" data-fid-el="kpi-pos">${res.posPct.toFixed(1)}%</span></div>
            <div class="lab-kpi"><span class="lab-kpi-k">SNR (est)</span><span class="lab-kpi-v" data-fid-el="kpi-snr">${res.snr >= 999 ? '>1000' : res.snr.toFixed(1)}</span></div>
            <div class="lab-kpi"><span class="lab-kpi-k">GRPDLY</span><span class="lab-kpi-v" data-fid-el="kpi-grp">${pre.paramsBase.grpdlyRemoved ? pre.paramsBase.grpdlyRemoved.toFixed(2) : '0'}</span></div>
          </div>
          <div class="lab-steps" data-fid-el="steps">${stepsHtml}</div>
        </div>
      </div>`;
  }

  // ==================== TAB 2: GSD DECONVOLUTION ====================
  function renderGsdTab() {
    if (!LAB.dsp) {
      return `<div class="lab-note warn">${E(T('当前精简构建未包含 GSD 引擎。', 'GSD engine is unavailable in this lite build.'))}</div>`;
    }
    if (!spectra1D.length) {
      return `<div class="lab-note">${E(T('当前案例没有 1D 谱图可用于 GSD 分峰。', 'No 1D spectra available for GSD deconvolution.'))}</div>`;
    }
    const st = LAB_STATE.gsd;
    const defaultSp = (ctx.activeSpec && ctx.activeSpec.kind === '1d' ? ctx.activeSpec : spectra1D[0]) || spectra1D[0];
    if (!st.specId || !spectra1D.some(s => s.id === st.specId)) {
      st.specId = defaultSp.id;
      st.region = 'full';
      st.hoverIdx = -1;
    }
    const sp = spectra1D.find(s => s.id === st.specId) || defaultSp;
    const peaks = sp.peaks || [];

    // Build selectable regions: Full + any multiplet / peak zoom window
    const validRegions = new Set(['full']);
    const regionOptions = [['full', T('全谱范围 (Full)', 'Full Spectrum')]];
    for (const pk of peaks) {
      const pCenter = Number.isFinite(pk.ppm) ? pk.ppm : Array.isArray(pk.span) ? 0.5 * (pk.span[0] + pk.span[1]) : null;
      if (!Number.isFinite(pCenter)) continue;
      const key = `peak:${pk.id}`;
      validRegions.add(key);
      regionOptions.push([key, `${pk.id} · δ ${pCenter.toFixed(2)} ppm${pk.mult ? ' (' + pk.mult + ')' : ''}`]);
    }
    if (!validRegions.has(st.region)) st.region = 'full';

    let hiPpm = Array.isArray(sp.range) ? Math.max(sp.range[0], sp.range[1]) : 10;
    let loPpm = Array.isArray(sp.range) ? Math.min(sp.range[0], sp.range[1]) : 0;
    if (st.region.startsWith('peak:')) {
      const pid = st.region.slice(5);
      const pk = peaks.find(p => p.id === pid);
      if (pk) {
        const halfWin = sp.nucleus === '13C' ? 4.0 : 0.28;
        if (Array.isArray(pk.span)) {
          hiPpm = Math.max(pk.span[0], pk.span[1]) + halfWin * 0.5;
          loPpm = Math.min(pk.span[0], pk.span[1]) - halfWin * 0.5;
        } else if (Number.isFinite(pk.ppm)) {
          hiPpm = pk.ppm + halfWin;
          loPpm = pk.ppm - halfWin;
        }
      }
    }

    const gsdCacheKey = `${sp.id}|${st.region}|${st.model}`;
    let gsdEntry = st.cache.get(gsdCacheKey);
    if (!gsdEntry) {
      const decodedTrace = decodeLabTrace(sp.trace);
      let inPpm;
      let inY;
      let sourceKind = 'envelope';
      if (decodedTrace && decodedTrace.xs.length >= 16) {
        const xsCrop = [];
        const ysCrop = [];
        for (let k = 0; k < decodedTrace.xs.length; k++) {
          const xv = decodedTrace.xs[k];
          if (xv >= loPpm && xv <= hiPpm) {
            xsCrop.push(xv);
            ysCrop.push(decodedTrace.ys[k]);
          }
        }
        if (xsCrop.length >= 16) {
          inPpm = Float64Array.from(xsCrop);
          inY = Float64Array.from(ysCrop);
          sourceKind = 'trace';
        }
      }
      if (!inPpm) {
        const env = synthesizeEnvelopeFromPeaks(sp, loPpm, hiPpm, 420);
        inPpm = env.ppm;
        inY = env.y;
      }
      const gsdOpts = { bfMHz: sp.mhz || (sp.nucleus === '13C' ? 100 : 400), maxPeaks: 24 };
      if (st.model === 'lorentzian' || st.model === 'gaussian') gsdOpts.model = st.model;
      const gsd = LAB.dsp.deconvolveGSD(inPpm, inY, gsdOpts);
      gsdEntry = { inPpm, inY, sourceKind, gsd };
      if (st.cache.size >= 16) st.cache.delete(st.cache.keys().next().value);
      st.cache.set(gsdCacheKey, gsdEntry);
    }
    const { inPpm, inY, gsd } = gsdEntry;
    const sourceLabel =
      gsdEntry.sourceKind === 'trace'
        ? T('实测轨迹 LTTB 解压', 'Measured Trace (LTTB)')
        : T('峰表合成包络（示意）', 'Peak-List Lorentzian Envelope');

    // SVG Geometry: top main fit + bottom residual
    const W = 640;
    const H = 272;
    const topT = 14;
    const topB = 172;
    const resT = 194;
    const resB = 248;
    const pHi = Math.max(inPpm[0], inPpm[inPpm.length - 1]);
    const pLo = Math.min(inPpm[0], inPpm[inPpm.length - 1]);
    const pSpan = Math.max(1e-6, pHi - pLo);

    let yMax = 1e-9;
    let resMax = 1e-9;
    for (let k = 0; k < inY.length; k++) {
      if (inY[k] > yMax) yMax = inY[k];
      if (gsd.composite[k] > yMax) yMax = gsd.composite[k];
      const ar = Math.abs(gsd.residual[k] || 0);
      if (ar > resMax) resMax = ar;
    }
    const resScale = Math.max(resMax, yMax * 0.04);

    const xMap = p => 14 + ((pHi - p) / pSpan) * (W - 28);
    const yMap = v => topB - (Math.max(0, v) / yMax) * (topB - topT);
    const rMid = 0.5 * (resT + resB);
    const rMap = v => rMid - (v / resScale) * ((resB - resT) * 0.44);

    const inputPath = buildSvgPath(inPpm, inY, xMap, yMap, 600);
    const compPath = buildSvgPath(inPpm, gsd.composite, xMap, yMap, 600);
    const resPath = buildSvgPath(inPpm, gsd.residual, xMap, rMap, 600);

    let totalArea = 0;
    for (const c of gsd.components) totalArea += Math.max(0, c.area || 0);

    let compSvgs = '';
    let compCards = '';
    gsd.components.forEach((c, idx) => {
      const col = LAB_PALETTE[idx % LAB_PALETTE.length];
      const cPath = buildSvgPath(inPpm, c.curve, xMap, yMap, 340);
      const fillPath = cPath ? `${cPath}L${xMap(inPpm[inPpm.length - 1]).toFixed(1)},${topB}L${xMap(inPpm[0]).toFixed(1)},${topB}Z` : '';
      const hlClass = st.hoverIdx === idx ? ' is-hl' : st.hoverIdx >= 0 ? ' is-dim' : '';
      compSvgs += `<g class="lab-gsd-comp${hlClass}" data-gsd-comp="${idx}">
        <path d="${fillPath}" fill="${col}" fill-opacity="0.16" stroke="none"/>
        <path d="${cPath}" fill="none" stroke="${col}" stroke-width="1.35"/>
      </g>`;

      const areaPct = totalArea > 0 ? (c.area / totalArea) * 100 : 0;
      compCards += `<div class="lab-comp-card${st.hoverIdx === idx ? ' is-hl' : ''}" data-gsd-card="${idx}">
        <div class="lab-comp-top">
          <span><span class="lab-swatch" style="background:${col}"></span> #${idx + 1} · δ ${c.ppm.toFixed(3)}</span>
          <span>${areaPct.toFixed(1)}%</span>
        </div>
        <div class="lab-comp-meta">
          <span>FWHM ${c.fwhmHz.toFixed(1)} Hz</span>
          <span>η=${Math.round(c.eta * 100)}%G</span>
          <span>H=${c.height.toFixed(2)}</span>
        </div>
      </div>`;
    });

    let ticksHtml = '';
    for (let ti = 0; ti <= 5; ti++) {
      const pv = pHi - (pSpan * ti) / 5;
      const tx = xMap(pv);
      ticksHtml += `<line x1="${tx.toFixed(1)}" y1="${resB}" x2="${tx.toFixed(1)}" y2="${resB + 5}" stroke="var(--line)"/><text x="${tx.toFixed(1)}" y="${H - 5}" font-size="10" text-anchor="${ti === 0 ? 'start' : ti === 5 ? 'end' : 'middle'}">${pv.toFixed(2)}</text>`;
    }

    const specOpts = spectra1D
      .map(s => `<option value="${E(s.id)}"${s.id === sp.id ? ' selected' : ''}>${E(s.nucleus || '1D')} (${E(s.id)})</option>`)
      .join('');
    const regOpts = regionOptions
      .map(([v, label]) => `<option value="${E(v)}"${st.region === v ? ' selected' : ''}>${E(label)}</option>`)
      .join('');
    const modelOpts = [
      ['pseudo-voigt', 'Pseudo-Voigt (η free)'],
      ['lorentzian', 'Pure Lorentzian (η=0)'],
      ['gaussian', 'Pure Gaussian (η=1)'],
    ]
      .map(([v, label]) => `<option value="${v}"${st.model === v ? ' selected' : ''}>${E(label)}</option>`)
      .join('');

    return `
      <div class="lab-card">
        <div class="lab-card-head">
          <span class="lab-card-title">${E(T('全局谱图反卷积 (Mnova GSD)', 'Global Spectral Deconvolution (GSD)'))}</span>
          <span class="lab-badge lab-badge-der">DERIVED · GSD-pseudo-Voigt</span>
        </div>
        <div class="lab-controls">
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('1D 谱图', 'Spectrum'))}</span></label>
            <select class="lab-select" data-gsd-ctrl="specId">${specOpts}</select>
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('分析区间', 'Region'))}</span></label>
            <select class="lab-select" data-gsd-ctrl="region">${regOpts}</select>
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('线型模型', 'Lineshape'))}</span></label>
            <select class="lab-select" data-gsd-ctrl="model">${modelOpts}</select>
          </div>
        </div>
        <div class="lab-kpis">
          <div class="lab-kpi"><span class="lab-kpi-k">R²</span><span class="lab-kpi-v">${gsd.r2.toFixed(4)}</span></div>
          <div class="lab-kpi"><span class="lab-kpi-k">RMSD</span><span class="lab-kpi-v">${gsd.rmsd.toExponential(2)}</span></div>
          <div class="lab-kpi"><span class="lab-kpi-k">${E(T('分峰数', 'Components'))}</span><span class="lab-kpi-v">${gsd.components.length}</span></div>
          <div class="lab-kpi"><span class="lab-kpi-k">${E(T('输入源', 'Input'))}</span><span class="lab-kpi-v">${E(sourceLabel)}</span></div>
        </div>
        <div class="lab-plot-box">
          <div class="lab-plot-head">
            <span>${E(T('输入曲线（虚线）· 分解单峰（彩色填充）· 拟合合成（实线）', 'Input (dashed) · Pseudo-Voigt Components (filled) · Composite Fit (solid)'))}</span>
            <span>${pHi.toFixed(2)} – ${pLo.toFixed(2)} ppm</span>
          </div>
          <svg class="lab-svg" viewBox="0 0 ${W} ${H}" role="img" aria-label="GSD deconvolution and residual">
            <line x1="14" y1="${topB}" x2="${W - 14}" y2="${topB}" stroke="var(--line)"/>
            ${compSvgs}
            <path d="${inputPath}" fill="none" stroke="var(--muted)" stroke-width="1.35" stroke-dasharray="4 3"/>
            <path d="${compPath}" fill="none" stroke="var(--ink)" stroke-width="1.6"/>
            <text x="16" y="${resT - 5}" font-size="9.5">${E(T('残差 (Input − Fit)', 'Residual (Input − Fit)'))} (±${resScale.toExponential(1)})</text>
            <line x1="14" y1="${rMid.toFixed(1)}" x2="${W - 14}" y2="${rMid.toFixed(1)}" stroke="var(--line)" stroke-dasharray="2 3"/>
            <path d="${resPath}" fill="none" stroke="var(--hot)" stroke-width="1.25"/>
            <line x1="14" y1="${resB}" x2="${W - 14}" y2="${resB}" stroke="var(--line)"/>
            ${ticksHtml}
          </svg>
        </div>
        <div class="lab-comp-grid">${compCards || `<div class="lab-note">${E(T('此区间未检测到显著峰。', 'No peaks detected in this region.'))}</div>`}</div>
      </div>`;
  }

  // ==================== TAB 3: DNMR EXCHANGE ====================
  function getDnmrPresets() {
    const list = [];
    if (S.exchange && Array.isArray(S.exchange.sites) && S.exchange.sites.length >= 2) {
      const s0 = S.exchange.sites[0];
      const s1 = S.exchange.sites[1];
      list.push({
        id: 'spec-exchange',
        label: T('当前案例动态交换配置 (SPEC.exchange)', 'Walkthrough Exchange Config (SPEC.exchange)'),
        ppmA: Number(s0.ppm),
        ppmB: Number(s1.ppm),
        pA: Number(s0.pop ?? s0.p ?? 0.5),
        bfMHz: Number(S.exchange.bfMHz || 400),
        deltaG: Number(S.exchange.deltaG_kJmol || 75),
        sites: S.exchange.sites,
        K: S.exchange.K || null,
      });
    }
    list.push({
      id: 'dmf',
      label: T('DMF 酰胺 C–N 旋转 (Δν=65 Hz @ 400 MHz, ΔG‡=87.5 kJ/mol)', 'DMF Amide Rotation (Δν=65 Hz @ 400 MHz, ΔG‡=87.5 kJ/mol)'),
      ppmA: 2.9625,
      ppmB: 2.8,
      pA: 0.5,
      bfMHz: 400,
      deltaG: 87.5,
    });
    list.push({
      id: 'cyclohexane',
      label: T('环己烷椅式翻转 (Δν=192 Hz @ 400 MHz, ΔG‡=43.0 kJ/mol)', 'Cyclohexane Ring Flip (Δν=192 Hz @ 400 MHz, ΔG‡=43.0 kJ/mol)'),
      ppmA: 1.68,
      ppmB: 1.2,
      pA: 0.5,
      bfMHz: 400,
      deltaG: 43.0,
    });
    const sp1h = spectra1D.find(s => s.nucleus === '1H') || spectra1D[0];
    const pts = (sp1h?.peaks || [])
      .map(p => (Number.isFinite(p.ppm) ? p.ppm : Array.isArray(p.span) ? 0.5 * (p.span[0] + p.span[1]) : null))
      .filter(Number.isFinite)
      .sort((a, b) => b - a);
    if (pts.length >= 2) {
      // Pick closest non-identical pair for realistic exchange span
      let bestPair = [pts[0], pts[1]];
      let bestGap = Math.abs(pts[0] - pts[1]);
      for (let k = 0; k < pts.length - 1; k++) {
        const gap = Math.abs(pts[k] - pts[k + 1]);
        if (gap > 0.03 && gap < bestGap) {
          bestGap = gap;
          bestPair = [pts[k], pts[k + 1]];
        }
      }
      list.push({
        id: 'spec-pair',
        label: T(
          `当前谱图双峰交换 (δ ${bestPair[0].toFixed(2)} ↔ ${bestPair[1].toFixed(2)} ppm)`,
          `Active Spectrum 2-Peak Pair (δ ${bestPair[0].toFixed(2)} ↔ ${bestPair[1].toFixed(2)} ppm)`
        ),
        ppmA: bestPair[0],
        ppmB: bestPair[1],
        pA: 0.5,
        bfMHz: sp1h.mhz || 400,
        deltaG: 65.0,
      });
    }
    return list;
  }

  function applyDnmrPreset(presetObj) {
    const st = LAB_STATE.dnmr;
    st.preset = presetObj.id;
    st.ppmA = presetObj.ppmA;
    st.ppmB = presetObj.ppmB;
    st.pA = Math.max(0.1, Math.min(0.9, presetObj.pA ?? 0.5));
    st.bfMHz = presetObj.bfMHz || 400;
    st.deltaG = presetObj.deltaG || 75;
    if (LAB.dsp?.coalescenceMetrics) {
      const dNu = Math.abs(st.ppmA - st.ppmB) * st.bfMHz;
      const cm = LAB.dsp.coalescenceMetrics(dNu, st.deltaG);
      const tc = cm.T_c_K || 300;
      st.tempK = Math.max(170, Math.min(450, Math.round(tc * 0.92)));
    } else {
      st.tempK = 298;
    }
  }

  function computeDnmrData(activePreset, st) {
    const sim =
      activePreset.sites && activePreset.sites.length > 2
        ? LAB.dsp.simulateDNMRExchange({
            sites: activePreset.sites,
            exchangeMatrix: activePreset.K || undefined,
            bfMHz: st.bfMHz,
            tempK: st.tempK,
            deltaG_kJmol: st.deltaG,
            lwHz: 1.5,
            nPoints: 512,
          })
        : LAB.dsp.simulateDNMRExchange({
            ppmA: st.ppmA,
            ppmB: st.ppmB,
            pA: st.pA,
            pB: 1 - st.pA,
            bfMHz: st.bfMHz,
            tempK: st.tempK,
            deltaG_kJmol: st.deltaG,
            lwHz: 1.5,
            nPoints: 512,
          });

    // Memoize slow-exchange peak height by (ppmA, ppmB, pA, bfMHz) — skipped on T / ΔG‡ drags!
    const slowKey = `${st.ppmA}|${st.ppmB}|${st.pA}|${st.bfMHz}`;
    if (st.slowRefKey !== slowKey) {
      const slowRef = LAB.dsp.simulateDNMRExchange({
        ppmA: st.ppmA,
        ppmB: st.ppmB,
        pA: st.pA,
        pB: 1 - st.pA,
        bfMHz: st.bfMHz,
        kEx: 0.01,
        lwHz: 1.5,
        nPoints: 128,
      });
      let sMax = 1e-9;
      for (let k = 0; k < slowRef.intensity.length; k++) {
        if (slowRef.intensity[k] > sMax) sMax = slowRef.intensity[k];
      }
      st.slowRefKey = slowKey;
      st.slowMax = sMax;
    }
    let curMax = 1e-9;
    for (let k = 0; k < sim.intensity.length; k++) if (sim.intensity[k] > curMax) curMax = sim.intensity[k];
    const yCap = Math.max(st.slowMax * 1.05, curMax * 1.05);

    const W = 640,
      H = 204;
    const pHi = sim.ppm[0];
    const pLo = sim.ppm[sim.ppm.length - 1];
    const pSpan = Math.max(1e-6, pHi - pLo);
    const xMap = p => 14 + ((pHi - p) / pSpan) * (W - 28);
    const yMap = v => H - 28 - (Math.max(0, v) / yCap) * (H - 46);
    const linePath = buildSvgPath(sim.ppm, sim.intensity, xMap, yMap, 512);
    const fillPath = `${linePath}L${xMap(pLo).toFixed(1)},${H - 28}L${xMap(pHi).toFixed(1)},${H - 28}Z`;
    const avgPpm = st.pA * st.ppmA + (1 - st.pA) * st.ppmB;
    const xA = xMap(st.ppmA);
    const xB = xMap(st.ppmB);
    const xAvg = xMap(avgPpm);
    const coal = sim.coalescence || {};
    const regimeMap = {
      slow: [T('慢交换 SLOW', 'SLOW'), 'lab-badge-der'],
      coalescence: [T('合并区 COALESCENCE', 'COALESCENCE'), 'lab-badge-warn'],
      fast: [T('快交换 FAST', 'FAST'), 'lab-badge-ok'],
    };
    const [regTxt, regCls] = regimeMap[coal.regime] || ['SLOW', 'lab-badge-der'];
    const fmtRate = r => {
      if (!Number.isFinite(r) || r === 0) return '0';
      if (r < 0.01 || r >= 1e5) return r.toExponential(2);
      return r >= 100 ? r.toFixed(0) : r.toFixed(2);
    };
    const tcStr = Number.isFinite(coal.T_c_K) ? `${coal.T_c_K.toFixed(1)} K (${coal.T_c_C.toFixed(1)} °C)` : '—';
    return { sim, W, H, pHi, pLo, pSpan, xMap, linePath, fillPath, avgPpm, xA, xB, xAvg, coal, regTxt, regCls, fmtRate, tcStr };
  }

  function patchDnmrFast() {
    if (!LAB.dsp || LAB_STATE.tab !== 'dnmr') return;
    const lineEl = containerEl.querySelector('[data-dnmr-el="line"]');
    if (!lineEl) {
      draw();
      return;
    }
    const presets = getDnmrPresets();
    const st = LAB_STATE.dnmr;
    const activePreset = presets.find(p => p.id === st.preset) || presets[0];
    const d = computeDnmrData(activePreset, st);
    lineEl.setAttribute('d', d.linePath);
    const fillEl = containerEl.querySelector('[data-dnmr-el="fill"]');
    if (fillEl) fillEl.setAttribute('d', d.fillPath);
    const setX = (sel, v) => {
      const el = containerEl.querySelector(sel);
      if (!el) return;
      const s = v.toFixed(1);
      if (el.tagName === 'line') {
        el.setAttribute('x1', s);
        el.setAttribute('x2', s);
      } else {
        el.setAttribute('x', s);
      }
    };
    setX('[data-dnmr-el="xA"]', d.xA);
    setX('[data-dnmr-el="xB"]', d.xB);
    setX('[data-dnmr-el="xAvg"]', d.xAvg);
    setX('[data-dnmr-el="tA"]', d.xA);
    setX('[data-dnmr-el="tB"]', d.xB);
    setX('[data-dnmr-el="tAvg"]', d.xAvg);
    const regEl = containerEl.querySelector('[data-lab-live="dnmr-regime"]');
    if (regEl) {
      regEl.className = `lab-badge ${d.regCls}`;
      regEl.textContent = d.regTxt;
    }
    const setTxt = (sel, txt) => {
      const el = containerEl.querySelector(sel);
      if (el) el.textContent = txt;
    };
    setTxt('[data-lab-live="dnmr-tempK"]', `${st.tempK.toFixed(1)} K (${(st.tempK - 273.15).toFixed(1)}°C)`);
    setTxt('[data-lab-live="dnmr-deltaG"]', st.deltaG.toFixed(1));
    setTxt('[data-lab-live="dnmr-pA"]', `${Math.round(st.pA * 100)}% / ${Math.round((1 - st.pA) * 100)}%`);
    setTxt('[data-lab-live="dnmr-bfMHz"]', `${st.bfMHz} MHz`);
    setTxt('[data-dnmr-el="head-ppm"]', `δA=${st.ppmA.toFixed(2)} · δB=${st.ppmB.toFixed(2)} · δ̄=${d.avgPpm.toFixed(3)} ppm`);
    setTxt('[data-dnmr-el="head-dnu"]', `Δν = ${(d.coal.deltaNuHz || 0).toFixed(1)} Hz`);
    setTxt('[data-dnmr-el="kpi-kex"]', d.fmtRate(d.sim.kEx));
    setTxt('[data-dnmr-el="kpi-kc"]', d.fmtRate(d.coal.k_c));
    setTxt('[data-dnmr-el="kpi-tc"]', d.tcStr);
    setTxt('[data-dnmr-el="kpi-dnu"]', `${(d.coal.deltaNuHz || 0).toFixed(1)} Hz`);
  }

  function renderDnmrTab() {
    if (!LAB.dsp) {
      return `<div class="lab-note warn">${E(T('当前精简构建未包含 DNMR 引擎。', 'DNMR engine is unavailable in this lite build.'))}</div>`;
    }
    const presets = getDnmrPresets();
    const st = LAB_STATE.dnmr;
    if (!st.preset || !presets.some(p => p.id === st.preset)) {
      applyDnmrPreset(presets[0]);
    }
    const activePreset = presets.find(p => p.id === st.preset) || presets[0];
    const d = computeDnmrData(activePreset, st);
    const { sim, W, H, pHi, pSpan, xMap, linePath, fillPath, avgPpm, xA, xB, xAvg, coal, regTxt, regCls, fmtRate, tcStr } = d;

    let ticksHtml = '';
    for (let ti = 0; ti <= 5; ti++) {
      const pv = pHi - (pSpan * ti) / 5;
      const tx = xMap(pv);
      ticksHtml += `<line x1="${tx.toFixed(1)}" y1="${H - 28}" x2="${tx.toFixed(1)}" y2="${H - 23}" stroke="var(--line)"/><text x="${tx.toFixed(1)}" y="${H - 8}" font-size="10" text-anchor="${ti === 0 ? 'start' : ti === 5 ? 'end' : 'middle'}">${pv.toFixed(2)}</text>`;
    }
    const tempC = (st.tempK - 273.15).toFixed(1);

    const presetOpts = presets
      .map(p => `<option value="${E(p.id)}"${p.id === activePreset.id ? ' selected' : ''}>${E(p.label)}</option>`)
      .join('');

    return `
      <div class="lab-card">
        <div class="lab-card-head">
          <span class="lab-card-title">${E(T('动态 NMR 化学交换线型模拟 (WINDNMR)', 'Dynamic NMR Exchange Lineshape (McConnell–Bloch)'))}</span>
          <div class="lab-pill-row">
            <span class="lab-badge ${regCls}" data-lab-live="dnmr-regime">${E(regTxt)}</span>
            <span class="lab-badge lab-badge-sim">SIMULATED · McConnell–Bloch</span>
          </div>
        </div>
        <div class="lab-controls">
          <div class="lab-ctrl" style="grid-column: 1 / -1">
            <label class="lab-ctrl-label"><span>${E(T('交换体系预设', 'Exchange Preset'))}</span></label>
            <select class="lab-select" data-dnmr-ctrl="preset">${presetOpts}</select>
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('温度 T', 'Temp T'))}</span><span class="lab-ctrl-val" data-lab-live="dnmr-tempK">${st.tempK.toFixed(1)} K (${tempC}°C)</span></label>
            <input type="range" class="lab-range" min="170" max="450" step="1" value="${st.tempK}" data-dnmr-ctrl="tempK" />
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>ΔG‡ (kJ/mol)</span><span class="lab-ctrl-val" data-lab-live="dnmr-deltaG">${st.deltaG.toFixed(1)}</span></label>
            <input type="range" class="lab-range" min="30" max="110" step="0.5" value="${st.deltaG}" data-dnmr-ctrl="deltaG" />
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('布居数 pA', 'Pop pA'))}</span><span class="lab-ctrl-val" data-lab-live="dnmr-pA">${Math.round(st.pA * 100)}% / ${Math.round((1 - st.pA) * 100)}%</span></label>
            <input type="range" class="lab-range" min="0.10" max="0.90" step="0.02" value="${st.pA}" data-dnmr-ctrl="pA" />
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>B₀ (MHz)</span><span class="lab-ctrl-val" data-lab-live="dnmr-bfMHz">${st.bfMHz} MHz</span></label>
            <input type="range" class="lab-range" min="60" max="800" step="20" value="${st.bfMHz}" data-dnmr-ctrl="bfMHz" />
          </div>
        </div>
        <div class="lab-actions">
          <button type="button" class="lab-btn primary" data-dnmr-action="jump-tc">${E(T('跳至合并温度 Tc', 'Jump to Coalescence Tc'))}</button>
          <button type="button" class="lab-btn" data-dnmr-action="slow">${E(T('慢交换极限', 'Slow Limit'))}</button>
          <button type="button" class="lab-btn" data-dnmr-action="fast">${E(T('快交换极限', 'Fast Limit'))}</button>
        </div>
        <div class="lab-body" data-lab-live="dnmr-out">
          <div class="lab-plot-box">
            <div class="lab-plot-head">
              <span data-dnmr-el="head-ppm">δA=${st.ppmA.toFixed(2)} · δB=${st.ppmB.toFixed(2)} · δ̄=${avgPpm.toFixed(3)} ppm</span>
              <span data-dnmr-el="head-dnu">Δν = ${(coal.deltaNuHz || 0).toFixed(1)} Hz</span>
            </div>
            <svg class="lab-svg" viewBox="0 0 ${W} ${H}" role="img" aria-label="DNMR exchange lineshape">
              <line data-dnmr-el="xA" x1="${xA.toFixed(1)}" y1="16" x2="${xA.toFixed(1)}" y2="${H - 28}" stroke="var(--lab-acc)" stroke-dasharray="3 3" opacity="0.55"/>
              <line data-dnmr-el="xB" x1="${xB.toFixed(1)}" y1="16" x2="${xB.toFixed(1)}" y2="${H - 28}" stroke="var(--k-noe, #7c3aed)" stroke-dasharray="3 3" opacity="0.55"/>
              <line data-dnmr-el="xAvg" x1="${xAvg.toFixed(1)}" y1="16" x2="${xAvg.toFixed(1)}" y2="${H - 28}" stroke="var(--ok)" stroke-dasharray="2 2" opacity="0.65"/>
              <text data-dnmr-el="tA" x="${xA.toFixed(1)}" y="13" font-size="9.5" text-anchor="middle" fill="var(--lab-acc)">δA</text>
              <text data-dnmr-el="tB" x="${xB.toFixed(1)}" y="13" font-size="9.5" text-anchor="middle" fill="var(--k-noe, #7c3aed)">δB</text>
              <text data-dnmr-el="tAvg" x="${xAvg.toFixed(1)}" y="24" font-size="9" text-anchor="middle" fill="var(--ok)">δ̄</text>
              <path data-dnmr-el="fill" d="${fillPath}" fill="var(--lab-acc)" fill-opacity="0.14"/>
              <path data-dnmr-el="line" d="${linePath}" fill="none" stroke="var(--trace, var(--lab-acc))" stroke-width="1.8"/>
              <line x1="14" y1="${H - 28}" x2="${W - 14}" y2="${H - 28}" stroke="var(--line)"/>
              ${ticksHtml}
            </svg>
          </div>
          <div class="lab-kpis">
            <div class="lab-kpi"><span class="lab-kpi-k">k_ex (s⁻¹)</span><span class="lab-kpi-v" data-dnmr-el="kpi-kex">${fmtRate(sim.kEx)}</span></div>
            <div class="lab-kpi"><span class="lab-kpi-k">k_c (s⁻¹)</span><span class="lab-kpi-v" data-dnmr-el="kpi-kc">${fmtRate(coal.k_c)}</span></div>
            <div class="lab-kpi"><span class="lab-kpi-k">T_c (K / °C)</span><span class="lab-kpi-v" data-dnmr-el="kpi-tc">${E(tcStr)}</span></div>
            <div class="lab-kpi"><span class="lab-kpi-k">Δν (Hz)</span><span class="lab-kpi-v" data-dnmr-el="kpi-dnu">${(coal.deltaNuHz || 0).toFixed(1)} Hz</span></div>
          </div>
        </div>
      </div>`;
  }

  // ==================== TAB 4: VERIFY & DP4+ (Memoized by stepIdx + useAllFinal) ====================
  function getVerifyResults(st) {
    const curState = typeof ctx.state === 'function' ? ctx.state() : { assign: {} };
    const curAssignKeys = Object.keys(curState?.assign || {}).sort().join(',');
    const hasQ = Boolean(document.querySelector('.question'));
    const cacheKey = `${ctx.stepIdx ?? 'na'}|${ctx.hidden ? 1 : 0}|${hasQ ? 1 : 0}|${curAssignKeys}|${st.useAllFinal ? 1 : 0}|${st.selfCheck ? 1 : 0}`;
    const hit = st.resultCache.get(cacheKey);
    if (hit) return hit;

    const obs = collectObservedAssignments(st.useAllFinal);
    if (!st.predCache || st.predCache.mol !== S.molecule) {
      st.predCache = { mol: S.molecule, pred: LAB.predictor.predictAtomShifts(S.molecule) };
    }
    const pred = st.predCache.pred;
    const cmp = LAB.predictor.compareShiftsToMolecule(S.molecule, { c13: obs.c13, h1: obs.h1 }, { predictions: pred });
    const fuzzy = LAB.predictor.diagnoseFuzzyCorrelations(S.molecule, obs.correlations);
    const hasCands = Array.isArray(S.candidates) && S.candidates.length >= 2;
    let dp4 = null;
    let selfRes = null;
    if (hasCands) {
      const dp4Obs = {
        c13: Object.keys(obs.c13).length ? obs.c13 : obs.allC13,
        h1: Object.keys(obs.h1).length ? obs.h1 : obs.allH1,
        correlations: obs.correlations,
      };
      dp4 = LAB.predictor.scoreCandidatesDP4Plus(S.candidates, dp4Obs);
    } else if (st.selfCheck) {
      const dp4Obs = {
        c13: Object.keys(obs.c13).length ? obs.c13 : obs.allC13,
        h1: Object.keys(obs.h1).length ? obs.h1 : obs.allH1,
        correlations: obs.correlations,
      };
      selfRes = LAB.predictor.scoreCandidatesDP4Plus(
        [{ id: 'active', name: S.shortTitle || { zh: '当前结构', en: 'Active Structure' }, molecule: S.molecule }],
        dp4Obs
      );
    }
    const entry = { obs, pred, cmp, fuzzy, hasCands, dp4, selfRes };
    if (st.resultCache.size >= 16) st.resultCache.delete(st.resultCache.keys().next().value);
    st.resultCache.set(cacheKey, entry);
    return entry;
  }

  function renderVerifyTab() {
    if (!LAB.predictor) {
      return `<div class="lab-note warn">${E(T('当前精简构建未包含位移预测与 DP4+ 引擎。', 'Predictor & DP4+ engine is unavailable in this lite build.'))}</div>`;
    }
    if (!S.molecule || !Array.isArray(S.molecule.atoms) || !S.molecule.atoms.length) {
      return `<div class="lab-note">${E(T('当前案例没有分子图可用于 HOSE / DP4+ 验证。', 'No molecule graph available for HOSE / DP4+ verification.'))}</div>`;
    }

    const st = LAB_STATE.verify;
    const { obs, pred, cmp, fuzzy, hasCands, dp4, selfRes } = getVerifyResults(st);

    const fmtStat = v => (Number.isFinite(v) ? v.toFixed(2) : '—');
    const fmtR2 = v => (Number.isFinite(v) ? v.toFixed(4) : '—');

    // Deviation bars (both 13C and 1H, sorted by normalized severity / |delta|)
    const devRows = [
      ...(cmp.c13?.atoms || []).map(a => ({ ...a, limit: 6.0 })),
      ...(cmp.h1?.atoms || []).map(a => ({ ...a, limit: 0.6 })),
    ].sort((a, b) => b.heat - a.heat || b.absError - a.absError);

    const statusCol = s => (s === 'conflict' ? 'var(--hot)' : s === 'warn' ? 'var(--lab-warn)' : 'var(--ok)');
    const devBarsHtml = devRows.length
      ? devRows
          .map(r => {
            const pct = Math.min(100, Math.max(4, (r.absError / r.limit) * 100));
            const sign = r.delta >= 0 ? '+' : '';
            return `<div class="lab-bar-row">
              <span class="lab-bar-name">${E(r.atomId)} <span style="color:var(--muted);font-weight:500">${E(r.nucleus)}</span></span>
              <div class="lab-bar-track" title="obs ${r.observed} vs pred ${r.predicted}">
                <div class="lab-bar-fill" style="width:${pct.toFixed(1)}%;background:${statusCol(r.status)}"></div>
              </div>
              <span class="lab-bar-val" style="color:${statusCol(r.status)}">${sign}${r.delta.toFixed(2)} ppm</span>
            </div>`;
          })
          .join('')
      : `<div class="lab-note">${E(T('尚未揭示归属位移；前进步骤或点击上方按钮载入已归属位移后即可计算 Δδ 偏差。', 'No peak assignments revealed yet at this step. Advance the walkthrough to populate Δδ comparisons.'))}</div>`;

    // Expandable Bremser HOSE cards
    const predHMap = new Map((pred.h1 || []).map(h => [h.atomId, h]));
    const hoseCardsHtml = (pred.c13 || [])
      .map(c => {
        const h = predHMap.get(c.atomId);
        const expanded = st.expandedAtom === c.atomId;
        const rules = [...(c.ruleBreakdown || []), ...(h?.ruleBreakdown ? ['— ¹H —', ...h.ruleBreakdown] : [])];
        return `<div class="lab-hose-item">
          <div class="lab-hose-head" data-verify-atom="${E(c.atomId)}">
            <span><b>${E(c.atomId)}</b> (${E(c.carbonType || c.hybridization || '')}) · ¹³C <b>${c.shift.toFixed(1)}</b>±${c.uncertaintyPpm}${h ? ` · ¹H <b>${h.shift.toFixed(2)}</b>` : ''}</span>
            <span class="lab-badge lab-badge-pred">${expanded ? '▾' : '▸'} HOSE</span>
          </div>
          <div class="lab-hose-code">${E(c.hoseCode || '')}</div>
          ${expanded ? `<div class="lab-hose-rules">${rules.map(r => `<span class="lab-step-chip">${E(r)}</span>`).join('')}</div>` : ''}
        </div>`;
      })
      .join('');

    // DP4+ Candidate Scorecard
    let dp4SectionHtml = '';
    if (hasCands && dp4) {
      const ranked = dp4.ranked || dp4.candidates || [];
      dp4SectionHtml = `<div class="lab-cand-list">${ranked
        .map((cand, idx) => {
          const isWin = idx === 0;
          const prob = Number.isFinite(cand.DP4plus_prob) ? cand.DP4plus_prob : 0;
          const cname = pickBi(cand.name) || cand.id || `Candidate ${idx + 1}`;
          return `<div class="lab-cand-card${isWin ? ' winner' : ''}">
            <div class="lab-cand-head">
              <span><b>${isWin ? '★ ' : ''}${E(cname)}</b></span>
              <span class="lab-badge ${isWin ? 'lab-badge-ok' : 'lab-badge-pred'}">DP4+ ${prob.toFixed(1)}%</span>
            </div>
            <div class="lab-bar-track"><div class="lab-bar-fill" style="width:${Math.max(2, prob).toFixed(1)}%;background:${isWin ? 'var(--ok)' : 'var(--lab-acc)'}"></div></div>
            <div class="lab-cand-chips">
              <span class="lab-cand-chip">uDP4+ ${(cand.uDP4plus_prob ?? 0).toFixed(1)}%</span>
              <span class="lab-cand-chip">sDP4+ ${(cand.sDP4plus_prob ?? 0).toFixed(1)}%</span>
              <span class="lab-cand-chip">¹H ${(cand.H_prob ?? 0).toFixed(1)}%</span>
              <span class="lab-cand-chip">¹³C ${(cand.C_prob ?? 0).toFixed(1)}%</span>
              <span class="lab-cand-chip">Verify ${(cand.verifyScore ?? 0).toFixed(1)}/100</span>
            </div>
          </div>`;
        })
        .join('')}</div>`;
    } else {
      let selfCard = '';
      if (st.selfCheck && selfRes) {
        const c0 = selfRes.candidates?.[0];
        if (c0) {
          selfCard = `<div class="lab-cand-card winner">
            <div class="lab-cand-head">
              <span><b>★ ${E(pickBi(c0.name))}</b></span>
              <span class="lab-badge lab-badge-ok">Verify ${(c0.verifyScore ?? 0).toFixed(1)}/100</span>
            </div>
            <div class="lab-cand-chips">
              <span class="lab-cand-chip">2D Graph ${Math.round((c0.graphSatisfactionRate ?? 1) * 100)}%</span>
              <span class="lab-cand-chip">¹³C MAE ${fmtStat(cmp.c13?.MAE)} ppm</span>
              <span class="lab-cand-chip">¹H MAE ${fmtStat(cmp.h1?.MAE)} ppm</span>
            </div>
          </div>`;
        }
      }
      dp4SectionHtml = `<div class="lab-note">${E(T('当前案例未配置多候选异构体 (candidates[])；点击下方可执行当前结构的单一 Mnova Verify 自检评分。', 'No candidate isomers (candidates[]) in this spec; run a single-structure Verify self-check below.'))}</div>
        <div class="lab-actions"><button type="button" class="lab-btn primary" data-verify-action="self-check">${E(T('运行当前结构 Verify 自检', 'Run Active Structure Self-Check'))}</button></div>
        ${selfCard}`;
    }

    // Fuzzy HMBC / Correlation Auditor
    const diagItems = (fuzzy.diagnostics || [])
      .map(d => {
        const cls = d.status === 'conflict' ? 'lab-badge-err' : d.nonStandard ? 'lab-badge-warn' : 'lab-badge-ok';
        const tag = d.status === 'conflict' ? 'CONFLICT' : d.motif || d.status;
        const sugg = (d.suggestions || []).length
          ? `<div class="lab-hose-code">→ ${E(d.suggestions.join(' · '))}</div>`
          : '';
        return `<div class="lab-diag-item">
          <div class="lab-card-head">
            <span><b>${E(d.label || `${d.from}→${d.to}`)}</b> (${E(String(d.kind || '').toUpperCase())}, ${d.jBonds ?? '?'}J)</span>
            <span class="lab-badge ${cls}">${E(tag)}</span>
          </div>
          <div style="color:var(--muted);font-size:11.5px">${E(pickBi(d.rationale))}</div>
          ${sugg}
        </div>`;
      })
      .join('');

    const totalSteps = (S.steps || []).length;
    const partialNotice = !st.useAllFinal
      ? `<div class="lab-note">
          ${E(T(`为防止剧透，当前仅使用已揭示步骤的归属（已匹配 ${obs.assignedCount} 个原子位移）。`, `Spoiler-safe: comparing only revealed assignments (${obs.assignedCount} atom shifts matched).`))}
          ${!obs.hasQuestion && totalSteps > 1 ? ` <button type="button" class="lab-btn" style="margin-left:6px" data-verify-action="toggle-final">${E(T('改用全部最终归属', 'Use all final assignments'))}</button>` : ''}
        </div>`
      : `<div class="lab-note warn">
          ${E(T('当前使用全案最终归属进行完整结构验证。', 'Evaluating against all final walkthrough assignments.'))}
          <button type="button" class="lab-btn" style="margin-left:6px" data-verify-action="toggle-final">${E(T('切回当前步骤', 'Back to current step'))}</button>
        </div>`;

    return `
      <div class="lab-card">
        <div class="lab-card-head">
          <span class="lab-card-title">${E(T('HOSE 位移预测与 Δδ 热力图验证', 'HOSE Shift Prediction & Δδ Heatmap Verify'))}</span>
          <span class="lab-badge lab-badge-pred">PREDICTED · HOSE/Additivity</span>
        </div>
        ${partialNotice}
        <div class="lab-actions">
          <button type="button" class="lab-btn${st.heatmapOn ? ' hot-active' : ' primary'}" data-verify-action="toggle-heatmap">
            ${E(st.heatmapOn ? T('关闭 2D 分子 Δδ 热力图', 'Hide Δδ Heatmap on 2D Molecule') : T('在 2D 分子上叠加 Δδ 热力图', 'Toggle Δδ Heatmap on 2D Molecule'))}
          </button>
        </div>
        <div class="lab-kpis">
          <div class="lab-kpi"><span class="lab-kpi-k">¹³C MAE / RMSD</span><span class="lab-kpi-v">${fmtStat(cmp.c13?.MAE)} / ${fmtStat(cmp.c13?.RMSD)}</span></div>
          <div class="lab-kpi"><span class="lab-kpi-k">¹³C R² (n=${cmp.c13?.n || 0})</span><span class="lab-kpi-v">${fmtR2(cmp.c13?.R2)}</span></div>
          <div class="lab-kpi"><span class="lab-kpi-k">¹H MAE / RMSD</span><span class="lab-kpi-v">${fmtStat(cmp.h1?.MAE)} / ${fmtStat(cmp.h1?.RMSD)}</span></div>
          <div class="lab-kpi"><span class="lab-kpi-k">¹H R² (n=${cmp.h1?.n || 0})</span><span class="lab-kpi-v">${fmtR2(cmp.h1?.R2)}</span></div>
        </div>
        <div class="lab-bars">${devBarsHtml}</div>
      </div>

      <div class="lab-card">
        <div class="lab-card-head">
          <span class="lab-card-title">${E(T('DP4+ 候选异构体概率打分板', 'DP4+ Candidate Isomer Scorecard'))}</span>
          <span class="lab-badge lab-badge-pred">PREDICTED · DP4+ Student-t</span>
        </div>
        ${dp4SectionHtml}
      </div>

      <div class="lab-card">
        <div class="lab-card-head">
          <span class="lab-card-title">${E(T('模糊 HMBC / 2D 相关图谱审计', 'Fuzzy HMBC & Correlation Auditor'))}</span>
          <span class="lab-badge ${fuzzy.conflictCount ? 'lab-badge-err' : fuzzy.fuzzyCount ? 'lab-badge-warn' : 'lab-badge-ok'}">
            ${Math.round((fuzzy.satisfactionRate ?? 1) * 100)}% · OK ${fuzzy.standardCount || 0} / 4J ${fuzzy.fuzzyCount || 0} / ! ${fuzzy.conflictCount || 0}
          </span>
        </div>
        <div class="lab-diag-list">${diagItems || `<div class="lab-note">${E(T('当前步骤尚未包含 2D 相关箭头。', 'No 2D correlation arrows revealed yet.'))}</div>`}</div>
      </div>

      <div class="lab-card">
        <div class="lab-card-head">
          <span class="lab-card-title">${E(T('逐原子 Bremser HOSE 编码与加和拆解', 'Per-Atom Bremser HOSE Codes & Rule Breakdown'))}</span>
          <span class="lab-badge lab-badge-pred">${(pred.c13 || []).length} ${E(T('碳原子', 'Carbons'))}</span>
        </div>
        <div class="lab-hose-list">${hoseCardsHtml}</div>
      </div>`;
  }

  // ==================== TAB 5: STEREO, MULTI-NUCLEUS & DOSY ====================
  function renderStereoTab() {
    if (!LAB.stereo) {
      return `<div class="lab-note warn">${E(T('当前精简构建未包含立体化学 / 多核 / DOSY 引擎。', 'Stereo / Multi-Nucleus / DOSY engine is unavailable in this lite build.'))}</div>`;
    }
    const st = LAB_STATE.stereo;
    const NDB = LAB.stereo.NUCLEI_DB || {};
    const nucKeys = Object.keys(NDB);

    // Smart auto-initialization from SPEC once
    if (st.jHz === null) {
      let foundJ = null;
      for (const sp of spectra1D) {
        if (sp.nucleus !== '1H') continue;
        for (const p of sp.peaks || []) {
          if (Array.isArray(p.J) && p.J.length && Number.isFinite(p.J[0])) {
            foundJ = p.J[0];
            break;
          }
        }
        if (foundJ !== null) break;
      }
      st.jHz = foundJ !== null ? Math.max(0.5, Math.min(18, foundJ)) : 15.5;
    }
    if (!st.activeNuc || !NDB[st.activeNuc]) {
      const hetero = spectra1D.find(sp => sp.nucleus && sp.nucleus !== '1H' && sp.nucleus !== '13C' && NDB[sp.nucleus]);
      st.activeNuc = hetero ? hetero.nucleus : '19F';
      if (hetero) {
        const p0 = (hetero.peaks || []).find(p => Number.isFinite(p.ppm));
        if (p0) st.shiftMatchPpm = p0.ppm;
        // Look for non-solvent C-F / C-P splitting in 13C spectrum
        const spC = spectra1D.find(sp => sp.nucleus === '13C');
        const pCF = (spC?.peaks || []).find(
          p => !/^(cS|solv\d*)$/i.test(String(p.id || '')) && Array.isArray(p.J) && p.J.length && Number.isFinite(p.J[0])
        );
        if (pCF) {
          st.jMatchHz = pCF.J[0];
          st.coupledNuc = '13C';
        }
      }
    }
    if (st.jMatchHz === null) st.jMatchHz = 249.0;
    if (st.shiftMatchPpm === null) st.shiftMatchPpm = -106.9;

    // 1) Karplus curve & Stereo analysis
    const kAngles = new Float64Array(91);
    const kVals = new Float64Array(91);
    let kMax = 14;
    const intersections = [];
    for (let a = 0; a <= 90; a++) {
      const deg = a * 2;
      kAngles[a] = deg;
      const jv = LAB.stereo.karplusPredictJ(deg, { electronegativitySum: st.enSum });
      kVals[a] = jv;
      if (jv > kMax) kMax = jv;
      if (a > 0) {
        const dPrev = kVals[a - 1] - st.jHz;
        const dCur = jv - st.jHz;
        if (dPrev * dCur <= 0 && Math.abs(dCur - dPrev) > 1e-6) {
          const frac = Math.abs(dPrev) / Math.abs(dCur - dPrev);
          intersections.push(deg - 2 + 2 * frac);
        }
      }
    }

    const kw = 640;
    const kh = 152;
    const kx = deg => 28 + (deg / 180) * (kw - 44);
    const ky = j => kh - 24 - (Math.max(0, j) / Math.max(15, kMax * 1.08)) * (kh - 38);
    const kPath = buildSvgPath(kAngles, kVals, kx, ky, 120);
    const jLineY = ky(st.jHz);
    const hitDots = intersections
      .map(
        deg =>
          `<circle cx="${kx(deg).toFixed(1)}" cy="${jLineY.toFixed(1)}" r="4.2" fill="var(--hot)"/><text x="${kx(deg).toFixed(1)}" y="${(jLineY - 7).toFixed(1)}" font-size="9.5" text-anchor="middle" fill="var(--hot)">${deg.toFixed(0)}°</text>`
      )
      .join('');

    const stereoRes = LAB.stereo.analyzeStereochemistry({
      mode: st.mode,
      jHz: st.jHz,
      electronegativitySum: st.enSum,
      noe: [
        {
          id: st.mode === 'chair' ? 'H1-H3ax' : 'Ha-Hb',
          from: 'Ha',
          to: st.mode === 'chair' ? 'H3ax' : 'Hb',
          strength: st.noeStrength,
        },
      ],
    });
    const probEntries = Object.entries(stereoRes.probabilities || {});
    const stereoBars = probEntries
      .map(([k, pct]) => {
        const isPref = k === stereoRes.preferred;
        return `<div class="lab-bar-row">
          <span class="lab-bar-name">${isPref ? '★ ' : ''}${E(k)}</span>
          <div class="lab-bar-track"><div class="lab-bar-fill" style="width:${Math.max(2, pct).toFixed(1)}%;background:${isPref ? 'var(--ok)' : 'var(--muted)'}"></div></div>
          <span class="lab-bar-val">${pct.toFixed(1)}%</span>
        </div>`;
      })
      .join('');

    // ISPA r^-6 NOE interactive calculator + SPEC.noe_restraints
    const noeCalc = LAB.stereo.estimateNOEDistances([{ id: 'calc', from: 'H_a', to: 'H_b', intensity: st.noeRatio }], {
      refIntensity: 1.0,
      refDistance: st.noeRefDist,
    });
    const nr0 = noeCalc.restraints?.[0];

    let specNoeHtml = '';
    if (Array.isArray(S.noe_restraints) && S.noe_restraints.length) {
      const analyzedNoe = LAB.stereo.estimateNOEDistances(S.noe_restraints);
      specNoeHtml = `<div class="lab-comp-grid">${(analyzedNoe.restraints || [])
        .map(
          r => `<div class="lab-comp-card">
            <div class="lab-comp-top"><span>${E(r.from)} ↔ ${E(r.to)}</span><span class="lab-badge lab-badge-der">${E(r.strength || '')}</span></div>
            <div class="lab-comp-meta"><span>r ≈ ${Number.isFinite(r.distanceA) ? r.distanceA.toFixed(2) : '—'} Å</span><span>[${r.lowerA ?? '?'}–${r.upperA ?? '?'} Å]</span></div>
          </div>`
        )
        .join('')}</div>`;
    }

    // 2) Multi-Nucleus Reference Atlas (NUCLEI_DB)
    const nucMeta = NDB[st.activeNuc] || NDB['19F'];
    const nucMatch = LAB.stereo.analyzeMultinucleusCoupling({
      nucleus: st.activeNuc,
      coupledNucleus: st.coupledNuc,
      observedJHz: Number.isFinite(st.jMatchHz) && st.jMatchHz > 0 ? st.jMatchHz : null,
      shiftPpm: Number.isFinite(st.shiftMatchPpm) ? st.shiftMatchPpm : null,
      nEquivalentSpins: 1,
    });
    const nucPills = nucKeys
      .map(nk => `<button type="button" class="lab-pill${st.activeNuc === nk ? ' active' : ''}" data-stereo-nuc="${E(nk)}">${E(nk)}</button>`)
      .join('');

    const matchedLabels = new Set((nucMatch.shiftMatches || []).map(m => pickBi(m.label)));
    const zonesHtml = (nucMeta?.regions || [])
      .map(reg => {
        const lbl = pickBi(reg.label);
        const hit = matchedLabels.has(lbl);
        return `<div class="lab-zone-row${hit ? ' hit' : ''}">
          <span>${hit ? '✓ ' : ''}${E(lbl)}</span>
          <span style="font-family:var(--mono);color:var(--muted)">${reg.range[0]} to ${reg.range[1]} ppm</span>
        </div>`;
      })
      .join('');

    const jHitsHtml = (nucMatch.couplingMatches || []).length
      ? nucMatch.couplingMatches
          .map(m => {
            const cType = m.couplingType || m.type || '';
            const rng = Array.isArray(m.expectedRangeHz) ? `${m.expectedRangeHz[0]}–${m.expectedRangeHz[1]} Hz` : '';
            const coreTxt = m.inCoreRange ? T('核心区', 'core') : T('扩展区', 'extended');
            const badgeCls = m.inCoreRange ? 'lab-badge-ok' : 'lab-badge-warn';
            return `<span class="lab-badge ${badgeCls}">${E(cType)}${rng ? ` (${E(rng)} · ${E(coreTxt)})` : ''}</span>`;
          })
          .join(' ') +
        (nucMatch.splitting?.multiplicity
          ? ` <span class="lab-badge lab-badge-der">${E(nucMatch.splitting.multiplicity)} · ${nucMatch.splitting.lineCount} ${E(T('裂分线', 'lines'))}</span>`
          : '')
      : `<span style="font-size:11.5px;color:var(--muted)">${E(T('输入 J 值以匹配典型异核偶合范围。', 'Enter a J value to match characteristic heteronuclear couplings.'))}</span>`;

    // 3) DOSY Diffusion Clustering
    const dosySpec = (S.spectra || []).find(sp => sp.kind === '2d' && /dosy/i.test(String(sp.type || '')));
    let dosyPeaks = [];
    let dosySimulated = false;
    if (dosySpec && Array.isArray(dosySpec.peaks) && dosySpec.peaks.length) {
      dosyPeaks = dosySpec.peaks
        .map((p, idx) => ({
          id: p.id || `d${idx + 1}`,
          ppm: Number(p.x ?? p.ppm ?? 0),
          logD: Number(p.y ?? p.logD ?? -9.0),
          label: p.label || null,
        }))
        .filter(p => Number.isFinite(p.ppm) && Number.isFinite(p.logD));
    }
    if (!dosyPeaks.length && st.dosyDemo) {
      dosySimulated = true;
      dosyPeaks = [
        { id: 'target-Ar1', ppm: 7.43, logD: -9.12, label: 'Target (Ar)' },
        { id: 'target-OMe', ppm: 3.97, logD: -9.1, label: 'Target (OMe)' },
        { id: 'target-CHO', ppm: 9.83, logD: -9.13, label: 'Target (CHO)' },
        { id: 'CHCl3', ppm: 7.26, logD: -8.61, label: 'Residual CHCl3' },
        { id: 'H2O', ppm: 1.56, logD: -8.35, label: 'H2O' },
      ];
    }

    let dosyHtml = '';
    if (dosyPeaks.length) {
      const dosyRes = LAB.stereo.analyzeDOSY(dosyPeaks, {
        solvent: dosySpec?.dosy?.solvent || spectra1D[0]?.solvent || 'CDCl3',
        tempK: dosySpec?.dosy?.tempK || 298.15,
      });
      const dw = 640;
      const dh = 156;
      const pHi = Math.max(...dosyPeaks.map(p => p.ppm)) + 0.8;
      const pLo = Math.min(...dosyPeaks.map(p => p.ppm)) - 0.8;
      const dHi = Math.max(...dosyPeaks.map(p => p.logD)) + 0.25;
      const dLo = Math.min(...dosyPeaks.map(p => p.logD)) - 0.25;
      const dx = p => 44 + ((pHi - p) / Math.max(1e-6, pHi - pLo)) * (dw - 60);
      const dy = ld => 14 + ((dHi - ld) / Math.max(1e-6, dHi - dLo)) * (dh - 38);

      let bandsSvg = '';
      let compCards = '';
      (dosyRes.components || []).forEach((comp, idx) => {
        const col = LAB_PALETTE[idx % LAB_PALETTE.length];
        const yBand = dy(comp.meanLogD);
        bandsSvg += `<rect x="44" y="${(yBand - 8).toFixed(1)}" width="${dw - 60}" height="16" rx="4" fill="${col}" fill-opacity="0.14"/>
          <line x1="44" y1="${yBand.toFixed(1)}" x2="${dw - 16}" y2="${yBand.toFixed(1)}" stroke="${col}" stroke-dasharray="4 3" stroke-width="1.2"/>`;
        for (const pk of comp.peaks || []) {
          bandsSvg += `<circle cx="${dx(pk.ppm).toFixed(1)}" cy="${dy(pk.logD).toFixed(1)}" r="4.2" fill="${col}"/>
            <text x="${dx(pk.ppm).toFixed(1)}" y="${(dy(pk.logD) - 7).toFixed(1)}" font-size="9" text-anchor="middle">${E(pk.label || pk.id)}</text>`;
        }
        compCards += `<div class="lab-comp-card">
          <div class="lab-comp-top">
            <span><span class="lab-swatch" style="background:${col}"></span> ${E(T(`组分 ${idx + 1}`, `Cluster ${idx + 1}`))} (${comp.peakCount})</span>
            <span>log D = ${comp.meanLogD.toFixed(2)}</span>
          </div>
          <div class="lab-comp-meta">
            <span>r_H = ${comp.hydrodynamicRadiusA.toFixed(2)} Å</span>
            <span>D = ${comp.meanD_m2s.toExponential(2)} m²/s</span>
            <span>MW_est ≈ ${comp.estimatedMW_Da.toFixed(0)} Da</span>
          </div>
        </div>`;
      });

      dosyHtml = `<div class="lab-plot-box">
          <div class="lab-plot-head">
            <span>${E(T('DOSY 扩散聚类（log D vs δ ppm）', 'DOSY Diffusion Clustering (log D vs δ ppm)'))}</span>
            <span>${E(dosyRes.solvent)} · ${dosyRes.tempK} K · η=${dosyRes.viscosity_mPas} mPa·s</span>
          </div>
          <svg class="lab-svg" viewBox="0 0 ${dw} ${dh}" role="img" aria-label="DOSY diffusion clusters">
            <line x1="44" y1="14" x2="44" y2="${dh - 24}" stroke="var(--line)"/>
            <line x1="44" y1="${dh - 24}" x2="${dw - 16}" y2="${dh - 24}" stroke="var(--line)"/>
            <text x="40" y="20" font-size="9" text-anchor="end">${dHi.toFixed(1)}</text>
            <text x="40" y="${dh - 26}" font-size="9" text-anchor="end">${dLo.toFixed(1)}</text>
            <text x="46" y="${dh - 8}" font-size="9.5">${pHi.toFixed(1)} ppm</text>
            <text x="${dw - 16}" y="${dh - 8}" font-size="9.5" text-anchor="end">${pLo.toFixed(1)} ppm</text>
            ${bandsSvg}
          </svg>
        </div>
        <div class="lab-comp-grid">${compCards}</div>`;
    }

    const coupledOpts = ['13C', '1H', '19F', '31P']
      .map(n => `<option value="${n}"${st.coupledNuc === n ? ' selected' : ''}>${n}</option>`)
      .join('');

    return `
      <div class="lab-card">
        <div class="lab-card-head">
          <span class="lab-card-title">${E(T('Karplus & NOE 立体构型校验 (StereoFitter)', 'Karplus & NOE StereoFitter'))}</span>
          <span class="lab-badge lab-badge-der">DERIVED · Karplus + ISPA r⁻⁶</span>
        </div>
        <div class="lab-pill-row">
          <button type="button" class="lab-pill${st.mode === 'alkene' ? ' active' : ''}" data-stereo-mode="alkene">${E(T('烯烃 E / Z', 'Alkene E / Z'))}</button>
          <button type="button" class="lab-pill${st.mode === 'chair' ? ' active' : ''}" data-stereo-mode="chair">${E(T('环己烷 轴向 / 平伏', 'Chair Axial / Equatorial'))}</button>
        </div>
        <div class="lab-controls">
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>³J (Hz)</span><span class="lab-ctrl-val" data-lab-live="stereo-jHz">${st.jHz.toFixed(1)} Hz</span></label>
            <input type="range" class="lab-range" min="0.5" max="18" step="0.1" value="${st.jHz}" data-stereo-ctrl="jHz" />
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>HLA ΣΔχ</span><span class="lab-ctrl-val" data-lab-live="stereo-enSum">${st.enSum.toFixed(1)}</span></label>
            <input type="range" class="lab-range" min="0" max="3" step="0.2" value="${st.enSum}" data-stereo-ctrl="enSum" />
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('NOE 强度', 'NOE Strength'))}</span></label>
            <select class="lab-select" data-stereo-ctrl="noeStrength">
              <option value="strong"${st.noeStrength === 'strong' ? ' selected' : ''}>Strong (1.8–2.5 Å)</option>
              <option value="medium"${st.noeStrength === 'medium' ? ' selected' : ''}>Medium (2.5–3.5 Å)</option>
              <option value="weak"${st.noeStrength === 'weak' ? ' selected' : ''}>Weak (3.5–5.0 Å)</option>
              <option value="absent"${st.noeStrength === 'absent' ? ' selected' : ''}>Absent (&gt;5.0 Å)</option>
            </select>
          </div>
        </div>
        <div class="lab-body" data-lab-live="stereo-karplus">
          <div class="lab-plot-box">
            <div class="lab-plot-head">
              <span>${E(T('Karplus 曲线 ³J(φ) vs 二面角 φ (0°–180°)', 'Karplus Curve ³J(φ) vs Dihedral φ (0°–180°)'))}</span>
              <span>${intersections.length ? 'φ ≈ ' + intersections.map(d => d.toFixed(0) + '°').join(' / ') : '—'}</span>
            </div>
            <svg class="lab-svg" viewBox="0 0 ${kw} ${kh}" role="img" aria-label="Karplus dihedral curve">
              <line x1="28" y1="${kh - 24}" x2="${kw - 16}" y2="${kh - 24}" stroke="var(--line)"/>
              <line x1="28" y1="${jLineY.toFixed(1)}" x2="${kw - 16}" y2="${jLineY.toFixed(1)}" stroke="var(--hot)" stroke-dasharray="4 3" stroke-width="1.2"/>
              <path d="${kPath}" fill="none" stroke="var(--lab-acc)" stroke-width="2"/>
              ${hitDots}
              <text x="28" y="${kh - 7}" font-size="9.5">0°</text>
              <text x="${kx(90).toFixed(1)}" y="${kh - 7}" font-size="9.5" text-anchor="middle">90°</text>
              <text x="${kx(180).toFixed(1)}" y="${kh - 7}" font-size="9.5" text-anchor="end">180°</text>
              <text x="24" y="${(jLineY + 3).toFixed(1)}" font-size="9" text-anchor="end" fill="var(--hot)">${st.jHz.toFixed(1)}</text>
            </svg>
          </div>
          <div class="lab-bars">${stereoBars}</div>
          <div class="lab-note">${E(pickBi(stereoRes.rationale))}</div>
        </div>

        <div class="lab-two-col">
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>NOE ISPA I / I_ref</span><span class="lab-ctrl-val" data-lab-live="stereo-noeRatio">${st.noeRatio.toFixed(2)} → r ≈ ${nr0 ? nr0.distanceA.toFixed(2) : '—'} Å</span></label>
            <input type="range" class="lab-range" min="0.02" max="4.0" step="0.02" value="${st.noeRatio}" data-stereo-ctrl="noeRatio" />
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('参考内标距离 r_ref', 'Reference Distance r_ref'))}</span><span class="lab-ctrl-val" data-lab-live="stereo-noeBounds">${nr0 ? `[${nr0.lowerA}–${nr0.upperA} Å]` : ''}</span></label>
            <select class="lab-select" data-stereo-ctrl="noeRefDist">
              <option value="1.78"${st.noeRefDist === 1.78 ? ' selected' : ''}>1.78 Å (${E(T('偕二氢 gem-CH₂', 'geminal CH₂'))})</option>
              <option value="2.5"${st.noeRefDist === 2.5 ? ' selected' : ''}>2.50 Å (${E(T('邻位芳氢 ortho-Ar', 'ortho-aryl H'))})</option>
            </select>
          </div>
        </div>
        ${specNoeHtml}
      </div>

      <div class="lab-card">
        <div class="lab-card-head">
          <span class="lab-card-title">${E(T('多核 NMR 参考图谱与偶合速查 (NUCLEI_DB)', 'Multi-Nucleus Reference Atlas (NUCLEI_DB)'))}</span>
          <span class="lab-badge lab-badge-der">IUPAC Ξ</span>
        </div>
        <div class="lab-pill-row">${nucPills}</div>
        <div class="lab-kpis">
          <div class="lab-kpi"><span class="lab-kpi-k">Spin / Abund</span><span class="lab-kpi-v">I=${nucMeta.spin} · ${nucMeta.naturalAbundancePct}%</span></div>
          <div class="lab-kpi"><span class="lab-kpi-k">Ξ Ratio (¹H=100)</span><span class="lab-kpi-v">${nucMeta.freqRatio1H.toFixed(4)}</span></div>
          <div class="lab-kpi"><span class="lab-kpi-k">Reference</span><span class="lab-kpi-v">${E(nucMeta.reference)}</span></div>
          <div class="lab-kpi"><span class="lab-kpi-k">Range (ppm)</span><span class="lab-kpi-v">${nucMeta.shiftRangePpm[0]}..${nucMeta.shiftRangePpm[1]}</span></div>
        </div>
        <div class="lab-controls">
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('化学位移 δ (ppm)', 'Shift δ (ppm)'))}</span></label>
            <input type="number" step="0.1" class="lab-num" value="${st.shiftMatchPpm}" data-stereo-ctrl="shiftMatchPpm" />
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('观测偶合 J (Hz)', 'Observed J (Hz)'))}</span></label>
            <input type="number" step="0.1" class="lab-num" value="${st.jMatchHz}" data-stereo-ctrl="jMatchHz" />
          </div>
          <div class="lab-ctrl">
            <label class="lab-ctrl-label"><span>${E(T('偶合核', 'Coupled Nucleus'))}</span></label>
            <select class="lab-select" data-stereo-ctrl="coupledNuc">${coupledOpts}</select>
          </div>
        </div>
        <div class="lab-body" data-lab-live="stereo-nuc-out">
          <div class="lab-pill-row">${jHitsHtml}</div>
          <div class="lab-zone-list">${zonesHtml}</div>
        </div>
      </div>

      <div class="lab-card">
        <div class="lab-card-head">
          <span class="lab-card-title">${E(T('DOSY 扩散聚类与流体力学半径', 'DOSY Diffusion Clustering & Stokes–Einstein r_H'))}</span>
          <span class="lab-badge ${dosySimulated ? 'lab-badge-sim' : 'lab-badge-der'}">${dosySimulated ? 'SIMULATED · DEMO' : 'DERIVED · STOKES–EINSTEIN'}</span>
        </div>
        ${!dosySpec ? `<div class="lab-actions"><button type="button" class="lab-btn${st.dosyDemo ? ' active' : ''}" data-stereo-action="toggle-dosy">${E(st.dosyDemo ? T('隐藏模拟双组分示例', 'Hide Simulated Demo') : T('载入双组分模拟示例（目标物 + 溶剂）', 'Load Target + Solvent Demo (Simulated)'))}</button></div>` : ''}
        ${dosyHtml || `<div class="lab-note">${E(T('当前案例无 DOSY 谱图；可点击上方按钮体验双组分 DOSY 聚类。', 'No DOSY spectrum in this spec; click above to preview 2-component DOSY clustering.'))}</div>`}
      </div>`;
  }

  // ==================== MASTER RENDER & EVENT WIRING ====================
  function draw() {
    if (!labActiveContainer) return;
    cancelLabPatchRaf();
    const tabs = [
      ['fid', T('FID 处理台', 'FID Lab')],
      ['gsd', T('GSD 分峰', 'GSD Fit')],
      ['dnmr', T('DNMR 交换', 'DNMR')],
      ['verify', T('验证 & DP4+', 'Verify & DP4+')],
      ['stereo', T('立体 · 多核 · DOSY', 'Stereo · Nuc · DOSY')],
    ];
    const tabHtml = tabs
      .map(
        ([id, label]) =>
          `<button type="button" role="tab" class="lab-tab${LAB_STATE.tab === id ? ' active' : ''}" aria-selected="${LAB_STATE.tab === id}" data-lab-tab="${id}">${E(label)}</button>`
      )
      .join('');

    let bodyHtml = '';
    try {
      if (LAB_STATE.tab === 'fid') bodyHtml = renderFidTab();
      else if (LAB_STATE.tab === 'gsd') bodyHtml = renderGsdTab();
      else if (LAB_STATE.tab === 'dnmr') bodyHtml = renderDnmrTab();
      else if (LAB_STATE.tab === 'verify') bodyHtml = renderVerifyTab();
      else bodyHtml = renderStereoTab();
    } catch (err) {
      bodyHtml = `<div class="lab-note warn">Lab compute error: ${E(err?.message || String(err))}</div>`;
    }

    containerEl.innerHTML = `
      <div class="lab-head">
        <div class="lab-title-group">
          <span class="lab-title">${E(T('交互式 NMR 实验室', 'Interactive NMR Lab'))}</span>
          <span class="lab-badge lab-badge-der">v3 Pro</span>
        </div>
        <button type="button" class="lab-close" data-lab-close>← ${E(T('返回谱图', 'Close'))}</button>
      </div>
      <div class="lab-tabs" role="tablist">${tabHtml}</div>
      <div class="lab-body">${bodyHtml}</div>`;

    bindEvents();
  }

  // In-place DOM patcher for Stereo / fallback controls (never detaches active controls!)
  function patchLiveZones(renderFn) {
    if (typeof document === 'undefined' || typeof document.createElement !== 'function') {
      draw();
      return;
    }
    const tmp = document.createElement('div');
    try {
      tmp.innerHTML = renderFn();
    } catch {
      draw();
      return;
    }
    tmp.querySelectorAll('[data-lab-live]').forEach(nextEl => {
      const key = nextEl.dataset.labLive;
      const curEl = containerEl.querySelector(`[data-lab-live="${key}"]`);
      if (curEl) {
        if (curEl.className !== nextEl.className) curEl.className = nextEl.className;
        curEl.innerHTML = nextEl.innerHTML;
      }
    });
  }

  function bindEvents() {
    const closeBtn = containerEl.querySelector('[data-lab-close]');
    if (closeBtn) closeBtn.onclick = () => typeof ctx.closeLab === 'function' && ctx.closeLab();

    containerEl.querySelectorAll('[data-lab-tab]').forEach(btn => {
      btn.onclick = () => {
        LAB_STATE.tab = btn.dataset.labTab;
        draw();
      };
    });

    // Tab 1: FID Lab events (rAF-coalesced + Split Pre-Phase FFT cache + zero-innerHTML live SVG patching!)
    containerEl.querySelectorAll('[data-fid-ctrl]').forEach(el => {
      const key = el.dataset.fidCtrl;
      const isSelect = el.tagName === 'SELECT';
      el.addEventListener(isSelect ? 'change' : 'input', () => {
        if (key === 'specId' || key === 'scenario' || key === 'apod') {
          LAB_STATE.fid[key] = el.value;
          if (key === 'specId' || key === 'scenario') {
            LAB_STATE.fid.ph0Deg = 0;
            LAB_STATE.fid.ph1Deg = 0;
          }
          draw();
        } else {
          LAB_STATE.fid[key] = Number(el.value);
          scheduleLabPatch(patchFidFast);
        }
      });
    });
    containerEl.querySelectorAll('[data-fid-zf]').forEach(btn => {
      btn.onclick = () => {
        LAB_STATE.fid.zf = Number(btn.dataset.fidZf);
        draw();
      };
    });
    containerEl.querySelectorAll('[data-fid-action]').forEach(btn => {
      btn.onclick = () => {
        const act = btn.dataset.fidAction;
        const st = LAB_STATE.fid;
        if (act === 'toggle-grpdly') st.removeGrpdly = !st.removeGrpdly;
        else if (act === 'toggle-als') st.baselineOn = !st.baselineOn;
        else if (act === 'reset') {
          st.apod = 'em';
          st.lbHz = 0.6;
          st.zf = 2;
          st.removeGrpdly = true;
          st.ph0Deg = 0;
          st.ph1Deg = 0;
          st.baselineOn = false;
        } else if (act === 'acme' && LAB.dsp && spectra1D.length) {
          const sp = spectra1D.find(s => s.id === st.specId) || spectra1D[0];
          const { pre } = ensureFidPrePhase(sp, st);
          const acme = LAB.dsp.autoPhaseACME(pre.reFFT, pre.imFFT, { pivotFrac: 0.5 });
          st.ph0Deg = +Number(acme.ph0Deg || 0).toFixed(1);
          st.ph1Deg = +Number(acme.ph1Deg || 0).toFixed(1);
        }
        draw();
      };
    });

    // Tab 2: GSD events (lightweight hover highlight without full re-render!)
    containerEl.querySelectorAll('[data-gsd-ctrl]').forEach(el => {
      el.onchange = () => {
        const key = el.dataset.gsdCtrl;
        LAB_STATE.gsd[key] = el.value;
        if (key === 'specId') LAB_STATE.gsd.region = 'full';
        LAB_STATE.gsd.hoverIdx = -1;
        draw();
      };
    });
    const gsdComps = containerEl.querySelectorAll('[data-gsd-comp]');
    const gsdCards = containerEl.querySelectorAll('[data-gsd-card]');
    const setGsdHover = idx => {
      LAB_STATE.gsd.hoverIdx = idx;
      gsdComps.forEach(g => {
        const ci = Number(g.dataset.gsdComp);
        g.classList.toggle('is-hl', idx === ci);
        g.classList.toggle('is-dim', idx >= 0 && idx !== ci);
      });
      gsdCards.forEach(c => c.classList.toggle('is-hl', Number(c.dataset.gsdCard) === idx));
    };
    gsdCards.forEach(card => {
      const idx = Number(card.dataset.gsdCard);
      card.onmouseenter = () => setGsdHover(idx);
      card.onmouseleave = () => setGsdHover(-1);
    });

    // Tab 3: DNMR events (rAF-coalesced + cached slowMax + zero-innerHTML SVG patching!)
    containerEl.querySelectorAll('[data-dnmr-ctrl]').forEach(el => {
      const key = el.dataset.dnmrCtrl;
      const isSelect = el.tagName === 'SELECT';
      el.addEventListener(isSelect ? 'change' : 'input', () => {
        if (key === 'preset') {
          const found = getDnmrPresets().find(p => p.id === el.value);
          if (found) applyDnmrPreset(found);
          draw();
        } else {
          LAB_STATE.dnmr[key] = Number(el.value);
          scheduleLabPatch(patchDnmrFast);
        }
      });
    });
    containerEl.querySelectorAll('[data-dnmr-action]').forEach(btn => {
      btn.onclick = () => {
        const act = btn.dataset.dnmrAction;
        const st = LAB_STATE.dnmr;
        const dNu = Math.abs(st.ppmA - st.ppmB) * st.bfMHz;
        const cm = LAB.dsp?.coalescenceMetrics ? LAB.dsp.coalescenceMetrics(dNu, st.deltaG) : null;
        const tc = cm?.T_c_K || 320;
        if (act === 'jump-tc') st.tempK = Math.max(170, Math.min(450, Math.round(tc)));
        else if (act === 'slow') st.tempK = Math.max(170, Math.min(450, Math.round(tc - 55)));
        else if (act === 'fast') st.tempK = Math.max(170, Math.min(450, Math.round(tc + 65)));
        draw();
      };
    });

    // Tab 4: Verify & DP4+ events (reuses memoized Verify/DP4+ results!)
    containerEl.querySelectorAll('[data-verify-atom]').forEach(el => {
      el.onclick = () => {
        const aid = el.dataset.verifyAtom;
        LAB_STATE.verify.expandedAtom = LAB_STATE.verify.expandedAtom === aid ? null : aid;
        draw();
      };
    });
    containerEl.querySelectorAll('[data-verify-action]').forEach(btn => {
      btn.onclick = () => {
        const act = btn.dataset.verifyAction;
        let syncHeatmap = false;
        if (act === 'toggle-final') {
          LAB_STATE.verify.useAllFinal = !LAB_STATE.verify.useAllFinal;
          syncHeatmap = LAB_STATE.verify.heatmapOn;
        } else if (act === 'self-check') {
          LAB_STATE.verify.selfCheck = true;
        } else if (act === 'toggle-heatmap') {
          LAB_STATE.verify.heatmapOn = !LAB_STATE.verify.heatmapOn;
          syncHeatmap = true;
        }
        draw();
        if (syncHeatmap && typeof ctx.setHeatmap === 'function' && LAB.predictor && S.molecule) {
          const { cmp } = getVerifyResults(LAB_STATE.verify);
          ctx.setHeatmap(LAB_STATE.verify.heatmapOn, cmp);
        }
      };
    });

    // Tab 5: Stereo / Multi-Nuc / DOSY events (rAF-coalesced slider inputs!)
    containerEl.querySelectorAll('[data-stereo-mode]').forEach(btn => {
      btn.onclick = () => {
        LAB_STATE.stereo.mode = btn.dataset.stereoMode;
        LAB_STATE.stereo.jHz = LAB_STATE.stereo.mode === 'chair' ? 12.2 : 15.5;
        draw();
      };
    });
    containerEl.querySelectorAll('[data-stereo-nuc]').forEach(btn => {
      btn.onclick = () => {
        LAB_STATE.stereo.activeNuc = btn.dataset.stereoNuc;
        const nMeta = LAB.stereo?.NUCLEI_DB?.[LAB_STATE.stereo.activeNuc];
        if (nMeta?.regions?.[0]) LAB_STATE.stereo.shiftMatchPpm = nMeta.regions[0].typical;
        draw();
      };
    });
    containerEl.querySelectorAll('[data-stereo-ctrl]').forEach(el => {
      const key = el.dataset.stereoCtrl;
      const isSelect = el.tagName === 'SELECT';
      el.addEventListener(isSelect ? 'change' : 'input', () => {
        if (key === 'noeStrength' || key === 'coupledNuc') {
          LAB_STATE.stereo[key] = el.value;
          scheduleLabPatch(() => patchLiveZones(renderStereoTab));
        } else {
          const rawStr = String(el.value ?? '').trim();
          if (rawStr === '' || rawStr === '-' || rawStr === '+') return;
          const num = Number(rawStr);
          if (Number.isFinite(num)) {
            LAB_STATE.stereo[key] = num;
            scheduleLabPatch(() => patchLiveZones(renderStereoTab));
          }
        }
      });
    });
    containerEl.querySelectorAll('[data-stereo-action]').forEach(btn => {
      btn.onclick = () => {
        if (btn.dataset.stereoAction === 'toggle-dosy') LAB_STATE.stereo.dosyDemo = !LAB_STATE.stereo.dosyDemo;
        draw();
      };
    });
  }

  draw();
}

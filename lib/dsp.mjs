// Zero-dependency NMR Signal Processing (FFT / FID / ACME / ALS), Global Spectral
// Deconvolution (GSD), and Dynamic NMR (McConnell-Bloch) Engine (MIT).
// Pure ESM: works identically in Node.js >= 18 and modern browsers with zero Node imports.
// Ground rule: all synthetic FIDs, deconvolved fits, and DNMR lineshapes carry explicit
// provenance stamps (`simulated: true` or `derived: true`) and never substitute for measured data.

export const PHYSICAL_CONSTANTS = Object.freeze({
  kB: 1.380649e-23, // J K^-1 (CODATA 2018 exact)
  h: 6.62607015e-34, // J s (CODATA 2018 exact)
  R: 8.314462618, // J mol^-1 K^-1 (exact)
});

const TWO_PI = 2 * Math.PI;
const DEG2RAD = Math.PI / 180;
const RAD2DEG = 180 / Math.PI;
const LN2 = Math.LN2;
const GAUSS_AREA_FACTOR = 0.5 * Math.sqrt(Math.PI / LN2); // ~1.0644670194312262
const LORENTZ_AREA_FACTOR = Math.PI / 2; // ~1.5707963267948966

// ---------- Internal Array & Math Utilities ----------

export function nextPow2(n) {
  const k = Math.floor(Number(n) || 0);
  if (k <= 1) return 1;
  let p = 1;
  while (p < k) p *= 2;
  return p;
}

function toFiniteFloat64(arr, targetLen = null) {
  const srcLen = arr && typeof arr.length === 'number' ? arr.length : 0;
  const len = targetLen === null ? srcLen : Math.max(0, targetLen);
  const out = new Float64Array(len);
  const copyLen = Math.min(srcLen, len);
  if (arr instanceof Float64Array) {
    for (let i = 0; i < copyLen; i++) {
      const v = arr[i];
      out[i] = v - v === 0 ? v : 0;
    }
  } else {
    for (let i = 0; i < copyLen; i++) {
      const v = Number(arr[i]);
      out[i] = v - v === 0 ? v : 0;
    }
  }
  return out;
}

function normalizeComplexPair(re, im) {
  const nRe = re && typeof re.length === 'number' ? re.length : 0;
  const nIm = im && typeof im.length === 'number' ? im.length : 0;
  const n = Math.max(nRe, nIm);
  return {
    re: toFiniteFloat64(re, n),
    im: im ? toFiniteFloat64(im, n) : new Float64Array(n),
    n,
  };
}

function wrapAngleDeg180(deg) {
  if (!Number.isFinite(deg)) return 0;
  let a = ((deg + 180) % 360 + 360) % 360 - 180;
  if (a <= -180) a += 360;
  return a;
}

// O(N) expected (and O(N) on all-equal arrays via 3-way Dutch National Flag partition)
// in-place exact median on a Float64Array.
function quickSelect3Way(a, lo, hi, k) {
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    // Median-of-3 pivot selection
    const vLo = a[lo];
    const vMid = a[mid];
    const vHi = a[hi];
    let pivot;
    if (vLo < vMid) {
      pivot = vMid < vHi ? vMid : vLo < vHi ? vHi : vLo;
    } else {
      pivot = vLo < vHi ? vLo : vMid < vHi ? vHi : vMid;
    }
    let lt = lo;
    let i = lo;
    let gt = hi;
    while (i <= gt) {
      const v = a[i];
      if (v < pivot) {
        a[i] = a[lt];
        a[lt] = v;
        lt++;
        i++;
      } else if (v > pivot) {
        a[i] = a[gt];
        a[gt] = v;
        gt--;
      } else {
        i++;
      }
    }
    if (k < lt) {
      hi = lt - 1;
    } else if (k > gt) {
      lo = gt + 1;
    } else {
      return a[k];
    }
  }
  return a[lo];
}

function medianInPlace(buf, len = buf.length) {
  if (!len) return 0;
  if (len === 1) return buf[0];
  if (len === 2) return 0.5 * (buf[0] + buf[1]);
  const mid = len >> 1;
  const hiVal = quickSelect3Way(buf, 0, len - 1, mid);
  if (len & 1) return hiVal;
  let loVal = buf[0];
  for (let i = 1; i < mid; i++) {
    if (buf[i] > loVal) loVal = buf[i];
  }
  return 0.5 * (loVal + hiVal);
}

function medianOf(arr) {
  const n = arr.length;
  if (!n) return 0;
  if (n === 1) return arr[0];
  const copy = new Float64Array(n);
  copy.set(arr);
  return medianInPlace(copy, n);
}

function mulberry32(seed) {
  let a = (Number(seed) >>> 0) || 42;
  return function nextRand() {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function gaussianRandomPair(rng) {
  let u1 = rng();
  if (u1 < 1e-12) u1 = 1e-12;
  const u2 = rng();
  const r = Math.sqrt(-2 * Math.log(u1));
  const theta = TWO_PI * u2;
  return [r * Math.cos(theta), r * Math.sin(theta)];
}

// ============================================================================
// 1. Complex FFT / IFFT & FID Processing Pipeline
// ============================================================================

// Capped LRU cache of bit-reversal swap pairs & stage-packed Radix-4 twiddle tables.
const MAX_FFT_PLAN_CACHE = 24;
const fftPlanCache = new Map();

function getFftPlan(n) {
  let plan = fftPlanCache.get(n);
  if (plan) {
    if (fftPlanCache.size >= MAX_FFT_PLAN_CACHE) {
      fftPlanCache.delete(n);
      fftPlanCache.set(n, plan);
    }
    return plan;
  }

  // Precompute bit-reversal swap pairs (i < j) for branchless permutation
  const swapTmp = new Uint32Array(n);
  let swapCount = 0;
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    while (j & bit) {
      j ^= bit;
      bit >>= 1;
    }
    j ^= bit;
    if (i < j) {
      swapTmp[swapCount++] = i;
      swapTmp[swapCount++] = j;
    }
  }
  const swaps = swapTmp.slice(0, swapCount);

  let oddLog2 = false;
  for (let t = n; t > 1; t >>= 1) oddLog2 = !oddLog2;

  // Stage-packed interleaved Radix-4 twiddle tables:
  // For each fused Radix-4 stage `len = 4*q`, store [c1, s1, c2, s2, c3, s3] for j = 0..q-1
  // where (ck, sk) = (cos(2*pi*k*j/len), sin(2*pi*k*j/len)).
  const firstLen = oddLog2 ? 8 : 16;
  let totalQ = 0;
  for (let len = firstLen; len <= n; len <<= 2) totalQ += len >> 2;
  const tw = new Float64Array(totalQ * 6);
  let off = 0;
  for (let len = firstLen; len <= n; len <<= 2) {
    const q = len >> 2;
    const step = TWO_PI / len;
    for (let j = 0; j < q; j++) {
      const a1 = step * j;
      const a2 = a1 + a1;
      const a3 = a2 + a1;
      tw[off++] = Math.cos(a1);
      tw[off++] = Math.sin(a1);
      tw[off++] = Math.cos(a2);
      tw[off++] = Math.sin(a2);
      tw[off++] = Math.cos(a3);
      tw[off++] = Math.sin(a3);
    }
  }

  plan = { swaps, oddLog2, tw };
  if (fftPlanCache.size >= MAX_FFT_PLAN_CACHE) {
    fftPlanCache.delete(fftPlanCache.keys().next().value);
  }
  fftPlanCache.set(n, plan);
  return plan;
}

// In-place iterative mixed-Radix (Radix-4 / Radix-2) Cooley-Tukey FFT on power-of-2 Float64Arrays.
// inverse = false -> X[k] = sum_n x[n] exp(-i 2pi k n / N)
// inverse = true  -> x[n] = (1/N) sum_k X[k] exp(+i 2pi k n / N)
function radix2TransformInPlace(re, im, inverse) {
  const n = re.length;
  if (n <= 1) return;

  const { swaps, oddLog2, tw } = getFftPlan(n);

  // Branchless bit-reversal swaps
  for (let s = 0, sLen = swaps.length; s < sLen; s += 2) {
    const i = swaps[s];
    const j = swaps[s + 1];
    const tr = re[i]; re[i] = re[j]; re[j] = tr;
    const ti = im[i]; im[i] = im[j]; im[j] = ti;
  }

  let firstLen;
  if (oddLog2) {
    // Stage len = 2
    for (let i = 0; i < n; i += 2) {
      const r0 = re[i], i0 = im[i], r1 = re[i + 1], i1 = im[i + 1];
      re[i] = r0 + r1; im[i] = i0 + i1;
      re[i + 1] = r0 - r1; im[i + 1] = i0 - i1;
    }
    firstLen = 8;
  } else {
    // Fused len = 2 + len = 4 stage (zero trig, single memory pass)
    if (!inverse) {
      for (let i = 0; i < n; i += 4) {
        const aR = re[i], aI = im[i], bR = re[i + 1], bI = im[i + 1];
        const cR = re[i + 2], cI = im[i + 2], dR = re[i + 3], dI = im[i + 3];
        const p0R = aR + bR, p0I = aI + bI, p1R = aR - bR, p1I = aI - bI;
        const q0R = cR + dR, q0I = cI + dI, q1R = cR - dR, q1I = cI - dI;
        re[i] = p0R + q0R; im[i] = p0I + q0I;
        re[i + 2] = p0R - q0R; im[i + 2] = p0I - q0I;
        re[i + 1] = p1R + q1I; im[i + 1] = p1I - q1R;
        re[i + 3] = p1R - q1I; im[i + 3] = p1I + q1R;
      }
    } else {
      for (let i = 0; i < n; i += 4) {
        const aR = re[i], aI = im[i], bR = re[i + 1], bI = im[i + 1];
        const cR = re[i + 2], cI = im[i + 2], dR = re[i + 3], dI = im[i + 3];
        const p0R = aR + bR, p0I = aI + bI, p1R = aR - bR, p1I = aI - bI;
        const q0R = cR + dR, q0I = cI + dI, q1R = cR - dR, q1I = cI - dI;
        re[i] = p0R + q0R; im[i] = p0I + q0I;
        re[i + 2] = p0R - q0R; im[i + 2] = p0I - q0I;
        re[i + 1] = p1R - q1I; im[i + 1] = p1I + q1R;
        re[i + 3] = p1R + q1I; im[i + 3] = p1I - q1R;
      }
    }
    firstLen = 16;
  }

  // Fused Radix-4 stages (3 complex multiplies per 4-point butterfly, half the memory sweeps)
  let stageBase = 0;
  if (!inverse) {
    for (let len = firstLen; len <= n; len <<= 2) {
      const q = len >> 2;
      const q2 = q << 1;
      const q3 = q2 + q;
      for (let i = 0; i < n; i += len) {
        let tOff = stageBase;
        for (let j = 0; j < q; j++) {
          const i0 = i + j, i1 = i0 + q, i2 = i0 + q2, i3 = i0 + q3;
          const c1 = tw[tOff], s1 = tw[tOff + 1];
          const c2 = tw[tOff + 2], s2 = tw[tOff + 3];
          const c3 = tw[tOff + 4], s3 = tw[tOff + 5];
          tOff += 6;

          const aR = re[i0], aI = im[i0];
          const bR = re[i1], bI = im[i1];
          const cR = re[i2], cI = im[i2];
          const dR = re[i3], dI = im[i3];

          const t1R = bR * c2 + bI * s2, t1I = bI * c2 - bR * s2;
          const t2R = cR * c1 + cI * s1, t2I = cI * c1 - cR * s1;
          const t3R = dR * c3 + dI * s3, t3I = dI * c3 - dR * s3;

          const p0R = aR + t1R, p0I = aI + t1I;
          const p1R = aR - t1R, p1I = aI - t1I;
          const q0R = t2R + t3R, q0I = t2I + t3I;
          const q1R = t2R - t3R, q1I = t2I - t3I;

          re[i0] = p0R + q0R; im[i0] = p0I + q0I;
          re[i2] = p0R - q0R; im[i2] = p0I - q0I;
          re[i1] = p1R + q1I; im[i1] = p1I - q1R;
          re[i3] = p1R - q1I; im[i3] = p1I + q1R;
        }
      }
      stageBase += q * 6;
    }
  } else {
    for (let len = firstLen; len <= n; len <<= 2) {
      const q = len >> 2;
      const q2 = q << 1;
      const q3 = q2 + q;
      for (let i = 0; i < n; i += len) {
        let tOff = stageBase;
        for (let j = 0; j < q; j++) {
          const i0 = i + j, i1 = i0 + q, i2 = i0 + q2, i3 = i0 + q3;
          const c1 = tw[tOff], s1 = tw[tOff + 1];
          const c2 = tw[tOff + 2], s2 = tw[tOff + 3];
          const c3 = tw[tOff + 4], s3 = tw[tOff + 5];
          tOff += 6;

          const aR = re[i0], aI = im[i0];
          const bR = re[i1], bI = im[i1];
          const cR = re[i2], cI = im[i2];
          const dR = re[i3], dI = im[i3];

          const t1R = bR * c2 - bI * s2, t1I = bR * s2 + bI * c2;
          const t2R = cR * c1 - cI * s1, t2I = cR * s1 + cI * c1;
          const t3R = dR * c3 - dI * s3, t3I = dR * s3 + dI * c3;

          const p0R = aR + t1R, p0I = aI + t1I;
          const p1R = aR - t1R, p1I = aI - t1I;
          const q0R = t2R + t3R, q0I = t2I + t3I;
          const q1R = t2R - t3R, q1I = t2I - t3I;

          re[i0] = p0R + q0R; im[i0] = p0I + q0I;
          re[i2] = p0R - q0R; im[i2] = p0I - q0I;
          re[i1] = p1R - q1I; im[i1] = p1I + q1R;
          re[i3] = p1R + q1I; im[i3] = p1I - q1R;
        }
      }
      stageBase += q * 6;
    }
    const invN = 1 / n;
    for (let i = 0; i < n; i++) {
      re[i] *= invN;
      im[i] *= invN;
    }
  }
}

export function fft(re, im = null) {
  const pair = normalizeComplexPair(re, im);
  const origN = pair.n;
  if (origN === 0) {
    return { re: new Float64Array(0), im: new Float64Array(0), n: 0, originalLength: 0 };
  }
  const N = nextPow2(origN);
  let outRe;
  let outIm;
  if (N === origN) {
    outRe = pair.re;
    outIm = pair.im;
  } else {
    outRe = new Float64Array(N);
    outIm = new Float64Array(N);
    outRe.set(pair.re);
    outIm.set(pair.im);
  }
  radix2TransformInPlace(outRe, outIm, false);
  return { re: outRe, im: outIm, n: N, originalLength: origN };
}

export function ifft(re, im = null) {
  const pair = normalizeComplexPair(re, im);
  const origN = pair.n;
  if (origN === 0) {
    return { re: new Float64Array(0), im: new Float64Array(0), n: 0, originalLength: 0 };
  }
  const N = nextPow2(origN);
  let outRe;
  let outIm;
  if (N === origN) {
    outRe = pair.re;
    outIm = pair.im;
  } else {
    outRe = new Float64Array(N);
    outIm = new Float64Array(N);
    outRe.set(pair.re);
    outIm.set(pair.im);
  }
  radix2TransformInPlace(outRe, outIm, true);
  return { re: outRe, im: outIm, n: N, originalLength: origN };
}

export function fftShift(re, im = null) {
  const pair = normalizeComplexPair(re, im);
  const n = pair.n;
  const outRe = new Float64Array(n);
  const outIm = new Float64Array(n);
  if (n > 0) {
    const shift = n >> 1;
    const split = n - shift;
    outRe.set(pair.re.subarray(split), 0);
    outRe.set(pair.re.subarray(0, split), shift);
    outIm.set(pair.im.subarray(split), 0);
    outIm.set(pair.im.subarray(0, split), shift);
  }
  return { re: outRe, im: outIm };
}

export function ifftShift(re, im = null) {
  const pair = normalizeComplexPair(re, im);
  const n = pair.n;
  const outRe = new Float64Array(n);
  const outIm = new Float64Array(n);
  if (n > 0) {
    const shift = n >> 1;
    const split = n - shift;
    outRe.set(pair.re.subarray(shift), 0);
    outRe.set(pair.re.subarray(0, shift), split);
    outIm.set(pair.im.subarray(shift), 0);
    outIm.set(pair.im.subarray(0, shift), split);
  }
  return { re: outRe, im: outIm };
}

// Reorder raw FFT output X[k] into standard descending-ppm NMR spectrum S[m]:
// bin m in [0..N-1] maps to signed normalized frequency f(m) = 0.5 - m / N.
function fftToNmrOrder(re, im) {
  const N = re.length;
  const outRe = new Float64Array(N);
  const outIm = new Float64Array(N);
  if (N === 0) return { re: outRe, im: outIm };
  if (N === 1) {
    outRe[0] = re[0];
    outIm[0] = im[0];
    return { re: outRe, im: outIm };
  }
  const half = N >> 1;
  for (let m = 0; m <= half; m++) {
    const k = half - m;
    outRe[m] = re[k];
    outIm[m] = im[k];
  }
  for (let m = half + 1; m < N; m++) {
    const k = N + half - m;
    outRe[m] = re[k];
    outIm[m] = im[k];
  }
  return { re: outRe, im: outIm };
}

// Subtract mean of tail fraction (default last 1/8 of FID) to eliminate receiver DC spike.
function removeDCOffsetClean(re, im, tailFraction, inPlace) {
  const n = re.length;
  if (n === 0) return { re: new Float64Array(0), im: new Float64Array(0), dcRe: 0, dcIm: 0, tailCount: 0 };
  const frac = Number.isFinite(tailFraction) ? Math.min(1, Math.max(0, tailFraction)) : 0.125;
  const tailCount = Math.max(1, Math.min(n, Math.floor(n * frac) || 1));
  const start = n - tailCount;
  let sumRe = 0;
  let sumIm = 0;
  for (let i = start; i < n; i++) {
    sumRe += re[i];
    sumIm += im[i];
  }
  const dcRe = sumRe / tailCount;
  const dcIm = sumIm / tailCount;
  const outRe = inPlace ? re : new Float64Array(n);
  const outIm = inPlace ? im : new Float64Array(n);
  for (let i = 0; i < n; i++) {
    outRe[i] = re[i] - dcRe;
    outIm[i] = im[i] - dcIm;
  }
  return { re: outRe, im: outIm, dcRe, dcIm, tailCount };
}

export function removeDCOffset(re, im = null, tailFraction = 0.125) {
  const pair = normalizeComplexPair(re, im);
  return removeDCOffsetClean(pair.re, pair.im, tailFraction, true);
}

// Apply circular delay by +shiftSamples (positive delays signal right; negative advances signal left).
// Exact decomposition into integer circular shift + fractional frequency-domain linear phase ramp.
function applyCircularShift(re, im, shiftSamples) {
  const n = re.length;
  if (n <= 1 || !Number.isFinite(shiftSamples) || shiftSamples === 0) {
    return {
      re: re.slice(),
      im: im.slice(),
      intShift: 0,
      fracShift: 0,
    };
  }
  const intShift = Math.round(shiftSamples);
  const fracShift = shiftSamples - intShift;
  const hasFrac = Math.abs(fracShift) >= 1e-12;
  const N = hasFrac ? nextPow2(n) : n;

  // Step 1: Integer circular shift directly into target FFT-sized buffer via native block copies
  const workRe = new Float64Array(N);
  const workIm = new Float64Array(N);
  const offset = ((-intShift) % n + n) % n;
  if (offset === 0) {
    workRe.set(re, 0);
    workIm.set(im, 0);
  } else {
    const firstLen = n - offset;
    workRe.set(re.subarray(offset, n), 0);
    workRe.set(re.subarray(0, offset), firstLen);
    workIm.set(im.subarray(offset, n), 0);
    workIm.set(im.subarray(0, offset), firstLen);
  }

  if (!hasFrac) {
    return { re: workRe, im: workIm, intShift, fracShift: 0 };
  }

  // Step 2: Fractional shift via linear phase ramp in frequency domain (in-place cached FFT + chunked recurrence)
  radix2TransformInPlace(workRe, workIm, false);
  const half = N >> 1;
  const dAng = (-TWO_PI * fracShift) / N;
  const cosD = Math.cos(dAng);
  const sinD = Math.sin(dAng);

  // Positive frequency half: k in [0, half), angle = k * dAng
  for (let base = 0; base < half; base += 256) {
    const end = base + 256 < half ? base + 256 : half;
    const ang0 = base * dAng;
    let c = Math.cos(ang0);
    let s = Math.sin(ang0);
    for (let k = base; k < end; k++) {
      const xr = workRe[k];
      const xi = workIm[k];
      workRe[k] = xr * c - xi * s;
      workIm[k] = xr * s + xi * c;
      const nc = c * cosD - s * sinD;
      s = s * cosD + c * sinD;
      c = nc;
    }
  }
  // Negative frequency half: k in [half, N), angle = (k - N) * dAng
  for (let base = half; base < N; base += 256) {
    const end = base + 256 < N ? base + 256 : N;
    const ang0 = (base - N) * dAng;
    let c = Math.cos(ang0);
    let s = Math.sin(ang0);
    for (let k = base; k < end; k++) {
      const xr = workRe[k];
      const xi = workIm[k];
      workRe[k] = xr * c - xi * s;
      workIm[k] = xr * s + xi * c;
      const nc = c * cosD - s * sinD;
      s = s * cosD + c * sinD;
      c = nc;
    }
  }

  radix2TransformInPlace(workRe, workIm, true);
  return {
    re: N === n ? workRe : workRe.slice(0, n),
    im: N === n ? workIm : workIm.slice(0, n),
    intShift,
    fracShift,
  };
}

// Remove Bruker digital filter group delay (GRPDLY): shifts FID left by `grpdly` dwell points
// via integer circular shift + fractional frequency-domain linear phase ramp.
function removeGroupDelayClean(re, im, grpdly, zeroTail) {
  const n = re.length;
  const g = Number(grpdly);
  if (n === 0 || !Number.isFinite(g) || Math.abs(g) < 1e-12) {
    return { re, im, grpdly: 0, intShift: 0, fracShift: 0 };
  }
  const res = applyCircularShift(re, im, -g);
  if (zeroTail && g > 0) {
    const tail = Math.min(n, Math.ceil(g));
    for (let i = n - tail; i < n; i++) {
      res.re[i] = 0;
      res.im[i] = 0;
    }
  }
  return {
    re: res.re,
    im: res.im,
    grpdly: g,
    intShift: -res.intShift,
    fracShift: -res.fracShift,
  };
}

export function removeGroupDelay(re, im = null, grpdly = 0, { zeroTail = false } = {}) {
  const pair = normalizeComplexPair(re, im);
  return removeGroupDelayClean(pair.re, pair.im, grpdly, Boolean(zeroTail));
}

// FID Window / Apodization functions:
// exponential (EM), gaussian (GM), sineBell, shiftedSine2, trapezoid, none.
function apodizeFIDClean(re, im, opts, inPlace) {
  const n = re.length;
  const win = new Float64Array(n);
  if (n === 0) return { re: new Float64Array(0), im: new Float64Array(0), window: win, type: opts?.type || 'none' };

  const rawType = String(opts?.type ?? opts?.window ?? 'exponential').trim();
  const key = rawType.toLowerCase();
  const swHz = Number.isFinite(opts?.swHz) && opts.swHz > 0 ? Number(opts.swHz) : 10000;
  const dt = 1 / swHz;
  const aq = Math.max(dt, (n - 1) * dt);

  if (key === 'none' || key === 'rect' || key === 'boxcar') {
    win.fill(1);
  } else if (key === 'exponential' || key === 'em') {
    const lbHz = Number.isFinite(opts?.lbHz) ? Number(opts.lbHz) : 0.3;
    const stepArg = -Math.PI * lbHz * dt;
    if (Math.abs(stepArg) < 0.5 && stepArg * (n - 1) > -650 && stepArg * (n - 1) < 75) {
      const mul = Math.exp(stepArg);
      for (let base = 0; base < n; base += 256) {
        const end = base + 256 < n ? base + 256 : n;
        let w = Math.exp(stepArg * base);
        for (let i = base; i < end; i++) {
          win[i] = w;
          w *= mul;
        }
      }
    } else {
      for (let i = 0; i < n; i++) {
        const arg = stepArg * i;
        win[i] = Math.exp(arg < -700 ? -700 : arg > 80 ? 80 : arg);
      }
    }
  } else if (key === 'gaussian' || key === 'gm') {
    const lbHz = Number.isFinite(opts?.lbHz) ? Number(opts.lbHz) : -1.0;
    const gb = Number.isFinite(opts?.gb) && opts.gb > 0 ? Number(opts.gb) : 0.15;
    let c1 = 0;
    let c2;
    if (lbHz < 0) {
      // Classic Bruker TopSpin Lorentz-to-Gauss (GM): w(t) = exp(-pi*lb*t - b*t^2), peaking at t = gb*aq
      const a = -Math.PI * lbHz;
      c1 = a * dt;
      c2 = (a / (2 * Math.max(dt, gb * aq))) * dt * dt;
    } else if (lbHz > 0) {
      const alpha = (Math.PI * lbHz * dt) / (2 * Math.sqrt(LN2));
      c2 = alpha * alpha;
    } else {
      const invSigma = dt / Math.max(dt, gb * aq);
      c2 = 0.5 * invSigma * invSigma;
    }
    const q = Math.exp(-2 * c2);
    for (let base = 0; base < n; base += 128) {
      const end = base + 128 < n ? base + 128 : n;
      const arg0 = c1 * base - c2 * base * base;
      const arg1 = c1 * (end - 1) - c2 * (end - 1) * (end - 1);
      if (arg0 > -650 && arg0 < 75 && arg1 > -650 && arg1 < 75 && c2 < 0.1) {
        let w = Math.exp(arg0);
        let r = Math.exp(c1 - c2 * (2 * base + 1));
        for (let i = base; i < end; i++) {
          win[i] = w;
          w *= r;
          r *= q;
        }
      } else {
        for (let i = base; i < end; i++) {
          const arg = c1 * i - c2 * i * i;
          win[i] = Math.exp(arg < -700 ? -700 : arg > 80 ? 80 : arg);
        }
      }
    }
  } else if (key === 'sinebell' || key === 'sine' || key === 'sine-bell' || key === 'shiftedsine2' || key === 'qsine' || key === 'sine2' || key === 'shifted-sine2') {
    const sq = key === 'shiftedsine2' || key === 'qsine' || key === 'sine2' || key === 'shifted-sine2';
    const ssb = Number.isFinite(opts?.ssb) ? Number(opts.ssb) : 2;
    const phi0 = ssb > 1 ? Math.PI / ssb : 0;
    const step = (Math.PI - phi0) / Math.max(1, n - 1);
    const cosD = Math.cos(step);
    const sinD = Math.sin(step);
    for (let base = 0; base < n; base += 256) {
      const end = base + 256 < n ? base + 256 : n;
      const a0 = phi0 + step * base;
      let s = Math.sin(a0);
      let c = Math.cos(a0);
      for (let i = base; i < end; i++) {
        win[i] = sq ? s * s : s;
        const ns = s * cosD + c * sinD;
        c = c * cosD - s * sinD;
        s = ns;
      }
    }
  } else if (key === 'trapezoid' || key === 'trap') {
    const riseFrac = Number.isFinite(opts?.riseFrac ?? opts?.tm1)
      ? Math.max(0, Math.min(1, Number(opts.riseFrac ?? opts.tm1)))
      : 0;
    const fallFrac = Number.isFinite(opts?.fallFrac ?? opts?.tm2)
      ? Math.max(riseFrac, Math.min(1, Number(opts.fallFrac ?? opts.tm2)))
      : 0.75;
    const invDenom = 1 / Math.max(1, n - 1);
    const invRise = riseFrac > 0 ? 1 / riseFrac : 0;
    const invFall = fallFrac < 1 ? 1 / (1 - fallFrac) : 0;
    for (let i = 0; i < n; i++) {
      const u = i * invDenom;
      if (riseFrac > 0 && u < riseFrac) win[i] = u * invRise;
      else if (fallFrac < 1 && u > fallFrac) {
        const v = (1 - u) * invFall;
        win[i] = v > 0 ? v : 0;
      } else win[i] = 1;
    }
  } else {
    throw new RangeError(`Unsupported apodization type "${rawType}". Use exponential, gaussian, sineBell, shiftedSine2, trapezoid, or none.`);
  }

  const outRe = inPlace ? re : new Float64Array(n);
  const outIm = inPlace ? im : new Float64Array(n);
  for (let i = 0; i < n; i++) {
    const w = win[i];
    outRe[i] = re[i] * w;
    outIm[i] = im[i] * w;
  }
  return { re: outRe, im: outIm, window: win, type: rawType };
}

export function apodizeFID(re, im = null, opts = {}) {
  const pair = normalizeComplexPair(re, im);
  return apodizeFIDClean(pair.re, pair.im, opts, true);
}

export function zeroFillFID(re, im = null, factorOrLength = 2) {
  const pair = normalizeComplexPair(re, im);
  const n = pair.n;
  if (n === 0) {
    return { re: new Float64Array(0), im: new Float64Array(0), originalLength: 0, length: 0, factor: 1 };
  }
  let target;
  if (factorOrLength && typeof factorOrLength === 'object') {
    if (Number.isFinite(factorOrLength.length) && factorOrLength.length > 0) {
      target = nextPow2(Math.max(n, Math.ceil(factorOrLength.length)));
    } else {
      const f = Number.isFinite(factorOrLength.factor) && factorOrLength.factor >= 1 ? factorOrLength.factor : 1;
      target = nextPow2(Math.ceil(n * f));
    }
  } else {
    const v = Number(factorOrLength);
    if (!Number.isFinite(v) || v <= 1) {
      target = nextPow2(n);
    } else if (v <= 16 && v <= n) {
      target = nextPow2(Math.ceil(n * v));
    } else {
      target = nextPow2(Math.max(n, Math.ceil(v)));
    }
  }

  if (target === n) {
    return { re: pair.re, im: pair.im, originalLength: n, length: target, factor: 1 };
  }
  const outRe = new Float64Array(target);
  const outIm = new Float64Array(target);
  outRe.set(pair.re);
  outIm.set(pair.im);
  return { re: outRe, im: outIm, originalLength: n, length: target, factor: target / n };
}

// Exact zero-order and first-order phase rotation:
// phi(k) = ph0Deg + ph1Deg * (k / N - pivotFrac)
function phaseCorrectClean(re, im, ph0Deg, ph1Deg, pivotFrac, inPlace) {
  const n = re.length;
  const outRe = inPlace ? re : new Float64Array(n);
  const outIm = inPlace ? im : new Float64Array(n);
  const p0 = Number.isFinite(ph0Deg) ? Number(ph0Deg) : 0;
  const p1 = Number.isFinite(ph1Deg) ? Number(ph1Deg) : 0;
  const piv = Number.isFinite(pivotFrac) ? Number(pivotFrac) : 0.5;
  if (n === 0) {
    return { re: outRe, im: outIm, real: outRe, imag: outIm, ph0Deg: p0, ph1Deg: p1, pivotFrac: piv };
  }
  if (p0 === 0 && p1 === 0) {
    if (!inPlace) {
      outRe.set(re);
      outIm.set(im);
    }
    return { re: outRe, im: outIm, real: outRe, imag: outIm, ph0Deg: p0, ph1Deg: p1, pivotFrac: piv };
  }
  if (p1 === 0) {
    const rad = p0 * DEG2RAD;
    const c = Math.cos(rad);
    const s = Math.sin(rad);
    for (let k = 0; k < n; k++) {
      const xr = re[k];
      const xi = im[k];
      outRe[k] = xr * c - xi * s;
      outIm[k] = xr * s + xi * c;
    }
    return { re: outRe, im: outIm, real: outRe, imag: outIm, ph0Deg: p0, ph1Deg: p1, pivotFrac: piv };
  }

  const alpha = (p0 - p1 * piv) * DEG2RAD;
  const beta = (p1 / n) * DEG2RAD;
  const cosB = Math.cos(beta);
  const sinB = Math.sin(beta);

  for (let base = 0; base < n; base += 256) {
    const end = base + 256 < n ? base + 256 : n;
    const ang0 = alpha + base * beta;
    let c = Math.cos(ang0);
    let s = Math.sin(ang0);
    for (let k = base; k < end; k++) {
      const xr = re[k];
      const xi = im[k];
      outRe[k] = xr * c - xi * s;
      outIm[k] = xr * s + xi * c;
      const nc = c * cosB - s * sinB;
      s = s * cosB + c * sinB;
      c = nc;
    }
  }
  return { re: outRe, im: outIm, real: outRe, imag: outIm, ph0Deg: p0, ph1Deg: p1, pivotFrac: piv };
}

export function phaseCorrect(re, im, ph0Deg = 0, ph1Deg = 0, pivotFrac = 0.5) {
  const pair = normalizeComplexPair(re, im);
  return phaseCorrectClean(pair.re, pair.im, ph0Deg, ph1Deg, pivotFrac, true);
}

// Module-level ACME objective helpers (avoids per-call closure allocation & enables V8 TurboFan monomorphism).
function finishAcmeScore(sumDeriv, sumDLogD, negPower, realPower, negL1, absL1, ph1Deg, penaltyWeight, ph1Min, ph1Max) {
  const entropy = sumDeriv > 1e-30 ? Math.log(sumDeriv) - sumDLogD / sumDeriv : 0;
  const negFracL2 = negPower / (realPower + 1e-30);
  const negFracL1 = negL1 / (absL1 + 1e-30);
  const ph1Ratio = ph1Deg / 180;
  let boundPenalty = 0;
  if (ph1Deg < ph1Min) {
    const diff = ph1Min - ph1Deg;
    boundPenalty = 0.01 * diff * diff;
  } else if (ph1Deg > ph1Max) {
    const diff = ph1Deg - ph1Max;
    boundPenalty = 0.01 * diff * diff;
  }
  return entropy + penaltyWeight * (negFracL2 + 0.35 * negFracL1) + 1e-6 * ph1Ratio * ph1Ratio + boundPenalty;
}

function evalAcmeFull(pRe, pIm, n, invN, pStar, negGate, penaltyWeight, ph1Min, ph1Max, ph0StarDeg, ph1Deg) {
  const alpha = (ph0StarDeg - ph1Deg * pStar) * DEG2RAD;
  const beta = ph1Deg * invN * DEG2RAD;
  const cosB = Math.cos(beta);
  const sinB = Math.sin(beta);

  let c = Math.cos(alpha);
  let s = Math.sin(alpha);
  let prevR = pRe[0] * c - pIm[0] * s;
  let realPower = prevR * prevR;
  let absL1 = prevR >= 0 ? prevR : -prevR;
  let negPower = 0;
  let negL1 = 0;
  if (prevR < negGate) {
    const rn = prevR - negGate;
    negPower = rn * rn;
    negL1 = -rn;
  }
  let sumDeriv = 0;
  let sumDLogD = 0;

  for (let base = 1; base < n; base += 256) {
    const end = base + 256 < n ? base + 256 : n;
    const ang0 = alpha + base * beta;
    c = Math.cos(ang0);
    s = Math.sin(ang0);
    for (let k = base; k < end; k++) {
      const R = pRe[k] * c - pIm[k] * s;
      realPower += R * R;
      absL1 += R >= 0 ? R : -R;
      if (R < negGate) {
        const rn = R - negGate;
        negPower += rn * rn;
        negL1 -= rn;
      }
      const d = R >= prevR ? R - prevR : prevR - R;
      if (d > 1e-30) {
        sumDeriv += d;
        sumDLogD += d * Math.log(d);
      }
      prevR = R;
      const nc = c * cosB - s * sinB;
      s = s * cosB + c * sinB;
      c = nc;
    }
  }
  return finishAcmeScore(sumDeriv, sumDLogD, negPower, realPower, negL1, absL1, ph1Deg, penaltyWeight, ph1Min, ph1Max);
}

function evalAcmeCoarse(cRe, cIm, cOrigStarts, cPackStarts, cPackEnds, nSegs, invN, pStar, negGate, penaltyWeight, ph1Min, ph1Max, ph0StarDeg, ph1Deg) {
  const alpha = (ph0StarDeg - ph1Deg * pStar) * DEG2RAD;
  const beta = ph1Deg * invN * DEG2RAD;
  const cosB = Math.cos(beta);
  const sinB = Math.sin(beta);

  let sumDeriv = 0;
  let sumDLogD = 0;
  let negPower = 0;
  let realPower = 0;
  let negL1 = 0;
  let absL1 = 0;

  for (let seg = 0; seg < nSegs; seg++) {
    const pStart = cPackStarts[seg];
    const pEnd = cPackEnds[seg];
    const oStart = cOrigStarts[seg];
    const ang0 = alpha + oStart * beta;
    let c = Math.cos(ang0);
    let s = Math.sin(ang0);
    let prevR = cRe[pStart] * c - cIm[pStart] * s;
    realPower += prevR * prevR;
    absL1 += prevR >= 0 ? prevR : -prevR;
    if (prevR < negGate) {
      const rn = prevR - negGate;
      negPower += rn * rn;
      negL1 -= rn;
    }
    for (let base = pStart + 1; base < pEnd; base += 256) {
      const end = base + 256 < pEnd ? base + 256 : pEnd;
      const aB = alpha + (oStart + (base - pStart)) * beta;
      c = Math.cos(aB);
      s = Math.sin(aB);
      for (let k = base; k < end; k++) {
        const R = cRe[k] * c - cIm[k] * s;
        realPower += R * R;
        absL1 += R >= 0 ? R : -R;
        if (R < negGate) {
          const rn = R - negGate;
          negPower += rn * rn;
          negL1 -= rn;
        }
        const d = R >= prevR ? R - prevR : prevR - R;
        if (d > 1e-30) {
          sumDeriv += d;
          sumDLogD += d * Math.log(d);
        }
        prevR = R;
        const nc = c * cosB - s * sinB;
        s = s * cosB + c * sinB;
        c = nc;
      }
    }
  }
  return finishAcmeScore(sumDeriv, sumDLogD, negPower, realPower, negL1, absL1, ph1Deg, penaltyWeight, ph1Min, ph1Max);
}

// 2D Nelder-Mead simplex optimizer (module-level to avoid per-call closure recompilation)
function nelderMead2D(startP0, startP1, step0, step1, maxIter, tol, objFn) {
  let x0 = startP0, y0 = startP1, f0 = objFn(x0, y0);
  let x1 = startP0 + step0, y1 = startP1, f1 = objFn(x1, y1);
  let x2 = startP0, y2 = startP1 + step1, f2 = objFn(x2, y2);
  const tol2 = tol * tol;

  for (let iter = 0; iter < maxIter; iter++) {
    if (f0 > f1) {
      let t = x0; x0 = x1; x1 = t;
      t = y0; y0 = y1; y1 = t;
      t = f0; f0 = f1; f1 = t;
    }
    if (f1 > f2) {
      let t = x1; x1 = x2; x2 = t;
      t = y1; y1 = y2; y2 = t;
      t = f1; f1 = f2; f2 = t;
    }
    if (f0 > f1) {
      let t = x0; x0 = x1; x1 = t;
      t = y0; y0 = y1; y1 = t;
      t = f0; f0 = f1; f1 = t;
    }

    const d1x = x1 - x0, d1y = y1 - y0;
    const d2x = x2 - x0, d2y = y2 - y0;
    if (Math.max(d1x * d1x + d1y * d1y, d2x * d2x + d2y * d2y) < tol2) break;

    const cx = 0.5 * (x0 + x1);
    const cy = 0.5 * (y0 + y1);
    const rx = cx + (cx - x2);
    const ry = cy + (cy - y2);
    const rf = objFn(rx, ry);

    if (rf < f0) {
      const ex = cx + 2 * (rx - cx);
      const ey = cy + 2 * (ry - cy);
      const ef = objFn(ex, ey);
      if (ef < rf) { x2 = ex; y2 = ey; f2 = ef; }
      else { x2 = rx; y2 = ry; f2 = rf; }
    } else if (rf < f1) {
      x2 = rx; y2 = ry; f2 = rf;
    } else {
      const isOutside = rf < f2;
      const kx = isOutside ? cx + 0.5 * (rx - cx) : cx + 0.5 * (x2 - cx);
      const ky = isOutside ? cy + 0.5 * (ry - cy) : cy + 0.5 * (y2 - cy);
      const kf = objFn(kx, ky);
      if (kf < (isOutside ? rf : f2)) {
        x2 = kx; y2 = ky; f2 = kf;
      } else {
        x1 = x0 + 0.5 * (x1 - x0); y1 = y0 + 0.5 * (y1 - y0); f1 = objFn(x1, y1);
        x2 = x0 + 0.5 * (x2 - x0); y2 = y0 + 0.5 * (y2 - y0); f2 = objFn(x2, y2);
      }
    }
  }
  if (f1 < f0) { x0 = x1; y0 = y1; f0 = f1; }
  if (f2 < f0) { x0 = x2; y0 = y2; f0 = f2; }
  return { x: x0, y: y0, f: f0 };
}

// Chen et al. (2002) ACME: entropy minimization of normalized first derivative + negative-area penalty.
// Stage 1: ultra-fast log-free Rényi-2 entropy + negative-area factored (ph1 -> ph0/ph0-180°) global scan on active segments;
// Stage 2a: multi-start exact Shannon ACME Nelder-Mead on active segments;
// Stage 2b+3: exact full-spectrum Shannon ACME Nelder-Mead + coordinate polish around centroid pivot pStar.
export function autoPhaseACME(re, im, opts = {}) {
  const pair = normalizeComplexPair(re, im);
  const n = pair.n;
  const pivotFrac = Number.isFinite(opts?.pivotFrac) ? Number(opts.pivotFrac) : 0.5;
  if (n === 0) {
    return {
      ph0Deg: 0,
      ph1Deg: 0,
      real: new Float64Array(0),
      imag: new Float64Array(0),
      re: new Float64Array(0),
      im: new Float64Array(0),
      pivotFrac,
      score: 0,
    };
  }
  if (n === 1) {
    const ph0Deg = wrapAngleDeg180(-Math.atan2(pair.im[0], pair.re[0]) * RAD2DEG);
    const phased = phaseCorrectClean(pair.re, pair.im, ph0Deg, 0, pivotFrac, true);
    return { ph0Deg, ph1Deg: 0, real: phased.re, imag: phased.im, re: phased.re, im: phased.im, pivotFrac, score: 0 };
  }

  const pRe = pair.re;
  const pIm = pair.im;
  const penaltyWeight = Number.isFinite(opts?.penaltyWeight) ? Math.max(0, Number(opts.penaltyWeight)) : 12.0;
  const ph1Limit = Number.isFinite(opts?.maxPh1Deg) ? Math.abs(Number(opts.maxPh1Deg)) : 180;
  const ph1Min = Number.isFinite(opts?.ph1MinDeg) ? Number(opts.ph1MinDeg) : -ph1Limit;
  const ph1Max = Number.isFinite(opts?.ph1MaxDeg) ? Number(opts.ph1MaxDeg) : ph1Limit;

  // Single pass: magnitude^2, total power, centroid pivot pStar, and 1st-difference magnitude MAD.
  const mag2 = new Float64Array(n);
  const dMag = new Float64Array(n - 1);
  const invN = 1 / n;
  const m2_0 = pRe[0] * pRe[0] + pIm[0] * pIm[0];
  mag2[0] = m2_0;
  let totalPower = m2_0;
  let maxMag2 = m2_0;
  let weightedPos = 0;
  let prevMag = Math.sqrt(m2_0);

  for (let i = 1; i < n; i++) {
    const r = pRe[i];
    const imv = pIm[i];
    const m2 = r * r + imv * imv;
    mag2[i] = m2;
    totalPower += m2;
    if (m2 > maxMag2) maxMag2 = m2;
    weightedPos += i * m2;
    const curMag = Math.sqrt(m2);
    const diff = curMag - prevMag;
    dMag[i - 1] = diff >= 0 ? diff : -diff;
    prevMag = curMag;
  }

  if (totalPower <= 1e-30) {
    return {
      ph0Deg: 0,
      ph1Deg: 0,
      real: pRe.slice(),
      imag: pIm.slice(),
      re: pRe.slice(),
      im: pIm.slice(),
      pivotFrac,
      score: 0,
    };
  }

  const pStar = (weightedPos * invN) / totalPower;
  const noiseSigma = medianInPlace(dMag, n - 1) / (0.6745 * Math.SQRT2);
  const negGate = -2.0 * noiseSigma;
  const posGate = -negGate;

  // Build merged contiguous active peak segments for Stage 1 & Stage 2a coarse search.
  const segStartArr = [];
  const segEndArr = [];
  let coarsePts = 0;
  if (n > 256) {
    const medMag2 = medianOf(mag2);
    const thresh = Math.max(medMag2 * 16, maxMag2 * 4e-4);
    const pad = Math.max(8, Math.min(18, n >> 7));
    let curLo = -1;
    let curHi = -1;
    for (let i = 0; i < n; i++) {
      if (mag2[i] >= thresh) {
        const lo = i - pad > 0 ? i - pad : 0;
        const hi = i + pad + 1 < n ? i + pad + 1 : n;
        if (curLo < 0) {
          curLo = lo;
          curHi = hi;
        } else if (lo <= curHi) {
          if (hi > curHi) curHi = hi;
        } else {
          if (curHi - curLo >= 3) {
            segStartArr.push(curLo);
            segEndArr.push(curHi);
            coarsePts += curHi - curLo;
          }
          curLo = lo;
          curHi = hi;
        }
      }
    }
    if (curLo >= 0 && curHi - curLo >= 3) {
      segStartArr.push(curLo);
      segEndArr.push(curHi);
      coarsePts += curHi - curLo;
    }
  }

  const useCoarse = segStartArr.length > 0 && coarsePts < 0.7 * n;
  const nCoarseSegs = useCoarse ? segStartArr.length : 1;
  const cOrigStarts = useCoarse ? Int32Array.from(segStartArr) : Int32Array.of(0);
  const cOrigEnds = useCoarse ? Int32Array.from(segEndArr) : Int32Array.of(n);
  const totalCoarse = useCoarse ? coarsePts : n;

  const cRe = useCoarse ? new Float64Array(totalCoarse) : pRe;
  const cIm = useCoarse ? new Float64Array(totalCoarse) : pIm;
  const cPackStarts = new Int32Array(nCoarseSegs);
  const cPackEnds = new Int32Array(nCoarseSegs);
  if (useCoarse) {
    let dst = 0;
    for (let s = 0; s < nCoarseSegs; s++) {
      const a = cOrigStarts[s];
      const b = cOrigEnds[s];
      cPackStarts[s] = dst;
      cRe.set(pRe.subarray(a, b), dst);
      cIm.set(pIm.subarray(a, b), dst);
      dst += b - a;
      cPackEnds[s] = dst;
    }
  } else {
    cPackStarts[0] = 0;
    cPackEnds[0] = n;
  }

  const evalFull = (p0, p1) =>
    evalAcmeFull(pRe, pIm, n, invN, pStar, negGate, penaltyWeight, ph1Min, ph1Max, p0, p1);
  const evalCoarse = useCoarse
    ? (p0, p1) =>
        evalAcmeCoarse(cRe, cIm, cOrigStarts, cPackStarts, cPackEnds, nCoarseSegs, invN, pStar, negGate, penaltyWeight, ph1Min, ph1Max, p0, p1)
    : evalFull;

  // Stage 1: Factored (ph1 -> ph0) global coarse search using ZERO-log Rényi-2 entropy
  // H_2 = 2*ln(sum d) - ln(sum d^2) + exact ph0 / (ph0 - 180°) duality!
  const nHalfPh0 = 9; // 0°, 20°, ..., 160° paired with -180°, -160°, ..., -20° -> all 18 angles
  const ph0GridStep = 20;
  const cos0Tab = new Float64Array(nHalfPh0);
  const sin0Tab = new Float64Array(nHalfPh0);
  for (let m = 0; m < nHalfPh0; m++) {
    const rad = m * ph0GridStep * DEG2RAD;
    cos0Tab[m] = Math.cos(rad);
    sin0Tab[m] = Math.sin(rad);
  }

  const ph1Span = Math.max(30, ph1Max - ph1Min);
  const ph1Steps = Math.max(10, Math.min(18, Math.round(ph1Span / 24)));
  const ph1Step = ph1Span / ph1Steps;

  const rotRe = new Float64Array(totalCoarse);
  const rotIm = new Float64Array(totalCoarse);
  const candidates = [];

  for (let j = 0; j <= ph1Steps; j++) {
    const p1 = ph1Min + j * ph1Step;
    const alpha1 = -p1 * pStar * DEG2RAD;
    const beta1 = p1 * invN * DEG2RAD;
    const cosB = Math.cos(beta1);
    const sinB = Math.sin(beta1);

    for (let seg = 0; seg < nCoarseSegs; seg++) {
      const pStart = cPackStarts[seg];
      const pEnd = cPackEnds[seg];
      const oStart = cOrigStarts[seg];
      for (let base = pStart; base < pEnd; base += 256) {
        const end = base + 256 < pEnd ? base + 256 : pEnd;
        const ang0 = alpha1 + (oStart + (base - pStart)) * beta1;
        let c = Math.cos(ang0);
        let s = Math.sin(ang0);
        for (let k = base; k < end; k++) {
          const xr = cRe[k];
          const xi = cIm[k];
          rotRe[k] = xr * c - xi * s;
          rotIm[k] = xr * s + xi * c;
          const nc = c * cosB - s * sinB;
          s = s * cosB + c * sinB;
          c = nc;
        }
      }
    }

    const ph1Ratio = p1 / 180;
    const ph1Reg = 1e-6 * ph1Ratio * ph1Ratio;

    for (let m = 0; m < nHalfPh0; m++) {
      const c0 = cos0Tab[m];
      const s0 = sin0Tab[m];
      let sumDeriv = 0;
      let sumDeriv2 = 0;
      let realPower = 0;
      let absL1 = 0;
      let negPowA = 0;
      let negL1A = 0;
      let negPowB = 0;
      let negL1B = 0;

      for (let seg = 0; seg < nCoarseSegs; seg++) {
        const pStart = cPackStarts[seg];
        const pEnd = cPackEnds[seg];
        const R0 = rotRe[pStart] * c0 - rotIm[pStart] * s0;
        realPower += R0 * R0;
        absL1 += R0 >= 0 ? R0 : -R0;
        if (R0 < negGate) {
          const rn = R0 - negGate;
          negPowA += rn * rn;
          negL1A -= rn;
        } else if (R0 > posGate) {
          const rn = R0 - posGate;
          negPowB += rn * rn;
          negL1B += rn;
        }
        let prevR = R0;
        for (let k = pStart + 1; k < pEnd; k++) {
          const R = rotRe[k] * c0 - rotIm[k] * s0;
          realPower += R * R;
          absL1 += R >= 0 ? R : -R;
          if (R < negGate) {
            const rn = R - negGate;
            negPowA += rn * rn;
            negL1A -= rn;
          } else if (R > posGate) {
            const rn = R - posGate;
            negPowB += rn * rn;
            negL1B += rn;
          }
          const d = R >= prevR ? R - prevR : prevR - R;
          sumDeriv += d;
          sumDeriv2 += d * d;
          prevR = R;
        }
      }

      const renyi2 = sumDeriv > 1e-30 && sumDeriv2 > 1e-60 ? 2 * Math.log(sumDeriv) - Math.log(sumDeriv2) : 0;
      const invPow = 1 / (realPower + 1e-30);
      const invL1 = 1 / (absL1 + 1e-30);
      const baseTerm = renyi2 + ph1Reg;
      const p0A = m * ph0GridStep;
      const p0B = p0A - 180;
      candidates.push({ p0: p0A, p1, sc: baseTerm + penaltyWeight * (negPowA * invPow + 0.35 * negL1A * invL1) });
      candidates.push({ p0: p0B, p1, sc: baseTerm + penaltyWeight * (negPowB * invPow + 0.35 * negL1B * invL1) });
    }
  }
  candidates.sort((a, b) => a.sc - b.sc);

  // Pick up to 3 well-separated starting basins for exact Shannon ACME refinement
  const seeds = [];
  for (let i = 0; i < candidates.length; i++) {
    const cand = candidates[i];
    let far = true;
    for (let s = 0; s < seeds.length; s++) {
      const d0 = Math.abs(wrapAngleDeg180(cand.p0 - seeds[s].p0));
      const d1 = Math.abs(cand.p1 - seeds[s].p1);
      if (d0 * d0 + d1 * d1 < 625) {
        far = false;
        break;
      }
    }
    if (far) {
      seeds.push(cand);
      if (seeds.length >= 3) break;
    }
  }
  if (!seeds.length) seeds.push({ p0: 0, p1: 0, sc: evalFull(0, 0) });

  // Stage 2a: Fast multi-start exact Shannon ACME Nelder-Mead on compact active segments
  const coarseSols = [];
  for (let i = 0; i < seeds.length; i++) {
    coarseSols.push(nelderMead2D(seeds[i].p0, seeds[i].p1, 12, 16, 35, 0.35, evalCoarse));
  }
  coarseSols.sort((a, b) => a.f - b.f);

  const distinct = [];
  for (let i = 0; i < coarseSols.length; i++) {
    const sol = coarseSols[i];
    let dup = false;
    for (let j = 0; j < distinct.length; j++) {
      const d0 = Math.abs(wrapAngleDeg180(sol.x - distinct[j].x));
      const d1 = Math.abs(sol.y - distinct[j].y);
      if (d0 * d0 + d1 * d1 < 9) {
        dup = true;
        break;
      }
    }
    if (!dup) {
      distinct.push({ x: sol.x, y: sol.y, f: useCoarse ? evalFull(sol.x, sol.y) : sol.f });
      if (distinct.length >= 2) break;
    }
  }
  distinct.sort((a, b) => a.f - b.f);

  // Stage 2b: Fine Nelder-Mead on exact full spectrum from winning basin
  const win = distinct[0];
  const bestSol = nelderMead2D(
    win.x,
    Math.max(ph1Min, Math.min(ph1Max, win.y)),
    useCoarse ? 1.5 : 0.8,
    useCoarse ? 2.5 : 1.2,
    30,
    0.04,
    evalFull
  );

  // Stage 3: Single-pass fine coordinate polish on exact full spectrum
  let cur0 = bestSol.x;
  let cur1 = Math.max(ph1Min, Math.min(ph1Max, bestSol.y));
  let curF = bestSol.f;
  for (const step of [0.1, 0.025]) {
    for (let axis = 0; axis < 2; axis++) {
      const d0 = axis === 0 ? step : 0;
      const d1 = axis === 1 ? step : 0;
      for (let k = 0; k < 2; k++) {
        let moved = false;
        for (let sgn = 1; sgn >= -1; sgn -= 2) {
          const n0 = cur0 + sgn * d0;
          const n1 = Math.max(ph1Min, Math.min(ph1Max, cur1 + sgn * d1));
          const nf = evalFull(n0, n1);
          if (nf < curF - 1e-10) {
            cur0 = n0;
            cur1 = n1;
            curF = nf;
            moved = true;
            break;
          }
        }
        if (!moved) break;
      }
    }
  }

  // Convert from centroid pivot pStar back to caller's requested pivotFrac:
  // ph0Star + ph1 * (k/N - pStar) = (ph0Star + ph1 * (pivotFrac - pStar)) + ph1 * (k/N - pivotFrac)
  const ph1Deg = cur1;
  const ph0Deg = wrapAngleDeg180(cur0 + ph1Deg * (pivotFrac - pStar));
  const phased = phaseCorrectClean(pRe, pIm, ph0Deg, ph1Deg, pivotFrac, true);

  return {
    ph0Deg: +ph0Deg.toFixed(4),
    ph1Deg: +ph1Deg.toFixed(4),
    real: phased.re,
    imag: phased.im,
    re: phased.re,
    im: phased.im,
    pivotFrac,
    score: +curF.toFixed(6),
  };
}

// Fused 2-pass zero-alloc banded pentadiagonal symmetric positive-definite LDL^T solver
// for (W + lambda * D^T D) z = W y:
//   Pass 1 (forward): LDL^T factorization + forward substitution + D scaling (no `d` array)
//   Pass 2 (backward): back substitution + asymmetric weight update + convergence delta check!
// Returns -1 on breakdown, 0 if converged (changed===0 || maxDelta<tolAbs), or 1 to continue.
function stepPentadiagonalALS(w, y, lambda, zCur, zPrev, l1, l2, p, oneMinusP, tolAbs, checkConv) {
  const n = y.length;
  if (n === 3) {
    const d0 = w[0] + lambda;
    if (!(d0 > 1e-18) || !Number.isFinite(d0)) return -1;
    const invD0 = 1 / d0;
    const l1_0 = -2 * lambda * invD0;
    const l2_0 = lambda * invD0;
    const u0 = w[0] * y[0];
    const d1 = w[1] + 4 * lambda - d0 * l1_0 * l1_0;
    if (!(d1 > 1e-18) || !Number.isFinite(d1)) return -1;
    const invD1 = 1 / d1;
    const l1_1 = (-2 * lambda - d0 * l1_0 * l2_0) * invD1;
    const u1 = w[1] * y[1] - l1_0 * u0;
    const d2 = w[2] + lambda - d1 * l1_1 * l1_1 - d0 * l2_0 * l2_0;
    if (!(d2 > 1e-18) || !Number.isFinite(d2)) return -1;
    const z2 = (w[2] * y[2] - l1_1 * u1 - l2_0 * u0) / d2;
    const z1 = u1 * invD1 - l1_1 * z2;
    const z0 = u0 * invD0 - l1_0 * z1 - l2_0 * z2;
    zCur[0] = z0; zCur[1] = z1; zCur[2] = z2;
    let changed = 0;
    let maxDelta = 0;
    for (let i = 0; i < 3; i++) {
      const zi = zCur[i];
      const nw = y[i] > zi ? p : oneMinusP;
      if (nw !== w[i]) { w[i] = nw; changed++; }
      const d = Math.abs(zi - zPrev[i]);
      if (d > maxDelta) maxDelta = d;
    }
    return checkConv && (changed === 0 || maxDelta < tolAbs) ? 0 : 1;
  }

  const lam2 = -2 * lambda;
  const lam4 = -4 * lambda;
  const lam5 = 5 * lambda;
  const lam6 = 6 * lambda;
  if (!Number.isFinite(lam6)) return -1;

  // Pass 1 (forward): i = 0
  const d0 = w[0] + lambda;
  if (!(d0 > 1e-18)) return -1;
  const invD0 = 1 / d0;
  const l1_0 = lam2 * invD0;
  const l2_0 = lambda * invD0;
  l1[0] = l1_0;
  l2[0] = l2_0;
  const u0 = w[0] * y[0];
  zCur[0] = u0 * invD0;

  // i = 1
  const d1 = w[1] + lam5 - d0 * l1_0 * l1_0;
  if (!(d1 > 1e-18)) return -1;
  const invD1 = 1 / d1;
  const l1_1 = (lam4 - d0 * l1_0 * l2_0) * invD1;
  const l2_1 = lambda * invD1;
  l1[1] = l1_1;
  l2[1] = l2_1;
  const u1 = w[1] * y[1] - l1_0 * u0;
  zCur[1] = u1 * invD1;

  // Interior i = 2 .. n - 3
  let dPrev2 = d0, dPrev1 = d1;
  let l1Prev1 = l1_1, l2Prev2 = l2_0, l2Prev1 = l2_1;
  let uPrev2 = u0, uPrev1 = u1;

  const limit = n - 2;
  for (let i = 2; i < limit; i++) {
    const wi = w[i];
    const d1l1 = dPrev1 * l1Prev1;
    const di = wi + lam6 - d1l1 * l1Prev1 - dPrev2 * l2Prev2 * l2Prev2;
    if (!(di > 1e-18)) return -1;
    const invD = 1 / di;
    const l1i = (lam4 - d1l1 * l2Prev1) * invD;
    const l2i = lambda * invD;
    l1[i] = l1i;
    l2[i] = l2i;
    const ui = wi * y[i] - l1Prev1 * uPrev1 - l2Prev2 * uPrev2;
    zCur[i] = ui * invD;

    dPrev2 = dPrev1; dPrev1 = di;
    l1Prev1 = l1i;
    l2Prev2 = l2Prev1; l2Prev1 = l2i;
    uPrev2 = uPrev1; uPrev1 = ui;
  }

  // i = n - 2
  {
    const idx = n - 2;
    const wi = w[idx];
    const d1l1 = dPrev1 * l1Prev1;
    const di = wi + lam5 - d1l1 * l1Prev1 - dPrev2 * l2Prev2 * l2Prev2;
    if (!(di > 1e-18)) return -1;
    const invD = 1 / di;
    const l1i = (lam2 - d1l1 * l2Prev1) * invD;
    l1[idx] = l1i;
    const ui = wi * y[idx] - l1Prev1 * uPrev1 - l2Prev2 * uPrev2;
    zCur[idx] = ui * invD;

    dPrev2 = dPrev1; dPrev1 = di;
    l1Prev1 = l1i;
    l2Prev2 = l2Prev1;
    uPrev2 = uPrev1; uPrev1 = ui;
  }

  // i = n - 1
  let z2;
  {
    const idx = n - 1;
    const wi = w[idx];
    const di = wi + lambda - dPrev1 * l1Prev1 * l1Prev1 - dPrev2 * l2Prev2 * l2Prev2;
    if (!(di > 1e-18)) return -1;
    z2 = (wi * y[idx] - l1Prev1 * uPrev1 - l2Prev2 * uPrev2) / di;
    zCur[idx] = z2;
  }

  // Pass 2 (backward): fused back-substitution + weight update + convergence delta
  let changed = 0;
  let maxDelta = 0;

  let nw = y[n - 1] > z2 ? p : oneMinusP;
  if (nw !== w[n - 1]) { w[n - 1] = nw; changed++; }
  let dd = z2 - zPrev[n - 1];
  maxDelta = dd >= 0 ? dd : -dd;

  let z1 = zCur[n - 2] - l1[n - 2] * z2;
  zCur[n - 2] = z1;
  nw = y[n - 2] > z1 ? p : oneMinusP;
  if (nw !== w[n - 2]) { w[n - 2] = nw; changed++; }
  dd = z1 - zPrev[n - 2];
  if (dd < 0) dd = -dd;
  if (dd > maxDelta) maxDelta = dd;

  for (let i = n - 3; i >= 0; i--) {
    const z0 = zCur[i] - l1[i] * z1 - l2[i] * z2;
    zCur[i] = z0;
    z2 = z1;
    z1 = z0;
    const wNew = y[i] > z0 ? p : oneMinusP;
    if (wNew !== w[i]) {
      w[i] = wNew;
      changed++;
    }
    let ad = z0 - zPrev[i];
    if (ad < 0) ad = -ad;
    if (ad > maxDelta) maxDelta = ad;
  }
  return checkConv && (changed === 0 || maxDelta < tolAbs) ? 0 : 1;
}

// Flat-buffer dense symmetric positive-definite Cholesky LL^T solver (in-place on A, writes x).
// Returns false if matrix is not numerically SPD (caller may fall back to pivoted GE or bump damping).
function solveCholeskyFlat(A, b, x, m) {
  for (let i = 0; i < m; i++) {
    const rowI = i * m;
    for (let j = 0; j <= i; j++) {
      const rowJ = j * m;
      let sum = A[rowI + j];
      for (let k = 0; k < j; k++) {
        sum -= A[rowI + k] * A[rowJ + k];
      }
      if (i === j) {
        if (!(sum > 1e-24)) return false;
        A[rowI + i] = Math.sqrt(sum);
      } else {
        A[rowI + j] = sum / A[rowJ + j];
      }
    }
  }
  // Forward substitution L y = b
  for (let i = 0; i < m; i++) {
    const rowI = i * m;
    let sum = b[i];
    for (let k = 0; k < i; k++) sum -= A[rowI + k] * x[k];
    x[i] = sum / A[rowI + i];
  }
  // Back substitution L^T x = y
  for (let i = m - 1; i >= 0; i--) {
    let sum = x[i];
    for (let k = i + 1; k < m; k++) sum -= A[k * m + i] * x[k];
    x[i] = sum / A[i * m + i];
  }
  return true;
}

// Flat-buffer Gaussian elimination with partial pivoting (in-place on M & rhs, writes x).
function solveLinearFlatInPlace(M, rhs, x, m) {
  for (let col = 0; col < m; col++) {
    let pivot = col;
    let maxVal = Math.abs(M[col * m + col]);
    for (let r = col + 1; r < m; r++) {
      const v = Math.abs(M[r * m + col]);
      if (v > maxVal) {
        maxVal = v;
        pivot = r;
      }
    }
    if (maxVal < 1e-18) return false;
    const colRow = col * m;
    if (pivot !== col) {
      const pivRow = pivot * m;
      for (let c = col; c < m; c++) {
        const tmp = M[colRow + c];
        M[colRow + c] = M[pivRow + c];
        M[pivRow + c] = tmp;
      }
      const tmpB = rhs[col];
      rhs[col] = rhs[pivot];
      rhs[pivot] = tmpB;
    }
    const invDiag = 1 / M[colRow + col];
    for (let r = col + 1; r < m; r++) {
      const rRow = r * m;
      const factor = M[rRow + col] * invDiag;
      if (factor === 0) continue;
      for (let c = col + 1; c < m; c++) M[rRow + c] -= factor * M[colRow + c];
      rhs[r] -= factor * rhs[col];
    }
  }
  for (let i = m - 1; i >= 0; i--) {
    const rowI = i * m;
    let s = rhs[i];
    for (let c = i + 1; c < m; c++) s -= M[rowI + c] * x[c];
    x[i] = s / M[rowI + i];
  }
  return true;
}

// Fast asymmetric IRLS Chebyshev-polynomial baseline fallback for huge arrays (or explicit method:'poly').
function baselineAsymmetricPoly(y, p, maxIter, polyOrder) {
  const n = y.length;
  const deg = Math.max(0, Math.min(12, Math.floor(polyOrder), n - 1));
  const m = deg + 1;
  const w = new Float64Array(n);
  w.fill(1);
  const baseline = new Float64Array(n);
  const T = new Float64Array(m);
  const ATA = new Float64Array(m * m);
  const ATAcopy = new Float64Array(m * m);
  const ATy = new Float64Array(m);
  const ATyCopy = new Float64Array(m);
  const coef = new Float64Array(m);
  const oneMinusP = 1 - p;

  const invDenom = n > 1 ? 2 / (n - 1) : 0;

  for (let iter = 0; iter < maxIter; iter++) {
    ATA.fill(0);
    ATy.fill(0);

    for (let i = 0; i < n; i++) {
      const u = i * invDenom - 1;
      T[0] = 1;
      if (m > 1) T[1] = u;
      const twoU = 2 * u;
      for (let k = 2; k < m; k++) T[k] = twoU * T[k - 1] - T[k - 2];

      const wi = w[i];
      const wy = wi * y[i];
      for (let r = 0; r < m; r++) {
        const tr = T[r];
        const wTr = wi * tr;
        ATy[r] += tr * wy;
        const rowR = r * m;
        for (let c = r; c < m; c++) ATA[rowR + c] += wTr * T[c];
      }
    }
    for (let r = 0; r < m; r++) {
      ATA[r * m + r] += 1e-12;
      for (let c = 0; c < r; c++) ATA[r * m + c] = ATA[c * m + r];
    }

    ATAcopy.set(ATA);
    if (!solveCholeskyFlat(ATA, ATy, coef, m)) {
      ATyCopy.set(ATy);
      if (!solveLinearFlatInPlace(ATAcopy, ATyCopy, coef, m)) break;
    }

    let maxDiff = 0;
    for (let i = 0; i < n; i++) {
      const u = i * invDenom - 1;
      const twoU = 2 * u;
      let t0 = 1;
      let t1 = u;
      let val = coef[0];
      if (m > 1) val += coef[1] * t1;
      for (let k = 2; k < m; k++) {
        const tk = twoU * t1 - t0;
        val += coef[k] * tk;
        t0 = t1;
        t1 = tk;
      }
      const diff = Math.abs(val - baseline[i]);
      if (diff > maxDiff) maxDiff = diff;
      baseline[i] = val;
      w[i] = y[i] > val ? p : oneMinusP;
    }
    if (iter > 0 && maxDiff < 1e-6) break;
  }
  return baseline;
}

// Eilers & Boelens (2005) Asymmetric Least Squares (ALS) baseline correction.
// O(N) zero-alloc fused 2-pass pentadiagonal Whittaker smoother + Chebyshev polynomial fallback.
export function baselineALS(y, opts = {}) {
  const src = toFiniteFloat64(y);
  const n = src.length;
  if (n === 0) {
    return { corrected: new Float64Array(0), baseline: new Float64Array(0), method: 'als', iterations: 0 };
  }
  if (n <= 2) {
    const base = src.slice();
    return { corrected: new Float64Array(n), baseline: base, method: 'trivial', iterations: 0 };
  }

  const lambda = Number.isFinite(opts?.lambda) && opts.lambda > 0 ? Number(opts.lambda) : 1e5;
  const p = Number.isFinite(opts?.p) && opts.p > 0 && opts.p < 1 ? Number(opts.p) : 0.005;
  const oneMinusP = 1 - p;
  const maxIter = Number.isFinite(opts?.maxIter) && opts.maxIter >= 1 ? Math.floor(opts.maxIter) : 15;
  const tol = Number.isFinite(opts?.tol) && opts.tol > 0 ? Number(opts.tol) : 1e-4;
  const maxAlsLength = Number.isFinite(opts?.maxAlsLength) && opts.maxAlsLength >= 4 ? Math.floor(opts.maxAlsLength) : 65536;
  const polyOrder = Number.isFinite(opts?.polyOrder) ? Number(opts.polyOrder) : 5;
  const forcePoly = opts?.method === 'poly' || opts?.method === 'polynomial';

  let baseline;
  let methodUsed = 'als';
  let iterations = 0;

  if (forcePoly || n > maxAlsLength) {
    methodUsed = 'polynomial-irls';
    baseline = baselineAsymmetricPoly(src, p, maxIter, polyOrder);
    iterations = maxIter;
  } else {
    const w = new Float64Array(n);
    w.fill(1);
    let zCur = new Float64Array(n);
    let zPrev = new Float64Array(n);
    const l1 = new Float64Array(n);
    const l2 = new Float64Array(n);

    let yMin = src[0];
    let yMax = src[0];
    for (let i = 1; i < n; i++) {
      const v = src[i];
      if (v < yMin) yMin = v;
      if (v > yMax) yMax = v;
    }
    const tolAbs = Math.max(1e-12, yMax - yMin) * tol;

    let ok = true;
    for (let iter = 0; iter < maxIter; iter++) {
      const status = stepPentadiagonalALS(w, src, lambda, zCur, zPrev, l1, l2, p, oneMinusP, tolAbs, iter > 0);
      if (status < 0) {
        ok = false;
        break;
      }
      iterations = iter + 1;
      if (status === 0) break;
      if (iter + 1 < maxIter) {
        const tmp = zPrev;
        zPrev = zCur;
        zCur = tmp;
      }
    }

    if (!ok) {
      methodUsed = 'polynomial-irls-fallback';
      baseline = baselineAsymmetricPoly(src, p, maxIter, polyOrder);
    } else {
      baseline = zCur;
    }
  }

  // Reuse freshly copied `src` buffer in-place for `corrected` (zero extra N-element allocation!)
  for (let i = 0; i < n; i++) {
    src[i] -= baseline[i];
  }
  return { corrected: src, baseline, method: methodUsed, iterations };
}

// Expand walkthrough-style peaks/multiplets (matching lib/plots.js) into individual Lorentzian lines.
const MULT_SPLIT = { d: 1, t: 2, q: 3, p: 4, quint: 4, sext: 5, sept: 6 };
function binomCoef(n, k) {
  let r = 1;
  for (let i = 1; i <= k; i++) r = (r * (n - k + i)) / i;
  return r;
}

function expandPeaksToLines(peaks, bfMHz, defaultLwHz, nucleus) {
  const out = [];
  for (const raw of peaks || []) {
    if (!raw || typeof raw !== 'object') continue;
    const phase = raw.phase === -1 ? -1 : 1;
    const area = Number.isFinite(raw.area)
      ? Number(raw.area)
      : Number.isFinite(raw.nH)
        ? Number(raw.nH)
        : Number.isFinite(raw.intensity)
          ? Number(raw.intensity)
          : 1;

    if (Array.isArray(raw.span) && raw.span.length >= 2) {
      const hi = Math.max(Number(raw.span[0]), Number(raw.span[1]));
      const lo = Math.min(Number(raw.span[0]), Number(raw.span[1]));
      if (!Number.isFinite(hi) || !Number.isFinite(lo)) continue;
      const k = 12;
      const step = (hi - lo) / k;
      const lwHz = Number.isFinite(raw.lwHz ?? raw.fwhmHz ?? raw.lw)
        ? Number(raw.lwHz ?? raw.fwhmHz ?? raw.lw)
        : Math.max(defaultLwHz * 2, step * bfMHz * 1.4);
      for (let j = 0; j < k; j++) {
        out.push({
          id: raw.id ?? null,
          ppm: lo + step * (j + 0.5),
          amplitude: (phase * area) / k,
          lwHz,
        });
      }
      continue;
    }

    const ppm = Number(raw.ppm);
    if (!Number.isFinite(ppm)) continue;
    const multStr = String(raw.mult || 's');
    const toks = multStr.match(/sext|sept|quint|br|[sdtqpm]/g) || ['s'];
    const J = Array.isArray(raw.J)
      ? raw.J.map(Number).filter(Number.isFinite)
      : Number.isFinite(raw.J)
        ? [Number(raw.J)]
        : [];
    const groups = toks.filter(t => MULT_SPLIT[t]);
    const canSplit = groups.length > 0 && groups.length === J.length;

    let ls = [{ offsetHz: 0, weight: 1 }];
    if (canSplit) {
      let ji = 0;
      for (const t of groups) {
        const nSplit = MULT_SPLIT[t];
        const jHz = J[ji++];
        if (ls.length * (nSplit + 1) > 256) {
          ls = [{ offsetHz: 0, weight: 1 }];
          break;
        }
        const next = [];
        for (const l of ls) {
          for (let k = 0; k <= nSplit; k++) {
            next.push({
              offsetHz: l.offsetHz + (k - nSplit / 2) * jHz,
              weight: (l.weight * binomCoef(nSplit, k)) / 2 ** nSplit,
            });
          }
        }
        ls = next;
      }
    }

    const isBroad = toks.includes('br') || (toks.includes('m') && !canSplit);
    const lwHz = Number.isFinite(raw.lwHz ?? raw.fwhmHz ?? raw.lw)
      ? Number(raw.lwHz ?? raw.fwhmHz ?? raw.lw)
      : isBroad
        ? Math.max(defaultLwHz * 3, 4.0)
        : nucleus === '13C'
          ? Math.max(defaultLwHz, 1.5)
          : defaultLwHz;

    for (const l of ls) {
      out.push({
        id: raw.id ?? null,
        ppm: ppm + l.offsetHz / bfMHz,
        amplitude: phase * area * l.weight,
        lwHz: Math.max(0.05, lwHz),
      });
    }
  }
  return out;
}

// Synthesize a clean (or controllably impaired) complex FID from peak/multiplet lists.
// Explicitly stamped `provenance.simulated = true` so synthetic practice FIDs are never confused with raw data.
export function synthesizeFIDFromPeaks(peaks, opts = {}) {
  const nucleus = String(opts?.nucleus || '1H');
  const bfMHz = Number.isFinite(opts?.bfMHz ?? opts?.mhz ?? opts?.sfo1)
    ? Number(opts.bfMHz ?? opts.mhz ?? opts.sfo1)
    : nucleus === '13C'
      ? 100.6
      : 400;
  if (!(bfMHz > 0)) throw new RangeError('bfMHz must be a positive finite number');

  const defaultLwHz = Number.isFinite(opts?.lbHz ?? opts?.lwHz ?? opts?.defaultLwHz)
    ? Math.max(0.05, Number(opts.lbHz ?? opts.lwHz ?? opts.defaultLwHz))
    : 1.2;

  const lines = expandPeaksToLines(peaks, bfMHz, defaultLwHz, nucleus);

  // Determine spectral window (swPpm, swHz, o1p)
  let o1p = Number.isFinite(opts?.o1p) ? Number(opts.o1p) : null;
  let swPpm = Number.isFinite(opts?.swPpm) && opts.swPpm > 0 ? Number(opts.swPpm) : null;
  let swHz = Number.isFinite(opts?.swHz) && opts.swHz > 0 ? Number(opts.swHz) : null;

  if (swHz !== null && swPpm === null) swPpm = swHz / bfMHz;
  if (swPpm !== null && swHz === null) swHz = swPpm * bfMHz;

  if (swPpm === null || o1p === null) {
    if (lines.length) {
      let hi = -Infinity;
      let lo = Infinity;
      for (const l of lines) {
        if (l.ppm > hi) hi = l.ppm;
        if (l.ppm < lo) lo = l.ppm;
      }
      const pad = nucleus === '13C' ? 20 : 1.5;
      if (o1p === null) o1p = 0.5 * (hi + lo);
      if (swPpm === null) {
        const minSpan = Math.max(hi - lo + 2 * pad, nucleus === '13C' ? 220 : 12);
        swPpm = Math.max(minSpan, 2 * Math.max(Math.abs(hi - o1p), Math.abs(lo - o1p)) + 2 * pad);
      }
    } else {
      if (o1p === null) o1p = nucleus === '13C' ? 100 : 5;
      if (swPpm === null) swPpm = nucleus === '13C' ? 220 : 12;
    }
    swHz = swPpm * bfMHz;
  }

  const nPoints = nextPow2(Math.max(8, Math.floor(Number(opts?.nPoints ?? opts?.td ?? opts?.length) || 4096)));
  const dt = 1 / swHz;
  const ph0Deg = Number.isFinite(opts?.ph0Deg) ? Number(opts.ph0Deg) : 0;
  const ph1Deg = Number.isFinite(opts?.ph1Deg) ? Number(opts.ph1Deg) : 0;
  const pivotFrac = Number.isFinite(opts?.pivotFrac) ? Number(opts.pivotFrac) : 0.5;
  const grpdly = Number.isFinite(opts?.grpdly) ? Number(opts.grpdly) : 0;
  const noiseLevel = Number.isFinite(opts?.noiseLevel) && opts.noiseLevel > 0 ? Number(opts.noiseLevel) : 0;
  const seed = Number.isFinite(opts?.seed) ? Number(opts.seed) : 42;

  let re = new Float64Array(nPoints);
  let im = new Float64Array(nPoints);

  for (let li = 0; li < lines.length; li++) {
    const l = lines[li];
    const amp = l.amplitude;
    const ampAbs = amp >= 0 ? amp : -amp;
    if (ampAbs === 0) continue;
    const freqHz = (l.ppm - o1p) * bfMHz;
    const r2dt = Math.PI * l.lwHz * dt;
    const uFrac = 0.5 - freqHz / swHz;
    const linePhaseRad = (ph0Deg + ph1Deg * (uFrac - pivotFrac)) * DEG2RAD;
    const dTheta = TWO_PI * freqHz * dt;
    const decayStep = Math.exp(-r2dt);
    const dr = Math.cos(dTheta) * decayStep;
    const di = Math.sin(dTheta) * decayStep;
    const cutoff = 1e-17 * ampAbs;

    for (let base = 0; base < nPoints; base += 256) {
      const env = base === 0 ? amp : amp * Math.exp(-r2dt * base);
      if ((env >= 0 ? env : -env) < cutoff) break;
      const ang0 = linePhaseRad + dTheta * base;
      let aRe = env * Math.cos(ang0);
      let aIm = env * Math.sin(ang0);
      const end = base + 256 < nPoints ? base + 256 : nPoints;
      for (let n = base; n < end; n++) {
        re[n] += aRe;
        im[n] += aIm;
        const nr = aRe * dr - aIm * di;
        aIm = aRe * di + aIm * dr;
        aRe = nr;
      }
    }
  }

  // Apply Bruker digital filter group delay if requested (exact inverse of removeGroupDelay)
  if (Math.abs(grpdly) > 1e-12) {
    const delayed = applyCircularShift(re, im, grpdly);
    re = delayed.re;
    im = delayed.im;
  }

  // Optional DC offset injection
  const dcRe = Number.isFinite(opts?.dcRe) ? Number(opts.dcRe) : Number.isFinite(opts?.dcOffset) ? Number(opts.dcOffset) : 0;
  const dcIm = Number.isFinite(opts?.dcIm) ? Number(opts.dcIm) : 0;
  if (dcRe !== 0 || dcIm !== 0) {
    for (let n = 0; n < nPoints; n++) {
      re[n] += dcRe;
      im[n] += dcIm;
    }
  }

  // Optional complex Gaussian white noise (seeded deterministic PRNG)
  if (noiseLevel > 0) {
    const rng = mulberry32(seed);
    for (let n = 0; n < nPoints; n++) {
      const [g1, g2] = gaussianRandomPair(rng);
      re[n] += noiseLevel * g1;
      im[n] += noiseLevel * g2;
    }
  }

  return {
    re,
    im,
    nPoints,
    swHz,
    swPpm,
    bfMHz,
    o1p,
    grpdly,
    nucleus,
    dwellTimeSec: dt,
    aqTimeSec: nPoints * dt,
    lines,
    provenance: {
      simulated: true,
      method: 'FID-synthesis-from-peaks',
      note: 'Synthetic complex FID generated from peak/multiplet parameters; not measured raw spectrometer data.',
    },
  };
}

// End-to-end FID processing pipeline (TopSpin / nmrglue order):
// DC offset -> Bruker group delay -> Apodization -> First-point scaling -> Zero-fill -> FFT -> Phase -> ALS Baseline.
export function processFID(fidData, params = {}) {
  if (!fidData || (!fidData.re && !fidData.real)) {
    throw new TypeError('fidData must contain a `re` (or `real`) array');
  }
  const mergedParams =
    fidData.params && typeof fidData.params === 'object' ? { ...fidData.params, ...params } : params || {};
  const initPair = normalizeComplexPair(fidData.re ?? fidData.real, fidData.im ?? fidData.imag);
  const origN = initPair.n;
  const bfMHz = Number(
    mergedParams?.bfMHz ??
      mergedParams?.sfo1MHz ??
      fidData.bfMHz ??
      fidData.sfo1MHz ??
      fidData.sfo1 ??
      fidData.mhz ??
      400
  );
  if (!Number.isFinite(bfMHz) || bfMHz <= 0) throw new RangeError('bfMHz must be a positive finite number');

  let swHz = Number(mergedParams?.swHz ?? fidData.swHz);
  if (!Number.isFinite(swHz) || swHz <= 0) {
    const swPpmFallback = Number(mergedParams?.swPpm ?? fidData.swPpm ?? 12);
    swHz = (Number.isFinite(swPpmFallback) && swPpmFallback > 0 ? swPpmFallback : 12) * bfMHz;
  }
  const swPpm = swHz / bfMHz;

  let o1p = Number(mergedParams?.o1p ?? fidData.o1p);
  if (!Number.isFinite(o1p)) {
    if (Number.isFinite(fidData.o1)) o1p = Number(fidData.o1) / bfMHz;
    else if (Number.isFinite(fidData.offset)) o1p = Number(fidData.offset) - 0.5 * swPpm;
    else o1p = 5.0;
  }

  if (origN === 0) {
    return {
      ppm: new Float64Array(0),
      real: new Float64Array(0),
      imag: new Float64Array(0),
      baseline: new Float64Array(0),
      paramsApplied: { bfMHz, swHz, swPpm, o1p },
      provenance: {
        simulated: Boolean(fidData?.provenance?.simulated ?? fidData?.simulated ?? false),
        processingSteps: [],
      },
    };
  }

  let curRe = initPair.re;
  let curIm = initPair.im;
  const processingSteps = [];

  // 1. DC Offset Removal (in-place on fresh initPair buffers)
  const doDC = mergedParams?.removeDC !== false;
  const dcTailFraction = Number.isFinite(mergedParams?.dcTailFraction) ? Number(mergedParams.dcTailFraction) : 0.125;
  let dcRemoved = null;
  if (doDC) {
    const dcRes = removeDCOffsetClean(curRe, curIm, dcTailFraction, true);
    curRe = dcRes.re;
    curIm = dcRes.im;
    dcRemoved = { dcRe: dcRes.dcRe, dcIm: dcRes.dcIm, tailFraction: dcTailFraction };
    processingSteps.push(`removeDCOffset(tailFraction=${dcTailFraction})`);
  }

  // 2. Bruker Group Delay Removal
  const grpdlyVal = Number(mergedParams?.grpdly ?? fidData.grpdly ?? 0);
  const doGrpdly = mergedParams?.removeGroupDelay !== false && Number.isFinite(grpdlyVal) && Math.abs(grpdlyVal) > 1e-12;
  if (doGrpdly) {
    const gdRes = removeGroupDelayClean(curRe, curIm, grpdlyVal, Boolean(mergedParams?.zeroGrpdlyTail));
    curRe = gdRes.re;
    curIm = gdRes.im;
    processingSteps.push(`removeGroupDelay(grpdly=${grpdlyVal})`);
  }

  // 3. Apodization (in-place on our own buffers)
  let apodApplied = null;
  const rawApod = mergedParams?.apodization ?? mergedParams?.apod;
  const apodOpts =
    rawApod && typeof rawApod === 'object'
      ? { swHz, ...rawApod }
      : typeof rawApod === 'string'
        ? { type: rawApod, swHz, lbHz: mergedParams?.lbHz, gb: mergedParams?.gb, ssb: mergedParams?.ssb }
        : Number.isFinite(mergedParams?.lbHz) && mergedParams.lbHz !== 0
          ? { type: 'exponential', lbHz: Number(mergedParams.lbHz), swHz }
          : null;
  if (apodOpts && String(apodOpts.type || '').toLowerCase() !== 'none') {
    const apRes = apodizeFIDClean(curRe, curIm, apodOpts, true);
    curRe = apRes.re;
    curIm = apRes.im;
    apodApplied = apodOpts;
    processingSteps.push(`apodizeFID(type=${apodOpts.type}${Number.isFinite(apodOpts.lbHz) ? `, lbHz=${apodOpts.lbHz}` : ''})`);
  }

  // 4. Trapezoidal First-Point Scaling (eliminates discrete FT baseline DC step; in-place on owned buffer)
  const firstPointScale = Number.isFinite(mergedParams?.firstPointScale) ? Number(mergedParams.firstPointScale) : 0.5;
  if (firstPointScale !== 1 && curRe.length > 0) {
    curRe[0] *= firstPointScale;
    curIm[0] *= firstPointScale;
    processingSteps.push(`firstPointScale(${firstPointScale})`);
  }

  // 5. Zero Filling + 6. Forward FFT (in-place on zero-filled power-of-2 buffer)
  const zfArg = mergedParams?.zeroFill ?? mergedParams?.zf ?? 2;
  const nCur = curRe.length;
  let zfTarget;
  if (zfArg && typeof zfArg === 'object') {
    if (Number.isFinite(zfArg.length) && zfArg.length > 0) {
      zfTarget = nextPow2(Math.max(nCur, Math.ceil(zfArg.length)));
    } else {
      const f = Number.isFinite(zfArg.factor) && zfArg.factor >= 1 ? zfArg.factor : 1;
      zfTarget = nextPow2(Math.ceil(nCur * f));
    }
  } else {
    const v = Number(zfArg);
    if (!Number.isFinite(v) || v <= 1) zfTarget = nextPow2(nCur);
    else if (v <= 16 && v <= nCur) zfTarget = nextPow2(Math.ceil(nCur * v));
    else zfTarget = nextPow2(Math.max(nCur, Math.ceil(v)));
  }
  if (zfTarget !== nCur) {
    const padRe = new Float64Array(zfTarget);
    const padIm = new Float64Array(zfTarget);
    padRe.set(curRe);
    padIm.set(curIm);
    curRe = padRe;
    curIm = padIm;
  }
  const zfFactor = zfTarget / nCur;
  processingSteps.push(`zeroFillFID(len=${zfTarget}, factor=${+zfFactor.toFixed(2)})`);

  const N = zfTarget;
  radix2TransformInPlace(curRe, curIm, false);
  const ordered = fftToNmrOrder(curRe, curIm);
  let specRe = ordered.re;
  let specIm = ordered.im;
  const ppm = new Float64Array(N);
  const ppmStart = o1p + 0.5 * swPpm;
  const ppmStep = swPpm / N;
  for (let m = 0; m < N; m++) {
    ppm[m] = ppmStart - m * ppmStep;
  }
  processingSteps.push(`fft(N=${N}, nmrOrder=descending-ppm)`);

  // 7. Phase Correction (Auto ACME or Manual ph0/ph1)
  const pivotFrac = Number.isFinite(mergedParams?.pivotFrac) ? Number(mergedParams.pivotFrac) : 0.5;
  let ph0Applied = Number.isFinite(mergedParams?.ph0Deg) ? Number(mergedParams.ph0Deg) : 0;
  let ph1Applied = Number.isFinite(mergedParams?.ph1Deg) ? Number(mergedParams.ph1Deg) : 0;
  let acmeScore = null;
  if (mergedParams?.autoPhase) {
    const acmeOpts = typeof mergedParams.autoPhase === 'object' ? { pivotFrac, ...mergedParams.autoPhase } : { pivotFrac };
    const acme = autoPhaseACME(specRe, specIm, acmeOpts);
    specRe = acme.real;
    specIm = acme.imag;
    ph0Applied = acme.ph0Deg;
    ph1Applied = acme.ph1Deg;
    acmeScore = acme.score;
    processingSteps.push(`autoPhaseACME(ph0=${ph0Applied.toFixed(2)}deg, ph1=${ph1Applied.toFixed(2)}deg)`);
  } else if (ph0Applied !== 0 || ph1Applied !== 0) {
    const ph = phaseCorrectClean(specRe, specIm, ph0Applied, ph1Applied, pivotFrac, true);
    specRe = ph.re;
    specIm = ph.im;
    processingSteps.push(`phaseCorrect(ph0=${ph0Applied}deg, ph1=${ph1Applied}deg, pivot=${pivotFrac})`);
  }

  // 8. ALS Baseline Correction
  let baseline = new Float64Array(N);
  let finalReal = specRe;
  let baselineApplied = null;
  const hasAlsShorthand = Number.isFinite(mergedParams?.alsLambda) || Number.isFinite(mergedParams?.alsP);
  const doBaseline = mergedParams?.baseline !== false && (Boolean(mergedParams?.baseline) || hasAlsShorthand);
  if (doBaseline) {
    const bOpts = {
      ...(Number.isFinite(mergedParams?.alsLambda) ? { lambda: Number(mergedParams.alsLambda) } : {}),
      ...(Number.isFinite(mergedParams?.alsP) ? { p: Number(mergedParams.alsP) } : {}),
      ...(typeof mergedParams?.baseline === 'object' && mergedParams.baseline ? mergedParams.baseline : {}),
    };
    const als = baselineALS(specRe, bOpts);
    baseline = als.baseline;
    finalReal = als.corrected;
    baselineApplied = { method: als.method, iterations: als.iterations, ...bOpts };
    processingSteps.push(`baselineALS(method=${als.method}, iter=${als.iterations})`);
  }

  return {
    ppm,
    real: finalReal,
    imag: specIm,
    baseline,
    paramsApplied: {
      bfMHz,
      swHz,
      swPpm,
      o1p,
      nOriginal: origN,
      nSpectrum: N,
      dcRemoved,
      grpdlyRemoved: doGrpdly ? grpdlyVal : 0,
      apodization: apodApplied,
      firstPointScale,
      ph0Deg: ph0Applied,
      ph1Deg: ph1Applied,
      pivotFrac,
      acmeScore,
      baseline: baselineApplied,
    },
    provenance: {
      simulated: Boolean(fidData?.provenance?.simulated ?? fidData?.simulated ?? false),
      processingSteps,
    },
  };
}

// ============================================================================
// 2. Global Spectral Deconvolution (GSD — Mnova GSD Inspired)
// ============================================================================

// Cached exact Savitzky-Golay FIR filter coefficients for windowSize = 2*m + 1,
// polynomial order `polyOrder`, and derivative order `deriv` (0, 1, or 2).
const sgCoeffCache = new Map();

export function savitzkyGolayCoeffs(windowSize = 9, polyOrder = 4, deriv = 0) {
  let w = Math.floor(windowSize);
  if (w < 3) w = 3;
  if ((w & 1) === 0) w += 1;
  const p = Math.max(deriv, Math.min(polyOrder, w - 1));
  const cacheKey = `${w}:${p}:${deriv}`;
  const cached = sgCoeffCache.get(cacheKey);
  if (cached) return cached.slice();

  const half = (w - 1) >> 1;
  const cols = p + 1;

  // Build normal matrix A = J^T J where J[i][k] = (i - half)^k
  const ATA = new Float64Array(cols * cols);
  const powers = new Float64Array(cols);
  for (let i = -half; i <= half; i++) {
    let pi = 1;
    for (let k = 0; k < cols; k++) {
      powers[k] = pi;
      pi *= i;
    }
    for (let r = 0; r < cols; r++) {
      const pr = powers[r];
      const rowR = r * cols;
      for (let c = 0; c < cols; c++) ATA[rowR + c] += pr * powers[c];
    }
  }

  // Solve A * e = [0, ..., deriv!, ..., 0]^T to obtain row `deriv` of (J^T J)^-1
  const rhs = new Float64Array(cols);
  let fact = 1;
  for (let k = 2; k <= deriv; k++) fact *= k;
  rhs[deriv] = fact;
  const sol = new Float64Array(cols);
  const ok = solveLinearFlatInPlace(ATA, rhs, sol, cols);
  const coeffs = new Float64Array(w);
  if (!ok) {
    if (deriv === 0) coeffs[half] = 1;
    return coeffs;
  }

  for (let idx = 0; idx < w; idx++) {
    const x = idx - half;
    let acc = 0;
    let xp = 1;
    for (let k = 0; k < cols; k++) {
      acc += sol[k] * xp;
      xp *= x;
    }
    coeffs[idx] = acc;
  }
  if (sgCoeffCache.size < 64) sgCoeffCache.set(cacheKey, coeffs);
  return coeffs.slice();
}

// Fused 0th / 1st / 2nd Savitzky-Golay filter exploiting even/odd kernel symmetry & peeled edges.
function applySymmetricFilter3(y, c0, c1, c2) {
  const n = y.length;
  const w = c0.length;
  const half = (w - 1) >> 1;
  const out0 = new Float64Array(n);
  const out1 = new Float64Array(n);
  const out2 = new Float64Array(n);
  if (n === 0) return { ySmooth: out0, yDeriv1: out1, yDeriv2: out2 };

  const leftEnd = Math.min(half, n);
  for (let i = 0; i < leftEnd; i++) {
    let a0 = 0, a1 = 0, a2 = 0;
    for (let k = -half; k <= half; k++) {
      const idx = i + k < 0 ? 0 : i + k >= n ? n - 1 : i + k;
      const yv = y[idx];
      const ci = k + half;
      a0 += yv * c0[ci];
      a1 += yv * c1[ci];
      a2 += yv * c2[ci];
    }
    out0[i] = a0;
    out1[i] = a1;
    out2[i] = a2;
  }

  const c0Mid = c0[half];
  const c2Mid = c2[half];
  const rightStart = Math.max(leftEnd, n - half);
  for (let i = leftEnd; i < rightStart; i++) {
    const yi = y[i];
    let a0 = yi * c0Mid;
    let a1 = 0;
    let a2 = yi * c2Mid;
    for (let k = 1; k <= half; k++) {
      const yL = y[i - k];
      const yR = y[i + k];
      const sum = yL + yR;
      const diff = yR - yL;
      const idxR = half + k;
      a0 += sum * c0[idxR];
      a1 += diff * c1[idxR];
      a2 += sum * c2[idxR];
    }
    out0[i] = a0;
    out1[i] = a1;
    out2[i] = a2;
  }

  for (let i = rightStart; i < n; i++) {
    let a0 = 0, a1 = 0, a2 = 0;
    for (let k = -half; k <= half; k++) {
      const idx = i + k < 0 ? 0 : i + k >= n ? n - 1 : i + k;
      const yv = y[idx];
      const ci = k + half;
      a0 += yv * c0[ci];
      a1 += yv * c1[ci];
      a2 += yv * c2[ci];
    }
    out0[i] = a0;
    out1[i] = a1;
    out2[i] = a2;
  }

  return { ySmooth: out0, yDeriv1: out1, yDeriv2: out2 };
}

// Evaluate single pseudo-Voigt component at coordinate x:
// V(x) = height * [ (1 - eta) / (1 + u^2) + eta * exp(-ln(2) * u^2) ], u = 2*(x - center)/fwhm.
export function evalPseudoVoigt(x, center, height, fwhm, eta = 0) {
  const u = (2 * (x - center)) / (fwhm > 1e-12 ? fwhm : 1e-12);
  const u2 = u * u;
  if (eta === 0) return height / (1 + u2);
  if (eta === 1) return u2 > 52 ? 0 : height * Math.exp(-LN2 * u2);
  const L = 1 / (1 + u2);
  const G = u2 > 52 ? 0 : Math.exp(-LN2 * u2);
  return height * ((1 - eta) * L + eta * G);
}

function pseudoVoigtArea(height, fwhm, eta) {
  return height * fwhm * ((1 - eta) * LORENTZ_AREA_FACTOR + eta * GAUSS_AREA_FACTOR);
}

// Joint Levenberg-Marquardt optimizer for a cluster of pseudo-Voigt components on an index window [iLo, iHi).
// Uses flat Float64Array normal equations + Cholesky LL^T, hoisted per-component constants,
// peak-outer evalRSS, localized support pruning (|x - c| <= 25 * fwhm), and unrolled 4x4/3x3 block JTJ accumulation.
function refineClusterLM(ppm, y, comps, iLo, iHi, { minWidth, maxWidth, minPpm, maxPpm, fixedEta, maxIter = 50 }) {
  const M = comps.length;
  if (M === 0 || iHi <= iLo) return;
  const fitEta = fixedEta === null || fixedEta === undefined;
  const pPerPeak = fitEta ? 4 : 3;
  const P = M * pPerPeak;
  const nWin = iHi - iLo;

  const theta = new Float64Array(P);
  for (let j = 0; j < M; j++) {
    const base = j * pPerPeak;
    theta[base] = comps[j].ppm;
    theta[base + 1] = Math.max(1e-9, comps[j].height);
    theta[base + 2] = Math.max(minWidth, Math.min(maxWidth, comps[j].fwhmPpm));
    if (fitEta) theta[base + 3] = Math.max(0, Math.min(1, comps[j].eta));
  }

  // Reusable flat scratch buffers (zero per-iteration allocations)
  const JTJ = new Float64Array(P * P);
  const JTr = new Float64Array(P);
  const A = new Float64Array(P * P);
  const rhs = new Float64Array(P);
  const step = new Float64Array(P);
  const rowJ = new Float64Array(P);
  const cand = new Float64Array(P);
  const predBuf = new Float64Array(nWin);
  const activePeaks = new Int32Array(M);

  const cArr = new Float64Array(M);
  const hArr = new Float64Array(M);
  const invWArr = new Float64Array(M);
  const invW2Arr = new Float64Array(M);
  const etaArr = new Float64Array(M);
  const omEtaArr = new Float64Array(M);
  const loBound = new Float64Array(M);
  const hiBound = new Float64Array(M);

  function loadComps(th) {
    for (let j = 0; j < M; j++) {
      const base = j * pPerPeak;
      const c = th[base];
      const w = th[base + 2];
      const eta = fitEta ? th[base + 3] : fixedEta;
      cArr[j] = c;
      hArr[j] = th[base + 1];
      const invW = 1 / w;
      invWArr[j] = invW;
      invW2Arr[j] = 2 * invW;
      etaArr[j] = eta;
      omEtaArr[j] = 1 - eta;
      const support = 25 * w;
      loBound[j] = c - support;
      hiBound[j] = c + support;
    }
  }

  function clampParams(th) {
    for (let j = 0; j < M; j++) {
      const base = j * pPerPeak;
      let v = th[base];
      th[base] = v < minPpm ? minPpm : v > maxPpm ? maxPpm : v;
      v = th[base + 1];
      th[base + 1] = v > 0 ? v : 0;
      v = th[base + 2];
      th[base + 2] = v < minWidth ? minWidth : v > maxWidth ? maxWidth : v;
      if (fitEta) {
        v = th[base + 3];
        th[base + 3] = v < 0 ? 0 : v > 1 ? 1 : v;
      }
    }
  }

  // Peak-outer RSS evaluation keeps per-peak scalars in registers and skips out-of-support points
  function evalRSS(th) {
    loadComps(th);
    predBuf.fill(0);
    for (let j = 0; j < M; j++) {
      const c = cArr[j];
      const h = hArr[j];
      const invW2 = invW2Arr[j];
      const eta = etaArr[j];
      const omEta = omEtaArr[j];
      const lo = loBound[j];
      const hi = hiBound[j];
      if (eta > 0) {
        for (let i = iLo; i < iHi; i++) {
          const x = ppm[i];
          if (x < lo || x > hi) continue;
          const u = (x - c) * invW2;
          const u2 = u * u;
          const L = 1 / (1 + u2);
          const G = u2 <= 36 ? Math.exp(-LN2 * u2) : 0;
          predBuf[i - iLo] += h * (omEta * L + eta * G);
        }
      } else {
        for (let i = iLo; i < iHi; i++) {
          const x = ppm[i];
          if (x < lo || x > hi) continue;
          const u = (x - c) * invW2;
          predBuf[i - iLo] += h / (1 + u * u);
        }
      }
    }
    let rss = 0;
    for (let i = 0; i < nWin; i++) {
      const r = y[iLo + i] - predBuf[i];
      rss += r * r;
    }
    return rss;
  }

  let ySqSum = 0;
  for (let i = iLo; i < iHi; i++) ySqSum += y[i] * y[i];
  const rssStop = 1e-10 * ySqSum;

  let curRSS = evalRSS(theta);
  let damp = 1e-2;

  for (let iter = 0; iter < maxIter && curRSS > rssStop; iter++) {
    loadComps(theta);
    JTJ.fill(0);
    JTr.fill(0);

    for (let i = iLo; i < iHi; i++) {
      const x = ppm[i];
      let pred = 0;
      let nAct = 0;

      for (let j = 0; j < M; j++) {
        if (x < loBound[j] || x > hiBound[j]) continue;
        const base = j * pPerPeak;
        const h = hArr[j];
        const invW = invWArr[j];
        const eta = etaArr[j];
        const omEta = omEtaArr[j];
        const u = (x - cArr[j]) * invW2Arr[j];
        const u2 = u * u;
        const L = 1 / (1 + u2);
        const G = (fitEta || eta > 0) && u2 <= 36 ? Math.exp(-LN2 * u2) : 0;
        const S = omEta * L + eta * G;
        pred += h * S;

        const dSduTerm = omEta * L * L + eta * LN2 * G;
        const common = 2 * h * u * invW * dSduTerm;
        rowJ[base] = 2 * common;
        rowJ[base + 1] = S;
        rowJ[base + 2] = u * common;
        if (fitEta) rowJ[base + 3] = h * (G - L);
        activePeaks[nAct++] = base;
      }

      if (nAct === 0) continue;
      const r = y[i] - pred;

      if (fitEta) {
        // Unrolled 4x4 peak-block accumulation (zero column-index indirection!)
        for (let ai = 0; ai < nAct; ai++) {
          const a = activePeaks[ai];
          const j0 = rowJ[a], j1 = rowJ[a + 1], j2 = rowJ[a + 2], j3 = rowJ[a + 3];
          JTr[a] += j0 * r;
          JTr[a + 1] += j1 * r;
          JTr[a + 2] += j2 * r;
          JTr[a + 3] += j3 * r;

          const r0 = a * P;
          const r1 = r0 + P;
          const r2 = r1 + P;
          const r3 = r2 + P;
          // Diagonal 4x4 upper triangle
          JTJ[r0 + a] += j0 * j0;
          JTJ[r0 + a + 1] += j0 * j1;
          JTJ[r0 + a + 2] += j0 * j2;
          JTJ[r0 + a + 3] += j0 * j3;
          JTJ[r1 + a + 1] += j1 * j1;
          JTJ[r1 + a + 2] += j1 * j2;
          JTJ[r1 + a + 3] += j1 * j3;
          JTJ[r2 + a + 2] += j2 * j2;
          JTJ[r2 + a + 3] += j2 * j3;
          JTJ[r3 + a + 3] += j3 * j3;

          // Off-diagonal 4x4 blocks with later active peaks
          for (let bi = ai + 1; bi < nAct; bi++) {
            const b = activePeaks[bi];
            const k0 = rowJ[b], k1 = rowJ[b + 1], k2 = rowJ[b + 2], k3 = rowJ[b + 3];
            JTJ[r0 + b] += j0 * k0; JTJ[r0 + b + 1] += j0 * k1; JTJ[r0 + b + 2] += j0 * k2; JTJ[r0 + b + 3] += j0 * k3;
            JTJ[r1 + b] += j1 * k0; JTJ[r1 + b + 1] += j1 * k1; JTJ[r1 + b + 2] += j1 * k2; JTJ[r1 + b + 3] += j1 * k3;
            JTJ[r2 + b] += j2 * k0; JTJ[r2 + b + 1] += j2 * k1; JTJ[r2 + b + 2] += j2 * k2; JTJ[r2 + b + 3] += j2 * k3;
            JTJ[r3 + b] += j3 * k0; JTJ[r3 + b + 1] += j3 * k1; JTJ[r3 + b + 2] += j3 * k2; JTJ[r3 + b + 3] += j3 * k3;
          }
        }
      } else {
        // Unrolled 3x3 peak-block accumulation
        for (let ai = 0; ai < nAct; ai++) {
          const a = activePeaks[ai];
          const j0 = rowJ[a], j1 = rowJ[a + 1], j2 = rowJ[a + 2];
          JTr[a] += j0 * r;
          JTr[a + 1] += j1 * r;
          JTr[a + 2] += j2 * r;

          const r0 = a * P;
          const r1 = r0 + P;
          const r2 = r1 + P;
          JTJ[r0 + a] += j0 * j0; JTJ[r0 + a + 1] += j0 * j1; JTJ[r0 + a + 2] += j0 * j2;
          JTJ[r1 + a + 1] += j1 * j1; JTJ[r1 + a + 2] += j1 * j2;
          JTJ[r2 + a + 2] += j2 * j2;

          for (let bi = ai + 1; bi < nAct; bi++) {
            const b = activePeaks[bi];
            const k0 = rowJ[b], k1 = rowJ[b + 1], k2 = rowJ[b + 2];
            JTJ[r0 + b] += j0 * k0; JTJ[r0 + b + 1] += j0 * k1; JTJ[r0 + b + 2] += j0 * k2;
            JTJ[r1 + b] += j1 * k0; JTJ[r1 + b + 1] += j1 * k1; JTJ[r1 + b + 2] += j1 * k2;
            JTJ[r2 + b] += j2 * k0; JTJ[r2 + b + 1] += j2 * k1; JTJ[r2 + b + 2] += j2 * k2;
          }
        }
      }
    }

    for (let a = 0; a < P; a++) {
      for (let b = 0; b < a; b++) JTJ[a * P + b] = JTJ[b * P + a];
    }

    let accepted = false;
    for (let tries = 0; tries < 8; tries++) {
      A.set(JTJ);
      for (let a = 0; a < P; a++) {
        const diagIdx = a * P + a;
        const dVal = A[diagIdx];
        A[diagIdx] = dVal + damp * (dVal > 1e-6 ? dVal : 1e-6) + 1e-12;
      }
      let solved = solveCholeskyFlat(A, JTr, step, P);
      if (!solved) {
        A.set(JTJ);
        for (let a = 0; a < P; a++) {
          const diagIdx = a * P + a;
          const dVal = A[diagIdx];
          A[diagIdx] = dVal + damp * (dVal > 1e-6 ? dVal : 1e-6) + 1e-12;
        }
        rhs.set(JTr);
        solved = solveLinearFlatInPlace(A, rhs, step, P);
      }
      if (!solved) {
        damp *= 10;
        continue;
      }
      for (let a = 0; a < P; a++) cand[a] = theta[a] + step[a];
      clampParams(cand);
      const newRSS = evalRSS(cand);
      if (newRSS < curRSS) {
        const relImprove = (curRSS - newRSS) / (curRSS + 1e-30);
        theta.set(cand);
        curRSS = newRSS;
        damp = damp * 0.3 > 1e-7 ? damp * 0.3 : 1e-7;
        accepted = true;
        if (relImprove < 1e-6 && nWin > 0) iter = maxIter;
        break;
      }
      damp = damp * 5 < 1e8 ? damp * 5 : 1e8;
    }
    if (!accepted) break;
  }

  for (let j = 0; j < M; j++) {
    const base = j * pPerPeak;
    comps[j].ppm = theta[base];
    comps[j].height = theta[base + 1];
    comps[j].fwhmPpm = theta[base + 2];
    comps[j].eta = fitEta ? theta[base + 3] : fixedEta;
  }
}

// Fit initial heights via damped linear least squares (clamped positive) given centers & widths.
function solveInitialHeights(ppm, y, candidates, fixedEta) {
  const M = candidates.length;
  const n = ppm.length;
  if (M === 0 || n === 0) return;
  const BTB = new Float64Array(M * M);
  const BTy = new Float64Array(M);
  const basis = new Float64Array(M);
  const actIdx = new Int32Array(M);

  const cArr = new Float64Array(M);
  const invW2Arr = new Float64Array(M);
  const etaArr = new Float64Array(M);
  const omEtaArr = new Float64Array(M);
  const loArr = new Float64Array(M);
  const hiArr = new Float64Array(M);
  for (let j = 0; j < M; j++) {
    const c = candidates[j];
    const w = c.fwhmPpm > 1e-12 ? c.fwhmPpm : 1e-12;
    const eta = fixedEta ?? c.eta ?? 0.1;
    cArr[j] = c.ppm;
    invW2Arr[j] = 2 / w;
    etaArr[j] = eta;
    omEtaArr[j] = 1 - eta;
    const sup = 12.5 * w; // |u| <= 25
    loArr[j] = c.ppm - sup;
    hiArr[j] = c.ppm + sup;
  }

  for (let i = 0; i < n; i++) {
    const x = ppm[i];
    let nAct = 0;
    for (let j = 0; j < M; j++) {
      if (x < loArr[j] || x > hiArr[j]) continue;
      const u = (x - cArr[j]) * invW2Arr[j];
      const u2 = u * u;
      const eta = etaArr[j];
      const L = 1 / (1 + u2);
      const G = eta > 0 && u2 <= 52 ? Math.exp(-LN2 * u2) : 0;
      basis[j] = omEtaArr[j] * L + eta * G;
      actIdx[nAct++] = j;
    }
    if (nAct === 0) continue;
    const yi = y[i];
    for (let ai = 0; ai < nAct; ai++) {
      const a = actIdx[ai];
      const ba = basis[a];
      BTy[a] += ba * yi;
      const rowA = a * M;
      for (let bi = ai; bi < nAct; bi++) {
        const b = actIdx[bi];
        BTB[rowA + b] += ba * basis[b];
      }
    }
  }
  for (let a = 0; a < M; a++) {
    BTB[a * M + a] += 1e-6;
    for (let b = 0; b < a; b++) BTB[a * M + b] = BTB[b * M + a];
  }
  const hSol = new Float64Array(M);
  const BTBcopy = BTB.slice();
  let ok = solveCholeskyFlat(BTB, BTy, hSol, M);
  if (!ok) ok = solveLinearFlatInPlace(BTBcopy, BTy.slice(), hSol, M);
  for (let j = 0; j < M; j++) {
    const fallback = Math.max(1e-6, candidates[j].height);
    candidates[j].height = ok && Number.isFinite(hSol[j]) && hSol[j] > 0 ? hSol[j] : fallback * 0.7;
  }
}

export function deconvolveGSD(ppm, intensity, opts = {}) {
  const nRaw = Math.min(ppm?.length || 0, intensity?.length || 0);
  const bfMHz = Number.isFinite(opts?.bfMHz ?? opts?.mhz) && Number(opts.bfMHz ?? opts.mhz) > 0
    ? Number(opts.bfMHz ?? opts.mhz)
    : 400;
  const fixedEta =
    opts?.model === 'lorentzian'
      ? 0
      : opts?.model === 'gaussian'
        ? 1
        : Number.isFinite(opts?.fixedEta)
          ? Math.max(0, Math.min(1, Number(opts.fixedEta)))
          : null;

  if (nRaw === 0) {
    return {
      components: [],
      composite: new Float64Array(0),
      residual: new Float64Array(0),
      r2: 1,
      rmsd: 0,
      provenance: { derived: true, method: 'GSD-pseudo-Voigt' },
    };
  }

  const xArr = toFiniteFloat64(ppm, nRaw);
  const yArr = toFiniteFloat64(intensity, nRaw);

  if (nRaw < 5) {
    const composite = new Float64Array(nRaw);
    const residual = yArr.slice();
    let ss = 0;
    for (let i = 0; i < nRaw; i++) ss += residual[i] * residual[i];
    return {
      components: [],
      composite,
      residual,
      r2: 0,
      rmsd: Math.sqrt(ss / nRaw),
      provenance: { derived: true, method: 'GSD-pseudo-Voigt' },
    };
  }

  // Compute grid spacing & ppm bounds
  const diffsX = new Float64Array(nRaw - 1);
  let minPpm = Infinity;
  let maxPpm = -Infinity;
  let yMax = -Infinity;
  let yMin = Infinity;
  let yMaxIdx = 0;
  for (let i = 0; i < nRaw; i++) {
    if (xArr[i] < minPpm) minPpm = xArr[i];
    if (xArr[i] > maxPpm) maxPpm = xArr[i];
    if (yArr[i] > yMax) {
      yMax = yArr[i];
      yMaxIdx = i;
    }
    if (yArr[i] < yMin) yMin = yArr[i];
    if (i < nRaw - 1) diffsX[i] = Math.abs(xArr[i + 1] - xArr[i]);
  }
  const dx = Math.max(1e-9, medianInPlace(diffsX, nRaw - 1));
  const ppmSpan = Math.max(dx * nRaw, maxPpm - minPpm);

  if (yMax <= 1e-15 || yMax - yMin <= 1e-15) {
    return {
      components: [],
      composite: new Float64Array(nRaw),
      residual: yArr.slice(),
      r2: 1,
      rmsd: 0,
      provenance: { derived: true, method: 'GSD-pseudo-Voigt' },
    };
  }

  // Estimate noise level robustly from MAD of first differences
  const dY = new Float64Array(nRaw - 1);
  for (let i = 0; i < nRaw - 1; i++) {
    const d = yArr[i + 1] - yArr[i];
    dY[i] = d >= 0 ? d : -d;
  }
  const noiseSigma = medianInPlace(dY, nRaw - 1) / (0.6745 * Math.SQRT2);

  // Auto-select Savitzky-Golay window size proportional to sharpest prominent peak width
  let sgWindow = Number.isFinite(opts?.sgWindow) ? Math.floor(opts.sgWindow) : 0;
  if (sgWindow < 5) {
    let left = yMaxIdx;
    while (left > 0 && yArr[left] > 0.5 * yMax) left--;
    let right = yMaxIdx;
    while (right < nRaw - 1 && yArr[right] > 0.5 * yMax) right++;
    const estWidthPts = Math.max(5, right - left);
    const adaptive = Math.round(estWidthPts * (noiseSigma > 0.005 * yMax ? 0.55 : 0.35));
    sgWindow = Math.max(5, Math.min(21, adaptive, Math.floor(nRaw / 4)));
  }
  if ((sgWindow & 1) === 0) sgWindow += 1;
  if (sgWindow > nRaw) sgWindow = nRaw & 1 ? nRaw : nRaw - 1;
  const sgOrder = sgWindow >= 7 ? 4 : 2;

  const c0 = savitzkyGolayCoeffs(sgWindow, sgOrder, 0);
  const c1 = savitzkyGolayCoeffs(sgWindow, sgOrder, 1);
  const c2 = savitzkyGolayCoeffs(sgWindow, sgOrder, 2);

  const { ySmooth, yDeriv1, yDeriv2 } = applySymmetricFilter3(yArr, c0, c1, c2);

  const minHeight = Number.isFinite(opts?.minHeight)
    ? Number(opts.minHeight)
    : Math.max(4.5 * noiseSigma, 0.025 * yMax);
  const maxPeaks = Number.isFinite(opts?.maxPeaks) && opts.maxPeaks >= 1 ? Math.floor(opts.maxPeaks) : 64;
  const minWidth = Number.isFinite(opts?.minWidthPpm) && opts.minWidthPpm > 0 ? Number(opts.minWidthPpm) : Math.max(dx * 0.75, 1e-6);
  const maxWidth = Number.isFinite(opts?.maxWidthPpm) && opts.maxWidthPpm > minWidth ? Number(opts.maxWidthPpm) : Math.max(ppmSpan * 0.35, minWidth * 10);

  // Estimate curvature noise from MAD of 2nd derivative
  const absD2 = new Float64Array(nRaw);
  let maxNegD2 = 0;
  for (let i = 0; i < nRaw; i++) {
    const v = yDeriv2[i];
    absD2[i] = v >= 0 ? v : -v;
    if (-v > maxNegD2) maxNegD2 = -v;
  }
  const d2Noise = medianInPlace(absD2, nRaw) / 0.6745;
  const d2Thresh = Math.max(4 * d2Noise, 0.008 * maxNegD2);

  // Step 1: Detect peaks and shoulders primarily from negative 2nd derivative maxima (-y'' peaks).
  // Use direct ySmooth maxima only when no -y'' peak is already nearby (prevents double-seeding overlapping peaks).
  const d2Cands = [];
  const maxCands = [];
  for (let i = 2; i < nRaw - 2; i++) {
    const negD2 = -yDeriv2[i];
    const isNegD2Peak =
      negD2 > d2Thresh &&
      negD2 >= -yDeriv2[i - 1] &&
      negD2 > -yDeriv2[i + 1] &&
      ySmooth[i] > minHeight * 0.6;
    const isDirectMax =
      ySmooth[i] > minHeight &&
      ySmooth[i] >= ySmooth[i - 1] &&
      ySmooth[i] > ySmooth[i + 1] &&
      yDeriv1[i - 1] >= 0 &&
      yDeriv1[i + 1] <= 0;

    if (!isNegD2Peak && !isDirectMax) continue;

    // Parabolic sub-bin refinement on -y'' (for shoulders/overlapping) or ySmooth (for isolated max)
    let subIdx = i;
    const refArr = isNegD2Peak ? yDeriv2 : ySmooth;
    const sgn = isNegD2Peak ? -1 : 1;
    const a = sgn * refArr[i - 1];
    const b = sgn * refArr[i];
    const c = sgn * refArr[i + 1];
    const denom = a - 2 * b + c;
    if (Math.abs(denom) > 1e-18) {
      const delta = Math.max(-0.5, Math.min(0.5, (0.5 * (a - c)) / denom));
      subIdx = i + delta;
    }
    const i0 = Math.max(0, Math.min(nRaw - 2, Math.floor(subIdx)));
    const frac = subIdx - i0;
    const centerPpm = xArr[i0] + frac * (xArr[i0 + 1] - xArr[i0]);

    // Estimate initial FWHM from flanking inflection points where y'' crosses 0
    let leftInf = i;
    while (leftInf > 0 && yDeriv2[leftInf] < 0) leftInf--;
    let rightInf = i;
    while (rightInf < nRaw - 1 && yDeriv2[rightInf] < 0) rightInf++;
    const infSpanPts = Math.max(2, rightInf - leftInf);
    // For Lorentzian: FWHM = sqrt(3) * infSpan; for Gaussian: FWHM = sqrt(2 ln 2) * infSpan; avg ~ 1.55
    const estFwhm = Math.max(minWidth, Math.min(maxWidth, infSpanPts * dx * 1.55));

    const entry = {
      idx: i,
      ppm: centerPpm,
      height: Math.max(minHeight * 0.5, yArr[i]),
      fwhmPpm: estFwhm,
      eta: fixedEta ?? 0.1,
      score: Math.max(ySmooth[i], negD2 * estFwhm * estFwhm),
    };
    if (isNegD2Peak) d2Cands.push(entry);
    else maxCands.push(entry);
  }

  // Deduplicate -y'' candidates first, then add any unmatched broad direct maxima
  d2Cands.sort((a, b) => b.score - a.score);
  const candidates = [];
  for (const cand of d2Cands) {
    const tooClose = candidates.some(
      c => Math.abs(c.ppm - cand.ppm) < Math.max(dx * 2, 0.25 * Math.min(c.fwhmPpm, cand.fwhmPpm))
    );
    if (tooClose) continue;
    candidates.push({ ppm: cand.ppm, height: cand.height, fwhmPpm: cand.fwhmPpm, eta: cand.eta });
    if (candidates.length >= maxPeaks) break;
  }
  maxCands.sort((a, b) => b.score - a.score);
  for (const cand of maxCands) {
    if (candidates.length >= maxPeaks) break;
    const covered = candidates.some(
      c => Math.abs(c.ppm - cand.ppm) < Math.max(dx * 2.5, 0.55 * Math.max(c.fwhmPpm, cand.fwhmPpm))
    );
    if (covered) continue;
    candidates.push({ ppm: cand.ppm, height: cand.height, fwhmPpm: cand.fwhmPpm, eta: cand.eta });
  }

  // Fallback: if nothing exceeded derivative threshold, seed at global maximum
  if (!candidates.length && yMax >= minHeight) {
    let left = yMaxIdx;
    while (left > 0 && yArr[left] > 0.5 * yMax) left--;
    let right = yMaxIdx;
    while (right < nRaw - 1 && yArr[right] > 0.5 * yMax) right++;
    candidates.push({
      ppm: xArr[yMaxIdx],
      height: yMax,
      fwhmPpm: Math.max(minWidth, Math.min(maxWidth, Math.max(2, right - left) * dx)),
      eta: fixedEta ?? 0.1,
    });
  }

  if (!candidates.length) {
    const composite = new Float64Array(nRaw);
    const residual = yArr.slice();
    let ss = 0;
    for (let i = 0; i < nRaw; i++) ss += residual[i] * residual[i];
    return {
      components: [],
      composite,
      residual,
      r2: 0,
      rmsd: Math.sqrt(ss / nRaw),
      provenance: { derived: true, method: 'GSD-pseudo-Voigt' },
    };
  }

  // Step 2: Simultaneous linear least-squares initialization of peak heights
  solveInitialHeights(xArr, yArr, candidates, fixedEta);

  // Helper to cluster candidates into overlapping blocks and run Levenberg-Marquardt
  function optimizeAllClusters(compList, maxIter = 55) {
    if (!compList.length) return;
    // Sort by ascending ppm for clustering
    compList.sort((a, b) => a.ppm - b.ppm);
    const clusters = [];
    let curCluster = [compList[0]];
    let clusterHi = compList[0].ppm + 6 * compList[0].fwhmPpm;
    for (let j = 1; j < compList.length; j++) {
      const c = compList[j];
      const cLo = c.ppm - 6 * c.fwhmPpm;
      if (cLo <= clusterHi && curCluster.length < 16) {
        curCluster.push(c);
        clusterHi = Math.max(clusterHi, c.ppm + 6 * c.fwhmPpm);
      } else {
        clusters.push(curCluster);
        curCluster = [c];
        clusterHi = c.ppm + 6 * c.fwhmPpm;
      }
    }
    clusters.push(curCluster);

    const lmOpts = { minWidth, maxWidth, minPpm, maxPpm, fixedEta, maxIter };
    if (clusters.length === 1 && compList.length <= 16) {
      refineClusterLM(xArr, yArr, compList, 0, nRaw, lmOpts);
      return;
    }

    // Refine each cluster on its local index span (subtracting outside components for exactness!)
    for (const cl of clusters) {
      let loP = Infinity;
      let hiP = -Infinity;
      for (const c of cl) {
        loP = Math.min(loP, c.ppm - 8 * c.fwhmPpm);
        hiP = Math.max(hiP, c.ppm + 8 * c.fwhmPpm);
      }
      // Find contiguous index bounds covering [loP, hiP] (handles ascending or descending ppm)
      let iLo = nRaw;
      let iHi = 0;
      for (let i = 0; i < nRaw; i++) {
        if (xArr[i] >= loP && xArr[i] <= hiP) {
          if (i < iLo) iLo = i;
          if (i + 1 > iHi) iHi = i + 1;
        }
      }
      if (iHi <= iLo) continue;

      // Subtract contributions of components outside this cluster
      const yLocal = yArr.slice();
      for (const other of compList) {
        if (cl.includes(other)) continue;
        for (let i = iLo; i < iHi; i++) {
          yLocal[i] -= evalPseudoVoigt(xArr[i], other.ppm, other.height, other.fwhmPpm, other.eta);
        }
      }
      refineClusterLM(xArr, yLocal, cl, iLo, iHi, lmOpts);
    }
  }

  optimizeAllClusters(candidates, 60);

  // Precompute yMean and total sum of squares (TSS) once for all residual checks
  let yMean = 0;
  for (let i = 0; i < nRaw; i++) yMean += yArr[i];
  yMean /= nRaw;
  let tss = 0;
  for (let i = 0; i < nRaw; i++) {
    const dy = yArr[i] - yMean;
    tss += dy * dy;
  }

  // Step 3: Residual-driven hidden-shoulder check (catches unresolved doublets <= 0.9 FWHM if missed)
  const evalCompositeAndStats = compList => {
    const comp = new Float64Array(nRaw);
    for (let j = 0; j < compList.length; j++) {
      const c = compList[j];
      const cen = c.ppm;
      const h = c.height;
      const invW2 = 2 / (c.fwhmPpm > 1e-12 ? c.fwhmPpm : 1e-12);
      const eta = c.eta;
      const omEta = 1 - eta;
      for (let i = 0; i < nRaw; i++) {
        const u = (xArr[i] - cen) * invW2;
        const u2 = u * u;
        const L = 1 / (1 + u2);
        const G = eta > 0 && u2 <= 52 ? Math.exp(-LN2 * u2) : 0;
        comp[i] += h * (omEta * L + eta * G);
      }
    }
    let rss = 0;
    let maxRes = -Infinity;
    let maxResIdx = 0;
    const res = new Float64Array(nRaw);
    for (let i = 0; i < nRaw; i++) {
      const r = yArr[i] - comp[i];
      res[i] = r;
      rss += r * r;
      if (r > maxRes) {
        maxRes = r;
        maxResIdx = i;
      }
    }
    const r2 = tss > 1e-30 ? 1 - rss / tss : 1;
    return { composite: comp, residual: res, rss, r2, maxRes, maxResIdx };
  };

  let fit = evalCompositeAndStats(candidates);
  const maxRescue = Math.min(4, Math.max(0, maxPeaks - candidates.length));
  for (let attempt = 0; attempt < maxRescue; attempt++) {
    if (fit.r2 > 0.996 || fit.maxRes < Math.max(5 * noiseSigma, 0.04 * yMax)) break;
    // Try adding a new component at the residual maximum (or splitting the nearest misfit component)
    const rx = xArr[fit.maxResIdx];
    const trial = candidates.map(c => ({ ...c }));
    let nearest = null;
    let nearDist = Infinity;
    for (const c of trial) {
      const dist = Math.abs(c.ppm - rx);
      if (dist < nearDist) {
        nearDist = dist;
        nearest = c;
      }
    }
    if (nearest && nearDist < 0.7 * nearest.fwhmPpm) {
      const shift = Math.max(dx * 2, 0.35 * nearest.fwhmPpm);
      const oldPpm = nearest.ppm;
      const oldW = Math.max(minWidth, nearest.fwhmPpm * 0.65);
      const oldH = nearest.height * 0.65;
      nearest.ppm = Math.max(minPpm, oldPpm - shift);
      nearest.fwhmPpm = oldW;
      nearest.height = oldH;
      trial.push({
        ppm: Math.min(maxPpm, oldPpm + shift),
        height: oldH,
        fwhmPpm: oldW,
        eta: fixedEta ?? 0.1,
      });
    } else {
      trial.push({
        ppm: rx,
        height: fit.maxRes,
        fwhmPpm: nearest ? Math.max(minWidth, Math.min(maxWidth, nearest.fwhmPpm)) : Math.max(minWidth, dx * 6),
        eta: fixedEta ?? 0.1,
      });
    }
    optimizeAllClusters(trial, 55);
    const trialFit = evalCompositeAndStats(trial);
    // Accept only if RSS improves substantially (> 35% drop) and all components are non-degenerate
    const validTrial = trial.every(c => c.height >= minHeight * 0.5);
    if (validTrial && trialFit.rss < fit.rss * 0.65) {
      candidates.length = 0;
      candidates.push(...trial);
      fit = trialFit;
    } else {
      break;
    }
  }

  // Prune degenerate components (tiny height) and merge coincident duplicates
  const kept = candidates.filter(c => c.height >= minHeight * 0.4).sort((a, b) => b.ppm - a.ppm);
  const finalComps = [];
  let mergedAny = false;
  for (const c of kept) {
    const prev = finalComps.at(-1);
    if (prev && Math.abs(prev.ppm - c.ppm) < Math.max(dx * 1.5, 0.2 * Math.min(prev.fwhmPpm, c.fwhmPpm))) {
      const a1 = pseudoVoigtArea(prev.height, prev.fwhmPpm, prev.eta);
      const a2 = pseudoVoigtArea(c.height, c.fwhmPpm, c.eta);
      const aTot = a1 + a2 || 1;
      prev.ppm = (prev.ppm * a1 + c.ppm * a2) / aTot;
      prev.fwhmPpm = (prev.fwhmPpm * a1 + c.fwhmPpm * a2) / aTot;
      prev.eta = fixedEta ?? (prev.eta * a1 + c.eta * a2) / aTot;
      prev.height += c.height;
      mergedAny = true;
    } else {
      finalComps.push({ ...c });
    }
  }
  if (mergedAny && finalComps.length > 0) {
    optimizeAllClusters(finalComps, 35);
  }

  // Sort descending by ppm (standard NMR convention) and build per-component curves + exact composite in ONE pass
  finalComps.sort((a, b) => b.ppm - a.ppm);
  const composite = new Float64Array(nRaw);
  const components = new Array(finalComps.length);
  for (let j = 0; j < finalComps.length; j++) {
    const c = finalComps[j];
    const curve = new Float64Array(nRaw);
    const cen = c.ppm;
    const h = c.height;
    const invW2 = 2 / (c.fwhmPpm > 1e-12 ? c.fwhmPpm : 1e-12);
    const eta = c.eta;
    const omEta = 1 - eta;
    for (let i = 0; i < nRaw; i++) {
      const u = (xArr[i] - cen) * invW2;
      const u2 = u * u;
      const L = 1 / (1 + u2);
      const G = eta > 0 && u2 <= 52 ? Math.exp(-LN2 * u2) : 0;
      const v = h * (omEta * L + eta * G);
      curve[i] = v;
      composite[i] += v;
    }
    const area = pseudoVoigtArea(h, c.fwhmPpm, eta);
    components[j] = {
      ppm: +cen.toFixed(6),
      height: +h.toFixed(6),
      fwhmPpm: +c.fwhmPpm.toFixed(6),
      fwhmHz: +(c.fwhmPpm * bfMHz).toFixed(4),
      area: +area.toFixed(6),
      eta: +eta.toFixed(4),
      curve,
    };
  }

  const residual = new Float64Array(nRaw);
  let rss = 0;
  for (let i = 0; i < nRaw; i++) {
    const r = yArr[i] - composite[i];
    residual[i] = r;
    rss += r * r;
  }
  const finalR2 = tss > 1e-30 ? 1 - rss / tss : 1;
  const rmsd = Math.sqrt(rss / nRaw);

  return {
    components,
    composite,
    residual,
    r2: +finalR2.toFixed(6),
    rmsd: +rmsd.toFixed(8),
    provenance: {
      derived: true,
      method: 'GSD-pseudo-Voigt',
    },
  };
}

// ============================================================================
// 3. Dynamic NMR (DNMR) Chemical Exchange Lineshape Simulator (McConnell-Bloch)
// ============================================================================

// Eyring-Polanyi rate constant: k = kappa * (kB * T / h) * exp(-deltaG_kJmol * 1000 / (R * T))
export function eyringRate(tempK, deltaG_kJmol, { kappa = 1 } = {}) {
  const T = Number(tempK);
  const dG = Number(deltaG_kJmol);
  const kap = Number(kappa);
  if (!Number.isFinite(T) || T <= 0) throw new RangeError('tempK must be a positive finite temperature in Kelvin');
  if (!Number.isFinite(dG)) throw new RangeError('deltaG_kJmol must be a finite number');
  if (!Number.isFinite(kap) || kap <= 0) throw new RangeError('kappa must be a positive finite number');
  const exponent = -(dG * 1000) / (PHYSICAL_CONSTANTS.R * T);
  if (exponent < -740) return 0;
  return kap * ((PHYSICAL_CONSTANTS.kB * T) / PHYSICAL_CONSTANTS.h) * Math.exp(exponent);
}

// Inverse Eyring-Polanyi: compute activation free energy deltaG_kJmol from (tempK, rate).
export function eyringDeltaG(tempK, rate, { kappa = 1 } = {}) {
  const T = Number(tempK);
  const k = Number(rate);
  const kap = Number(kappa);
  if (!Number.isFinite(T) || T <= 0) throw new RangeError('tempK must be a positive finite temperature in Kelvin');
  if (!Number.isFinite(k) || k <= 0) throw new RangeError('rate must be a positive finite number');
  if (!Number.isFinite(kap) || kap <= 0) throw new RangeError('kappa must be a positive finite number');
  const pref = kap * ((PHYSICAL_CONSTANTS.kB * T) / PHYSICAL_CONSTANTS.h);
  return -(PHYSICAL_CONSTANTS.R * T * Math.log(k / pref)) / 1000;
}

// Exact symmetric 2-site Gutowsky-Holm coalescence rate k_c = pi * |deltaNuHz| / sqrt(2)
// and coalescence temperature T_c solved via safeguarded Newton-Raphson + bisection on Eyring equation.
export function coalescenceMetrics(deltaNuHz, deltaG_kJmol = null, { kappa = 1 } = {}) {
  const dNu = Math.abs(Number(deltaNuHz));
  if (!Number.isFinite(dNu)) throw new RangeError('deltaNuHz must be a finite number');
  const k_c = (Math.PI * dNu) / Math.SQRT2;

  if (dNu === 0 || deltaG_kJmol === null || deltaG_kJmol === undefined) {
    return {
      deltaNuHz: dNu,
      k_c,
      T_c_K: null,
      T_c_C: null,
      deltaG_kJmol: Number.isFinite(deltaG_kJmol) ? Number(deltaG_kJmol) : null,
    };
  }

  const dG = Number(deltaG_kJmol);
  const kap = Number(kappa);
  if (!Number.isFinite(dG) || dG <= 0) throw new RangeError('deltaG_kJmol must be a positive finite number');
  if (!Number.isFinite(kap) || kap <= 0) throw new RangeError('kappa must be a positive finite number');

  const logPref0 = Math.log((kap * PHYSICAL_CONSTANTS.kB) / PHYSICAL_CONSTANTS.h);
  const dGOverR = (dG * 1000) / PHYSICAL_CONSTANTS.R;
  const targetLnK = Math.log(k_c);

  // Solve f(T) = logPref0 + ln(T) - dGOverR / T - targetLnK = 0 (strictly increasing for T > 0)
  const f = T => logPref0 + Math.log(T) - dGOverR / T - targetLnK;
  const df = T => 1 / T + dGOverR / (T * T);

  let lo = 1.0;
  while (f(lo) > 0 && lo > 1e-6) lo *= 0.5;
  let hi = 300.0;
  while (f(hi) < 0 && hi < 1e7) hi *= 2.0;

  let T = 0.5 * (lo + hi);
  for (let iter = 0; iter < 80; iter++) {
    const val = f(T);
    if (Math.abs(val) < 1e-13) break;
    if (val < 0) lo = T;
    else hi = T;

    const deriv = df(T);
    const tNew = T - val / deriv;
    if (tNew > lo && tNew < hi) T = tNew;
    else T = 0.5 * (lo + hi);

    if (hi - lo < 1e-11 * Math.max(1, T)) break;
  }

  return {
    deltaNuHz: dNu,
    k_c,
    T_c_K: T,
    T_c_C: T - 273.15,
    deltaG_kJmol: dG,
  };
}

// Zero-alloc flat-buffer complex linear system solver:
// (mr + i*mi) * (xr + i*xi) = (rr + i*ri), mutated in-place on N*N / N Float64Arrays.
// Returns sum_j Re(x_j) directly, or NaN if singular.
function solveComplexFlatInPlace(mr, mi, rr, ri, xr, xi, n) {
  for (let col = 0; col < n; col++) {
    let piv = col;
    const cc = col * n + col;
    let maxNorm = mr[cc] * mr[cc] + mi[cc] * mi[cc];
    for (let r = col + 1; r < n; r++) {
      const idx = r * n + col;
      const nm = mr[idx] * mr[idx] + mi[idx] * mi[idx];
      if (nm > maxNorm) {
        maxNorm = nm;
        piv = r;
      }
    }
    if (maxNorm < 1e-36) return NaN;

    const colRow = col * n;
    if (piv !== col) {
      const pivRow = piv * n;
      for (let c = col; c < n; c++) {
        let t = mr[colRow + c];
        mr[colRow + c] = mr[pivRow + c];
        mr[pivRow + c] = t;
        t = mi[colRow + c];
        mi[colRow + c] = mi[pivRow + c];
        mi[pivRow + c] = t;
      }
      let t = rr[col];
      rr[col] = rr[piv];
      rr[piv] = t;
      t = ri[col];
      ri[col] = ri[piv];
      ri[piv] = t;
    }

    const dr = mr[colRow + col];
    const di = mi[colRow + col];
    const invNorm = 1 / maxNorm;
    const rColR = rr[col];
    const rColI = ri[col];

    for (let r = col + 1; r < n; r++) {
      const rRow = r * n;
      const ar = mr[rRow + col];
      const ai = mi[rRow + col];
      if (ar === 0 && ai === 0) continue;
      const fr = (ar * dr + ai * di) * invNorm;
      const fi = (ai * dr - ar * di) * invNorm;
      for (let c = col + 1; c < n; c++) {
        const mcr = mr[colRow + c];
        const mci = mi[colRow + c];
        mr[rRow + c] -= fr * mcr - fi * mci;
        mi[rRow + c] -= fr * mci + fi * mcr;
      }
      rr[r] -= fr * rColR - fi * rColI;
      ri[r] -= fr * rColI + fi * rColR;
    }
  }

  let sumRe = 0;
  for (let i = n - 1; i >= 0; i--) {
    const rowI = i * n;
    let sr = rr[i];
    let si = ri[i];
    for (let c = i + 1; c < n; c++) {
      const mcr = mr[rowI + c];
      const mci = mi[rowI + c];
      const xc = xr[c];
      const yc = xi[c];
      sr -= mcr * xc - mci * yc;
      si -= mcr * yc + mci * xc;
    }
    const dr = mr[rowI + i];
    const di = mi[rowI + i];
    const invNorm = 1 / (dr * dr + di * di);
    const valR = (sr * dr + si * di) * invNorm;
    xr[i] = valR;
    xi[i] = (si * dr - sr * di) * invNorm;
    sumRe += valR;
  }
  return sumRe;
}

// Exact McConnell-Bloch Dynamic NMR lineshape simulator:
// Supports BOTH 2-site exchange (arbitrary pA, pB, ppmA, ppmB, T2/lwHz, kEx or tempK+deltaG_kJmol)
// AND general N-site exchange matrix K (sites[] + exchangeMatrix/K).
export function simulateDNMRExchange(opts = {}) {
  const bfMHz = Number(opts?.bfMHz ?? opts?.mhz ?? 400);
  if (!Number.isFinite(bfMHz) || bfMHz <= 0) throw new RangeError('bfMHz must be a positive finite number');
  const kappa = Number.isFinite(opts?.kappa) && opts.kappa > 0 ? Number(opts.kappa) : 1;

  // Natural relaxation rate R2 = 1 / T2 = pi * lwHz
  const resolveR2 = (siteT2, siteLwHz) => {
    if (Number.isFinite(siteLwHz) && siteLwHz > 0) return Math.PI * Number(siteLwHz);
    if (Number.isFinite(siteT2) && siteT2 > 0) return 1 / Number(siteT2);
    if (Number.isFinite(opts?.lwHz) && opts.lwHz > 0) return Math.PI * Number(opts.lwHz);
    if (Number.isFinite(opts?.T2) && opts.T2 > 0) return 1 / Number(opts.T2);
    return Math.PI * 1.5; // Default 1.5 Hz natural linewidth (~0.212 s T2)
  };

  let sites;
  let K;
  let kEx = Number.isFinite(opts?.kEx) ? Number(opts.kEx) : null;
  let tempK = Number.isFinite(opts?.tempK)
    ? Number(opts.tempK)
    : Number.isFinite(opts?.tempC)
      ? Number(opts.tempC) + 273.15
      : null;
  let deltaG_kJmol = Number.isFinite(opts?.deltaG_kJmol) ? Number(opts.deltaG_kJmol) : null;

  if (kEx === null && tempK !== null && deltaG_kJmol !== null) {
    kEx = eyringRate(tempK, deltaG_kJmol, { kappa });
  } else if (kEx !== null && kEx > 0 && tempK !== null && deltaG_kJmol === null) {
    deltaG_kJmol = eyringDeltaG(tempK, kEx, { kappa });
  } else if (kEx !== null && kEx > 0 && tempK === null && deltaG_kJmol !== null && deltaG_kJmol > 0) {
    // Solve tempK corresponding to given kEx and deltaG_kJmol
    const mTmp = coalescenceMetrics((kEx * Math.SQRT2) / Math.PI, deltaG_kJmol, { kappa });
    tempK = mTmp.T_c_K;
  }

  const rawK = opts?.exchangeMatrix ?? opts?.K ?? null;
  if (Array.isArray(opts?.sites) && opts.sites.length > 0) {
    // General N-site mode
    const N = opts.sites.length;
    sites = opts.sites.map((s, idx) => {
      const ppm = Number(typeof s === 'number' ? s : s.ppm);
      if (!Number.isFinite(ppm)) throw new RangeError(`Site ${idx} must have a finite ppm value`);
      const rawPop = s?.p ?? s?.pop ?? s?.population;
      const p = Number.isFinite(rawPop) ? Math.max(0, Number(rawPop)) : 1 / N;
      const r2 = resolveR2(s?.T2, s?.lwHz);
      const out = { ppm, p, r2, T2: 1 / r2, lwHz: r2 / Math.PI };
      if (s?.label !== undefined) out.label = String(s.label);
      return out;
    });
    const sumP = sites.reduce((a, s) => a + s.p, 0);
    if (sumP <= 0) throw new RangeError('Site populations must sum to a positive number');
    for (const s of sites) s.p /= sumP;

    if (rawK) {
      if (!Array.isArray(rawK) || rawK.length !== N || rawK.some(row => !Array.isArray(row) || row.length !== N)) {
        throw new RangeError(`exchangeMatrix must be an ${N}x${N} matrix matching sites.length`);
      }
      K = rawK.map(row => row.map(v => {
        const val = Number(v);
        if (!Number.isFinite(val)) throw new RangeError('exchangeMatrix entries must be finite numbers');
        return val;
      }));
      // If all diagonals are zero while off-diagonals are non-negative, auto-populate column-sum-zero diagonals
      const allDiagZero = K.every((row, i) => row[i] === 0);
      if (allDiagZero) {
        for (let j = 0; j < N; j++) {
          let offSum = 0;
          for (let i = 0; i < N; i++) if (i !== j) offSum += K[i][j];
          K[j][j] = -offSum;
        }
      }
      // Infer effective kEx from average off-diagonal escape rate if not supplied
      if (kEx === null) {
        let diagSum = 0;
        for (let i = 0; i < N; i++) diagSum += -K[i][i];
        kEx = N > 0 ? diagSum / N : 0;
      }
    } else {
      // No explicit K supplied for N sites: build detailed-balance all-to-all exchange with rate kEx
      const rate = Math.max(0, kEx ?? 0);
      kEx = rate;
      K = Array.from({ length: N }, () => Array(N).fill(0));
      if (N === 2) {
        const kAB = 2 * sites[1].p * rate;
        const kBA = 2 * sites[0].p * rate;
        K[0][0] = -kAB;
        K[1][0] = kAB;
        K[0][1] = kBA;
        K[1][1] = -kBA;
      } else {
        for (let j = 0; j < N; j++) {
          let sumOut = 0;
          for (let i = 0; i < N; i++) {
            if (i === j) continue;
            K[i][j] = sites[i].p * rate;
            sumOut += K[i][j];
          }
          K[j][j] = -sumOut;
        }
      }
    }
  } else {
    // Classic 2-site mode: (ppmA, ppmB, pA, pB, kEx or tempK + deltaG_kJmol)
    const ppmA = Number(opts?.ppmA ?? 3.0);
    const ppmB = Number(opts?.ppmB ?? 2.8);
    if (!Number.isFinite(ppmA) || !Number.isFinite(ppmB)) {
      throw new RangeError('ppmA and ppmB must be finite numbers');
    }
    let pA = Number.isFinite(opts?.pA) ? Number(opts.pA) : null;
    let pB = Number.isFinite(opts?.pB) ? Number(opts.pB) : null;
    if (pA === null && pB === null) {
      pA = 0.5;
      pB = 0.5;
    } else if (pA !== null && pB === null) {
      pB = Math.max(0, 1 - pA);
    } else if (pA === null && pB !== null) {
      pA = Math.max(0, 1 - pB);
    }
    const pSum = pA + pB;
    if (!Number.isFinite(pSum) || pSum <= 0 || pA < 0 || pB < 0) {
      throw new RangeError('pA and pB must be non-negative with positive sum');
    }
    pA /= pSum;
    pB /= pSum;

    const r2A = resolveR2(opts?.T2A ?? opts?.T2, opts?.lwHzA ?? opts?.lwHz);
    const r2B = resolveR2(opts?.T2B ?? opts?.T2, opts?.lwHzB ?? opts?.lwHz);
    sites = [
      { ppm: ppmA, p: pA, r2: r2A, T2: 1 / r2A, lwHz: r2A / Math.PI },
      { ppm: ppmB, p: pB, r2: r2B, T2: 1 / r2B, lwHz: r2B / Math.PI },
    ];

    if (kEx === null) kEx = 0;
    if (!Number.isFinite(kEx) || kEx < 0) throw new RangeError('kEx must be a non-negative finite number');

    // Detailed balance: pA * kAB = pB * kBA.
    // For symmetric pA=pB=0.5: kAB = kBA = kEx, yielding exact Gutowsky-Holm k_c = pi*|dNu|/sqrt(2).
    let kAB;
    let kBA;
    if (Number.isFinite(opts?.kAB) && opts.kAB >= 0) {
      kAB = Number(opts.kAB);
      kBA = Number.isFinite(opts?.kBA) && opts.kBA >= 0 ? Number(opts.kBA) : pB > 0 ? kAB * (pA / pB) : 0;
      kEx = 0.5 * (kAB + kBA);
    } else {
      kAB = 2 * pB * kEx;
      kBA = 2 * pA * kEx;
    }
    K = [
      [-kAB, kBA],
      [kAB, -kBA],
    ];
  }

  const N = sites.length;
  let minSitePpm = Infinity;
  let maxSitePpm = -Infinity;
  let maxLwHz = 0;
  for (const s of sites) {
    if (s.ppm < minSitePpm) minSitePpm = s.ppm;
    if (s.ppm > maxSitePpm) maxSitePpm = s.ppm;
    if (s.lwHz > maxLwHz) maxLwHz = s.lwHz;
  }
  const deltaNuHz = (maxSitePpm - minSitePpm) * bfMHz;
  const coal = coalescenceMetrics(
    deltaNuHz,
    Number.isFinite(deltaG_kJmol) && deltaG_kJmol > 0 ? deltaG_kJmol : null,
    { kappa }
  );

  // Regime classification relative to k_c
  let regime;
  if (coal.k_c <= 0) {
    regime = 'fast';
  } else if (kEx < 0.5 * coal.k_c) {
    regime = 'slow';
  } else if (kEx <= 2.0 * coal.k_c) {
    regime = 'coalescence';
  } else {
    regime = 'fast';
  }

  // Build descending ppm axis (or use caller-provided ppm array)
  let ppmGrid;
  if (opts?.ppm && typeof opts.ppm.length === 'number' && opts.ppm.length > 0) {
    ppmGrid = toFiniteFloat64(opts.ppm);
  } else {
    const nPts = Math.max(16, Math.floor(Number(opts?.nPoints) || 1024));
    let hi;
    let lo;
    const hasValidRange =
      Array.isArray(opts?.ppmRange) &&
      opts.ppmRange.length >= 2 &&
      Number.isFinite(Number(opts.ppmRange[0])) &&
      Number.isFinite(Number(opts.ppmRange[1]));
    if (hasValidRange) {
      const r0 = Number(opts.ppmRange[0]);
      const r1 = Number(opts.ppmRange[1]);
      hi = Math.max(r0, r1);
      lo = Math.min(r0, r1);
    } else {
      const span = maxSitePpm - minSitePpm;
      const pad = Math.max(0.6 * span, (25 * maxLwHz) / bfMHz, 0.2);
      hi = maxSitePpm + pad;
      lo = minSitePpm - pad;
    }
    ppmGrid = new Float64Array(nPts);
    const denom = Math.max(1, nPts - 1);
    for (let m = 0; m < nPts; m++) {
      ppmGrid[m] = hi - ((hi - lo) * m) / denom;
    }
  }

  const nPts = ppmGrid.length;
  const intensity = new Float64Array(nPts);
  const scale = TWO_PI * bfMHz;

  if (N === 1) {
    const { ppm: p0, p, r2 } = sites[0];
    const w0 = scale * p0;
    const pr2 = p * r2;
    const r2sq = r2 * r2;
    for (let m = 0; m < nPts; m++) {
      const dw = scale * ppmGrid[m] - w0;
      intensity[m] = pr2 / (r2sq + dw * dw);
    }
  } else if (N === 2) {
    // Fast exact closed-form 2x2 complex McConnell-Bloch solve with hoisted invariants:
    // M = [ [m00r + i*dw0, m01r], [m10r, m11r + i*dw1] ]
    const s0 = sites[0];
    const s1 = sites[1];
    const m00r = s0.r2 - K[0][0];
    const m11r = s1.r2 - K[1][1];
    const m01r = -K[0][1];
    const m10r = -K[1][0];
    const p0 = s0.p;
    const p1 = s1.p;
    const w0 = scale * s0.ppm;
    const w1 = scale * s1.ppm;
    const cDetR = m00r * m11r - m01r * m10r;
    const numR = (m11r - m10r) * p0 + (m00r - m01r) * p1;

    for (let m = 0; m < nPts; m++) {
      const w = scale * ppmGrid[m];
      const dw0 = w - w0;
      const dw1 = w - w1;

      const detR = cDetR - dw0 * dw1;
      const detI = m00r * dw1 + m11r * dw0;
      const detNorm = detR * detR + detI * detI;
      if (detNorm <= 1e-36) {
        intensity[m] = 0;
        continue;
      }

      const numI = dw1 * p0 + dw0 * p1;
      intensity[m] = (numR * detR + numI * detI) / detNorm;
    }
  } else if (N === 3) {
    // Exact closed-form 3x3 complex McConnell-Bloch solver exploiting real constant off-diagonals
    // (18 flops/pt, with automatic zero-alloc pivoted LU fallback on overflow/near-singularity).
    const s0 = sites[0], s1 = sites[1], s2 = sites[2];
    const a00 = s0.r2 - K[0][0], a01 = -K[0][1], a02 = -K[0][2];
    const a10 = -K[1][0], a11 = s1.r2 - K[1][1], a12 = -K[1][2];
    const a20 = -K[2][0], a21 = -K[2][1], a22 = s2.r2 - K[2][2];
    const p0 = s0.p, p1 = s1.p, p2 = s2.p;
    const w0 = scale * s0.ppm, w1 = scale * s1.ppm, w2 = scale * s2.ppm;

    // Determinant real & imaginary polynomial coefficients in (d0, d1, d2)
    const bD0 = a11 * a22 - a12 * a21;
    const bD1 = a00 * a22 - a02 * a20;
    const bD2 = a00 * a11 - a01 * a10;
    const cDR = a00 * bD0 + a01 * (a12 * a20 - a10 * a22) + a02 * (a10 * a21 - a11 * a20);

    // Numerator 1^T * adj(M) * p real & imaginary polynomial coefficients in (d0, d1, d2)
    const c0R = bD0 + (a12 * a20 - a10 * a22) + (a10 * a21 - a11 * a20);
    const c1R = (a02 * a21 - a01 * a22) + bD1 + (a01 * a20 - a00 * a21);
    const c2R = (a01 * a12 - a02 * a11) + (a02 * a10 - a00 * a12) + bD2;
    const cNR = p0 * c0R + p1 * c1R + p2 * c2R;
    const bN0 = p1 * (a22 - a21) + p2 * (a11 - a12);
    const bN1 = p0 * (a22 - a20) + p2 * (a00 - a02);
    const bN2 = p0 * (a11 - a10) + p1 * (a00 - a01);

    // Lazy scratch buffers only if fallback is ever triggered
    let fb = null;
    for (let m = 0; m < nPts; m++) {
      const w = scale * ppmGrid[m];
      const d0 = w - w0;
      const d1 = w - w1;
      const d2 = w - w2;
      const d01 = d0 * d1;
      const d02 = d0 * d2;
      const d12 = d1 * d2;

      const detR = cDR - a00 * d12 - a11 * d02 - a22 * d01;
      const detI = bD0 * d0 + bD1 * d1 + bD2 * d2 - d01 * d2;
      const detNorm = detR * detR + detI * detI;
      if (detNorm > 1e-36 && detNorm < 1e290) {
        const numR = cNR - p0 * d12 - p1 * d02 - p2 * d01;
        const numI = bN0 * d0 + bN1 * d1 + bN2 * d2;
        intensity[m] = (numR * detR + numI * detI) / detNorm;
      } else {
        if (!fb) {
          fb = {
            Ar: Float64Array.of(a00, a01, a02, a10, a11, a12, a20, a21, a22),
            mr: new Float64Array(9),
            mi: new Float64Array(9),
            rr: new Float64Array(3),
            ri: new Float64Array(3),
            xr: new Float64Array(3),
            xi: new Float64Array(3),
            br: Float64Array.of(p0, p1, p2),
          };
        }
        fb.mr.set(fb.Ar);
        fb.mi.fill(0);
        fb.mi[0] = d0;
        fb.mi[4] = d1;
        fb.mi[8] = d2;
        fb.rr.set(fb.br);
        fb.ri.fill(0);
        const val = solveComplexFlatInPlace(fb.mr, fb.mi, fb.rr, fb.ri, fb.xr, fb.xi, 3);
        intensity[m] = val === val ? val : 0;
      }
    }
  } else {
    // General N-site exact complex matrix solve with zero per-point allocations
    const ArFlat = new Float64Array(N * N);
    for (let r = 0; r < N; r++) {
      const rowOff = r * N;
      for (let c = 0; c < N; c++) ArFlat[rowOff + c] = (r === c ? sites[r].r2 : 0) - K[r][c];
    }
    const mr = new Float64Array(N * N);
    const mi = new Float64Array(N * N);
    const br = Float64Array.from(sites, s => s.p);
    const rr = new Float64Array(N);
    const ri = new Float64Array(N);
    const xr = new Float64Array(N);
    const xi = new Float64Array(N);
    const wSite = Float64Array.from(sites, s => scale * s.ppm);

    for (let m = 0; m < nPts; m++) {
      const w = scale * ppmGrid[m];
      mr.set(ArFlat);
      mi.fill(0);
      for (let j = 0; j < N; j++) mi[j * N + j] = w - wSite[j];
      rr.set(br);
      ri.fill(0);
      const val = solveComplexFlatInPlace(mr, mi, rr, ri, xr, xi, N);
      intensity[m] = val === val ? val : 0;
    }
  }

  if (opts?.normalize) {
    let mx = 0;
    for (let i = 0; i < nPts; i++) if (intensity[i] > mx) mx = intensity[i];
    if (mx > 1e-30) {
      const inv = 1 / mx;
      for (let i = 0; i < nPts; i++) intensity[i] *= inv;
    }
  }

  return {
    ppm: ppmGrid,
    intensity,
    kEx,
    tempK,
    tempC: tempK !== null ? tempK - 273.15 : null,
    deltaG_kJmol,
    bfMHz,
    sites: sites.map(({ ppm, p, T2, lwHz, label }) => (label !== undefined ? { ppm, p, T2, lwHz, label } : { ppm, p, T2, lwHz })),
    exchangeMatrix: K,
    coalescence: {
      deltaNuHz: coal.deltaNuHz,
      k_c: coal.k_c,
      T_c_K: coal.T_c_K,
      T_c_C: coal.T_c_C,
      regime,
    },
    provenance: {
      simulated: true,
      method: 'McConnell-Bloch',
    },
  };
}

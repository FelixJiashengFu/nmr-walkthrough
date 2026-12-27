// Zero-dependency vendor binary NMR importers (Bruker TopSpin 1r/fid/acqus/procs,
// Varian/Agilent fid/procpar, JEOL Delta .jdf), cheminfo/NMRium .nmrium JSON importer,
// and live NP-MRD & PubChem PUG-REST connectors (MIT).
//
// Browser-safe by design: zero top-level Node built-in imports and pure standard Web APIs.
// All binary parsing uses ArrayBuffer / DataView / TypedArrays / TextDecoder.
// Optional Node.js filesystem helper at the bottom uses a lazy dynamic import only when invoked.
import { parseMolfileV2000 } from './layout.mjs';

// ---------- Browser-Safe Utilities (DataView, Base64, Pure-JS SHA-256, LTTB) ----------

const UTF8_DECODER = new TextDecoder('utf-8');
const UTF8_ENCODER = new TextEncoder();
const HOST_LITTLE_ENDIAN = new Uint8Array(new Uint16Array([0x00ff]).buffer)[0] === 0xff;

function toBinaryView(input, label = 'buffer') {
  if (input instanceof ArrayBuffer) {
    return { view: new DataView(input), bytes: new Uint8Array(input) };
  }
  if (ArrayBuffer.isView(input)) {
    return {
      view: new DataView(input.buffer, input.byteOffset, input.byteLength),
      bytes: new Uint8Array(input.buffer, input.byteOffset, input.byteLength),
    };
  }
  throw new TypeError(`${label} must be an ArrayBuffer or ArrayBufferView`);
}

function readAsciiString(bytes, offset, length) {
  const end = Math.min(bytes.length, offset + length);
  let out = '';
  for (let i = offset; i < end; i++) {
    const c = bytes[i];
    if (c === 0) break;
    out += String.fromCharCode(c);
  }
  return out.trim();
}

function uint8ToBase64(bytes) {
  if (typeof btoa === 'function') {
    let bin = '';
    const chunk = 0x8000;
    for (let i = 0; i < bytes.length; i += chunk) {
      bin += String.fromCharCode(...bytes.subarray(i, i + chunk));
    }
    return btoa(bin);
  }
  const alphabet = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/';
  let out = '';
  for (let i = 0; i < bytes.length; i += 3) {
    const a = bytes[i];
    const b = i + 1 < bytes.length ? bytes[i + 1] : 0;
    const c = i + 2 < bytes.length ? bytes[i + 2] : 0;
    const triple = (a << 16) | (b << 8) | c;
    out += alphabet[(triple >> 18) & 63];
    out += alphabet[(triple >> 12) & 63];
    out += i + 1 < bytes.length ? alphabet[(triple >> 6) & 63] : '=';
    out += i + 2 < bytes.length ? alphabet[triple & 63] : '=';
  }
  return out;
}

// Pure-JS FIPS 180-4 SHA-256 (synchronous, identical in browsers and Node.js).
// Zero-copy streaming over full 64-byte blocks with reusable W schedule & tail scratch buffers.
const SHA256_K = new Int32Array([
  0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
  0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
  0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
  0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
  0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
  0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
  0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
  0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
]);
const SHA256_W = new Int32Array(64);
const SHA256_ST = new Int32Array(8);
const SHA256_TAIL = new Uint8Array(128);
const HEX_BYTES = new Array(256);
for (let i = 0; i < 256; i++) HEX_BYTES[i] = i.toString(16).padStart(2, '0');

function hex32(v) {
  return HEX_BYTES[(v >>> 24) & 0xff] + HEX_BYTES[(v >>> 16) & 0xff] + HEX_BYTES[(v >>> 8) & 0xff] + HEX_BYTES[v & 0xff];
}

function sha256CompressBlocks(bytes, end) {
  let h0 = SHA256_ST[0];
  let h1 = SHA256_ST[1];
  let h2 = SHA256_ST[2];
  let h3 = SHA256_ST[3];
  let h4 = SHA256_ST[4];
  let h5 = SHA256_ST[5];
  let h6 = SHA256_ST[6];
  let h7 = SHA256_ST[7];
  const w = SHA256_W;
  const K = SHA256_K;

  for (let off = 0; off < end; off += 64) {
    w[0] = (bytes[off] << 24) | (bytes[off + 1] << 16) | (bytes[off + 2] << 8) | bytes[off + 3];
    w[1] = (bytes[off + 4] << 24) | (bytes[off + 5] << 16) | (bytes[off + 6] << 8) | bytes[off + 7];
    w[2] = (bytes[off + 8] << 24) | (bytes[off + 9] << 16) | (bytes[off + 10] << 8) | bytes[off + 11];
    w[3] = (bytes[off + 12] << 24) | (bytes[off + 13] << 16) | (bytes[off + 14] << 8) | bytes[off + 15];
    w[4] = (bytes[off + 16] << 24) | (bytes[off + 17] << 16) | (bytes[off + 18] << 8) | bytes[off + 19];
    w[5] = (bytes[off + 20] << 24) | (bytes[off + 21] << 16) | (bytes[off + 22] << 8) | bytes[off + 23];
    w[6] = (bytes[off + 24] << 24) | (bytes[off + 25] << 16) | (bytes[off + 26] << 8) | bytes[off + 27];
    w[7] = (bytes[off + 28] << 24) | (bytes[off + 29] << 16) | (bytes[off + 30] << 8) | bytes[off + 31];
    w[8] = (bytes[off + 32] << 24) | (bytes[off + 33] << 16) | (bytes[off + 34] << 8) | bytes[off + 35];
    w[9] = (bytes[off + 36] << 24) | (bytes[off + 37] << 16) | (bytes[off + 38] << 8) | bytes[off + 39];
    w[10] = (bytes[off + 40] << 24) | (bytes[off + 41] << 16) | (bytes[off + 42] << 8) | bytes[off + 43];
    w[11] = (bytes[off + 44] << 24) | (bytes[off + 45] << 16) | (bytes[off + 46] << 8) | bytes[off + 47];
    w[12] = (bytes[off + 48] << 24) | (bytes[off + 49] << 16) | (bytes[off + 50] << 8) | bytes[off + 51];
    w[13] = (bytes[off + 52] << 24) | (bytes[off + 53] << 16) | (bytes[off + 54] << 8) | bytes[off + 55];
    w[14] = (bytes[off + 56] << 24) | (bytes[off + 57] << 16) | (bytes[off + 58] << 8) | bytes[off + 59];
    w[15] = (bytes[off + 60] << 24) | (bytes[off + 61] << 16) | (bytes[off + 62] << 8) | bytes[off + 63];

    for (let i = 16; i < 64; i += 4) {
      let x = w[i - 15], y = w[i - 2];
      w[i] = (((w[i - 16] + (((x >>> 7) | (x << 25)) ^ ((x >>> 18) | (x << 14)) ^ (x >>> 3))) | 0) + ((w[i - 7] + (((y >>> 17) | (y << 15)) ^ ((y >>> 19) | (y << 13)) ^ (y >>> 10))) | 0)) | 0;
      x = w[i - 14]; y = w[i - 1];
      w[i + 1] = (((w[i - 15] + (((x >>> 7) | (x << 25)) ^ ((x >>> 18) | (x << 14)) ^ (x >>> 3))) | 0) + ((w[i - 6] + (((y >>> 17) | (y << 15)) ^ ((y >>> 19) | (y << 13)) ^ (y >>> 10))) | 0)) | 0;
      x = w[i - 13]; y = w[i];
      w[i + 2] = (((w[i - 14] + (((x >>> 7) | (x << 25)) ^ ((x >>> 18) | (x << 14)) ^ (x >>> 3))) | 0) + ((w[i - 5] + (((y >>> 17) | (y << 15)) ^ ((y >>> 19) | (y << 13)) ^ (y >>> 10))) | 0)) | 0;
      x = w[i - 12]; y = w[i + 1];
      w[i + 3] = (((w[i - 13] + (((x >>> 7) | (x << 25)) ^ ((x >>> 18) | (x << 14)) ^ (x >>> 3))) | 0) + ((w[i - 4] + (((y >>> 17) | (y << 15)) ^ ((y >>> 19) | (y << 13)) ^ (y >>> 10))) | 0)) | 0;
    }

    let a = h0, b = h1, c = h2, d = h3, e = h4, f = h5, g = h6, h = h7;
    for (let i = 0; i < 64; i += 8) {
      let t1;
      t1 = ((((h + (((e >>> 6) | (e << 26)) ^ ((e >>> 11) | (e << 21)) ^ ((e >>> 25) | (e << 7)))) | 0) + (((g ^ (e & (f ^ g))) + K[i]) | 0)) | 0) + w[i] | 0;
      d = (d + t1) | 0; h = (t1 + (((((a >>> 2) | (a << 30)) ^ ((a >>> 13) | (a << 19)) ^ ((a >>> 22) | (a << 10))) + ((a & b) | (c & (a | b)))) | 0)) | 0;

      t1 = ((((g + (((d >>> 6) | (d << 26)) ^ ((d >>> 11) | (d << 21)) ^ ((d >>> 25) | (d << 7)))) | 0) + (((f ^ (d & (e ^ f))) + K[i + 1]) | 0)) | 0) + w[i + 1] | 0;
      c = (c + t1) | 0; g = (t1 + (((((h >>> 2) | (h << 30)) ^ ((h >>> 13) | (h << 19)) ^ ((h >>> 22) | (h << 10))) + ((h & a) | (b & (h | a)))) | 0)) | 0;

      t1 = ((((f + (((c >>> 6) | (c << 26)) ^ ((c >>> 11) | (c << 21)) ^ ((c >>> 25) | (c << 7)))) | 0) + (((e ^ (c & (d ^ e))) + K[i + 2]) | 0)) | 0) + w[i + 2] | 0;
      b = (b + t1) | 0; f = (t1 + (((((g >>> 2) | (g << 30)) ^ ((g >>> 13) | (g << 19)) ^ ((g >>> 22) | (g << 10))) + ((g & h) | (a & (g | h)))) | 0)) | 0;

      t1 = ((((e + (((b >>> 6) | (b << 26)) ^ ((b >>> 11) | (b << 21)) ^ ((b >>> 25) | (b << 7)))) | 0) + (((d ^ (b & (c ^ d))) + K[i + 3]) | 0)) | 0) + w[i + 3] | 0;
      a = (a + t1) | 0; e = (t1 + (((((f >>> 2) | (f << 30)) ^ ((f >>> 13) | (f << 19)) ^ ((f >>> 22) | (f << 10))) + ((f & g) | (h & (f | g)))) | 0)) | 0;

      t1 = ((((d + (((a >>> 6) | (a << 26)) ^ ((a >>> 11) | (a << 21)) ^ ((a >>> 25) | (a << 7)))) | 0) + (((c ^ (a & (b ^ c))) + K[i + 4]) | 0)) | 0) + w[i + 4] | 0;
      h = (h + t1) | 0; d = (t1 + (((((e >>> 2) | (e << 30)) ^ ((e >>> 13) | (e << 19)) ^ ((e >>> 22) | (e << 10))) + ((e & f) | (g & (e | f)))) | 0)) | 0;

      t1 = ((((c + (((h >>> 6) | (h << 26)) ^ ((h >>> 11) | (h << 21)) ^ ((h >>> 25) | (h << 7)))) | 0) + (((b ^ (h & (a ^ b))) + K[i + 5]) | 0)) | 0) + w[i + 5] | 0;
      g = (g + t1) | 0; c = (t1 + (((((d >>> 2) | (d << 30)) ^ ((d >>> 13) | (d << 19)) ^ ((d >>> 22) | (d << 10))) + ((d & e) | (f & (d | e)))) | 0)) | 0;

      t1 = ((((b + (((g >>> 6) | (g << 26)) ^ ((g >>> 11) | (g << 21)) ^ ((g >>> 25) | (g << 7)))) | 0) + (((a ^ (g & (h ^ a))) + K[i + 6]) | 0)) | 0) + w[i + 6] | 0;
      f = (f + t1) | 0; b = (t1 + (((((c >>> 2) | (c << 30)) ^ ((c >>> 13) | (c << 19)) ^ ((c >>> 22) | (c << 10))) + ((c & d) | (e & (c | d)))) | 0)) | 0;

      t1 = ((((a + (((f >>> 6) | (f << 26)) ^ ((f >>> 11) | (f << 21)) ^ ((f >>> 25) | (f << 7)))) | 0) + (((h ^ (f & (g ^ h))) + K[i + 7]) | 0)) | 0) + w[i + 7] | 0;
      e = (e + t1) | 0; a = (t1 + (((((b >>> 2) | (b << 30)) ^ ((b >>> 13) | (b << 19)) ^ ((b >>> 22) | (b << 10))) + ((b & c) | (d & (b | c)))) | 0)) | 0;
    }
    h0 = (h0 + a) | 0; h1 = (h1 + b) | 0; h2 = (h2 + c) | 0; h3 = (h3 + d) | 0;
    h4 = (h4 + e) | 0; h5 = (h5 + f) | 0; h6 = (h6 + g) | 0; h7 = (h7 + h) | 0;
  }

  SHA256_ST[0] = h0; SHA256_ST[1] = h1; SHA256_ST[2] = h2; SHA256_ST[3] = h3;
  SHA256_ST[4] = h4; SHA256_ST[5] = h5; SHA256_ST[6] = h6; SHA256_ST[7] = h7;
}

export function sha256Hex(input) {
  let bytes;
  if (typeof input === 'string') {
    bytes = UTF8_ENCODER.encode(input);
  } else if (input instanceof ArrayBuffer) {
    bytes = new Uint8Array(input);
  } else if (ArrayBuffer.isView(input)) {
    bytes = new Uint8Array(input.buffer, input.byteOffset, input.byteLength);
  } else {
    bytes = UTF8_ENCODER.encode(String(input ?? ''));
  }

  SHA256_ST[0] = 0x6a09e667; SHA256_ST[1] = 0xbb67ae85; SHA256_ST[2] = 0x3c6ef372; SHA256_ST[3] = 0xa54ff53a;
  SHA256_ST[4] = 0x510e527f; SHA256_ST[5] = 0x9b05688c; SHA256_ST[6] = 0x1f83d9ab; SHA256_ST[7] = 0x5be0cd19;

  const len = bytes.length;
  const fullEnd = len - (len & 63);
  if (fullEnd > 0) sha256CompressBlocks(bytes, fullEnd);

  const rem = len - fullEnd;
  const tailLen = rem + 9 <= 64 ? 64 : 128;
  const tail = SHA256_TAIL;
  tail.fill(0, 0, tailLen);
  for (let i = 0; i < rem; i++) tail[i] = bytes[fullEnd + i];
  tail[rem] = 0x80;

  const bitLen = len * 8;
  const hi = Math.floor(bitLen / 0x100000000);
  const lo = bitLen >>> 0;
  tail[tailLen - 8] = (hi >>> 24) & 0xff;
  tail[tailLen - 7] = (hi >>> 16) & 0xff;
  tail[tailLen - 6] = (hi >>> 8) & 0xff;
  tail[tailLen - 5] = hi & 0xff;
  tail[tailLen - 4] = (lo >>> 24) & 0xff;
  tail[tailLen - 3] = (lo >>> 16) & 0xff;
  tail[tailLen - 2] = (lo >>> 8) & 0xff;
  tail[tailLen - 1] = lo & 0xff;

  sha256CompressBlocks(tail, tailLen);

  return (
    hex32(SHA256_ST[0]) + hex32(SHA256_ST[1]) + hex32(SHA256_ST[2]) + hex32(SHA256_ST[3]) +
    hex32(SHA256_ST[4]) + hex32(SHA256_ST[5]) + hex32(SHA256_ST[6]) + hex32(SHA256_ST[7])
  );
}

function sha256Digest(input) {
  return 'sha256:' + sha256Hex(input);
}

// Browser-safe LTTB trace compression producing the exact `q16` schema used by nmr-walkthrough.
function compressTraceLTTBBrowser(xs, ys, threshold = 900) {
  const n = Math.min(xs.length, ys.length);
  if (n === 0) return { xHi: 0, xLo: 0, yMin: 0, yMax: 1, n: 0, q16: '' };

  let px = new Float64Array(n);
  let py = new Float64Array(n);
  let count = 0;
  let descending = true;
  let prevX = Infinity;
  for (let i = 0; i < n; i++) {
    const x = Number(xs[i]);
    const y = Number(ys[i]);
    if (Number.isFinite(x) && Number.isFinite(y)) {
      if (x > prevX) descending = false;
      prevX = x;
      px[count] = x;
      py[count] = y;
      count++;
    }
  }
  if (count === 0) return { xHi: 0, xLo: 0, yMin: 0, yMax: 1, n: 0, q16: '' };

  if (!descending) {
    const idx = new Int32Array(count);
    for (let i = 0; i < count; i++) idx[i] = i;
    idx.sort((a, b) => px[b] - px[a]);
    const sx = new Float64Array(count);
    const sy = new Float64Array(count);
    for (let i = 0; i < count; i++) {
      const k = idx[i];
      sx[i] = px[k];
      sy[i] = py[k];
    }
    px = sx;
    py = sy;
  }

  let outX, outY, outLen;
  if (count <= threshold || threshold < 3) {
    outX = px;
    outY = py;
    outLen = count;
  } else {
    outX = new Float64Array(threshold);
    outY = new Float64Array(threshold);
    outX[0] = px[0];
    outY[0] = py[0];
    const every = (count - 2) / (threshold - 2);
    let a = 0;
    for (let i = 0; i < threshold - 2; i++) {
      const avgStart = Math.floor((i + 1) * every) + 1;
      const avgEnd = Math.min(Math.floor((i + 2) * every) + 1, count);
      let avgX = 0, avgY = 0;
      for (let j = avgStart; j < avgEnd; j++) {
        avgX += px[j];
        avgY += py[j];
      }
      const avgLen = Math.max(1, avgEnd - avgStart);
      avgX /= avgLen;
      avgY /= avgLen;

      const rangeOffs = Math.floor(i * every) + 1;
      const rangeTo = Math.min(Math.floor((i + 1) * every) + 1, count - 1);
      const ax = px[a], ay = py[a];
      const dxAvg = ax - avgX;
      const dyAvg = avgY - ay;
      let maxArea = -1, nextA = rangeOffs;
      for (let j = rangeOffs; j < rangeTo; j++) {
        const area = Math.abs(dxAvg * (py[j] - ay) - (ax - px[j]) * dyAvg);
        if (area > maxArea) {
          maxArea = area;
          nextA = j;
        }
      }
      outX[i + 1] = px[nextA];
      outY[i + 1] = py[nextA];
      a = nextA;
    }
    outX[threshold - 1] = px[count - 1];
    outY[threshold - 1] = py[count - 1];
    outLen = threshold;
  }

  const xHi = outX[0];
  const xLo = outX[outLen - 1];
  let yMin = Infinity, yMax = -Infinity;
  for (let i = 0; i < outLen; i++) {
    const y = outY[i];
    if (y < yMin) yMin = y;
    if (y > yMax) yMax = y;
  }
  const invXSpan = 65535 / (xHi - xLo || 1);
  const invYSpan = 65535 / (yMax - yMin || 1);
  const raw = new Uint8Array(outLen * 4);
  if (HOST_LITTLE_ENDIAN) {
    const u16 = new Uint16Array(raw.buffer);
    for (let i = 0, j = 0; i < outLen; i++, j += 2) {
      let qx = Math.round((xHi - outX[i]) * invXSpan);
      let qy = Math.round((outY[i] - yMin) * invYSpan);
      u16[j] = qx < 0 ? 0 : qx > 65535 ? 65535 : qx;
      u16[j + 1] = qy < 0 ? 0 : qy > 65535 ? 65535 : qy;
    }
  } else {
    const dv = new DataView(raw.buffer);
    for (let i = 0; i < outLen; i++) {
      let qx = Math.round((xHi - outX[i]) * invXSpan);
      let qy = Math.round((outY[i] - yMin) * invYSpan);
      dv.setUint16(i * 4, qx < 0 ? 0 : qx > 65535 ? 65535 : qx, true);
      dv.setUint16(i * 4 + 2, qy < 0 ? 0 : qy > 65535 ? 65535 : qy, true);
    }
  }
  return {
    xHi: +xHi.toFixed(5),
    xLo: +xLo.toFixed(5),
    yMin: +yMin.toFixed(5),
    yMax: +yMax.toFixed(5),
    n: outLen,
    q16: uint8ToBase64(raw),
  };
}

function normalizeNucleus(raw) {
  const s = String(raw ?? '').replace(/[<>^\s]/g, '').trim();
  if (!s || /^off$/i.test(s)) return null;
  // Convert Varian style "H1", "C13", "F19", "P31", "N15" -> "1H", "13C", "19F", "31P", "15N"
  const mRev = s.match(/^([A-Za-z]{1,2})(\d{1,3})$/);
  if (mRev) {
    const el = mRev[1][0].toUpperCase() + mRev[1].slice(1).toLowerCase();
    return `${mRev[2]}${el}`;
  }
  const mStd = s.match(/^(\d{1,3})([A-Za-z]{1,2})$/);
  if (mStd) {
    const el = mStd[2][0].toUpperCase() + mStd[2].slice(1).toLowerCase();
    return `${mStd[1]}${el}`;
  }
  if (/^proton$/i.test(s)) return '1H';
  if (/^carbon$/i.test(s)) return '13C';
  return s;
}

function normalizeSolvent(raw) {
  const s = String(raw ?? '').replace(/[<>]/g, '').trim();
  if (!s) return null;
  const low = s.toLowerCase().replace(/[\s_]+/g, '');
  const map = {
    cdcl3: 'CDCl3',
    chloroformd: 'CDCl3',
    'chloroform-d': 'CDCl3',
    dmso: 'DMSO-d6',
    'dmso-d6': 'DMSO-d6',
    dmsod6: 'DMSO-d6',
    meod: 'CD3OD',
    cd3od: 'CD3OD',
    'methanol-d4': 'CD3OD',
    d2o: 'D2O',
    c6d6: 'C6D6',
    'benzene-d6': 'C6D6',
    acetone: 'acetone-d6',
    'acetone-d6': 'acetone-d6',
    cd3cn: 'CD3CN',
    'acetonitrile-d3': 'CD3CN',
    cd2cl2: 'CD2Cl2',
    'thf-d8': 'THF-d8',
    'toluene-d8': 'toluene-d8',
    'pyridine-d5': 'pyridine-d5',
  };
  return map[low] || s;
}

function spectrumIdForNucleus(nucleus, index = 0) {
  const base =
    nucleus === '1H'
      ? 'h1'
      : nucleus === '13C'
        ? 'c13'
        : nucleus === '19F'
          ? 'f19'
          : nucleus === '31P'
            ? 'p31'
            : String(nucleus || 's').toLowerCase().replace(/[^a-z0-9]/g, '') || 's1d';
  return index > 0 ? `${base}_${index + 1}` : base;
}

function peakPrefixForNucleus(nucleus) {
  if (nucleus === '1H') return 'h';
  if (nucleus === '13C') return 'c';
  if (nucleus === '19F') return 'f';
  if (nucleus === '31P') return 'p';
  return String(nucleus || 'p').replace(/\d+/g, '').toLowerCase() || 'p';
}

function pickLocalMaxima1D(ppm, intensity, { nucleus = '1H', thresholdRatio = 0.08, maxPeaks = 64 } = {}) {
  const n = Math.min(ppm.length, intensity.length);
  if (n < 3) return [];
  let maxAbs = 0;
  for (let i = 0; i < n; i++) {
    const v = Math.abs(intensity[i]);
    if (Number.isFinite(v) && v > maxAbs) maxAbs = v;
  }
  if (maxAbs === 0) return [];
  const thr = maxAbs * thresholdRatio;
  const pre = peakPrefixForNucleus(nucleus);
  const decimals = nucleus === '1H' ? 3 : 2;
  const peaks = [];
  for (let i = 1; i < n - 1 && peaks.length < maxPeaks; i++) {
    const y = intensity[i];
    if (!Number.isFinite(y) || !Number.isFinite(ppm[i])) continue;
    if (y > thr && y >= intensity[i - 1] && y > intensity[i + 1]) {
      peaks.push({
        id: `${pre}${peaks.length + 1}`,
        ppm: +ppm[i].toFixed(decimals),
        intensity: +(y / maxAbs).toFixed(4),
      });
    }
  }
  return peaks;
}

// ---------- 1. Bruker TopSpin Parameter Parser (acqus / procs) ----------

// Bruker digital filter group delay fallback table for legacy Avance I (DSPFVS 10, 11, 12, 13)
// when GRPDLY is absent or < 0. Standard values from Bruker TopSpin & nmrglue.
const BRUKER_GRPDLY_TABLE = {
  10: { 2: 44.75, 3: 33.5, 4: 66.625, 6: 59.0833, 8: 68.5625, 12: 60.375, 16: 69.5313, 24: 61.0208, 32: 70.0156, 48: 61.3438, 64: 70.2578, 96: 61.5052, 128: 70.3789, 192: 61.5859, 256: 70.4395, 384: 61.6263, 512: 70.4697, 768: 61.6465, 1024: 70.4849, 1536: 61.6566, 2048: 70.4924 },
  11: { 2: 46.0, 3: 36.5, 4: 48.0, 6: 50.1667, 8: 53.25, 12: 69.5, 16: 72.25, 24: 70.1667, 32: 72.75, 48: 70.5, 64: 73.0, 96: 70.6667, 128: 72.5, 192: 71.3333, 256: 72.25, 384: 71.6667, 512: 72.125, 768: 71.8333, 1024: 72.0625, 1536: 71.9167, 2048: 72.0313 },
  12: { 2: 46.311, 3: 36.53, 4: 47.87, 6: 50.229, 8: 53.289, 12: 69.551, 16: 71.6, 24: 70.184, 32: 72.138, 48: 70.528, 64: 72.348, 96: 70.7, 128: 72.524, 192: 71.333, 256: 72.25, 384: 71.667, 512: 72.125, 768: 71.833, 1024: 72.063, 1536: 71.917, 2048: 72.031 },
  13: { 2: 2.75, 3: 2.8333, 4: 2.875, 6: 2.9167, 8: 2.9375, 12: 2.9583, 16: 2.9688, 24: 2.9792, 32: 2.9844, 48: 2.9896, 64: 2.9922, 96: 2.9948 },
};

function isNumericToken(s) {
  const len = s.length;
  if (len === 0) return false;
  let i = 0;
  let c = s.charCodeAt(0);
  if (c === 43 || c === 45) {
    i = 1;
    if (i >= len) return false;
  }
  let hasDigit = false;
  while (i < len && (c = s.charCodeAt(i)) >= 48 && c <= 57) {
    hasDigit = true;
    i++;
  }
  if (i < len && s.charCodeAt(i) === 46) {
    i++;
    while (i < len && (c = s.charCodeAt(i)) >= 48 && c <= 57) {
      hasDigit = true;
      i++;
    }
  }
  if (!hasDigit) return false;
  if (i < len && (s.charCodeAt(i) === 101 || s.charCodeAt(i) === 69)) {
    i++;
    if (i < len && (s.charCodeAt(i) === 43 || s.charCodeAt(i) === 45)) i++;
    let expDigit = false;
    while (i < len && (c = s.charCodeAt(i)) >= 48 && c <= 57) {
      expDigit = true;
      i++;
    }
    if (!expDigit) return false;
  }
  return i === len;
}

function parseBrukerScalar(rawVal) {
  const s = rawVal.trim();
  const len = s.length;
  if (len === 0) return '';
  if (s.charCodeAt(0) === 60 && s.charCodeAt(len - 1) === 62) {
    return s.slice(1, len - 1).trim();
  }
  if (isNumericToken(s)) {
    const n = Number(s);
    return Number.isFinite(n) ? n : s;
  }
  return s;
}

function parseBrukerArrayHeader(rest) {
  const len = rest.length;
  if (len < 6 || rest.charCodeAt(0) !== 40) return null; // '('
  let p = 1;
  while (p < len && rest.charCodeAt(p) <= 32) p++;
  const d1 = p;
  while (p < len && rest.charCodeAt(p) >= 48 && rest.charCodeAt(p) <= 57) p++;
  if (p === d1) return null;
  while (p < len && rest.charCodeAt(p) <= 32) p++;
  if (p + 1 >= len || rest.charCodeAt(p) !== 46 || rest.charCodeAt(p + 1) !== 46) return null; // '..'
  p += 2;
  while (p < len && rest.charCodeAt(p) <= 32) p++;
  const d2 = p;
  while (p < len && rest.charCodeAt(p) >= 48 && rest.charCodeAt(p) <= 57) p++;
  if (p === d2) return null;
  while (p < len && rest.charCodeAt(p) <= 32) p++;
  if (p >= len || rest.charCodeAt(p) !== 41) return null; // ')'
  return rest.slice(p + 1);
}

function parseBrukerArrayTokens(body) {
  const tokens = [];
  const len = body.length;
  let i = 0;
  while (i < len) {
    while (i < len && body.charCodeAt(i) <= 32) i++;
    if (i >= len) break;
    if (body.charCodeAt(i) === 60) {
      const close = body.indexOf('>', i + 1);
      if (close >= 0) {
        tokens.push(body.slice(i + 1, close).trim());
        i = close + 1;
        continue;
      }
    }
    const start = i;
    while (i < len && body.charCodeAt(i) > 32) i++;
    const tok = body.slice(start, i);
    if (isNumericToken(tok)) {
      const n = Number(tok);
      tokens.push(Number.isFinite(n) ? n : tok);
    } else {
      tokens.push(tok);
    }
  }
  return tokens;
}

const UNSAFE_KEYS = new Set(['__proto__', 'constructor', 'prototype']);

function isSafeKey(k) {
  return typeof k === 'string' && k.length > 0 && !UNSAFE_KEYS.has(k);
}

/**
 * Parse Bruker JCAMP-DX-like `acqus` / `procs` parameter files (single-pass scanner).
 * Extracts all `##$KEY=` parameters (scalars, `<strings>`, multi-line arrays) and `##HEADER=` entries.
 */
export function parseBrukerParams(text) {
  if (text && typeof text === 'object' && !ArrayBuffer.isView(text) && !(text instanceof ArrayBuffer)) {
    return text;
  }
  const raw =
    text instanceof ArrayBuffer || ArrayBuffer.isView(text)
      ? UTF8_DECODER.decode(toBinaryView(text, 'bruker params').bytes)
      : String(text ?? '');
  const len = raw.length;
  const params = {};
  const headers = {};

  let pos = 0;
  while (pos < len) {
    let nl = raw.indexOf('\n', pos);
    const nextPos = nl < 0 ? len : nl + 1;
    let end = nl < 0 ? len : nl;
    if (end > pos && raw.charCodeAt(end - 1) === 13) end--;

    // Fast skip non-## lines without slicing
    if (end - pos < 3 || raw.charCodeAt(pos) !== 35 || raw.charCodeAt(pos + 1) !== 35) {
      pos = nextPos;
      continue;
    }
    const eq = raw.indexOf('=', pos + 2);
    if (eq < 0 || eq >= end) {
      pos = nextPos;
      continue;
    }

    const rawKey = raw.slice(pos + 2, eq).trim();
    const rest = raw.slice(eq + 1, end).trim();
    const isParam = rawKey.charCodeAt(0) === 36; // '$'
    const key = isParam ? rawKey.slice(1).trim() : rawKey;
    pos = nextPos;

    // Check for Bruker array syntax: `(0..N)` followed by continuation lines.
    const arrRest = isParam ? parseBrukerArrayHeader(rest) : null;
    if (arrRest !== null) {
      let body = arrRest;
      while (pos < len) {
        let cNl = raw.indexOf('\n', pos);
        const cNext = cNl < 0 ? len : cNl + 1;
        let cEnd = cNl < 0 ? len : cNl;
        if (cEnd > pos && raw.charCodeAt(cEnd - 1) === 13) cEnd--;
        const c0 = pos < cEnd ? raw.charCodeAt(pos) : 0;
        const c1 = pos + 1 < cEnd ? raw.charCodeAt(pos + 1) : 0;
        if ((c0 === 35 && c1 === 35) || (c0 === 36 && c1 === 36)) break; // '##' or '$$'
        if (cEnd > pos) body += ' ' + raw.slice(pos, cEnd);
        pos = cNext;
      }
      if (isSafeKey(key)) params[key] = parseBrukerArrayTokens(body);
      continue;
    }

    // Collect multi-line continuation (e.g., long angle-bracketed strings) if any.
    let val = rest;
    while (pos < len) {
      let cNl = raw.indexOf('\n', pos);
      const cNext = cNl < 0 ? len : cNl + 1;
      let cEnd = cNl < 0 ? len : cNl;
      if (cEnd > pos && raw.charCodeAt(cEnd - 1) === 13) cEnd--;
      const c0 = pos < cEnd ? raw.charCodeAt(pos) : 0;
      const c1 = pos + 1 < cEnd ? raw.charCodeAt(pos + 1) : 0;
      if ((c0 === 35 && c1 === 35) || (c0 === 36 && c1 === 36)) break;
      if (cEnd > pos) {
        const trimmed = raw.slice(pos, cEnd).trim();
        if (trimmed) val += ' ' + trimmed;
      }
      pos = cNext;
    }

    if (isParam) {
      if (isSafeKey(key)) params[key] = parseBrukerScalar(val);
    } else {
      const cleaned = parseBrukerScalar(val);
      if (isSafeKey(key)) headers[key] = cleaned;
      if (key === 'TITLE' && params.TITLE === undefined) {
        params.TITLE = cleaned;
      }
    }
  }

  return {
    ...params,
    _headers: headers,
  };
}

function resolveBrukerGrpdly(acqus) {
  if (Number.isFinite(acqus.GRPDLY) && acqus.GRPDLY >= 0) {
    return acqus.GRPDLY;
  }
  const dspfvs = acqus.DSPFVS;
  const decim = acqus.DECIM;
  if (Number.isFinite(dspfvs) && Number.isFinite(decim)) {
    const val = BRUKER_GRPDLY_TABLE[dspfvs]?.[decim];
    if (Number.isFinite(val)) return val;
  }
  return 0;
}

// ---------- 2. Bruker 1D Processed (`1r`) Binary Parser ----------

/**
 * Parse a Bruker TopSpin 1D processed real spectrum (`1r`) binary buffer.
 * Supports `BYTORDP` (0 = little-endian, 1 = big-endian), `DTYPP` (0 = int32, 2 = float64, 1 = float32),
 * `NC_proc` power-of-2 scaling (`val * 2^NC_proc`), and computes the exact ppm axis from
 * `OFFSET`, `SW_p`/`SF`, and `SI`.
 */
export function parseBruker1r(buffer, procsTextOrObj, acqusTextOrObj = null) {
  const { view, bytes } = toBinaryView(buffer, 'Bruker 1r buffer');
  if (view.byteLength === 0) {
    throw new RangeError('Bruker 1r buffer is empty');
  }
  const procs = parseBrukerParams(procsTextOrObj || {});
  const acqus = acqusTextOrObj ? parseBrukerParams(acqusTextOrObj) : {};

  const bytordp = Number.isFinite(procs.BYTORDP) ? procs.BYTORDP : 0;
  const littleEndian = bytordp === 0;
  const dtypp = Number.isFinite(procs.DTYPP) ? procs.DTYPP : 0;
  const bytesPerPoint = dtypp === 2 ? 8 : 4;
  const dataType = dtypp === 2 ? 'float64' : dtypp === 1 ? 'float32' : 'int32';

  const availablePoints = Math.floor(view.byteLength / bytesPerPoint);
  if (availablePoints === 0) {
    throw new RangeError(
      `Bruker 1r buffer (${view.byteLength} bytes) is smaller than one ${dataType} sample (${bytesPerPoint} bytes)`
    );
  }

  const declaredSI = Number.isFinite(procs.SI) && procs.SI > 0 ? Math.floor(procs.SI) : availablePoints;
  const nPoints = Math.min(declaredSI, availablePoints);
  const warnings = [];
  if (declaredSI > availablePoints) {
    warnings.push(`Declared SI=${declaredSI} exceeds available points (${availablePoints}); truncated to ${nPoints}`);
  }

  const ncProc = Number.isFinite(procs.NC_proc) ? procs.NC_proc : 0;
  const scale = Math.pow(2, ncProc);
  if (!Number.isFinite(scale) || (ncProc !== 0 && scale === 0)) {
    throw new RangeError(`Invalid Bruker NC_proc scaling exponent: ${procs.NC_proc}`);
  }

  const intensity = new Float64Array(nPoints);
  const absOffset = view.byteOffset;
  if (littleEndian === HOST_LITTLE_ENDIAN && (absOffset & (bytesPerPoint - 1)) === 0) {
    if (dtypp === 2) {
      const src = new Float64Array(view.buffer, absOffset, nPoints);
      if (scale === 1) intensity.set(src);
      else for (let i = 0; i < nPoints; i++) intensity[i] = src[i] * scale;
    } else if (dtypp === 1) {
      const src = new Float32Array(view.buffer, absOffset, nPoints);
      if (scale === 1) intensity.set(src);
      else for (let i = 0; i < nPoints; i++) intensity[i] = src[i] * scale;
    } else {
      const src = new Int32Array(view.buffer, absOffset, nPoints);
      if (scale === 1) intensity.set(src);
      else for (let i = 0; i < nPoints; i++) intensity[i] = src[i] * scale;
    }
  } else if (dtypp === 2) {
    if (scale === 1) {
      for (let i = 0, off = 0; i < nPoints; i++, off += 8) intensity[i] = view.getFloat64(off, littleEndian);
    } else {
      for (let i = 0, off = 0; i < nPoints; i++, off += 8) intensity[i] = view.getFloat64(off, littleEndian) * scale;
    }
  } else if (dtypp === 1) {
    if (scale === 1) {
      for (let i = 0, off = 0; i < nPoints; i++, off += 4) intensity[i] = view.getFloat32(off, littleEndian);
    } else {
      for (let i = 0, off = 0; i < nPoints; i++, off += 4) intensity[i] = view.getFloat32(off, littleEndian) * scale;
    }
  } else {
    if (scale === 1) {
      for (let i = 0, off = 0; i < nPoints; i++, off += 4) intensity[i] = view.getInt32(off, littleEndian);
    } else {
      for (let i = 0, off = 0; i < nPoints; i++, off += 4) intensity[i] = view.getInt32(off, littleEndian) * scale;
    }
  }

  // Resolve spectrometer frequency (SF), spectral width in ppm (SW_p / SF), and OFFSET (ppm of index 0).
  const sf =
    (Number.isFinite(procs.SF) && procs.SF > 0 ? procs.SF : null) ??
    (Number.isFinite(acqus.BF1) && acqus.BF1 > 0 ? acqus.BF1 : null) ??
    (Number.isFinite(acqus.SFO1) && acqus.SFO1 > 0 ? acqus.SFO1 : null);

  const swHz =
    (Number.isFinite(procs.SW_p) && procs.SW_p > 0 ? procs.SW_p : null) ??
    (Number.isFinite(acqus.SW_h) && acqus.SW_h > 0 ? acqus.SW_h : null) ??
    (Number.isFinite(acqus.SWH) && acqus.SWH > 0 ? acqus.SWH : null);

  let swPpm = null;
  if (swHz !== null && sf !== null) {
    swPpm = swHz / sf;
  } else if (Number.isFinite(acqus.SW) && acqus.SW > 0) {
    swPpm = acqus.SW;
  } else {
    swPpm = 10;
    warnings.push('Neither SW_p/SF nor acqus.SW provided; defaulted spectral width to 10 ppm');
  }

  let offsetPpm;
  if (Number.isFinite(procs.OFFSET)) {
    offsetPpm = procs.OFFSET;
  } else if (Number.isFinite(acqus.O1P)) {
    offsetPpm = acqus.O1P + swPpm / 2;
  } else if (Number.isFinite(acqus.O1) && sf) {
    offsetPpm = acqus.O1 / sf + swPpm / 2;
  } else if (Number.isFinite(acqus.SFO1) && Number.isFinite(acqus.BF1) && acqus.BF1 > 0) {
    offsetPpm = ((acqus.SFO1 - acqus.BF1) / acqus.BF1) * 1e6 + swPpm / 2;
  } else {
    offsetPpm = swPpm;
    warnings.push('procs.OFFSET not provided; estimated leftmost shift from spectral width');
  }

  // Exact Bruker TopSpin ppm axis: point 0 = OFFSET, point SI-1 = OFFSET - SW_p / SF.
  const ppm = new Float64Array(nPoints);
  if (nPoints === 1) {
    ppm[0] = offsetPpm;
  } else {
    const step = swPpm / (nPoints - 1);
    for (let i = 0; i < nPoints; i++) {
      ppm[i] = offsetPpm - i * step;
    }
  }

  const nucleus = normalizeNucleus(acqus.NUC1 || procs.NUC1) || '1H';
  const solvent = normalizeSolvent(acqus.SOLVENT || procs.SOLVENT);
  const title = procs.TITLE || acqus.TITLE || `Bruker 1r (${nucleus})`;
  const ppmHi = ppm[0];
  const ppmLo = ppm[nPoints - 1];

  const source = {
    id: 'bruker_1r',
    label: String(title),
    covers: `Bruker TopSpin 1r (${nucleus}${sf ? `, ${+sf.toFixed(2)} MHz` : ''}${solvent ? `, ${solvent}` : ''}, SI=${nPoints}, NC_proc=${ncProc}, ${ppmHi.toFixed(3)} to ${ppmLo.toFixed(3)} ppm)`,
    digest: sha256Digest(bytes),
    format: 'bruker-1r',
  };

  return {
    format: 'bruker-1r',
    nucleus,
    mhz: sf,
    sf,
    swHz,
    swPpm,
    offset: offsetPpm,
    si: nPoints,
    ncProc,
    scale,
    endian: littleEndian ? 'little' : 'big',
    dataType,
    solvent,
    title: String(title),
    ppm,
    intensity,
    range: [ppmHi, ppmLo],
    procs,
    acqus,
    warnings,
    source,
  };
}

// ---------- 3. Bruker Raw 1D FID (`fid`) Binary Parser ----------

/**
 * Parse a Bruker TopSpin raw time-domain 1D `fid` binary buffer.
 * Supports `BYTORDA` (0 = little-endian, 1 = big-endian), `DTYPA` (0 = int32, 2 = float64, 1 = float32),
 * extracts interleaved complex `{ re, im }` Float64Arrays, digital filter `grpdly`,
 * `swHz`, `sfo1`, `o1p`, `solvent`, `nucleus`.
 */
export function parseBrukerFID(buffer, acqusTextOrObj) {
  const { view, bytes } = toBinaryView(buffer, 'Bruker fid buffer');
  if (view.byteLength === 0) {
    throw new RangeError('Bruker fid buffer is empty');
  }
  const acqus = parseBrukerParams(acqusTextOrObj || {});

  const bytorda = Number.isFinite(acqus.BYTORDA) ? acqus.BYTORDA : 0;
  const littleEndian = bytorda === 0;
  const dtypa = Number.isFinite(acqus.DTYPA) ? acqus.DTYPA : 0;
  const bytesPerSample = dtypa === 2 ? 8 : 4;
  const dataType = dtypa === 2 ? 'float64' : dtypa === 1 ? 'float32' : 'int32';

  const availableSamples = Math.floor(view.byteLength / bytesPerSample);
  const availableComplex = Math.floor(availableSamples / 2);
  if (availableComplex === 0) {
    throw new RangeError(
      `Bruker fid buffer (${view.byteLength} bytes) is too short for a complex ${dataType} pair (${bytesPerSample * 2} bytes)`
    );
  }

  const declaredTD = Number.isFinite(acqus.TD) && acqus.TD >= 2 ? Math.floor(acqus.TD) : availableComplex * 2;
  const nComplex = Math.min(Math.floor(declaredTD / 2), availableComplex);
  const warnings = [];
  if (Math.floor(declaredTD / 2) > availableComplex) {
    warnings.push(`Declared TD=${declaredTD} (${Math.floor(declaredTD / 2)} complex pts) exceeds buffer (${availableComplex} complex pts)`);
  }

  const nc = Number.isFinite(acqus.NC) ? acqus.NC : 0;
  const scale = Math.pow(2, nc);
  if (!Number.isFinite(scale) || (nc !== 0 && scale === 0)) {
    throw new RangeError(`Invalid Bruker NC scaling exponent: ${acqus.NC}`);
  }
  const re = new Float64Array(nComplex);
  const im = new Float64Array(nComplex);
  const absOffset = view.byteOffset;

  if (littleEndian === HOST_LITTLE_ENDIAN && (absOffset & (bytesPerSample - 1)) === 0) {
    const nSamples = nComplex * 2;
    if (dtypa === 2) {
      const src = new Float64Array(view.buffer, absOffset, nSamples);
      if (scale === 1) {
        for (let i = 0, j = 0; i < nComplex; i++, j += 2) { re[i] = src[j]; im[i] = src[j + 1]; }
      } else {
        for (let i = 0, j = 0; i < nComplex; i++, j += 2) { re[i] = src[j] * scale; im[i] = src[j + 1] * scale; }
      }
    } else if (dtypa === 1) {
      const src = new Float32Array(view.buffer, absOffset, nSamples);
      if (scale === 1) {
        for (let i = 0, j = 0; i < nComplex; i++, j += 2) { re[i] = src[j]; im[i] = src[j + 1]; }
      } else {
        for (let i = 0, j = 0; i < nComplex; i++, j += 2) { re[i] = src[j] * scale; im[i] = src[j + 1] * scale; }
      }
    } else {
      const src = new Int32Array(view.buffer, absOffset, nSamples);
      if (scale === 1) {
        for (let i = 0, j = 0; i < nComplex; i++, j += 2) { re[i] = src[j]; im[i] = src[j + 1]; }
      } else {
        for (let i = 0, j = 0; i < nComplex; i++, j += 2) { re[i] = src[j] * scale; im[i] = src[j + 1] * scale; }
      }
    }
  } else if (dtypa === 2) {
    if (scale === 1) {
      for (let i = 0, off = 0; i < nComplex; i++, off += 16) {
        re[i] = view.getFloat64(off, littleEndian);
        im[i] = view.getFloat64(off + 8, littleEndian);
      }
    } else {
      for (let i = 0, off = 0; i < nComplex; i++, off += 16) {
        re[i] = view.getFloat64(off, littleEndian) * scale;
        im[i] = view.getFloat64(off + 8, littleEndian) * scale;
      }
    }
  } else if (dtypa === 1) {
    if (scale === 1) {
      for (let i = 0, off = 0; i < nComplex; i++, off += 8) {
        re[i] = view.getFloat32(off, littleEndian);
        im[i] = view.getFloat32(off + 4, littleEndian);
      }
    } else {
      for (let i = 0, off = 0; i < nComplex; i++, off += 8) {
        re[i] = view.getFloat32(off, littleEndian) * scale;
        im[i] = view.getFloat32(off + 4, littleEndian) * scale;
      }
    }
  } else {
    if (scale === 1) {
      for (let i = 0, off = 0; i < nComplex; i++, off += 8) {
        re[i] = view.getInt32(off, littleEndian);
        im[i] = view.getInt32(off + 4, littleEndian);
      }
    } else {
      for (let i = 0, off = 0; i < nComplex; i++, off += 8) {
        re[i] = view.getInt32(off, littleEndian) * scale;
        im[i] = view.getInt32(off + 4, littleEndian) * scale;
      }
    }
  }

  const sfo1 = Number.isFinite(acqus.SFO1) && acqus.SFO1 > 0 ? acqus.SFO1 : null;
  const bf1 = (Number.isFinite(acqus.BF1) && acqus.BF1 > 0 ? acqus.BF1 : null) ?? sfo1;
  const swHz =
    (Number.isFinite(acqus.SW_h) && acqus.SW_h > 0 ? acqus.SW_h : null) ??
    (Number.isFinite(acqus.SWH) && acqus.SWH > 0 ? acqus.SWH : null) ??
    (Number.isFinite(acqus.SW) && acqus.SW > 0 && bf1 ? acqus.SW * bf1 : null);
  const swPpm =
    (Number.isFinite(acqus.SW) && acqus.SW > 0 ? acqus.SW : null) ??
    (swHz !== null && bf1 ? swHz / bf1 : null);

  let o1 = Number.isFinite(acqus.O1) ? acqus.O1 : null;
  let o1p = null;
  if (Number.isFinite(acqus.O1P)) {
    o1p = acqus.O1P;
    if (o1 === null && bf1) o1 = o1p * bf1;
  } else if (o1 !== null && bf1) {
    o1p = o1 / bf1;
  } else if (sfo1 !== null && Number.isFinite(acqus.BF1) && acqus.BF1 > 0) {
    o1p = ((sfo1 - acqus.BF1) / acqus.BF1) * 1e6;
    o1 = (sfo1 - acqus.BF1) * 1e6;
  } else {
    o1p = 0;
  }

  const grpdly = resolveBrukerGrpdly(acqus);
  const dwellTimeSec = swHz && swHz > 0 ? 1 / swHz : null;
  const nucleus = normalizeNucleus(acqus.NUC1) || '1H';
  const solvent = normalizeSolvent(acqus.SOLVENT);
  const pulprog = acqus.PULPROG ? String(acqus.PULPROG) : null;
  const title = acqus.TITLE ? String(acqus.TITLE) : `Bruker FID (${nucleus})`;

  const source = {
    id: 'bruker_fid',
    label: title,
    covers: `Bruker TopSpin FID (${nucleus}${sfo1 ? `, SFO1=${+sfo1.toFixed(4)} MHz` : ''}${swHz ? `, SW=${+swHz.toFixed(1)} Hz` : ''}${solvent ? `, ${solvent}` : ''}, TD=${nComplex * 2}, GRPDLY=${grpdly})`,
    digest: sha256Digest(bytes),
    format: 'bruker-fid',
  };

  return {
    format: 'bruker-fid',
    re,
    im,
    nComplex,
    td: nComplex * 2,
    grpdly,
    swHz,
    swPpm,
    sfo1,
    bf1,
    o1,
    o1p,
    dwellTimeSec,
    solvent,
    nucleus,
    pulprog,
    ns: Number.isFinite(acqus.NS) ? acqus.NS : null,
    tempK: Number.isFinite(acqus.TE) ? acqus.TE : null,
    nc,
    endian: littleEndian ? 'little' : 'big',
    dataType,
    title,
    acqus,
    warnings,
    source,
  };
}

// ---------- 4. Bruker Dataset Importer (Browser Drag-and-Drop / Map Friendly) ----------

function lookupFileEntry(fileMap, targetBasename) {
  const entries = fileMap instanceof Map ? [...fileMap.entries()] : Object.entries(fileMap || {});
  const lowerTarget = targetBasename.toLowerCase();
  // Prefer exact key match first, then path-suffix basename match.
  for (const [k, v] of entries) {
    if (k.toLowerCase() === lowerTarget) return v;
  }
  for (const [k, v] of entries) {
    const base = k.replace(/\\/g, '/').split('/').pop()?.toLowerCase();
    if (base === lowerTarget) return v;
  }
  return null;
}

function decodeTextEntry(entry) {
  if (entry == null) return null;
  if (typeof entry === 'string') return entry;
  if (entry instanceof ArrayBuffer || ArrayBuffer.isView(entry)) {
    return UTF8_DECODER.decode(toBinaryView(entry, 'text entry').bytes);
  }
  return String(entry);
}

/**
 * Import a Bruker TopSpin dataset from an in-memory file map (drag-and-drop or fs reader).
 * Accepts keys such as `'acqus'`, `'procs'`, `'1r'`, `'1i'`, `'fid'`, `'title'`
 * (or nested paths like `'pdata/1/1r'`, `'pdata/1/procs'`, `'pdata/1/title'`).
 */
export function importBrukerDataset(fileMap, { maxTracePoints = 900, pickPeaks = true } = {}) {
  if (!fileMap || (typeof fileMap !== 'object' && !(fileMap instanceof Map))) {
    throw new TypeError('fileMap must be an object or Map of Bruker dataset files');
  }

  const acqusRaw = lookupFileEntry(fileMap, 'acqus') ?? lookupFileEntry(fileMap, 'acqu');
  const procsRaw = lookupFileEntry(fileMap, 'procs') ?? lookupFileEntry(fileMap, 'proc');
  const titleRaw = lookupFileEntry(fileMap, 'title');
  const buf1r = lookupFileEntry(fileMap, '1r');
  const bufFid = lookupFileEntry(fileMap, 'fid');

  const acqus = acqusRaw != null ? parseBrukerParams(decodeTextEntry(acqusRaw)) : null;
  const procs = procsRaw != null ? parseBrukerParams(decodeTextEntry(procsRaw)) : null;
  const titleText = decodeTextEntry(titleRaw)?.trim() || null;

  if (!buf1r && !bufFid) {
    throw new Error('Bruker dataset must contain at least "1r" (processed) or "fid" (raw) binary data');
  }

  const processed = buf1r ? parseBruker1r(buf1r, procs || {}, acqus || {}) : null;
  const fid = bufFid ? parseBrukerFID(bufFid, acqus || {}) : null;

  const nucleus = processed?.nucleus || fid?.nucleus || normalizeNucleus(acqus?.NUC1) || '1H';
  const mhz = processed?.sf || fid?.bf1 || fid?.sfo1 || null;
  const solvent = processed?.solvent || fid?.solvent || null;
  const title = titleText || processed?.title || fid?.title || `Bruker ${nucleus} Dataset`;

  const spectra = [];
  const sources = [];
  if (processed) {
    const trace = compressTraceLTTBBrowser(processed.ppm, processed.intensity, maxTracePoints);
    const peaks = pickPeaks ? pickLocalMaxima1D(processed.ppm, processed.intensity, { nucleus }) : [];
    spectra.push({
      id: spectrumIdForNucleus(nucleus),
      kind: '1d',
      nucleus,
      ...(mhz ? { mhz: +mhz.toFixed(2) } : {}),
      ...(solvent ? { solvent } : {}),
      range: [+processed.range[0].toFixed(4), +processed.range[1].toFixed(4)],
      peaks,
      trace,
    });
    sources.push({
      ...processed.source,
      label: title,
    });
  }
  if (fid) {
    sources.push({
      ...fid.source,
      label: title,
    });
  }

  return {
    format: 'bruker',
    title,
    nucleus,
    mhz,
    solvent,
    acqus,
    procs,
    processed,
    fid,
    spectra,
    sources,
  };
}

// ---------- 5. Varian / Agilent `procpar` & `fid` Parsers ----------

export const VARIAN_STATUS = Object.freeze({
  S_DATA: 0x0001,
  S_SPEC: 0x0002,
  S_32: 0x0004,
  S_FLOAT: 0x0008,
  S_COMPLEX: 0x0010,
  S_HYPERCOMPLEX: 0x0020,
  S_ACQPAR: 0x0080,
  S_SECND: 0x0100,
  S_TRANSF: 0x0200,
  S_NP: 0x0800,
  S_NF: 0x1000,
  S_NI: 0x2000,
  S_NI2: 0x4000,
});

function isVarianIdent(raw, start, end) {
  if (start >= end) return false;
  const c0 = raw.charCodeAt(start);
  if (!((c0 >= 65 && c0 <= 90) || (c0 >= 97 && c0 <= 122) || c0 === 95)) return false;
  for (let i = start + 1; i < end; i++) {
    const c = raw.charCodeAt(i);
    if (
      !(
        (c >= 65 && c <= 90) ||
        (c >= 97 && c <= 122) ||
        (c >= 48 && c <= 57) ||
        c === 95 ||
        c === 36
      )
    ) {
      return false;
    }
  }
  return true;
}

function readQuotedSpan(raw, start, end) {
  let q1 = -1;
  for (let i = start; i < end; i++) {
    if (raw.charCodeAt(i) === 34) {
      q1 = i;
      break;
    }
  }
  if (q1 < 0) return raw.slice(start, end).trim();
  let hasEscape = false;
  let q2 = -1;
  for (let i = q1 + 1; i < end; i++) {
    const c = raw.charCodeAt(i);
    if (c === 92) {
      hasEscape = true;
      i++; // skip escaped character
    } else if (c === 34) {
      q2 = i;
      break;
    }
  }
  if (q2 < 0) return raw.slice(start, end).trim();
  const inner = raw.slice(q1 + 1, q2);
  return hasEscape ? inner.replace(/\\"/g, '"') : inner;
}

function countQuotedSpans(raw, start, end) {
  let count = 0;
  let i = start;
  while (i < end) {
    if (raw.charCodeAt(i) === 34) {
      i++;
      while (i < end) {
        const c = raw.charCodeAt(i);
        if (c === 92) i += 2;
        else if (c === 34) {
          count++;
          i++;
          break;
        } else {
          i++;
        }
      }
    } else {
      i++;
    }
  }
  return count;
}

function readLeadingUintSpan(raw, start, end) {
  let p = start;
  while (p < end && raw.charCodeAt(p) <= 32) p++;
  const dStart = p;
  let val = 0;
  while (p < end) {
    const c = raw.charCodeAt(p);
    if (c < 48 || c > 57) break;
    val = val * 10 + (c - 48);
    p++;
  }
  if (p === dStart) return null;
  if (p < end && raw.charCodeAt(p) > 32) return null;
  while (p < end && raw.charCodeAt(p) <= 32) p++;
  return { count: val, restStart: p };
}

/**
 * Parse a Varian / Agilent VNMR `procpar` parameter file (single-pass scanner).
 * Extracts all parameters plus normalized convenience fields (`sfrq`, `sw`, `np`,
 * `solvent`, `tn`, `nucleus`, `rfl`, `rfp`, `nt`, `temp`).
 */
export function parseVarianProcpar(text) {
  if (text && typeof text === 'object' && !ArrayBuffer.isView(text) && !(text instanceof ArrayBuffer)) {
    return text;
  }
  const raw =
    text instanceof ArrayBuffer || ArrayBuffer.isView(text)
      ? UTF8_DECODER.decode(toBinaryView(text, 'procpar').bytes)
      : String(text ?? '');
  const len = raw.length;
  const params = {};

  let pos = 0;
  const nextLineBounds = () => {
    const start = pos;
    const nl = raw.indexOf('\n', pos);
    pos = nl < 0 ? len : nl + 1;
    let end = nl < 0 ? len : nl;
    if (end > start && raw.charCodeAt(end - 1) === 13) end--;
    return [start, end];
  };

  while (pos < len) {
    const [hStart, hEnd] = nextLineBounds();
    let p = hStart;
    while (p < hEnd && raw.charCodeAt(p) <= 32) p++;
    if (p >= hEnd) continue;

    // Scan whitespace-separated tokens on header line:
    // name subtype basictype max min step Ggroup Dgroup protection active intptr (>= 11 fields)
    let tokCount = 0;
    let nameStart = -1, nameEnd = -1;
    let btStart = -1, btEnd = -1;
    while (p < hEnd) {
      const ts = p;
      while (p < hEnd && raw.charCodeAt(p) > 32) p++;
      if (tokCount === 0) {
        nameStart = ts;
        nameEnd = p;
      } else if (tokCount === 2) {
        btStart = ts;
        btEnd = p;
      }
      tokCount++;
      while (p < hEnd && raw.charCodeAt(p) <= 32) p++;
    }
    if (tokCount < 11 || !isVarianIdent(raw, nameStart, nameEnd)) continue;

    const name = raw.slice(nameStart, nameEnd);
    const basictype = parseInt(raw.slice(btStart, btEnd), 10); // 1 = real/number, 2 = string
    if (pos >= len) break;

    const valPosBefore = pos;
    const [vStart, vEnd] = nextLineBounds();
    const countInfo = readLeadingUintSpan(raw, vStart, vEnd);
    if (!countInfo) {
      // Rewind so the next outer iteration inspects this line as a header (matches original behavior).
      pos = valPosBefore;
      continue;
    }

    const count = countInfo.count;
    const values = [];

    if (basictype === 2) {
      if (count >= 1) {
        values.push(readQuotedSpan(raw, countInfo.restStart, vEnd));
      }
      for (let k = 1; k < count && pos < len; k++) {
        const [sStart, sEnd] = nextLineBounds();
        values.push(readQuotedSpan(raw, sStart, sEnd));
      }
    } else {
      let np = countInfo.restStart;
      while (np < vEnd) {
        const ts = np;
        while (np < vEnd && raw.charCodeAt(np) > 32) np++;
        values.push(Number(raw.slice(ts, np)));
        while (np < vEnd && raw.charCodeAt(np) <= 32) np++;
      }
      while (values.length < count && pos < len) {
        const [mStart, mEnd] = nextLineBounds();
        let mp = mStart;
        while (mp < mEnd && raw.charCodeAt(mp) <= 32) mp++;
        while (mp < mEnd) {
          const ts = mp;
          while (mp < mEnd && raw.charCodeAt(mp) > 32) mp++;
          values.push(Number(raw.slice(ts, mp)));
          while (mp < mEnd && raw.charCodeAt(mp) <= 32) mp++;
        }
      }
    }

    // Skip enumerable/choices line(s): starts with integer `nChoices`.
    if (pos < len) {
      const enumPosBefore = pos;
      const [eStart, eEnd] = nextLineBounds();
      const enumInfo = readLeadingUintSpan(raw, eStart, eEnd);
      if (enumInfo) {
        const nChoices = enumInfo.count;
        if (basictype === 2 && nChoices > 0) {
          let seen = countQuotedSpans(raw, enumInfo.restStart, eEnd);
          while (seen < nChoices && pos < len) {
            const [cStart, cEnd] = nextLineBounds();
            seen += countQuotedSpans(raw, cStart, cEnd);
          }
        }
      } else {
        // Not a choice line -> rewind so outer loop reads it as next header.
        pos = enumPosBefore;
      }
    }

    if (isSafeKey(name)) params[name] = count === 1 ? values[0] : values.slice(0, count);
  }

  const numOrNull = v => (Number.isFinite(v) ? v : null);
  const strOrNull = v => (typeof v === 'string' && v.trim() ? v.trim() : null);

  const tnRaw = strOrNull(params.tn);
  const solventRaw = strOrNull(params.solvent);

  return {
    sfrq: numOrNull(params.sfrq),
    reffrq: numOrNull(params.reffrq),
    sw: numOrNull(params.sw),
    np: numOrNull(params.np),
    solvent: normalizeSolvent(solventRaw),
    solventRaw,
    tn: tnRaw,
    nucleus: normalizeNucleus(tnRaw) || null,
    rfl: numOrNull(params.rfl),
    rfp: numOrNull(params.rfp),
    nt: numOrNull(params.nt),
    temp: numOrNull(params.temp),
    tof: numOrNull(params.tof),
    seqfil: strOrNull(params.seqfil),
    params,
  };
}

/**
 * Parse a Varian / Agilent binary `fid` file (32-byte big-endian datafilehead +
 * 28-byte big-endian datablockhead(s) + big-endian int16/int32/float32 traces).
 */
export function parseVarianFID(buffer, procparTextOrObj = null) {
  const { view, bytes } = toBinaryView(buffer, 'Varian fid buffer');
  if (view.byteLength < 32) {
    throw new RangeError(`Varian fid buffer too short (${view.byteLength} bytes; 32-byte file header required)`);
  }

  const procpar = procparTextOrObj ? parseVarianProcpar(procparTextOrObj) : null;

  // 32-byte datafilehead (big-endian)
  const fileHeader = {
    nblocks: view.getInt32(0, false),
    ntraces: view.getInt32(4, false),
    np: view.getInt32(8, false),
    ebytes: view.getInt32(12, false),
    tbytes: view.getInt32(16, false),
    bbytes: view.getInt32(20, false),
    vers_id: view.getInt16(24, false),
    status: view.getUint16(26, false),
    nbheaders: view.getInt32(28, false),
  };

  if (fileHeader.nblocks <= 0 || fileHeader.ntraces <= 0 || fileHeader.np <= 0) {
    throw new RangeError(
      `Invalid Varian file header dimensions: nblocks=${fileHeader.nblocks}, ntraces=${fileHeader.ntraces}, np=${fileHeader.np}`
    );
  }
  const nbheaders = Math.max(0, fileHeader.nbheaders);
  const statusFlags = {
    S_DATA: Boolean(fileHeader.status & VARIAN_STATUS.S_DATA),
    S_SPEC: Boolean(fileHeader.status & VARIAN_STATUS.S_SPEC),
    S_32: Boolean(fileHeader.status & VARIAN_STATUS.S_32),
    S_FLOAT: Boolean(fileHeader.status & VARIAN_STATUS.S_FLOAT),
    S_COMPLEX: Boolean(fileHeader.status & VARIAN_STATUS.S_COMPLEX),
    S_HYPERCOMPLEX: Boolean(fileHeader.status & VARIAN_STATUS.S_HYPERCOMPLEX),
  };

  let dataType;
  let elemBytes;
  if (statusFlags.S_FLOAT) {
    dataType = 'float32';
    elemBytes = 4;
  } else if (statusFlags.S_32 || fileHeader.ebytes === 4) {
    dataType = 'int32';
    elemBytes = 4;
  } else if (fileHeader.ebytes === 2) {
    dataType = 'int16';
    elemBytes = 2;
  } else {
    throw new RangeError(`Unsupported Varian element size ebytes=${fileHeader.ebytes} (status=0x${fileHeader.status.toString(16)})`);
  }

  const traceBytes = fileHeader.tbytes > 0 ? fileHeader.tbytes : fileHeader.np * elemBytes;
  const blockHeaderBytes = nbheaders * 28;
  const blockBytes = fileHeader.bbytes > 0 ? fileHeader.bbytes : blockHeaderBytes + fileHeader.ntraces * traceBytes;

  const blocks = [];
  let offset = 32;

  for (let b = 0; b < fileHeader.nblocks; b++) {
    if (offset + blockHeaderBytes > view.byteLength) {
      throw new RangeError(`Varian fid truncated inside block ${b} header at byte ${offset}`);
    }
    let blockHeader = null;
    if (nbheaders >= 1) {
      blockHeader = {
        scale: view.getInt16(offset, false),
        status: view.getUint16(offset + 2, false),
        index: view.getInt16(offset + 4, false),
        mode: view.getInt16(offset + 6, false),
        ctcount: view.getInt32(offset + 8, false),
        lpval: view.getFloat32(offset + 12, false),
        rpval: view.getFloat32(offset + 16, false),
        lvl: view.getFloat32(offset + 20, false),
        tlt: view.getFloat32(offset + 24, false),
      };
    }

    const blockIsComplex = Boolean(
      statusFlags.S_COMPLEX ||
        (blockHeader && (blockHeader.status & VARIAN_STATUS.S_COMPLEX)) ||
        !statusFlags.S_SPEC
    );

    const dataStart = offset + blockHeaderBytes;
    const traces = [];

    for (let t = 0; t < fileHeader.ntraces; t++) {
      const traceOff = dataStart + t * traceBytes;
      const needed = fileHeader.np * elemBytes;
      if (traceOff + needed > view.byteLength) {
        throw new RangeError(`Varian fid truncated inside block ${b} trace ${t} at byte ${traceOff}`);
      }
      const absTraceOff = view.byteOffset + traceOff;
      const hostBulkOk = !HOST_LITTLE_ENDIAN && (absTraceOff & (elemBytes - 1)) === 0;
      if (blockIsComplex) {
        const nComplex = Math.floor(fileHeader.np / 2);
        const re = new Float64Array(nComplex);
        const im = new Float64Array(nComplex);
        if (hostBulkOk) {
          const nSamp = nComplex * 2;
          if (dataType === 'float32') {
            const src = new Float32Array(view.buffer, absTraceOff, nSamp);
            for (let k = 0, j = 0; k < nComplex; k++, j += 2) { re[k] = src[j]; im[k] = src[j + 1]; }
          } else if (dataType === 'int32') {
            const src = new Int32Array(view.buffer, absTraceOff, nSamp);
            for (let k = 0, j = 0; k < nComplex; k++, j += 2) { re[k] = src[j]; im[k] = src[j + 1]; }
          } else {
            const src = new Int16Array(view.buffer, absTraceOff, nSamp);
            for (let k = 0, j = 0; k < nComplex; k++, j += 2) { re[k] = src[j]; im[k] = src[j + 1]; }
          }
        } else if (dataType === 'float32') {
          for (let k = 0, p = traceOff; k < nComplex; k++, p += 8) {
            re[k] = view.getFloat32(p, false);
            im[k] = view.getFloat32(p + 4, false);
          }
        } else if (dataType === 'int32') {
          for (let k = 0, p = traceOff; k < nComplex; k++, p += 8) {
            re[k] = view.getInt32(p, false);
            im[k] = view.getInt32(p + 4, false);
          }
        } else {
          for (let k = 0, p = traceOff; k < nComplex; k++, p += 4) {
            re[k] = view.getInt16(p, false);
            im[k] = view.getInt16(p + 2, false);
          }
        }
        traces.push({ re, im, nPoints: nComplex });
      } else {
        const np = fileHeader.np;
        const re = new Float64Array(np);
        if (hostBulkOk) {
          const src =
            dataType === 'float32'
              ? new Float32Array(view.buffer, absTraceOff, np)
              : dataType === 'int32'
                ? new Int32Array(view.buffer, absTraceOff, np)
                : new Int16Array(view.buffer, absTraceOff, np);
          re.set(src);
        } else if (dataType === 'float32') {
          for (let k = 0, p = traceOff; k < np; k++, p += 4) re[k] = view.getFloat32(p, false);
        } else if (dataType === 'int32') {
          for (let k = 0, p = traceOff; k < np; k++, p += 4) re[k] = view.getInt32(p, false);
        } else {
          for (let k = 0, p = traceOff; k < np; k++, p += 2) re[k] = view.getInt16(p, false);
        }
        traces.push({ re, im: null, nPoints: np });
      }
    }

    blocks.push({ header: blockHeader, traces });
    offset += blockBytes;
  }

  const firstTrace = blocks[0]?.traces[0] || { re: new Float64Array(0), im: new Float64Array(0), nPoints: 0 };
  const sfrq = procpar?.sfrq ?? null;
  const swHz = procpar?.sw ?? null;
  const rfl = procpar?.rfl ?? null;
  const rfp = procpar?.rfp ?? null;
  const swPpm = sfrq && swHz ? swHz / sfrq : null;
  let ppmRange = null;
  let o1p = null;
  if (sfrq && swHz && rfl !== null && rfp !== null) {
    const rightPpm = (rfp - rfl) / sfrq;
    const leftPpm = (swHz + rfp - rfl) / sfrq;
    ppmRange = [leftPpm, rightPpm];
    o1p = (swHz / 2 + rfp - rfl) / sfrq;
  }
  const nucleus = procpar?.nucleus || '1H';
  const solvent = procpar?.solvent || null;

  const source = {
    id: 'varian_fid',
    label: `Varian/Agilent FID (${nucleus}${sfrq ? `, ${+sfrq.toFixed(2)} MHz` : ''})`,
    covers: `Varian/Agilent ${statusFlags.S_SPEC ? 'spectrum' : 'FID'} (${nucleus}${sfrq ? `, ${+sfrq.toFixed(2)} MHz` : ''}${swHz ? `, SW=${+swHz.toFixed(1)} Hz` : ''}${solvent ? `, ${solvent}` : ''}, nblocks=${fileHeader.nblocks}, np=${fileHeader.np}, ${dataType})`,
    digest: sha256Digest(bytes),
    format: 'varian-fid',
  };

  return {
    format: 'varian-fid',
    fileHeader,
    statusFlags,
    dataType,
    endian: 'big',
    isComplex: firstTrace.im !== null,
    isSpectrum: statusFlags.S_SPEC,
    re: firstTrace.re,
    im: firstTrace.im,
    nComplex: firstTrace.nPoints,
    blocks,
    sfrq,
    swHz,
    swPpm,
    dwellTimeSec: swHz && swHz > 0 ? 1 / swHz : null,
    rfl,
    rfp,
    o1p,
    ppmRange,
    nucleus,
    solvent,
    nt: procpar?.nt ?? null,
    tempC: procpar?.temp ?? null,
    procpar,
    source,
  };
}

// ---------- 6. JEOL Delta `.jdf` 1D Binary Parser ----------

const JEOL_HEADER_SIZE = 1360;
const JEOL_BASE_UNITS = {
  0: 'none',
  1: 'abundance',
  13: 'Hz',
  14: 'K',
  24: 'percent',
  25: 'point',
  26: 'ppm',
  27: 'rad',
  28: 'sec',
};

const JEOL_AXIS_TYPES = {
  0: 'none',
  1: 'real',
  2: 'tppi',
  3: 'complex',
  4: 'real_complex',
  5: 'envelope',
};

/**
 * Parse a JEOL Delta `.jdf` 1D binary file (1360-byte big-endian fixed header +
 * big/little-endian float64/float32 real or complex data block).
 */
export function parseJeolJDF(buffer, { maxTracePoints = 900, pickPeaks = true } = {}) {
  const { view, bytes } = toBinaryView(buffer, 'JEOL .jdf buffer');
  if (view.byteLength < JEOL_HEADER_SIZE) {
    throw new RangeError(`JEOL .jdf buffer too short (${view.byteLength} bytes; ${JEOL_HEADER_SIZE}-byte header required)`);
  }

  const fileIdentifier = readAsciiString(bytes, 0, 8);
  if (fileIdentifier !== 'JEOL.NMR') {
    throw new Error(`Invalid JEOL .jdf file identifier: expected "JEOL.NMR", got "${fileIdentifier}"`);
  }

  // JEOL header is always big-endian; byte 8 specifies data/param section endianness (0 = BE, 1 = LE).
  const endian = view.getUint8(8);
  const dataLittleEndian = endian === 1;
  const majorVersion = view.getUint8(9);
  const minorVersion = view.getUint16(10, false);
  const dataDimensionNumber = view.getUint8(12);
  const dataDimensionExist = view.getUint8(13);
  const byte14 = view.getUint8(14);
  const dataType = (byte14 >> 6) & 0x03; // 0 = 64-bit float, 1 = 32-bit float
  const dataFormat = byte14 & 0x3f;
  const instrument = view.getUint8(15);

  const translate = [];
  const dataAxisType = [];
  const dataUnits = [];
  for (let d = 0; d < 8; d++) {
    translate.push(view.getUint8(16 + d));
    dataAxisType.push(view.getUint8(24 + d));
    const prefixByte = view.getUint8(32 + d * 2);
    const baseByte = view.getUint8(32 + d * 2 + 1);
    dataUnits.push({
      prefix: prefixByte,
      base: baseByte,
      unit: JEOL_BASE_UNITS[baseByte] || `unit_${baseByte}`,
    });
  }

  const title = readAsciiString(bytes, 48, 124) || 'JEOL NMR Spectrum';
  const dataPoints = [];
  const dataOffsetStart = [];
  const dataOffsetStop = [];
  const dataAxisStart = [];
  const dataAxisStop = [];
  for (let d = 0; d < 8; d++) {
    dataPoints.push(view.getUint32(176 + d * 4, false));
    dataOffsetStart.push(view.getUint32(208 + d * 4, false));
    dataOffsetStop.push(view.getUint32(240 + d * 4, false));
    dataAxisStart.push(view.getFloat64(272 + d * 8, false));
    dataAxisStop.push(view.getFloat64(336 + d * 8, false));
  }

  const nodeName = readAsciiString(bytes, 408, 16);
  const site = readAsciiString(bytes, 424, 128);
  const author = readAsciiString(bytes, 552, 128);
  const comment = readAsciiString(bytes, 680, 128);

  const dataAxisTitles = [];
  const baseFreq = [];
  const zeroPoint = [];
  const reversed = [];
  for (let d = 0; d < 8; d++) {
    dataAxisTitles.push(readAsciiString(bytes, 808 + d * 32, 32));
    baseFreq.push(view.getFloat64(1064 + d * 8, false));
    zeroPoint.push(view.getFloat64(1128 + d * 8, false));
    reversed.push(view.getUint8(1192 + d));
  }

  const paramStart = view.getUint32(1212, false);
  const paramLength = view.getUint32(1216, false);
  const dataStart = view.getUint32(1284, false);
  const dataLength = view.getUint32(1288, false) * 4294967296 + view.getUint32(1292, false);
  const totalSize = view.getUint32(1320, false) * 4294967296 + view.getUint32(1324, false);

  if (dataDimensionNumber < 1) {
    throw new RangeError(`Invalid JEOL data_dimension_number: ${dataDimensionNumber}`);
  }

  const nPoints = dataPoints[0];
  if (!Number.isFinite(nPoints) || nPoints <= 0) {
    throw new RangeError(`Invalid JEOL data_points[0]: ${nPoints}`);
  }

  const elemBytes = dataType === 1 ? 4 : 8;
  const dataTypeLabel = dataType === 1 ? 'float32' : 'float64';
  const effectiveDataStart = dataStart >= JEOL_HEADER_SIZE ? dataStart : JEOL_HEADER_SIZE;
  const availBytes = Math.max(0, view.byteLength - effectiveDataStart);
  const effectiveDataBytes = dataLength > 0 ? Math.min(dataLength, availBytes) : availBytes;

  if (effectiveDataBytes < nPoints * elemBytes) {
    throw new RangeError(
      `JEOL .jdf data section truncated: need ${nPoints * elemBytes} bytes at offset ${effectiveDataStart}, have ${effectiveDataBytes}`
    );
  }

  const axisType0 = dataAxisType[0];
  const declaredComplex = axisType0 === 3 || axisType0 === 4;
  const hasImag = declaredComplex && effectiveDataBytes >= nPoints * elemBytes * 2;

  const re = new Float64Array(nPoints);
  const absReStart = view.byteOffset + effectiveDataStart;
  const hostBulkOk = dataLittleEndian === HOST_LITTLE_ENDIAN && (absReStart & (elemBytes - 1)) === 0;
  if (hostBulkOk) {
    re.set(
      dataType === 1
        ? new Float32Array(view.buffer, absReStart, nPoints)
        : new Float64Array(view.buffer, absReStart, nPoints)
    );
  } else if (dataType === 1) {
    for (let i = 0, off = effectiveDataStart; i < nPoints; i++, off += 4) {
      re[i] = view.getFloat32(off, dataLittleEndian);
    }
  } else {
    for (let i = 0, off = effectiveDataStart; i < nPoints; i++, off += 8) {
      re[i] = view.getFloat64(off, dataLittleEndian);
    }
  }

  let im = null;
  if (hasImag) {
    im = new Float64Array(nPoints);
    const imStart = effectiveDataStart + nPoints * elemBytes;
    const absImStart = view.byteOffset + imStart;
    if (hostBulkOk) {
      im.set(
        dataType === 1
          ? new Float32Array(view.buffer, absImStart, nPoints)
          : new Float64Array(view.buffer, absImStart, nPoints)
      );
    } else if (dataType === 1) {
      for (let i = 0, off = imStart; i < nPoints; i++, off += 4) {
        im[i] = view.getFloat32(off, dataLittleEndian);
      }
    } else {
      for (let i = 0, off = imStart; i < nPoints; i++, off += 8) {
        im[i] = view.getFloat64(off, dataLittleEndian);
      }
    }
  }

  // Axis conversion (ppm, Hz -> ppm via base_freq, or time-domain seconds).
  const rawBaseFreq = baseFreq[0];
  const mhz = Number.isFinite(rawBaseFreq) && rawBaseFreq > 0 ? (rawBaseFreq > 1e5 ? rawBaseFreq / 1e6 : rawBaseFreq) : null;
  const unit0 = dataUnits[0].unit;
  const isTimeDomain = unit0 === 'sec';

  const rawStart = Number.isFinite(dataAxisStart[0]) ? dataAxisStart[0] : 0;
  const rawStop = Number.isFinite(dataAxisStop[0]) ? dataAxisStop[0] : 0;
  let axisStart = rawStart;
  let axisStop = rawStop;
  if (unit0 === 'Hz' && mhz) {
    axisStart = rawStart / mhz;
    axisStop = rawStop / mhz;
  }

  const axis = new Float64Array(nPoints);
  if (nPoints === 1) {
    axis[0] = axisStart;
  } else {
    const step = (axisStop - axisStart) / (nPoints - 1);
    for (let i = 0; i < nPoints; i++) {
      axis[i] = axisStart + i * step;
    }
  }

  // Respect data_offset_start / data_offset_stop sub-range if specified within bounds.
  const subStart = dataOffsetStart[0];
  const subStop = dataOffsetStop[0];
  let finalAxis = axis;
  let finalRe = re;
  let finalIm = im;
  if (subStop > subStart && subStop < nPoints) {
    finalAxis = axis.slice(subStart, subStop + 1);
    finalRe = re.slice(subStart, subStop + 1);
    finalIm = im ? im.slice(subStart, subStop + 1) : null;
  }

  const nucleus = normalizeNucleus(dataAxisTitles[0]) || '1H';
  const ppm = isTimeDomain ? null : finalAxis;
  const timeSec = isTimeDomain ? finalAxis : null;
  const ppmRange = ppm && ppm.length ? [Math.max(ppm[0], ppm[ppm.length - 1]), Math.min(ppm[0], ppm[ppm.length - 1])] : null;

  const spectra = [];
  if (ppm && ppm.length) {
    const trace = compressTraceLTTBBrowser(ppm, finalRe, maxTracePoints);
    const peaks = pickPeaks ? pickLocalMaxima1D(ppm, finalRe, { nucleus }) : [];
    spectra.push({
      id: spectrumIdForNucleus(nucleus),
      kind: '1d',
      nucleus,
      ...(mhz ? { mhz: +mhz.toFixed(2) } : {}),
      range: [+ppmRange[0].toFixed(4), +ppmRange[1].toFixed(4)],
      peaks,
      trace,
    });
  }

  const header = {
    file_identifier: fileIdentifier,
    endian,
    endianLabel: dataLittleEndian ? 'little' : 'big',
    major_version: majorVersion,
    minor_version: minorVersion,
    data_dimension_number: dataDimensionNumber,
    data_dimension_exist: dataDimensionExist,
    data_type: dataType,
    dataTypeLabel,
    data_format: dataFormat,
    instrument,
    translate,
    data_axis_type: dataAxisType,
    dataAxisTypeLabel: JEOL_AXIS_TYPES[axisType0] || String(axisType0),
    data_units: dataUnits,
    title,
    node_name: nodeName,
    site,
    author,
    comment,
    data_points: dataPoints,
    data_offset_start: dataOffsetStart,
    data_offset_stop: dataOffsetStop,
    data_axis_start: dataAxisStart,
    data_axis_stop: dataAxisStop,
    data_axis_titles: dataAxisTitles,
    base_freq: baseFreq,
    zero_point: zeroPoint,
    reversed,
    param_start: paramStart,
    param_length: paramLength,
    data_start: dataStart,
    data_length: dataLength,
    total_size: totalSize,
  };

  const source = {
    id: 'jeol_jdf',
    label: title,
    covers: `JEOL Delta .jdf (${nucleus}${mhz ? `, ${+mhz.toFixed(2)} MHz` : ''}, ${finalRe.length} pts, ${dataTypeLabel}, ${header.endianLabel}-endian${ppmRange ? `, ${ppmRange[0].toFixed(3)} to ${ppmRange[1].toFixed(3)} ppm` : ''})`,
    digest: sha256Digest(bytes),
    format: 'jeol-jdf',
  };

  return {
    format: 'jeol-jdf',
    header,
    title,
    nucleus,
    mhz,
    isComplex: Boolean(finalIm),
    isTimeDomain,
    ppm,
    timeSec,
    re: finalRe,
    im: finalIm,
    intensity: isTimeDomain ? null : finalRe,
    range: ppmRange,
    spectra,
    sources: [source],
  };
}

// ---------- 7. NMRium `.nmrium` JSON Importer ----------

function normalize2DType(expName, nuclei) {
  const s = String(expName || '').toUpperCase();
  if (/HMQC/.test(s)) return 'HMQC';
  if (/HSQC/.test(s)) return 'HSQC';
  if (/HMBC/.test(s)) return 'HMBC';
  if (/TOCSY/.test(s)) return 'TOCSY';
  if (/NOESY/.test(s)) return 'NOESY';
  if (/ROESY/.test(s)) return 'ROESY';
  if (/COSY/.test(s)) return 'COSY';
  if (Array.isArray(nuclei) && nuclei.length >= 2 && normalizeNucleus(nuclei[0]) !== normalizeNucleus(nuclei[1])) {
    return 'HSQC';
  }
  return 'COSY';
}

/**
 * Parse a cheminfo / NMRium `.nmrium` JSON object or string into normalized
 * `nmr-walkthrough` spectra, peaks, molecule, assignments, and provenance.
 */
export function parseNMRiumJSON(jsonOrString, { maxTracePoints = 900, label = null } = {}) {
  let rawText;
  let doc;
  if (typeof jsonOrString === 'string') {
    rawText = jsonOrString;
    try {
      doc = JSON.parse(jsonOrString);
    } catch (err) {
      throw new SyntaxError(`Invalid NMRium JSON: ${err.message}`);
    }
  } else if (jsonOrString && typeof jsonOrString === 'object') {
    doc = jsonOrString;
    rawText = JSON.stringify(doc);
  } else {
    throw new TypeError('parseNMRiumJSON expects a JSON string or object');
  }

  const payload = doc.data && typeof doc.data === 'object' ? doc.data : doc;
  const rawSpectra = Array.isArray(payload.spectra) ? payload.spectra : [];
  const rawMolecules = Array.isArray(payload.molecules) ? payload.molecules : [];
  const meta = doc.nmrWalkthroughMeta || payload.nmrWalkthroughMeta || null;
  const spectrumMetaById = meta?.spectrumMeta || {};
  const peakMetaById = meta?.peakMeta || {};

  // Parse molecules (V2000 Molfiles).
  const molecules = [];
  for (const m of rawMolecules) {
    if (!m || typeof m !== 'object') continue;
    let parsedMol = null;
    if (typeof m.molfile === 'string' && m.molfile.trim()) {
      try {
        parsedMol = parseMolfileV2000(m.molfile);
      } catch {
        parsedMol = null;
      }
    }
    if (parsedMol && meta?.moleculeAtoms && Array.isArray(meta.moleculeAtoms) && meta.moleculeAtoms.length === parsedMol.atoms.length) {
      // Restore custom walkthrough atom IDs, labels, and numbering if round-tripped.
      const oldToNew = new Map();
      parsedMol.atoms = parsedMol.atoms.map((a, idx) => {
        const orig = meta.moleculeAtoms[idx];
        oldToNew.set(a.id, orig.id);
        return {
          ...a,
          id: orig.id,
          ...(orig.label !== undefined ? { label: orig.label } : {}),
          ...(orig.num !== undefined ? { num: orig.num } : {}),
          ...(orig.numAt !== undefined ? { numAt: orig.numAt } : {}),
          ...(orig.numBelow !== undefined ? { numBelow: orig.numBelow } : {}),
        };
      });
      parsedMol.bonds = parsedMol.bonds.map((b, idx) => {
        const origBond = meta.moleculeBonds?.[idx];
        return {
          ...b,
          a: oldToNew.get(b.a) || b.a,
          b: oldToNew.get(b.b) || b.b,
          ...(origBond?.id ? { id: origBond.id } : {}),
        };
      });
    }
    molecules.push({
      id: m.id || `mol_${molecules.length + 1}`,
      label: m.label || m.title || null,
      formula: m.formula || null,
      smiles: m.smiles || null,
      molfile: m.molfile || null,
      molecule: parsedMol,
    });
  }

  const assignments = {};
  if (doc.assignments && typeof doc.assignments === 'object') {
    for (const [k, v] of Object.entries(doc.assignments)) {
      if (isSafeKey(k)) assignments[k] = v;
    }
  }
  if (meta?.assignments && typeof meta.assignments === 'object') {
    for (const [k, v] of Object.entries(meta.assignments)) {
      if (isSafeKey(k)) assignments[k] = v;
    }
  }

  const spectra = [];
  const coverParts = [];
  const usedSpectrumIds = new Set();
  const usedPeakIds = new Set();

  const allocSpecId = (preferred, fallback) => {
    let id = preferred && !usedSpectrumIds.has(preferred) ? preferred : fallback;
    let n = 2;
    while (usedSpectrumIds.has(id)) id = `${fallback}_${n++}`;
    usedSpectrumIds.add(id);
    return id;
  };

  const allocPeakId = (preferred, prefix) => {
    let id = preferred && !usedPeakIds.has(preferred) ? String(preferred) : `${prefix}${usedPeakIds.size + 1}`;
    let n = 2;
    while (usedPeakIds.has(id)) id = `${prefix}${usedPeakIds.size + n++}`;
    usedPeakIds.add(id);
    return id;
  };

  for (let sIdx = 0; sIdx < rawSpectra.length; sIdx++) {
    const sp = rawSpectra[sIdx];
    if (!sp || typeof sp !== 'object') continue;
    const info = sp.info || {};
    const sm = spectrumMetaById[sp.id] || {};
    const dim = Number(info.dimension) || (Array.isArray(info.nucleus) && info.nucleus.length >= 2 ? 2 : 1);

    if (dim === 2) {
      const nucArr = Array.isArray(info.nucleus) ? info.nucleus : ['1H', '13C'];
      const xNuc = normalizeNucleus(nucArr[0]) || '1H';
      const yNuc = normalizeNucleus(nucArr[1]) || '13C';
      const type = sm.type || normalize2DType(info.experiment || sp.display?.name || sp.id, nucArr);
      const specId = allocSpecId(sp.id, type.toLowerCase());

      const zoneVals = Array.isArray(sp.zones?.values) ? sp.zones.values : [];
      const peaks2d = [];
      for (const z of zoneVals) {
        const sigs = Array.isArray(z.signals) && z.signals.length
          ? z.signals
          : [{
              id: z.id,
              x: { delta: (Number(z.x?.from) + Number(z.x?.to)) / 2 },
              y: { delta: (Number(z.y?.from) + Number(z.y?.to)) / 2 },
            }];
        for (const sig of sigs) {
          const x = Number(sig.x?.delta ?? ((Number(z.x?.from) + Number(z.x?.to)) / 2));
          const y = Number(sig.y?.delta ?? ((Number(z.y?.from) + Number(z.y?.to)) / 2));
          if (!Number.isFinite(x) || !Number.isFinite(y)) continue;
          const pid = allocPeakId(sig.id || z.id, `${type.toLowerCase()}_`);
          const pm = peakMetaById[pid] || {};
          const p = {
            id: pid,
            x,
            y,
            label: sig.label || pm.label || `${x} / ${y}`,
          };
          if (sig.weak || pm.weak) p.weak = true;
          if (sig.expected || sig.kind === 'predicted' || pm.expected) p.expected = true;
          if (sig.phase != null || pm.phase != null) p.phase = sig.phase ?? pm.phase;
          peaks2d.push(p);
        }
      }

      const xs = peaks2d.map(p => p.x);
      const ys = peaks2d.map(p => p.y);
      const xRange = sm.xRange || (xs.length ? [Math.ceil(Math.max(...xs) + 0.5), Math.floor(Math.min(...xs) - 0.5)] : [10, 0]);
      const yRange =
        sm.yRange ||
        (ys.length
          ? yNuc === '13C'
            ? [Math.ceil((Math.max(...ys) + 8) / 10) * 10, Math.floor((Math.min(...ys) - 8) / 10) * 10]
            : [Math.ceil(Math.max(...ys) + 0.5), Math.floor(Math.min(...ys) - 0.5)]
          : yNuc === '13C'
            ? [200, 0]
            : [10, 0]);

      spectra.push({
        id: specId,
        kind: '2d',
        type,
        x: { nucleus: xNuc, range: xRange, ...(sm.xRef ? { ref: sm.xRef } : {}) },
        y: { nucleus: yNuc, range: yRange, ...(sm.yRef ? { ref: sm.yRef } : {}) },
        peaks: peaks2d,
      });
      coverParts.push(`${type} (${peaks2d.length} peaks)`);
      continue;
    }

    // 1D spectrum
    const nucRaw = Array.isArray(info.nucleus) ? info.nucleus[0] : info.nucleus;
    const nucleus = normalizeNucleus(nucRaw) || '1H';
    const mhz = Number.isFinite(info.originFrequency) && info.originFrequency > 0
      ? info.originFrequency
      : Number.isFinite(info.baseFrequency) && info.baseFrequency > 0
        ? info.baseFrequency
        : null;
    const solvent = normalizeSolvent(info.solvent);
    const specId = allocSpecId(sp.id, spectrumIdForNucleus(nucleus, sIdx));
    const pre = peakPrefixForNucleus(nucleus);

    const peaks = [];
    const rangeVals = Array.isArray(sp.ranges?.values) ? sp.ranges.values : [];
    const peakVals = Array.isArray(sp.peaks?.values) ? sp.peaks.values : [];
    const peakValById = new Map(peakVals.filter(pv => pv?.id).map(pv => [String(pv.id), pv]));

    // Prefer ranges (carries multiplicity, J couplings, integrals, spans, assignments);
    // fall back to peaks.values[] when ranges is empty (common for 13C NMRium files).
    if (rangeVals.length) {
      for (const r of rangeVals) {
        const sigs = Array.isArray(r.signals) && r.signals.length ? r.signals : [null];
        for (const sig of sigs) {
          const rawId = sig?.id || r.id;
          const pid = allocPeakId(rawId, pre);
          const pm = peakMetaById[pid] || {};
          const pv = peakValById.get(pid);
          const p = { id: pid };

          if (Array.isArray(pm.span) && pm.span.length === 2) {
            p.span = [Math.max(pm.span[0], pm.span[1]), Math.min(pm.span[0], pm.span[1])];
          } else if (sig && Number.isFinite(sig.delta)) {
            p.ppm = sig.delta;
          } else if (Number.isFinite(r.from) && Number.isFinite(r.to)) {
            if (Math.abs(r.to - r.from) > 0.25 && nucleus === '1H' && (!sig || sig.multiplicity === 'm')) {
              p.span = [Math.max(r.from, r.to), Math.min(r.from, r.to)];
            } else {
              p.ppm = +((r.from + r.to) / 2).toFixed(nucleus === '1H' ? 3 : 2);
            }
          } else {
            continue;
          }

          const mult = sig?.multiplicity ?? pm.mult;
          if (mult) p.mult = String(mult);

          const js = Array.isArray(sig?.js)
            ? sig.js.map(j => Number(j?.coupling ?? j)).filter(v => Number.isFinite(v) && v > 0)
            : [];
          if (js.length) p.J = js;

          if (nucleus === '1H') {
            if (Number.isFinite(pm.nH)) p.nH = pm.nH;
            else if (sigs.length === 1 && Number.isFinite(r.integration) && r.integration > 0 && r.kind !== 'solvent') {
              p.nH = +r.integration.toFixed(2);
            }
          }
          if (pm.intensity !== undefined) p.intensity = pm.intensity;
          else if (nucleus !== '1H' && pv && Number.isFinite(pv.y) && pv.y > 0 && pv.y !== 1) p.intensity = pv.y;
          else if (r.kind === 'solvent' && pv && Number.isFinite(pv.y)) p.intensity = pv.y;

          if (pm.type !== undefined) p.type = pm.type;
          else if (pv?.type) p.type = pv.type;
          if (pm.lw !== undefined) p.lw = pm.lw;
          else if (pv && Number.isFinite(pv.width) && pv.width > 0) p.lw = pv.width;
          if (pm.note !== undefined) p.note = pm.note;
          if (pm.est) p.est = true;
          if (pm.Jest) p.Jest = true;
          if (sig?.sign != null || pm.phase != null) p.phase = sig?.sign ?? pm.phase;

          const assignLabel = sig?.assignment || (Array.isArray(sig?.diaIDs) && sig.diaIDs[0]) || pv?.name || null;
          if (assignLabel && !assignments[pid]) assignments[pid] = String(assignLabel);

          peaks.push(p);
        }
      }
    } else if (peakVals.length) {
      for (const pv of peakVals) {
        const ppm = Number(pv.x ?? pv.delta);
        if (!Number.isFinite(ppm)) continue;
        const pid = allocPeakId(pv.id, pre);
        const pm = peakMetaById[pid] || {};
        const p = { id: pid, ppm };
        if (pm.mult) p.mult = pm.mult;
        if (pm.J?.length) p.J = pm.J;
        if (pm.type !== undefined) p.type = pm.type;
        else if (pv.type) p.type = pv.type;
        if (pm.intensity !== undefined) p.intensity = pm.intensity;
        else if (Number.isFinite(pv.y) && pv.y > 0 && pv.y !== 1) p.intensity = pv.y;
        if (pm.est) p.est = true;
        if (pm.Jest) p.Jest = true;
        if (pm.phase != null) p.phase = pm.phase;
        if (pm.note !== undefined) p.note = pm.note;
        if (pv.name && !assignments[pid]) assignments[pid] = String(pv.name);
        peaks.push(p);
      }
    }

    // Raw 1D XY trace (data.x / data.re)
    const rawX = Array.isArray(sp.data?.x) ? sp.data.x : [];
    const rawRe = Array.isArray(sp.data?.re) ? sp.data.re : [];
    const compressedTrace = rawX.length && rawRe.length ? compressTraceLTTBBrowser(rawX, rawRe, maxTracePoints) : null;
    const trace = compressedTrace && compressedTrace.n > 0 ? compressedTrace : null;

    if (!peaks.length && rawX.length >= 3 && rawRe.length >= 3) {
      peaks.push(...pickLocalMaxima1D(rawX, rawRe, { nucleus }));
    }

    const finitePeakX = peaks
      .flatMap(p => (Array.isArray(p.span) ? p.span : [p.ppm]))
      .map(Number)
      .filter(Number.isFinite);
    const finiteRawX =
      trace && Number.isFinite(trace.xHi) && Number.isFinite(trace.xLo)
        ? [trace.xHi, trace.xLo]
        : rawX.map(Number).filter(Number.isFinite);
    const defaultRange = nucleus === '13C' ? [200, 0] : [10, 0];

    const hasValidMetaRange =
      Array.isArray(sm.range) &&
      sm.range.length === 2 &&
      Number.isFinite(sm.range[0]) &&
      Number.isFinite(sm.range[1]);

    let range;
    if (hasValidMetaRange) {
      range = sm.range;
    } else if (finiteRawX.length) {
      let hi = -Infinity;
      let lo = Infinity;
      for (const v of finiteRawX) {
        if (v > hi) hi = v;
        if (v < lo) lo = v;
      }
      range = [hi, lo];
    } else if (finitePeakX.length) {
      const hi = Math.max(...finitePeakX);
      const lo = Math.min(...finitePeakX);
      range =
        nucleus === '1H'
          ? [Math.ceil((hi + 0.4) * 2) / 2, Math.floor((lo - 0.4) * 2) / 2]
          : [Math.ceil((hi + 8) / 10) * 10, Math.floor((lo - 8) / 10) * 10];
    } else {
      range = defaultRange;
    }

    const normalizedSpec = {
      id: specId,
      kind: '1d',
      nucleus,
      ...(mhz ? { mhz } : {}),
      ...(solvent ? { solvent } : {}),
      range,
      peaks,
      ...(trace ? { trace } : {}),
    };
    spectra.push(normalizedSpec);
    coverParts.push(
      `${nucleus} NMR${mhz ? ` (${mhz} MHz)` : ''}${solvent ? `, ${solvent}` : ''}: ${peaks
        .map(p => (Array.isArray(p.span) ? `${p.span[0]}–${p.span[1]}` : p.ppm))
        .join(', ') || `${rawX.length} XY points`}`
    );
  }

  const primaryMolecule = molecules.find(m => m.molecule)?.molecule || null;
  const title = meta?.title || molecules[0]?.label || rawSpectra[0]?.info?.title || rawSpectra[0]?.display?.name || label || 'NMRium Dataset';
  const formula = meta?.formula || molecules[0]?.formula || null;

  const sources =
    Array.isArray(meta?.sources) && meta.sources.length
      ? meta.sources
      : [
          {
            id: 'nmrium',
            label: label || (typeof title === 'string' ? title : title?.en || title?.zh || 'NMRium JSON'),
            covers: coverParts.join('; ') || 'NMRium JSON dataset',
            digest: sha256Digest(rawText),
            format: 'nmrium',
          },
        ];

  return {
    format: 'nmrium',
    version: doc.version ?? null,
    title,
    shortTitle: meta?.shortTitle || null,
    formula,
    note: meta?.note || null,
    molecule: primaryMolecule,
    molecules,
    spectra,
    assignments,
    sources,
    meta,
  };
}

// ---------- 8. Live Open Database Connectors (NP-MRD & PubChem PUG-REST) ----------

function resolveFetchArgs(fetchImplOrOpts, maybeOpts) {
  if (typeof fetchImplOrOpts === 'function') {
    return { fetchImpl: fetchImplOrOpts, opts: maybeOpts || {} };
  }
  if (fetchImplOrOpts && typeof fetchImplOrOpts === 'object') {
    return {
      fetchImpl: fetchImplOrOpts.fetchImpl || globalThis.fetch,
      opts: fetchImplOrOpts,
    };
  }
  return { fetchImpl: globalThis.fetch, opts: maybeOpts || {} };
}

async function fetchJsonWithTimeout(url, fetchImpl, { timeoutMs = 15000, headers = {} } = {}) {
  if (typeof fetchImpl !== 'function') {
    const err = new Error('No fetch implementation available');
    err.code = 'NO_FETCH';
    throw err;
  }
  const ctrl = new AbortController();
  const timer = setTimeout(() => {
    const timeoutErr = new Error(`Request to ${url} timed out after ${timeoutMs} ms`);
    timeoutErr.name = 'TimeoutError';
    timeoutErr.code = 'ETIMEDOUT';
    ctrl.abort(timeoutErr);
  }, timeoutMs);

  try {
    const res = await fetchImpl(url, {
      signal: ctrl.signal,
      headers: {
        Accept: 'application/json',
        'User-Agent': 'nmr-walkthrough/3.0',
        ...headers,
      },
    });
    const rawText = typeof res.text === 'function' ? await res.text() : JSON.stringify(await res.json());
    if (!res.ok) {
      const err = new Error(`HTTP ${res.status}${res.statusText ? ` ${res.statusText}` : ''} from ${url}`);
      err.code = res.status === 404 ? 'NOT_FOUND' : 'HTTP_ERROR';
      err.status = res.status;
      err.url = url;
      err.body = rawText.slice(0, 500);
      throw err;
    }
    let json;
    try {
      json = JSON.parse(rawText);
    } catch (parseErr) {
      const err = new Error(`Failed to parse JSON from ${url}: ${parseErr.message}`);
      err.code = 'PARSE_ERROR';
      err.url = url;
      throw err;
    }
    return { json, rawText, status: res.status };
  } catch (err) {
    if (err?.name === 'AbortError' || err?.name === 'TimeoutError' || ctrl.signal.aborted) {
      const reason = ctrl.signal.reason;
      const te = new Error(reason instanceof Error ? reason.message : `Request to ${url} timed out after ${timeoutMs} ms`);
      te.code = 'ETIMEDOUT';
      te.url = url;
      throw te;
    }
    throw err;
  } finally {
    clearTimeout(timer);
  }
}

function parseFormulaDBE(formula) {
  const s = String(formula || '').replace(/\s+/g, '');
  if (!s || !/^([A-Z][a-z]?\d*)+$/.test(s)) return null;
  const counts = {};
  for (const [, el, n] of s.matchAll(/([A-Z][a-z]?)(\d*)/g)) {
    counts[el] = (counts[el] || 0) + (n ? Number(n) : 1);
  }
  const hal = (counts.F || 0) + (counts.Cl || 0) + (counts.Br || 0) + (counts.I || 0);
  return (counts.C || 0) - ((counts.H || 0) + hal) / 2 + (counts.N || 0) / 2 + 1;
}

function normalizeNPMRDSpectra(entry) {
  const rawList = entry?.spectra || entry?.nmr_spectra || entry?.data?.spectra || [];
  if (!Array.isArray(rawList)) return [];
  const spectra = [];
  for (let i = 0; i < rawList.length; i++) {
    const s = rawList[i];
    if (!s || typeof s !== 'object') continue;
    const nucleus = normalizeNucleus(s.nucleus || s.experiment_nucleus || s.type) || '1H';
    const mhz = Number(s.frequency || s.mhz || s.spectrometer_frequency) || null;
    const solvent = normalizeSolvent(s.solvent);
    const isPredicted = Boolean(s.predicted || s.is_predicted || /predict|simulat/i.test(String(s.source || s.method || '')));
    const rawPeaks = Array.isArray(s.peaks) ? s.peaks : Array.isArray(s.shifts) ? s.shifts : [];
    const pre = peakPrefixForNucleus(nucleus);
    const peaks = [];
    for (const pk of rawPeaks) {
      const ppm = Number(typeof pk === 'number' ? pk : pk?.ppm ?? pk?.shift ?? pk?.delta ?? pk?.x);
      if (!Number.isFinite(ppm)) continue;
      const item = { id: `${pre}${i > 0 ? i + '_' : ''}${peaks.length + 1}`, ppm };
      if (pk?.mult || pk?.multiplicity) item.mult = String(pk.mult || pk.multiplicity);
      if (Array.isArray(pk?.J) && pk.J.length) item.J = pk.J.map(Number).filter(Number.isFinite);
      if (Number.isFinite(pk?.nH) && pk.nH > 0) item.nH = pk.nH;
      if (pk?.atom || pk?.assignment) item.note = String(pk.atom || pk.assignment);
      if (isPredicted) item.predicted = true;
      peaks.push(item);
    }
    if (!peaks.length) continue;
    const xs = peaks.map(p => p.ppm);
    const range =
      nucleus === '1H'
        ? [Math.ceil((Math.max(...xs) + 0.4) * 2) / 2, Math.floor((Math.min(...xs) - 0.4) * 2) / 2]
        : [Math.ceil((Math.max(...xs) + 8) / 10) * 10, Math.floor((Math.min(...xs) - 8) / 10) * 10];
    spectra.push({
      id: spectrumIdForNucleus(nucleus, i),
      kind: '1d',
      nucleus,
      ...(mhz ? { mhz } : {}),
      ...(solvent ? { solvent } : {}),
      ...(isPredicted ? { predicted: true } : {}),
      range,
      peaks,
    });
  }
  return spectra;
}

/**
 * Fetch a natural product entry or search results from NP-MRD (Natural Products Magnetic Resonance Database).
 * Supports injectable `fetchImpl` for deterministic offline testing and AbortSignal timeout.
 */
export async function fetchNPMRD(idOrQuery, fetchImplOrOpts = globalThis.fetch, maybeOpts = {}) {
  const q = String(idOrQuery ?? '').trim();
  if (!q) {
    const err = new Error('Supply an NP-MRD accession ID (e.g. NP0000001) or search query');
    err.code = 'INVALID_INPUT';
    throw err;
  }
  const { fetchImpl, opts } = resolveFetchArgs(fetchImplOrOpts, maybeOpts);
  const timeoutMs = Number.isFinite(opts.timeoutMs) && opts.timeoutMs > 0 ? opts.timeoutMs : 15000;
  const baseUrl = String(opts.baseUrl || 'https://np-mrd.org').replace(/\/+$/, '');
  const isAccession = /^NP\d{5,}$/i.test(q);
  const cleanId = isAccession ? q.toUpperCase() : null;
  const apiUrl = isAccession
    ? `${baseUrl}/natural_products/${encodeURIComponent(cleanId)}.json`
    : `${baseUrl}/api/v1/search?query=${encodeURIComponent(q)}`;

  const { json, rawText } = await fetchJsonWithTimeout(apiUrl, fetchImpl, { timeoutMs });
  const accessedAt = new Date().toISOString();

  if (isAccession || (json && !Array.isArray(json) && !Array.isArray(json.results) && (json.accession || json.np_mrd_id || json.id || json.name))) {
    const entryId = String(json.accession || json.np_mrd_id || json.id || cleanId || q);
    const name = json.name || json.title || null;
    const formula = json.chemical_formula || json.formula || json.molecular_formula || null;
    const smiles = json.smiles || json.canonical_smiles || null;
    const inchikey = json.inchikey || json.inchi_key || null;
    const molecularWeight = Number(json.molecular_weight || json.average_molecular_weight || json.mw) || null;
    const spectra = normalizeNPMRDSpectra(json);
    const webUrl = `${baseUrl}/natural_products/${encodeURIComponent(entryId)}`;

    const coversParts = [`NP-MRD ${entryId}`];
    if (name) coversParts.push(name);
    if (formula) coversParts.push(formula);
    for (const sp of spectra) {
      coversParts.push(`${sp.nucleus} NMR${sp.predicted ? ' [predicted]' : ''}: ${sp.peaks.map(p => p.ppm).join(', ')}`);
    }

    const source = {
      id: `npmrd_${entryId.toLowerCase().replace(/[^a-z0-9_-]/g, '')}`,
      database: 'NP-MRD',
      databaseId: entryId,
      label: `NP-MRD ${entryId}${name ? ` (${name})` : ''}`,
      url: webUrl,
      apiUrl,
      accessedAt,
      covers: coversParts.join('; '),
      digest: sha256Digest(rawText),
    };

    return {
      database: 'NP-MRD',
      id: entryId,
      name,
      formula,
      dbe: parseFormulaDBE(formula),
      smiles,
      inchikey,
      molecularWeight,
      spectra,
      source,
      sources: [source],
      raw: json,
    };
  }

  // Search query response
  const results = Array.isArray(json) ? json : Array.isArray(json?.results) ? json.results : Array.isArray(json?.data) ? json.data : [];
  const source = {
    id: 'npmrd_search',
    database: 'NP-MRD',
    databaseId: q,
    label: `NP-MRD search "${q}"`,
    url: `${baseUrl}/search?query=${encodeURIComponent(q)}`,
    apiUrl,
    accessedAt,
    covers: `NP-MRD search "${q}" (${results.length} hits)`,
    digest: sha256Digest(rawText),
  };

  return {
    database: 'NP-MRD',
    query: q,
    results,
    spectra: [],
    source,
    sources: [source],
    raw: json,
  };
}

/**
 * Fetch compound properties & identifiers from PubChem PUG-REST API.
 * Auto-detects CID, InChIKey, SMILES, or compound name (override with `{ by }`).
 * Supports injectable `fetchImpl` and AbortSignal timeout.
 */
export async function fetchPubChemCompound(query, fetchImplOrOpts = globalThis.fetch, maybeOpts = {}) {
  const rawQ = String(query ?? '').trim();
  if (!rawQ) {
    const err = new Error('Supply a PubChem compound name, CID, SMILES, or InChIKey');
    err.code = 'INVALID_INPUT';
    throw err;
  }
  const { fetchImpl, opts } = resolveFetchArgs(fetchImplOrOpts, maybeOpts);
  const timeoutMs = Number.isFinite(opts.timeoutMs) && opts.timeoutMs > 0 ? opts.timeoutMs : 15000;
  const baseUrl = String(opts.baseUrl || 'https://pubchem.ncbi.nlm.nih.gov/rest/pug').replace(/\/+$/, '');

  let namespace = opts.by ? String(opts.by).toLowerCase() : null;
  let value = rawQ;
  if (!namespace) {
    const cidMatch = rawQ.match(/^(?:CID\s*[:#]?\s*)?(\d+)$/i);
    if (cidMatch) {
      namespace = 'cid';
      value = cidMatch[1];
    } else if (/^[A-Z]{14}-[A-Z]{10}-[A-Z]$/.test(rawQ)) {
      namespace = 'inchikey';
    } else if (/[=#()[\]\\/@]/.test(rawQ) && !/\s/.test(rawQ)) {
      namespace = 'smiles';
    } else {
      namespace = 'name';
    }
  }

  const props = [
    'MolecularFormula',
    'MolecularWeight',
    'ExactMass',
    'CanonicalSMILES',
    'IsomericSMILES',
    'ConnectivitySMILES',
    'InChI',
    'InChIKey',
    'IUPACName',
    'Title',
  ].join(',');

  const apiUrl = `${baseUrl}/compound/${encodeURIComponent(namespace)}/${encodeURIComponent(value)}/property/${props}/JSON`;
  const { json, rawText } = await fetchJsonWithTimeout(apiUrl, fetchImpl, { timeoutMs });
  const accessedAt = new Date().toISOString();

  const list = json?.PropertyTable?.Properties;
  if (!Array.isArray(list) || !list.length) {
    const err = new Error(`No PubChem compound found for ${namespace}="${value}"`);
    err.code = 'NOT_FOUND';
    err.url = apiUrl;
    throw err;
  }

  const prop = list[0];
  const cid = prop.CID != null ? Number(prop.CID) : null;
  const formula = prop.MolecularFormula || null;
  const molecularWeight = prop.MolecularWeight != null ? Number(prop.MolecularWeight) : null;
  const exactMass = prop.ExactMass != null ? Number(prop.ExactMass) : null;
  const canonicalSmiles = prop.CanonicalSMILES || prop.ConnectivitySMILES || prop.SMILES || null;
  const isomericSmiles = prop.IsomericSMILES || prop.SMILES || canonicalSmiles;
  const iupacName = prop.IUPACName || null;
  const title = prop.Title || iupacName || rawQ;
  const inchikey = prop.InChIKey || null;
  const inchi = prop.InChI || null;
  const webUrl = cid != null ? `https://pubchem.ncbi.nlm.nih.gov/compound/${cid}` : 'https://pubchem.ncbi.nlm.nih.gov/';

  const source = {
    id: cid != null ? `pubchem_${cid}` : 'pubchem',
    database: 'PubChem',
    databaseId: cid != null ? String(cid) : value,
    label: `PubChem${cid != null ? ` CID ${cid}` : ''}${title ? ` (${title})` : ''}`,
    url: webUrl,
    apiUrl,
    accessedAt,
    covers: [
      `PubChem${cid != null ? ` CID ${cid}` : ''}`,
      formula ? `Formula ${formula}` : null,
      exactMass ? `ExactMass ${exactMass}` : null,
      inchikey ? `InChIKey ${inchikey}` : null,
    ]
      .filter(Boolean)
      .join('; '),
    digest: sha256Digest(rawText),
  };

  return {
    database: 'PubChem',
    cid,
    name: title,
    iupacName,
    formula,
    dbe: parseFormulaDBE(formula),
    molecularWeight,
    exactMass,
    smiles: canonicalSmiles,
    isomericSmiles,
    inchi,
    inchikey,
    source,
    sources: [source],
    raw: prop,
  };
}

// ---------- 9. Optional Node.js Filesystem Convenience Wrapper (Lazy Dynamic Import) ----------

/**
 * Node.js-only convenience wrapper that reads a Bruker TopSpin experiment directory
 * (`acqus`, `fid`, `pdata/<procno>/procs`, `pdata/<procno>/1r`, `pdata/<procno>/title`)
 * into a `fileMap` and delegates to browser-safe `importBrukerDataset()`.
 */
export async function readBrukerDirectory(dirPath, { procno = 1, ...opts } = {}) {
  if (typeof process === 'undefined' || !process.versions?.node) {
    throw new Error('readBrukerDirectory() requires Node.js; use importBrukerDataset(fileMap) in browsers');
  }
  const fsMod = 'node:fs/promises';
  const pathMod = 'node:path';
  const { readFile } = await import(fsMod);
  const { join } = await import(pathMod);

  const tryRead = async (p, text = false) => {
    try {
      const data = await readFile(p, text ? 'utf8' : undefined);
      if (text) return data;
      return new Uint8Array(data.buffer, data.byteOffset, data.byteLength);
    } catch {
      return null;
    }
  };

  const pdataDir = join(dirPath, 'pdata', String(procno));
  const fileMap = {};
  const entries = [
    ['acqus', await tryRead(join(dirPath, 'acqus'), true)],
    ['fid', await tryRead(join(dirPath, 'fid'), false)],
    ['procs', await tryRead(join(pdataDir, 'procs'), true)],
    ['1r', await tryRead(join(pdataDir, '1r'), false)],
    ['title', await tryRead(join(pdataDir, 'title'), true)],
  ];
  for (const [k, v] of entries) {
    if (v != null) fileMap[k] = v;
  }
  return importBrukerDataset(fileMap, opts);
}

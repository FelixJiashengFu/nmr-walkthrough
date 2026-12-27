import test from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { mkdtempSync, mkdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';

import {
  VARIAN_STATUS,
  fetchNPMRD,
  fetchPubChemCompound,
  importBrukerDataset,
  parseBruker1r,
  parseBrukerFID,
  parseBrukerParams,
  parseJeolJDF,
  parseNMRiumJSON,
  parseVarianFID,
  parseVarianProcpar,
  readBrukerDirectory,
  sha256Hex as importerSha256,
} from '../lib/binary-importers.mjs';
import {
  exportNMRiumJSON,
  exportQuizPack,
  formatExperimentalText,
  moleculeToMolfileV2000,
  sha256Hex as exporterSha256,
  verifyQuizAnswer,
} from '../lib/journal-exporters.mjs';

const root = fileURLToPath(new URL('../', import.meta.url));
const loadExample = name => JSON.parse(readFileSync(join(root, 'examples', `${name}.json`), 'utf8'));

// ---------- Binary Fixture Builders ----------

function makeBruker1rBuffer(values, { littleEndian = true, dtypp = 0 } = {}) {
  const elemBytes = dtypp === 2 ? 8 : 4;
  const buf = new ArrayBuffer(values.length * elemBytes);
  const view = new DataView(buf);
  for (let i = 0; i < values.length; i++) {
    const off = i * elemBytes;
    if (dtypp === 2) view.setFloat64(off, values[i], littleEndian);
    else if (dtypp === 1) view.setFloat32(off, values[i], littleEndian);
    else view.setInt32(off, values[i], littleEndian);
  }
  return buf;
}

function makeBrukerFIDBuffer(re, im, { littleEndian = true, dtypa = 0 } = {}) {
  const n = re.length;
  const elemBytes = dtypa === 2 ? 8 : 4;
  const buf = new ArrayBuffer(n * 2 * elemBytes);
  const view = new DataView(buf);
  for (let i = 0; i < n; i++) {
    const off = i * 2 * elemBytes;
    if (dtypa === 2) {
      view.setFloat64(off, re[i], littleEndian);
      view.setFloat64(off + elemBytes, im[i], littleEndian);
    } else if (dtypa === 1) {
      view.setFloat32(off, re[i], littleEndian);
      view.setFloat32(off + elemBytes, im[i], littleEndian);
    } else {
      view.setInt32(off, re[i], littleEndian);
      view.setInt32(off + elemBytes, im[i], littleEndian);
    }
  }
  return buf;
}

function makeVarianFIDBuffer(
  blocksData,
  {
    status = VARIAN_STATUS.S_DATA | VARIAN_STATUS.S_FLOAT | VARIAN_STATUS.S_COMPLEX,
    ebytes = 4,
    versId = 65,
    nbheaders = 1,
    blockMeta = { scale: 0, index: 1, mode: 0, ctcount: 16, lpval: 0.5, rpval: -1.25, lvl: 0, tlt: 0 },
  } = {}
) {
  const nblocks = blocksData.length;
  const ntraces = blocksData[0].length;
  const np = blocksData[0][0].length; // total elements (re + im interleaved)
  const tbytes = np * ebytes;
  const bbytes = nbheaders * 28 + ntraces * tbytes;
  const buf = new ArrayBuffer(32 + nblocks * bbytes);
  const view = new DataView(buf);

  // 32-byte datafilehead (BIG-ENDIAN)
  view.setInt32(0, nblocks, false);
  view.setInt32(4, ntraces, false);
  view.setInt32(8, np, false);
  view.setInt32(12, ebytes, false);
  view.setInt32(16, tbytes, false);
  view.setInt32(20, bbytes, false);
  view.setInt16(24, versId, false);
  view.setUint16(26, status, false);
  view.setInt32(28, nbheaders, false);

  const isFloat = Boolean(status & VARIAN_STATUS.S_FLOAT);
  const is32 = Boolean(status & VARIAN_STATUS.S_32);

  let off = 32;
  for (let b = 0; b < nblocks; b++) {
    if (nbheaders >= 1) {
      view.setInt16(off, blockMeta.scale, false);
      view.setUint16(off + 2, status, false);
      view.setInt16(off + 4, b + 1, false);
      view.setInt16(off + 6, blockMeta.mode, false);
      view.setInt32(off + 8, blockMeta.ctcount, false);
      view.setFloat32(off + 12, blockMeta.lpval, false);
      view.setFloat32(off + 16, blockMeta.rpval, false);
      view.setFloat32(off + 20, blockMeta.lvl, false);
      view.setFloat32(off + 24, blockMeta.tlt, false);
    }
    let dataOff = off + nbheaders * 28;
    for (let t = 0; t < ntraces; t++) {
      const vals = blocksData[b][t];
      for (let k = 0; k < np; k++) {
        if (isFloat) view.setFloat32(dataOff + k * 4, vals[k], false);
        else if (is32 || ebytes === 4) view.setInt32(dataOff + k * 4, vals[k], false);
        else view.setInt16(dataOff + k * 2, vals[k], false);
      }
      dataOff += tbytes;
    }
    off += bbytes;
  }
  return buf;
}

function makeJeolJDFBuffer({
  endian = 1, // 1 = little-endian data, 0 = big-endian data
  dataType = 0, // 0 = float64, 1 = float32
  dataFormat = 1, // 1D
  axisType = 1, // 1 = real, 3 = complex
  unitBase = 26, // 26 = ppm, 13 = Hz, 28 = sec
  title = 'Vanillin JEOL 500MHz',
  axisTitle = '1H',
  start = 12.0,
  stop = -1.0,
  baseFreq = 500.159915,
  zeroPoint = 100.0,
  re = [1.25, 4.5, 9.75, 2.0],
  im = null,
} = {}) {
  const elemBytes = dataType === 1 ? 4 : 8;
  const nPoints = re.length;
  const dataStart = 1360;
  const dataLength = (im ? 2 : 1) * nPoints * elemBytes;
  const totalSize = dataStart + dataLength;
  const buf = new ArrayBuffer(totalSize);
  const bytes = new Uint8Array(buf);
  const view = new DataView(buf);

  const writeAscii = (str, offset, maxLen) => {
    for (let i = 0; i < Math.min(str.length, maxLen); i++) {
      bytes[offset + i] = str.charCodeAt(i) & 0x7f;
    }
  };

  // 1360-byte JEOL fixed header (always BIG-ENDIAN)
  writeAscii('JEOL.NMR', 0, 8);
  view.setUint8(8, endian);
  view.setUint8(9, 1); // major_version
  view.setUint16(10, 0, false); // minor_version
  view.setUint8(12, 1); // data_dimension_number = 1D
  view.setUint8(13, 1); // data_dimension_exist
  view.setUint8(14, ((dataType & 0x03) << 6) | (dataFormat & 0x3f));
  view.setUint8(15, 14); // JNM_ECX
  view.setUint8(16, 1); // translate[0]
  view.setUint8(24, axisType); // data_axis_type[0]
  view.setUint8(32, 0); // data_units[0].prefix
  view.setUint8(33, unitBase); // data_units[0].base
  writeAscii(title, 48, 124);
  view.setUint32(176, nPoints, false); // data_points[0]
  view.setUint32(208, 0, false); // data_offset_start[0]
  view.setUint32(240, 0, false); // data_offset_stop[0]
  view.setFloat64(272, start, false); // data_axis_start[0]
  view.setFloat64(336, stop, false); // data_axis_stop[0]
  writeAscii(axisTitle, 808, 32); // data_axis_titles[0]
  view.setFloat64(1064, baseFreq, false); // base_freq[0]
  view.setFloat64(1128, zeroPoint, false); // zero_point[0]
  view.setUint32(1284, dataStart, false); // data_start
  view.setUint32(1288, Math.floor(dataLength / 4294967296), false); // data_length hi
  view.setUint32(1292, dataLength >>> 0, false); // data_length lo
  view.setUint32(1320, Math.floor(totalSize / 4294967296), false); // total_size hi
  view.setUint32(1324, totalSize >>> 0, false); // total_size lo

  // Data section in `endian` byte order (1 = little-endian, 0 = big-endian)
  const le = endian === 1;
  for (let i = 0; i < nPoints; i++) {
    const off = dataStart + i * elemBytes;
    if (dataType === 1) view.setFloat32(off, re[i], le);
    else view.setFloat64(off, re[i], le);
  }
  if (im) {
    const imStart = dataStart + nPoints * elemBytes;
    for (let i = 0; i < nPoints; i++) {
      const off = imStart + i * elemBytes;
      if (dataType === 1) view.setFloat32(off, im[i], le);
      else view.setFloat64(off, im[i], le);
    }
  }
  return buf;
}

// ---------- 1. Browser Safety & Pure-JS SHA-256 ----------

test('Browser safety: zero top-level node:* imports or Buffer usage in journal-exporters.mjs and binary-importers.mjs', () => {
  const journalSrc = readFileSync(join(root, 'lib', 'journal-exporters.mjs'), 'utf8');
  const binarySrc = readFileSync(join(root, 'lib', 'binary-importers.mjs'), 'utf8');

  assert.equal(/\bfrom\s+['"]node:/.test(journalSrc), false);
  assert.equal(/\bnode:/.test(journalSrc), false);
  assert.equal(/\bBuffer\b/.test(journalSrc), false);

  assert.equal(/^\s*import\s+.*['"]node:/m.test(binarySrc), false);
  assert.equal(/\bBuffer\b/.test(binarySrc), false);

  // Verify pure-JS SHA-256 matches node:crypto bit-for-bit across edge cases
  const samples = [
    '',
    'abc',
    '¹H NMR (500 MHz, CDCl₃) δ 9.83 (s, 1H) ≈ 香草醛',
    'A'.repeat(200),
  ];
  for (const s of samples) {
    const expected = createHash('sha256').update(s, 'utf8').digest('hex');
    assert.equal(importerSha256(s), expected);
    assert.equal(exporterSha256(s), expected);
  }
});

// ---------- 2. Bruker TopSpin acqus/procs, 1r, fid, and Dataset Importer ----------

const SAMPLE_ACQUS = `##TITLE= Parameter file, TopSpin 4.1.4
##JCAMPDX= 5.0
$$ Mon Dec 26 12:00:00 2026
##$BF1= 500.13
##$BYTORDA= 0
##$DTYPA= 0
##$GRPDLY= 67.98
##$NUC1= <1H>
##$NS= 16
##$O1= 3088.5
##$PULPROG= <zg30>
##$SFO1= 500.1330885
##$SOLVENT= <CDCl3>
##$SW= 20.0
##$SW_h= 10002.6
##$TD= 16
##$TE= 298.15
##$TITLE= <Vanillin 1H 500MHz>
##$D= (0..3)
0 1.5 0.002 0.0001
##END=
`;

const SAMPLE_PROCS = `##TITLE= Parameter file, TopSpin 4.1.4
##$BYTORDP= 0
##$DTYPP= 0
##$NC_proc= -4
##$OFFSET= 12.0
##$SF= 500.0
##$SI= 8
##$SW_p= 7000.0
##$TITLE= <Vanillin 1H Processed>
##END=
`;

test('parseBrukerParams extracts all key acqus/procs scalars, strings, and multi-line arrays', () => {
  const a = parseBrukerParams(SAMPLE_ACQUS);
  assert.equal(a.SFO1, 500.1330885);
  assert.equal(a.SW_h, 10002.6);
  assert.equal(a.TD, 16);
  assert.equal(a.BYTORDA, 0);
  assert.equal(a.DTYPA, 0);
  assert.equal(a.GRPDLY, 67.98);
  assert.equal(a.SOLVENT, 'CDCl3');
  assert.equal(a.NUC1, '1H');
  assert.equal(a.PULPROG, 'zg30');
  assert.equal(a.TITLE, 'Vanillin 1H 500MHz');
  assert.deepEqual(a.D, [0, 1.5, 0.002, 0.0001]);

  const p = parseBrukerParams(SAMPLE_PROCS);
  assert.equal(p.BYTORDP, 0);
  assert.equal(p.DTYPP, 0);
  assert.equal(p.NC_proc, -4);
  assert.equal(p.OFFSET, 12.0);
  assert.equal(p.SF, 500.0);
  assert.equal(p.SI, 8);
  assert.equal(p.SW_p, 7000.0);
});

test('parseBruker1r decodes int32 NC_proc=-4, big-endian, float64, exact ppm axis, and single-point edge case', () => {
  // 8 int32 values scaled by 2^-4 (= 1/16)
  const rawInts = [16, 320, 1600, -48, 800, 0, 64, 160];
  const bufLE = makeBruker1rBuffer(rawInts, { littleEndian: true, dtypp: 0 });
  const r1 = parseBruker1r(bufLE, SAMPLE_PROCS, SAMPLE_ACQUS);

  assert.equal(r1.endian, 'little');
  assert.equal(r1.dataType, 'int32');
  assert.equal(r1.ncProc, -4);
  assert.equal(r1.scale, 1 / 16);
  assert.equal(r1.si, 8);
  assert.equal(r1.nucleus, '1H');
  assert.equal(r1.solvent, 'CDCl3');
  assert.equal(r1.sf, 500.0);
  // Exact NC_proc=-4 scaling: raw / 16
  assert.deepEqual([...r1.intensity], [1, 20, 100, -3, 50, 0, 4, 10]);

  // Exact ppm axis: SW_p / SF = 7000 / 500 = 14.0 ppm, OFFSET = 12.0, SI = 8 => step = 14 / 7 = 2.0 ppm
  assert.equal(r1.ppm.length, 8);
  assert.deepEqual([...r1.ppm], [12, 10, 8, 6, 4, 2, 0, -2]);
  assert.deepEqual(r1.range, [12, -2]);
  assert.match(r1.source.digest, /^sha256:[0-9a-f]{64}$/);

  // Big-endian float64 with positive NC_proc = 2 (val * 4)
  const rawF64 = [1.5, -2.25, 0.75, 4.0];
  const bufBE64 = makeBruker1rBuffer(rawF64, { littleEndian: false, dtypp: 2 });
  const r2 = parseBruker1r(bufBE64, { BYTORDP: 1, DTYPP: 2, NC_proc: 2, OFFSET: 200, SW_p: 25000, SF: 125, SI: 4 }, { NUC1: '13C' });
  assert.equal(r2.endian, 'big');
  assert.equal(r2.dataType, 'float64');
  assert.equal(r2.nucleus, '13C');
  assert.deepEqual([...r2.intensity], [6, -9, 3, 16]);
  assert.equal(r2.ppm[0], 200);
  assert.equal(r2.ppm[3], 0);

  // Single-point edge case (no NaN / Infinity)
  const singleBuf = makeBruker1rBuffer([160], { littleEndian: true, dtypp: 0 });
  const single = parseBruker1r(singleBuf, { BYTORDP: 0, DTYPP: 0, NC_proc: -4, OFFSET: 9.83, SW_p: 5000, SF: 500, SI: 1 });
  assert.deepEqual([...single.ppm], [9.83]);
  assert.deepEqual([...single.intensity], [10]);
  assert.ok(Number.isFinite(single.ppm[0]));

  // Empty buffer error
  assert.throws(() => parseBruker1r(new ArrayBuffer(0), SAMPLE_PROCS), RangeError);
});

test('parseBrukerFID decodes little-endian & big-endian interleaved complex FIDs with GRPDLY=67.98', () => {
  const re = [1000, 850, 620, 410, 200, 90, 30, 5];
  const im = [-100, 220, -340, 150, -60, 25, -10, 2];

  // Little-endian int32
  const bufLE = makeBrukerFIDBuffer(re, im, { littleEndian: true, dtypa: 0 });
  const fLE = parseBrukerFID(bufLE, SAMPLE_ACQUS);
  assert.equal(fLE.endian, 'little');
  assert.equal(fLE.dataType, 'int32');
  assert.equal(fLE.nComplex, 8);
  assert.equal(fLE.grpdly, 67.98);
  assert.equal(fLE.swHz, 10002.6);
  assert.equal(fLE.sfo1, 500.1330885);
  assert.ok(Math.abs(fLE.o1p - 3088.5 / 500.13) < 1e-6);
  assert.equal(fLE.solvent, 'CDCl3');
  assert.equal(fLE.nucleus, '1H');
  assert.equal(fLE.pulprog, 'zg30');
  assert.deepEqual([...fLE.re], re);
  assert.deepEqual([...fLE.im], im);

  // Big-endian int32
  const bufBE = makeBrukerFIDBuffer(re, im, { littleEndian: false, dtypa: 0 });
  const fBE = parseBrukerFID(bufBE, { ...parseBrukerParams(SAMPLE_ACQUS), BYTORDA: 1 });
  assert.equal(fBE.endian, 'big');
  assert.deepEqual([...fBE.re], re);
  assert.deepEqual([...fBE.im], im);

  // Big-endian float64 + legacy DSPFVS/DECIM group delay fallback
  const reF = [1.5, -0.25];
  const imF = [0.75, 2.125];
  const bufF64 = makeBrukerFIDBuffer(reF, imF, { littleEndian: false, dtypa: 2 });
  const f64 = parseBrukerFID(bufF64, { BYTORDA: 1, DTYPA: 2, TD: 4, SW_h: 5000, SFO1: 400.13, BF1: 400.13, DSPFVS: 12, DECIM: 32, NUC1: '1H' });
  assert.equal(f64.dataType, 'float64');
  assert.equal(f64.grpdly, 72.138);
  assert.deepEqual([...f64.re], reF);
  assert.deepEqual([...f64.im], imF);

  assert.throws(() => parseBrukerFID(new ArrayBuffer(0), SAMPLE_ACQUS), RangeError);
});

test('importBrukerDataset (browser fileMap) and readBrukerDirectory (Node fs wrapper)', async () => {
  const buf1r = makeBruker1rBuffer([0, 32, 1600, 64, 0, 800, 16, 0], { littleEndian: true, dtypp: 0 });
  const bufFid = makeBrukerFIDBuffer([100, 50, 20, 5], [10, -20, 8, -2], { littleEndian: true, dtypa: 0 });

  const fileMap = new Map([
    ['exp1/acqus', SAMPLE_ACQUS],
    ['exp1/fid', bufFid],
    ['exp1/pdata/1/procs', SAMPLE_PROCS],
    ['exp1/pdata/1/1r', buf1r],
    ['exp1/pdata/1/title', 'Vanillin 1H CDCl3'],
  ]);
  const ds = importBrukerDataset(fileMap);
  assert.equal(ds.format, 'bruker');
  assert.equal(ds.title, 'Vanillin 1H CDCl3');
  assert.equal(ds.nucleus, '1H');
  assert.equal(ds.solvent, 'CDCl3');
  assert.equal(ds.spectra.length, 1);
  assert.ok(ds.spectra[0].trace.q16.length > 0);
  assert.equal(ds.spectra[0].peaks.length, 2); // local maxima at index 2 (ppm=8) and index 5 (ppm=2)
  assert.equal(ds.spectra[0].peaks[0].ppm, 8);
  assert.equal(ds.spectra[0].peaks[1].ppm, 2);
  assert.equal(ds.fid.nComplex, 4);
  assert.equal(ds.sources.length, 2);

  // Test optional Node directory reader on temp folder
  const dir = mkdtempSync(join(tmpdir(), 'nmr-bruker-'));
  try {
    mkdirSync(join(dir, 'pdata', '1'), { recursive: true });
    writeFileSync(join(dir, 'acqus'), SAMPLE_ACQUS);
    writeFileSync(join(dir, 'fid'), new Uint8Array(bufFid));
    writeFileSync(join(dir, 'pdata', '1', 'procs'), SAMPLE_PROCS);
    writeFileSync(join(dir, 'pdata', '1', '1r'), new Uint8Array(buf1r));
    writeFileSync(join(dir, 'pdata', '1', 'title'), 'Disk Bruker Test');
    const diskDs = await readBrukerDirectory(dir);
    assert.equal(diskDs.title, 'Disk Bruker Test');
    assert.equal(diskDs.processed.si, 8);
    assert.equal(diskDs.fid.nComplex, 4);
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
});

// ---------- 3. Varian / Agilent procpar & fid ----------

const SAMPLE_PROCPAR = `sfrq 1 1 1e+18 0 0 2 1 1 1 64
1 499.78
0
sw 1 1 5e+06 10 0 2 1 0 1 64
1 6000
0
np 1 1 524288 32 2 2 1 0 1 64
1 8
0
solvent 2 2 10 0 0 2 1 0 1 64
1 "cdcl3"
0
tn 2 2 8 0 0 2 1 0 1 64
1 "H1"
0
rfl 1 1 1e+09 -1e+09 0 4 1 0 1 64
1 1000
0
rfp 1 1 1e+09 -1e+09 0 4 1 0 1 64
1 0
0
nt 1 1 1e+09 1 1 2 1 0 1 64
1 32
0
temp 1 1 200 -100 0.1 2 1 0 1 64
1 25.0
0
`;

test('parseVarianProcpar and parseVarianFID decode float32, int32, int16 big-endian layouts accurately', () => {
  const pp = parseVarianProcpar(SAMPLE_PROCPAR);
  assert.equal(pp.sfrq, 499.78);
  assert.equal(pp.sw, 6000);
  assert.equal(pp.np, 8);
  assert.equal(pp.solvent, 'CDCl3');
  assert.equal(pp.tn, 'H1');
  assert.equal(pp.nucleus, '1H');
  assert.equal(pp.rfl, 1000);
  assert.equal(pp.rfp, 0);
  assert.equal(pp.nt, 32);
  assert.equal(pp.temp, 25.0);

  // float32 big-endian interleaved complex FID
  const traceFloat = [1.5, -0.5, 2.25, 3.75, -4.125, 0.0, 0.5, -1.25];
  const bufF32 = makeVarianFIDBuffer([[traceFloat]], {
    status: VARIAN_STATUS.S_DATA | VARIAN_STATUS.S_FLOAT | VARIAN_STATUS.S_COMPLEX,
    ebytes: 4,
  });
  const vf = parseVarianFID(bufF32, pp);
  assert.equal(vf.format, 'varian-fid');
  assert.equal(vf.dataType, 'float32');
  assert.equal(vf.endian, 'big');
  assert.equal(vf.statusFlags.S_DATA, true);
  assert.equal(vf.statusFlags.S_FLOAT, true);
  assert.equal(vf.statusFlags.S_COMPLEX, true);
  assert.equal(vf.statusFlags.S_SPEC, false);
  assert.equal(vf.nComplex, 4);
  assert.deepEqual([...vf.re], [1.5, 2.25, -4.125, 0.5]);
  assert.deepEqual([...vf.im], [-0.5, 3.75, 0.0, -1.25]);
  assert.equal(vf.blocks[0].header.ctcount, 16);
  assert.equal(vf.blocks[0].header.lpval, 0.5);
  assert.equal(vf.blocks[0].header.rpval, -1.25);
  assert.ok(Math.abs(vf.ppmRange[0] - 5000 / 499.78) < 1e-6);
  assert.ok(Math.abs(vf.ppmRange[1] - -1000 / 499.78) < 1e-6);
  assert.equal(vf.nucleus, '1H');
  assert.equal(vf.solvent, 'CDCl3');

  // int32 big-endian
  const bufI32 = makeVarianFIDBuffer([[[100000, -200000, 300000, -400000]]], {
    status: VARIAN_STATUS.S_DATA | VARIAN_STATUS.S_32 | VARIAN_STATUS.S_COMPLEX,
    ebytes: 4,
  });
  const vi32 = parseVarianFID(bufI32);
  assert.equal(vi32.dataType, 'int32');
  assert.deepEqual([...vi32.re], [100000, 300000]);
  assert.deepEqual([...vi32.im], [-200000, -400000]);

  // int16 big-endian, 2 blocks
  const bufI16 = makeVarianFIDBuffer(
    [
      [[120, -45, 300, 15]],
      [[60, -20, 150, 5]],
    ],
    {
      status: VARIAN_STATUS.S_DATA | VARIAN_STATUS.S_COMPLEX,
      ebytes: 2,
    }
  );
  const vi16 = parseVarianFID(bufI16);
  assert.equal(vi16.dataType, 'int16');
  assert.equal(vi16.blocks.length, 2);
  assert.deepEqual([...vi16.blocks[1].traces[0].re], [60, 150]);
  assert.deepEqual([...vi16.blocks[1].traces[0].im], [-20, 5]);

  // Truncated buffer error
  assert.throws(() => parseVarianFID(new ArrayBuffer(16)), RangeError);
});

// ---------- 4. JEOL Delta `.jdf` 1D Parser ----------

test('parseJeolJDF decodes 1360-byte header + little-endian/big-endian float64 real & complex data', () => {
  // Real little-endian float64, ppm axis [12.0 -> 0.0], 5 points => [12, 9, 6, 3, 0]
  const re = [0.25, 1.5, 12.75, 3.0, 0.5];
  const jdfLE = makeJeolJDFBuffer({
    endian: 1,
    dataType: 0,
    axisType: 1,
    unitBase: 26, // ppm
    title: 'Vanillin JEOL 1H',
    axisTitle: '1H',
    start: 12.0,
    stop: 0.0,
    baseFreq: 500.16,
    zeroPoint: 4.0,
    re,
  });
  const rLE = parseJeolJDF(jdfLE);
  assert.equal(rLE.format, 'jeol-jdf');
  assert.equal(rLE.header.file_identifier, 'JEOL.NMR');
  assert.equal(rLE.header.endian, 1);
  assert.equal(rLE.header.endianLabel, 'little');
  assert.equal(rLE.header.data_dimension_number, 1);
  assert.equal(rLE.header.data_start, 1360);
  assert.equal(rLE.header.data_length, 40);
  assert.equal(rLE.nucleus, '1H');
  assert.equal(rLE.mhz, 500.16);
  assert.equal(rLE.isComplex, false);
  assert.deepEqual([...rLE.ppm], [12, 9, 6, 3, 0]);
  assert.deepEqual([...rLE.re], re);
  assert.equal(rLE.spectra.length, 1);
  assert.equal(rLE.spectra[0].peaks[0].ppm, 6);
  assert.match(rLE.sources[0].digest, /^sha256:[0-9a-f]{64}$/);

  // Complex big-endian float64, Hz axis converted via base_freq (500 MHz: 5000 Hz -> 10 ppm, 0 Hz -> 0 ppm)
  const im = [-0.5, 0.25, 1.0, -0.75, 0.125];
  const jdfBE = makeJeolJDFBuffer({
    endian: 0,
    dataType: 0,
    axisType: 3, // complex
    unitBase: 13, // Hz
    axisTitle: '13C',
    start: 20000,
    stop: 0,
    baseFreq: 100.0,
    re,
    im,
  });
  const rBE = parseJeolJDF(jdfBE);
  assert.equal(rBE.header.endianLabel, 'big');
  assert.equal(rBE.nucleus, '13C');
  assert.equal(rBE.isComplex, true);
  assert.deepEqual([...rBE.ppm], [200, 150, 100, 50, 0]);
  assert.deepEqual([...rBE.re], re);
  assert.deepEqual([...rBE.im], im);

  // Single-point JEOL spectrum (no NaN)
  const jdf1 = makeJeolJDFBuffer({ re: [42.5], start: 7.26, stop: 7.26 });
  const r1 = parseJeolJDF(jdf1);
  assert.deepEqual([...r1.ppm], [7.26]);
  assert.deepEqual([...r1.re], [42.5]);

  // Invalid magic identifier / truncated header
  const badBuf = new ArrayBuffer(1360);
  assert.throws(() => parseJeolJDF(badBuf), /JEOL\.NMR/);
  assert.throws(() => parseJeolJDF(new ArrayBuffer(100)), RangeError);
});

// ---------- 5. NMRium Export -> Import Round-Trip (Vanillin & Ibuprofen) ----------

test('NMRium v4 export -> import round-trip on vanillin.json and ibuprofen.json', () => {
  for (const name of ['vanillin', 'ibuprofen']) {
    const spec = loadExample(name);
    const exported = exportNMRiumJSON(spec);

    assert.equal(exported.version, 4);
    assert.equal(exported.data.spectra.length, spec.spectra.length);
    assert.equal(exported.data.molecules.length, 1);
    assert.match(exported.data.molecules[0].molfile, /V2000/);
    assert.match(exported.data.molecules[0].molfile, /M  END/);
    assert.equal(exported.nmrWalkthroughMeta.formula, spec.formula);

    // Round-trip through JSON string serialization
    const serialized = exportNMRiumJSON(spec, { stringify: true });
    const reimported = parseNMRiumJSON(serialized);

    assert.equal(reimported.format, 'nmrium');
    assert.equal(reimported.version, 4);
    assert.equal(reimported.formula, spec.formula);
    assert.equal(reimported.spectra.length, spec.spectra.length);
    assert.equal(reimported.molecule.atoms.length, spec.molecule.atoms.length);
    assert.equal(reimported.molecule.bonds.length, spec.molecule.bonds.length);

    // Verify 1H and 13C peaks round-trip with shifts, spans, multiplicities, J couplings, est/Jest flags
    const origH1 = spec.spectra.find(s => s.id === 'h1');
    const rtH1 = reimported.spectra.find(s => s.id === 'h1');
    assert.equal(rtH1.mhz, origH1.mhz);
    assert.equal(rtH1.peaks.length, origH1.peaks.length);
    for (let i = 0; i < origH1.peaks.length; i++) {
      const a = origH1.peaks[i];
      const b = rtH1.peaks[i];
      assert.equal(b.id, a.id);
      if (a.span) assert.deepEqual(b.span, a.span);
      else assert.equal(b.ppm, a.ppm);
      assert.equal(b.mult, a.mult);
      if (a.J) assert.deepEqual(b.J, a.J);
      if (a.nH) assert.equal(b.nH, a.nH);
      assert.equal(Boolean(b.Jest), Boolean(a.Jest));
      assert.equal(Boolean(b.est), Boolean(a.est));
    }

    // Verify 2D spectra round-trip
    const orig2D = spec.spectra.filter(s => s.kind === '2d');
    const rt2D = reimported.spectra.filter(s => s.kind === '2d');
    assert.equal(rt2D.length, orig2D.length);
    for (let i = 0; i < orig2D.length; i++) {
      assert.equal(rt2D[i].type, orig2D[i].type);
      assert.equal(rt2D[i].peaks.length, orig2D[i].peaks.length);
      assert.equal(rt2D[i].peaks[0].x, orig2D[i].peaks[0].x);
      assert.equal(rt2D[i].peaks[0].y, orig2D[i].peaks[0].y);
    }

    // Also test generic external NMRium import with nmrWalkthroughMeta stripped!
    const stripped = { version: 4, data: exported.data };
    const ext = parseNMRiumJSON(stripped);
    assert.equal(ext.spectra.length, spec.spectra.length);
    assert.equal(ext.molecule.atoms.length, spec.molecule.atoms.length);
    assert.equal(ext.molecule.bonds.length, spec.molecule.bonds.length);
    assert.ok(ext.sources[0].digest.startsWith('sha256:'));
  }

  // Test external NMRium with raw XY trace (`data.x`, `data.re`)
  const xyDoc = {
    version: 4,
    data: {
      spectra: [
        {
          id: 'sp_raw',
          info: { dimension: 1, nucleus: '1H', originFrequency: 400, solvent: 'CDCl3', isFt: true },
          data: { x: [10, 9, 8, 7, 6], re: [0.1, 0.2, 5.0, 0.3, 0.1] },
          ranges: {
            values: [
              {
                id: 'r1',
                from: 7.9,
                to: 8.1,
                integration: 1,
                signals: [{ id: 's1', delta: 8.0, multiplicity: 'd', js: [{ coupling: 7.5 }], diaIDs: ['H-2'] }],
              },
            ],
          },
        },
      ],
      molecules: [{ id: 'm1', molfile: moleculeToMolfileV2000(loadExample('vanillin').molecule, 'Vanillin') }],
    },
  };
  const parsedXY = parseNMRiumJSON(xyDoc);
  assert.equal(parsedXY.spectra[0].peaks[0].ppm, 8.0);
  assert.deepEqual(parsedXY.spectra[0].peaks[0].J, [7.5]);
  assert.equal(parsedXY.assignments.s1, 'H-2');
  assert.ok(parsedXY.spectra[0].trace.q16.length > 0);
});

// ---------- 6. Publication Experimental Formatter (All 6 Styles) ----------

test('formatExperimentalText formats vanillin and ethyl-crotonate across acs, rsc, angewandte, markdown, latex, html', () => {
  const vanillin = loadExample('vanillin');
  const crotonate = loadExample('ethyl-crotonate');
  const ibuprofen = loadExample('ibuprofen');

  // ACS — Vanillin
  const vanAcs = formatExperimentalText(vanillin, { style: 'acs' });
  assert.match(vanAcs, /^¹H NMR \(500 MHz, CDCl₃\) δ 9\.83 \(s, 1H\), 7\.43 \(m, 2H\), 7\.05 \(d, J ≈ 8\.2 Hz, 1H\), 6\.29 \(s, 1H\), 3\.97 \(s, 3H\)\./);
  assert.match(vanAcs, /¹³C NMR \(125 MHz, CDCl₃\) δ 191\.0, 151\.7, 147\.2, 129\.9, 127\.6, 114\.4, 108\.7, 56\.1\./);
  assert.match(vanAcs, /Note: Values marked ≈/);
  assert.match(vanAcs, /Source:.*Utah/);
  // Residual solvent peaks (CHCl3 7.27, CDCl3 77.0) excluded by default
  assert.equal(vanAcs.includes('7.27'), false);
  assert.equal(vanAcs.includes('77.0'), false);

  // RSC — Vanillin & Ethyl Crotonate (integral first!)
  const vanRsc = formatExperimentalText(vanillin, { style: 'rsc' });
  assert.match(vanRsc, /^δH \(500 MHz, CDCl3\) 9\.83 \(1H, s\), 7\.43 \(2H, m\), 7\.05 \(1H, d, J ≈ 8\.2 Hz\), 6\.29 \(1H, s\), 3\.97 \(3H, s\)\./);
  assert.match(vanRsc, /δC \(125 MHz, CDCl3\) 191\.0,/);

  // Angewandte — Ethyl Crotonate (colon, δ =, trailing ppm., ≈144.5 preserved!)
  const crotAng = formatExperimentalText(crotonate, { style: 'angewandte' });
  assert.match(crotAng, /¹H NMR \(500 MHz, CDCl₃\): δ = 6\.98 \(dq, J ≈ 15\.5, 6\.9 Hz, 1H\), 5\.84 \(dq, J ≈ 15\.5, 1\.7 Hz, 1H\), 4\.18 \(q, J ≈ 7\.1 Hz, 2H\), 1\.88 \(dd, J ≈ 6\.9, 1\.7 Hz, 3H\), 1\.28 \(t, J ≈ 7\.1 Hz, 3H\) ppm\./);
  assert.match(crotAng, /¹³C NMR \(125 MHz, CDCl₃\): δ = 166\.6, ≈144\.5, 122\.8, 60\.1, 17\.9, 14\.3 ppm\./);

  // Markdown — Ethyl Crotonate
  const crotMd = formatExperimentalText(crotonate, { style: 'markdown' });
  assert.match(crotMd, /\*\*¹H NMR\*\* \(500 MHz, CDCl₃\): \*δ\* 6\.98 \(\*dq\*, \*J\* ≈ 15\.5, 6\.9 Hz, 1H\)/);
  assert.match(crotMd, /≈144\.5/);

  // LaTeX — Ethyl Crotonate
  const crotTex = formatExperimentalText(crotonate, { style: 'latex' });
  assert.match(crotTex, /\$\^\{1\}\\mathrm\{H\}\$ NMR \(500~MHz, \$\\mathrm\{CDCl_\{3\}\}\$\): \$\\delta\$ 6\.98 \(dq, \$\\textit\{J\} \\approx 15\.5, 6\.9\$~Hz, 1H\)/);
  assert.match(crotTex, /\$\\approx\$144\.5/);

  // HTML — Vanillin & Ethyl Crotonate (proper <sup>, <sub>, <i>J</i>, <i>s</i>, <i>d</i>, <i>dd</i>)
  const vanHtml = formatExperimentalText(vanillin, { style: 'html' });
  assert.match(vanHtml, /<sup>1<\/sup>H NMR \(500 MHz, CDCl<sub>3<\/sub>\) δ 9\.83 \(<i>s<\/i>, 1H\)/);
  assert.match(vanHtml, /7\.05 \(<i>d<\/i>, <i>J<\/i> ≈ 8\.2 Hz, 1H\)/);
  assert.match(vanHtml, /<sup>13<\/sup>C NMR/);

  const crotHtml = formatExperimentalText(crotonate, { style: 'html' });
  assert.match(crotHtml, /1\.88 \(<i>dd<\/i>, <i>J<\/i> ≈ 6\.9, 1\.7 Hz, 3H\)/);
  assert.match(crotHtml, /≈144\.5/);

  // Ibuprofen: unsorted J ([6.3, 6.7] -> 6.7, 6.3 Hz), span (7.46–6.83), and 2C counts
  const ibuAcs = formatExperimentalText(ibuprofen, { style: 'acs' });
  assert.match(ibuAcs, /7\.46–6\.83 \(m, 4H\)/);
  assert.match(ibuAcs, /1\.89 \(septt, J = 6\.7, 6\.3 Hz, 1H\)/);
  assert.match(ibuAcs, /129\.5 \(2C\)/);

  // Multi-nucleus canonical grouping: 1H -> 13C -> 19F -> 31P, peaks auto-sorted descending
  const multiSpec = {
    spectra: [
      { id: 'p31', kind: '1d', nucleus: '31P', mhz: 162, solvent: 'CDCl3', peaks: [{ id: 'p1', ppm: -12.4 }, { id: 'p2', ppm: 28.7 }] },
      { id: 'f19', kind: '1d', nucleus: '19F', mhz: 376, solvent: 'CDCl3', peaks: [{ id: 'f1', ppm: -114.2, mult: 's' }] },
      { id: 'c13', kind: '1d', nucleus: '13C', mhz: 101, solvent: 'CDCl3', peaks: [{ id: 'c1', ppm: 14.1 }, { id: 'c2', ppm: 162.8, mult: 'd', J: [248.5] }] },
      { id: 'h1', kind: '1d', nucleus: '1H', mhz: 400, solvent: 'CDCl3', peaks: [{ id: 'h1', ppm: 1.25, mult: 't', J: [7.1], nH: 3 }, { id: 'h2', ppm: 7.45, mult: 'dd', J: [1.9, 8.1], nH: 1 }] },
    ],
  };
  const multiAcs = formatExperimentalText(multiSpec, { style: 'acs', includeSources: false });
  const lines = multiAcs.split('\n');
  assert.equal(lines.length, 4);
  assert.match(lines[0], /^¹H NMR .* 7\.45 \(dd, J = 8\.1, 1\.9 Hz, 1H\), 1\.25 \(t, J = 7\.1 Hz, 3H\)\.$/);
  assert.match(lines[1], /^¹³C NMR .* 162\.8 \(d, J = 248\.5 Hz\), 14\.1\.$/);
  assert.match(lines[2], /^¹⁹F NMR \(376 MHz, CDCl₃\) δ -114\.2 \(s\)\.$/);
  assert.match(lines[3], /^³¹P NMR \(162 MHz, CDCl₃\) δ 28\.7, -12\.4\.$/);

  assert.equal(formatExperimentalText({ spectra: [] }), '');
  assert.throws(() => formatExperimentalText(vanillin, { style: 'unknown' }), /Unsupported experimental style/);
});

// ---------- 7. Live NP-MRD & PubChem Connectors (Mocked Offline fetchImpl) ----------

test('fetchNPMRD handles accession success, search query, 404 NOT_FOUND, and AbortSignal timeout', async () => {
  const calledUrls = [];
  const mockFetch = async (url, init) => {
    calledUrls.push(url);
    assert.ok(init.signal instanceof AbortSignal);
    if (url.includes('NP0000001.json')) {
      const payload = {
        accession: 'NP0000001',
        name: 'Vanillin',
        chemical_formula: 'C8H8O3',
        smiles: 'COc1cc(C=O)ccc1O',
        inchikey: 'MWOOGOJBHIARFG-UHFFFAOYSA-N',
        molecular_weight: 152.15,
        spectra: [
          {
            nucleus: '1H',
            frequency: 500,
            solvent: 'CDCl3',
            predicted: false,
            peaks: [{ ppm: 9.83, mult: 's', nH: 1 }, { ppm: 3.97, mult: 's', nH: 3 }],
          },
          {
            nucleus: '13C',
            frequency: 125,
            solvent: 'CDCl3',
            predicted: true,
            peaks: [{ ppm: 191.0 }, { ppm: 56.1 }],
          },
        ],
      };
      return { ok: true, status: 200, text: async () => JSON.stringify(payload) };
    }
    if (url.includes('/api/v1/search')) {
      return { ok: true, status: 200, text: async () => JSON.stringify({ results: [{ accession: 'NP0000001', name: 'Vanillin' }] }) };
    }
    return { ok: false, status: 404, statusText: 'Not Found', text: async () => 'Not Found' };
  };

  const entry = await fetchNPMRD('NP0000001', mockFetch);
  assert.equal(entry.database, 'NP-MRD');
  assert.equal(entry.id, 'NP0000001');
  assert.equal(entry.name, 'Vanillin');
  assert.equal(entry.formula, 'C8H8O3');
  assert.equal(entry.dbe, 5);
  assert.equal(entry.spectra.length, 2);
  assert.equal(entry.spectra[0].predicted, undefined);
  assert.equal(entry.spectra[1].predicted, true); // predicted flag strictly preserved
  assert.equal(entry.source.databaseId, 'NP0000001');
  assert.equal(entry.source.url, 'https://np-mrd.org/natural_products/NP0000001');
  assert.ok(Date.parse(entry.source.accessedAt) > 0);
  assert.match(entry.source.digest, /^sha256:[0-9a-f]{64}$/);

  const search = await fetchNPMRD('vanillin', mockFetch);
  assert.equal(search.results.length, 1);
  assert.match(calledUrls[1], /\/api\/v1\/search\?query=vanillin/);

  await assert.rejects(
    () => fetchNPMRD('NP9999999', mockFetch),
    err => err.code === 'NOT_FOUND' && err.status === 404
  );

  // Timeout via AbortSignal
  const slowFetch = (_url, { signal }) =>
    new Promise((_resolve, reject) => {
      signal.addEventListener('abort', () => reject(signal.reason || new DOMException('Aborted', 'AbortError')));
    });
  await assert.rejects(
    () => fetchNPMRD('NP0000001', slowFetch, { timeoutMs: 25 }),
    err => err.code === 'ETIMEDOUT'
  );

  await assert.rejects(() => fetchNPMRD('', mockFetch), err => err.code === 'INVALID_INPUT');
});

test('fetchPubChemCompound resolves name/CID/InChIKey/SMILES with provenance and handles 404 & timeout', async () => {
  const seen = [];
  const mockFetch = async (url, init) => {
    seen.push(url);
    assert.ok(init.signal instanceof AbortSignal);
    if (url.includes('/notfound_xyz/')) {
      return { ok: false, status: 404, statusText: 'PUGREST.NotFound', text: async () => '{"Fault":{"Code":"PUGREST.NotFound"}}' };
    }
    if (url.includes('/badjson/')) {
      return { ok: true, status: 200, text: async () => '{invalid json' };
    }
    return {
      ok: true,
      status: 200,
      text: async () =>
        JSON.stringify({
          PropertyTable: {
            Properties: [
              {
                CID: 1183,
                MolecularFormula: 'C8H8O3',
                MolecularWeight: '152.15',
                ExactMass: '152.04734411',
                ConnectivitySMILES: 'COC1=C(C=CC(=C1)C=O)O',
                InChI: 'InChI=1S/C8H8O3/c1-11-8-4-6(5-9)2-3-7(8)10/h2-5,10H,1H3',
                InChIKey: 'MWOOGOJBHIARFG-UHFFFAOYSA-N',
                IUPACName: '4-hydroxy-3-methoxybenzaldehyde',
                Title: 'Vanillin',
              },
            ],
          },
        }),
    };
  };

  const byName = await fetchPubChemCompound('vanillin', mockFetch);
  assert.equal(byName.cid, 1183);
  assert.equal(byName.name, 'Vanillin');
  assert.equal(byName.formula, 'C8H8O3');
  assert.equal(byName.dbe, 5);
  assert.equal(byName.smiles, 'COC1=C(C=CC(=C1)C=O)O');
  assert.equal(byName.inchikey, 'MWOOGOJBHIARFG-UHFFFAOYSA-N');
  assert.equal(byName.source.database, 'PubChem');
  assert.equal(byName.source.databaseId, '1183');
  assert.equal(byName.source.url, 'https://pubchem.ncbi.nlm.nih.gov/compound/1183');
  assert.ok(Date.parse(byName.source.accessedAt) > 0);
  assert.match(seen[0], /\/compound\/name\/vanillin\//);

  await fetchPubChemCompound('1183', mockFetch);
  assert.match(seen[1], /\/compound\/cid\/1183\//);

  await fetchPubChemCompound('MWOOGOJBHIARFG-UHFFFAOYSA-N', mockFetch);
  assert.match(seen[2], /\/compound\/inchikey\/MWOOGOJBHIARFG-UHFFFAOYSA-N\//);

  await fetchPubChemCompound('COc1cc(C=O)ccc1O', mockFetch);
  assert.match(seen[3], /\/compound\/smiles\//);

  await assert.rejects(() => fetchPubChemCompound('notfound_xyz', mockFetch), err => err.code === 'NOT_FOUND' && err.status === 404);
  await assert.rejects(() => fetchPubChemCompound('badjson', mockFetch), err => err.code === 'PARSE_ERROR');

  const slowFetch = (_url, { signal }) =>
    new Promise((_resolve, reject) => {
      signal.addEventListener('abort', () => reject(new DOMException('Aborted', 'AbortError')));
    });
  await assert.rejects(() => fetchPubChemCompound('vanillin', slowFetch, { timeoutMs: 25 }), err => err.code === 'ETIMEDOUT');
});

// ---------- 8. Student Quiz / Blind-Exam Pack (Zero Spoiler Leaks + SHA-256 Verification) ----------

test('exportQuizPack strips all spoilers in blind mode across vanillin, ibuprofen, and ethyl-crotonate with verifiable SHA-256 rubric', () => {
  const cases = [
    {
      name: 'vanillin',
      formula: 'C8H8O3',
      dbe: 5,
      forbidden: ['vanillin', '香草醛', '4-hydroxy', 'methoxy', 'benzaldehyde', 'utah', 'hCHO', 'hOMe', 'hOH', 'OH / 151.7', '"molecule"', '"steps"'],
      accepted: ['vanillin', '4-hydroxy-3-methoxybenzaldehyde', '香草醛', '4-羟基-3-甲氧基苯甲醛'],
      rejected: ['ibuprofen', 'aspirin', 'benzaldehyde'],
    },
    {
      name: 'ibuprofen',
      formula: 'C13H18O2',
      dbe: 5,
      forbidden: ['ibuprofen', '布洛芬', 'propanoic', 'oxinst', 'H3/H4', 'H9/H10', 'hOH', 'hAr', '"molecule"'],
      accepted: ['ibuprofen', '布洛芬', '2-[4-(2-methylpropyl)phenyl]propanoic acid'],
      rejected: ['vanillin', 'naproxen'],
    },
    {
      name: 'ethyl-crotonate',
      formula: 'C6H10O2',
      dbe: 2,
      forbidden: ['crotonate', '巴豆酸', 'but-2-enoate', "H1'/H2'", 'H3/H4', '"molecule"'],
      accepted: ['ethyl crotonate', '巴豆酸乙酯', 'ethyl (E)-but-2-enoate'],
      rejected: ['methyl acrylate', 'vanillin'],
    },
  ];

  for (const tc of cases) {
    const spec = loadExample(tc.name);
    const pack = exportQuizPack(spec);
    const quizJson = JSON.stringify(pack.quiz);
    const quizLower = quizJson.toLowerCase();

    assert.equal(pack.quiz.mode, 'blind');
    assert.equal(pack.quiz.formula, tc.formula);
    assert.equal(pack.quiz.dbe, tc.dbe);
    assert.equal(pack.quiz.molecule, undefined);
    assert.ok(pack.quiz.spectra.length > 0);
    assert.ok(pack.quiz.peakTables.length > 0);
    assert.equal(pack.quiz.verification.algorithm, 'SHA-256');
    assert.match(pack.quiz.verification.rubricDigest, /^sha256:[0-9a-f]{64}$/);

    // Verify zero spoiler leaks anywhere in the serialized student quiz JSON
    for (const token of tc.forbidden) {
      assert.equal(
        quizLower.includes(token.toLowerCase()),
        false,
        `Spoiler leak detected in ${tc.name} blind quiz JSON: "${token}"`
      );
    }

    // Verify expected: true 2D peaks (structure-predicted) are excluded in blind mode
    for (const sp of pack.quiz.spectra.filter(s => s.kind === '2d')) {
      for (const pk of sp.peaks) {
        assert.notEqual(pk.expected, true);
      }
    }

    // Verify SHA-256 answer verification via helper AND independent node:crypto check
    for (const ans of tc.accepted) {
      const check = verifyQuizAnswer(pack.quiz, ans);
      assert.equal(check.match, true, `Expected "${ans}" to verify for ${tc.name}`);
      const indepHash = createHash('sha256')
        .update(`${pack.verification.salt}:${ans.trim().toLowerCase().replace(/\s+/g, ' ')}`, 'utf8')
        .digest('hex');
      assert.ok(pack.verification.acceptedAnswerHashes.includes(indepHash));
    }
    for (const wrong of tc.rejected) {
      assert.equal(verifyQuizAnswer(pack.quiz, wrong).match, false);
    }
  }
});

// ---------- 9. Edge-Case Stress Checks (Subarray Slices, Empty Inputs, NaN/Inf, Disconnected Molecules) ----------

test('Edge cases: non-zero byteOffset Uint8Array slices, NaN/Inf resilience, empty inputs, and disconnected molecules', () => {
  // Non-zero byteOffset Uint8Array slice for Bruker 1r, Varian FID, and JEOL .jdf
  const raw1r = new Uint8Array(makeBruker1rBuffer([160, 320, 480, 640], { littleEndian: true, dtypp: 0 }));
  const padded1r = new Uint8Array(raw1r.length + 12);
  padded1r.set(raw1r, 7);
  const slice1r = padded1r.subarray(7, 7 + raw1r.length);
  const parsed1r = parseBruker1r(slice1r, { BYTORDP: 0, DTYPP: 0, NC_proc: -4, OFFSET: 10, SW_p: 3000, SF: 500, SI: 4 });
  assert.deepEqual([...parsed1r.intensity], [10, 20, 30, 40]);
  assert.deepEqual([...parsed1r.ppm], [10, 8, 6, 4]);

  const rawJdf = new Uint8Array(makeJeolJDFBuffer({ re: [1, 2, 3], start: 9, stop: 3 }));
  const paddedJdf = new Uint8Array(rawJdf.length + 16);
  paddedJdf.set(rawJdf, 9);
  const parsedJdf = parseJeolJDF(paddedJdf.subarray(9, 9 + rawJdf.length));
  assert.deepEqual([...parsedJdf.re], [1, 2, 3]);
  assert.deepEqual([...parsedJdf.ppm], [9, 6, 3]);

  // Empty text inputs to parameter parsers do not crash
  const emptyBruker = parseBrukerParams('');
  assert.equal(typeof emptyBruker, 'object');
  const emptyVarian = parseVarianProcpar('');
  assert.equal(emptyVarian.sfrq, null);
  assert.equal(emptyVarian.nucleus, null);

  // NaN/Inf in float64 1r does not corrupt LTTB trace or peak picking
  const nanBuf = makeBruker1rBuffer([0, 5, NaN, 12, Infinity, 1, 0], { littleEndian: true, dtypp: 2 });
  const nanDs = importBrukerDataset({
    procs: { BYTORDP: 0, DTYPP: 2, NC_proc: 0, OFFSET: 10, SW_p: 3000, SF: 500, SI: 7 },
    '1r': nanBuf,
  });
  assert.ok(Number.isFinite(nanDs.spectra[0].trace.xHi));
  assert.ok(Number.isFinite(nanDs.spectra[0].trace.yMax));

  // NaN peaks in formatExperimentalText and exportNMRiumJSON are safely skipped
  const noisySpec = {
    spectra: [
      {
        id: 'h1',
        kind: '1d',
        nucleus: '1H',
        mhz: 400,
        solvent: 'CDCl3',
        peaks: [
          { id: 'hBad', ppm: NaN, mult: 's', nH: 1 },
          { id: 'hOk', ppm: 7.25, mult: 'd', J: [NaN, 8.0, Infinity], nH: 1 },
        ],
      },
    ],
    molecule: {
      // Disconnected 2-fragment molecule (e.g. salt)
      atoms: [
        { id: 'C1', x: 0, y: 0, label: 'CH4' },
        { id: 'O1', x: 3, y: 0, label: 'H2O' },
      ],
      bonds: [],
    },
  };
  const expText = formatExperimentalText(noisySpec, { style: 'acs' });
  assert.equal(expText.includes('NaN'), false);
  assert.equal(expText.includes('Infinity'), false);
  assert.match(expText, /7\.25 \(d, J = 8\.0 Hz, 1H\)/);

  const nmriumDisconn = exportNMRiumJSON(noisySpec);
  const rtDisconn = parseNMRiumJSON(nmriumDisconn);
  assert.equal(rtDisconn.molecule.atoms.length, 2);
  assert.equal(rtDisconn.molecule.bonds.length, 0);
  assert.equal(rtDisconn.spectra[0].peaks.length, 1);

  // Empty NMRium JSON
  const emptyNmrium = parseNMRiumJSON({ version: 4, data: { spectra: [], molecules: [] } });
  assert.deepEqual(emptyNmrium.spectra, []);
  assert.equal(emptyNmrium.molecule, null);

  // Verifier fix #1: Blind quiz strips all IR/MS spoiler fields on spectra & peaks
  const irMsSpec = {
    formula: 'C8H8O3',
    answer: { en: 'Answer: 4-hydroxy-3-methoxybenzaldehyde (vanillin)', zh: '答案：香草醛' },
    spectra: [
      {
        id: 'ir1',
        kind: 'ir',
        name: 'Vanillin IR spectrum',
        title: 'Vanillin ATR-IR',
        label: '4-hydroxy-3-methoxybenzaldehyde IR',
        note: 'Strong aldehyde C=O',
        src: 'utah_vanillin',
        formula: 'C8H8O3 vanillin',
        range: [4000, 400],
        peaks: [
          {
            id: 'ir_cho',
            wn: 1666,
            intensity: 0.95,
            label: 'Vanillin aldehyde C=O',
            assign: 'CHO',
            assignment: 'C=O stretch',
            note: 'conjugated aldehyde',
            formula: 'CHO',
          },
        ],
      },
      {
        id: 'ms1',
        kind: 'ms',
        name: 'Vanillin HRMS',
        title: 'ESI-HRMS of vanillin',
        src: 'pubchem_vanillin',
        range: [50, 200],
        peaks: [
          {
            id: 'ms_mh',
            mz: 153.0546,
            relIntensity: 100,
            adduct: '[M+H]+',
            label: 'Vanillin protonated ion',
            ion: 'C8H9O3+ vanillin',
            formula: 'C8H9O3+',
            assign: 'molecular ion',
          },
          {
            id: 'ms_bad_adduct',
            mz: 125.0603,
            adduct: 'Vanillin [M-CO+H]+',
          },
        ],
      },
    ],
  };
  const irMsPack = exportQuizPack(irMsSpec);
  const irMsJson = JSON.stringify(irMsPack.quiz).toLowerCase();
  for (const leak of ['vanillin', 'aldehyde', 'utah', 'pubchem', 'ir_cho', 'ms_mh', 'c=o', 'protonated', 'c8h9o3', 'molecular ion']) {
    assert.equal(irMsJson.includes(leak), false, `IR/MS blind quiz leaked "${leak}"`);
  }
  assert.equal(irMsPack.quiz.spectra[0].peaks[0].wn, 1666);
  assert.equal(irMsPack.quiz.spectra[1].peaks[0].mz, 153.0546);
  assert.equal(irMsPack.quiz.spectra[1].peaks[0].adduct, '[M+H]+');
  assert.equal(irMsPack.quiz.spectra[1].peaks[1].adduct, undefined);
  assert.equal(irMsPack.quiz.prompt.en.includes('undefined'), false);
  assert.match(irMsPack.quiz.prompt.en, /\bIR, MS\b/);

  // Verifier fix #2: parseBrukerFID & parseBruker1r reject overflowing/underflowing NC exponent
  const smallFid = makeBrukerFIDBuffer([10, 0], [0, -5], { littleEndian: true, dtypa: 0 });
  assert.throws(() => parseBrukerFID(smallFid, { BYTORDA: 0, DTYPA: 0, TD: 4, NC: 2000 }), RangeError);
  assert.throws(() => parseBrukerFID(smallFid, { BYTORDA: 0, DTYPA: 0, TD: 4, NC: -2000 }), RangeError);
  const small1r = makeBruker1rBuffer([10, 20], { littleEndian: true, dtypp: 0 });
  assert.throws(() => parseBruker1r(small1r, { BYTORDP: 0, DTYPP: 0, NC_proc: 2000, SI: 2, OFFSET: 10, SW_p: 5000, SF: 500 }), RangeError);
  assert.throws(() => parseBruker1r(small1r, { BYTORDP: 0, DTYPP: 0, NC_proc: -2000, SI: 2, OFFSET: 10, SW_p: 5000, SF: 500 }), RangeError);

  // Verifier fix #3: parseNMRiumJSON does not propagate NaN/Infinity from raw data.x endpoints into range
  const nanEdgeNmrium = parseNMRiumJSON({
    version: 4,
    data: {
      spectra: [
        {
          id: 'sp_nan_edges',
          info: { dimension: 1, nucleus: '1H', originFrequency: 400 },
          data: { x: [NaN, 9.5, 5.0, 1.2, Infinity], re: [0, 0, 0, 0, 0] },
        },
        {
          id: 'sp_all_nan',
          info: { dimension: 1, nucleus: '13C', originFrequency: 100 },
          data: { x: [NaN, Infinity], re: [NaN, NaN] },
        },
      ],
    },
  });
  assert.deepEqual(nanEdgeNmrium.spectra[0].range, [9.5, 1.2]);
  assert.ok(nanEdgeNmrium.spectra[0].range.every(Number.isFinite));
  assert.deepEqual(nanEdgeNmrium.spectra[1].range, [200, 0]);
  assert.equal(nanEdgeNmrium.spectra[1].trace, undefined);
});


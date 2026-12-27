// Smoke test: every example builds, a spec without sources is rejected, the MCP server answers.
import { readFileSync, readdirSync, mkdtempSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { audit, build, validate } from '../lib/build.mjs';
import { pack } from './pack-skill.mjs';
import { parsePeakList } from '../lib/peaks.mjs';
const root = join(dirname(fileURLToPath(import.meta.url)), '..');
let fail = 0;
const ok = (c, m) => {
  console.log((c ? 'ok   ' : 'FAIL ') + m);
  if (!c) fail++;
};
for (const ex of readdirSync(join(root, 'examples'))
  .filter(f => f.endsWith('.json'))
  .map(f => f.slice(0, -5))) {
  const spec = JSON.parse(readFileSync(join(root, 'examples', ex + '.json'), 'utf8'));
  const { html, warnings } = build(spec, { format: 'standalone' });
  ok(html.length > 20000 && warnings.length === 0, `${ex}: builds with no warnings`);
  const bare = { ...spec, sources: undefined };
  ok(
    validate(bare).errors.some(e => e.startsWith('no sources')),
    `${ex}: rejected without sources`
  );
  ok(
    !validate({ ...bare, unverified: true }).errors.length,
    `${ex}: unverified:true downgrades it to a warning`
  );
  ok(audit(spec).summary.unmatched === 0, `${ex}: no unmatched entries in the audit`);
  // Mutation test: nudge each measured 1D shift; the audit should notice almost every invented number.
  let tot = 0,
    caught = 0;
  spec.spectra.forEach(
    (sp, si) =>
      sp.kind !== '2d' &&
      sp.peaks.forEach((p, pi) => {
        if (p.est || p.span) return;
        for (const d of [0.13, -0.21, 0.37]) {
          const m = JSON.parse(JSON.stringify(spec)),
            q = m.spectra[si].peaks[pi],
            dec = (String(q.ppm).split('.')[1] || '').length;
          q.ppm = +(q.ppm + d * (sp.nucleus === '1H' ? 1 : 10)).toFixed(dec);
          tot++;
          if (
            validate(m).warnings.some(
              w => w.includes(`peak ${q.id})`) || w.includes(` ${q.id} both`) || w.includes(`and ${q.id} `)
            )
          )
            caught++;
        }
      })
  );
  ok(caught / tot >= 0.9, `${ex}: audit flags ${caught}/${tot} nudged shifts`);
  // Same idea for the consistency checks: break the structure or move a cross peak, and a warning must appear.
  const base0 = validate(spec).warnings.length,
    broke = m => validate(m).warnings.length > base0;
  const bonds = spec.molecule.bonds.filter((b, k) => {
    const m = JSON.parse(JSON.stringify(spec));
    m.molecule.bonds[k].order = (b.order || 1) === 2 ? 1 : 2;
    return broke(m);
  }).length;
  const atoms = spec.molecule.atoms.filter((a, k) => {
    const m = JSON.parse(JSON.stringify(spec));
    m.molecule.atoms.splice(k, 1);
    m.molecule.bonds = m.molecule.bonds.filter(b => b.a !== a.id && b.b !== a.id);
    for (const s of m.steps) {
      if (s.reveal?.atoms) s.reveal.atoms = s.reveal.atoms.filter(x => x !== a.id);
      if (s.atoms) s.atoms = s.atoms.filter(x => x !== a.id);
      if (s.arrows) s.arrows = s.arrows.filter(r => r.from !== a.id && r.to !== a.id);
    }
    for (const sp of m.spectra)
      for (const p of sp.peaks || []) if (p.atoms) p.atoms = p.atoms.filter(x => x !== a.id);
    for (const b of spec.molecule.bonds)
      if ((b.a === a.id || b.b === a.id) && b.id)
        for (const s of m.steps) if (s.reveal?.bonds) s.reveal.bonds = s.reveal.bonds.filter(x => x !== b.id);
    return broke(m);
  }).length;
  ok(
    bonds === spec.molecule.bonds.length && atoms === spec.molecule.atoms.length,
    `${ex}: consistency checks catch every flipped bond (${bonds}/${spec.molecule.bonds.length}) and deleted atom (${atoms}/${spec.molecule.atoms.length})`
  );
}

// Validation unit checks: start from a minimal valid spec and break one thing at a time.
const base = {
  title: 'Test',
  sources: [{ label: 'measured peak list', covers: 'all shifts' }],
  molecule: { atoms: [{ id: 'C1', x: 0, y: 0 }], bonds: [] },
  spectra: [{ id: 'h', kind: '1d', nucleus: '1H', range: [10, 0], peaks: [{ id: 'p1', ppm: 7.2 }] }],
  steps: [{ title: 'only step', text: 'observe', so: 'conclude', assign: { p1: 'H-1' }, final: true }],
};
const clone = () => JSON.parse(JSON.stringify(base));
const hasErr = (s, sub) => validate(s).errors.some(e => e.includes(sub));
const hasWarn = (s, sub) => validate(s).warnings.some(w => w.includes(sub));
ok(!validate(base).errors.length, 'validate: minimal base spec is valid');
ok(hasErr({ ...clone(), lang: 'fr' }, 'lang must be'), 'validate: bad lang is an error');
ok(
  (() => {
    const s = clone();
    s.spectra[0].peaks[0].ppm = 42;
    return hasWarn(s, 'outside the range');
  })(),
  'validate: 1D peak outside range warns'
);
ok(
  (() => {
    const s = clone();
    s.steps[0].arrows = [{ from: 'C1', to: 'C1', kind: 'nope' }];
    return hasWarn(s, 'arrow kind');
  })(),
  'validate: unknown arrow kind warns'
);
ok(
  (() => {
    const s = clone();
    s.steps[0].assign = { p1: '' };
    return hasErr(s, 'must be a non-empty label');
  })(),
  'validate: empty assign label is an error'
);
ok(
  (() => {
    const s = clone();
    s.sources = [{ label: 'x' }];
    return hasErr(s, 'has no "covers"');
  })(),
  'validate: source without covers is an error'
);
// Provenance: numbers are matched against what the sources quote.
const provWarn = s => validate(s).warnings.filter(w => !w.startsWith('fewer than'));
const pbase = () => {
  const s = clone();
  s.sources = [{ id: 'mine', label: 'my peak list', covers: '1H: 7.214 (s); J 7.0 Hz; atom C6' }];
  s.spectra[0].peaks[0].ppm = 7.21;
  return s;
};
ok(!provWarn(pbase()).length, 'audit: 7.21 is matched by a source quoting 7.214');
ok(
  (() => {
    const s = pbase();
    s.spectra[0].peaks[0].ppm = 7.31;
    return hasWarn(s, "no source's covers contains");
  })(),
  'audit: a shift no source quotes warns'
);
ok(
  (() => {
    const s = pbase();
    s.spectra[0].peaks[0].ppm = 7.31;
    s.spectra[0].peaks[0].est = true;
    return !provWarn(s).length;
  })(),
  'audit: marking it est clears the warning'
);
ok(
  (() => {
    const s = pbase();
    s.spectra[0].peaks[0].ppm = 7.31;
    s.spectra[0].peaks[0].src = 'mine';
    return !provWarn(s).length;
  })(),
  'audit: explicit src attribution clears the warning'
);
ok(
  (() => {
    const s = pbase();
    s.spectra[0].peaks[0].src = 'nope';
    return hasErr(s, 'is not the id of any source');
  })(),
  'validate: src naming an unknown source is an error'
);
ok(
  (() => {
    const s = pbase();
    s.spectra[0].peaks[0].J = [6];
    s.spectra[0].peaks[0].mult = 'd';
    return hasWarn(s, 'J 6 Hz');
  })(),
  'audit: "C6" in prose does not count as a quoted J of 6'
);
ok(
  (() => {
    const s = pbase();
    s.spectra[0].peaks[0].J = [7];
    s.spectra[0].peaks[0].mult = 'd';
    return !hasWarn(s, 'J 7 Hz');
  })(),
  'audit: "J 7.0 Hz" in covers matches J 7'
);
ok(
  (() => {
    const s = pbase();
    s.spectra[0].peaks.push({ id: 'p2', ppm: 7.21 });
    s.steps[0].assign.p2 = 'H-2';
    return hasWarn(s, 'both sit at');
  })(),
  'audit: two peaks claiming one number warn'
);
ok(
  (() => {
    const s = pbase();
    s.spectra.push({
      id: 'n',
      kind: '2d',
      type: 'NOESY',
      x: { nucleus: '1H', range: [10, 0] },
      y: { nucleus: '1H', range: [10, 0] },
      peaks: [{ id: 'x1', x: 7.21, y: 2 }],
    });
    return hasErr(s, 'no source mentions a NOESY');
  })(),
  'audit: a 2D map no source contains is an error'
);
ok(
  (() => {
    const s = pbase();
    s.spectra.push({
      id: 'n',
      kind: '2d',
      type: 'NOESY',
      x: { nucleus: '1H', range: [10, 0] },
      y: { nucleus: '1H', range: [10, 0] },
      peaks: [{ id: 'x1', x: 7.21, y: 2, expected: true }],
    });
    return !hasErr(s, 'NOESY');
  })(),
  'audit: an all-expected 2D map is allowed (drawn grey, marked *)'
);
ok(
  (() => {
    const s = pbase();
    s.sources[0].covers += '; gHMQC';
    s.spectra.push({
      id: 'q',
      kind: '2d',
      type: 'HSQC',
      x: { nucleus: '1H', range: [10, 0] },
      y: { nucleus: '13C', range: [200, 0] },
      peaks: [{ id: 'x1', x: 7.21, y: 120 }],
    });
    return !hasErr(s, 'HSQC');
  })(),
  'audit: gHMQC in covers counts for an HSQC map'
);
ok(
  (() => {
    const s = pbase();
    s.sources[0].label += ' (500 MHz)';
    s.spectra[0].mhz = 400;
    return hasWarn(s, 'mhz 400');
  })(),
  'audit: a field strength no source states warns'
);
ok(
  (() => {
    const s = pbase();
    s.sources[0].label += ' (500 MHz)';
    s.spectra.push({ id: 'c', kind: '1d', nucleus: '13C', mhz: 125, range: [200, 0], peaks: [] });
    return !hasWarn(s, 'mhz 125');
  })(),
  'audit: 13C at 125 MHz is implied by 1H at 500 MHz'
);
ok(
  (() => {
    const s = pbase();
    Object.assign(s.spectra[0].peaks[0], { mult: 'd', J: [15.5], Jest: true });
    s.steps[0].text = 'a doublet with J = 15.5 Hz';
    return hasWarn(s, 'as if measured');
  })(),
  'audit: prose stating a Jest value without ≈ warns'
);
ok(
  (() => {
    const s = pbase();
    Object.assign(s.spectra[0].peaks[0], { mult: 'd', J: [15.5], Jest: true });
    s.steps[0].text = 'a doublet with J ≈ 15.5 Hz';
    return !hasWarn(s, 'as if measured');
  })(),
  'audit: the same prose with ≈ passes'
);
// Peak-list import: real literature strings, read without retyping, then traced back by the audit.
{
  const r = parsePeakList(
    '1H NMR (400 MHz, CDCl3) δ 5.69 (dt, J=15.4, 6.8 Hz, 1H), 5.28 (ddt, J=15.4, 8.3, 1.5 Hz, 1H), 3.25 (s, 3H), 2.10-1.97 (m, 2H), 0.88 (t, J=6.9 Hz, 3H). 13C NMR (101 MHz, CDCl3) δ 171.2, 135.3, 128.9 (2C), 79.0 (1)'
  );
  const h = r.spectra[0],
    c = r.spectra[1];
  ok(
    h.mhz === 400 &&
      h.solvent === 'CDCl3' &&
      h.peaks.length === 5 &&
      c.mhz === 101 &&
      c.peaks.length === 4 &&
      !r.unparsed.length,
    'parse: headers, frequencies and every peak read'
  );
  ok(
    JSON.stringify(h.peaks[1]) ===
      JSON.stringify({ id: 'h2', ppm: 5.28, J: [15.4, 8.3, 1.5], mult: 'ddt', nH: 1 }),
    'parse: shift, J list, multiplicity and integral'
  );
  ok(
    JSON.stringify(h.peaks[3].span) === '[2.1,1.97]' && h.peaks[3].ppm === undefined,
    'parse: a reported range stays a range'
  );
  ok(c.peaks[2].intensity === 2 && c.peaks[3].type === 'CH', 'parse: (2C) and DEPT-style (1) read');
  const r2 = parsePeakList(
    '¹H NMR（500 MHz，DMSO-d6）δ 7.69（1H，d，J = 16.0 Hz），3.10（d，2H，J=6.95 Hz，of t，J=1.44 Hz）'
  );
  ok(
    r2.spectra[0].solvent === 'DMSO-d6' &&
      r2.spectra[0].peaks[1].mult === 'dt' &&
      r2.spectra[0].peaks[1].J.join() === '6.95,1.44',
    'parse: Chinese punctuation, integral first, "d … of t"'
  );
  ok(
    parsePeakList('7.26 (d, 2H)').unparsed.length === 1,
    'parse: text without a header is returned as unparsed, not guessed'
  );
  const spec = {
    title: 'parsed',
    sources: [r.source],
    spectra: r.spectra,
    steps: [
      {
        title: 's',
        text: 't',
        so: 'c',
        final: true,
        assign: Object.fromEntries(r.spectra.flatMap(sp => sp.peaks.map(p => [p.id, 'x']))),
      },
    ],
  };
  const a = audit(spec);
  ok(
    !validate(spec).errors.length && a.summary.unmatched === 0 && a.summary.measured === a.rows.length,
    'parse → audit: every parsed value traces back to the text it came from'
  );
}
// Chemistry: the parts must agree with each other.
const cbase = () => ({
  title: 'T',
  formula: 'C2H6O',
  sources: [{ label: 'x', covers: '1H 3.65 (q, 2H), 1.20 (t, 3H), 2.6 (br, 1H); 13C 58.0, 18.2; HSQC' }],
  molecule: {
    atoms: [
      { id: 'C1', x: 0, y: 0, label: 'CH3' },
      { id: 'C2', x: 1, y: 0, label: 'CH2' },
      { id: 'O', x: 2, y: 0, label: 'OH' },
    ],
    bonds: [
      { a: 'C1', b: 'C2' },
      { a: 'C2', b: 'O' },
    ],
  },
  spectra: [
    {
      id: 'h',
      kind: '1d',
      nucleus: '1H',
      range: [5, 0],
      peaks: [
        { id: 'a', ppm: 3.65, nH: 2 },
        { id: 'b', ppm: 1.2, nH: 3 },
        { id: 'o', ppm: 2.6, nH: 1 },
      ],
    },
    {
      id: 'c',
      kind: '1d',
      nucleus: '13C',
      range: [80, 0],
      peaks: [
        { id: 'ca', ppm: 58 },
        { id: 'cb', ppm: 18.2 },
      ],
    },
    {
      id: 'q',
      kind: '2d',
      type: 'HSQC',
      x: { nucleus: '1H', range: [5, 0] },
      y: { nucleus: '13C', range: [80, 0] },
      peaks: [{ id: 'q1', x: 3.65, y: 58 }],
    },
  ],
  steps: [
    {
      title: 's',
      text: 't',
      so: 'c',
      assign: { a: 'H-1', b: 'H-2', o: 'OH', ca: 'C-1', cb: 'C-2' },
      final: true,
    },
  ],
});
const chemWarn = (s, sub) => validate(s).warnings.some(w => w.includes(sub));
ok(
  !validate(cbase()).warnings.filter(w => !w.startsWith('fewer')).length,
  'chemistry: ethanol base spec is consistent'
);
ok(
  (() => {
    const s = cbase();
    s.formula = 'C2H4O';
    return chemWarn(s, 'the drawn structure is C2H6O but the formula is C2H4O');
  })(),
  'chemistry: structure vs formula mismatch warns'
);
ok(
  (() => {
    const s = cbase();
    s.molecule.bonds[0].order = 2;
    return chemWarn(s, 'Check the bond orders');
  })(),
  'chemistry: impossible valence warns'
);
ok(
  (() => {
    const s = cbase();
    s.spectra[0].peaks[2].nH = 3;
    return chemWarn(s, 'integrals add up to 8 H');
  })(),
  'chemistry: integrals above the formula H warn'
);
ok(
  (() => {
    const s = cbase();
    s.spectra[2].peaks[0].x = 3.2;
    return chemWarn(s, 'lines up with no 1H peak');
  })(),
  'chemistry: a cross peak off every 1D peak warns'
);
ok(build(pbase()).html.includes('"_prov"'), 'build: the page carries the provenance ledger');
ok(
  (() => {
    const s = clone();
    s.steps = [
      { ...s.steps[0], final: true },
      { title: 't2', text: 'o', so: 'c', final: true },
    ];
    return hasWarn(s, 'marked final:true');
  })(),
  'validate: multiple final steps warn'
);
ok(
  (() => {
    const s = clone();
    s.answer = 'answer';
    s.steps[0] = { ...s.steps[0], final: undefined };
    return hasWarn(s, 'answer is set but no step');
  })(),
  'validate: answer without final step warns'
);

const req =
  [
    { jsonrpc: '2.0', id: 1, method: 'initialize', params: {} },
    { jsonrpc: '2.0', id: 2, method: 'tools/list' },
  ]
    .map(x => JSON.stringify(x))
    .join('\n') + '\n';
const r = spawnSync(process.execPath, [join(root, 'server.mjs')], { input: req, encoding: 'utf8' });
const tools = JSON.parse(r.stdout.trim().split('\n')[1]).result.tools.map(t => t.name);
ok(
  tools.length === 10 && tools.includes('build_nmr_walkthrough') && tools.includes('parse_nmr_peak_list') && tools.includes('layout_molecule') && tools.includes('import_nmr_file') && tools.includes('verify_nmr_structure') && tools.includes('export_nmr_publication'),
  'MCP server lists 10 tools'
);
ok(
  JSON.stringify(
    JSON.parse(readFileSync(join(root, 'manifest.json'), 'utf8'))
      .tools.map(t => t.name)
      .sort()
  ) === JSON.stringify([...tools].sort()),
  'manifest.json lists the same tools as the server'
);
for (const f of ['GEMINI.md', 'ANTIGRAVITY.md'])
  ok(
    tools.every(t => readFileSync(join(root, f), 'utf8').includes(t)),
    `${f} names every tool`
  );
// The committed standalone skill must match what pack-skill produces from the current sources.
const fresh = pack(mkdtempSync(join(tmpdir(), 'nmr-skill-')));
function files(dir, name = '') {
  return readdirSync(join(dir, name), { withFileTypes: true })
    .flatMap(entry => {
      const path = join(name, entry.name);
      return entry.isDirectory() ? files(dir, path) : [path];
    })
    .sort();
}
const committed = join(root, 'standalone-skill', 'nmr-step-walkthrough');
const content = file => readFileSync(file, 'utf8').replaceAll('\r\n', '\n');
try {
  const actual = files(fresh);
  const same =
    JSON.stringify(actual) === JSON.stringify(files(committed)) &&
    actual.every(f => content(join(fresh, f)) === content(join(committed, f)));
  ok(same, 'standalone-skill/ is in sync (run: node scripts/pack-skill.mjs)');
} finally {
  rmSync(fresh, { recursive: true, force: true });
}

// Every manifest carries the same version.
const ver = f => JSON.parse(readFileSync(join(root, f), 'utf8')).version;
const vs = [
  'package.json',
  '.claude-plugin/plugin.json',
  'gemini-extension.json',
  'manifest.json',
  'server.json',
].map(ver);
const srvVer = (readFileSync(join(root, 'server.mjs'), 'utf8').match(/version: '([^']+)'/) || [])[1];
const reg = JSON.parse(readFileSync(join(root, 'server.json'), 'utf8'));
ok(
  new Set([...vs, srvVer, reg.packages[0].version]).size === 1,
  `all manifests at the same version (${vs.join(', ')}, server ${srvVer})`
);
ok(
  reg.name === JSON.parse(readFileSync(join(root, 'package.json'), 'utf8')).mcpName,
  'server.json name matches package.json mcpName'
);
process.exit(fail ? 1 : 0);

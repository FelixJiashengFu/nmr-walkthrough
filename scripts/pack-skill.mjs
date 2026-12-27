#!/usr/bin/env node
// Build a self-contained copy of the skill: SKILL.md plus the builder, in one folder that can be
// dragged into an agent that only accepts a skill folder (e.g. Doubao Work "上传技能").
//   node scripts/pack-skill.mjs [outDir]     default: standalone-skill/nmr-step-walkthrough
import { cpSync, mkdirSync, readFileSync, readdirSync, rmSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
export function pack(out = join(root, 'standalone-skill', 'nmr-step-walkthrough')) {
  // Only replace generated files inside builder/. Never remove a directory supplied by a caller.
  const b = join(out, 'builder');
  rmSync(join(b, 'lib'), { recursive: true, force: true });
  rmSync(join(b, 'examples'), { recursive: true, force: true });
  mkdirSync(join(b, 'examples'), { recursive: true });
  for (const f of ['server.mjs', 'SCHEMA.md', 'STYLE-GUIDE.md', 'LICENSE']) cpSync(join(root, f), join(b, f));
  // Copies all core + v3.0 browser/Node modules in lib/ (including dsp.mjs, predictor.mjs,
  // stereo.mjs, binary-importers.mjs, journal-exporters.mjs, lab.js, lab.css, studio.html).
  cpSync(join(root, 'lib'), join(b, 'lib'), { recursive: true });
  for (const f of readdirSync(join(root, 'examples')).filter(f => f.endsWith('.json')))
    cpSync(join(root, 'examples', f), join(b, 'examples', f));
  const md = readFileSync(join(root, 'skills', 'nmr-step-walkthrough', 'SKILL.md'), 'utf8').replaceAll(
    '\r\n',
    '\n'
  );
  const from = md.indexOf('2. Otherwise, if this skill sits inside'),
    to = md.indexOf('\n3. Otherwise hand-write');
  if (from < 0 || to < 0) throw new Error('SKILL.md: build steps not found');
  const step =
    '2. Otherwise use the builder bundled in this skill folder. Read `builder/SCHEMA.md` and `builder/examples/vanillin.json`, write a spec, and run `node builder/server.mjs --build spec.json out.html --standalone` (needs Node.js 18+, no other dependencies). The method is in `builder/STYLE-GUIDE.md`.';
  // Inside the standalone folder the CLI lives in builder/.
  writeFileSync(
    join(out, 'SKILL.md'),
    (md.slice(0, from) + step + md.slice(to)).replaceAll('`node server.mjs --', '`node builder/server.mjs --')
  );
  return out;
}
if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url))
  console.log('packed ' + pack(process.argv[2] && resolve(process.argv[2])));

// Browser-only dependency. The server, builder and standard tests use Node alone.
import { createRequire } from 'node:module';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { build } from '../lib/build.mjs';

const { chromium } = createRequire(import.meta.url)(process.env.PLAYWRIGHT_CORE || 'playwright-core');
const browser = await chromium.launch({ executablePath: process.env.CHROME_PATH || undefined });
const failures = [];
const examples = new URL('../examples/', import.meta.url);
const read = file => JSON.parse(readFileSync(new URL(file, examples), 'utf8'));
let rendered = 0;
try {
  const page = await browser.newPage({ offline: true, reducedMotion: 'reduce' });
  page.setDefaultTimeout(5000);
  page.on('pageerror', err => failures.push(err.message));
  page.on('console', m => {
    if (m.type() === 'error') failures.push(m.text());
  });
  page.on('request', req => failures.push('unexpected request ' + req.url()));
  for (const file of readdirSync(examples).filter(f => f.endsWith('.json'))) {
    const s = read(file);
    const { html } = build(s, { format: 'standalone', strict: true });
    for (const [width, height] of [
      [320, 680],
      [768, 650],
      [1024, 768],
      [1440, 900],
    ]) {
      await page.setViewportSize({ width, height });
      await page.emulateMedia({ colorScheme: width === 768 ? 'dark' : 'light' });
      await page.setContent(html);
      const report = await page.evaluate(() => {
        const $ = selector => document.querySelector(selector);
        const errors = [];
        let steps = 0;
        const all = [...document.querySelectorAll('#dots button')];
        for (const [index, b] of all.entries()) {
          b.click();
          if ($('#stepcard .question')) {
            if ($('#stepcard .so') || $('#answer')) errors.push('answer leaked');
            if ($('#stage #clip2d') && $('#stage .plot-label')) errors.push('2D annotation leaked');
            $('#next').click();
          }
          if (!$('#stepcard h2').innerText.trim()) errors.push('no title');
          if (b.getAttribute('aria-current') !== 'step') errors.push('lost step ' + index);
          if (document.documentElement.scrollWidth > innerWidth + 1) errors.push('page overflow ' + index);
          if (/NaN|Infinity|\[object Object\]/.test($('#app').innerHTML))
            errors.push('invalid markup ' + index);
          if (widthIsDesktop() && $('#next').getBoundingClientRect().bottom > innerHeight + 1)
            errors.push('controls off screen ' + index);
          if ($('#stage svg')?.getBoundingClientRect().height < 100) errors.push('plot too small ' + index);
          if ($('#stepcard').clientHeight < 85) errors.push('step too small ' + index);
          steps++;
        }
        function widthIsDesktop() {
          return innerWidth >= 740 && innerHeight >= 540;
        }
        if (!$('#answer')?.innerText.trim()) errors.push('final answer missing');
        else if ($('#answer').getBoundingClientRect().top >= $('#stepcard').getBoundingClientRect().bottom)
          errors.push('answer out of view');
        $('#lang-en').click();
        if (document.documentElement.lang !== 'en' || !$('#stepcard h2').innerText.trim())
          errors.push('English mode');
        $('#lang-zh').click();
        if (document.documentElement.lang !== 'zh' || !$('#stepcard h2').innerText.trim())
          errors.push('Chinese mode');
        $('#lang-both').click();
        $('#auto').click();
        $('[data-sp="#table"]').click();
        if ($('#auto').getAttribute('aria-pressed') !== 'false') errors.push('auto did not pause');
        const rows = document.querySelectorAll('tbody tr').length;
        $('#stage .ref').click();
        if (!$('#source-1') || !$('.ledger')) errors.push('source navigation');
        $('#back').click();
        $('[data-sp="#script"]').click();
        if (!$('.script .board')) errors.push('board missing in transcript');
        $('.script button').click();
        if (!all[0].classList.contains('now')) errors.push('transcript jump');
        return { steps, errors, rows };
      });
      rendered += report.steps;
      assert.deepEqual(report.errors, [], file + ' at ' + width + 'px: ' + report.errors.join(', '));
      assert.equal(
        report.rows,
        s.spectra.reduce((n, sp) => n + sp.peaks.length, 0)
      );
    }
  }
  const sample = read('vanillin.json');
  sample.steps[0].assign = { hD: { zh: '芳氢', en: 'Aromatic proton' } };
  sample.spectra[0].peaks[0].ppm = 9.812;
  sample.spectra[0].peaks[3].J = undefined;
  sample.spectra[0].peaks[3].Jest = undefined;
  await page.setContent(build(sample).html);
  assert.ok(await page.locator('#prov.bad').count());
  await page.locator('#lang-en').click();
  await page.locator('[data-sp="#table"]').click();
  assert.match(await page.locator('#stage').innerText(), /Aromatic proton/);
  await page.keyboard.press('Escape');
  await page.keyboard.press('ArrowRight');
  assert.equal(await page.locator('.dots .now').getAttribute('data-index'), '1');
  await page.keyboard.press('ArrowRight');
  assert.ok(await page.locator('.question').count());
  await page.locator('#stage').press('Enter');
  assert.equal(await page.locator('.question').count(), 0);
  await page.locator('#prev').click();
  assert.equal(await page.locator('.dots .now').getAttribute('data-index'), '1');
  assert.deepEqual(failures, []);
  console.log(`OK · ${rendered} step views, four widths, languages, sources, keyboard and offline operation`);
} finally {
  await browser.close();
}

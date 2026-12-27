// Browser-only dependency. The server, builder and standard tests use Node alone.
import { createRequire } from 'node:module';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { build } from '../lib/build.mjs';

const { chromium } = createRequire(import.meta.url)(process.env.PLAYWRIGHT_CORE || 'playwright-core');
// Overlap Chromium launch with synchronous spec builds to hide cold build latency.
const browserPromise = chromium.launch({ executablePath: process.env.CHROME_PATH || undefined });
const failures = [];
const examples = new URL('../examples/', import.meta.url);
const read = file => JSON.parse(readFileSync(new URL(file, examples), 'utf8'));

const VIEWPORTS = [
  [320, 680, 'light'],
  [768, 650, 'dark'],
  [1024, 768, 'light'],
  [1440, 900, 'light'],
];

const builtExamples = readdirSync(examples)
  .filter(f => f.endsWith('.json'))
  .sort()
  .map(file => {
    const s = read(file);
    const { html } = build(s, { format: 'standalone', strict: true });
    const expectedRows = s.spectra.reduce((n, sp) => n + sp.peaks.length, 0);
    return { file, html, expectedRows };
  });

const modifiedSample = read('vanillin.json');
modifiedSample.steps[0].assign = { hD: { zh: '芳氢', en: 'Aromatic proton' } };
modifiedSample.spectra[0].peaks[0].ppm = 9.812;
modifiedSample.spectra[0].peaks[3].J = undefined;
modifiedSample.spectra[0].peaks[3].Jest = undefined;
const modifiedHtml = build(modifiedSample).html;

const browser = await browserPromise;

function attachGuards(page) {
  page.setDefaultTimeout(5000);
  page.on('pageerror', err => failures.push(err.message));
  page.on('console', m => {
    if (m.type() === 'error') failures.push(m.text());
  });
  page.on('request', req => failures.push('unexpected request ' + req.url()));
}

async function runViewportWorker([width, height, colorScheme], runKeyboardTest) {
  const context = await browser.newContext({
    offline: true,
    reducedMotion: 'reduce',
    viewport: { width, height },
    colorScheme,
  });
  let rendered = 0;
  try {
    const page = await context.newPage();
    attachGuards(page);
    for (const { file, html, expectedRows } of builtExamples) {
      await page.setContent(html, { waitUntil: 'domcontentloaded' });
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
      assert.equal(report.rows, expectedRows);
    }
    if (runKeyboardTest) {
      await page.evaluate(() => {
        try {
          localStorage.clear();
        } catch {}
      });
      await page.setContent(modifiedHtml, { waitUntil: 'domcontentloaded' });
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
    }
    return rendered;
  } finally {
    await context.close();
  }
}

try {
  // 4 isolated Playwright contexts (1 per viewport, warm V8 renderer reuse across all 7 examples).
  const counts = await Promise.all(VIEWPORTS.map((vp, idx) => runViewportWorker(vp, idx === VIEWPORTS.length - 1)));
  const rendered = counts.reduce((a, b) => a + b, 0);
  assert.deepEqual(failures, []);
  console.log(`OK · ${rendered} step views, four widths, languages, sources, keyboard and offline operation`);
} finally {
  await browser.close();
}

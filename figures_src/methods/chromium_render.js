// usage: PLAYWRIGHT_BROWSERS_PATH=... node chromium_render.js in.svg out.png width_px
// Renders an SVG file with headless Chromium (full SVG2 marker support: context-stroke,
// auto-start-reverse) on a transparent background.
const path = require('path');
const { chromium } = require('playwright-core');
(async () => {
  const [inp, out, w] = process.argv.slice(2);
  const browser = await chromium.launch({ headless: true, args: ['--no-sandbox', '--disable-gpu'] });
  // first pass: natural CSS size of the SVG document
  const probe = await browser.newPage();
  await probe.goto('file://' + path.resolve(inp));
  const size = await probe.evaluate(() => {
    const s = document.documentElement; const r = s.getBoundingClientRect();
    return { w: r.width, h: r.height };
  });
  await probe.close();
  const scale = parseInt(w, 10) / size.w;
  const ctx = await browser.newContext({ viewport: { width: Math.round(size.w), height: Math.round(size.h) }, deviceScaleFactor: scale });
  const page = await ctx.newPage();
  await page.goto('file://' + path.resolve(inp));
  await page.evaluate(() => { document.documentElement.style.background = 'transparent'; });
  await page.screenshot({ path: out, omitBackground: true, fullPage: false });
  console.log('written', out, 'css', size.w, 'x', size.h, 'scale', scale.toFixed(4));
  await browser.close();
})().catch(e => { console.error(e); process.exit(1); });

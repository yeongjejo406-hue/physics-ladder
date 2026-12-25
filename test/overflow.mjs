// 화면보다 넓은 수식을 찾는다: node test/overflow.mjs [폭]
import { dep } from '../tools/dep.mjs'; const { chromium } = await dep('playwright'); import { serve } from './serve.mjs'; import { CON } from '../src/data/all.js';
const W = +(process.argv[2] || 412), { base, close } = await serve('dist'), b = await chromium.launch({ args: ['--no-sandbox'] }), pg = await b.newPage({ viewport: { width: W, height: 915 } }); let n = 0;
for (const c of CON) { await pg.goto(base + '#/c/' + c.id); await pg.reload(); await pg.evaluate(() => document.fonts.ready); const r = await pg.evaluate(() => [...document.querySelectorAll('.eq')].filter((e) => e.scrollWidth > e.clientWidth + 2).map((e) => [Math.round((e.scrollWidth / e.clientWidth) * 100), e.querySelector('annotation')?.textContent.slice(0, 90)])); for (const [p, t] of r) { n++; console.log(c.id, p + '%', t.replace(/\n/g, ' ')); } }
console.log('넓은 수식', n); await b.close(); close();

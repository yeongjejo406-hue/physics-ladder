import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, rk4, range, fx, sig, mod, exp, log, log10, floor, ceil, round, RNG, nm2rgb, css, sum } from '../core/util.js';
import { film, refl2rgb, Photons } from './x03_waveopt.js';
const R = String.raw, NS = { a: 1, w: 1.333, g: 1.52 };
// 간섭계의 광원: [중심 파장(nm), 반치폭(nm), 색, 비중]
const SRC = { l: [[632.8, 0, [255, 60, 40], 1]], n: [[588.995, 0.002, [255, 190, 40], 2 / 3], [589.592, 0.002, [255, 190, 40], 1 / 3]], d: [[620, 20, [255, 110, 30], 1]], w: [[610, 85, [255, 0, 0], 1], [540, 80, [0, 255, 0], 1], [460, 70, [0, 0, 255], 1]] };
export const fringe = (q, D) => { const [l, w] = q, L = l * 1e-3, ds = (w * 1e-3) / (L * L); return exp(-((PI * ds * D) ** 2) / (4 * Math.LN2)) * cos((TAU * D) / L); };
export const vis = (k, D) => { let a = 0, b = 0, n = 0; for (const [l, w, , c] of SRC[k]) { const L = l * 1e-3, ds = (w * 1e-3) / (L * L), e = c * exp(-((PI * ds * D) ** 2) / (4 * Math.LN2)); a += e * cos((TAU * D) / L); b += e * sin((TAU * D) / L); n += c; } return hypot(a, b) / n; };
export const laserS = (r, b) => ((r - 1) + sqrt((r - 1) ** 2 + 4 * b * r)) / 2;
const lnG = (z) => { const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5]; let y = z, t = z + 5.5; t -= (z + 0.5) * log(t); let s = 1.000000000190015; for (const q of c) s += q / ++y; return -t + log((2.5066282746310005 * s) / z); };
export const pois = (n, m) => (m > 0 ? exp(n * log(m) - m - lnG(n + 1)) : n ? 0 : 1), bose = (n, m, M) => (m > 0 ? exp(lnG(n + M) - lnG(n + 1) - lnG(M) - n * log(1 + M / m) - M * log(1 + m / M)) : n ? 0 : 1);
export default [
{ id: 'thin-film', t: '얇은 막의 간섭', en: 'thin-film interference', lv: 2, ib: [],
  s: '비눗방울과 기름막의 색이 두께에 따라 어떻게 바뀌는지, 렌즈의 무반사 코팅은 어떤 조건에서 빛을 지우는지 확인한다.',
  sim: { still: true, ar: [1.2, 0.56], pan: 'pan-y', p: { d: ['막의 두께', 'nm', 0, 1500, 5, 320], n: ['막의 굴절률', '', 1.2, 2.5, 0.01, 1.33], s: ['막 아래의 물질', { a: '공기', w: '물', g: '유리' }, 'a'], t: ['입사각', '°', 0, 75, 1, 0] }, hint: '아래 색띠를 누르거나 끌어 두께를 고른다.', pre: [['비눗방울', { d: 320, n: 1.33, s: 'a', t: 0 }], ['물 위의 기름', { d: 420, n: 1.47, s: 'w', t: 0 }], ['무반사 코팅', { d: 100, n: 1.38, s: 'g', t: 0 }]],
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.74, 0.26], 16), [C, D] = g.nar ? g.cols(A, [0.4, 0.6], 8) : g.cols(A, [0.42, 0.58], 26), ns = NS[p.s], th = p.t * DEG, f = (l) => film(l, p.d, p.n, ns, th), key = [p.n, p.s, p.t].join(); if (s.key !== key) { s.key = key; const a = (1 - p.n) / (1 + p.n), b = (p.n - ns) / (p.n + ns); s.top = ((abs(a) + abs(b)) / (1 + abs(a * b))) ** 2; s.G = 0.9 / max(s.top, 0.02); s.C = range(301, (i) => css(refl2rgb((l) => film(l, i * 5, p.n, ns, th), s.G))); }
      const y1 = C.y + C.h * 0.44, H = C.h * 0.24, y2 = y1 + H, t2 = Math.asin(sin(th) / p.n), xc = C.x + C.w * 0.42, dx = H * tan(t2), L = C.h * 0.38; g.re(C.x, y1, C.w, H, 's1/22'); if (p.s !== 'a') g.re(C.x, y2, C.w, C.y + C.h - y2, p.s === 'g' ? 'sub/30' : 's3/20'); g.ln(C.x, y1, C.x + C.w, y1, 's1', 1.6); g.ln(C.x, y2, C.x + C.w, y2, 's1', 1.6); const o = p.t < 6 ? 7 : 0, Y = (a) => y1 - a * cos(th), X = (a) => a * sin(th); g.clip(C, () => { g.ln(xc - X(L) - o, Y(L), xc - o, y1, 'ink', 2); g.ar(xc + o * 0.2, y1, xc + o * 0.2 + X(L), Y(L), 's2', 2.4); g.pl([[xc - o, y1], [xc + dx - o * 0.2, y2], [xc + 2 * dx + o * 1.8, y1]], 's3', 1.8); g.ar(xc + 2 * dx + o * 1.8, y1, xc + 2 * dx + o * 1.8 + X(L), Y(L), 's3', 2.4); }); g.tx('공기', C.x + 4, C.y + 9, 'sub', 12); g.tx(`막 (n = ${fx(p.n, 2)})`, C.x + 4, (y1 + y2) / 2, 'ink', 12, 'left', 'middle', 400, true); g.tx({ a: '공기', w: '물', g: '유리' }[p.s], C.x + 4, C.y + C.h - 9, 'sub', 12); const fl = 'λ/2', x1 = xc + C.w * 0.14; if (p.n > 1) g.tx(`윗면 ${fl} 어긋남`, C.x + C.w, y1 - 10, 's2', 11.5, 'right', 'middle', 600, true); g.tx(ns > p.n ? `아랫면 ${fl} 어긋남` : '아랫면 어긋남 없음', C.x + C.w, y2 + 11, 's3', 11.5, 'right', 'middle', 600, true);
      const V = g.plot(D, { x: [380, 760], y: [0, max(s.top * 115, 1)], xl: '파장 (nm)', yl: '반사율 (%)' }); for (let l = 380; l < 760; l += 4) { const h = f(l + 2) * 100; g.re(V.X(l), V.Y(0), V.X(l + 4) - V.X(l) + 0.6, V.Y(h) - V.Y(0), css(nm2rgb(l + 2), 0.55)); } V.fn((l) => f(l) * 100, 'ink', 2.2);
      const r = { x: B.x + 2, y: B.y + 21, w: B.w - 4, h: B.h - 47 }, W = r.w / 301; g.tx('두께에 따른 반사광의 색', B.x + 2, B.y + 2, 'sub', 11.5); s.C.forEach((c, i) => g.re(r.x + i * W, r.y, W + 0.7, r.h, c)); g.re(r.x, r.y, r.w, r.h, null, 'line', 1); const xm = r.x + (p.d / 1500) * r.w; g.pl([[xm - 7, r.y - 9], [xm + 7, r.y - 9], [xm, r.y + 1]], 'ink', 1, { close: true, fill: 'ink' }); g.ln(xm, r.y, xm, r.y + r.h, 'ink', 1.6); for (let v = 0; v <= 1500; v += 250) g.tx(v, r.x + (v / 1500) * r.w, r.y + r.h + 10, 'sub', 11, 'center'); g.tx('막의 두께 (nm)', r.x + r.w, r.y + r.h + 24, 'sub', 11.5, 'right'); g.re(D.x + D.w - 46, D.y + 22, 36, 26, s.C[clamp(round(p.d / 5), 0, 300)], 'line', 1.4, 3); s.r = r;
    },
    drag(s, p, x, y, ph, g, api) { const r = s.r; if (ph === 0 && (y < r.y - 14 || y > r.y + r.h + 14)) return false; api.set('d', clamp(round(((x - r.x) / r.w) * 300) * 5, 0, 1500)); },
    read(s, p) { const f = (l) => film(l, p.d, p.n, NS[p.s], p.t * DEG), M = [], N = []; for (let l = 385; l < 755; l++) { const a = f(l - 1), b = f(l), c = f(l + 1); if (b > a && b >= c) M.push(l); if (b < a && b <= c) N.push(l); } return [['강하게 반사되는 파장', M.length ? M.slice(0, 4).join(', ') + ' nm' : '가시광선에 없음'], ['약하게 반사되는 파장', N.length ? N.slice(0, 4).join(', ') + ' nm' : '가시광선에 없음'], ['550 nm의 반사율', fx(f(550) * 100, 2) + '%'], ['광경로차 2nd cos θ', fx(2 * p.n * p.d * sqrt(1 - (sin(p.t * DEG) / p.n) ** 2), 0) + ' nm']]; } },
  q: [['비누막이 터지기 직전 가장 얇아진 부분은 무슨 색으로 보이는가?', '검게 보인다. 두께가 거의 0이면 광경로차도 0인데, 윗면에서 반사한 빛만 반파장 어긋나므로 모든 파장이 상쇄된다. 두께가 0이라고 해서 보강 간섭이 일어나는 것이 아니다.'], ['유리 렌즈의 무반사 코팅은 왜 두께가 약 100 nm인가?', '굴절률 1.38인 막에서 550 nm 빛의 4분의 1 파장이 약 100 nm이기 때문이다. 막을 왕복하면 반파장이 어긋나 두 반사광이 상쇄된다. 굴절률이 유리의 제곱근에 가까울수록 더 완전하게 지워진다.']],
  x: R`## 직관
비눗방울에는 물감이 없다. 막의 윗면과 아랫면에서 반사한 빛이 겹치면서 어떤 색은 강해지고 어떤 색은 지워진다. 막의 두께가 곳곳에서 다르기 때문에 무지갯빛 무늬가 생긴다.
## 두 가지 원인
- 광경로차: 아랫면까지 다녀온 빛은 $2nd\cos\theta_2$만큼 더 간다. $n$은 막의 굴절률, $\theta_2$는 막 속의 굴절각이다.
- 반사에 의한 위상 변화: 굴절률이 작은 쪽에서 큰 쪽으로 가다가 반사하면 반파장만큼 어긋난다. 반대면 어긋나지 않는다.
## 간섭 조건
비누막처럼 한쪽에서만 반파장이 어긋날 때는 다음과 같다.
$$2nd\cos\theta_2=\left(m+\tfrac12\right)\lambda\quad\text{(보강)}$$
$$2nd\cos\theta_2=m\lambda\quad\text{(상쇄)}$$
유리 위의 코팅처럼 양쪽에서 모두 어긋나면 두 조건이 서로 바뀐다.
## 무반사 코팅
수직으로 들어온 빛의 반사를 없애려면 상쇄 조건 $2nd=\lambda/2$, 곧
$$d=\frac{\lambda}{4n}$$
이고 두 반사광의 세기도 같아야 하므로 $n=\sqrt{n_{\text{유리}}}$이다. $\sqrt{1.52}\approx1.23$인 단단한 재료가 없어 흔히 1.38인 플루오린화 마그네슘을 쓴다. 반사율은 약 4.3%에서 1.3%로 줄어든다.
## 각도에 따라 색이 변하는 이유
비스듬히 볼수록 $\cos\theta_2$가 작아져 강하게 반사되는 파장이 짧은 쪽으로 옮겨 간다.`,
  lim: '막의 두께가 고르고 빛을 흡수하지 않는다고 가정했다. 막이 수 µm보다 두꺼우면 가시광선 안에 보강되는 파장이 너무 많아져 색이 섞여 희게 보인다. 실제 렌즈에는 여러 층의 막을 입혀 넓은 파장에서 반사를 줄인다.', next: ['michelson', 'polarization'],
  terms: [['박막 간섭', 'thin-film interference', '얇은 막의 두 면에서 반사한 빛이 겹쳐 일어나는 간섭.'], ['광경로차', 'optical path difference', '두 빛이 지나온 거리에 굴절률을 곱한 값의 차이.'], ['무반사 코팅', 'anti-reflection coating', '상쇄 간섭으로 반사를 줄이는 얇은 막.']],
  how: '막 안에서 여러 번 반사하는 효과까지 포함한 정확한 식으로 반사율을 구하고, 사람 눈의 등색 함수로 색을 계산한다. 어두운 색을 구별하기 쉽도록 밝기를 높여 표시한다.' },

{ id: 'michelson', t: '마이컬슨 간섭계와 결맞음 길이', en: 'Michelson interferometer', lv: 3, ib: [],
  s: '거울을 조금씩 옮기며 간섭무늬를 세고, 광원의 선폭이 넓어지면 무늬가 왜 금방 사라지는지 측정한다.',
  sim: { ar: [1.24, 0.58], p: { k: ['광원', { l: '레이저', n: '나트륨 등', d: 'LED', w: '백색광' }, 'n'], x: ['거울의 위치 차이', 'µm', -320, 320, 1, 40], v: ['거울을 옮기는 속력', 'nm/s', 0, 600, 20, 160] }, pre: [['나트륨 등의 무늬가 흐려지는 곳', { k: 'n', x: 145 }], ['백색광의 가운데', { k: 'w', x: 0, v: 100 }], ['LED의 결맞음 길이', { k: 'd', x: 8 }]],
    init: (p) => ({ x: p.x, x0: p.x }), on(s, p, k) { if (k === 'x' || k === 'k') s.x = s.x0 = p.x; }, step(s, p, dt, api) { s.x += p.v * 1e-3 * dt; if (s.x > 330) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.42, 0.58], 16) : g.cols(g.R, [0.44, 0.56], 26), [P, Q] = g.nar ? g.cols(A, [0.5, 0.5], 14) : g.rows(A, [0.42, 0.58], 14), S = SRC[p.k], c = p.k === 'w' ? 'ink' : css(S[0][2]), cx = P.x + P.w * 0.48, cy = P.y + P.h * 0.55, a = min(P.w * 0.38, P.h * 0.42), m2 = cx + a + clamp(s.x * 0.02, -6, 6); g.ln(cx - a, cy, cx, cy, c, 3); g.ln(cx, cy, cx, cy - a, c, 2.2); g.ln(cx, cy, m2, cy, c, 2.2); g.ln(cx, cy, cx, cy + a * 0.85, c, 3); g.ln(cx - 13, cy + 13, cx + 13, cy - 13, 's1', 3.5); g.ln(cx - 14, cy - a - 1, cx + 14, cy - a - 1, 'ink', 4); g.ln(m2 + 1, cy - 14, m2 + 1, cy + 14, 'ink', 4); g.re(cx - a - 24, cy - 9, 24, 18, 'sub/60', 'ink', 1.5, 3); g.tx('광원', cx - a - 12, cy + 19, 'ink', 11.5, 'center'); g.tx('고정 거울', cx + 20, cy - a + 1, 'ink', 11.5); g.tx('움직이는 거울', min(m2 + 4, P.x + P.w - 4), cy + 25, 'ink', 11.5, g.nar ? 'center' : 'center'); g.tx('스크린', cx + 8, cy + a * 0.82, 'ink', 11.5);
      const z = min(Q.w, Q.h), r = { x: Q.x + (Q.w - z) / 2, y: Q.y + (Q.h - z) / 2, w: z, h: z }, N = 128, F = (s.F ||= new Float32Array(N * N)); g.field(F, N, N, r, { paint: (d) => { for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const u = ((i + 0.5) / N - 0.5) * 2, v = ((j + 0.5) / N - 0.5) * 2, q = (j * N + i) * 4, t = hypot(u, v); if (t > 1) { d[q + 3] = 0; continue; } const D = 2 * s.x * cos(0.16 * t); let R0 = 0, G0 = 0, B0 = 0; for (const L of S) { const I = ((1 + fringe(L, D)) / 2) * L[3]; R0 += I * L[2][0]; G0 += I * L[2][1]; B0 += I * L[2][2]; } d[q] = R0; d[q + 1] = G0; d[q + 2] = B0; d[q + 3] = 255; } } }); g.ci(r.x + z / 2, r.y + z / 2, z / 2, null, 'line', 1.5);
      const [C, D] = g.rows(B, [1, 1], 16), V = g.plot(C, { x: [-320, 320], y: [0, 1.08], xl: '거울의 위치 차이 (µm)', yl: '무늬의 또렷함(가시도)' }), n = 480, E = range(n + 1, (i) => { const x = -320 + (640 * i) / n; return [x, vis(p.k, 2 * x)]; }); if (p.k === 'w' || p.k === 'd') { const w = p.k === 'w' ? 6 : 40; for (let i = 0; i <= 120; i++) { const x = -w + (2 * w * i) / 120; E.push([x, vis(p.k, 2 * x)]); } E.sort((a, b) => a[0] - b[0]); } V.cl(() => g.pl([[V.X(-320), V.Y(0)], ...E.map((q) => [V.X(q[0]), V.Y(q[1])]), [V.X(320), V.Y(0)]], null, 0, { fill: 's1/30', close: true })); V.cv(E, 's1', 2.2); V.dot(clamp(s.x, -320, 320), vis(p.k, 2 * s.x), 's2', 5.5);
      const I = (x) => { let a = 0, m = 0; for (const L of S) { a += L[3] * (1 + fringe(L, 2 * x)) / 2; m += L[3]; } return a / m; }, U = g.plot(D, { x: [s.x - 1, s.x + 1], y: [0, 1.08], xl: '거울의 위치 차이 (µm)', yl: '가운데의 밝기' }); U.fn(I, 's1', 2.2); U.vl(s.x, 's2', null, []); U.dot(s.x, I(s.x), 's2', 5.5);
    },
    read(s, p) { const L = SRC[p.k][0][0], dl = { l: 0, n: 0, d: 20, w: 250 }[p.k]; return [['가시도', fx(vis(p.k, 2 * s.x), 2)], ['지나간 무늬의 수', p.k === 'w' ? '–' : fx((2000 * (s.x - s.x0)) / L, 1)], ['광경로차', fx(2 * s.x, 2) + ' µm'], ['결맞음 길이의 어림값', p.k === 'l' ? '수십 cm 이상' : p.k === 'n' ? '581 µm마다 또렷해짐' : fx(((p.k === 'w' ? 540 : L) ** 2 / dl) * 1e-3, 1) + ' µm']]; } },
  q: [['무늬가 1000개 지나가는 동안 거울은 얼마나 움직였는가? (파장 632.8 nm)', '316.4 µm다. 거울이 반 파장만큼 움직이면 빛은 왕복하므로 경로가 한 파장 바뀌고 무늬 하나가 지나간다.'], ['나트륨 등에서는 거울을 옮길 때 무늬가 흐려졌다가 다시 또렷해진다. 왜 그런가?', '거의 같은 두 파장(589.0 nm와 589.6 nm)이 각자 무늬를 만들기 때문이다. 두 무늬가 반 칸 어긋나면 흐려지고, 한 칸 어긋나면 다시 겹친다. 이 간격으로 두 파장의 차이를 측정할 수 있다.']],
  x: R`## 직관
빛을 둘로 나누어 서로 다른 길로 보낸 뒤 다시 합치면, 두 길의 길이 차이에 따라 밝아지거나 어두워진다. 파장이 자의 눈금 구실을 하므로 1 µm보다 훨씬 작은 이동도 셀 수 있다.
## 단색광
거울의 위치 차이가 $x$이면 광경로차는 $\Delta=2x$이고, 가운데의 세기는
$$I=\frac{I_0}2\left(1+\cos\frac{2\pi\Delta}\lambda\right)$$
이다. 축에서 각 $\theta$만큼 벗어난 방향에서는 $\Delta=2x\cos\theta$이므로 둥근 무늬가 생긴다.
## 스펙트럼이 넓을 때
파수 $\sigma=1/\lambda$에 따른 세기 분포가 $S(\sigma)$이면 각 파장의 세기를 더한다.
$$I(\Delta)=\frac12\int S(\sigma)\left[1+\cos2\pi\sigma\Delta\right]d\sigma$$
곧 무늬의 모양은 스펙트럼의 푸리에 변환이다(위너–힌친 정리). 스펙트럼의 폭이 $\delta\lambda$이면 무늬는
$$l_c\sim\frac{\lambda^2}{\delta\lambda}$$
정도의 광경로차까지만 보인다. 이를 결맞음 길이라 한다.
## 나트륨의 이중선
두 선의 간격이 $\delta\lambda$이면 거울이
$$\Delta x=\frac{\lambda^2}{2\,\delta\lambda}\approx0.29\text{ mm}$$
움직일 때마다 무늬가 다시 또렷해진다. 두 선의 세기가 2:1이라 가장 흐릴 때도 완전히 사라지지는 않는다.
## 쓰임새
- 푸리에 변환 분광기: 무늬를 기록해 거꾸로 변환하면 스펙트럼이 된다.
- 광간섭 단층 촬영(OCT): 결맞음 길이가 짧은 빛으로 망막의 깊이별 구조를 찍는다.
- 중력파 검출기: 길이 4 km인 팔의 길이 변화를 양성자 지름의 만분의 1 수준까지 측정한다.
- 1887년 마이컬슨과 몰리는 이 장치로 빛의 속력이 방향에 따라 다르지 않음을 보였다.`,
  lim: '두 빛의 세기가 같고 거울이 완전히 평평하며 광분할기의 분산이 보정되었다고 가정했다. 백색광은 세 가지 색 띠의 합으로 단순화했다. 나트륨 선 각각의 폭도 실제로는 방전관의 온도와 압력에 따라 달라진다.', next: ['laser', 'gravitational-wave'],
  terms: [['결맞음 길이', 'coherence length', '간섭무늬가 보이는 광경로차의 한계. 스펙트럼의 폭에 반비례한다.'], ['가시도', 'visibility', '무늬의 또렷함. 가장 밝은 곳과 어두운 곳의 세기로 정의한다.'], ['위너–힌친 정리', 'Wiener–Khinchin theorem', '상관 함수와 전력 스펙트럼이 서로 푸리에 변환 관계라는 정리.'], ['광분할기', 'beam splitter', '빛을 반사광과 투과광으로 나누는 부품.']],
  how: '스펙트럼을 가우스 모양 선의 합으로 두고 세기를 정확한 식으로 계산한다. 둥근 무늬는 축에서 약 9도까지의 방향을 나타낸다.' },

{ id: 'laser', t: '레이저의 문턱과 율속 방정식', en: 'laser threshold', lv: 3, ib: [],
  s: '펌핑을 천천히 올리며 빛이 갑자기 강해지는 문턱을 찾고, 켜는 순간 세기가 출렁이는 이유를 두 개의 방정식으로 설명한다.',
  sim: { ar: [1.24, 0.58], p: { r: ['펌핑의 세기(문턱 = 1)', '', 0, 4, 0.05, 2], g: ['광자 수명 ÷ 들뜬상태 수명', '', -3, -1, 0.1, -2, { fmt: (v) => sig(10 ** v, 2) }], b: ['자발 방출이 섞이는 비율 β', '', -6, -1, 0.5, -4, { fmt: (v) => sig(10 ** v, 1) }] }, acts: { '펌핑 껐다 켜기': (s) => { s.N = 0; s.S = 1e-8; } }, pre: [['문턱 아래', { r: 0.8, b: -4 }], ['문턱 위', { r: 2, b: -4 }], ['문턱이 흐려진 레이저', { r: 1, b: -1 }]],
    init: () => { const r = new RNG(9); return { N: 0, S: 1e-8, T: 0, H: [], P: range(90, () => [r.u(), r.u(), r.u()]) }; }, step(s, p, dt) { const G = 10 ** p.g, b = 10 ** p.b, D = (dt * 7) / sqrt(G), n = ceil(D / 0.15), F = ([N, S]) => [G * (p.r - N * (1 + S)), (N - 1) * S + b * N]; let y = [s.N, s.S]; for (let i = 0; i < n; i++) y = rk4(y, (q) => F(q), D / n); s.N = y[0]; s.S = max(1e-12, y[1]); s.T += D; s.H.push([s.T * sqrt(G) , s.N, s.S]); if (s.H.length > 1300) s.H.shift(); },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.27, 0.73], 16), b = 10 ** p.b, xm = A.x + A.w * 0.12, xr = A.x + A.w * 0.72, y = A.y + A.h / 2, h = A.h * 0.7, al = clamp(sqrt(s.S) * 45, 0, 90); g.re(xm + 26, y - h / 2, xr - xm - 52, h, 'grid', 'line', 1.4, 5); g.re(xm, y - h * 0.2, xr - xm, h * 0.4, `s8/${round(al)}`); g.re(xr, y - h * 0.2, A.x + A.w - xr, h * 0.4, `s8/${round(al * 0.6)}`); s.P.forEach(([u, v, w]) => g.ci(xm + 34 + u * (xr - xm - 68), y - h / 2 + 7 + v * (h - 14), 2.6, w < clamp(s.N * 0.42, 0, 1) ? 's4' : 'sub/45')); g.re(xm - 7, y - h * 0.55, 7, h * 1.1, 'ink'); g.re(xr, y - h * 0.55, 4, h * 1.1, 'sub'); g.tx('전반사 거울', xm - 3, A.y + A.h - 1, 'sub', 11, 'center'); g.tx('출력 거울', xr + 2, A.y + A.h - 1, 'sub', 11, 'center'); g.tx('출력', A.x + A.w - 4, y - h * 0.2 - 10, 'ink', 12, 'right');
      const [C, D] = g.nar ? g.rows(B, [1, 1], 16) : g.cols(B, [0.58, 0.42], 26), t1 = max(42, s.H.length ? s.H[s.H.length - 1][0] : 0), mx = max(1.6, ...s.H.filter((q) => q[0] > t1 - 42).map((q) => max(q[1], q[2]))) * 1.1, V = g.plot(C, { x: [t1 - 42, t1], y: [0, mx], xl: '시간(이완 진동의 시간 단위)', yl: '문턱값에 대한 비' }); V.hl(1, 'sub', null, [3, 4]); V.cv(s.H.map((q) => [q[0], q[2]]), 's8', 2.2); V.cv(s.H.map((q) => [q[0], q[1]]), 's4', 2.2); g.leg([['빛의 세기 S', 's8'], ['밀도 반전 N', 's4']], V.b.x + V.b.w, V.b.y - 11, 'right');
      const U = g.plot(D, { x: [0, 4], y: [-6.5, 1], xl: '펌핑의 세기', yl: '정상 상태의 세기', yt: [[-6, '10^{−6}'], [-4, '10^{−4}'], [-2, '10^{−2}'], [0, '1']] }); U.fn((r) => log10(max(1e-9, laserS(r, b))), 's8', 2.4, null, 0.001, 4); U.vl(1, 'sub', '문턱'); U.dot(p.r, clamp(log10(max(1e-9, s.S)), -6.5, 1), 's2', 5.5);
    },
    read(s, p) { const G = 10 ** p.g, S = laserS(p.r, 10 ** p.b); return [['빛의 세기 S', sig(s.S, 3)], ['정상 상태 이론값', sig(S, 3)], ['밀도 반전 N', fx(s.N, 3)], ...(p.r > 1.02 ? [['이완 진동의 주기', fx(TAU / sqrt(G * (p.r - 1)), 0) + ' × 광자 수명']] : [['상태', '문턱 아래']])]; } },
  q: [['문턱 위에서 펌핑을 2배로 올리면 밀도 반전도 2배가 되는가?', '되지 않는다. 정상 상태의 밀도 반전은 문턱값에 고정된다. 이득이 손실과 같아야 빛의 세기가 일정하기 때문이다. 늘어난 펌핑은 모두 빛으로 나간다.'], ['문턱 아래에서도 빛이 조금 나온다. 레이저 빛과 무엇이 다른가?', '자발 방출로 나온 빛이라 위상과 방향이 제각각이다. 문턱을 넘으면 유도 방출이 지배해 하나의 모드에 위상이 맞은 광자가 모인다.']],
  x: R`## 직관
거울 사이를 오가는 빛은 매질을 지날 때마다 조금 증폭되고 거울에서 조금 잃는다. 증폭이 손실보다 조금이라도 크면 눈덩이처럼 불어난다. 그 경계가 문턱이다.
## 세 가지 과정
- 흡수: 바닥상태의 원자가 광자를 흡수한다.
- 자발 방출: 들뜬 원자가 저절로 광자를 낸다. 방향과 위상이 무작위다.
- 유도 방출: 지나가는 광자와 같은 진동수, 방향, 위상의 광자를 낸다. 확률이 이미 있는 광자의 수에 비례한다.
들뜬 원자가 더 많은 밀도 반전 상태에서만 순 증폭이 일어난다. 두 준위만으로는 열평형이나 빛의 흡수로 반전을 유지할 수 없어 세 개 이상의 준위를 쓴다.
## 율속 방정식
광자 수명을 시간 단위로, 문턱의 밀도 반전을 1로 놓으면
$$\frac{dS}{dt}=(N-1)S+\beta N$$
$$\frac{dN}{dt}=\gamma\left(r-N-NS\right)$$
이다. $\gamma$는 광자 수명과 들뜬상태 수명의 비, $r$은 펌핑, $\beta$는 자발 방출이 레이저 모드로 들어가는 비율이다.
## 정상 상태
$\beta\to0$이면 해가 둘로 나뉜다.
- $r<1$: $S=0$, $N=r$
- $r>1$: $S=r-1$, $N=1$
$\beta$가 유한하면 두 해가 매끄럽게 이어진다.
$$S=\frac{(r-1)+\sqrt{(r-1)^2+4\beta r}}2$$
## 이완 진동
$S=S_0+s$, $N=1+n$으로 선형화하면
$$\ddot s+\gamma r\,\dot s+\gamma(r-1)s=0$$
인 감쇠 진동이 된다. 반도체 레이저를 빠르게 켜고 끄는 속력의 한계가 이 진동수로 정해진다.
## 상전이와의 유사성
$S$를 질서 변수로 보면 문턱은 이차 상전이와 같은 모양이고, $\beta$는 외부 자기장과 같은 역할을 한다. 다만 레이저는 에너지가 계속 흐르는 비평형 상태다.`,
  lim: '하나의 모드만 다루고 매질의 분극이 순간적으로 따라온다고 보았다. 분극의 응답이 느리면 방정식이 셋이 되어 로렌츠 방정식과 같은 형태가 되고 혼돈이 나타날 수 있다. 광자 수의 양자적 요동은 포함하지 않았다.', next: ['photon-statistics', 'lorenz'],
  terms: [['유도 방출', 'stimulated emission', '들어온 광자와 같은 상태의 광자를 내며 원자가 낮은 준위로 내려가는 과정.'], ['밀도 반전', 'population inversion', '높은 준위의 원자가 낮은 준위보다 많은 상태.'], ['문턱', 'threshold', '이득이 손실과 같아져 레이저 발진이 시작되는 펌핑의 세기.'], ['이완 진동', 'relaxation oscillation', '빛의 세기와 밀도 반전이 에너지를 주고받으며 출렁이는 감쇠 진동.']],
  how: '두 방정식을 4차 룽게–쿠타법으로 적분한다. 그림에서 노란 점의 비율은 들뜬 원자의 비율을 어림으로 나타낸 것이다.' },

{ id: 'photon-statistics', t: '광자 통계와 이차 상관 함수', en: 'photon statistics and g²(τ)', lv: 4, ib: [],
  s: '레이저, 열광, 단일 원자의 빛을 광자 하나하나로 세어, 평균 밝기가 같아도 광자가 도착하는 방식이 다름을 g²(τ)로 구별한다.',
  sim: { ar: [1.26, 0.58], re: true, p: { k: ['광원', { l: '레이저', t: '열광', a: '단일 원자' }, 't'], r: ['빛의 세기(단위 시간당 광자 또는 들뜸)', '', 1, 20, 1, 8] },
    init: (p) => { const P = new Photons(p.k, p.r); P.run(40); return { P, ev: P.ev.slice(), t0: P.t, c: 0 }; }, step(s, p, dt) { s.P.run((dt * 1500) / (3 + p.r)); s.c += dt; if (s.c > 0.9) { s.c = 0; s.ev = s.P.ev.slice(); s.t0 = s.P.t; } },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.24, 0.76], 18), P = s.P, W = 12, x0 = A.x + 44, w = A.w - 48, X = (t) => x0 + ((t - (s.t0 - W)) / W) * w; g.tx('검출기가 광자를 센 시각', A.x, A.y + 5, 'sub', 11.5); [['검출 1', 's1'], ['검출 2', 's2']].forEach(([n, c], k) => { const y = A.y + 18 + k * ((A.h - 24) / 2), h = (A.h - 24) / 2 - 6; g.tx(n, A.x, y + h / 2, 'ink', 11.5); g.ln(x0, y + h, x0 + w, y + h, 'line', 1); for (const [t, d] of s.ev) if (d === k && t > s.t0 - W) g.ln(X(t), y + 2, X(t), y + h, c, 1.6); });
      const [C, D] = g.nar ? g.rows(B, [1, 1], 16) : g.cols(B, [1, 1], 28), th = { l: () => 1, t: (u) => 1 + exp(-2 * abs(u)), a: (u) => 1 - exp(-(1 + p.r) * abs(u)) }[p.k], V = g.plot(C, { x: [-4, 4], y: [0, 2.3], xl: '검출 시각의 차이 τ (결맞음 시간 또는 수명)', yl: 'g²(τ)' }); for (let b = 0; b < 80; b++) { const u = -4 + b * 0.1, v = P.g2(b); g.re(V.X(u) + 0.5, V.Y(0), V.X(u + 0.1) - V.X(u) - 1, V.Y(min(2.3, v)) - V.Y(0), 's1/50'); } V.fn(th, 's2', 2.4); V.hl(1, 'sub', null, [3, 4]); g.leg([['세어서 얻은 값', 's1'], ['이론', 's2']], V.b.x + V.b.w, V.b.y - 11, 'right');
      let m = 0; for (let n = 0; n < 40; n++) m += (n * P.P[n]) / (P.W || 1); const nm = clamp(ceil(m * 3.4) + 3, 6, 24), q = 1 / P.w, M = 1 / (q + 0.5 * q * q * (exp(-2 / q) - 1)), pr = (n) => pois(n, m), be = (n) => bose(n, m, M), top = max(...range(nm, (n) => max(pr(n), P.P[n] / (P.W || 1), p.k === 't' ? be(n) : 0))) * 1.15, U = g.plot(D, { x: [-0.6, nm - 0.4], y: [0, top], xl: '짧은 시간 동안 센 광자의 수 n', yl: '확률', xt: range(ceil(nm / (nm > 12 ? 4 : 2)), (i) => [i * (nm > 12 ? 4 : 2)]) }); for (let n = 0; n < nm; n++) g.re(U.X(n - 0.36), U.Y(0), U.X(n + 0.36) - U.X(n - 0.36), U.Y(P.P[n] / (P.W || 1)) - U.Y(0), 's1/50'); U.cv(range(nm, (n) => [n, pr(n)]), 's3', 2, [5, 4]); if (p.k === 't') U.cv(range(nm, (n) => [n, be(n)]), 's2', 2.4); g.leg([['푸아송 분포', 's3', true], ...(p.k === 't' ? [['열광의 분포', 's2']] : [])], U.b.x + U.b.w, U.b.y - 11, 'right');
    },
    read(s, p) { const P = s.P, z = (P.H[39] + P.H[40]) / 2 / ((P.N1 * P.N2 * 0.1) / P.T || 1); let m = 0, v = 0; for (let n = 0; n < 40; n++) m += (n * P.P[n]) / (P.W || 1); for (let n = 0; n < 40; n++) v += ((n - m) ** 2 * P.P[n]) / (P.W || 1); return [['g²(0)', fx(z, 2)], ['센 광자의 수', sig(P.N1 + P.N2, 3)], ['분산 ÷ 평균', fx(m ? v / m : 0, 2)], ['판정', { l: '무작위(결맞은 빛)', t: '몰려서 도착', a: '떨어져서 도착(비고전적)' }[p.k]]]; } },
  q: [['평균 밝기를 같게 하면 레이저와 전구의 광자를 세어 구별할 수 있는가?', '구별할 수 있다. 전구처럼 열적인 빛은 세기가 요동하므로 광자가 몰려서 도착하고 $g^2(0)=2$다. 레이저의 광자는 서로 무관하게 도착해 $g^2(\\tau)=1$이다.'], ['단일 원자의 빛에서 $g^2(0)$이 0이 되는 이유는 무엇인가?', '원자 하나는 광자를 한 번에 하나만 낼 수 있고, 다시 내려면 먼저 들떠야 하기 때문이다. 이 결과는 세기가 요동하는 고전적인 파동으로는 설명할 수 없다.']],
  x: R`## 직관
빗방울이 떨어지는 시각을 생각해 보자. 완전히 제각각 떨어지는 비, 소나기처럼 몰려오는 비, 수도꼭지처럼 일정한 간격으로 떨어지는 물은 평균 양이 같아도 다르다. 빛에도 이 세 종류가 있다.
## 이차 상관 함수
빛을 반으로 나누어 두 검출기로 받고, 시간 $\tau$만큼 떨어져 함께 검출되는 비율을 우연의 비율로 나눈다(핸버리 브라운–트위스 실험).
$$g^{(2)}(\tau)=\frac{\langle\hat a^\dagger\hat a^\dagger(\tau)\hat a(\tau)\hat a\rangle}{\langle\hat a^\dagger\hat a\rangle^2}$$
하나의 모드에서 $\tau=0$이면
$$g^{(2)}(0)=\frac{\langle n(n-1)\rangle}{\langle n\rangle^2}=1+\frac{(\Delta n)^2-\langle n\rangle}{\langle n\rangle^2}$$
이다.
## 세 가지 빛
| 빛의 상태 | 광자 수 분포 | g²(0) |
|---|---|---|
| 결맞은 상태(레이저) | 푸아송 | 1 |
| 열적 상태 | 보스–아인슈타인 | 2 |
| n-광자 상태 | 정확히 n개 | 1 − 1/n |
열광에서는 $g^{(2)}(\tau)=1+|g^{(1)}(\tau)|^2$이다. 이 식으로 두 망원경의 세기 상관에서 별의 각지름을 구할 수 있다.
## 고전의 한계
세기 $I(t)$가 보통의 확률 변수라면 코시–슈바르츠 부등식에서
$$g^{(2)}(0)=\frac{\langle I^2\rangle}{\langle I\rangle^2}\ge1,¦\qquad g^{(2)}(\tau)\le g^{(2)}(0)$$
이어야 한다. 단일 원자의 형광은 두 조건을 모두 어긴다. 1977년 킴블, 대지네, 맨델이 나트륨 원자빔에서 이 반뭉침을 관측했고, 이는 광전 효과보다 더 직접적인 광자의 증거로 여겨진다.
## 쓰임새
$g^{(2)}(0)<0.5$이면 하나의 발광체에서 나온 빛임을 뜻한다. 양자 암호 통신과 광자 양자 컴퓨터에 쓸 단일 광자 광원을 평가하는 표준 척도다.`,
  lim: '검출기의 효율과 불감 시간, 배경 잡음을 무시했다. 효율이 낮아도 g²는 변하지 않지만 광자 수 분포는 푸아송 분포에 가까워진다. 단일 원자는 결맞은 구동이 아니라 무작위로 들뜨는 모형이라 라비 진동이 나타나지 않는다.', next: ['wigner', 'bloch'],
  terms: [['이차 상관 함수', 'second-order correlation function', '두 광자가 시간 차이 τ를 두고 검출될 확률을 우연의 확률로 나눈 함수.'], ['뭉침', 'bunching', '광자가 몰려 도착하는 성질. g²(0) > g²(τ)이다.'], ['반뭉침', 'antibunching', '광자가 서로 떨어져 도착하는 성질. 고전적인 빛으로는 불가능하다.'], ['결맞은 상태', 'coherent state', '광자 수가 푸아송 분포를 따르며 고전적인 파동에 가장 가까운 양자 상태.']],
  how: '열광은 복소 진폭이 무작위로 요동하는 과정(오른슈타인–울렌베크 과정)으로 세기를 만들고, 그 세기에 비례하는 확률로 광자를 발생시킨다. 광자 수 분포는 결맞음 시간의 0.2배인 구간에서 센다.' },
];

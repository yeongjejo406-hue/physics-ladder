import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, fx, sig, mod, exp, log, log10, floor, ceil, round, atan2, asin, acos, RNG, cam } from '../core/util.js';
const R = String.raw;
export const contour = (F, nx, ny, lv, put) => { for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) { const a = F[j * nx + i] - lv, b = F[j * nx + i + 1] - lv, c = F[(j + 1) * nx + i + 1] - lv, d = F[(j + 1) * nx + i] - lv, P = []; if (a * b < 0) P.push([i + a / (a - b), j]); if (b * c < 0) P.push([i + 1, j + b / (b - c)]); if (c * d < 0) P.push([i + d / (d - c), j + 1]); if (d * a < 0) P.push([i, j + a / (a - d)]); if (P.length >= 2) put(P[0], P[1]); if (P.length === 4) put(P[2], P[3]); } };
// 분말 회절: 반사마다 면 간격, 겹친 수, 구조 인자
export const LAT = { s: '단순 입방', b: '체심 입방', f: '면심 입방', d: '다이아몬드' }; const BAS = { s: [[0, 0, 0]], b: [[0, 0, 0], [0.5, 0.5, 0.5]], f: [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]] }; BAS.d = [...BAS.f, ...BAS.f.map((v) => v.map((x) => x + 0.25))];
export const F2 = (t, h) => { let a = 0, b = 0; for (const r of BAS[t]) { const q = TAU * (h[0] * r[0] + h[1] * r[1] + h[2] * r[2]); a += cos(q); b += sin(q); } return a * a + b * b; };
const mult = ([h, k, l]) => { const S = new Set(); for (const p of [[h, k, l], [h, l, k], [k, h, l], [k, l, h], [l, h, k], [l, k, h]]) for (let s = 0; s < 8; s++) S.add([p[0] * (s & 1 ? -1 : 1), p[1] * (s & 2 ? -1 : 1), p[2] * (s & 4 ? -1 : 1)].map((x) => x + 0).join()); return S.size; };
export const peaks = (t, a, lam, B = 0) => { const O = [], m = floor((2 * a) / lam); for (let h = 0; h <= m; h++) for (let k = 0; k <= h; k++) for (let l = 0; l <= k; l++) { const N = h * h + k * k + l * l; if (!N) continue; const s = (lam * sqrt(N)) / (2 * a); if (s >= 0.985) continue; const F = F2(t, [h, k, l]); if (F < 1e-6) continue; const th = asin(s), q = s / lam, f = 0.25 + 0.75 * exp(-5 * q * q); O.push({ h: [h, k, l], t: (2 * th) / DEG, d: a / sqrt(N), m: mult([h, k, l]), I: (F / BAS[t].length ** 2) * mult([h, k, l]) * f * f * exp(-2 * B * q * q) * ((1 + cos(2 * th) ** 2) / (s * s * cos(th))) }); } O.sort((x, y) => x.t - y.t); const T = max(...O.map((q) => q.I), 1e-9); for (const q of O) q.I /= T; return O; };
export const scherrer = (lam, D, t2) => (0.94 * lam) / (D * 10 * cos((t2 * DEG) / 2)) / DEG; // 도
// 이원자 사슬의 분산 관계: C = 1, m = 1, 다른 질량 M
export const disp = (k, M) => { const s = 1 + 1 / M, q = sqrt(max(0, s * s - (4 * sin(k / 2) ** 2) / M)); return [sqrt(max(0, s - q)), sqrt(s + q)]; };
export const pol = (k, M, b) => { if (abs(k - PI) < 2e-3) k = PI - 2e-3; const w2 = disp(k, M)[b] ** 2, c = [1 + cos(k), -sin(k)]; let u = [c[0], c[1]], v = [2 - w2, 0]; if (hypot(...u, ...v) < 1e-3) { u = [2 - M * w2, 0]; v = [c[0], -c[1]]; } const n = max(hypot(...u), hypot(...v)) || 1; return { u: u.map((x) => x / n), v: v.map((x) => x / n) }; };
// 정사각 격자의 꽉묶음 띠
export const band = (x, y, t2) => -2 * (cos(x) + cos(y)) - 4 * t2 * cos(x) * cos(y);
const NK = 96; export const fermi = (n, t2, T) => { const E = new Float64Array(160 * 160); for (let j = 0; j < 160; j++) for (let i = 0; i < 160; i++) E[j * 160 + i] = band((TAU * (i + 0.5)) / 160 - PI, (TAU * (j + 0.5)) / 160 - PI, t2); if (T < 0.02) { const S = E.slice().sort(), k = clamp((n / 2) * S.length, 0, S.length - 1), i = floor(k); return S[i] + (S[min(S.length - 1, i + 1)] - S[i]) * (k - i); } let a = -12, b = 12; for (let i = 0; i < 50; i++) { const m = (a + b) / 2; let s = 0; for (const e of E) s += 1 / (exp((e - m) / T) + 1); if ((2 * s) / E.length < n) a = m; else b = m; } return (a + b) / 2; };
export const dosOf = (t2, nb = 120, N = 420) => { const lo = -4 - 4 * abs(t2) - 0.1, hi = 4 + 4 * abs(t2) + 0.1, H = new Float64Array(nb), w = (hi - lo) / nb; for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const e = band((TAU * (i + 0.5)) / N, (TAU * (j + 0.5)) / N, t2); H[floor((e - lo) / w)] += 1; } return { lo, w, H: H.map((v) => (2 * v) / N / N / w) }; };
export const current = (mu, t2, T, dx) => { let s = 0; const N = 120; for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const x = (TAU * (i + 0.5)) / N, y = (TAU * (j + 0.5)) / N, e = band(x - dx, y, t2), f = T < 0.02 ? (e < mu ? 1 : 0) : 1 / (exp((e - mu) / T) + 1); s += f * (2 * sin(x) + 4 * t2 * sin(x) * cos(y)); } return (2 * s) / N / N; };
export default [
{ id: 'crystal-diffraction', t: '결정의 X선 회절', en: 'X-ray diffraction', lv: 3, ib: [],
  s: '원자를 쌓는 방법을 바꾸며 분말 회절 무늬를 계산하고, 나타나는 봉우리와 사라지는 봉우리로 결정 구조를 알아내는 방법을 익힌다.',
  sim: { ar: [1.36, 0.58], p: { s: ['결정 구조', LAT, 'f'], a: ['격자 상수 a', 'Å', 2.5, 6.5, 0.005, 3.615, { d: 3 }], l: ['X선의 파장', 'Å', 0.5, 2.5, 0.001, 1.541, { d: 3 }], D: ['결정 알갱이의 크기', 'nm', 3, 100, 1, 40], B: ['열 진동의 크기 B', 'Å²', 0, 4, 0.1, 0.5], n: ['살펴볼 봉우리', '번째', 1, 8, 1, 1] }, pre: [['구리', { s: 'f', a: 3.615, l: 1.541 }], ['철', { s: 'b', a: 2.866, l: 1.541 }], ['규소', { s: 'd', a: 5.431, l: 1.541 }], ['나노 알갱이', { s: 'f', a: 3.615, l: 1.541, D: 4 }]], init: () => ({ y: 0.6 }), step(s, p, dt) { s.y += dt * 0.25; },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.46, 0.54], 14) : g.cols(g.R, [0.4, 0.6], 28), L = peaks(p.s, p.a, p.l, p.B), k = L[min(p.n, L.length) - 1], C = cam(s.y, 0.42), S = min(A.w, A.h) * 0.5, X = A.x + A.w / 2, Y = A.y + A.h / 2, P = (v) => { const [a, b, d] = C(v[0] - 0.5, v[1] - 0.5, v[2] - 0.5); return [X + S * a, Y - S * b, d]; }, O = []; for (const a of [0, 1]) for (const b of [0, 1]) { for (const e of [[[0, a, b], [1, a, b]], [[a, 0, b], [a, 1, b]], [[a, b, 0], [a, b, 1]]]) { const q = P(e[0]), r = P(e[1]); g.ln(q[0], q[1], r[0], r[1], 'sub/70', 1.2); } } if (k) { const [h, q, l] = k.h; for (let c = 1; c <= h + q + l; c++) { const V = [], E = [[[0, 0, 0], 0], [[0, 1, 0], 0], [[0, 0, 1], 0], [[0, 1, 1], 0], [[0, 0, 0], 1], [[1, 0, 0], 1], [[0, 0, 1], 1], [[1, 0, 1], 1], [[0, 0, 0], 2], [[1, 0, 0], 2], [[0, 1, 0], 2], [[1, 1, 0], 2]]; for (const [o, ax] of E) { const n = [h, q, l][ax], r = c - (h * o[0] + q * o[1] + l * o[2]); if (n && r / n >= -1e-9 && r / n <= 1 + 1e-9) { const v = [...o]; v[ax] = r / n; if (!V.some((w) => hypot(w[0] - v[0], w[1] - v[1], w[2] - v[2]) < 1e-6)) V.push(v); } } if (V.length < 3) continue; const m = [0, 1, 2].map((i) => V.reduce((a, v) => a + v[i], 0) / V.length), n = [h, q, l], u = V[0].map((x, i) => x - m[i]), w = [n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0]], ang = (v) => { const d = v.map((x, i) => x - m[i]), N = hypot(...w) || 1, M = hypot(...u) || 1; return atan2((d[0] * w[0] + d[1] * w[1] + d[2] * w[2]) / N, (d[0] * u[0] + d[1] * u[1] + d[2] * u[2]) / M); }; V.sort((a, b) => ang(a) - ang(b)); g.pl(V.map((v) => P(v)), 's2/80', 1.3, { close: true, fill: 's2/20' }); if (c >= 4) break; } }
      for (const b of BAS[p.s]) for (const i of [0, 1]) for (const j of [0, 1]) for (const l of [0, 1]) { const v = [b[0] + i, b[1] + j, b[2] + l]; if (v.every((x) => x <= 1.001)) O.push([...P(v), b[0] % 0.5 ? 's3' : 's1']); } O.sort((a, b) => a[2] - b[2]); for (const [x, y, d, c] of O) g.ci(x, y, S * (0.062 + 0.014 * d), c, 'stage', 1.4); if (k) g.tx(`(${k.h.join('')}) 면, d = ${fx(k.d, 3)} Å`, A.x + A.w / 2, A.y + A.h - 6, 'ink', 13, 'center', 'middle', 700, true);
      const lo = 10, hi = 130, V = g.plot(B, { x: [lo, hi], y: [0, 1.18], xl: '회절각 2θ (°)', yl: '세기 (가장 높은 봉우리 = 1)', noy: true }), W = L.map((q) => [q.t, q.I, hypot(scherrer(p.l, p.D, q.t), 0.12)]), wm = hypot(scherrer(p.l, p.D, W[0]?.[0] || 40), 0.12), n = 1400, pts = []; for (let i = 0; i <= n; i++) { const x = lo + ((hi - lo) * i) / n; let y = 0; for (const [t, I, w] of W) { const d = abs(x - t); if (d < 30 * w) { const z = d / w; y += I * (wm / w) * (0.6 * exp(-4 * Math.LN2 * z * z) + 0.4 / (1 + 4 * z * z)); } } pts.push([x, y]); } const top = max(1, ...pts.map((q) => q[1])); V.cv(pts.map(([x, y]) => [x, y / top]), 's1', 2); L.slice(0, 12).forEach((q, i) => { if (q.t > hi || q.I < 0.015) return; if (i && q.t - L[i - 1].t < (g.nar ? 6 : 3) && i !== min(p.n, L.length) - 1) return; const y = V.Y(min(1.08, (q.I * (wm / W[i][2])) / top + 0.04)) - 6; g.tx(q.h.join(''), V.X(q.t), y, 'ink', i === min(p.n, L.length) - 1 ? 13.5 : 11, 'center', 'middle', i === min(p.n, L.length) - 1 ? 700 : 400, true); }); if (k) V.vl(k.t, 's2');
    },
    read(s, p) { const L = peaks(p.s, p.a, p.l, p.B), k = L[min(p.n, L.length) - 1]; if (!k) return [['봉우리', '없음 (파장이 너무 길다)', 'warn']]; return [['고른 면', `(${k.h.join('')}), 같은 면 ${k.m}개`], ['회절각 2θ', fx(k.t, 2) + '°'], ['확인: 2d sin θ', fx(2 * k.d * sin((k.t * DEG) / 2), 3) + ' Å'], ['봉우리의 폭(셰러)', fx(scherrer(p.l, p.D, k.t), 2) + '°']]; } },
  q: [['X선의 파장을 늘리면 봉우리는 더 큰 각도로 옮겨 가는가, 작은 각도로 옮겨 가는가?', '큰 각도로 옮겨 간다. $2d\\sin\\theta=\\lambda$에서 $d$가 그대로이므로 $\\sin\\theta$가 커져야 한다. 파장이 $2d$보다 길면 그 면의 회절은 사라진다.'], ['체심 입방 결정에서 (100) 봉우리가 보이지 않는 이유는 (100) 면이 없기 때문인가?', '면은 있다. 그러나 (100) 면들의 한가운데에 똑같은 원자가 놓인 면이 하나 더 있어, 이웃한 면에서 온 파동과 정확히 반파장 어긋나 상쇄된다.']],
  x: R`## 직관
줄지어 선 나무 사이로 들어온 물결이 특정한 방향에서만 강하게 되튀듯, 고르게 쌓인 원자는 정해진 각도에서만 X선을 강하게 되돌린다. X선의 파장이 원자 사이의 거리와 비슷해서 가능한 일이다.
## 브래그 조건
간격이 $d$인 이웃한 면에서 반사된 두 파동의 경로 차이는 $2d\sin\theta$다. 이것이 파장의 정수배일 때 보강된다.
$$2d\sin\theta=n\lambda$$
입방 결정에서 $(hkl)$ 면의 간격은
$$d_{hkl}=\frac a{\sqrt{h^2+k^2+l^2}}$$
이다.
## 구조 인자
단위 격자 안의 원자 하나하나가 낸 파동을 더하면
$$F_{hkl}=\sum_jf_je^{2\pi i(hx_j+ky_j+lz_j)}$$
이고 세기는 $|F|^2$에 비례한다. 원자의 배치에 따라 정확히 상쇄되는 반사가 있다.

| 구조 | 나타나는 반사 |
|---|---|
| 단순 입방 | 모두 |
| 체심 입방 | $h+k+l$이 짝수 |
| 면심 입방 | $h,k,l$이 모두 홀수이거나 모두 짝수 |
| 다이아몬드 | 면심의 조건에서 $h+k+l=4n+2$를 뺀 것 |

나타나는 봉우리의 $\sin^2\theta$ 비율만 보아도 구조를 가릴 수 있다. 체심은 2:4:6:8, 면심은 3:4:8:11이다.
## 봉우리의 폭과 높이
- 알갱이가 작으면 더해지는 면의 수가 적어 봉우리가 넓어진다. 셰러의 식: $\beta=0.94\lambda/(D\cos\theta)$
- 원자가 열로 진동하면 큰 각도의 봉우리부터 약해진다(디바이–월러 인자). 봉우리의 위치와 폭은 바뀌지 않는다.
- 분말에서는 같은 간격을 가진 면의 수가 많을수록 세다.

## 의미
회절 무늬는 전자 밀도를 [[fourier|푸리에 변환]]한 것이다. 1953년 DNA의 이중 나선도, 오늘날 단백질의 구조도 이 방법으로 밝혀졌다.`,
  lim: '한 종류의 원자로 된 결정이고 원자의 산란 세기는 각도에 따라 줄어드는 간단한 함수로 어림했다. 그래서 봉우리의 위치와 사라지는 규칙은 정확하지만 높이의 비율은 실제와 조금 다르다. 배경과 Kα₂선, 결정 방향의 쏠림은 넣지 않았다.', next: ['x-ray', 'phonon', 'fraunhofer'],
  terms: [['브래그 조건', 'Bragg\'s law', '이웃한 원자면에서 반사된 파동이 보강되는 조건.'], ['밀러 지수', 'Miller indices', '결정면의 방향을 나타내는 세 정수.'], ['구조 인자', 'structure factor', '단위 격자가 산란한 파동을 모두 더한 값.'], ['격자 상수', 'lattice constant', '단위 격자 한 변의 길이.'], ['분말 회절', 'powder diffraction', '방향이 제각각인 작은 결정 무리로 얻는 회절.']],
  how: '왼쪽은 단위 격자와 고른 결정면이다. 초록색 원자는 다이아몬드 구조에서 1/4만큼 옮겨진 원자다. 예시의 격자 상수는 실제 값이다.' },

{ id: 'phonon', t: '격자 진동과 포논', en: 'lattice vibration and phonon', lv: 3, ib: [],
  s: '질량이 다른 두 원자가 번갈아 놓인 사슬의 진동을 고르며, 파장이 짧아지면 느려지는 이유와 진동이 금지되는 구간이 생기는 이유를 본다.',
  sim: { ar: [1.4, 0.6], pan: 'pan-y', hint: '분산 곡선 위를 눌러 진동을 고르세요', p: { q: ['파수 k', 'π/a', 0.02, 2, 0.01, 0.3], b: ['가지', { a: '음향', o: '광학' }, 'a'], M: ['질량의 비 M/m', '', 1, 4, 0.05, 2] }, pre: [['긴 파장의 소리', { q: 0.12, b: 'a', M: 2 }], ['경계의 음향 진동', { q: 1, b: 'a', M: 2 }], ['경계의 광학 진동', { q: 1, b: 'o', M: 2 }], ['광학 진동', { q: 0.06, b: 'o', M: 2 }], ['질량이 같으면', { q: 1, b: 'a', M: 1 }]], init: () => ({ u: 0 }), step(s, p, dt) { s.u += dt * 3.2; },
    geo: (g) => { const [A, B] = g.rows(g.R, [0.4, 0.6], 14), [C, D] = g.cols(B, [0.68, 0.32], g.nar ? 10 : 24); return { A, C, D }; }, vw(g, C, p, bare) { const o = { x: [0, 2], y: [0, 2.12], xl: '파수 k (π/a)', yl: '진동수 ω (√(C/m))', ny: 4, nx: 4 }; return bare ? g.view(C, o.x, o.y) : g.plot(C, o); },
    draw(g, s, p) {
      const { A, C, D } = this.geo(g), k = p.q * PI, b = p.b === 'o' ? 1 : 0, w = disp(k, p.M)[b], { u, v } = pol(k, p.M, b), n = g.nar ? 9 : 14, a = A.w / n, y1 = A.y + A.h * 0.26, y2 = A.y + A.h * 0.72, am = a * 0.17, H = A.h * 0.2, D0 = (c, x) => { const f = (k * x) / a - w * s.u; return c[0] * cos(f) - c[1] * sin(f); }, P = []; for (let i = -1; i <= n; i++) { P.push([A.x + (i + 0.25) * a, D0(u, (i + 0) * a), 0]); P.push([A.x + (i + 0.75) * a, D0(v, i * a), 1]); } const env = (c, off, col) => g.pl(range(180, (i) => { const x = (A.w * i) / 179, f = (k * (x - off * a)) / a - w * s.u; return [A.x + x, y2 - H * (c[0] * cos(f) - c[1] * sin(f))]; }), col, 1.3); g.clip({ x: A.x - 2, y: A.y, w: A.w + 4, h: A.h }, () => { for (let i = 0; i < P.length - 1; i++) { const x1 = P[i][0] + am * P[i][1], x2 = P[i + 1][0] + am * P[i + 1][1], N = 8; g.pl(range(N * 2 + 1, (j) => [x1 + ((x2 - x1) * j) / (2 * N), y1 + (j % 2 ? (j % 4 === 1 ? -4 : 4) : 0)]), 'sub/80', 1.1); } for (const [x, d, t] of P) g.ci(x + am * d, y1, t ? 5 + 2.2 * sqrt(p.M) : 6.2, t ? 's2' : 's1', 'stage', 1.5); g.ln(A.x, y2, A.x + A.w, y2, 'line', 1); env(u, 0.25, 's1/45'); env(v, 0.75, 's2/45'); for (const [x, d, t] of P) { g.ln(x, y2, x, y2 - H * d, t ? 's2/60' : 's1/60', 1.2); g.ci(x, y2 - H * d, 4, t ? 's2' : 's1'); } }); g.tx('원자의 실제 움직임', A.x, A.y + 4, 'sub', 11.5); g.tx('움직인 거리(오른쪽이 위)', A.x, y2 - H - 12, 'sub', 11.5);
      const V = this.vw(g, C, p); s.V = V; const g0 = disp(PI, p.M); if (p.M > 1.001) { V.cl(() => g.re(V.X(0), V.Y(g0[1]), V.X(2) - V.X(0), V.Y(g0[0]) - V.Y(g0[1]), 's8/18')); V.tx('금지된 구간', 1.96, (g0[0] + g0[1]) / 2, 'ink', 11.5, 'right', 'middle', 600); } for (const i of [0, 1]) { const c = i ? 's7' : 's3'; V.fn((x) => disp(x * PI, p.M)[i], c, 2.6, null, 0, 1); V.fn((x) => disp(x * PI, p.M)[i], c + '/60', 1.8, [5, 4], 1, 2); } V.vl(1, 'sub', '구역의 경계'); V.dot(p.q, w, 's2', 6.5);
      const nb = 76, G = new Float64Array(nb), N = 6000; for (let i = 0; i < N; i++) for (const z of disp((PI * (i + 0.5)) / N, p.M)) { const j = floor((z / 2.12) * nb); if (j < nb) G[j] += 1 / N; } const W = g.plot(D, { x: [0, 0.16], y: [0, 2.12], xl: '상태 밀도', noy: true, xt: [], yl: ' ' }); W.cl(() => { G.forEach((q, j) => { if (q) g.re(W.X(0), W.Y(((j + 1) / nb) * 2.12), W.X(min(q, 0.16)) - W.X(0), W.sy * (2.12 / nb) - 0.6, ((j + 0.5) / nb) * 2.12 > (g0[0] + g0[1]) / 2 ? 's7/60' : 's3/60'); }); }); W.hl(w, 's2');
    },
    read(s, p) { const k = p.q * PI, b = p.b === 'o' ? 1 : 0, w = disp(k, p.M)[b], h = 1e-4, vg = (disp(k + h, p.M)[b] - disp(k - h, p.M)[b]) / (2 * h), q = pol(k, p.M, b), g0 = disp(PI, p.M); return [['진동수 ω', fx(w, 3) + ' √(C/m)'], ['군속도 dω/dk', fx(abs(vg) < 5e-4 ? 0 : vg, 3)], ['두 원자의 진폭 비 M : m', `${fx(hypot(...q.v), 2)} : ${fx(hypot(...q.u), 2)}`], ['금지된 구간', p.M > 1.001 ? `${fx(g0[0], 2)} ~ ${fx(g0[1], 2)}` : '없음']]; },
    drag(s, p, x, y, ph, g, api) { const V = s.V; if (!V || (ph === 0 && !V.in(x, y, 6))) return false; const q = clamp(V.ix(x), 0.02, 2), D = disp(q * PI, p.M), t = V.iy(y); api.set('q', round(q * 100) / 100); api.set('b', abs(t - D[1]) < abs(t - D[0]) ? 'o' : 'a'); } },
  q: [['파장이 짧아질수록 격자를 지나는 진동의 빠르기는 어떻게 되는가?', '느려진다. 구역의 경계에서는 군속도가 0이 되어 에너지가 나아가지 않는 정상파가 된다. 이웃한 단위 격자가 정확히 반대로 움직여 양쪽에서 반사된 파동이 겹치기 때문이다.'], ['파수를 $2\\pi/a$만큼 늘리면 파장이 훨씬 짧은 새로운 진동이 되는가?', '아니다. 원자는 정해진 자리에만 있으므로 두 파동에서 원자의 움직임이 완전히 같다. 그래서 파수는 $-\\pi/a$에서 $\\pi/a$까지만 보면 충분하다.']],
  x: R`## 직관
긴 용수철에 구슬을 줄줄이 꿰어 한쪽 끝을 흔들면 파동이 퍼진다. 천천히 흔들면 매끄러운 끈처럼 움직이지만, 구슬 간격과 비슷한 파장에서는 구슬이 하나하나 떨어져 있다는 사실이 드러난다.
## 운동 방정식
질량 $m$과 $M$이 용수철 상수 $C$로 번갈아 이어져 있으면
$$m\ddot u_n=C(v_n+v_{n-1}-2u_n)$$
$$M\ddot v_n=C(u_{n+1}+u_n-2v_n)$$
이다. $u_n=ue^{i(kna-\omega t)}$, $v_n=ve^{i(kna-\omega t)}$를 넣으면
$$\omega^2=\frac C\mu\pm C\sqrt{\frac1{\mu^2}-\frac{4\sin^2(ka/2)}{mM}},\quad \frac1\mu=\frac1m+\frac1M$$
가 된다.
## 두 가지
- 음향 가지($-$): 파장이 길면 이웃한 원자가 함께 움직이고 $\omega=ck$다. 우리가 듣는 소리가 여기에 속한다.
- 광학 가지($+$): 이웃한 두 원자가 반대로 움직인다. 두 원자의 전하가 다르면 전기 쌍극자가 진동해 적외선을 흡수한다.

구역의 경계 $k=\pi/a$에서는 한 종류의 원자만 움직인다. 무거운 원자만 움직이면 $\sqrt{2C/M}$, 가벼운 원자만 움직이면 $\sqrt{2C/m}$이고 그 사이의 진동수는 결정 속을 지나갈 수 없다. 전자의 [[band-formation|에너지 띠틈]]과 같은 원리다.
## 포논
양자역학에서는 진동수 $\omega$인 진동의 에너지가 $\hbar\omega$씩 커진다. 이 한 덩이를 포논이라고 한다. 운동량처럼 행동하는 $\hbar k$를 지니고, 전자와 부딪쳐 전기 저항을 만들고, 초전도에서는 전자를 짝지어 준다.
## 비열
온도가 낮으면 $\hbar\omega>k_BT$인 진동은 깨어나지 못한다. 음향 포논만 남는 낮은 온도에서 3차원 결정의 비열은 $T^3$에 비례한다(디바이). 높은 온도에서는 모든 진동이 $k_BT$씩 나누어 가져 뒬롱–프티 법칙이 된다.`,
  lim: '한 줄로 늘어선 원자이고 이웃끼리만 힘이 작용하며 용수철은 훅의 법칙을 정확히 따른다. 실제 결정에는 방향이 세 가지이고 원자마다 가지가 셋씩 있다. 열팽창과 열저항은 여기서 무시한 비선형 힘에서 나온다. 움직인 거리는 크게 과장했다.', next: ['band-formation', 'coupled-oscillators', 'crystal-diffraction'],
  terms: [['포논', 'phonon', '결정의 진동을 양자화한 한 덩이.'], ['분산 관계', 'dispersion relation', '파수와 진동수의 관계.'], ['브릴루앙 구역', 'Brillouin zone', '서로 다른 진동을 빠짐없이 담는 파수의 범위.'], ['음향 가지', 'acoustic branch', '긴 파장에서 이웃 원자가 함께 움직이는 진동.'], ['광학 가지', 'optical branch', '이웃 원자가 반대로 움직이는 진동.']],
  how: '파란 원자의 질량이 m, 주황 원자의 질량이 M이다. 아래 줄은 같은 움직임을 위아래로 바꾸어 그린 것이다. 경계를 지난 점선 부분은 이미 나온 진동의 되풀이다.' },

{ id: 'fermi-surface', t: '페르미 면과 전도', en: 'Fermi surface', lv: 3, ib: [],
  s: '격자에 전자를 채워 가며 페르미 면의 모양이 바뀌는 것을 보고, 전기장을 걸면 전류가 흐르는 까닭과 충돌이 없으면 오히려 제자리에서 진동하는 까닭을 확인한다.',
  sim: { ar: [1.36, 0.58], re: ['m'], p: { m: ['상황', { s: '평형', f: '전기장과 충돌', b: '충돌이 없을 때' }, 's'], n: ['원자마다 전자의 수', '', 0.04, 1.96, 0.02, 0.86], t: ['대각선 이동 t′/t', '', -0.4, 0.4, 0.02, -0.2], F: ['전기장 × 충돌 사이의 시간', '', 0.05, 1.2, 0.05, 0.4, { if: (p) => p.m === 'f' }], T: ['온도 k_BT/t', '', 0, 0.5, 0.02, 0] }, pre: [['적게 채움', { m: 's', n: 0.3, t: 0 }], ['반만 채움', { m: 's', n: 1, t: 0 }], ['정공의 바다', { m: 's', n: 1.5, t: -0.2 }], ['전류', { m: 'f', n: 0.86, t: -0.2, F: 0.4 }], ['블로흐 진동', { m: 'b', n: 0.3, t: 0 }]], init: () => ({ d: 0, H: [] }),
    c(s, p) { const k = [p.n, p.t, p.T].join(); if (s.k !== k) { s.k = k; s.mu = fermi(p.n, p.t, p.T); if (s.kt !== p.t) { s.kt = p.t; s.D = dosOf(p.t); } } return s; }, step(s, p, dt) { this.c(s, p); if (p.m === 'f') s.d += (p.F - s.d) * min(1, dt * 2.2); else if (p.m === 'b') { s.d += dt * 1.1; s.H.push([s.d, current(s.mu, p.t, p.T, s.d)]); if (s.d > 4 * PI) { s.d -= 4 * PI; s.H = []; } } else s.d += (0 - s.d) * min(1, dt * 4); },
    draw(g, s, p) {
      this.c(s, p); const [A, B] = g.nar ? g.rows(g.R, [0.58, 0.42], 14) : g.cols(g.R, [0.48, 0.52], 28), q = min(A.w - 30, A.h - 34), r = { x: A.x + (A.w - q) / 2 + 10, y: A.y + (A.h - q) / 2 - 6, w: q, h: q }, F = new Float64Array(NK * NK), E = new Float64Array(NK * NK), d = mod(s.d, TAU); for (let j = 0; j < NK; j++) for (let i = 0; i < NK; i++) { const x = (TAU * i) / (NK - 1) - PI, y = (TAU * j) / (NK - 1) - PI, e = band(x - d, y, p.t); E[j * NK + i] = e; F[j * NK + i] = p.T < 0.02 ? clamp((s.mu - e) / 0.16 + 0.5, 0, 1) : 1 / (exp((e - s.mu) / p.T) + 1); } g.field(F, NK, NK, r, { map: 'seq', lo: 0, hi: 1.7 }); const K = (a) => [r.x + (a[0] / (NK - 1)) * q, r.y + q - (a[1] / (NK - 1)) * q]; const E0 = E.map((_, m) => band((TAU * (m % NK)) / (NK - 1) - PI, (TAU * floor(m / NK)) / (NK - 1) - PI, p.t)); for (let l = -5; l <= 5; l++) contour(E0, NK, NK, l, (a, b) => g.ln(...K(a), ...K(b), 'sub/35', 0.8)); contour(E, NK, NK, s.mu, (a, b) => g.ln(...K(a), ...K(b), 's2', 2.8)); g.re(r.x, r.y, q, q, null, 'line', 1.3); for (const [n, x, y] of [['Γ', 0.5, 0.5], ['X', 1, 0.5], ['M', 1, 1]]) { g.ci(r.x + q * x, r.y + q * (1 - y), 2.6, 'ink'); g.tx(n, r.x + q * x + (x === 1 ? 6 : 8), r.y + q * (1 - y) - 9, 'ink', 12.5, 'left', 'middle', 700); } g.tx('k_x', r.x + q, r.y + q + 13, 'sub', 12, 'right'); g.tx('k_y', r.x - 6, r.y + 6, 'sub', 12, 'right'); if (p.m !== 's') { g.ar(r.x + q * 0.36, r.y + q + 13, r.x + q * 0.52, r.y + q + 13, 's4', 3); g.tx('전자가 밀리는 방향', r.x + q * 0.34, r.y + q + 13, 'ink', 11.5, 'right'); }
      const [C, D] = p.m === 'b' ? g.rows(B, [0.5, 0.5], 14) : [B, null], S = s.D, hi = S.lo + S.w * S.H.length, tp = min(0.75, max(...S.H) * 1.08), V = g.plot(C, { x: [S.lo, hi], y: [0, tp], xl: '에너지 (t)', yl: '상태 밀도' }), f = (e) => { const i = clamp(floor((e - S.lo) / S.w), 0, S.H.length - 1); return S.H[i]; }; V.cl(() => S.H.forEach((h, i) => { const e = S.lo + (i + 0.5) * S.w, o = p.T < 0.02 ? (e < s.mu ? 1 : 0) : 1 / (exp((e - s.mu) / p.T) + 1); g.re(V.X(e - S.w / 2), V.Y(h * o), V.sx * S.w + 0.6, V.Y(0) - V.Y(h * o), 's1/55'); })); V.cv(range(S.H.length, (i) => [S.lo + (i + 0.5) * S.w, S.H[i]]), 'ink', 1.8); V.vl(s.mu, 's2', '페르미 에너지'); if (D) { const m = max(0.2, ...s.H.map((h) => abs(h[1]))) * 1.15, W = g.plot(D, { x: [0, 4 * PI], y: [-m, m], xl: '전기장 × 시간', yl: '전류', xt: [[0], [TAU, '한 주기'], [2 * TAU, '두 주기']], ny: 3 }); W.cv(s.H, 's3', 2.4); }
    },
    read(s, p) { this.c(s, p); const v = 4 * p.t, hole = s.mu > v, j = current(s.mu, p.t, p.T, mod(s.d, TAU)); return [['페르미 에너지', fx(s.mu, 2) + ' t'], ['페르미 면이 감싸는 중심', abs(s.mu - v) < 0.05 ? '바뀌는 순간' : hole ? 'M (정공형)' : 'Γ (전자형)'], ['반 호브 특이점', fx(v, 2) + ' t'], ['전류', p.m === 's' ? '0' : fx(j, 3)]]; } },
  q: [['띠가 전자로 가득 차 있으면 전기장을 걸었을 때 전류가 흐르는가?', '흐르지 않는다. 모든 전자가 함께 밀려도 빈자리가 없어 분포가 그대로이고, 오른쪽과 왼쪽으로 가는 전자의 수가 정확히 같다. 그래서 가득 찬 띠와 빈 띠만 있으면 절연체다.'], ['전자가 불순물과 전혀 부딪치지 않는 완벽한 결정에 일정한 전기장을 걸면 전류가 계속 커지는가?', '아니다. 전자의 파수가 구역의 경계에 이르면 반대편으로 이어져 속도의 부호가 바뀐다. 평균 전류가 0이 되고 전자는 제자리에서 진동한다. 일정한 전류가 흐르려면 오히려 충돌이 필요하다.']],
  x: R`## 직관
물이 반쯤 찬 접시는 기울이면 물이 쏠리지만, 뚜껑까지 가득 찬 병은 기울여도 아무 일이 없다. 전자가 운동량 공간을 어디까지 채웠는지가 금속과 절연체를 가른다.
## 띠와 채움
정사각 격자에서 이웃과 대각선 이웃으로 건너뛰는 전자의 에너지는
$$\begin{aligned}E(\boldsymbol k)=&-2t(\cos k_xa+\cos k_ya)\\&-4t'\cos k_xa\cos k_ya\end{aligned}$$
이다. 배타 원리에 따라 낮은 에너지부터 두 개씩 채우면 $E(\boldsymbol k)=E_F$인 경계가 생긴다. 이것이 페르미 면이다. 금속의 성질은 이 경계 근처의 전자가 거의 다 정한다.
## 모양의 변화
전자가 적으면 $\Gamma$를 둘러싼 원이다. 채워 갈수록 모서리가 부풀어 $X$점에 닿고, 그 뒤로는 $M$을 둘러싼 빈자리의 섬으로 바뀐다. 이때는 양전하를 띤 정공이 움직이는 것으로 보는 편이 간단하고 홀 효과의 부호도 반대가 된다.

$X$점은 에너지의 안장점이어서 $\nabla_kE=0$이다. 상태 밀도
$$g(E)=\frac2{(2\pi)^2}\int\frac{dl}{|\nabla_kE|}$$
가 로그로 발산한다(반 호브 특이점). 페르미 에너지가 이곳에 오면 자성이나 초전도 같은 변화가 일어나기 쉽다.
## 전기장 아래의 운동
$$\hbar\frac{d\boldsymbol k}{dt}=-e\boldsymbol E,\qquad\boldsymbol v=\frac1\hbar\nabla_kE$$
전체 분포가 같은 속도로 밀린다. 충돌이 평균 $\tau$마다 되돌리면 $eE\tau/\hbar$만큼 밀린 채로 멈추고 전류
$$\boldsymbol j=-\frac{2e}{(2\pi)^2}\int\boldsymbol v f\,d^2k$$
가 일정해진다. 오른쪽 끝에 새로 채워진 전자와 왼쪽 끝에서 빠진 전자만 기여한다.
## 블로흐 진동
충돌이 없으면 $\boldsymbol k$가 구역을 가로질러 되돌아온다. 주기는 $h/eEa$다. 보통의 금속에서는 한 주기 전에 수없이 충돌해 볼 수 없지만, 주기가 긴 반도체 초격자와 차가운 원자에서는 관측되었다.`,
  lim: '전자끼리의 반발은 무시했다. 실제로 반만 찬 정사각 격자에서는 반발 때문에 절연체가 되기도 한다. 전자는 다른 띠로 넘어가지 않고, 충돌은 평균 시간 하나로 어림했다. 화면의 이동 방향은 전자의 파수가 변하는 방향이다.', next: ['quantum-gas', 'quantum-hall', 'graphene'],
  terms: [['페르미 면', 'Fermi surface', '절대 0도에서 채워진 상태와 빈 상태의 경계.'], ['정공', 'hole', '거의 찬 띠에 남은 빈자리. 양전하를 띤 입자처럼 움직인다.'], ['반 호브 특이점', 'van Hove singularity', '띠의 기울기가 0인 점에서 상태 밀도가 튀는 것.'], ['블로흐 진동', 'Bloch oscillation', '일정한 전기장 아래에서 결정 속 전자가 왕복하는 운동.'], ['완화 시간', 'relaxation time', '충돌로 운동량을 잃기까지의 평균 시간.']],
  how: '왼쪽은 첫 브릴루앙 구역이고 진한 곳이 전자가 찬 상태, 주황색 선이 페르미 면이다. 가는 선은 에너지의 등고선이다. ħ, e, 격자 간격을 1로 두었다.' },
];

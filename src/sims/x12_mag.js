import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, rk4, range, fx, sig, mod, exp, log, log10, floor, ceil, round, sign, atan2, asin, acos, fft, RNG, bisect } from '../core/util.js';
const R = String.raw, CL = 299792458, MP = 938.272, ME_ = 0.511;
// 사이클로트론: 반 바퀴마다 틈에서 가속. K(MeV), 반지름(m)
export function cyclo({ B, V, m, q, Rm, f, rel }) { const E0 = m, w0 = (q * B * CL * CL) / (E0 * 1e6), P = []; let K = 0.02, t = 0, s = 1, x = 0, ph = 0; for (let n = 0; n < 900; n++) { const g = rel ? 1 + K / E0 : 1, pc = rel ? sqrt(K * K + 2 * K * E0) : sqrt(2 * K * E0), r = (pc * 1e6) / (q * B * CL), T = (PI * g) / w0; P.push({ K, r, x, s, t, T, ph }); if (r > Rm || K <= 0) break; t += T; x += s * 2 * r * -1; ph = w0 * f * t - PI * (n + 1); const nr = K + q * V * 1e-3 * cos(ph); const g2 = max(1e-4, nr); K = g2; s = -s; } return P; }
// 가속 전하의 전기력선: 정지계에서 고르게 나온 방향을 광행차로 옮겨 빛의 속력으로 퍼뜨린다
export const MOTION = { o: (b) => ({ w: 1.6, r: (t) => [(b / 1.6) * sin(1.6 * t), 0], v: (t) => [b * cos(1.6 * t), 0] }), s: (b) => { const t0 = 1.2, d = 0.22, f = (t) => (t < t0 ? 1 : t > t0 + d ? 0 : 1 - (t - t0) / d), F = (t) => (t < t0 ? t : t > t0 + d ? t0 + d / 2 : t - (t - t0) ** 2 / (2 * d)); return { r: (t) => [b * (F(t) - t0), 0], v: (t) => [b * f(t), 0] }; }, c: (b) => ({ w: 1.25, r: (t) => [(b / 1.25) * cos(1.25 * t), (b / 1.25) * sin(1.25 * t)], v: (t) => [-b * sin(1.25 * t), b * cos(1.25 * t)] }), u: (b) => ({ r: (t) => [b * (t - 3.5), 0], v: () => [b, 0] }) };
export function fieldLines(k, b, t, n = 24, T = 7, h = 0.02) { const M = MOTION[k](b), g = 1 / sqrt(1 - b * b), L = range(n, () => []), N = ceil(T / h); for (let i = 0; i <= N; i++) { const u = t - (i * T) / N, [x, y] = M.r(u), [vx, vy] = M.v(u), v = hypot(vx, vy), p = v > 1e-9 ? atan2(vy, vx) : 0, th = k === 'c' ? M.w * g * u : 0; for (let j = 0; j < n; j++) { const a = ((j + 0.5) * TAU) / n - (k === 'c' ? th : 0), c = (cos(a) + v) / (1 + v * cos(a)), s = (sin(a) * sqrt(1 - v * v)) / (1 + v * cos(a)), nx = c * cos(p) - s * sin(p), ny = c * sin(p) + s * cos(p), q = t - u; L[j].push([x + nx * q, y + ny * q]); } } return L; }
// 자기 거울: Bz = 1 + (Rm−1) z², Br = −(Rm−1) z r (보리스 방법)
export const mirB = (x, y, z, k) => [-k * z * x, -k * z * y, 1 + k * z * z];
export function boris(r, v, k, h) { const x = [r[0] + (v[0] * h) / 2, r[1] + (v[1] * h) / 2, r[2] + (v[2] * h) / 2], B = mirB(...x, k), t = B.map((b) => (b * h) / 2), q = 2 / (1 + t[0] ** 2 + t[1] ** 2 + t[2] ** 2), cr = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], a = cr(v, t), w = v.map((u, i) => u + a[i]), c = cr(w, t.map((u) => u * q)), V = v.map((u, i) => u + c[i]); return [[x[0] + (V[0] * h) / 2, x[1] + (V[1] * h) / 2, x[2] + (V[2] * h) / 2], V]; }
// 1차원 정전 입자-격자 (ω_p = 1)
export class PIC {
  constructor(v0, vt, kk, m = 1, N = 24000, G = 128, seed = 4) { const L = (this.L = TAU / kk), r = new RNG(seed); Object.assign(this, { N, G, dx: L / G, x: new Float64Array(N), v: new Float64Array(N), E: new Float64Array(G), rho: new Float64Array(G), re: new Float64Array(G), im: new Float64Array(G), t: 0 }); for (let i = 0; i < N; i++) { const s = i % 2 ? 1 : -1, u = ((i >> 1) + 0.5) / (N / 2); this.x[i] = mod(u * L + ((0.0015 * L) / m) * cos(TAU * m * u) * s, L); this.v[i] = s * v0 + vt * r.n(); } this.solve(); }
  solve() { const { N, G, dx, x, rho, re, im, E, L } = this; rho.fill(0); for (let i = 0; i < N; i++) { const u = x[i] / dx, a = floor(u), f = u - a, j = a % G; rho[j] -= 1 - f; rho[(j + 1) % G] -= f; } const c = G / N; for (let j = 0; j < G; j++) { re[j] = rho[j] * c + 1; im[j] = 0; } fft(re, im); re[0] = im[0] = 0; for (let j = 1; j < G; j++) { const m = j < G / 2 ? j : j - G, k = (TAU / L) * m, s = j === G / 2 ? 0 : 1 / k, a = re[j]; re[j] = im[j] * s; im[j] = -a * s; } fft(re, im, true); for (let j = 0; j < G; j++) E[j] = re[j]; }
  step(h) { const { N, G, dx, x, v, E, L } = this; for (let i = 0; i < N; i++) { const u = x[i] / dx, a = floor(u), f = u - a, j = a % G; v[i] -= h * (E[j] * (1 - f) + E[(j + 1) % G] * f); let q = x[i] + h * v[i]; if (q >= L) q -= L; else if (q < 0) q += L; x[i] = q >= L ? 0 : q; } this.solve(); this.t += h; }
  W() { let s = 0; for (const e of this.E) s += e * e; return (s / this.G) / 2; }
}
// 차가운 두 흐름의 성장률: 1 = ½[1/(ω−kv)² + 1/(ω+kv)²]
export const growTS = (kv) => { const a = kv * kv, W = a + 0.5 - 0.5 * sqrt(1 + 8 * a); return W < 0 ? sqrt(-W) : 0; };
export default [
{ id: 'motor', t: '전동기의 원리', en: 'electric motor', lv: 1, ib: ['D.3'],
  s: '자석 사이의 코일이 받는 힘으로 돌림힘이 생기는 과정을 보고, 정류자가 없으면 왜 계속 돌지 못하는지 확인한다.',
  sim: { ar: [1.12, 0.52], p: { I: ['전류', 'A', -3, 3, 0.1, 1.5], B: ['자석의 세기', 'T', 0.1, 1, 0.05, 0.5], c: ['정류자 사용', true] }, pre: [['정류자 있음', { I: 1.5, c: true }], ['정류자 없음', { I: 1.5, c: false }], ['전류의 방향 바꾸기', { I: -1.5, c: true }]], init: () => ({ th: 0.5, w: 0, ph: 0 }), step(s, p, dt) { const n = 4, h = dt / n; for (let i = 0; i < n; i++) { const c = cos(s.th), i0 = p.I * (p.c ? Math.sign(c) || 1 : 1), t = i0 * p.B * c; s.w += (t * 7 - 0.9 * s.w) * h; s.th += s.w * h; } s.ph += dt * abs(p.I); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4], 16) : g.cols(g.R, [0.54, 0.46], 28), X = A.x + A.w / 2, Y = A.y + A.h / 2, rr = min(A.w * 0.24, A.h * 0.36), mw = A.w * 0.13, mh = rr * 2.1, c = cos(s.th), n = sin(s.th), i0 = p.I * (p.c ? Math.sign(c) || 1 : 1); g.re(A.x + 4, Y - mh / 2, mw, mh, 's8/70', 'ink', 1.6, 4); g.tx('N', A.x + 4 + mw / 2, Y, 'ink', 20, 'center', 'middle', 700); g.re(A.x + A.w - 4 - mw, Y - mh / 2, mw, mh, 's1/70', 'ink', 1.6, 4); g.tx('S', A.x + A.w - 4 - mw / 2, Y, 'ink', 20, 'center', 'middle', 700); for (let i = -2; i <= 2; i++) g.ar(A.x + mw + 10, Y + i * mh * 0.2, A.x + A.w - mw - 10, Y + i * mh * 0.2, 'sub/45', 1 + p.B * 1.2);
      const a = [X + rr * c, Y - rr * n], b = [X - rr * c, Y + rr * n]; g.ln(...a, ...b, 's4', 5); const F = i0 * p.B * 46; const end = (q, d, col) => { g.ci(...q, 13, 'stage', col, 3); if (d > 0) g.ci(...q, 4, col); else if (d < 0) { g.ln(q[0] - 6, q[1] - 6, q[0] + 6, q[1] + 6, col, 2.6); g.ln(q[0] - 6, q[1] + 6, q[0] + 6, q[1] - 6, col, 2.6); } }; g.ar(a[0], a[1], a[0], a[1] - F, 's2', 5); g.ar(b[0], b[1], b[0], b[1] + F, 's2', 5); end(a, i0, 's4'); end(b, -i0, 's4'); g.ci(X, Y, 15, 'grid', 'sub', 1.4); if (p.c) { g.arc(X, Y, 15, -s.th - PI / 2 + 0.2, -s.th + PI / 2 - 0.2, 's4', 5); g.arc(X, Y, 15, -s.th + PI / 2 + 0.2, -s.th + 1.5 * PI - 0.2, 'sub', 5); g.re(X - 6, Y - 30, 12, 11, 'ink'); g.re(X - 6, Y + 19, 12, 11, 'ink'); g.tx('정류자', X + 24, Y + 28, 'sub', 11.5); } const yk = A.y + A.h - 6, sm = (x, d) => { g.ci(x, yk, 7, null, 'sub', 1.5); if (d > 0) g.ci(x, yk, 2.2, 'sub'); else { g.ln(x - 3.4, yk - 3.4, x + 3.4, yk + 3.4, 'sub', 1.5); g.ln(x - 3.4, yk + 3.4, x + 3.4, yk - 3.4, 'sub', 1.5); } }; sm(A.x + 12, 1); g.tx('화면에서 나오는 전류', A.x + 24, yk, 'sub', 11.5); sm(A.x + A.w - 122, -1); g.tx('들어가는 전류', A.x + A.w - 110, yk, 'sub', 11.5); g.tx('회전축에서 바라본 모습', A.x + 4, A.y + 6, 'sub', 11.5);
      const V = g.plot(B, { x: [0, 360], y: [-3.3 * p.B - 0.1, 3.3 * p.B + 0.1], xl: '코일이 회전한 각도 (°)', yl: '돌림힘(비례하는 값)', xt: [[0], [90], [180], [270], [360]] }), T = (d) => { const k = cos(d * DEG); return p.I * p.B * (p.c ? abs(k) : k); }; V.area(T, 's2/25'); V.fn(T, 's2', 2.6); const d = mod(s.th / DEG, 360); V.dot(d, T(d), 's4', 6);
    },
    read(s, p) { const c = cos(s.th), i0 = p.I * (p.c ? Math.sign(c) || 1 : 1), t = i0 * p.B * c; return [['지금의 돌림힘', abs(t) < 0.02 ? '거의 0' : t > 0 ? '반시계 방향' : '시계 방향'], ['회전', fx(abs(s.w) / TAU * 60, 0) + ' 회/분'], ['회전 방향', abs(s.w) < 0.1 ? '멈춤' : s.w > 0 ? '반시계 방향' : '시계 방향'], ['코일 속 전류', p.c ? '반 바퀴마다 뒤집힘' : '항상 같은 방향']]; } },
  q: [['정류자가 없으면 코일은 어떻게 움직이는가?', '반 바퀴쯤 돌다가 되돌아와 흔들리다 멈춘다. 코일이 자기장에 수직으로 선 위치를 지나면 돌림힘의 방향이 반대로 바뀌기 때문이다.'], ['전류의 방향과 자석의 극을 동시에 바꾸면 회전 방향은 바뀌는가?', '바뀌지 않는다. 힘의 방향은 전류와 자기장의 방향으로 함께 정해지므로 둘을 모두 뒤집으면 원래대로가 된다.']],
  x: R`## 직관
전류가 흐르는 도선은 자석처럼 주위에 자기장을 만든다. 그래서 자석 사이에 놓으면 밀리는 힘을 받는다. 코일의 양쪽은 전류의 방향이 서로 반대라서 한쪽은 위로, 다른 쪽은 아래로 밀린다. 두 힘이 코일을 돌린다.
## 힘의 방향
오른손을 펴서 네 손가락을 자기장(N극에서 S극)의 방향, 엄지를 전류의 방향으로 하면 손바닥이 향하는 쪽이 힘의 방향이다. 전류나 자기장의 방향 가운데 하나만 바꾸면 힘의 방향도 반대가 된다.
## 힘의 크기
- 전류가 셀수록 크다.
- 자기장이 셀수록 크다.
- 도선이 자기장에 수직일 때 가장 크고, 나란하면 0이다.

## 돌림힘의 변화
힘은 항상 위아래 방향이다. 코일이 자기장과 나란할 때 돌림힘이 가장 크고, 수직으로 서면 0이 된다. 그 위치를 지나면 같은 전류로는 거꾸로 돌리는 힘이 된다.
## 정류자
정류자는 코일과 함께 도는 갈라진 고리다. 고정된 브러시와 닿는 쪽이 반 바퀴마다 바뀌어 코일 속 전류의 방향을 뒤집는다. 그래서 돌림힘이 항상 같은 방향을 유지한다. 돌림힘이 0이 되는 순간에는 회전하던 관성으로 지나간다.
## 쓰임새
선풍기, 세탁기, 전기 자동차가 모두 전동기로 움직인다. 거꾸로 코일을 손으로 돌리면 전기가 생기는데, 이것이 발전기다.`,
  lim: '코일이 하나인 가장 단순한 전동기다. 실제 전동기는 여러 코일을 방향을 달리해 감아 돌림힘을 고르게 한다. 빨리 돌수록 코일에 반대 방향의 전압이 유도되어 전류가 줄어드는 효과는 넣지 않았다.', next: ['lorentz-force', 'induction'],
  terms: [['전동기', 'electric motor', '전류가 자기장에서 받는 힘으로 회전하는 장치.'], ['정류자', 'commutator', '반 바퀴마다 코일의 전류 방향을 바꾸어 주는 갈라진 고리.'], ['자기력', 'magnetic force', '자기장 속에서 전류나 움직이는 전하가 받는 힘.']],
  how: '돌림힘이 전류, 자기장, 각도의 코사인에 비례한다고 두고 마찰을 넣어 회전 운동을 계산한다. 회전 속력은 실제 전동기보다 훨씬 느리게 조절했다.' },

{ id: 'transformer', t: '변압기와 송전', en: 'transformers and power transmission', lv: 2, ib: [],
  s: '코일의 감은 수로 전압을 바꾸는 원리를 확인하고, 발전소의 전기를 왜 매우 높은 전압으로 보내는지 손실을 계산해 비교한다.',
  sim: { ar: [1.14, 0.54], p: { n: ['승압비 N₂/N₁', '', 1, 40, 1, 10], P: ['보내는 전력', 'kW', 10, 500, 10, 200], r: ['송전선의 저항', 'Ω', 0.5, 10, 0.5, 4] }, pre: [['승압하지 않음', { n: 1, P: 200, r: 4 }], ['10배 승압', { n: 10, P: 200, r: 4 }], ['40배 승압', { n: 40, P: 200, r: 4 }]], c: (p) => { const V = 1000 * p.n, I = (p.P * 1000) / V, L = I * I * p.r; return { V, I, L, f: L / (p.P * 1000), dv: I * p.r }; }, init: () => ({ ph: 0 }), step(s, p, dt) { s.ph += dt * 4; },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.5, 0.5], 18), c = this.c(p), y = A.y + A.h * 0.5, w = A.w, bad = c.f >= 1, tr = (x, a, b, la, lb) => { const W = min(54, w * 0.11), H = min(A.h * 0.62, 92), y0 = y - H / 2; g.re(x - W / 2, y0, W, H, null, 'sub', 9); const co = (cx, n, col) => { const m = min(9, max(2, n)); for (let i = 0; i < m; i++) { const yy = y0 + 12 + ((H - 24) * (i + 0.5)) / m; g.el(cx, yy, 11, min(5, (H - 24) / m / 2.2), 0, null, col, 2.4); } }; co(x - W / 2, a, 's2'); co(x + W / 2, b, 's1'); const f = abs(sin(s.ph)); g.al(0.25 + 0.6 * f, () => g.re(x - W / 2, y0, W, H, null, 's3', 3)); g.tx(la, x - W / 2, y0 + H + 14, 'ink', 11, 'center'); g.tx(lb, x + W / 2, y0 + H + 14, 'ink', 11, 'center'); return W; };
      const x1 = A.x + w * 0.26, x2 = A.x + w * 0.76, hot = clamp(c.f * 4, 0, 1); g.re(A.x, y - 24, w * 0.11, 48, 'grid', 'ink', 1.8, 4); g.tx('발전소', A.x + w * 0.055, y - 34, 'ink', 12, 'center', 'middle', 600); g.tx('1 kV', A.x + w * 0.055, y, 'ink', 12.5, 'center', 'middle', 600); for (const d of [-12, 12]) { g.ln(A.x + w * 0.11, y + d, x1 - 32, y + d, 'ink', 2); g.ln(x1 + 32, y + d, x2 - 32, y + d, 'sub', 3); g.al(hot, () => g.ln(x1 + 32, y + d, x2 - 32, y + d, 's8', 7)); g.ln(x2 + 32, y + d, A.x + w * 0.9, y + d, 'ink', 2); } tr(x1, 3, min(9, 2 + p.n / 5), 'N₁', 'N₂'); tr(x2, min(9, 2 + p.n / 5), 3, '', ''); g.tx(`${fx(c.V / 1000, 0)} kV, ${sig(c.I, 3)} A`, (x1 + x2) / 2, y - 32, 'ink', 13, 'center', 'middle', 700); g.tx(bad ? '보낼 수 없음' : `열로 잃음 ${sig(c.L / 1000, 2)} kW`, (x1 + x2) / 2, y + 32, bad || c.f > 0.1 ? 's8' : 'ink', 12.5, 'center', 'middle', 600); const hx = A.x + w * 0.95; g.pl([[hx - 18, y + 18], [hx - 18, y - 8], [hx, y - 24], [hx + 18, y - 8], [hx + 18, y + 18]], 'ink', 1.8, { close: true, fill: bad ? 'grid' : `s4/${round(20 + 60 * clamp(1 - c.f, 0, 1))}` }); g.tx('가정', hx, y + 32, 'ink', 12, 'center', 'middle', 600);
      const V = g.plot(B, { x: [0, 1.62], y: [-3.6, 0.3], xl: '송전 전압 (kV, 로그 눈금)', yl: '잃는 전력의 비율(로그 눈금)', xt: [[0, '1'], [0.301, '2'], [0.699, '5'], [1, '10'], [1.301, '20'], [1.602, '40']], yt: [[0, '100%'], [-1, '10%'], [-2, '1%'], [-3, '0.1%']] }); V.cl(() => g.re(V.b.x, V.Y(0.3), V.b.w, V.Y(0) - V.Y(0.3), 's8/22')); V.fn((u) => log10((p.P * 1000 * p.r) / (1e3 * 10 ** u) ** 2), 's8', 2.8); V.dot(log10(p.n), clamp(log10(c.f), -3.6, 0.3), 's8', 6.5, bad ? null : `${sig(c.f * 100, 2)}%`);
    },
    read(s, p) { const c = this.c(p); return [['송전 전압', fx(c.V / 1000, 0) + ' kV'], ['송전 전류', sig(c.I, 3) + ' A'], ['송전선에서 잃는 전력', c.f >= 1 ? '보낼 전력보다 큼' : sig(c.L / 1000, 3) + ' kW', c.f > 0.1 ? 'warn' : null], ['도착한 비율', c.f >= 1 ? '보낼 수 없음' : fx((1 - c.f) * 100, 2) + '%']]; } },
  q: [['송전 전압을 10배로 올리면 송전선에서 잃는 전력은 몇 분의 1이 되는가?', '100분의 1이다. 같은 전력을 보내는 데 필요한 전류가 10분의 1이 되고, 저항에서 생기는 열은 전류의 제곱에 비례하기 때문이다.'], ['변압기의 1차 코일에 건전지를 연결하면 2차 코일에 일정한 전압이 생기는가?', '생기지 않는다. 자기 선속이 변할 때만 전압이 유도되므로 연결하거나 끊는 순간에만 잠깐 생긴다. 송전에 교류를 쓰는 중요한 이유다.']],
  x: R`## 직관
같은 양의 물을 옮길 때 굵은 물줄기로 천천히 보내는 것보다, 높은 곳에서 가느다란 물줄기로 보내면 관과의 마찰이 줄어든다. 전기도 전압을 높이고 전류를 줄여 보내면 도선에서 잃는 에너지가 작다.
## 변압기
1차 코일의 교류가 철심에 변하는 자기 선속을 만들고, 같은 선속이 2차 코일을 지난다. 감은 수 하나마다 생기는 전압이 같으므로
$$V_1=N_1\frac{\Delta\Phi}{\Delta t},\quad V_2=N_2\frac{\Delta\Phi}{\Delta t}\quad\Rightarrow\quad\frac{V_1}{V_2}=\frac{N_1}{N_2}$$
이다. 에너지 손실이 없는 이상적인 변압기에서는 전력이 같다.
$$V_1I_1=V_2I_2$$
전압을 높이면 전류는 그만큼 줄어든다. 변압기가 에너지를 늘려 주지는 않는다.
## 송전 손실
보낼 전력 $P$와 송전 전압 $V$가 정해지면 전류는 $I=P/V$이고, 저항 $r$인 송전선에서 열로 잃는 전력은
$$P_{\text{손실}}=I^2r=\left(\frac PV\right)^2r$$
이다. 비율로는 $\dfrac{Pr}{V^2}$이므로 전압의 제곱에 반비례한다.
## 흔한 실수
손실을 $V^2/r$로 계산해 전압이 높을수록 손실이 크다고 생각하기 쉽다. 이 식의 $V$는 송전 전압이 아니라 송전선 양 끝의 전압 차이 $Ir$이다.
## 실제 규모
한국의 송전망은 765 kV, 345 kV, 154 kV를 쓴다. 전체 송배전 손실은 3%대다.`,
  lim: '송전선의 저항만 고려하고 유도 계수와 전기 용량, 변압기 자체의 손실을 무시했다. 직류로 바꾸어 보내는 초고압 직류 송전은 아주 먼 거리나 바다 밑에서 손실이 더 작다. 전류는 도선에 들어가는 쪽의 전력으로 계산했다.', next: ['induction', 'rlc'],
  terms: [['변압기', 'transformer', '두 코일의 감은 수의 비로 교류 전압을 바꾸는 장치.'], ['송전', 'power transmission', '발전소에서 만든 전력을 먼 곳으로 보내는 것.'], ['상호 유도', 'mutual induction', '한 코일의 전류 변화가 다른 코일에 전압을 유도하는 현상.']],
  how: '발전소의 전압은 1 kV로 고정하고 승압비로 송전 전압을 바꾼다. 송전선의 붉은 정도는 손실의 비율을 나타낸다.' },

{ id: 'cyclotron', t: '사이클로트론', en: 'cyclotron', lv: 2, ib: ['D.3'],
  s: '자기장으로 원을 그리게 하고 틈을 지날 때마다 가속하는 장치에서, 반지름이 커져도 주기가 같은 이유와 그 한계를 확인한다.',
  sim: { ar: [1.22, 0.54], re: true, p: { q: ['입자', { p: '양성자', a: '알파 입자' }, 'p'], B: ['자기장', 'T', 0.5, 2, 0.05, 1.5], V: ['틈의 전압', 'MV', 0.2, 3, 0.1, 1.5], f: ['교류의 진동수(맞는 값 = 1)', '', 0.95, 1.05, 0.002, 1, { d: 3 }], r: ['상대론 효과 포함', false] }, pre: [['박자가 맞음', { f: 1, r: false }], ['3% 어긋난 진동수', { f: 1.03, r: false }], ['상대론 효과', { B: 2, V: 0.6, f: 1, r: true }]],
    init(p) { const m = p.q === 'p' ? MP : 3727.38, q = p.q === 'p' ? 1 : 2; return { P: cyclo({ B: p.B, V: p.V * 1000, m, q, Rm: 0.5, f: p.f, rel: p.r }), i: 0, a: 0, m, q, w: 0 }; }, step(s, p, dt, api) { let D = dt * (3 + min(16, s.i * 0.5)); while (D > 0) { const left = PI - s.a; if (D < left) { s.a += D; D = 0; } else { D -= left; s.a = 0; s.i++; if (s.i >= s.P.length - 1) { s.i = s.P.length - 1; s.out = true; api.stop(); return; } } } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4], 14) : g.cols(g.R, [0.54, 0.46], 28), V = g.view(A, [-0.62, 0.62], [-0.6, 0.6]), X = V.X(0), Y = V.Y(0), S = V.sx, gp = 0.014 * S; g.c.save(); g.pl([...range(61, (i) => [X - gp + 0.55 * S * cos(PI / 2 + (PI * i) / 60), Y - 0.55 * S * sin(PI / 2 + (PI * i) / 60)])], 'sub', 2, { close: true, fill: 'grid' }); g.pl([...range(61, (i) => [X + gp + 0.55 * S * cos(-PI / 2 + (PI * i) / 60), Y - 0.55 * S * sin(-PI / 2 + (PI * i) / 60)])], 'sub', 2, { close: true, fill: 'grid' }); g.c.restore();
      const Q = s.P[s.i], arc = (q, a1) => { const c = q.yc; return range(ceil(a1 / 0.08) + 1, (i) => { const a = min(a1, i * 0.08), t = (q.s > 0 ? PI / 2 : -PI / 2) - a; return [X + (q.s > 0 ? 1 : 1) * q.r * S * cos(t) + (q.s > 0 ? gp : -gp), Y - (c + q.r * sin(t)) * S]; }); }; let yc = 0, y = 0; const L = []; for (let i = 0; i <= s.i; i++) { const q = s.P[i]; if (i === 0) y = q.r; q.yc = q.s > 0 ? y - q.r : y + q.r; const a1 = i === s.i ? s.a : PI; const pts = arc(q, a1); if (i > s.i - 46) L.push(...pts); y = q.s > 0 ? q.yc - q.r : q.yc + q.r; } if (L.length > 1) { g.pl(L, 's2', 1.9); g.ci(...L[L.length - 1], 6, 's2', 'stage', 2); } const e = cos(Q.ph); g.tx('위에서 본 모습(자기장은 화면에 수직)', A.x, A.y + 6, 'sub', 11.5); g.tx('틈', X, Y + 0.55 * S + 13, 'sub', 11.5, 'center');
      const U = g.plot(B, { x: [0, max(6, s.P.length - 1)], y: [0, max(...s.P.map((q) => q.K)) * 1.15], xl: '틈을 지난 횟수', yl: '운동 에너지 (MeV)' }); U.cv(s.P.map((q, i) => [i, q.K]), 'sub/60', 1.4, [4, 4]); U.cv(s.P.slice(0, s.i + 1).map((q, i) => [i, q.K]), 's2', 2.8); const Km = this.max(p, s); if (Km < max(...s.P.map((q) => q.K)) * 1.14) U.hl(Km, 's3', '반지름 0.5 m의 한계', [5, 4], 'left'); U.dot(s.i, Q.K, 's2', 6);
    }, max: (p, s) => { const pc = (s.q * p.B * CL * 0.5) / 1e6; return p.r ? sqrt(pc * pc + s.m * s.m) - s.m : (pc * pc) / (2 * s.m); },
    read(s, p) { const Q = s.P[s.i], w = (s.q * p.B * CL * CL) / (s.m * 1e6); return [['운동 에너지', fx(Q.K, 2) + ' MeV'], ['회전 반지름', fx(Q.r * 100, 1) + ' cm'], ['회전 진동수 qB/2πm', fx(w / TAU / 1e6 / (p.r ? 1 + Q.K / s.m : 1), 2) + ' MHz'], ['틈에서의 위상 어긋남', fx(abs(Q.ph) / DEG, 0) + '°', abs(Q.ph) > PI / 2 ? 'warn' : null]]; } },
  q: [['입자가 빨라져 반지름이 2배가 되면 한 바퀴 도는 시간도 2배가 되는가?', '같다. 반지름이 속력에 비례해 커지므로 길이와 속력이 함께 2배가 된다. 그래서 일정한 진동수의 교류로 계속 가속할 수 있다.'], ['자기장이 입자를 가속하는가?', '빠르게 만들지는 않는다. 자기력은 항상 속도에 수직이라 일을 하지 않고 방향만 바꾼다. 에너지는 틈의 전기장에서 얻는다.']],
  x: R`## 직관
그네를 밀 때마다 조금씩 세게 흔들리게 하듯, 입자가 같은 틈을 지날 때마다 전기장으로 한 번씩 민다. 자기장이 입자를 매번 틈으로 되돌려 주므로 긴 가속 장치가 필요 없다.
## 반지름과 주기
자기력이 구심력이 되므로
$$qvB=\frac{mv^2}r\quad\Rightarrow\quad r=\frac{mv}{qB}$$
이고, 한 바퀴 도는 시간은
$$T=\frac{2\pi r}v=\frac{2\pi m}{qB}$$
이다. 속력이 사라진다. 교류의 진동수를 $f=\dfrac{qB}{2\pi m}$로 맞추면 입자는 틈을 지날 때마다 가속된다.
## 최대 에너지
자석의 반지름 $R$까지 커지면 꺼낸다.
$$E_k=\frac{(qBR)^2}{2m}$$
틈의 전압은 최종 에너지와 관계없다. 전압이 낮으면 더 여러 번 돌 뿐이다.
## 상대론적 한계
빨라지면 운동량이 $\gamma mv$이므로 주기가 $T=2\pi\gamma m/qB$로 길어진다. 입자가 점점 늦게 도착해, 어긋남이 90도를 넘으면 오히려 감속된다. 양성자에서는 20 MeV 근처부터 문제가 된다. 가속하는 동안 진동수를 낮추거나(싱크로사이클로트론), 바깥으로 갈수록 자기장을 세게 하거나, 반지름을 고정하고 자기장을 키우는(싱크로트론) 방법으로 넘어선다.
## 쓰임새
1932년 로런스가 지름 약 28 cm인 장치로 양성자를 1 MeV 넘게 가속했다. 지금은 병원에서 PET 검사에 쓰는 방사성 물질을 만드는 데 널리 쓰인다.`,
  lim: '틈을 지나는 시간이 매우 짧고 자기장이 고르다고 보았다. 실제 장치에서는 입자를 가운데 면으로 되돌리는 집속이 필요해 자기장을 바깥으로 갈수록 조금 약하게 한다. 화면의 궤적을 구별할 수 있도록 틈의 전압을 실제(수십 kV)보다 훨씬 높게 했다.', next: ['lorentz-force', 'relativistic-dynamics', 'magnetic-mirror'],
  terms: [['사이클로트론', 'cyclotron', '일정한 자기장과 일정한 진동수의 전기장으로 입자를 나선형으로 가속하는 장치.'], ['사이클로트론 진동수', 'cyclotron frequency', '자기장 속 입자의 회전 진동수 qB/2πm. 느린 입자에서는 속력과 무관하다.'], ['싱크로트론', 'synchrotron', '반지름을 고정하고 자기장과 진동수를 함께 키우며 가속하는 장치.']],
  how: '반 바퀴마다 회전 시간과 교류의 위상을 계산해 틈에서 얻는 에너지를 더한다. 자석의 반지름은 0.5 m다. 화면에는 최근 반 바퀴 46개의 궤적만 남긴다.' },
];

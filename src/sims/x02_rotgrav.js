import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, rk4, range, lin, fx, sig, mod, atan2, asin, acos, exp, log, floor, ceil, round, bisect, RNG } from '../core/util.js';
const R = String.raw, MU = 398600.4, C0 = () => '#000', self = (id) => L0.find((c) => c.id === id).sim;
// 커 시공간 적도면 (M = 1)
export const kerrE = (r, a, L) => { const D = r * r - 2 * r + a * a, A = (r * r + a * a) ** 2 - a * a * D; return (2 * a * r * L) / A + sqrt((r * r * max(0, D)) / A) * sqrt(1 + (L * L * r * r) / A); };
export const isco = (a, s = 1) => { const z1 = 1 + Math.cbrt(1 - a * a) * (Math.cbrt(1 + a) + Math.cbrt(1 - a)), z2 = sqrt(3 * a * a + z1 * z1); return 3 + z2 - s * sqrt((3 - z1) * (3 + z1 + 2 * z2)); };
// 자체 중력으로 뭉친 알갱이 덩어리: 크기가 다른 공을 무작위로 뿌려 뭉치게 한 뒤 행성 주위에 놓는다
let PACK;
export class Rubble {
  constructor(d, q, n = 150, rs = 0.17) {
    Object.assign(this, { n, rs, d, x: new Float64Array(3 * n), v: new Float64Array(3 * n), f: new Float64Array(3 * n), on: new Uint8Array(n).fill(1), GM: 0 }); const { x, v } = this;
    if (!PACK) { const rnd = new RNG(7), r = Float64Array.from({ length: n }, () => 0.7 + 0.6 * rnd.u()), v3 = r.reduce((a, b) => a + b ** 3, 0), w = r.map((b) => (b ** 3 * n) / v3), R0 = Math.cbrt(v3 / 0.35); for (let i = 0; i < n; i++) { let p; do p = [0, 1, 2].map(() => 2 * rnd.u() - 1); while (hypot(...p) > 1); for (let k = 0; k < 3; k++) x[3 * i + k] = p[k] * R0; }
      Object.assign(this, { r, w, m: 60 / n, kn: 60, cn: 9 }); this.force(); for (let s = 0; s < 700; s++) { this.step(0.03, true); for (let i = 0; i < 3 * n; i++) v[i] *= 0.985; } let g2 = 0; for (let k = 0; k < 3; k++) { let c = 0; for (let i = 0; i < n; i++) c += (w[i] * x[3 * i + k]) / n; for (let i = 0; i < n; i++) { x[3 * i + k] -= c; g2 += (w[i] * x[3 * i + k] ** 2) / n; } } const S = 1 / sqrt((5 / 3) * g2); PACK = { x: x.map((z) => z * S), r: r.map((z) => z * S), w }; }
    this.w = PACK.w; this.r = PACK.r.map((z) => z * rs); const om = d ** -1.5; for (let i = 0; i < n; i++) { const X = PACK.x[3 * i] * rs + d, Y = PACK.x[3 * i + 1] * rs; x[3 * i] = X; x[3 * i + 1] = Y; x[3 * i + 2] = PACK.x[3 * i + 2] * rs; v[3 * i] = -om * Y; v[3 * i + 1] = om * X; v[3 * i + 2] = 0; }
    Object.assign(this, { m: (q * rs ** 3) / n, kn: 900, cn: 20, GM: 1 }); this.force();
  }
  force() {
    const { n, x, v, f, m, w, r: R, on, kn, cn, GM } = this; f.fill(0);
    for (let i = 0; i < n; i++) { if (!on[i]) continue; const I = 3 * i, xi = x[I], yi = x[I + 1], zi = x[I + 2]; if (GM) { const r2 = xi * xi + yi * yi + zi * zi, g = 1 / (r2 * sqrt(r2)); f[I] -= g * xi; f[I + 1] -= g * yi; f[I + 2] -= g * zi; }
      for (let j = i + 1; j < n; j++) { if (!on[j]) continue; const J = 3 * j, dx = x[J] - xi, dy = x[J + 1] - yi, dz = x[J + 2] - zi, q = dx * dx + dy * dy + dz * dz, D = R[i] + R[j]; let a, b; if (q < D * D) { const r = sqrt(q) || 1e-9, vn = ((v[J] - v[I]) * dx + (v[J + 1] - v[I + 1]) * dy + (v[J + 2] - v[I + 2]) * dz) / r, c = (min(0, cn * vn - kn * (D - r)) / r) * ((2 * w[i] * w[j]) / (w[i] + w[j])), k = m / (D * D * r); a = k * w[j] + c / w[i]; b = k * w[i] + c / w[j]; } else { const k = m / (q * sqrt(q)); a = k * w[j]; b = k * w[i]; } f[I] += a * dx; f[I + 1] += a * dy; f[I + 2] += a * dz; f[J] -= b * dx; f[J + 1] -= b * dy; f[J + 2] -= b * dz; } }
  }
  step(h, free) { const { n, x, v, f, on } = this; for (let i = 0; i < 3 * n; i++) { v[i] += (h / 2) * f[i]; x[i] += h * v[i]; } this.force(); for (let i = 0; i < 3 * n; i++) v[i] += (h / 2) * f[i]; if (!free) for (let i = 0; i < n; i++) if (on[i] && hypot(x[3 * i], x[3 * i + 1], x[3 * i + 2]) < 1) on[i] = 0; }
  big() { const { n, x, r, on, w } = this, p = range(n), F = (i) => { while (p[i] !== i) i = p[i] = p[p[i]]; return i; }; for (let i = 0; i < n; i++) if (on[i]) for (let j = i + 1; j < n; j++) if (on[j] && hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]) < 1.15 * (r[i] + r[j])) p[F(i)] = F(j); const c = {}; let b = 0, id = -1; for (let i = 0; i < n; i++) if (on[i]) { const k = F(i); c[k] = (c[k] || 0) + w[i] / n; if (c[k] > b) { b = c[k]; id = k; } } this.lab = range(n, (i) => on[i] && F(i) === id); return b; }
}
// 슈바르츠실트 자유 낙하 (M = 1, 지평선 r = 2): [고유시간, r, V좌표(진행)]
export function infall(r0) { const T = (PI / 2) * sqrt(r0 ** 3 / 2), n = 1200, P = [], E2 = 1 - 2 / r0, E = sqrt(max(0, E2)); let v = r0 + 2 * log(r0 / 2 - 1), pt = 0; for (let i = 0; i <= n; i++) { const e = (PI * i) / n, r = max(1e-6, (r0 / 2) * (1 + cos(e))), t = sqrt(r0 ** 3 / 8) * (e + sin(e)); if (i) { const rm = max(1e-6, (r0 / 2) * (1 + cos((PI * (i - 0.5)) / n))), f = 1 - 2 / rm, z = sqrt(max(0, E2 - f)); v += (t - pt) / (E + z); } P.push([t, r, v]); pt = t; } return { P, T, E }; }
export const krus = (r, v) => { const V = exp(v / 4), U = ((1 - r / 2) * exp(r / 2)) / V; return [(V - U) / 2, (V + U) / 2]; };
const L0 = [
{ id: 'angular-momentum', t: '각운동량 보존', en: 'conservation of angular momentum', lv: 2, ib: ['A.4'], tr: 'rot',
  s: '회전의자에 앉은 사람이 추를 끌어당길 때 회전이 빨라지는 정도를 측정하고, 늘어난 운동 에너지가 어디서 왔는지 찾는다.',
  sim: { ar: [1.02, 0.5], re: ['m', 'w'], p: { r: ['추에서 회전축까지의 거리', 'm', 0.15, 1, 0.01, 0.9], m: ['추 하나의 질량', 'kg', 0.5, 5, 0.5, 2], w: ['처음 각속도', 'rad/s', 0.5, 4, 0.1, 1.5] }, hint: '추를 끌어 안쪽이나 바깥쪽으로 옮긴다.', acts: { '팔 당기기': (s) => { s.go = 0.18; }, '팔 벌리기': (s) => { s.go = 0.95; } },
    I: (p, r) => 0.9 + 2 * p.m * r * r, init(p) { return { r: p.r, th: 0.4, L: this.I(p, p.r) * p.w, r0: p.r, w0: p.w, go: null }; }, on(s, p, k) { if (k === 'r') s.go = p.r; },
    step(s, p, dt, api) { if (s.go != null) { const d = s.go - s.r, v = 0.9 * dt; if (abs(d) <= v) { s.r = s.go; s.go = null; api.set('r', round(s.r * 100) / 100); s.go = null; } else s.r += Math.sign(d) * v; } s.th += (s.L / this.I(p, s.r)) * dt; },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.56, 0.44], 14) : g.cols(g.R, [0.46, 0.54], 26), V = g.view(A, [-1.25, 1.25], [-1.2, 1.2]), X = V.X(0), Y = V.Y(0), S = V.sx, c = cos(s.th), n = sin(s.th), w = s.L / this.I(p, s.r); g.ci(X, Y, 1.02 * S, null, 'line', 1.2); g.ci(X, Y, 0.34 * S, 'grid', 'sub', 1.6); const P = (a, b) => [X + (a * c - b * n) * S, Y - (a * n + b * c) * S];
      g.pl([P(-s.r, 0), P(s.r, 0)], 'sub', 9); g.el(X, Y, 0.27 * S, 0.14 * S, -s.th, 'sub', 'ink', 1.5); g.ci(X, Y, 0.1 * S, 's4', 'ink', 1.5); g.pl([P(0.03, 0.09), P(0, 0.145), P(-0.03, 0.09)], 'ink', 2); s.h = [P(s.r, 0), P(-s.r, 0)]; for (const q of s.h) { g.ci(...q, 8 + 2.4 * p.m, 's1', 'stage', 2); g.tx(`${p.m}`, q[0], q[1], 'stage', 11, 'center', 'middle', 700); } const u = min(2.4, w * 0.22); g.arc(X, Y, 1.1 * S, -s.th - u, -s.th, 's2', 4); const e = -s.th - u, ex = X + 1.1 * S * cos(e), ey = Y + 1.1 * S * sin(e); g.ar(ex + 8 * sin(-e), ey + 8 * cos(e) * 1, ex - 6 * sin(-e), ey - 6 * cos(e), 's2', 4); g.view_ = [X, Y, S];
      const [C, D] = g.nar ? g.cols(B, [1, 1], 14) : g.rows(B, [1, 1], 18), wf = (r) => s.L / this.I(p, r), U = g.plot(C, { x: [0, 1], y: [0, wf(0.15) * 1.12], xl: '추의 거리 (m)', yl: '각속도 (rad/s)' }); U.fn(wf, 's2', 2.2, null, 0.15, 1); U.dot(s.r, w, 's2', 5.5); U.dot(s.r0, s.w0, 'sub', 3.5); const K = (r) => (s.L * s.L) / (2 * this.I(p, r)), Q = g.plot(D, { x: [0, 1], y: [0, K(0.15) * 1.12], xl: '추의 거리 (m)', yl: '운동 에너지 (J)' }); Q.fn(K, 's1', 2.2, null, 0.15, 1); Q.dot(s.r, K(s.r), 's1', 5.5); Q.hl(K(s.r0), 'sub', null, [3, 4]);
    },
    drag(s, p, x, y, ph, g, api) { if (ph === 0 && !s.h?.some((q) => hypot(q[0] - x, q[1] - y) < 30)) return false; const [X, Y, S] = g.view_; s.r = clamp(hypot(x - X, y - Y) / S, 0.15, 1); api.set('r', round(s.r * 100) / 100); s.go = null; },
    read(s, p) { const I = this.I(p, s.r), w = s.L / I, K = (s.L * w) / 2, K0 = (s.L * s.w0) / 2; return [['관성모멘트 I', fx(I, 2) + ' kg·m²'], ['각속도 ω', fx(w, 2) + ' rad/s'], ['각운동량 Iω', fx(I * w, 2) + ' kg·m²/s'], ['팔이 한 일', fx(K - K0, 2) + ' J']]; } },
  q: [['추를 끌어당기면 각운동량, 각속도, 운동 에너지 가운데 무엇이 커지는가?', '각속도와 운동 에너지가 커지고 각운동량은 그대로다. 외부 돌림힘이 없기 때문이다.'], ['운동 에너지가 늘어난 만큼의 에너지는 어디서 왔는가?', '추를 안쪽으로 당기는 힘이 한 일에서 왔다. 회전하는 추를 안으로 옮기려면 구심력보다 큰 힘으로 당기며 이동시켜야 한다.']],
  x: R`## 직관
피겨 선수가 팔을 모으면 저절로 빨리 돈다. 밖에서 회전시키는 힘이 없어도, 질량이 축 가까이 모이면 같은 각운동량으로 더 빨리 회전해야 하기 때문이다.
## 원리
직선 운동에서 $F=\dfrac{dp}{dt}$이듯, 회전에서는
$$\tau=\frac{dL}{dt},\qquad L=I\omega$$
이다. 외부 돌림힘이 0이면 $L$이 일정하므로
$$I_1\omega_1=I_2\omega_2$$
이다. 여기서는 사람과 의자의 관성모멘트를 $I_0$, 추를 질점으로 보아 $I=I_0+2mr^2$으로 계산한다.
## 운동 에너지
$$E_k=\tfrac12I\omega^2=\frac{L^2}{2I}$$
$L$이 일정할 때 $I$가 작아지면 $E_k$는 커진다. 에너지가 저절로 생긴 것이 아니라 팔이 추를 안으로 당기며 일을 했다.
## 각운동량 충격량
돌림힘이 짧은 시간 작용하면 $\Delta L=\tau\Delta t$이다. 돌림힘–시간 그래프 아래의 넓이가 각운동량의 변화다.
## 나타나는 곳
- 행성은 태양에 가까울수록 빠르다(케플러 제2법칙).
- 큰 별의 중심부가 지름 약 20 km의 중성자별로 수축하면 1초에 수십 번 이상 자전할 수 있다.`,
  lim: '의자 축의 마찰을 무시했고 추를 크기가 없는 질점으로 보았다. 팔의 질량이 옮겨지는 효과도 사람의 관성모멘트에 넣지 않았다. 회전축의 방향이 변할 수 있는 물체에서는 각운동량을 벡터로 다루어야 한다.', next: ['gyroscope', 'inertia-tensor'],
  terms: [['각운동량', 'angular momentum', '회전 운동의 양. 고정축 회전에서는 관성모멘트와 각속도의 곱이다.'], ['각운동량 보존', 'conservation of angular momentum', '외부 돌림힘의 합이 0이면 각운동량이 변하지 않는다는 법칙.'], ['각운동량 충격량', 'angular impulse', '돌림힘과 작용한 시간의 곱. 각운동량의 변화와 같다.']],
  how: '사람과 의자의 관성모멘트는 0.9 kg·m²로 두었다. 추를 움직이는 동안에도 매 순간 각운동량이 일정하도록 각속도를 계산한다.' },

{ id: 'inertia-tensor', t: '관성 텐서와 주축', en: 'inertia tensor and principal axes', lv: 3, ib: [], tr: 'rot',
  s: '질점을 옮기며 회전축의 방향에 따라 관성모멘트가 어떻게 달라지는지, 각운동량이 언제 회전축과 나란해지는지 찾는다.',
  sim: { still: true, ar: [1.12, 0.52], re: ['k'], p: { k: ['질점의 배치', { a: '비대칭', b: '직사각형', c: '정사각형' }, 'a'], f: ['회전축의 방향', '°', 0, 180, 1, 75], M: ['큰 질점의 질량', 'kg', 1, 6, 0.5, 3] }, hint: '질점을 끌어 옮긴다. 큰 질점은 1번이다.', acts: { '회전축을 주축에 맞추기': (s, p, api) => { const I = self('inertia-tensor').ten(s, p); let a = I.ph / DEG; api.set('f', round(mod(a, 180))); } },
    init: (p) => ({ P: { a: [[1.0, 0.7], [-0.9, -0.15], [0.1, -0.95], [-0.35, 0.85]], b: [[1.1, 0.5], [-1.1, 0.5], [-1.1, -0.5], [1.1, -0.5]], c: [[0.8, 0.8], [-0.8, 0.8], [-0.8, -0.8], [0.8, -0.8]] }[p.k].map((q) => [...q]) }),
    ten(s, p) { const m = [p.M, 1, 1, 1], T = p.M + 3, cx = s.P.reduce((a, q, i) => a + m[i] * q[0], 0) / T, cy = s.P.reduce((a, q, i) => a + m[i] * q[1], 0) / T; let xx = 0, yy = 0, xy = 0; s.P.forEach(([x, y], i) => { x -= cx; y -= cy; xx += m[i] * y * y; yy += m[i] * x * x; xy -= m[i] * x * y; }); const d = hypot((xx - yy) / 2, xy), a = (xx + yy) / 2, ph = 0.5 * atan2(2 * xy, xx - yy); return { m, cx, cy, xx, yy, xy, hi: a + d, lo: a - d, ph: ph + PI / 2, pm: ph, I: (f) => xx * cos(f) ** 2 + yy * sin(f) ** 2 + 2 * xy * sin(f) * cos(f) }; },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4], 16) : g.cols(g.R, [0.5, 0.5], 28), V = g.view(A, [-1.7, 1.7], [-1.55, 1.55]), I = this.ten(s, p), f = p.f * DEG, O = [V.X(I.cx), V.Y(I.cy)], S = V.sx, ax = (a, L, c, w, d) => g.ln(O[0] - L * S * cos(a), O[1] + L * S * sin(a), O[0] + L * S * cos(a), O[1] - L * S * sin(a), c, w, d); s.V = V;
      g.clip(A, () => { const k = 0.95 * sqrt(max(I.lo, 0.02)); g.pl(range(121, (i) => { const t = (i * TAU) / 120, r = k / sqrt(max(I.I(t), 0.02)); return [O[0] + r * S * cos(t), O[1] - r * S * sin(t)]; }), 's1', 1.6, { fill: 's1/16', close: true }); ax(I.ph, 1.5, 's3', 1.6, [6, 5]); ax(I.pm, 1.5, 's3', 1.6, [6, 5]); ax(f, 2.4, 'sub', 1.6); for (const [x, y] of s.P) { const u = (x - I.cx) * cos(f) + (y - I.cy) * sin(f); g.ln(V.X(x), V.Y(y), V.X(I.cx + u * cos(f)), V.Y(I.cy + u * sin(f)), 'sub/70', 1.2, [2, 3]); } const w = 1.0 * S; g.ar(...O, O[0] + w * cos(f), O[1] - w * sin(f), 's2', 4, 'ω'); const lx = I.xx * cos(f) + I.xy * sin(f), ly = I.xy * cos(f) + I.yy * sin(f), q = (1.25 * S) / max(I.hi, 0.1); g.ar(...O, O[0] + lx * q, O[1] - ly * q, 's7', 4, 'L'); });
      s.P.forEach(([x, y], i) => { g.ci(V.X(x), V.Y(y), 8 + 2.2 * I.m[i], i ? 'sub' : 's4', 'stage', 2); g.tx(i + 1, V.X(x), V.Y(y), i ? 'stage' : '#000', 11.5, 'center', 'middle', 700); }); g.ci(...O, 3.5, 'ink'); g.leg([['주축', 's3', true], ['관성 타원', 's1']], A.x, A.y + 8);
      const U = g.plot(B, { x: [0, 180], y: [0, max(2, I.hi * 1.2)], xl: '회전축의 방향 (°)', yl: '관성모멘트 I (kg·m²)', xt: [[0], [45], [90], [135], [180]] }); U.fn((x) => I.I(x * DEG), 's1', 2.4); for (const a of [I.ph, I.pm]) U.vl(mod(a / DEG, 180), 's3', null, [5, 4]); U.dot(p.f, I.I(f), 's2', 6);
    },
    drag(s, p, x, y, ph) { const V = s.V; if (ph === 0) { s.g = s.P.findIndex((q) => hypot(V.X(q[0]) - x, V.Y(q[1]) - y) < 26); if (s.g < 0) return false; } if (s.g >= 0) s.P[s.g] = [clamp(V.ix(x), -1.5, 1.5), clamp(V.iy(y), -1.4, 1.4)]; },
    read(s, p) { const I = this.ten(s, p), f = p.f * DEG, lx = I.xx * cos(f) + I.xy * sin(f), ly = I.xy * cos(f) + I.yy * sin(f), a = acos(clamp((lx * cos(f) + ly * sin(f)) / (hypot(lx, ly) || 1), -1, 1)); return [['이 축의 관성모멘트', fx(I.I(f), 2) + ' kg·m²'], ['주 관성모멘트', `${fx(I.lo, 2)}, ${fx(I.hi, 2)}`], ['ω와 L 사이의 각', fx(a / DEG, 1) + '°'], ['판에 수직인 축', fx(I.xx + I.yy, 2) + ' kg·m²']]; } },
  q: [['회전축을 돌리며 관성모멘트가 최대, 최소가 되는 방향을 찾으면 그때 ω와 L의 방향은 어떤 관계인가?', '나란하다. 이 방향이 주축이다. 다른 방향에서는 L이 회전축과 어긋나므로, 축을 고정해 회전시키면 축받이가 계속 흔들리는 힘을 받는다.'], ['정사각형으로 배치하고 네 질량을 모두 같게(1 kg) 하면 관성 타원은 어떤 모양인가?', '원이 된다. 네 점의 대칭성 때문에 면 안의 모든 축에서 관성모멘트가 같다.']],
  x: R`## 직관
책을 회전시켜 보면 어느 축으로 도느냐에 따라 돌리기 쉬운 정도가 다르다. 축마다 숫자를 따로 외울 필요는 없다. 대칭행렬 하나가 모든 축의 관성모멘트를 담고 있다.
## 정의
강체의 각운동량은 $\mathbf L=\sum m\,\mathbf r\times(\boldsymbol\omega\times\mathbf r)$이다. 이를 풀면 $\mathbf L=\mathsf I\,\boldsymbol\omega$이고 성분은
$$I_{ij}=\sum_k m_k\left(r_k^2\delta_{ij}-x_{k,i}x_{k,j}\right)$$
이다. 한 평면에 놓인 질점에서는
$$\mathsf I=\begin{pmatrix}\sum my^2&-\sum mxy\\-\sum mxy&\sum mx^2\end{pmatrix}$$
이고, 판에 수직인 축의 값은 $I_{zz}=I_{xx}+I_{yy}$이다(수직축 정리).
## 임의의 축
단위 벡터 $\hat{\mathbf n}$ 방향의 축에 대한 관성모멘트는 $I(\hat{\mathbf n})=\hat{\mathbf n}^{\mathsf T}\mathsf I\,\hat{\mathbf n}$이다. 회전 운동 에너지는 $\tfrac12\boldsymbol\omega^{\mathsf T}\mathsf I\boldsymbol\omega$이다.
## 주축
대칭행렬은 서로 수직인 고유벡터를 갖는다. 그 방향이 주축, 고윳값이 주 관성모멘트다.
$$\mathsf I\,\hat{\mathbf e}_a=I_a\hat{\mathbf e}_a$$
주축으로 회전할 때만 $\mathbf L\parallel\boldsymbol\omega$이다. 면 안의 주축은 $\tan2\varphi=\dfrac{2I_{xy}}{I_{xx}-I_{yy}}$로 정해진다.
## 관성 타원
$\hat{\mathbf n}/\sqrt{I(\hat{\mathbf n})}$의 끝점은 타원을 이룬다. 긴 축이 관성모멘트가 가장 작은 방향이다.
## 쓰임새
자동차 바퀴의 동적 평형은 바퀴의 주축을 회전축에 맞추는 작업이다. 무게중심이 축 위에 있어도 주축이 기울면 바퀴가 떨린다.`,
  lim: '한 평면에 놓인 질점만 다루었다. 입체에서는 3×3 행렬이 되고 주축도 세 개다. 회전축은 항상 질량중심을 지난다고 두었으며, 다른 점을 지나는 축은 평행축 정리로 옮긴다.', next: ['intermediate-axis', 'gyroscope'],
  terms: [['관성 텐서', 'inertia tensor', '각속도를 각운동량으로 옮기는 대칭행렬.'], ['주축', 'principal axis', '각속도와 각운동량이 나란해지는 회전축의 방향.'], ['수직축 정리', 'perpendicular axis theorem', '얇은 판에서 수직인 축의 관성모멘트가 면 안의 두 축의 합과 같다는 정리.'], ['평행축 정리', 'parallel axis theorem', '질량중심에서 거리 d만큼 떨어진 평행한 축의 관성모멘트가 $Md^2$만큼 크다는 정리.']],
  how: '질량중심을 기준으로 관성 텐서를 계산한다. 각속도의 크기는 1로 고정하고, 각운동량 화살표는 가장 큰 주 관성모멘트를 기준으로 길이를 맞추었다.' },

{ id: 'hohmann', t: '궤도 옮기기와 호만 전이', en: 'orbital manoeuvres', lv: 2, ib: ['D.1'], tr: 'grav',
  s: '낮은 원 궤도에서 높은 원 궤도로 옮길 때 언제, 얼마나 가속해야 하는지 계산하고, 직접 분사하며 궤도가 어떻게 변하는지 시험한다.',
  sim: { ar: [1.16, 0.54], re: ['a', 'b'], p: { a: ['처음 궤도의 반지름', '×10³ km', 6.7, 20, 0.1, 10], b: ['목표 궤도의 반지름', '×10³ km', 8, 45, 0.1, 26] }, pre: [['저궤도에서 정지궤도로', { a: 6.7, b: 42.2 }], ['조금만 높이기', { a: 10, b: 13 }], ['낮은 궤도로 내려오기', { a: 20, b: 9 }]], acts: { '앞으로 분사': (s, p) => self('hohmann').fire(s, p, 0.1), '뒤로 분사': (s, p) => self('hohmann').fire(s, p, -0.1) }, hint: '분사 단추를 누르면 자동 전이를 멈추고, 한 번에 0.1 km/s씩 직접 조종한다.',
    plan(p) { const a = p.a * 1e3, b = p.b * 1e3, m = (a + b) / 2, v = (r, A) => sqrt(MU * (2 / r - 1 / A)); return { d1: v(a, m) - sqrt(MU / a), d2: sqrt(MU / b) - v(b, m), T: PI * sqrt(m ** 3 / MU), v1: sqrt(MU / a), v2: sqrt(MU / b), va: v(a, m), vb: v(b, m) }; },
    init(p) { const c = this.plan(p), a = p.a * 1e3; return { c, y: [a, 0, 0, c.v1], t0: min(0.45 * TAU * sqrt(a ** 3 / MU), 0.6 * c.T), k: 0, T: 0, H: [], tr: [], man: false, dv: 0 }; }, fire(s, p, d) { s.man = true; const v = hypot(s.y[2], s.y[3]); s.y[2] *= 1 + d / v; s.y[3] *= 1 + d / v; s.dv += abs(d); s.fl = 0.25; },
    step(s, p, dt, api) { const acc = (y) => { const r3 = hypot(y[0], y[1]) ** 3; return [y[2], y[3], (-MU * y[0]) / r3, (-MU * y[1]) / r3]; }, c = s.c; let D = (dt * (s.man ? min(c.T, 1.2e4) : c.T)) / 5.5; while (D > 1e-6) { const r = hypot(s.y[0], s.y[1]); let h = min(D, 0.012 * sqrt(r ** 3 / MU)); const next = s.man ? Infinity : s.k === 0 ? s.t0 : s.k === 1 ? s.t0 + c.T : Infinity; if (s.T + h > next) h = max(0, next - s.T); s.y = rk4(s.y, (q) => acc(q), h); s.T += h; D -= h || 1; if (!s.man && s.k < 2 && s.T >= next - 1e-6) { const v = hypot(s.y[2], s.y[3]), d = s.k === 0 ? c.d1 : c.d2; s.y[2] *= 1 + d / v; s.y[3] *= 1 + d / v; s.dv += abs(d); s.k++; s.fl = 0.3; s.H.push([hypot(s.y[0], s.y[1]), v]); } if (hypot(s.y[0], s.y[1]) < 6371) { s.crash = true; api.stop(); break; } if (hypot(s.y[0], s.y[1]) > 4e5) { api.stop(); break; } } s.fl = max(0, (s.fl || 0) - dt); s.tr.push([s.y[0], s.y[1]]); s.H.push([hypot(s.y[0], s.y[1]), hypot(s.y[2], s.y[3])]); if (s.tr.length > 700) { s.tr.shift(); } if (s.H.length > 900) s.H.shift(); if (!s.man && s.k === 2 && s.T > s.t0 + c.T + 0.75 * TAU * sqrt((p.b * 1e3) ** 3 / MU)) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.62, 0.38], 14) : g.cols(g.R, [0.56, 0.44], 26), [x, y, u, w] = s.y, r = hypot(x, y), v = hypot(u, w), E = (v * v) / 2 - MU / r, sa = -MU / 2 / E, h = x * w - y * u, ex = (w * h) / MU - x / r, ey = (-u * h) / MU - y / r, e = hypot(ex, ey), M = max(p.a * 1e3, p.b * 1e3, s.man && e < 1 ? min(sa * (1 + e), 1.2e5) : 0) * 1.12, V = g.view(A, [-M, M], [-M, M]), O = [V.X(0), V.Y(0)]; g.ci(...O, p.a * 1e3 * V.sx, null, 'sub', 1.4, [4, 4]); g.ci(...O, p.b * 1e3 * V.sx, null, 's3', 1.6); if (e < 1) { const b = sa * sqrt(1 - e * e), f = atan2(ey, ex); g.pl(range(181, (i) => { const t = (i * TAU) / 180, X = sa * (cos(t) - e), Y = b * sin(t); return [V.X(X * cos(f) - Y * sin(f)), V.Y(X * sin(f) + Y * cos(f))]; }), 's1/55', 1.4, { dash: [3, 4] }); }
      g.ci(...O, 6371 * V.sx, 's1/50', 's1', 1.6); g.tx('지구', O[0], O[1], 'ink', 11.5, 'center'); g.clip(A, () => { g.pl(s.tr.map((q) => [V.X(q[0]), V.Y(q[1])]), 's2', 2.4); const X = V.X(x), Y = V.Y(y); g.ar(X, Y, X + (u / v) * (14 + 5 * v), Y - (w / v) * (14 + 5 * v), 's1', 3); if (s.fl > 0) g.ci(X, Y, 14 * (s.fl * 3 + 0.3), 's2/45'); g.ci(X, Y, 6, 's2', 'stage', 2); }); g.leg([['목표 궤도', 's3'], ['지나온 길', 's2']], A.x, A.y + 8);
      const rm = max(p.a, p.b, ...s.H.map((q) => q[0] / 1e3)) * 1.05, U = g.plot(B, { x: [5, min(rm, 200)], y: [0, max(s.c.v1, s.c.va, v) * 1.12], xl: '지구 중심까지의 거리 (×10³ km)', yl: '속력 (km/s)' }); U.fn((q) => sqrt(MU / (q * 1e3)), 'sub', 1.4, [4, 4]); U.cv(s.H.map((q) => [q[0] / 1e3, q[1]]), 's2', 2.2); U.dot(r / 1e3, v, 's2', 5.5); g.leg([['원 궤도의 속력', 'sub', true]], U.b.x + U.b.w, U.b.y + 7, 'right');
    },
    read(s, p) { const c = s.c, q = (d) => (d >= 0 ? '+' : '') + fx(d, 3) + ' km/s'; return [['첫 번째 분사', q(c.d1)], ['두 번째 분사', q(c.d2)], ['전이에 걸리는 시간', fx(c.T / 3600, 2) + ' h'], ['지금까지 쓴 Δv', fx(s.dv, 3) + ' km/s', s.crash ? 'warn' : null], ...(s.crash ? [['결과', '지표에 충돌', 'warn']] : [])]; } },
  q: [['높은 궤도로 옮기기 위해 두 번 모두 앞으로 가속했다. 도착한 궤도에서의 속력은 처음보다 빠른가?', '느리다. 멀어지는 동안 운동 에너지가 위치 에너지로 바뀌어 속력이 크게 줄기 때문이다. 원 궤도의 속력은 $\\sqrt{GM/r}$로 멀수록 느리다.'], ['같은 궤도에서 앞서 가는 위성을 따라잡으려고 앞으로 분사하면 어떻게 되는가?', '궤도가 커지고 주기가 길어져 오히려 뒤처진다. 따라잡으려면 뒤로 분사해 낮은 궤도로 내려가 주기를 줄여야 한다.']],
  x: R`## 직관
원 궤도에서 앞으로 가속하면 그 자리에서 높아지는 것이 아니라 반대편이 높아진다. 그래서 반대편에 도착했을 때 한 번 더 가속해야 그 높이의 원 궤도가 된다.
## 궤도의 에너지
질량 $m$인 위성의 총 에너지는 궤도의 긴반지름 $a$만으로 정해진다.
$$E=\frac12mv^2-\frac{GMm}{r}=-\frac{GMm}{2a}$$
속력에 대해 정리하면 다음과 같다.
$$v=\sqrt{GM\left(\frac2r-\frac1a\right)}$$
원 궤도($a=r$)에서는 $v=\sqrt{GM/r}$, 탈출($a\to\infty$)에서는 $v=\sqrt{2GM/r}$이 된다.
## 호만 전이
반지름 $r_1$과 $r_2$인 두 원에 모두 접하는 타원의 긴반지름은 $a=\tfrac12(r_1+r_2)$이다. 두 번의 속도 변화는
$$\Delta v_1=\sqrt{\frac{GM}{r_1}}\left(\sqrt{\frac{2r_2}{r_1+r_2}}-1\right)$$
$$\Delta v_2=\sqrt{\frac{GM}{r_2}}\left(1-\sqrt{\frac{2r_1}{r_1+r_2}}\right)$$
이다. 걸리는 시간은 타원 주기의 절반이다.
$$t=\pi\sqrt{\frac{a^3}{GM}}$$
## 총 에너지와 속력
$E=-GMm/2r$이므로 궤도가 높을수록 총 에너지는 크지만 운동 에너지는 작다. 대기 저항으로 에너지를 잃는 위성이 오히려 빨라지는 것도 같은 이유다.`,
  lim: '분사가 순간적으로 일어나고 모든 궤도가 한 평면 위에 있다고 보았다. 지구가 완전한 구가 아닌 효과와 대기, 달과 태양의 중력은 무시했다. 반지름의 비가 약 11.94보다 크면 세 번 분사하는 이중 타원 전이가 연료를 덜 쓸 수 있다.', next: ['three-body', 'rocket'],
  terms: [['호만 전이', 'Hohmann transfer', '두 원 궤도에 접하는 타원을 이용해 두 번의 분사로 궤도를 옮기는 방법.'], ['긴반지름', 'semi-major axis', '타원의 긴 지름의 절반. 궤도의 에너지와 주기를 결정한다.'], ['정지궤도', 'geostationary orbit', '공전 주기가 지구의 자전 주기와 같은 적도 위의 원 궤도. 반지름은 약 42 200 km다.']],
  how: '지구의 중력 상수 GM = 398 600 km³/s²를 써서 운동 방정식을 적분하고, 계산된 시각에 진행 방향으로 속도를 바꾼다. 점선 타원은 지금 분사를 멈추면 따라갈 궤도다.' },

{ id: 'tides', t: '조석력과 로슈 한계', en: 'tidal forces and the Roche limit', lv: 3, ib: [], tr: 'grav',
  s: '자체 중력으로만 뭉친 위성을 행성 가까이 돌게 해, 어느 거리에서 조석력이 이겨 위성이 부서지고 고리로 퍼지는지 확인한다.',
  sim: { ar: [1.18, 0.52], re: true, p: { d: ['궤도 반지름', 'R_{행성}', 1.4, 4, 0.05, 2], q: ['밀도의 비 ρ_{위성}/ρ_{행성}', '', 0.3, 3, 0.1, 1] }, pre: [['부서지는 거리', { d: 2, q: 1 }], ['안전한 거리', { d: 3, q: 1 }], ['밀도가 큰 위성', { d: 2, q: 3 }]],
    init: (p) => { const b = new Rubble(p.d, p.q); return { b, T: 0, f: 1, k: 0 }; }, step(s, p, dt) { const P = TAU * p.d ** 1.5, D = (dt * P) / 7, n = ceil(D / 0.012); for (let i = 0; i < n; i++) s.b.step(D / n); s.T += D; if (++s.k % 12 === 0) s.f = s.b.big(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4], 12) : g.cols(g.R, [0.56, 0.44], 26), b = s.b, M = max(3, p.d * 1.6), V = g.view(A, [-M, M], [-M, M]), O = [V.X(0), V.Y(0)], rl = 2.455 / Math.cbrt(p.q); if (!b.lab) b.big(); g.ci(...O, V.sx, 's4/45', 's4', 1.8); g.tx('행성', ...O, 'ink', 12.5, 'center'); g.pl(range(121, (i) => [V.X(rl * cos((i * TAU) / 120)), V.Y(rl * sin((i * TAU) / 120))]), 's8', 1.6, { dash: [6, 5] }); g.tx('로슈 한계(유체)', V.X(0), V.Y(rl) - 9, 'ink', 11.5, 'center', 'middle', 400, true); g.clip(A, () => { for (let i = 0; i < b.n; i++) if (b.on[i]) g.ci(V.X(b.x[3 * i]), V.Y(b.x[3 * i + 1]), max(1.5, b.r[i] * V.sx), b.lab[i] ? 's1' : 's2'); });
      const C = { x: B.x, y: B.y + 22, w: B.w, h: B.h - 22 }; g.tx('위성과 함께 도는 좌표계에서 확대', B.x, B.y + 8, 'sub', 12); let cx = 0, cy = 0, n = 0; for (let i = 0; i < b.n; i++) if (b.on[i] && b.lab[i]) { cx += b.x[3 * i]; cy += b.x[3 * i + 1]; n++; } cx /= n || 1; cy /= n || 1; const f = atan2(cy, cx), W = g.view(C, [-0.42, 0.42], [-0.36, 0.36]), o = [W.X(0), W.Y(0)]; g.clip(C, () => { for (let i = 0; i < b.n; i++) if (b.on[i]) { const x = b.x[3 * i] - cx, y = b.x[3 * i + 1] - cy; g.ci(W.X(x * cos(f) + y * sin(f)), W.Y(-x * sin(f) + y * cos(f)), b.r[i] * W.sx, b.lab[i] ? 's1/70' : 's2/70', 'stage', 1); } const k = 0.12 * min(1.5, (1.9 / p.d) ** 3 * 1.2); for (const [q, m] of [[0.26, 1], [-0.26, 1]]) g.ar(W.X(q), o[1], W.X(q + Math.sign(q) * k), o[1], 's8', 4); for (const q of [0.22, -0.22]) g.ar(o[0], W.Y(q + Math.sign(q) * k * 0.4), o[0], W.Y(q), 's3', 3); }); g.tx('행성 쪽 ←', C.x + 4, C.y + C.h - 9, 'sub', 12); g.tx('조석력', W.X(0.3), o[1] - 15, 'ink', 12, 'center', 'middle', 500, true);
    },
    read(s, p) { const rl = 2.455 / Math.cbrt(p.q); return [['로슈 한계(유체)', fx(rl, 2) + ' R'], ['현재 궤도', fx(p.d, 2) + ' R'], ['가장 큰 덩어리의 질량', fx(s.f * 100, 0) + '%', s.f < 0.7 ? 'warn' : null], ['공전 횟수', fx(s.T / (TAU * p.d ** 1.5), 1)]]; } },
  q: [['조석력은 거리가 2배가 되면 몇 분의 1이 되는가?', '8분의 1이다. 중력 자체는 거리의 제곱에 반비례하지만, 조석력은 위성의 앞면과 뒷면에서 중력이 다른 정도이므로 거리의 세제곱에 반비례한다.'], ['로슈 한계보다 안쪽에 있으면 모든 물체가 부서지는가?', '아니다. 자체 중력만으로 뭉친 물체의 한계다. 인공위성이나 작은 바위는 물질의 결합력으로 버틴다. 화면의 알갱이 덩어리도 서로 맞물려 있어 유체의 한계보다 조금 안쪽까지 버틴다.']],
  x: R`## 직관
달에 가까운 쪽 바다는 지구 중심보다 세게, 먼 쪽은 약하게 끌린다. 지구와 함께 떨어지는 관점에서 보면 양쪽이 모두 바깥으로 당겨진다. 그래서 만조는 하루에 두 번 온다.
## 조석력의 유도
질량 $M$에서 거리 $d$만큼 떨어진 물체의 중심으로부터 $\mathbf x$만큼 벗어난 점의 상대 가속도는, 중력을 1차까지 전개하여 얻는다.
$$\mathbf a_{\text{조석}}\approx\frac{GM}{d^3}\left(2x,\,-y,\,-z\right)$$
($x$는 $M$을 향하는 방향이다.) 연직으로는 늘이고 옆으로는 누른다. 세 계수의 합이 0인 것은 진공에서 $\nabla^2\Phi=0$이기 때문이다.
## 부서지는 조건
위성이 같은 면을 행성에 향한 채 공전하면 원심력이 더해져 $x$ 방향 계수는 $3GM/d^3$이 된다. 반지름 $r$, 질량 $m$인 단단한 구의 표면에서 자체 중력과 비교하면
$$\frac{Gm}{r^2}=\frac{3GMr}{d^3}¦\;\Rightarrow\;d=\left(\frac{3\rho_M}{\rho_m}\right)^{1/3}R\approx1.44\,R\left(\frac{\rho_M}{\rho_m}\right)^{1/3}$$
이다. 유체는 먼저 길쭉하게 늘어나 더 쉽게 부서지므로 한계가 더 멀다.
$$d\approx2.46\,R\left(\frac{\rho_M}{\rho_m}\right)^{1/3}$$
## 고리가 되는 이유
부서진 조각은 저마다 조금 다른 반지름의 궤도를 돈다. 안쪽 조각은 빨리, 바깥쪽 조각은 느리게 돌아 궤도를 따라 퍼진다. 토성의 주된 고리는 대부분 로슈 한계 안쪽에 있다.
## 조석의 다른 결과
조석으로 생긴 부푼 부분은 자전 때문에 달보다 조금 앞서 있어, 지구의 자전을 늦추고 달을 멀어지게 한다. 달은 해마다 약 3.8 cm씩 멀어진다.`,
  lim: '알갱이는 마찰과 접착력이 없는 공이며, 위성의 질량이 행성에 주는 영향은 무시했다. 지표의 실제 조석은 해저 지형과 공명의 영향이 커서 이 모형으로 높이나 시각을 예측할 수 없다.', next: ['geodesic', 'three-body'],
  terms: [['조석력', 'tidal force', '물체의 각 부분이 받는 중력의 차이로 생기는, 늘이고 누르는 효과.'], ['로슈 한계', 'Roche limit', '자체 중력으로 뭉친 천체가 조석력으로 부서지기 시작하는 거리.'], ['조석 고정', 'tidal locking', '조석 마찰로 자전 주기와 공전 주기가 같아진 상태.']],
  how: '크기가 다른 공 150개가 중력과 접촉력을 주고받는 3차원 다체 계산이다. 행성 표면에 닿은 알갱이는 없앤다. 주황색은 가장 큰 덩어리에서 떨어져 나온 알갱이다. 조석력 화살표의 길이는 비례가 아니라 방향을 나타낸다.' },

{ id: 'kerr', t: '회전하는 블랙홀과 틀 끌림', en: 'Kerr black hole', lv: 4, ib: [], tr: 'grav',
  s: '각운동량 없이 떨어뜨린 입자도 회전하는 블랙홀 근처에서는 함께 돌게 됨을 확인하고, 스핀이 안정한 궤도를 어디까지 끌어당기는지 구한다.',
  sim: { ar: [1.16, 0.54], re: true, p: { a: ['스핀 a/M', '', 0, 0.998, 0.002, 0.95], r: ['출발 반지름 r_0/M', '', 2.2, 16, 0.1, 9], L: ['각운동량 L/μM', '', -5, 5, 0.05, 0] }, pre: [['각운동량 0으로 낙하', { a: 0.95, r: 9, L: 0 }], ['순방향 궤도', { a: 0.95, r: 9, L: 2.8 }], ['역방향으로 던지면', { a: 0.95, r: 8, L: -3.6 }], ['회전하지 않는 블랙홀', { a: 0, r: 9, L: 0 }]],
    init(p) { const E = kerrE(p.r, p.a, p.L); return { E, y: [p.r, 0, 0, 0], tr: [], T: 0, rp: 1 + sqrt(1 - p.a ** 2) }; },
    f(p, E) { const { a, L } = p; return ([r, u]) => { const D = r * r - 2 * r + a * a, dt = ((r * r + a * a + (2 * a * a) / r) * E - (2 * a * L) / r) / D; return [u / dt, (-1 / r ** 2 - (a * a * (E * E - 1) - L * L) / r ** 3 - (3 * (L - a * E) ** 2) / r ** 4) / dt, ((1 - 2 / r) * L + (2 * a * E) / r) / D / dt, 1 / dt]; }; },
    step(s, p, dt, api) { const F = this.f(p, s.E); let D = dt * 34; while (D > 1e-9) { const r = s.y[0], h = min(D, 0.02 * r ** 1.5, 0.35 * max(0.02, r - s.rp)); s.y = rk4(s.y, (q) => F(q), h); if (s.y[0] < s.rp + 1e-4) s.y[0] = s.rp + 1e-4; D -= h; s.T += h; } s.tr.push([s.y[0], s.y[2]]); if (s.tr.length > 1500) s.tr.shift(); if (s.T > 1500 || (s.y[0] < s.rp + 0.002 && (s.near = (s.near || 0) + dt) > 4)) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.64, 0.36], 14) : g.cols(g.R, [0.58, 0.42], 26), M = clamp(p.r * 1.2, 5, 14), V = g.view(A, [-M, M], [-M, M]), O = [V.X(0), V.Y(0)], S = V.sx, P = (r, f) => [V.X(r * cos(f)), V.Y(r * sin(f))]; g.ci(...O, 2 * S, 's4/30', 's4', 1.4); g.ci(...O, s.rp * S, C0(), 'ink', 1.6); const w = (r) => (2 * p.a * r) / ((r * r + p.a ** 2) ** 2 - p.a ** 2 * (r * r - 2 * r + p.a ** 2)); g.clip(A, () => { for (const r of [2.3, 3.2, 4.4, 6, 8, 10.5]) { if (r > M * 1.3) continue; for (let i = 0; i < 6; i++) { const q = P(r, (i * TAU) / 6 + w(r) * s.T); g.ci(...q, 2.2, 's3'); } } for (const [k, c] of [[1, 's1'], [-1, 's8']]) { const r = isco(p.a, k); g.pl(range(121, (i) => P(r, (i * TAU) / 120)), c, 1.4, { dash: [5, 5] }); } g.pl(s.tr.map((q) => P(...q)), 's2', 2.4); g.ci(...P(s.y[0], s.y[2]), 6, 's2', 'stage', 2); }); g.leg([['작용권(정지 한계면)', 's4'], ['함께 끌려가는 표지', 's3']], A.x, A.y + 8); g.leg([['ISCO 순방향', 's1', true], ['역방향', 's8', true]], A.x, A.y + A.h - 8);
      const r1 = max(12, p.r * 1.25), U = g.plot(B, { x: [1, r1], y: [0.6, max(1.12, s.E * 1.06)], xl: '반지름 r/M', yl: '유효 퍼텐셜' }); U.fn((r) => kerrE(r, p.a, p.L), 's1', 2.2, null, s.rp, r1); U.hl(s.E, 's2', '에너지 E', [5, 4]); U.vl(s.rp, 'sub', '지평선', [2, 3], false); U.dot(max(s.y[0], s.rp), s.E, 's2', 5.5);
    },
    read(s, p) { const r = s.y[0]; return [['사건 지평선', fx(s.rp, 3) + ' M'], ['ISCO(순방향, 역방향)', `${fx(isco(p.a), 2)}, ${fx(isco(p.a, -1), 2)} M`], ['돌아간 각도', fx(s.y[2] / DEG, 0) + '°'], ['현재 반지름', fx(r, 3) + ' M']]; } },
  q: [['각운동량이 0인 입자를 가만히 놓으면 곧장 중심으로 떨어지는가?', '회전하지 않는 블랙홀에서는 그렇다. 회전하는 블랙홀에서는 시공간 자체가 끌려가므로, 각운동량이 0이어도 멀리서 볼 때 블랙홀의 회전 방향으로 돈다.'], ['멀리서 보면 입자가 지평선을 통과하는 순간을 볼 수 있는가?', '볼 수 없다. 먼 관측자의 시간으로는 지평선에 한없이 다가가며 지평선과 같은 각속도로 돌게 된다. 입자 자신의 시계로는 유한한 시간에 통과한다.']],
  x: R`## 직관
꿀 속에서 공을 돌리면 주위의 꿀도 끌려 돈다. 회전하는 질량은 주위의 시공간을 비슷하게 끌고 간다. 초록 점들은 각운동량이 0인 관측자로, 안쪽일수록 빨리 끌려간다.
## 커 계량(적도면, $G=c=1$)
$$ds^2=-\left(1-\frac{2M}r\right)dt^2-\frac{4aM}{r}dt\,d\varphi¦+\frac{r^2}\Delta dr^2+\frac{A}{r^2}d\varphi^2$$
$\Delta=r^2-2Mr+a^2$, $A=(r^2+a^2)^2-a^2\Delta$이고 $a=J/M$이다. $dt\,d\varphi$ 항이 회전의 흔적이다.
## 틀 끌림
각운동량 $L=0$인 입자의 각속도는
$$\omega=-\frac{g_{t\varphi}}{g_{\varphi\varphi}}=\frac{2aMr}{A}$$
이며 멀리서는 $2J/r^3$로 줄어든다. 인공위성 자이로스코프 실험(Gravity Probe B)이 지구 주위에서 이 효과를 측정했다.
## 두 개의 특별한 면
- 사건 지평선: $\Delta=0$, 곧 $r_+=M+\sqrt{M^2-a^2}$
- 정지 한계면: $g_{tt}=0$, 적도에서 $r=2M$. 이 안쪽(작용권)에서는 어떤 로켓으로도 제자리에 머물 수 없다. 작용권에서는 에너지가 음수인 궤도가 가능해, 회전 에너지를 꺼낼 수 있다(펜로즈 과정).
## 안정한 궤도의 안쪽 끝
가장 안쪽의 안정한 원 궤도(ISCO)는 $a=0$에서 $6M$, $a\to M$에서 순방향은 $M$, 역방향은 $9M$으로 간다. 물질이 ISCO까지 내려오며 내놓을 수 있는 에너지는 정지 에너지의 5.7%에서 최대 42%까지 커진다. 원반에서 나오는 철의 X선 선폭과 중력파로 블랙홀의 스핀을 추정하는 근거다.`,
  lim: '적도면 위의 시험 입자만 다루었다. 적도면을 벗어난 궤도에는 카터 상수라는 네 번째 보존량이 필요하다. 화면의 좌표는 보이어–린드퀴스트 좌표 r과 φ를 평면 극좌표처럼 그린 것으로, 실제 거리의 비율과 다르다.', next: ['kruskal', 'gravitational-wave'],
  terms: [['틀 끌림', 'frame dragging', '회전하는 질량이 주위의 관성계를 회전 방향으로 끌고 가는 효과.'], ['작용권', 'ergosphere', '정지 한계면과 지평선 사이의 영역. 정지해 있을 수 없다.'], ['ISCO', 'innermost stable circular orbit', '가장 안쪽의 안정한 원 궤도.'], ['펜로즈 과정', 'Penrose process', '작용권에서 음의 에너지 입자를 떨어뜨려 블랙홀의 회전 에너지를 꺼내는 과정.']],
  how: '보존량 E와 L로 정리한 적도면 측지선 방정식을 먼 관측자의 좌표 시간으로 적분한다. 입자는 출발점에서 반지름 방향 속도 없이 놓인다. 단위는 G = c = 1이며 입자의 질량을 1로 둔다.' },

{ id: 'kruskal', t: '사건 지평선과 크루스칼 도표', en: 'event horizon and Kruskal diagram', lv: 4, ib: [], tr: 'grav',
  s: '블랙홀로 떨어지는 사람이 일정한 간격으로 보내는 빛 신호를 추적하며, 밖에서는 왜 지평선을 넘는 순간을 볼 수 없는지 도표로 확인한다.',
  sim: { ar: [1.36, 0.56], re: true, p: { r: ['낙하를 시작한 반지름', 'r_s', 1.15, 2, 0.05, 1.5], R: ['멀리 있는 관측자의 반지름', 'r_s', 1.6, 2.4, 0.05, 2.1] },
    init(p) { const F = infall(2 * p.r), n = 11, S = []; for (let i = 1; i < n; i++) { const t = (F.T * i) / n, q = this.at(F, t); S.push({ t, r: q[0], v: q[1] }); } let h = F.P.find((q) => q[1] <= 2); return { F, u: 0, S, th: h[0] }; }, at(F, t) { const P = F.P; let a = 0, b = P.length - 1; while (b - a > 1) { const m = (a + b) >> 1; P[m][0] <= t ? (a = m) : (b = m); } const f = clamp((t - P[a][0]) / (P[b][0] - P[a][0] || 1), 0, 1); return [P[a][1] + f * (P[b][1] - P[a][1]), P[a][2] + f * (P[b][2] - P[a][2])]; },
    step(s, p, dt, api) { s.u = min(s.F.T, s.u + (dt * s.F.T) / 11); if (s.u >= s.F.T) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.5, 0.5], 16) : g.cols(g.R, [0.46, 0.54], 28), R2 = 2 * p.R, vis = s.S.filter((q) => q.t <= s.u), out = (q) => q.r > 2.0005, V = g.plot(A, { x: [0, 5.4], y: [-1, 15], xl: '반지름 r (GM/c² 단위)', yl: '시간 v − r' }); V.cl(() => g.re(V.X(0), V.Y(15), V.X(2) - V.X(0), V.Y(-1) - V.Y(15), 'sub/16')); V.vl(2, 's8', '지평선', [], true); g.ln(V.X(0), V.b.y, V.X(0), V.b.y + V.b.h, 's7', 4); V.vl(R2, 's3', '관측자', [], false);
      const tr = s.F.P.filter((q) => q[0] <= s.u).map((q) => [q[1], q[2] - q[1]]); for (const q of vis) { const u = q.v - 2 * (q.r + 2 * log(abs(q.r / 2 - 1))), o = out(q), P = []; for (let i = 0; i <= 80; i++) { const r = o ? q.r + ((R2 - q.r) * i) / 80 : q.r * (1 - i / 80); P.push([r, u + r + 4 * log(abs(r / 2 - 1))]); } V.cv(P, 's4', 1.4); V.dot(q.r, q.v - q.r, 's4', 3.2); const tr_ = u + R2 + 4 * log(R2 / 2 - 1); if (o && tr_ < 15) V.dot(R2, tr_, 's3', 3.2); } V.cv(tr, 's1', 2.8); const c = this.at(s.F, s.u); V.dot(c[0], c[1] - c[0], 's1', 5.5);
      const W = g.plot(B, { x: [-1.6, 5.2], y: [-0.9, 4.9], eq: true, xl: '크루스칼 X', yl: '크루스칼 T' }), hy = (r, c, w, d) => { const k = (r / 2 - 1) * exp(r / 2); W.cv(range(161, (i) => { const y = -6 + (i * 12) / 160; return k >= 0 ? [sqrt(k + y * y), y] : [y, sqrt(y * y - k)]; }), c, w, d); }; W.cl(() => { const P = range(161, (i) => { const x = -6 + (i * 12) / 160; return [W.X(x), W.Y(sqrt(x * x + 1))]; }); g.pl([...P, [W.X(6), W.Y(9)], [W.X(-6), W.Y(9)]], null, 0, { fill: 's7/25', close: true }); }); for (const r of [1, 1.6, 2.4, 3, 3.6]) hy(r, 'line', 1); hy(0, 's7', 3.5); hy(R2, 's3', 2.4); W.cv([[-6, -6], [6, 6]], 's8', 2); W.cv([[-6, 6], [6, -6]], 's8/50', 1.2, [4, 4]);
      const K = s.F.P.filter((q) => q[0] <= s.u).map((q) => krus(q[1], q[2])); for (const q of vis) { const [X, T] = krus(q.r, q.v), U = T - X, o = out(q); let L; if (o) { const k = (R2 / 2 - 1) * exp(R2 / 2), v = -k / U; L = [(v - U) / 2, (v + U) / 2]; } else { const v = 1 / U; L = [(v - U) / 2, (v + U) / 2]; } W.cv([[X, T], L], 's4', 1.4); W.dot(X, T, 's4', 3.2); if (o && W.in(W.X(L[0]), W.Y(L[1]))) W.dot(...L, 's3', 3.2); } W.cv(K, 's1', 2.8); const k = krus(...c); W.dot(k[0], k[1], 's1', 5.5); W.tx('특이점 r = 0', -0.1, 1.42, 'ink', 11.5, 'center', 'middle', 500, true); W.tx('지평선', 3.6, 3.28, 'ink', 11.5, 'left', 'middle', 500, true); g.leg([['낙하하는 사람', 's1'], ['빛 신호', 's4']], W.b.x + W.b.w, W.b.y - 11, 'right');
    },
    read(s, p) { const c = this.at(s.F, s.u), vis = s.S.filter((q) => q.t <= s.u && q.r > 2.0005), R2 = 2 * p.R, rec = vis.map((q) => q.v - 2 * (q.r + 2 * log(q.r / 2 - 1)) + R2 + 2 * log(R2 / 2 - 1)), n = rec.length, k = sqrt(1 - 2 / R2), d = s.F.T / 11; return [['현재 반지름', fx(c[0] / 2, 3) + ' r_s', c[0] < 2 ? 'warn' : null], ['낙하자의 시계', `${fx(s.u, 2)} / ${fx(s.F.T, 2)}`], ['지평선을 넘는 시각(낙하자)', fx(s.th, 2)], ['신호 간격(보낸, 받은)', n > 1 ? `${fx(d, 2)}, ${fx((rec[n - 1] - rec[n - 2]) * k, 2)}` : fx(d, 2) + ', –']]; } },
  q: [['낙하하는 사람은 지평선을 넘는 순간 무언가를 느끼는가?', '그 자리에서 특별한 일은 일어나지 않는다. 지평선은 물질의 면이 아니라, 그 안에서 보낸 빛이 밖으로 나오지 못하는 경계다. 조석력의 크기는 블랙홀의 질량이 클수록 지평선에서 오히려 작다.'], ['지평선 안쪽에서 보낸 신호는 어디로 가는가?', '바깥 방향으로 보낸 빛도 특이점에 도달한다. 크루스칼 도표에서 특이점은 위쪽을 가로막은 곡선이므로, 장소가 아니라 피할 수 없는 미래의 한 순간에 가깝다.']],
  x: R`## 직관
지평선 근처의 빛은 거슬러 올라가는 에스컬레이터와 같다. 밖에서는 조금씩 나아가지만 지평선에서는 제자리에 머물고, 안쪽에서는 바깥을 향해 뛰어도 안쪽으로 밀려난다.
## 슈바르츠실트 좌표의 문제
$$ds^2=-\left(1-\frac{r_s}r\right)dt^2+\frac{dr^2}{1-r_s/r}+r^2d\Omega^2$$
$r=r_s$에서 계수가 발산하지만 곡률은 유한하다. 지도에서 북극점의 경도가 정해지지 않는 것과 같은 좌표의 문제다.
## 들어가는 빛에 맞춘 좌표
$v=t+r+r_s\ln|r/r_s-1|$을 쓰면 $dt\,dr$ 항이 생기는 대신 지평선에서 매끄럽다. 왼쪽 그림에서 안으로 가는 빛은 45도 직선이고, 밖으로 가는 빛은 지평선에서 수직으로 선다.
## 크루스칼 좌표
$$X^2-T^2=\left(\frac r{r_s}-1\right)e^{r/r_s}$$
$$\frac TX=\tanh\frac{t}{2r_s}\quad(r>r_s)$$
로 정의하면
$$ds^2=\frac{4r_s^3}{r}e^{-r/r_s}(-dT^2+dX^2)+r^2d\Omega^2$$
이 되어 모든 반지름 방향의 빛이 45도 직선으로 움직인다. 반지름이 일정한 선은 쌍곡선, 지평선은 $T=\pm X$, 특이점은 $T^2-X^2=1$이다.
## 신호의 지연
낙하자가 같은 간격으로 보낸 신호는 점점 늦게 도착한다. 나중에는 파장이 $e^{t/2r_s}$에 비례해 길어져, 밖에서는 낙하자가 지평선에서 붉고 어둡게 얼어붙은 것처럼 보이다가 사라진다.
## 네 영역
전체 도표에는 다른 우주로 이어진 듯한 왼쪽 영역과 시간을 거꾸로 한 백색 구멍이 있다. 별이 붕괴해 생긴 블랙홀에서는 별의 내부가 이 영역을 대신하므로 실제로 존재한다고 볼 근거가 없다.`,
  lim: '회전하지 않고 전하가 없는, 영원히 존재하는 블랙홀이다. 낙하자가 시공간에 주는 영향과 호킹 복사는 무시했다. 특이점에서는 고전 일반상대론이 더 이상 유효하지 않다.', next: ['rindler', 'geodesic'],
  terms: [['사건 지평선', 'event horizon', '안쪽의 사건이 바깥의 관측자에게 결코 영향을 줄 수 없는 경계.'], ['크루스칼 좌표', 'Kruskal–Szekeres coordinates', '빛이 항상 45도로 움직이고 지평선에서 매끄러운 좌표.'], ['좌표 특이점', 'coordinate singularity', '좌표를 잘못 골라 생긴, 물리적으로는 문제가 없는 발산.'], ['슈바르츠실트 반지름', 'Schwarzschild radius', '회전하지 않는 블랙홀의 지평선 반지름. $2GM/c^2$이다.']],
  how: '정지 상태에서 자유 낙하하는 측지선의 정확한 해를 쓰고, 지평선에서도 유한한 시간 좌표 v를 수치 적분한다. 시간과 길이는 GM/c²과 GM/c³ 단위이며, 태양 질량이면 각각 1.48 km와 4.9 µs다.' },
];
export default L0;

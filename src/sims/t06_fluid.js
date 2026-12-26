import { PI, TAU, DEG, sin, cos, sqrt, abs, hypot, min, max, clamp, range, lin, fx, sig, mod, exp, floor, rk4, log, log10, fft2, RNG, round } from '../core/util.js';
const R = String.raw;
// 격자 볼츠만 D2Q9, 두 완화시간(TRT)
const cx = [0, 1, 0, -1, 0, 1, -1, -1, 1], cy = [0, 0, 1, 0, -1, 1, 1, -1, -1], wt = [4 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 36, 1 / 36, 1 / 36, 1 / 36], op = [0, 3, 4, 1, 2, 7, 8, 5, 6];
export class LBM {
  constructor(nx, ny, u0, nu, solid) { Object.assign(this, { nx, ny, u0, n: nx * ny }); this.setNu(nu); const n = this.n; this.f = range(9, () => new Float32Array(n)); this.g = range(9, () => new Float32Array(n)); this.S = new Uint8Array(n); this.ux = new Float32Array(n); this.uy = new Float32Array(n); this.w = new Float32Array(n); for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const k = j * nx + i; this.S[k] = solid(i, j) ? 1 : 0; const uy = this.S[k] ? 0 : 0.12 * u0 * exp(-(((i - nx * 0.3) / 12) ** 2 + ((j - ny / 2) / 10) ** 2)); this.eq(k, 1, this.S[k] ? 0 : u0, uy, this.f); } this.fy = 0; this.fx = 0; }
  setNu(nu) { const t = 3 * nu + 0.5, a = 1 / t, b = 1 / (0.5 + 0.25 / (t - 0.5)), { nx, ny } = this; this.a = new Float32Array(nx * ny).fill(a); this.b = new Float32Array(nx * ny).fill(b); for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const e = min(i, nx - 1 - i, j, ny - 1 - j), q = max(0, 1 - e / 7); this.a[j * nx + i] = a + (1 - a) * q; this.b[j * nx + i] = b + (1 - b) * q; } }
  eq(k, r, ux, uy, F) { const q = 1.5 * (ux * ux + uy * uy); for (let i = 0; i < 9; i++) { const c = 3 * (cx[i] * ux + cy[i] * uy); F[i][k] = wt[i] * r * (1 + c + 0.5 * c * c - q); } }
  step() {
    const { nx, ny, f, g, S, ux: U, uy: Vv, a: aa, b: bb, u0 } = this, [f0, f1, f2, f3, f4, f5, f6, f7, f8] = f; let Fx = 0, Fy = 0;
    for (let j = 0; j < ny; j++) for (let i = 0, k = j * nx; i < nx; i++, k++) {
      if (S[k]) continue; const a = aa[k], b = bb[k], p0 = f0[k], p1 = f1[k], p2 = f2[k], p3 = f3[k], p4 = f4[k], p5 = f5[k], p6 = f6[k], p7 = f7[k], p8 = f8[k], r = p0 + p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8, u = (p1 + p5 + p8 - p3 - p6 - p7) / r, v = (p2 + p5 + p6 - p4 - p7 - p8) / r; U[k] = u; Vv[k] = v; const q = 1 - 1.5 * (u * u + v * v), w1 = r / 9, w2 = r / 36;
      f0[k] = p0 - a * (p0 - 4 * w1 * q); const H = (A, B, c, w, x, y) => { const ep = w * (q + 4.5 * c * c), em = w * 3 * c, sp = a * ((A + B) * 0.5 - ep), sm = b * ((A - B) * 0.5 - em); x[k] = A - sp - sm; y[k] = B - sp + sm; }; H(p1, p3, u, w1, f1, f3); H(p2, p4, v, w1, f2, f4); H(p5, p7, u + v, w2, f5, f7); H(p6, p8, v - u, w2, f6, f8);
    }
    for (let d = 0; d < 9; d++) { const A = f[d], B = g[d], O = f[op[d]], c = cx[d], e = cy[d], o = -e * nx - c; for (let j = 1; j < ny - 1; j++) for (let i = 1, k = j * nx + 1; i < nx - 1; i++, k++) { if (S[k]) continue; if (S[k + o]) { B[k] = O[k]; Fx -= 2 * c * O[k]; Fy -= 2 * e * O[k]; } else B[k] = A[k + o]; } }
    for (let j = 0; j < ny; j++) { this.eq(j * nx, 1, u0, 0, g); for (let d = 0; d < 9; d++) g[d][j * nx + nx - 1] = g[d][j * nx + nx - 2]; } for (let i = 0; i < nx; i++) { this.eq(i, 1, u0, 0, g); this.eq((ny - 1) * nx + i, 1, u0, 0, g); } this.f = g; this.g = f; this.fx = Fx; this.fy = Fy;
  }
  vort() { const { nx, ny, ux, uy, w, S } = this; for (let j = 1; j < ny - 1; j++) for (let i = 1; i < nx - 1; i++) { const k = j * nx + i; w[k] = S[k] ? 0 : (uy[k + 1] - uy[k - 1] - ux[k + nx] + ux[k - nx]) / 2; } return w; }
}
// 2차원 비압축 난류: 와도 방정식 의사스펙트럼 (AB2 + 점성 적분인자)
export class Turb {
  constructor(N, nu, seed, k0) { const n = N * N; Object.assign(this, { N, n, nu }); this.r = new Float64Array(n); this.i = new Float64Array(n); this.k = range(N, (i) => (i < N / 2 ? i : i - N)); const g = new RNG(seed); for (let q = 0; q < n; q++) this.r[q] = g.n(); fft2(this.r, this.i, N); for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) { const q = y * N + x, K = hypot(this.k[x], this.k[y]), a = K === 0 ? 0 : K * exp(-(((K - k0) / 1.6) ** 2)); this.r[q] *= a; this.i[q] *= a; } const e = this.stat().E, z = sqrt(0.5 / e); for (let q = 0; q < n; q++) { this.r[q] *= z; this.i[q] *= z; } this.a = [0, 1, 2, 3].map(() => new Float64Array(n)); this.p = null; }
  stat() { const { N, k, r, i } = this, n4 = this.n ** 2; let E = 0, Z = 0; for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) { const K = k[x] ** 2 + k[y] ** 2, q = y * N + x, m = (r[q] ** 2 + i[q] ** 2) / n4; Z += m / 2; if (K) E += m / K / 2; } return { E, Z }; }
  rhs() { const { N, n, k, r, i, a: [ar, ai, br, bi] } = this; for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) { const q = y * N + x, X = x === N / 2 ? 0 : k[x], Y = y === N / 2 ? 0 : k[y], K = k[x] ** 2 + k[y] ** 2 || 1, pr = r[q] / K, pi = i[q] / K, ur = -Y * pi, ui = Y * pr, vr = X * pi, vi = -X * pr; ar[q] = ur - vi; ai[q] = ui + vr; const gr = -X * i[q], gi = X * r[q], hr = -Y * i[q], hi = Y * r[q]; br[q] = gr - hi; bi[q] = gi + hr; } fft2(ar, ai, N, true); fft2(br, bi, N, true); const R1 = new Float64Array(n), I1 = new Float64Array(n); let um = 0; for (let q = 0; q < n; q++) { R1[q] = -(ar[q] * br[q] + ai[q] * bi[q]); um = max(um, abs(ar[q]) + abs(ai[q])); } this.um = um; fft2(R1, I1, N); const c = N / 3; for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) if (abs(k[x]) > c || abs(k[y]) > c) { R1[y * N + x] = 0; I1[y * N + x] = 0; } return [R1, I1]; }
  step() { const { N, k, r, i, nu } = this, a = this.rhs(); if (!this.h || this.um > 1.15 * this.ur || this.um < 0.6 * this.ur) { this.ur = this.um; this.h = 0.5 / (this.um * (N / 3)); this.H = []; } const H = this.H, h = this.h, C = H.length === 0 ? [1, 0, 0] : H.length === 1 ? [1.5, -0.5, 0] : [23 / 12, -16 / 12, 5 / 12], p = H[0] || a, o = H[1] || a; for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) { const q = y * N + x, e = exp(-nu * (k[x] ** 2 + k[y] ** 2) * h), e2 = e * e, e3 = e2 * e; r[q] = e * r[q] + h * (C[0] * e * a[0][q] + C[1] * e2 * p[0][q] + C[2] * e3 * o[0][q]); i[q] = e * i[q] + h * (C[0] * e * a[1][q] + C[1] * e2 * p[1][q] + C[2] * e3 * o[1][q]); } this.H = [a, p]; return h; }
  real() { const x = Float64Array.from(this.r), y = Float64Array.from(this.i); fft2(x, y, this.N, true); return x; }
  spec() { const { N, k, r, i, n } = this, S = new Float64Array(N / 2); for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) { const K = hypot(k[x], k[y]), b = round(K); if (b > 0 && b < N / 2) S[b] += (r[y * N + x] ** 2 + i[y * N + x] ** 2) / n / n / (2 * K * K); } return S; }
  add(X, Y, A) { const N = this.N, w = this.real(), m = new Float64Array(this.n); for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) { let a = abs(x - X), b = abs(y - Y); a = min(a, N - a); b = min(b, N - b); w[y * N + x] += A * exp(-(a * a + b * b) / 30); } fft2(w, m, N); w[0] = m[0] = 0; this.r = w; this.i = m; this.h = 0; }
}
export const dpF = ([a, b, x, y], g = 9.81) => { const d = a - b, D = 2 - cos(d) ** 2 * 1, s = sin(d), c = cos(d); return [x, y, (-g * 2 * sin(a) + g * sin(b) * c - x * x * s * c - y * y * s) / D, (2 * (x * x * s + g * sin(a) * c - g * sin(b)) + y * y * s * c) / D]; };
export const dpE = ([a, b, x, y], g = 9.81) => x * x + (y * y) / 2 + x * y * cos(a - b) - 2 * g * cos(a) - g * cos(b);
const dragF = (r, eta, rho, v, corr) => { const Re = (2 * r * rho * abs(v)) / eta; if (!corr) return 6 * PI * eta * r * v; const Cd = Re < 1e-9 ? 0 : Re < 1000 ? (24 / Re) * (1 + 0.15 * Re ** 0.687) : 0.44; return Re < 1e-9 ? 6 * PI * eta * r * v : 0.5 * rho * Cd * PI * r * r * v * abs(v); };
export const FL = { g: ['글리세린', 1.41, 1260], o: ['식용유', 0.065, 920], w: ['물', 1.0e-3, 998], a: ['공기', 1.82e-5, 1.2] }, BL = { s: ['강철', 7850], l: ['유리', 2500], n: ['나일론', 1140] };
export const vterm = (r, eta, rf, rs, corr) => { const W = (4 / 3) * PI * r ** 3 * (rs - rf) * 9.81; if (!corr) return W / (6 * PI * eta * r); const sg = Math.sign(W); let lo = 0, hi = 2000; for (let i = 0; i < 90; i++) { const m = (lo + hi) / 2; if (dragF(r, eta, rf, m, true) > abs(W)) hi = m; else lo = m; } return (sg * (lo + hi)) / 2; };
export default [
{ id: 'buoyancy', t: '압력과 부력', en: 'pressure and buoyancy', lv: 1, ib: ['A.2'],
  s: '물체의 윗면과 아랫면이 받는 압력의 차이가 부력이 되고, 밀도의 비가 잠기는 비율을 정하는 것을 확인한다.',
  sim: { ar: [0.98, 0.56], re: ['f'], p: { r: ['물체의 밀도', 'kg/m³', 100, 3000, 20, 600], f: ['액체', { w: '물 1000', o: '식용유 920', s: '포화 소금물 1200', m: '수은 13600' }, 'w'], h: ['한 변의 길이', 'cm', 5, 15, 1, 10] }, pre: [['얼음', { r: 920, f: 'w' }], ['알루미늄', { r: 2700, f: 'w' }], ['수은 위의 돌', { r: 2700, f: 'm' }]],
    rho: { w: 1000, o: 920, s: 1200, m: 13600 }, init: () => ({ d: -4, v: 0 }), step(s, p, dt) { const f = this.rho[p.f], n = 10, h = dt / n; for (let i = 0; i < n; i++) { const w = clamp(s.d, 0, p.h) / p.h, a = 9.81 * (1 - (f / p.r) * w); s.v += (a * 100 * p.r) / (p.r + 0.5 * f * w) * h * 0.35 - s.v * (w > 0 ? 3.2 : 0.1) * h; s.d += s.v * h; if (s.d > 27) { s.d = 27; s.v = 0; } } },
    draw(g, s, p) {
      const V = g.view(g.R, [-21, 21], [-29, 13]), c = { w: 's1/28', o: 's4/28', s: 's3/28', m: 'sub/50' }[p.f], X = V.X, Y = V.Y, h = p.h, f = this.rho[p.f]; g.re(X(-17), Y(0), 34 * V.sx, 27 * V.sy, c); g.pl([[X(-17), Y(6)], [X(-17), Y(-27)], [X(17), Y(-27)], [X(17), Y(6)]], 'ink', 3); g.ln(X(-17), Y(0), X(17), Y(0), 's1', 1.5); const b = -s.d, t = b + h; g.re(X(-h / 2), Y(t), h * V.sx, h * V.sy, 's2/85', 'stage', 1.5, 3);
      const k = 9.81e-2, pb = max(0, s.d) * f * k, pt = max(0, s.d - h) * f * k, M = max(f * 27 * k, 1), L = (q) => (q / M) * V.sy * 26 * (p.f === 'm' ? 1 : 1); for (let i = -1; i <= 1; i++) { const x = X((i * h) / 3); if (pb > 0) g.ar(x, Y(b) + L(pb) + 2, x, Y(b) + 2, 's3', 2.2); if (pt > 0) g.ar(x, Y(t) - L(pt) - 2, x, Y(t) - 2, 's3', 2.2); }
      const vol = (h / 100) ** 3, W = p.r * vol * 9.81, B = f * vol * 9.81 * (clamp(s.d, 0, h) / h), z = 62 / max(W, B, 1e-6), xc = X(h / 2) + 22, ym = Y((b + t) / 2); g.ar(xc, ym, xc, ym + W * z, 's8', 3.5, '무게'); g.ar(xc + 26, ym, xc + 26, ym - B * z, 's1', 3.5, '부력'); g.tx('초록 화살표: 압력', X(-17) + 6, Y(6) - 6, 'sub', 11.5);
    },
    read(s, p) { const f = this.rho[p.f], v = (p.h / 100) ** 3, w = clamp(s.d, 0, p.h) / p.h; return [['무게', fx(p.r * v * 9.81, 2) + ' N'], ['부력', fx(f * v * 9.81 * w, 2) + ' N'], ['잠긴 비율', fx(w * 100, 0) + '%'], ['최종 상태', p.r < f ? `떠 있음(${fx((p.r / f) * 100, 0)}% 잠김)` : p.r === f ? '중립' : '가라앉음']]; } },
  q: [['같은 물체를 물에서 포화 소금물로 옮기면 떠 있을 때 부력은 커지는가?', '커지지 않는다. 떠 있으면 부력은 언제나 무게와 같다. 대신 덜 잠긴다.'], ['완전히 가라앉은 물체는 깊이 내려갈수록 부력이 커지는가?', '거의 변하지 않는다. 윗면과 아랫면의 압력이 함께 커져 차이는 그대로다.']],
  x: R`## 직관
액체 속에서는 깊을수록 위에 쌓인 액체가 많아 압력이 크다. 물체의 아랫면은 윗면보다 깊으므로 더 세게 밀려 위로 향하는 힘이 남는다.
## 원리
깊이 $h$에서의 압력은 $P=\rho gh$만큼 커진다. 한 변이 $L$인 정육면체의 아랫면과 윗면이 받는 힘의 차이는
$$F_\text{부력}=\rho_\text{액체}\,g\,(h_\text{아래}-h_\text{위})\,L^2=\rho_\text{액체}\,V_\text{잠긴}\,g$$
이다. 부력의 크기는 물체가 밀어낸 액체의 무게와 같다(아르키메데스 원리).
## 뜨고 가라앉는 조건
물체의 밀도가 액체보다 작으면 일부만 잠긴 채 평형을 이룬다. 이때 부력과 무게가 같으므로
$$\frac{V_\text{잠긴}}{V}=\frac{\rho_\text{물체}}{\rho_\text{액체}}$$
이다. 얼음은 물의 약 92%이므로 92%가 잠긴다.`,
  lim: '액체가 정지해 있고 밀도가 깊이에 따라 변하지 않는다고 가정했다. 물체가 움직이면 점성에 의한 저항이 함께 작용한다.', next: ['terminal-velocity'],
  terms: [['압력', 'pressure', '단위 넓이에 수직으로 작용하는 힘. 단위는 Pa이다.'], ['부력', 'buoyancy', '유체가 물체를 위로 미는 힘. 밀어낸 유체의 무게와 같다.'], ['밀도', 'density', '단위 부피의 질량.']],
  how: '위아래로 흔들리는 움직임은 감쇠를 크게 넣어 빨리 멈추게 했다. 최종 위치와 힘의 값은 위 식과 같다.' },

{ id: 'terminal-velocity', t: '종단속도와 스토크스 법칙', en: 'terminal velocity and Stokes’ law', lv: 2, ib: ['A.2'],
  s: '유체 속에서 떨어지는 구의 속력이 일정해지는 과정을 보고, 스토크스 법칙이 언제부터 틀리는지 레이놀즈수로 판단한다.',
  sim: { ar: [1.02, 0.58], re: true, p: { r: ['구의 반지름', 'mm', 0.1, 5, 0.1, 2], b: ['구의 재질', { s: '강철', l: '유리', n: '나일론' }, 's'], f: ['유체', { g: '글리세린', o: '식용유', w: '물', a: '공기' }, 'g'] }, pre: [['스토크스 영역', { r: 1, b: 's', f: 'g' }], ['깨지는 경우', { r: 1, b: 's', f: 'w' }]],
    init(p) { const r = p.r / 1000, [, eta, rf] = FL[p.f], [, rs] = BL[p.b], vs = vterm(r, eta, rf, rs, false), vc = vterm(r, eta, rf, rs, true), tau = abs(vc) / (9.81 * abs(1 - rf / rs)), T = 6 * tau, n = 300, m = (4 / 3) * PI * r ** 3, go = (c) => { let v = 0; const P = [[0, 0]], h = T / n / 40; for (let i = 1; i <= n; i++) { for (let j = 0; j < 40; j++) { const a = (u) => ((rs - rf) * m * 9.81 - dragF(r, eta, rf, u, c)) / (rs * m), k = a(v); v += h * a(v + (h / 2) * k); } P.push([(i * T) / n, v]); } return P; }; return { vs, vc, T, tau, A: go(false), B: go(true), Re: (2 * r * rf * abs(vc)) / eta, y: 0 }; },
    step(s, p, dt, api) { const u = min(1, s.t / 6); s.i = floor(u * 300); s.y += (s.B[s.i][1] / (abs(s.vc) || 1)) * dt; if (s.t > 9) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.cols(g.R, [0.3, 0.7], 12), i = s.i || 0, v = s.B[i][1], cx0 = A.x + A.w / 2, w = min(A.w * 0.62, 90), H = A.h - 8; g.re(cx0 - w / 2, A.y, w, H, { g: 's4/16', o: 's4/28', w: 's1/18', a: 'grid/60' }[p.f], 'line', 1.5, 6); for (let k = 0; k < 7; k++) { const y = A.y + mod(k / 7 - s.y * 0.42, 1) * H; g.ln(cx0 - w / 2, y, cx0 - w / 2 + 12, y, 'sub', 1.5); } const R0 = 8 + p.r * 2.4, yc = A.y + H * 0.45; g.ci(cx0, yc, R0, 'sub', 'ink', 1.5); const r = p.r / 1000, [, eta, rf] = FL[p.f], [, rs] = BL[p.b], vol = (4 / 3) * PI * r ** 3, W = rs * vol * 9.81, U = rf * vol * 9.81, D = dragF(r, eta, rf, v, true), z = min(H * 0.34, 110) / W; g.ar(cx0, yc, cx0, yc + W * z, 's8', 3, 'W'); g.ar(cx0 - 9, yc, cx0 - 9, yc - U * z, 's1', 3, U * z > 12 ? 'B' : ''); g.ar(cx0 + 9, yc, cx0 + 9, yc - D * z, 's2', 3, D * z > 12 ? 'F_d' : '');
      const ms = s.T < 1 ? 1000 : 1, vk = abs(s.vc) < 0.1 ? 1000 : 1, top = max(abs(s.vc) * 1.3, min(abs(s.vs) * 1.12, abs(s.vc) * 2.6)), V = g.plot(B, { x: [0, s.T * ms], y: [0, top * vk], xl: `시간 (${ms > 1 ? 'ms' : 's'})`, yl: `낙하 속력 (${vk > 1 ? 'mm/s' : 'm/s'})` }); V.cv(s.A.map((q) => [q[0] * ms, abs(q[1]) * vk]), 's1', 2, [6, 4]); V.cv(s.B.slice(0, i + 1).map((q) => [q[0] * ms, abs(q[1]) * vk]), 's2', 3); V.cv(s.B.map((q) => [q[0] * ms, abs(q[1]) * vk]), 's2/35', 1.5); V.dot(s.B[i][0] * ms, abs(v) * vk, 's2', 5); g.leg([['스토크스 법칙', 's1', 1], ['Re 보정 항력', 's2']], V.b.x + V.b.w, V.b.y + V.b.h - 30, 'right', true);
    },
    read(s, p) { const f = (v) => (abs(v) < 0.1 ? fx(abs(v) * 1000, abs(v) < 0.01 ? 2 : 1) + ' mm/s' : fx(abs(v), 2) + ' m/s'); return [['스토크스 종단속력', f(s.vs)], ['보정한 종단속력', f(s.vc)], ['레이놀즈수', sig(s.Re, 2), s.Re > 1 ? 'warn' : ''], ['스토크스 법칙의 오차', '+' + fx((s.vs / s.vc - 1) * 100, s.vs / s.vc < 1.1 ? 1 : 0) + '%']]; } },
  q: [['스토크스 영역에서 반지름을 2배로 하면 종단속도는 몇 배가 되는가?', '4배다. 무게는 $r^3$, 저항은 $r$에 비례하므로 $v_t\\propto r^2$이다.'], ['같은 강철 구를 글리세린에서 물로 옮기면 스토크스 법칙이 크게 틀리는 이유는 무엇인가?', '레이놀즈수가 1보다 훨씬 커져 관성력이 점성력을 압도하고, 뒤쪽에 소용돌이가 생겨 저항이 속력의 제곱에 가까워지기 때문이다.']],
  x: R`## 직관
처음에는 무게가 저항보다 커서 빨라진다. 빨라질수록 저항도 커져 결국 힘이 평형을 이루고, 그 뒤로는 속력이 변하지 않는다.
## 힘의 평형
$$\underbrace{\tfrac43\pi r^3\rho_sg}_{\text{무게}}=\underbrace{\tfrac43\pi r^3\rho_fg}_{\text{부력}}+\underbrace{6\pi\eta rv_t}_{\text{점성 저항}}\;\Rightarrow\; v_t=\frac{2r^2(\rho_s-\rho_f)g}{9\eta}$$
## 도달하는 과정
$m\dot v=F_\text{알짜}-6\pi\eta rv$의 해는 $v=v_t(1-e^{-t/\tau})$이고 $\tau=\dfrac{2\rho_sr^2}{9\eta}$이다. 글리세린 속의 작은 구는 수 밀리초 만에 종단속도에 이른다.
## 적용 조건
스토크스 법칙은 관성항을 무시한 점성 흐름의 해다. 기준은 레이놀즈수다.
$$Re=\frac{2r\rho_fv}{\eta}$$
$Re\lesssim0.1$이면 오차가 수 % 이내이고, 1을 넘으면 눈에 띄게 커진다. 측정으로 $\eta$를 구할 때는 이 값을 먼저 확인해야 한다.`,
  lim: '끝없이 넓은 유체에 구 하나만 있다고 가정했다. 관 속에서 떨어뜨리면 벽 때문에 저항이 커지며(파센 보정 등), 온도가 변하면 점성이 크게 달라진다. 가속 중의 부가 질량과 이력 힘은 넣지 않았다.', next: ['vortex-street'],
  terms: [['점성', 'viscosity', '유체가 층끼리 미끄러지는 데 저항하는 성질. 단위는 Pa·s이다.'], ['스토크스 법칙', 'Stokes’ law', '느린 흐름에서 구가 받는 저항이 $6\\pi\\eta rv$라는 법칙.'], ['레이놀즈수', 'Reynolds number', '관성력과 점성력의 비를 나타내는 차원 없는 수.'], ['종단속도', 'terminal velocity', '무게, 부력, 저항이 평형을 이루었을 때의 일정한 속도.']],
  how: '보정 항력은 $Re<1000$에서 실러–나우만 경험식, 그 이상에서 $C_d=0.44$를 쓴다. 점성은 약 20 °C의 대표값이며 글리세린은 순도와 온도에 매우 민감하다. 화면의 시간은 조절된 것이고 축의 값이 실제 시간이다.' },

{ id: 'vortex-street', t: '원기둥 뒤의 소용돌이', en: 'Kármán vortex street', lv: 3, ib: [],
  s: '레이놀즈수를 올리며 물체 뒤의 흐름이 대칭을 잃고 소용돌이를 번갈아 떼어 내기 시작하는 순간을 찾는다.',
  sim: { ar: [0.92, 0.5], re: ['k'], p: { Re: ['레이놀즈수', '', 10, 220, 5, 120], k: ['물체의 단면', { c: '원', s: '정사각형', f: '유선형' }, 'c'], v: ['색으로 표시', { w: '소용돌이도', u: '속력' }, 'w'] }, pre: [['정상 흐름', { Re: 30, k: 'c' }], ['소용돌이 거리', { Re: 150, k: 'c' }], ['유선형', { Re: 150, k: 'f' }]],
    D: 12, init(p) { const nx = 180, ny = 72, D = this.D, X = 42, Y = (ny - 1) / 2 + 0.3, S = { c: (i, j) => hypot(i - X, j - Y) <= D / 2, s: (i, j) => max(abs(i - X), abs(j - Y)) <= D / 2, f: (i, j) => { const x = (i - X + D / 2) / (3.6 * D); return x >= 0 && x <= 1 && abs(j - Y) <= D * 0.5 * 2.6 * (1.0 * sqrt(x) * (1 - x)); } }[p.k]; return { L: new LBM(nx, ny, 0.1, (0.1 * D) / p.Re, S), h: [], n: 0 }; }, on(s, p, k) { if (k === 'Re' && s.L) s.L.setNu((0.1 * this.D) / p.Re); },
    step(s) { for (let i = 0; i < 9; i++) { s.L.step(); s.n++; if (s.n % 9 === 0) { s.h.push(s.L.fy / (0.5 * 0.01 * this.D)); if (s.h.length > 600) s.h.shift(); } } },
    St(s) { if (s.n < 3600) return null; const h = s.h.slice(-330), m = h.reduce((a, b) => a + b, 0) / (h.length || 1), z = []; let a = 0; for (let i = 1; i < h.length; i++) { a = max(a, abs(h[i] - m)); if (h[i - 1] < m && h[i] >= m) z.push(i - 1 + (m - h[i - 1]) / (h[i] - h[i - 1])); } if (a < 0.02 || z.length < 3) return null; return this.D / (((z[z.length - 1] - z[0]) / (z.length - 1)) * 9 * 0.1); },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.62, 0.38]), L = s.L, { nx, ny } = L, k = min(A.w / nx, A.h / ny), r = { x: A.x + (A.w - nx * k) / 2, y: A.y + (A.h - ny * k) / 2, w: nx * k, h: ny * k }; if (p.v === 'w') g.field(L.vort(), nx, ny, r, { map: 'div', lo: -0.022, hi: 0.022 }); else { const a = L.w; for (let i = 0; i < L.n; i++) a[i] = hypot(L.ux[i], L.uy[i]); g.field(a, nx, ny, r, { map: 'seq', lo: 0, hi: 0.17 }); } for (let j = 0; j < ny; j++) for (let i = 0, a = -1; i <= nx; i++) { const S = i < nx && L.S[j * nx + i]; if (S && a < 0) a = i; if (!S && a >= 0) { g.re(r.x + a * k, r.y + (ny - 1 - j) * k, (i - a) * k + 0.5, k + 0.6, 'ink'); a = -1; } } g.re(r.x, r.y, r.w, r.h, null, 'line', 1);
      const h = s.h, W = g.plot(B, { x: [0, 600], y: [-0.9, 0.9], xt: [], xl: '최근 기록(오른쪽이 현재)', yl: '옆 방향 힘의 계수 C_L' }); W.cv(h.map((v, i) => [600 - h.length + i, v]), 's2', 2);
    },
    read(s, p) { const q = this.St(s), c = s.L.fx / (0.5 * 0.01 * this.D); return [['레이놀즈수', fx(p.Re, 0)], ['스트로할 수(측정)', q ? fx(q, 3) : s.n < 3600 ? '측정 준비 중' : '주기적 진동 없음'], ['저항 계수 C_D', fx(c, 2)]]; } },
  q: [['레이놀즈수를 30에서 천천히 올리면 어느 부근에서 옆 방향 힘이 진동하기 시작하는가?', '원기둥에서는 약 47 부근으로 알려져 있다. 화면의 격자는 좁고 거칠어 조금 다를 수 있으며, 변화가 자라는 데 시간이 걸린다.'], ['같은 레이놀즈수에서 유선형 물체의 저항이 작은 이유는 무엇인가?', '뒤쪽에서 흐름이 떨어져 나가지 않아 낮은 압력의 후류가 거의 생기지 않기 때문이다. 다만 이 정도의 낮은 레이놀즈수에서는 표면 마찰의 비중이 커서 차이가 크지 않다.']],
  x: R`## 직관
느린 흐름은 물체를 감싸 돌아 뒤에서 다시 만난다. 빨라지면 표면을 따라가지 못하고 떨어져 나와 소용돌이가 되고, 한쪽이 커지면 반대쪽이 자랄 차례가 되어 좌우로 번갈아 떨어진다. 깃발과 전깃줄이 흔들리는 이유다.
## 나비에–스토크스 방정식
$$\rho\left(\frac{\partial\vec u}{\partial t}+\vec u\cdot\nabla\vec u\right)=-\nabla p+\eta\nabla^2\vec u,\qquad \nabla\cdot\vec u=0$$
왼쪽은 단위 부피당 $ma$, 오른쪽은 압력과 점성에 의한 힘이다. $U$, $D$로 무차원화하면 계수는 $1/Re$ 하나만 남는다.
$$Re=\frac{\rho UD}{\eta}$$
모양이 같고 $Re$가 같으면 크기와 유체가 달라도 흐름의 모양이 같다. 풍동 실험의 근거다.
## 대칭 깨짐
방정식과 경계 조건은 위아래 대칭이지만, 임계 $Re$를 넘으면 대칭인 해가 불안정해지고 진동하는 해가 나타난다(호프 분기). 소용돌이가 떨어지는 진동수는 스트로할 수 $St=fD/U$로 나타내며, 원기둥에서는 $Re\sim10^2$–$10^5$의 넓은 범위에서 약 0.2다.`,
  lim: '2차원 흐름이다. 실제 원기둥의 후류는 $Re\\approx190$ 부근부터 3차원으로 변한다. 계산 영역이 좁아 막힘 효과로 스트로할 수와 저항이 넓은 흐름의 값보다 크게 나온다.', next: ['turbulence', 'double-pendulum'],
  terms: [['소용돌이도', 'vorticity', '유체 입자가 국소적으로 회전하는 정도. $\\vec\\omega=\\nabla\\times\\vec u$'], ['경계층', 'boundary layer', '표면 근처에서 속도가 급하게 변하는 얇은 층.'], ['박리', 'flow separation', '경계층이 표면에서 떨어져 나가는 현상.'], ['스트로할 수', 'Strouhal number', '소용돌이가 떨어지는 진동수를 무차원화한 값 $fD/U$.']],
  how: '180×72 격자의 격자 볼츠만 방법(D2Q9, 두 완화시간)을 쓴다. 물체 지름이 격자 12칸이므로 정성적 관찰에 알맞은 해상도다.' },

{ id: 'double-pendulum', t: '이중진자와 카오스', en: 'double pendulum and chaos', lv: 3, ib: [],
  s: '처음 각도가 거의 같은 두 이중진자를 동시에 놓아, 결정론적인 방정식에서도 예측이 불가능해지는 과정을 잰다.',
  sim: { ar: [1.12, 0.58], re: true, p: { a: ['위쪽 각도', '°', 0, 180, 1, 120], b: ['아래쪽 각도', '°', -180, 180, 1, 130], e: ['처음 각도 차이', 'rad', -8, -1, 1, -4, { fmt: (v) => `10^{−${-v}}` }] }, pre: [['작은 진폭', { a: 15, b: 15, e: -4 }], ['카오스', { a: 120, b: 130, e: -4 }]],
    init(p) { const e = 10 ** p.e, y = [p.a * DEG, p.b * DEG, 0, 0]; return { y, z: [y[0] + e, y[1], 0, 0], E: dpE(y), tr: [], h: [], e, ly: null }; },
    step(s, p, dt) { const n = Math.ceil(dt / 0.0012), h = dt / n; for (let i = 0; i < n; i++) { s.y = rk4(s.y, (u) => dpF(u), h); s.z = rk4(s.z, (u) => dpF(u), h); } s.tr.push([sin(s.y[0]) + sin(s.y[1]), -cos(s.y[0]) - cos(s.y[1])]); if (s.tr.length > 260) s.tr.shift(); const w = (x) => mod(x + PI, TAU) - PI, d = hypot(w(s.y[0] - s.z[0]), w(s.y[1] - s.z[1]), (s.y[2] - s.z[2]) / 3, (s.y[3] - s.z[3]) / 3); s.h.push([s.t, log10(d + 1e-16)]); if (s.h.length > 2400) s.h.shift(); if (s.ly == null && d > 0.3 && s.t > 0.5) s.ly = [log(d / s.e) / s.t, s.t]; },
    draw(g, s, p) { const [A, B] = g.split(0.6), V = g.view(A, [-2.15, 2.15], [-2.15, 2.15]), D = (y, c, w) => { const a = [sin(y[0]), -cos(y[0])], b = [a[0] + sin(y[1]), a[1] - cos(y[1])]; g.ln(V.X(0), V.Y(0), V.X(a[0]), V.Y(a[1]), c, w); g.ln(V.X(a[0]), V.Y(a[1]), V.X(b[0]), V.Y(b[1]), c, w); g.ci(V.X(a[0]), V.Y(a[1]), 8, c, 'stage', 1.5); g.ci(V.X(b[0]), V.Y(b[1]), 8, c, 'stage', 1.5); }; for (let i = 1; i < s.tr.length; i++) g.ln(V.X(s.tr[i - 1][0]), V.Y(s.tr[i - 1][1]), V.X(s.tr[i][0]), V.Y(s.tr[i][1]), `s1/${floor((60 * i) / s.tr.length)}`, 1.8); g.ci(V.X(0), V.Y(0), 4, 'ink'); D(s.z, 's2', 2.5); D(s.y, 's1', 2.5); const T = max(20, s.t), W = g.plot(B, { x: [T - 20 < 0 ? 0 : 0, T], y: [-9, 1.5], yt: [[-8, '10^{−8}'], [-6, '10^{−6}'], [-4, '10^{−4}'], [-2, '10^{−2}'], [0, '1']], xl: '시간 (s)', yl: '두 진자 상태의 거리' }); W.cv(s.h, 's3', 2); },
    read: (s) => [['경과 시간', fx(s.t, 1) + ' s'], ['예측이 무너진 시각', s.ly ? fx(s.ly[1], 1) + ' s' : '아직 유지'], ['지수적 증가율(추정)', s.ly ? fx(s.ly[0], 2) + ' s^{−1}' : '–'], ['에너지의 수치 오차', sig(abs(dpE(s.y) - s.E), 1) + ' J']] },
  q: [['처음 차이를 10⁻⁴에서 10⁻⁸로 만 배 줄이면 예측 가능한 시간도 만 배 늘어나는가?', '아니다. 차이가 지수적으로 커지므로 예측 시간은 로그적으로만 늘어난다. 직접 비교하면 몇 배에 그친다.'], ['작은 진폭에서는 두 진자가 왜 갈라지지 않는가?', '방정식이 거의 선형이 되어 두 정규 진동의 합으로 움직이기 때문이다. 이웃한 궤도의 거리가 지수적으로 커지지 않는다.']],
  x: R`## 직관
운동방정식에는 우연이 없다. 처음 상태를 정확히 알면 미래도 정해진다. 그러나 실제로는 유한한 정밀도로만 알 수 있고, 그 작은 오차가 매 순간 일정한 비율로 커진다.
## 방정식
길이와 질량이 1인 경우 라그랑지언은
$$\begin{aligned}L=&\ \dot\theta_1^2+\tfrac12\dot\theta_2^2+\dot\theta_1\dot\theta_2\cos(\theta_1-\theta_2)\\&+g(2\cos\theta_1+\cos\theta_2)\end{aligned}$$
이다. 오일러–라그랑주 방정식 두 개는 $\cos(\theta_1-\theta_2)$로 얽힌 비선형 연립방정식이며 초등함수로 된 일반해가 없다.
## 리아푸노프 지수
$$|\delta(t)|\approx|\delta_0|\,e^{\lambda t},\qquad t_\text{예측}\approx\frac1\lambda\ln\frac{\Delta}{\delta_0}$$
$\lambda>0$이면 카오스다. 측정 정밀도를 10배 높여도 예측 시간은 $\ln10/\lambda$만큼만 늘어난다. 로그 눈금에서 거의 직선으로 올라가는 구간의 기울기가 $\lambda$다.
## 무작위와의 차이
카오스는 결정론적이며, 에너지 보존 같은 제약을 정확히 따른다. 개별 궤도는 예측할 수 없어도 통계적 성질은 예측할 수 있다.`,
  lim: '막대의 질량과 마찰이 없는 이상적인 경우다. 수치 적분 자체도 오차를 만들므로 긴 시간 뒤의 개별 궤도는 정확한 해가 아니다. 다만 근처에 있는 어떤 참 궤도와 비슷하다고 본다(그림자 정리의 취지).', next: ['standard-map', 'turbulence'],
  terms: [['카오스', 'chaos', '결정론적이지만 초기 조건에 지수적으로 민감한 운동.'], ['리아푸노프 지수', 'Lyapunov exponent', '이웃한 궤도의 거리가 커지는 평균 지수율.'], ['정규 진동', 'normal mode', '모든 부분이 같은 진동수로 움직이는 기본 진동.'], ['초기 조건 민감성', 'sensitive dependence on initial conditions', '작은 차이가 시간에 따라 급격히 커지는 성질.']],
  how: '간격 약 1.2 ms의 4차 룽게–쿠타법을 쓴다. 증가율은 두 진자의 거리가 0.3에 이를 때까지의 평균이다.' },

{ id: 'turbulence', t: '2차원 난류와 에너지 스펙트럼', en: 'two-dimensional turbulence', lv: 4, ib: [],
  s: '무질서한 작은 소용돌이들이 스스로 합쳐져 커지는 과정을 보고, 에너지가 큰 규모로 이동하는 역캐스케이드를 스펙트럼에서 확인한다.',
  sim: { tap: true, ar: [1.2, 0.56], re: ['nu', 'k'], hint: '소용돌이 그림을 누르면 그 자리에 소용돌이를 더한다.', p: { k: ['처음 소용돌이의 파수', '', 4, 16, 1, 10], nu: ['점성 ν', '', 1, 20, 1, 4, { fmt: (v) => `${v}×10^{−4}` }] },
    init(p) { const T = new Turb(128, p.nu * 1e-4, 7 + p.k, p.k), a = T.stat(); return { T, a, b: a, w: T.real(), S0: T.spec(), sg: 1, tt: 0 }; }, step(s, p, dt) { const T = s.T; for (let i = 0; i < 3; i++) s.tt += T.step(); s.c = (s.c || 0) + 1; s.w = T.real(); if (s.c % 6 === 0) { s.b = T.stat(); } },
    drag(s, p, x, y, ph) { if (ph || !s.r) return false; const r = s.r, i = ((x - r.x) / r.w) * 128, j = (1 - (y - r.y) / r.h) * 128; if (i < 0 || j < 0 || i > 128 || j > 128) return false; s.T.add(i, j, 14 * (s.sg *= -1)); s.w = s.T.real(); },
    draw(g, s, p) { const [A, B] = g.split(0.62), z = min(A.w, A.h), r = (s.r = { x: A.x + (A.w - z) / 2, y: A.y, w: z, h: z }); if (!s.F) s.F = new Float32Array(128 * 128); s.F.set(s.w); const m = sqrt(2 * s.b.Z) * 2.6; g.field(s.F, 128, 128, r, { map: 'div', lo: -m, hi: m }); g.re(r.x, r.y, z, z, null, 'line', 1); const S = s.T.spec(), l = (a) => Array.from(a).map((v, k) => [log10(k), log10(v + 1e-30)]).slice(1, 43), V = g.plot(B, { x: [0, 1.65], y: [-9, 0], xt: [[0, '1'], [log10(3), '3'], [1, '10'], [log10(30), '30']], yt: [[-8, '10^{−8}'], [-6, '10^{−6}'], [-4, '10^{−4}'], [-2, '10^{−2}'], [0, '1']], xl: '파수 k (작을수록 큰 규모)', yl: '에너지 스펙트럼 E(k)' }); V.cv(l(s.S0), 'sub', 1.4, [4, 4]); V.cv([[0.85, -2.1], [1.55, -4.2]], 's2', 1.6, [6, 4]); V.tx('k^{−3}', 1.2, -2.7, 'ink', 12, 'left', 'middle', 600); V.cv(l(S), 's1', 2.5); g.leg([['처음', 'sub', 1], ['현재', 's1']], V.b.x + V.b.w, V.b.y + 6, 'right'); },
    read(s) { return [['경과 시간', fx(s.tt, 1)], ['운동 에너지', fx((s.b.E / s.a.E) * 100, 1) + '%'], ['엔스트로피', fx((s.b.Z / s.a.Z) * 100, 1) + '%'], ['평균 파수 √(Z/E)', fx(sqrt(s.b.Z / s.b.E), 1)]]; } },
  q: [['시간이 지나면 운동 에너지와 엔스트로피 중 어느 쪽이 훨씬 빨리 줄어드는가?', '엔스트로피다. 작은 규모로 옮겨 가 점성으로 사라지지만, 에너지는 큰 규모로 옮겨 가 점성의 영향을 거의 받지 않는다.'], ['부호가 같은 두 소용돌이가 가까워지면 어떻게 되는가?', '서로를 돌다가 하나로 합쳐진다. 부호가 반대면 쌍을 이루어 직선으로 함께 움직인다.']],
  x: R`## 직관
커피를 저으면 큰 소용돌이가 작은 소용돌이로 부서지며 사라진다. 그런데 흐름이 평면에 갇히면 반대로 작은 소용돌이가 합쳐져 커진다. 목성의 띠와 대적점처럼 큰 구조가 유지되는 배경에 이런 2차원적 성질이 있다고 본다.
## 방정식
2차원에서 소용돌이도 $\omega$는 스칼라이고 소용돌이 늘어남 항이 사라진다.
$$\frac{\partial\omega}{\partial t}+\vec u\cdot\nabla\omega=\nu\nabla^2\omega,\qquad \nabla^2\psi=-\omega,\quad \vec u=(\partial_y\psi,-\partial_x\psi)$$
## 두 개의 보존량
$\nu\to0$이면 에너지 $E=\frac12\langle u^2\rangle$과 엔스트로피 $Z=\frac12\langle\omega^2\rangle$이 모두 보존된다. 스펙트럼으로 쓰면
$$E=\int E(k)\,dk,\qquad Z=\int k^2E(k)\,dk$$
이다. 중간 파수의 에너지가 양쪽으로 퍼질 때 두 값을 모두 유지하려면 에너지는 주로 작은 $k$로, 엔스트로피는 큰 $k$로 가야 한다(피에르토프트의 논증).
## 스케일링
차원 분석으로 크레이치난은 강제가 있는 정상 상태에서 역캐스케이드 구간 $E(k)\propto\epsilon^{2/3}k^{-5/3}$, 엔스트로피 캐스케이드 구간 $E(k)\propto\eta^{2/3}k^{-3}$을 얻었다. 3차원에서는 에너지가 작은 규모로 가며 콜모고로프의 $k^{-5/3}$이 나타난다.`,
  lim: '외부에서 에너지를 넣지 않는 감쇠 난류이고 해상도가 128²이므로 관성 영역이 짧다. 따라서 기울기가 −3과 정확히 맞지 않으며, 결맞은 소용돌이가 생기면 더 가팔라지는 경향이 있다. 3차원 나비에–스토크스 방정식의 매끄러운 해가 항상 존재하는지는 아직 증명되지 않았다.', next: ['ising', 'soliton'],
  terms: [['엔스트로피', 'enstrophy', '소용돌이도 제곱의 평균의 절반. 점성 소산률을 정한다.'], ['역캐스케이드', 'inverse cascade', '에너지가 작은 규모에서 큰 규모로 옮겨 가는 현상.'], ['관성 영역', 'inertial range', '에너지 주입과 점성 소산이 모두 무시되는 중간 규모의 구간.'], ['에너지 스펙트럼', 'energy spectrum', '운동 에너지가 파수별로 분포하는 정도.']],
  how: '128×128 의사스펙트럼법, 2/3 앨리어싱 제거, 3차 애덤스–배시포스 시간 적분과 점성 적분인자를 쓴다. 영역은 주기적이다.' },
];

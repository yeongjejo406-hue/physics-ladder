import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, fx, sig, mod, exp, log, log10, floor, ceil, round, atan2, atan, asinh, RNG, fft2 } from '../core/util.js';
import { spectrum } from '../core/cmb.js';
const R = String.raw;
// 변형 베셀 함수 (애브라모위츠–스테건의 다항식 근사)
const pol = (t, c) => c.reduceRight((a, b) => a * t + b, 0);
const I0 = (x) => { if (x < 3.75) return pol((x / 3.75) ** 2, [1, 3.5156229, 3.0899424, 1.2067492, 0.2659732, 0.0360768, 0.0045813]); return (exp(x) / sqrt(x)) * pol(3.75 / x, [0.39894228, 0.01328592, 0.00225319, -0.00157565, 0.00916281, -0.02057706, 0.02635537, -0.01647633, 0.00392377]); };
const I1 = (x) => { if (x < 3.75) return x * pol((x / 3.75) ** 2, [0.5, 0.87890594, 0.51498869, 0.15084934, 0.02658733, 0.00301532, 0.00032411]); return (exp(x) / sqrt(x)) * pol(3.75 / x, [0.39894228, -0.03988024, -0.00362018, 0.00163801, -0.01031555, 0.02282967, -0.02895312, 0.01787654, -0.00420059]); };
const K0 = (x) => (x <= 2 ? -log(x / 2) * I0(x) + pol((x * x) / 4, [-0.57721566, 0.4227842, 0.23069756, 0.0348859, 0.00262698, 0.0001075, 0.0000074]) : (exp(-x) / sqrt(x)) * pol(2 / x, [1.25331414, -0.07832358, 0.02189568, -0.01062446, 0.00587872, -0.0025154, 0.00053208]));
const K1 = (x) => (x <= 2 ? log(x / 2) * I1(x) + (1 / x) * pol((x * x) / 4, [1, 0.15443144, -0.67278579, -0.18156897, -0.01919402, -0.00110404, -0.00004686]) : (exp(-x) / sqrt(x)) * pol(2 / x, [1.25331414, 0.23498619, -0.0365562, 0.01504268, -0.00780353, 0.00325614, -0.00068245]));
const GG = 43009.1, A0 = 3703; // kpc (km/s)²/10¹⁰M☉, (km/s)²/kpc
export const rot = (r, p) => { r = max(r, 1e-3); const y = r / (2 * p.a), b = (GG * p.b * r) / (r + 0.5) ** 2, d = ((2 * GG * p.d) / p.a) * y * y * (y > 30 ? 1 / (4 * y ** 3) : I0(y) * K0(y) - I1(y) * K1(y)), h = p.k === 'h' ? p.v * p.v * (1 - (p.c / r) * atan(r / p.c)) : 0, n = b + d; let t = n + h; if (p.k === 'm') { const g = n / r; t = r * (g / 2 + sqrt((g * g) / 4 + g * A0)); } return { b: sqrt(b), d: sqrt(max(0, d)), h: sqrt(h), n: sqrt(n), t: sqrt(t) }; };
// 백색 왜성: 완전히 축퇴한 전자 기체. y = √(1+x²), 길이는 km, 질량은 태양 질량
const WA = 6.00233e21, WB = 9.7394e8, GN = 6.6743e-11, MS = 1.98841e30;
export const wd = (xc, mu, prof) => { const B = WB * mu, c1 = (GN * B) / (8 * WA), y0 = sqrt(1 + xc * xc), L = sqrt((8 * WA) / (4 * PI * GN * B * B)), h = (L * 0.02) / max(0.3, xc ** 0.55 + 0.25), f = (r, m, y) => [4 * PI * r * r * B * max(0, y * y - 1) ** 1.5, -c1 * m / (r * r)]; let r = h * 0.01, m = (4 / 3) * PI * r ** 3 * B * xc ** 3, y = y0; const P = prof ? [[0, xc ** 3]] : null; for (let i = 0; i < 20000; i++) { const a = f(r, m, y), b = f(r + h / 2, m + (h / 2) * a[0], y + (h / 2) * a[1]), c = f(r + h / 2, m + (h / 2) * b[0], y + (h / 2) * b[1]), d = f(r + h, m + h * c[0], y + h * c[1]), y1 = y + (h / 6) * (a[1] + 2 * b[1] + 2 * c[1] + d[1]), m1 = m + (h / 6) * (a[0] + 2 * b[0] + 2 * c[0] + d[0]); if (y1 <= 1) { const q = (y - 1) / (y - y1); r += h * q; m += (m1 - m) * q; if (P) P.push([r / 1e3, 0]); break; } r += h; m = m1; y = y1; if (P && i % 3 === 0) P.push([r / 1e3, (y * y - 1) ** 1.5]); } return { M: m / MS, R: r / 1e3, P }; };
const FAM = {}; export const fam = (mu) => (FAM[mu] ??= range(70, (i) => { const x = 10 ** (-0.85 + (2.75 * i) / 69); const q = wd(x, mu); return [q.M, q.R, x]; }));
export const mch = (mu) => 5.836 / (mu * mu);
export const wdAt = (M, mu) => { const F = fam(mu); if (M >= F.at(-1)[0]) return null; let i = F.findIndex((q) => q[0] > M); i = max(1, i); const [a, b] = [F[i - 1], F[i]], t = (log(M) - log(a[0])) / (log(b[0]) - log(a[0])); return { R: exp(log(a[1]) + (log(b[1]) - log(a[1])) * t), x: exp(log(a[2]) + (log(b[2]) - log(a[2])) * t) }; };
// 우주 거대 구조: 2차원 입자–격자 계산. 길이 Mpc/h, 시간 변수는 척도 인자 a
export const T0k = (k, G) => { const q = k / G; return (log(1 + 2.34 * q) / (2.34 * q)) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25; };
export class PM {
  constructor(kind, Om, s8, N = 128, L = 100, seed = 4, amp = 1) {
    Object.assign(this, { N, L, Om, a: 0.02, n: 0 }); this.E = (a) => sqrt(Om / a ** 3 + 1 - Om); const M = 400; this.g = []; let I = 0; for (let i = 0; i <= M; i++) { const a = max(1e-6, i / M); if (i) { const q = (i - 0.5) / M; I += 1 / M / (q * this.E(q)) ** 3; } this.g.push(this.E(a) * I); } const D1 = this.g[M]; this.D = (a) => { const u = clamp(a, 0, 1) * M, i = min(M - 1, floor(u)); return (this.g[i] + (this.g[i + 1] - this.g[i]) * (u - i)) / D1; }; const small = (a) => this.D(0.05) * (a / 0.05); this.D0 = (a) => (a < 0.05 ? small(a) : this.D(a));
    const T = (k) => T0k(k, 0.21) * (kind === 'h' ? exp(-((k / 0.32) ** 2) / 2) : 1); let S = 0; for (let i = 0; i < 400; i++) { const k = 10 ** (-3 + (5 * (i + 0.5)) / 400), x = 8 * k, W = (3 * (sin(x) - x * cos(x))) / x ** 3; S += k ** 3.965 * T0k(k, 0.21) ** 2 * W * W * ((5 / 400) * Math.LN10); } this.dl = (k) => ((s8 * s8) / S) * k ** 3.965 * T(k) ** 2 * amp * amp;
    const r = new RNG(seed), n2 = N * N, re = new Float64Array(n2), im = new Float64Array(n2); for (let i = 0; i < n2; i++) re[i] = r.n(); fft2(re, im, N); const f = TAU / L, D = this.D0(this.a), X = [new Float64Array(n2), new Float64Array(n2)], Y = [new Float64Array(n2), new Float64Array(n2)]; this.kf = f;
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const q = j * N + i, kx = (i <= N / 2 ? i : i - N) * f, ky = (j <= N / 2 ? j : j - N) * f, k = hypot(kx, ky); if (!k || i === N / 2 || j === N / 2) continue; const s = sqrt((TAU * this.dl(k)) / (k * k)) * (N / L) * D, dr = re[q] * s, di = im[q] * s, gx = kx / (k * k), gy = ky / (k * k); X[0][q] = -di * gx; X[1][q] = dr * gx; Y[0][q] = -di * gy; Y[1][q] = dr * gy; }
    fft2(X[0], X[1], N, true); fft2(Y[0], Y[1], N, true); const a = this.a, h = L / N, fD = (this.D0(a * 1.01) - this.D0(a * 0.99)) / (0.02 * a) / D, c = a ** 3 * this.E(a) * fD; this.x = new Float64Array(n2); this.y = new Float64Array(n2); this.u = new Float64Array(n2); this.v = new Float64Array(n2); for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const q = j * N + i; this.x[q] = mod((i + 0.5) * h + X[0][q], L); this.y[q] = mod((j + 0.5) * h + Y[0][q], L); this.u[q] = c * X[0][q]; this.v[q] = c * Y[0][q]; }
    this.d = new Float64Array(n2); this.re = re; this.im = im; this.force();
  }
  dep() { const { N, L, d, x, y } = this, s = N / L; d.fill(0); for (let p = 0; p < x.length; p++) { const X = x[p] * s, Y = y[p] * s, i = floor(X), j = floor(Y), a = X - i, b = Y - j, i0 = i % N, i1 = (i + 1) % N, j0 = (j % N) * N, j1 = ((j + 1) % N) * N; d[j0 + i0] += (1 - a) * (1 - b); d[j0 + i1] += a * (1 - b); d[j1 + i0] += (1 - a) * b; d[j1 + i1] += a * b; } }
  force() { // 푸아송 방정식을 풀고 퍼텐셜의 기울기(실수부 x, 허수부 y)를 한 번의 역변환으로 얻는다. 입자를 나누어 담으며 흐려진 만큼 되돌리고 격자 크기의 떨림은 자른다
    this.dep(); const { N, L, d, re, im } = this, f = TAU / L; for (let i = 0; i < N * N; i++) { re[i] = d[i] - 1; im[i] = 0; } fft2(re, im, N); this.pk = new Float64Array(N); this.pc = new Float64Array(N); const S = (i) => { const m = i <= N / 2 ? i : N - i, x = (PI * m) / N; return m ? (sin(x) / x) ** 2 : 1; }, kc = 0.8 * (N / 2) * f;
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const q = j * N + i, kx = (i <= N / 2 ? i : i - N) * f, ky = (j <= N / 2 ? j : j - N) * f, k2 = kx * kx + ky * ky, b = round(sqrt(k2) / f), w = 1 / (S(i) * S(j)); if (b < N) { this.pk[b] += (re[q] ** 2 + im[q] ** 2) * w * w; this.pc[b]++; } if (!k2 || i === N / 2 || j === N / 2) { re[q] = im[q] = 0; continue; } const m = ((-w * w) / k2) * exp(-((k2 / kc / kc) ** 2)), pr = re[q] * m, pi = im[q] * m; re[q] = -pi * kx - pr * ky; im[q] = pr * kx - pi * ky; } fft2(re, im, N, true); }
  kick(da, a) { const { N, L, re, im, x, y, u, v } = this, s = N / L, c = (-1.5 * this.Om * da) / (a * a * this.E(a)); for (let p = 0; p < x.length; p++) { const X = x[p] * s, Y = y[p] * s, i = floor(X), j = floor(Y), a1 = X - i, b = Y - j, i0 = i % N, i1 = (i + 1) % N, j0 = (j % N) * N, j1 = ((j + 1) % N) * N, w0 = (1 - a1) * (1 - b), w1 = a1 * (1 - b), w2 = (1 - a1) * b, w3 = a1 * b; u[p] += c * (re[j0 + i0] * w0 + re[j0 + i1] * w1 + re[j1 + i0] * w2 + re[j1 + i1] * w3); v[p] += c * (im[j0 + i0] * w0 + im[j0 + i1] * w1 + im[j1 + i0] * w2 + im[j1 + i1] * w3); } }
  step(q = 1.028) { const { L, x, y, u, v } = this, a = this.a, a1 = min(1, a * q), am = sqrt(a * a1), da = a1 - a; this.kick(am - a, sqrt(a * am)); const c = da / (am ** 3 * this.E(am)); for (let p = 0; p < x.length; p++) { let X = x[p] + c * u[p], Y = y[p] + c * v[p]; x[p] = X < 0 ? X + L : X >= L ? X - L : X; y[p] = Y < 0 ? Y + L : Y >= L ? Y - L : Y; } this.force(); this.kick(a1 - am, sqrt(am * a1)); this.a = a1; this.n++; }
  delta2(b) { const k = b * this.kf; return this.pc[b] ? ((k * k) / TAU) * (this.pk[b] / this.pc[b]) * (this.L * this.L) / this.N ** 4 : 0; }
}
// 우주배경복사의 결과 보관
let REF = null, LAST = null, NOISE = null; const PL = { b: 0.0224, c: 0.12, k: 0, n: 0.965 }, toP = (p) => ({ wb: p.b, wc: p.c, h: 0.674, Ok: p.k, ns: p.n, As: 2.1e-9, tr: 0.054 }), isPL = (p) => Object.keys(PL).every((k) => abs(PL[k] - p[k]) < 1e-9);
export const spline = (x, y) => { const n = x.length, m = new Float64Array(n), u = new Float64Array(n); for (let i = 1; i < n - 1; i++) { const s = (x[i] - x[i - 1]) / (x[i + 1] - x[i - 1]), p = s * m[i - 1] + 2; m[i] = (s - 1) / p; u[i] = ((6 * ((y[i + 1] - y[i]) / (x[i + 1] - x[i]) - (y[i] - y[i - 1]) / (x[i] - x[i - 1]))) / (x[i + 1] - x[i - 1]) - s * u[i - 1]) / p; } for (let i = n - 2; i >= 0; i--) m[i] = m[i] * m[i + 1] + u[i]; return (v) => { let a = 0, b = n - 1; while (b - a > 1) { const c = (a + b) >> 1; if (x[c] > v) b = c; else a = c; } const h = x[b] - x[a], A = (x[b] - v) / h, B = 1 - A; return A * y[a] + B * y[b] + (((A ** 3 - A) * m[a] + (B ** 3 - B) * m[b]) * h * h) / 6; }; };
const NS = 128, FOV = 20;
export const finish = (r) => { const f = spline(r.l, r.D), P = []; for (let l = 60; l < 1390; l++) { const a = f(l - 1), b = f(l), c = f(l + 1); if (b > a && b >= c) P.push([l, b, 1]); else if (b < a && b <= c) P.push([l, b, 0]); } if (!NOISE) { const g = new RNG(17), re = new Float64Array(NS * NS), im = new Float64Array(NS * NS); for (let i = 0; i < NS * NS; i++) re[i] = g.n(); fft2(re, im, NS); NOISE = [re, im]; } const re = new Float64Array(NS * NS), im = new Float64Array(NS * NS), L = FOV * DEG, k0 = TAU / L; for (let j = 0; j < NS; j++) for (let i = 0; i < NS; i++) { const l = hypot(i <= NS / 2 ? i : i - NS, j <= NS / 2 ? j : j - NS) * k0; if (l < 2 || l > 1398) continue; const s = sqrt(max(0, (f(l) * TAU) / (l * (l + 1)))) * (NS / L), q = j * NS + i; re[q] = NOISE[0][q] * s; im[q] = NOISE[1][q] * s; } fft2(re, im, NS, true); let v = 0; for (const x of re) v += x * x; return { r, f, P, map: re, rms: sqrt(v / re.length), top: max(...r.D) }; };
const PLK = [[220.6, 5733], [416.3, 1713], [538.1, 2586], [675.5, 1799], [809.8, 2518]];
const L0 = [
{ id: 'rotation-curve', t: '은하의 회전 곡선과 암흑 물질', en: 'galaxy rotation curve and dark matter', lv: 3, ib: [],
  s: '별과 기체의 질량만으로 계산한 은하의 회전 속도를 관측되는 평평한 곡선과 비교하고, 암흑 물질과 수정된 중력이라는 두 설명을 시험한다.',
  sim: { ar: [1.3, 0.56], p: { k: ['모형', { n: '보이는 물질만', h: '암흑 물질 헤일로', m: '수정된 중력(MOND)' }, 'h'], b: ['팽대부의 질량', '×10^{10} M_☉', 0, 3, 0.1, 0.9], d: ['원반의 질량', '×10^{10} M_☉', 1, 12, 0.1, 5.5], a: ['원반의 눈금 길이', 'kpc', 1.5, 6, 0.1, 2.6], v: ['헤일로의 속도 V_∞', 'km/s', 50, 300, 5, 200, { if: (p) => p.k === 'h' }], c: ['헤일로의 핵 반지름', 'kpc', 1, 20, 0.5, 5, { if: (p) => p.k === 'h' }] }, pre: [['보이는 물질만', { k: 'n' }], ['암흑 물질 헤일로', { k: 'h', v: 200, c: 5 }], ['수정된 중력', { k: 'm' }], ['작고 어두운 은하', { k: 'h', b: 0, d: 1, a: 3, v: 120, c: 6 }]], init: () => { const r = new RNG(5), S = range(900, () => { const q = -2.8 * (log(1 - r.u()) + log(1 - r.u())); return [min(q, 24), r.u() * TAU, 0.5 + r.u()]; }), K = range(60, (i) => [0.6 + (i * 23) / 59, PI / 2]); return { S, K }; }, step(s, p, dt) { const T = dt * 38; for (const A of [s.S, s.K]) for (const q of A) q[1] += ((rot(q[0], p).t / q[0]) * 1.02271e-3 * T); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.48, 0.52], 16) : g.cols(g.R, [0.42, 0.58], 28), V = g.view(A, [-24, 24], [-24, 24]), S = V.sx, X = V.X(0), Y = V.Y(0); g.clip(A, () => { g.re(A.x, A.y, A.w, A.h, '#06080c'); if (p.k === 'h') { const q = g.c.createRadialGradient(X, Y, 0, X, Y, 24 * S); q.addColorStop(0, `rgba(140,110,230,${0.42 * clamp(p.v / 200, 0, 1.3)})`); q.addColorStop(1, 'rgba(140,110,230,0.03)'); g.c.fillStyle = q; g.c.beginPath(); g.c.arc(X, Y, 24 * S, 0, TAU); g.c.fill(); } for (const [r, a, z] of s.S) g.ci(X + r * S * cos(a), Y - r * S * sin(a), z, r < 2 ? '#ffdc9ecc' : '#bcd4f5cc'); g.pl(s.K.map(([r, a]) => [X + r * S * cos(a), Y - r * S * sin(a)]), 's2', 2.2); g.ln(A.x + 10, A.y + A.h - 12, A.x + 10 + 10 * S, A.y + A.h - 12, '#ffffff', 1.6); g.tx('10 kpc', A.x + 14 + 10 * S, A.y + A.h - 12, '#ffffff', 11.5); });
      const W = g.plot(B, { x: [0, 40], y: [0, 330], xl: '중심에서의 거리 (kpc)', yl: '회전 속도 (km/s)' }); W.cl(() => g.re(W.X(5), W.Y(240), W.X(40) - W.X(5), W.Y(200) - W.Y(240), 's4/22')); W.tx('평평한 곡선', 39.4, 251, 'ink', 11.5, 'right'); W.fn((r) => rot(r, p).b, 's5', 1.5, [5, 4]); W.fn((r) => rot(r, p).d, 's3', 1.5, [5, 4]); if (p.k === 'h') W.fn((r) => rot(r, p).h, 's7', 1.5, [5, 4]); if (p.k === 'm') W.fn((r) => rot(r, p).n, 's8', 1.5, [5, 4]); W.fn((r) => rot(r, p).t, 's1', 3); g.leg([['전체', 's1'], ['팽대부', 's5', true], ['원반', 's3', true], ...(p.k === 'h' ? [['헤일로', 's7', true]] : p.k === 'm' ? [['뉴턴', 's8', true]] : [])], W.b.x + W.b.w, W.b.y - 11, 'right');
    },
    read(s, p) { const a = rot(8, p).t, b = rot(30, p), Mv = (b.n ** 2 * 30) / GG, Mt = (b.t ** 2 * 30) / GG; return [['8 kpc에서의 속도', fx(a, 0) + ' km/s'], ['30 kpc에서의 속도', fx(b.t, 0) + ' km/s'], ['30 kpc 안: 뉴턴 중력에 필요한 질량', fx(Mt, 1) + '×10^{10} M_☉'], ['보이는 물질의 비율', fx((Mv / Mt) * 100, 0) + '%', p.k !== 'n' ? 'warn' : null]]; } },
  q: [['별빛이 거의 없는 은하의 바깥쪽에서 회전 속도는 거리에 따라 어떻게 되어야 하는가?', '보이는 물질만 있다면 태양계의 행성처럼 $1/\\sqrt r$에 비례해 줄어야 한다. 실제로는 관측할 수 있는 가장 먼 곳까지 거의 일정하다.'], ['회전 속도가 일정하려면 반지름 안쪽의 질량은 반지름에 따라 어떻게 늘어야 하는가?', '$M(r)=v^2r/G$이므로 반지름에 비례해 늘어야 한다. 밀도로 바꾸면 $1/r^2$에 비례하는 넓게 퍼진 물질이다. 별의 분포는 지수 함수로 훨씬 빠르게 줄어든다.']],
  x: R`## 직관
회전목마를 탄 사람은 빨리 돌수록 손잡이를 더 세게 잡아야 한다. 은하 바깥의 기체가 도는 속력을 재면, 그것을 붙잡는 중력의 세기, 곧 안쪽에 있는 질량을 알 수 있다.
## 질량과 속도
원운동에서 중력이 구심력이므로 공 모양 분포라면
$$\frac{v^2}r=\frac{GM(r)}{r^2}\quad\Rightarrow\quad v=\sqrt{\frac{GM(r)}r}$$
이다. 납작한 원반은 식이 조금 다르다. 표면 밀도가 $\Sigma_0e^{-R/R_d}$인 원반에서는 $y=R/2R_d$로 두고
$$v^2=4\pi G\Sigma_0R_dy^2\left[I_0K_0-I_1K_1\right]$$
이다(프리먼, 1970). 속도는 $R\approx2.2R_d$에서 최대가 되고 그 뒤로 줄어든다.
## 관측
1970년대에 루빈과 포드의 가시광 관측, 중성 수소의 21 cm 전파 관측이 바깥쪽에서도 속도가 줄지 않는다는 것을 확립했다.
## 첫 번째 설명: 암흑 물질
빛을 내지 않는 물질이 둥근 헤일로를 이룬다고 본다. 여기서는 밀도가 $\rho_0/(1+r^2/r_c^2)$인 헤일로를 썼다.
$$v_h^2=V_\infty^2\left[1-\frac{r_c}r\arctan\frac r{r_c}\right]$$
## 두 번째 설명: 수정된 중력
가속도가 $a_0\approx1.2\times10^{-10}$ m/s²보다 작으면 뉴턴의 법칙이 달라진다고 본다(MOND). 이 극한에서 $v^4=GMa_0$이 되어 속도가 저절로 일정해지고, 은하의 밝기와 회전 속도 사이의 관계도 설명한다.
## 어느 쪽인가
회전 곡선만으로는 둘을 가르기 어렵다. 그러나 은하단의 질량, 충돌하는 은하단에서 기체와 중력 렌즈의 중심이 어긋나는 것, [[cmb|우주배경복사]]의 봉우리 높이, [[structure-formation|거대 구조의 성장]]은 암흑 물질로 한꺼번에 설명된다. 수정된 중력은 이 규모에서 추가 물질 없이 성공하지 못했다. 다만 암흑 물질 입자를 직접 검출한 실험은 아직 없다.`,
  lim: '특정 은하의 관측 자료가 아니라 우리은하와 비슷한 값을 넣은 모형이다. 노란 띠는 나선 은하에서 흔히 보이는 평평한 곡선의 모양을 나타낸 기준일 뿐이다. 막대와 나선팔, 기체의 압력은 무시했다. 별을 이은 주황색 선이 감기는 것에서 보듯, 나선팔은 늘 같은 별로 이루어진 구조일 수 없다.', next: ['structure-formation', 'cmb', 'geodesic'],
  terms: [['회전 곡선', 'rotation curve', '중심에서의 거리에 따른 회전 속도의 그래프.'], ['암흑 물질', 'dark matter', '빛과 거의 작용하지 않고 중력으로만 드러나는 물질.'], ['헤일로', 'halo', '은하를 둘러싼 넓은 암흑 물질의 분포.'], ['차등 회전', 'differential rotation', '거리에 따라 도는 각속도가 다른 회전.']],
  how: '왼쪽 그림에서 1초는 약 3800만 년이다. 주황색 선은 처음에 반지름 방향으로 늘어서 있던 별을 이은 것이다.' },

{ id: 'white-dwarf', t: '백색 왜성과 찬드라세카르 한계', en: 'white dwarf and Chandrasekhar limit', lv: 3, ib: [],
  s: '전자의 축퇴압이 중력과 맞서는 별을 만들고 질량을 늘려, 무거울수록 작아지다가 어느 질량에서 평형이 사라지는 것을 확인한다.',
  sim: { ar: [1.24, 0.56], p: { M: ['별의 질량', 'M_☉', 0.1, 1.55, 0.01, 0.6], u: ['성분', { c: '탄소·산소 (μ_e = 2)', f: '철 (μ_e = 2.15)' }, 'c'] }, pre: [['흔한 백색 왜성', { M: 0.6 }], ['시리우스 B', { M: 1.02 }], ['한계에 가까이', { M: 1.4 }], ['한계를 넘김', { M: 1.5 }]], mu: (p) => (p.u === 'f' ? 2.15 : 2), init: (p) => ({ R: 9000 }),
    step(s, p, dt) { const q = wdAt(p.M, p.u === 'f' ? 2.15 : 2), T = q ? q.R : 0; if (q) s.R += (T - s.R) * min(1, dt * 4); else s.R = max(40, s.R * exp(-dt * 1.5)); },
    E(R0, M, mu) { const V = (4 / 3) * PI * (R0 * 1e3) ** 3, x = ((M * MS) / V / (WB * mu)) ** (1 / 3) * 1.6, k = x < 0.02 ? 0.3 * x * x : (3 / (8 * x ** 3)) * (x * (1 + 2 * x * x) * sqrt(1 + x * x) - asinh(x)) - 1, xr = ((M * MS) / ((4 / 3) * PI * 1e9) / (WB * mu)) ** (1 / 3) * 1.6; return k - (0.75 * xr * (M / mch(mu)) ** (2 / 3)) / R0; },
    draw(g, s, p) {
      const mu = this.mu(p), q = wdAt(p.M, mu), [A, B, C] = g.nar ? (() => { const [a, b] = g.rows(g.R, [0.42, 0.58], 14), [x, y] = g.rows(b, [0.5, 0.5], 14); return [a, x, y]; })() : (() => { const [a, b] = g.cols(g.R, [0.42, 0.58], 28), [x, y] = g.rows(b, [0.52, 0.48], 16); return [a, x, y]; })(); const k = min(A.w / 44000, A.h / 27000), X = A.x + A.w * 0.62, Y = A.y + A.h * 0.52, Ex = X - (s.R + 6371 + 2600) * k, r = s.R * k; const G = g.c.createRadialGradient(X, Y, 0, X, Y, max(1, r)); G.addColorStop(0, '#ffffff'); G.addColorStop(0.75, '#cfe4ff'); G.addColorStop(1, '#7fb0ee'); g.c.fillStyle = G; g.c.beginPath(); g.c.arc(X, Y, max(1.5, r), 0, TAU); g.c.fill(); g.ci(X, Y, max(1.5, r), null, 'line', 1); g.ci(Ex, Y, 6371 * k, 's1/60', 's1', 1.6); g.tx('지구', Ex, Y, 'ink', 12, 'center', 'middle', 600); g.tx(q ? `${fx(p.M, 2)} M_☉` : '붕괴', X, Y + max(r, 20) + 15, 'ink', 12.5, 'center', 'middle', 600);
      const V = g.plot(B, { x: [0, 1.6], y: [0, 22000], xl: '질량 (M_☉)', yl: '반지름 (km)', ny: 4 }), F = fam(mu), c = F.find((f) => f[0] > 0.12), K = c[1] * c[0] ** (1 / 3); V.fn((m) => K / max(m, 0.02) ** (1 / 3), 's2', 1.6, [6, 4]); V.cv([...F.filter((f) => f[0] > 0.02).map((f) => [f[0], f[1]]), [mch(mu), 0]], 's1', 2.6); V.vl(mch(mu), 's8'); if (q) V.dot(p.M, q.R, 's1', 6); g.leg([['상대론 포함', 's1'], ['비상대론', 's2', true]], V.b.x + V.b.w, V.b.y - 11, 'right');
      const rm = q ? clamp(q.R * 3.4, 3000, 40000) : 9000, e = range(121, (i) => { const r1 = rm * (0.12 + (0.88 * i) / 120); return [r1, this.E(r1, p.M, mu)]; }), lo = min(...e.map((v) => v[1])), hi = q ? max(e.at(-1)[1] * 0.2, -0.25 * lo) : 0.05 * abs(lo), U = g.plot(C, { x: [0, rm], y: [q ? lo * 1.25 : lo * 1.05, hi], xl: '반지름 (km)', yl: '전자 하나당 에너지 (m_ec²)', ny: 3 }); U.cv(e, 's3', 2.4); if (q) { const m = e.reduce((a, b) => (b[1] < a[1] ? b : a)); U.dot(...m, 's3', 5.5, '평형'); } else U.tx('최솟값이 없다', rm * 0.55, lo * 0.55, 'ink', 12, 'center', 'middle', 600, true);
    },
    read(s, p) { const mu = this.mu(p), q = wdAt(p.M, mu); if (!q) return [['평형', '없음', 'warn'], ['이 성분의 한계 질량', fx(mch(mu), 2) + ' M_☉']]; const rc = WB * mu * q.x ** 3, z = (GN * p.M * MS) / (q.R * 1e3) / 299792458 ** 2; return [['반지름', `${fx(q.R, 0)} km (지구의 ${fx(q.R / 6371, 2)}배)`], ['중심 밀도', sig(rc, 2) + ' kg/m³'], ['중심의 페르미 운동량', fx(q.x, 2) + ' m_ec'], ['중력 적색편이', fx(z * 299792.458, 0) + ' km/s']]; } },
  q: [['백색 왜성에 질량을 더하면 별은 커지는가, 작아지는가?', '작아진다. 축퇴압은 온도가 아니라 밀도로 정해진다. 더 무거운 별을 떠받치려면 밀도가 훨씬 높아져야 하므로 반지름이 줄어든다. 가벼울 때 $R\\propto M^{-1/3}$이다.'], ['별이 줄어들수록 축퇴압이 세지는데 왜 어느 질량 이상은 떠받치지 못하는가?', '전자의 속력이 빛의 속력에 가까워지면 운동 에너지가 운동량의 제곱이 아니라 제1승에 비례한다. 그러면 축퇴 에너지와 중력 에너지가 모두 $1/R$에 비례해, 줄어들어도 상황이 나아지지 않는다.']],
  x: R`## 직관
빈자리가 없는 극장에 사람을 더 들이려면 누군가 위층으로 올라가야 한다. 파울리 배타 원리에 따라 전자를 좁은 곳에 몰아넣으면 높은 운동량 상태를 채워야 하고, 이것이 온도와 관계없는 압력을 만든다.
## 축퇴압
전자의 수밀도가 $n$이면 운동량이 $p_F=\hbar(3\pi^2n)^{1/3}$까지 채워진다. $x=p_F/m_ec$로 두면 밀도와 압력은
$$\rho=\frac{\mu_em_u}{3\pi^2}\left(\frac{m_ec}\hbar\right)^3x^3$$
$$P\propto\begin{cases}\rho^{5/3}&(x\ll1)\\\rho^{4/3}&(x\gg1)\end{cases}$$
이다. $\mu_e$는 전자 하나당 핵자의 수다.
## 에너지로 본 평형
전자 수를 $N\propto M$이라고 하면
$$E(R)\sim\underbrace{\frac{N^{5/3}\hbar^2}{m_eR^2}}_{x\ll1}\ \text{또는}\ \underbrace{\frac{N^{4/3}\hbar c}R}_{x\gg1}-\frac{GM^2}R$$
이다. 비상대론 항은 $1/R^2$이라 $R$이 작아지면 반드시 이기므로 최솟값이 있다. 상대론 항은 중력과 똑같이 $1/R$이라 계수의 크기만 남는다. 질량이 커지면 중력의 계수($M^2$)가 축퇴의 계수($M^{4/3}$)를 넘어선다. 경계가 되는 질량은
$$M_{Ch}\sim\left(\frac{\hbar c}G\right)^{3/2}\frac1{(\mu_em_u)^2}$$
이고, 별의 구조를 정확히 풀면
$$M_{Ch}=\frac{5.84}{\mu_e^2}M_\odot\approx1.46M_\odot$$
이다.
## 넘으면
- 다른 별의 물질을 받아 한계에 가까워진 탄소·산소 백색 왜성에서는 탄소 핵융합이 폭주해 별 전체가 터질 수 있다. Ia형 초신성을 설명하는 유력한 경로 가운데 하나다.
- 무거운 별의 철 중심핵이 한계를 넘으면 붕괴해 중성자별이나 블랙홀이 된다.

## 관측과 비교
시리우스 B는 질량이 약 1.02 $M_\odot$, 반지름이 지구의 0.92배쯤이다. 별빛의 중력 적색편이도 초속 약 80 km로 측정되었다. 계산한 반지름이 조금 작은 것은 실제 별의 온도와 바깥층을 무시했기 때문이다.`,
  lim: '온도가 0이고 회전하지 않는 별로 두고 뉴턴 중력으로 계산했다. 실제로는 한계 바로 아래에서 전자 포획과 일반상대론 효과 때문에 먼저 불안정해진다. 아래 그래프의 에너지는 별의 모양을 고정한 어림 계산이어서 최솟값의 위치가 정확한 반지름과 조금 다르다.', next: ['quantum-gas', 'hr-diagram', 'binding-energy'],
  terms: [['축퇴압', 'degeneracy pressure', '배타 원리 때문에 생기는, 온도와 관계없는 압력.'], ['찬드라세카르 한계', 'Chandrasekhar limit', '전자 축퇴압으로 버틸 수 있는 최대 질량. 약 1.4 태양 질량.'], ['유체 정역학 평형', 'hydrostatic equilibrium', '모든 깊이에서 압력 차이와 중력이 맞서는 상태.'], ['중력 적색편이', 'gravitational redshift', '강한 중력에서 빠져나온 빛의 파장이 길어지는 현상.']],
  how: '중심 밀도를 바꾸어 가며 정역학 평형 방정식을 바깥까지 적분해 질량–반지름 관계를 만든다. 상태 방정식은 상대론을 포함한 축퇴 전자 기체의 정확한 식이다.' },

{ id: 'structure-formation', t: '우주 거대 구조의 형성', en: 'cosmic structure formation', lv: 4, ib: [],
  s: '거의 고르던 초기 물질이 중력으로 뭉쳐 그물 구조가 되는 과정을 계산하고, 물질이 차가운지 뜨거운지에 따라 구조가 달라지는 것을 본다.',
  sim: { ar: [1.36, 0.58], re: true, p: { k: ['암흑 물질의 종류', { c: '차갑다(느린 입자)', h: '뜨겁다(빠른 입자)' }, 'c'], O: ['물질의 비율 Ω_m', '', 0.2, 1, 0.05, 0.3], s: ['오늘의 요동 크기 σ_8', '', 0.4, 1.4, 0.05, 0.8] }, pre: [['차가운 암흑 물질', { k: 'c', O: 0.3, s: 0.8 }], ['뜨거운 암흑 물질', { k: 'h', O: 0.3, s: 1.2 }], ['암흑 에너지가 없는 우주', { k: 'c', O: 1, s: 0.8 }]], init: (p) => ({ S: new PM(p.k, p.O, p.s), f: 0 }), step(s, p, dt, api) { if (++s.f % 2) return; s.S.step(); if (s.S.a >= 1) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4], 14) : g.cols(g.R, [0.5, 0.5], 28), q = min(A.w, A.h), r = { x: A.x + (A.w - q) / 2, y: A.y + (A.h - q) / 2, w: q, h: q }, S = s.S; if (s.fr !== S.n) { s.im = S.d.map((v) => log10(v + 0.08)); s.fr = S.n; } g.field(s.im, S.N, S.N, r, { map: 'hot', lo: -0.75, hi: 1.25 }); g.ln(r.x + 10, r.y + r.h - 12, r.x + 10 + q * 0.2, r.y + r.h - 12, 'ink', 1.8); g.tx('20 Mpc/h', r.x + 14 + q * 0.2, r.y + r.h - 12, 'ink', 11.5, 'left', 'middle', 600, true);
      const V = g.plot(B, { x: [-1.25, 0.55], y: [-4, 2], xl: '파수 k (h/Mpc)', yl: '규모별 요동 Δ²(k)', xt: [[-1, '0.1'], [-0.523, '0.3'], [0, '1'], [0.477, '3']], yt: [[-4, '10^{−4}'], [-2, '10^{−2}'], [0, '1'], [2, '100']] }), D = S.D0(S.a); V.fn((k) => log10(S.dl(10 ** k) * D * D + 1e-9), 's2', 1.8, [6, 4]); V.cv(range(63, (i) => i + 1).filter((b) => S.pc[b]).map((b) => [log10(b * S.kf), log10(S.delta2(b) + 1e-9)]), 's1', 2.4); g.leg([['계산', 's1'], ['선형 이론', 's2', true]], V.b.x + V.b.w, V.b.y - 11, 'right');
    },
    read(s, p) { const S = s.S, a = S.a, Ol = 1 - p.O, t = Ol > 1e-6 ? (2 / (3 * sqrt(Ol))) * asinh(sqrt(Ol / p.O) * a ** 1.5) : (2 / 3) * a ** 1.5; let n = 0, m = 0, v = 0; for (const d of S.d) { v += (d - 1) ** 2; if (d > 5) m += d; if (d < 0.3) n++; } return [['적색편이 z', fx(1 / a - 1, 2)], ['우주의 나이', fx(t * 139.68, 1) + '억 년'], ['밀도 요동의 표준편차', fx(sqrt(v / S.d.length), 2)], ['5배 이상 빽빽한 곳의 물질', fx((m / S.d.length) * 100, 0) + '%']]; } },
  q: [['처음의 밀도 차이가 0.1%도 되지 않았는데 어떻게 은하와 텅 빈 공간이 생겼는가?', '조금 더 빽빽한 곳은 중력이 조금 더 세서 주변의 물질을 끌어모으고, 그래서 더 빽빽해진다. 우주가 팽창하기 때문에 지수 함수가 아니라 척도 인자에 비례해 천천히 자라지만, 재결합 이후 약 1000배로 커질 시간이 있었다.'], ['암흑 물질이 빠르게 움직이는 입자(중성미자 등)라면 어떤 구조가 먼저 생기는가?', '작은 규모의 요동은 입자가 빠져나가 지워지므로 은하단보다 큰 덩어리가 먼저 생기고 나중에 쪼개져야 한다. 실제로는 은하가 먼저 생겼으므로 암흑 물질은 대부분 차가워야 한다.']],
  x: R`## 직관
모래밭에 물을 조금 뿌리면 낮은 곳으로 물이 모이고 골이 깊어진다. 중력은 물질이 많은 곳을 더 많게, 적은 곳을 더 적게 만든다.
## 선형 성장
밀도 대비 $\delta=\rho/\bar\rho-1$이 작을 때 연속 방정식, 오일러 방정식, 푸아송 방정식을 합치면
$$\ddot\delta+2H\dot\delta=4\pi G\bar\rho\,\delta$$
이다. 오른쪽은 중력에 의한 성장, $2H\dot\delta$는 팽창이 만드는 마찰이다. 물질만 있는 우주에서는 $\delta\propto a$로 자란다. 암흑 에너지가 팽창을 가속하면 성장이 멈춰 간다.
## 어느 규모가 먼저 자라는가
처음 요동은 거의 규모에 무관한 스펙트럼($P\propto k^{0.96}$)이었다. 복사가 지배하던 시기에 지평선 안으로 들어온 작은 규모는 성장이 억제되어
$$P(k)\propto k^{n_s}T^2(k)$$
가 된다. 규모별 요동 $\Delta^2=k^3P/2\pi^2$은 차가운 암흑 물질에서 작은 규모일수록 크다. 그래서 작은 덩어리가 먼저 생기고 합쳐져 커진다.
## 젤도비치 근사
입자의 자리를 $\boldsymbol x=\boldsymbol q+D(a)\boldsymbol s(\boldsymbol q)$로 옮기면 밀도는
$$\frac\rho{\bar\rho}=\frac1{(1-D\lambda_1)(1-D\lambda_2)(1-D\lambda_3)}$$
이다. 한 방향이 먼저 무너져 판이 되고, 이어서 실, 마디가 된다. 그물 구조의 뼈대가 여기서 나온다.
## 수치 계산
입자–격자 방법은 입자의 질량을 격자에 나누어 담고, 푸리에 변환으로 푸아송 방정식을 풀고, 기울기로 입자를 민다. $\Delta^2\approx1$을 넘는 규모에서 계산 결과가 선형 이론에서 벗어나는 것이 비선형 성장이다. 요동의 처음 크기는 [[cmb|우주배경복사]]에서 정해진다.`,
  lim: '한 방향으로 고른 물질을 다루는 2차원 계산이어서 은하단 같은 덩어리의 밀도는 실제 3차원보다 낮게 나온다. 규모별 요동의 크기는 3차원의 선형 이론과 같게 맞추었다. 기체의 압력, 냉각, 별 형성은 없다. 격자 한 칸은 약 0.8 Mpc/h이다. 뜨거운 암흑 물질은 작은 규모를 지우는 인자로만 흉내 냈다.', next: ['cmb', 'friedmann', 'rotation-curve'],
  terms: [['밀도 대비', 'density contrast', '평균 밀도에서 벗어난 비율.'], ['파워 스펙트럼', 'power spectrum', '규모별 요동의 크기를 나타내는 함수.'], ['차가운 암흑 물질', 'cold dark matter', '구조가 만들어질 때 이미 느리게 움직이던 암흑 물질.'], ['젤도비치 근사', 'Zel\'dovich approximation', '입자가 처음 방향으로 곧게 움직인다고 보는 근사.']],
  how: '입자 16 384개, 격자 128×128칸, 한 변 100 Mpc/h, z=49에서 시작한다. 밝은 곳일수록 물질이 많고 색은 밀도의 로그에 따른다. 처음의 무작위 배치는 늘 같다.' },

{ id: 'cmb', t: '우주배경복사의 음향 봉우리', en: 'CMB acoustic peaks', lv: 4, ib: [],
  s: '초기 우주의 소리 파동을 계산해 우주배경복사의 얼룩과 스펙트럼을 만들고, 물질의 양과 공간의 곡률이 봉우리의 위치와 높이에 어떻게 새겨지는지 읽는다.',
  sim: { ar: [1.34, 0.56], re: true, p: { b: ['보통 물질 ω_b', '', 0.006, 0.05, 0.0002, 0.0224, { d: 4 }], c: ['암흑 물질 ω_c', '', 0.02, 0.3, 0.005, 0.12], k: ['공간의 곡률 Ω_k', '', -0.2, 0.3, 0.01, 0], n: ['처음 요동의 기울기 n_s', '', 0.8, 1.2, 0.005, 0.965] }, pre: [['표준 우주 모형', { b: 0.0224, c: 0.12, k: 0, n: 0.965 }], ['보통 물질이 두 배', { b: 0.0448, c: 0.12, k: 0, n: 0.965 }], ['암흑 물질이 거의 없음', { b: 0.0224, c: 0.02, k: 0, n: 0.965 }], ['열린 공간', { b: 0.0224, c: 0.12, k: 0.2, n: 0.965 }], ['닫힌 공간', { b: 0.0224, c: 0.12, k: -0.1, n: 0.965 }]], init: (p) => ({ g: spectrum(toP(p)), q: LAST, ok: false, ref: false }),
    step(s, p, dt, api) { if (s.end) return api.stop(); const t0 = Date.now(); while (Date.now() - t0 < 14) { const r = s.g.next(); s.w = r.value; if (r.done) { const f = finish(r.value); if (s.ref) REF = f; else { s.q = LAST = f; s.ok = true; if (isPL(p)) REF = f; } if (REF) { s.end = true; api.stop(); return; } s.ref = true; s.g = spectrum(toP(PL)); return; } } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.52, 0.48], 16) : g.cols(g.R, [0.44, 0.56], 28), q = min(A.w, A.h), r = { x: A.x + (A.w - q) / 2, y: A.y + (A.h - q) / 2, w: q, h: q }, Q = s.q; if (Q) { g.field(Q.map, NS, NS, r, { map: 'div', lo: -330, hi: 330 }); const m = (q * 0.52) / FOV; g.ci(r.x + 16, r.y + r.h - 16, m / 2, null, 'ink', 1.8); g.tx('달의 크기', r.x + 24 + m / 2, r.y + r.h - 16, 'ink', 11.5, 'left', 'middle', 600, true); } else g.re(r.x, r.y, r.w, r.h, 'grid'); if (!s.ok) g.tx('계산하는 중', r.x + r.w / 2, r.y + r.h / 2, 'ink', 14, 'center', 'middle', 700, true);
      const top = max(6600, Q ? Q.top * 1.08 : 0), V = g.plot(B, { x: [0, 1400], y: [0, top], xl: '다중극 l (각크기는 약 180°/l)', yl: 'D_l (µK²)', pad: [20, 10, 33, 44] }); if (REF && Q !== REF) V.cv(range(695, (i) => [4 + 2 * i, REF.f(4 + 2 * i)]), 'sub', 1.6, [6, 4]); if (Q) { V.cl(() => g.al(s.ok ? 1 : 0.35, () => g.pl(range(695, (i) => [V.X(4 + 2 * i), V.Y(Q.f(4 + 2 * i))]), 's1', 2.6))); } for (const [l, d] of PLK) V.dot(l, d, 's2', 4.6); g.leg([['계산', 's1'], ['플랑크 위성', 's2'], ...(REF && Q !== REF ? [['표준 모형', 'sub', true]] : [])], V.b.x + V.b.w, V.b.y - 11, 'right');
    },
    read(s) { const Q = s.q; if (!Q) return [['상태', '계산하는 중']]; const P = Q.P.filter((v) => v[2]), b = Q.r.b; return [['첫 봉우리', P[0] ? `l = ${P[0][0]} (${fx(180 / P[0][0], 2)}°)` : '–'], ['둘째, 셋째 봉우리', P.slice(1, 3).map((v) => v[0]).join(', ') || '–'], ['소리 지평선', fx(b.rs, 0) + ' Mpc'], ['우주의 나이', fx(b.age * 10, 0) + '억 년']]; } },
  q: [['우주배경복사의 얼룩 크기가 왜 1° 안팎으로 정해져 있는가?', '재결합까지 약 38만 년 동안 소리가 갈 수 있었던 거리(소리 지평선)가 정해져 있기 때문이다. 이 길이는 이론으로 계산할 수 있는 자와 같아서, 그 자가 몇 도로 보이는지 재면 공간의 곡률을 알 수 있다.'], ['보통 물질(바리온)이 많아지면 홀수째 봉우리와 짝수째 봉우리 가운데 어느 쪽이 높아지는가?', '홀수째다. 홀수째는 중력 우물 안으로 가장 많이 눌린 순간이고, 무거운 바리온은 누르는 쪽을 돕기 때문이다. 짝수째는 가장 많이 퍼진 순간이라 낮아진다.']],
  x: R`## 직관
북에 모래를 뿌리고 두드리면 소리의 파장이 무늬로 드러난다. 초기 우주는 빛과 물질이 한데 묶인 뜨거운 유체였고, 그 안에서 소리가 퍼졌다. 우주가 식어 빛이 풀려난 순간의 무늬가 지금 하늘에 남아 있다.
## 광자–바리온 유체의 진동
파수 $k$인 온도 요동 $\Theta_0$은 구동력을 받는 진동자의 식을 따른다.
$$\ddot\Theta_0+\frac{\dot R}{1+R}\dot\Theta_0+k^2c_s^2\Theta_0=-\frac{k^2}3\Psi+\cdots$$
$$c_s=\frac c{\sqrt{3(1+R)}},\qquad R=\frac{3\rho_b}{4\rho_\gamma}$$
빛의 압력이 되돌리는 힘이고 바리온은 관성을 더한다. $\Psi$는 중력 퍼텐셜이다.
## 봉우리
모든 파동은 같은 위상으로 시작한다. 재결합까지 소리가 간 거리를
$$r_s=\int_0^{t_*}\frac{c_s}a\,dt\approx144\ \text{Mpc}$$
라고 하면 $kr_s=n\pi$인 파동은 그 순간 가장 눌리거나($n$ 홀수) 퍼져($n$ 짝수) 있다. 마지막 산란면까지의 거리 $D$로 각도로 바꾸면 봉우리의 간격이 정해진다.
$$\ell_A=\frac{\pi D}{r_s}\approx302$$
첫 봉우리가 이보다 작은 $\ell\approx220$에 있는 것은 퍼텐셜이 변하면서 위상이 밀리기 때문이다.
## 무엇을 읽을 수 있는가
- 봉우리의 위치: 공간의 곡률. 닫힌 공간에서는 얼룩이 커 보여 봉우리가 왼쪽으로 옮겨 간다.
- 첫째와 둘째의 비율: 보통 물질의 양.
- 셋째 봉우리의 높이: 암흑 물질의 양. 암흑 물질이 없으면 퍼텐셜이 일찍 사그라져 모든 봉우리가 달라진다.
- 큰 $\ell$에서의 감소: 광자의 확산과 마지막 산란면의 두께.

## 계산 방법
파수마다 광자, 중성미자, 바리온, 암흑 물질, 퍼텐셜의 연립 방정식을 적분하고, 시선을 따라
$$\begin{aligned}\Theta_\ell(k)=\int d\eta\,\big[&g(\Theta_0+\Psi)j_\ell+gv_bj_\ell'\\&+e^{-\tau}(\dot\Phi+\dot\Psi)j_\ell\big]\end{aligned}$$
를 더한다. $g$는 마지막으로 산란할 확률이다. 이를 모든 파수에 대해 합하면 $C_\ell$이 된다.`,
  lim: '허블 상수 67.4 km/s/Mpc, 처음 요동의 크기, 재이온화의 깊이는 고정했다. 수소만의 재결합, 편광의 어림 처리, 중력 렌즈의 생략 때문에 완전한 계산과 조금 다르다. 표준 모형에서 플랑크 위성의 봉우리와 비교하면 위치는 2%, 높이는 5% 안에서 맞는다. 휘어진 공간에서는 거리만 바꾸는 근사를 썼다. 지도는 스펙트럼으로 만든 모의 하늘이며 실제 관측 사진이 아니다.', next: ['friedmann', 'structure-formation', 'blackbody'],
  terms: [['우주배경복사', 'cosmic microwave background', '우주가 약 38만 살일 때 풀려나 지금 2.725 K로 보이는 빛.'], ['재결합', 'recombination', '전자와 양성자가 결합해 중성 수소가 되고 빛이 자유로워진 사건.'], ['소리 지평선', 'sound horizon', '재결합까지 소리가 갈 수 있었던 거리.'], ['다중극', 'multipole', '하늘의 무늬를 각크기별로 나눌 때 쓰는 번호.'], ['적분 작스–볼페 효과', 'integrated Sachs–Wolfe effect', '빛이 지나는 동안 중력 퍼텐셜이 변해 생기는 온도 변화.']],
  how: '값을 바꾸면 파수 170개의 방정식을 다시 풀어 스펙트럼을 계산한다. 주황색 점은 플랑크 위성의 2018년 결과에서 봉우리와 골의 위치와 높이다. ω는 밀도에 h²을 곱한 양이다.' },
];
export default L0;

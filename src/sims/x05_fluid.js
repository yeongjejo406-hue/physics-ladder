import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, fx, sig, mod, exp, log, floor, ceil, round, asin, atan2, bisect, fft2, RNG } from '../core/util.js';
const R = String.raw, G0 = 9.81;
// 자유 미끄럼 경계의 레일리–베나르 대류 (의사스펙트럼, 시간 단위 H²/κ)
export class Convect {
  constructor(Ra, Pr, n = 64, seed = 5) {
    const N = n * n, F = () => new Float64Array(N); Object.assign(this, { n, Ra, Pr, L: 4 * Math.SQRT2, t: 0, h0: 0, zr: F(), zi: F(), tr: F(), ti: F(), pr: F(), pi: F(), qr: F(), qi: F(), a: [F(), F()], b: [F(), F()], c: [F(), F()], f: [F(), F()], kx: F(), kz: F(), k2: F(), mk: new Uint8Array(N) });
    for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { const p = j * n + i, a = i < n / 2 ? i : i - n, b = j < n / 2 ? j : j - n; this.kx[p] = (TAU / this.L) * a; this.kz[p] = PI * b; this.k2[p] = this.kx[p] ** 2 + this.kz[p] ** 2; this.mk[p] = abs(a) < n / 3 && abs(b) < n / 3 ? 1 : 0; }
    const r = new RNG(seed), A = range(6, (m) => [r.n() * 0.01, r.u() * TAU, r.n() * 0.004]); for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { const x = i / n, z = (2 * j) / n; this.f[0][j * n + i] = A.reduce((s, [a, f, b], m) => s + a * cos(TAU * (m + 1) * x + f) * sin(PI * z) + b * cos(TAU * (m + 1) * x) * sin(TAU * z), 0); this.f[1][j * n + i] = 0; } fft2(this.f[0], this.f[1], n); this.tr.set(this.f[0]); this.ti.set(this.f[1]); this.um = 1;
  }
  step(hmax = 3e-3) {
    const { n, kx, kz, k2, mk, zr, zi, tr, ti, a, b, c, f, pr, pi, qr, qi, Ra, Pr } = this, N = n * n, S = n * n;
    for (let p = 0; p < N; p++) { const q = k2[p] ? -1 / k2[p] : 0, sr = zr[p] * q, si = zi[p] * q, X = kx[p], Z = kz[p]; a[0][p] = -Z * si + X * sr; a[1][p] = Z * sr + X * si; b[0][p] = -X * zi[p] - Z * zr[p]; b[1][p] = X * zr[p] - Z * zi[p]; c[0][p] = -X * ti[p] - Z * tr[p]; c[1][p] = X * tr[p] - Z * ti[p]; }
    fft2(a[0], a[1], n, true); fft2(b[0], b[1], n, true); fft2(c[0], c[1], n, true); let um = 1e-6; for (let p = 0; p < N; p++) { const u = a[0][p], w = a[1][p]; um = max(um, abs(u) * 0.35 + abs(w)); f[0][p] = -(u * b[0][p] + w * b[1][p]); f[1][p] = -(u * c[0][p] + w * c[1][p]); } this.um = um; const h = min(hmax, 0.35 / (um * n)); fft2(f[0], f[1], n);
    const r = this.h0 ? h / this.h0 / 2 : 0, A = 1 + r; for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { const p = j * n + i, m = ((n - j) % n) * n + ((n - i) % n), X = kx[p], q = k2[p] ? -1 / k2[p] : 0; let Nr = 0, Ni = 0, Mr = 0, Mi = 0; if (mk[p] && k2[p]) { Nr = (f[0][p] + f[0][m]) / 2 + Pr * Ra * X * ti[p]; Ni = (f[1][p] - f[1][m]) / 2 - Pr * Ra * X * tr[p]; const wr = X * zi[p] * q, wi = -X * zr[p] * q; Mr = (f[1][p] + f[1][m]) / 2 + wr; Mi = (f[0][m] - f[0][p]) / 2 + wi; }
      a[0][p] = Nr; a[1][p] = Ni; b[0][p] = Mr; b[1][p] = Mi; }
    for (let p = 0; p < N; p++) { const E = exp(-Pr * k2[p] * h), D = exp(-k2[p] * h); zr[p] = E * (zr[p] + h * (A * a[0][p] - r * E * pr[p])); zi[p] = E * (zi[p] + h * (A * a[1][p] - r * E * pi[p])); tr[p] = D * (tr[p] + h * (A * b[0][p] - r * D * qr[p])); ti[p] = D * (ti[p] + h * (A * b[1][p] - r * D * qi[p])); pr[p] = a[0][p]; pi[p] = a[1][p]; qr[p] = b[0][p]; qi[p] = b[1][p]; }
    // 장이 실수이고 z에 대해 홀함수라는 성질을 매 단계 지킨다: 반올림 오차로 생긴 다른 성분은 포화되지 않고 자란다
    [[zr, -1], [zi, 1], [tr, -1], [ti, 1]].forEach(([F, g]) => { for (let j = 0; j <= n / 2; j++) { const J = ((n - j) % n) * n, I = j * n; for (let i = 0; i <= n / 2; i++) { const m = (n - i) % n, v = (F[I + i] - F[J + i] + g * (F[I + m] - F[J + m])) / 4; F[I + i] = v; F[I + m] = g * v; F[J + i] = -v; F[J + m] = -g * v; } } });
    this.h0 = h; this.t += h; return h;
  }
  // 화면용 온도장과 속도, 누셀 수
  snap() { const { n, kx, kz, k2, zr, zi, tr, ti, a, b } = this, N = n * n; for (let p = 0; p < N; p++) { const q = k2[p] ? -1 / k2[p] : 0, X = kx[p], Z = kz[p], wr = X * zi[p] * q, wi = -X * zr[p] * q; a[0][p] = tr[p] - wi; a[1][p] = ti[p] + wr; b[0][p] = -Z * zi[p] * q; b[1][p] = Z * zr[p] * q; } fft2(a[0], a[1], n, true); fft2(b[0], b[1], n, true); let s = 0; for (let p = 0; p < N; p++) s += a[0][p] * a[1][p]; this.Nu = 1 + s / N; return { th: a[0], w: a[1], u: b[0] }; }
}
// 일차원 오일러 방정식의 리만 문제: 정확한 해
export function riemann(L, Q, g) { const [rl, ul, pl] = L, [rr, ur, pr] = Q, cl = sqrt((g * pl) / rl), cr = sqrt((g * pr) / rr), F = (p, r, q, c) => (p > q ? (p - q) * sqrt(2 / ((g + 1) * r) / (p + ((g - 1) / (g + 1)) * q)) : ((2 * c) / (g - 1)) * ((p / q) ** ((g - 1) / (2 * g)) - 1)), f = (p) => F(p, rl, pl, cl) + F(p, rr, pr, cr) + ur - ul; const p = bisect(f, 1e-9, 20 * max(pl, pr), 90), u = (ul + ur + F(p, rr, pr, cr) - F(p, rl, pl, cl)) / 2, a = (g - 1) / (g + 1), sh = (r, q) => r * ((p / q + a) / (a * (p / q) + 1)), ra = (r, q) => r * (p / q) ** (1 / g), r1 = p > pl ? sh(rl, pl) : ra(rl, pl), r2 = p > pr ? sh(rr, pr) : ra(rr, pr);
  const c1 = sqrt((g * p) / r1), c2 = sqrt((g * p) / r2), w = { p, u, r1, r2, Sl: p > pl ? ul - cl * sqrt(((g + 1) / (2 * g)) * (p / pl) + (g - 1) / (2 * g)) : null, Sr: p > pr ? ur + cr * sqrt(((g + 1) / (2 * g)) * (p / pr) + (g - 1) / (2 * g)) : null, hl: ul - cl, tl: u - c1, hr: ur + cr, tr: u + c2 };
  w.at = (s) => { if (s < u) { if (w.Sl != null) return s < w.Sl ? L : [r1, u, p]; if (s < w.hl) return L; if (s > w.tl) return [r1, u, p]; const c = (2 / (g + 1)) * (cl + ((g - 1) / 2) * (ul - s)), v = (2 / (g + 1)) * (cl + ((g - 1) / 2) * ul + s), k = c / cl; return [rl * k ** (2 / (g - 1)), v, pl * k ** ((2 * g) / (g - 1))]; } if (w.Sr != null) return s > w.Sr ? Q : [r2, u, p]; if (s > w.hr) return Q; if (s < w.tr) return [r2, u, p]; const c = (2 / (g + 1)) * (cr - ((g - 1) / 2) * (ur - s)), v = (2 / (g + 1)) * (-cr + ((g - 1) / 2) * ur + s), k = c / cr; return [rr * k ** (2 / (g - 1)), v, pr * k ** ((2 * g) / (g - 1))]; }; return w; }
// 유한 체적법 (MUSCL–행콕, HLLC)
export class Euler1D {
  constructor(L, Q, g, n = 400) { this.n = n; this.g = g; this.t = 0; this.U = [0, 1, 2].map(() => new Float64Array(n + 4)); for (let i = 0; i < n + 4; i++) { const [r, u, p] = i < n / 2 + 2 ? L : Q; this.U[0][i] = r; this.U[1][i] = r * u; this.U[2][i] = p / (g - 1) + (r * u * u) / 2; } }
  prim(i) { const r = this.U[0][i], u = this.U[1][i] / r; return [r, u, (this.g - 1) * (this.U[2][i] - (r * u * u) / 2)]; }
  step(tmax) { const { n, g, U } = this, W = range(n + 4, (i) => this.prim(i)); let s = 0; for (const [r, u, p] of W) s = max(s, abs(u) + sqrt((g * p) / r)); const dx = 1 / n, h = min((0.8 * dx) / s, tmax), mm = (a, b) => (a * b <= 0 ? 0 : abs(a) < abs(b) ? a : b), vl = (a, b) => { const c = (a + b) / 2; return a * b <= 0 ? 0 : mm(c, 2 * mm(a, b)); }, B = []; for (let i = 1; i < n + 3; i++) { const d = [0, 1, 2].map((k) => vl(W[i][k] - W[i - 1][k], W[i + 1][k] - W[i][k])), [r, u, p] = W[i], q = h / dx / 2, e = [r - q * (u * d[0] + r * d[1]), u - q * (u * d[1] + d[2] / r), p - q * (u * d[2] + g * p * d[1])]; B[i] = [e.map((v, k) => v - d[k] / 2), e.map((v, k) => v + d[k] / 2)]; }
    const F = []; for (let i = 1; i < n + 2; i++) F[i] = this.hllc(B[i][1], B[i + 1][0]); for (let i = 2; i < n + 2; i++) for (let k = 0; k < 3; k++) U[k][i] -= (h / dx) * (F[i][k] - F[i - 1][k]); for (let k = 0; k < 3; k++) { U[k][0] = U[k][1] = U[k][2]; U[k][n + 3] = U[k][n + 2] = U[k][n + 1]; } this.t += h; return h; }
  hllc([rl, ul, pl], [rr, ur, pr]) { const g = this.g, cl = sqrt((g * pl) / rl), cr = sqrt((g * pr) / rr), Sl = min(ul - cl, ur - cr), Sr = max(ul + cl, ur + cr), S = (pr - pl + rl * ul * (Sl - ul) - rr * ur * (Sr - ur)) / (rl * (Sl - ul) - rr * (Sr - ur)), K = (r, u, p) => { const E = p / (g - 1) + (r * u * u) / 2; return [[r, r * u, E], [r * u, r * u * u + p, u * (E + p)]]; }; const s = (r, u, p, Z) => { const [q, f] = K(r, u, p), k = (r * (Z - u)) / (Z - S), us = [k, k * S, k * (q[2] / r + (S - u) * (S + p / (r * (Z - u))))]; return f.map((v, i) => v + Z * (us[i] - q[i])); }; return Sl >= 0 ? K(rl, ul, pl)[1] : Sr <= 0 ? K(rr, ur, pr)[1] : S >= 0 ? s(rl, ul, pl, Sl) : s(rr, ur, pr, Sr); }
}
// 주콥스키 날개 주위의 퍼텐셜 흐름
const cm = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]], cd = (a, b) => { const d = b[0] ** 2 + b[1] ** 2; return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d]; };
export function wing(e, k, al, f = 1) {
  const m = [-e, k], a = hypot(1 + e, k), b = asin(k / a), G = f * 4 * PI * a * sin(al + b), E = [cos(al), -sin(al)], E2 = [a * a * cos(al), a * a * sin(al)], dw = (z) => { const d = [z[0] - m[0], z[1] - m[1]], q = cd(E2, cm(d, d)), r = cd([0, G / TAU], d); return [E[0] - q[0] + r[0], E[1] - q[1] + r[1]]; }, dz = (z) => { const q = cd([1, 0], cm(z, z)); return [1 - q[0], -q[1]]; }, map = (z) => { const q = cd([1, 0], z); return [z[0] + q[0], z[1] + q[1]]; }, rot = ([x, y]) => [x * cos(al) + y * sin(al), -x * sin(al) + y * cos(al)], inv = (X) => { const z = [X[0] * cos(al) - X[1] * sin(al), X[0] * sin(al) + X[1] * cos(al)], w = cm(z, z), d = [w[0] - 4, w[1]], r = sqrt(hypot(...d)), t = atan2(d[1], d[0]) / 2, s = [r * cos(t), r * sin(t)], p = [(z[0] + s[0]) / 2, (z[1] + s[1]) / 2], q = [(z[0] - s[0]) / 2, (z[1] - s[1]) / 2]; return hypot(p[0] - m[0], p[1] - m[1]) > hypot(q[0] - m[0], q[1] - m[1]) ? p : q; };
  const S = range(241, (i) => { const t = (i * TAU) / 240 - b, z = [m[0] + a * cos(t), m[1] + a * sin(t)], Z = map(z); return { Z, X: rot(Z), z, t }; }), x0 = min(...S.map((s) => s.Z[0])), x1 = max(...S.map((s) => s.Z[0])), c = x1 - x0; for (const s of S) { const w = dw(s.z), d = dz(s.z), D = hypot(...d); s.cp = D < 1e-6 ? NaN : 1 - (hypot(...w) / D) ** 2; s.xc = (s.Z[0] - x0) / c; } return { m, a, b, G, dw, dz, map, rot, inv, S, c, x0, CL: (2 * G) / c };
}
export default [
{ id: 'pressure', t: '압력과 파스칼의 원리', en: 'pressure and Pascal principle', lv: 1, ib: ['B.3'],
  s: '깊은 물속의 압력을 재고, 작은 힘으로 자동차를 들어 올리는 유압 장치가 힘과 거리를 어떻게 맞바꾸는지 확인한다.',
  sim: { ar: [1.02, 0.52], p: { k: ['상황', { h: '유압 장치', d: '물속의 압력' }, 'h'], F: ['작은 피스톤을 누르는 힘', 'N', 10, 500, 10, 200, { if: (p) => p.k === 'h' }], a: ['작은 피스톤의 넓이', 'cm²', 2, 20, 1, 5, { if: (p) => p.k === 'h' }], b: ['큰 피스톤의 넓이', 'cm²', 20, 400, 10, 100, { if: (p) => p.k === 'h' }], h: ['깊이', 'm', 0, 10, 0.1, 4, { if: (p) => p.k === 'd' }], r: ['액체', { w: '물', s: '바닷물', o: '기름' }, 'w', { if: (p) => p.k === 'd' }], A: ['대기압 포함', false, { if: (p) => p.k === 'd' }] }, pre: [['자동차 들기', { k: 'h', F: 300, a: 5, b: 250 }], ['수심 10 m', { k: 'd', h: 10, r: 'w' }]],
    rho: { w: 1000, s: 1025, o: 850 }, init: () => ({ u: 0 }), step(s, p, dt) { s.u += dt * 0.35; },
    draw(g, s, p) {
      if (p.k === 'h') {
        const A = g.R, w1 = 16 + 7 * sqrt(p.a), w2 = 16 + 7 * sqrt(p.b), gap = max(30, A.w * 0.16), T = w1 + w2 + gap, x1 = A.x + (A.w - T) / 2 - (g.nar ? 0 : 20), x2 = x1 + w1 + gap, yb = A.y + A.h - 34, yt = A.y + A.h * 0.42, st = A.h * 0.18, f = (1 - cos(s.u * TAU * 0.5)) / 2, y1 = yt + 14 + st * f, y2 = yt + 14 - st * f * (p.a / p.b), H = 30; g.pl([[x1, y1], [x1, yb], [x2 + w2, yb], [x2 + w2, y2], [x2, y2], [x2, yb - H], [x1 + w1, yb - H], [x1 + w1, y1]], null, 0, { fill: 's1/35', close: true }); g.pl([[x1, yt - 24], [x1, yb], [x2 + w2, yb], [x2 + w2, yt - 24]], 'ink', 2.4); g.pl([[x1 + w1, yt - 24], [x1 + w1, yb - H], [x2, yb - H], [x2, yt - 24]], 'ink', 2.4); g.re(x1 + 1.5, y1 - 11, w1 - 3, 11, 'sub'); g.re(x2 + 1.5, y2 - 11, w2 - 3, 11, 'sub'); const P = p.F / (p.a * 1e-4), F2 = P * p.b * 1e-4, L1 = 14 + p.F * 0.04, L2 = 18 + min(60, F2 * 0.01), rt = y1 - 11 - st - 26; g.re(x1 + w1 / 2 - 3, rt, 6, y1 - 11 - rt, 'sub'); g.ar(x1 + w1 / 2, rt - L1, x1 + w1 / 2, rt, 's2', 4.5); g.tx(`${fx(p.F, 0)} N`, x1 + w1 / 2, rt - L1 - 10, 'ink', 13, 'center', 'middle', 600); g.ar(x2 + w2 / 2, y2 - 14, x2 + w2 / 2, y2 - 14 - L2, 's3', 6); g.tx(`${sig(F2, 3)} N`, x2 + w2 / 2, y2 - 28 - L2, 'ink', 14, 'center', 'middle', 700);
        for (const [x, y] of [[x1 + w1 / 2, yb - H - 16], [(x1 + x2 + w2) / 2, yb - H / 2], [x2 + w2 / 2, yb - H - 16]]) for (let i = 0; i < 4; i++) { const a = (i * PI) / 2 + PI / 4; g.ar(x + 3 * cos(a), y + 3 * sin(a), x + 12 * cos(a), y + 12 * sin(a), 's1', 1.6); } g.tx(`액체의 압력은 어디서나 ${sig(P / 1000, 3)} kPa`, A.x + A.w / 2, yb + 18, 'ink', 12.5, 'center', 'middle', 600); g.tx(`넓이 ${p.a} cm²`, x1 - 6, yt + 40, 'sub', 11.5, 'right'); g.tx(`넓이 ${p.b} cm²`, min(x2 + w2 + 6, A.x + A.w - 66), yt + 40, 'sub', 11.5); return;
      }
      const [A, B] = g.cols(g.R, [0.5, 0.5], g.nar ? 14 : 30), rho = this.rho[p.r], y0 = A.y + 22, S = (A.h - 40) / 10.6, Y = (h) => y0 + h * S; for (let i = 0; i < 20; i++) g.re(A.x, Y((i * 10.6) / 20), A.w, (10.6 / 20) * S + 0.7, `s1/${14 + i * 3}`); g.ln(A.x, y0, A.x + A.w, y0, 's1', 2); const pr = (rho * G0 * p.h) / 1000 + (p.A ? 101.3 : 0), X = A.x + A.w * 0.5, y = Y(p.h), L = pr * 0.24; g.ci(X, y, 11, 'grid', 'ink', 2); for (let i = 0; i < 8; i++) { const a = (i * PI) / 4; g.ar(X + (13 + L) * cos(a), y + (13 + L) * sin(a), X + 13 * cos(a), y + 13 * sin(a), 's2', 2.6); } g.ln(A.x + 12, y0, A.x + 12, y, 'ink', 1.6); g.tx(`${fx(p.h, 1)} m`, A.x + 17, (y0 + y) / 2, 'ink', 12.5, 'left', 'middle', 600, true); s.g = [A, y0, S];
      const m = p.A ? 220 : 110, V = g.plot(B, { x: [0, m], y: [-10, 0], xl: '압력 (kPa)', yl: '깊이 (m)', yt: [[0, '0'], [-2, '2'], [-4, '4'], [-6, '6'], [-8, '8'], [-10, '10']], nx: 3 }); V.cv([[p.A ? 101.3 : 0, 0], [(p.A ? 101.3 : 0) + rho * G0 * 0.01, -10]], 's2', 2.4); V.dot(pr, -p.h, 's2', 6);
    },
    drag(s, p, x, y, ph, g, api) { if (p.k !== 'd' || !s.g) return false; const [A, y0, S] = s.g; if (ph === 0 && (x > A.x + A.w || abs(y - y0 - p.h * S) > 34)) return false; api.set('h', clamp(round(((y - y0) / S) * 10) / 10, 0, 10)); },
    read(s, p) { if (p.k === 'h') { const P = p.F / (p.a * 1e-4), F2 = P * p.b * 1e-4; return [['액체의 압력', sig(P / 1000, 3) + ' kPa'], ['들어 올리는 힘', sig(F2, 3) + ' N'], ['들 수 있는 질량', sig(F2 / G0, 3) + ' kg'], ['작은 피스톤을 10 cm 누르면', sig((10 * p.a) / p.b, 2) + ' cm 올라감']]; } const P = (this.rho[p.r] * G0 * p.h) / 1000; return [['액체가 만드는 압력', fx(P, 1) + ' kPa'], ['손톱(1 cm²)이 받는 힘', fx((P + (p.A ? 101.3 : 0)) * 0.1, 1) + ' N'], ['대기압과 비교', fx(P / 101.3, 2) + '배']]; } },
  q: [['넓이가 20배인 큰 피스톤은 20배의 힘을 낸다. 일도 20배로 늘어나는가?', '늘어나지 않는다. 작은 피스톤을 20 cm 누를 때 큰 피스톤은 1 cm만 올라간다. 힘과 거리의 곱은 같다.'], ['같은 깊이라면 넓은 호수와 좁은 우물의 바닥 압력은 다른가?', '같다. 액체의 압력은 깊이와 밀도로 정해지며 물의 전체 양과는 관계가 없다.']],
  x: R`## 직관
눈 위에서 구두를 신으면 발이 빠지지만 스키를 신으면 빠지지 않는다. 같은 무게라도 넓은 면에 나누어 누르면 눈이 견딜 수 있다.
## 압력
단위 넓이에 수직으로 작용하는 힘의 크기를 압력이라 한다. 단위는 파스칼(Pa)이며 $1\text{ Pa}=1\text{ N/m}^2$이다.
$$\text{압력}=\frac{\text{힘}}{\text{넓이}}$$
## 파스칼의 원리
갇힌 액체의 한 곳에 압력을 더하면 그 압력이 모든 곳에 똑같이 전달된다. 두 피스톤 아래의 압력이 같으므로
$$\frac{F_1}{A_1}=\frac{F_2}{A_2}$$
이다. 넓이가 $n$배이면 힘도 $n$배가 된다. 대신 액체의 부피가 보존되므로 움직이는 거리는 $1/n$이 된다. 자동차의 브레이크와 정비소의 리프트가 이 원리를 쓴다.
## 깊이에 따른 압력
깊이 $h$에 있는 면 위에는 넓이 $A$, 높이 $h$인 물기둥이 얹혀 있다. 물기둥의 무게 $\rho Ahg$를 넓이로 나누면
$$P=\rho gh$$
이다. 물속에서 약 10 m 내려갈 때마다 대기압만큼 압력이 커진다. 액체의 압력은 모든 방향으로 작용한다.`,
  lim: '액체가 압축되지 않고 멈춰 있으며 두 피스톤의 높이 차이에 따른 압력 차이는 무시할 수 있다고 보았다. 흐르는 액체에서는 속력에 따라서도 압력이 달라진다.', next: ['buoyancy', 'bernoulli'],
  terms: [['압력', 'pressure', '단위 넓이에 수직으로 작용하는 힘.'], ['파스칼의 원리', 'Pascal principle', '갇힌 유체에 가한 압력이 유체의 모든 부분에 똑같이 전달된다는 원리.'], ['대기압', 'atmospheric pressure', '공기의 무게가 만드는 압력. 해수면에서 약 101 kPa다.']],
  how: '피스톤의 폭은 넓이의 제곱근에 따라 그렸다. 피스톤의 무게와 마찰은 무시했다. 큰 피스톤이 움직이는 거리는 실제 비율대로라 넓이 차이가 크면 거의 보이지 않는다.' },

{ id: 'bernoulli', t: '연속 방정식과 베르누이 정리', en: 'continuity and Bernoulli', lv: 2, ib: [],
  s: '굵기와 높이가 변하는 관에서 물의 속력과 압력을 측정하고, 빠른 곳의 압력이 낮은 이유를 에너지로 설명한다.',
  sim: { ar: [1.1, 0.54], p: { v: ['굵은 곳의 속력', 'm/s', 0.5, 4, 0.1, 2], a: ['넓이의 비 A₂/A₁', '', 0.25, 1.5, 0.05, 0.5], h: ['높이의 차이', 'm', -1, 1, 0.05, 0], P: ['굵은 곳의 압력(대기압 기준)', 'kPa', 10, 60, 1, 30] }, pre: [['좁아지는 관', { v: 2, a: 0.5, h: 0, P: 30 }], ['올라가는 관', { v: 1, a: 1, h: 1, P: 30 }], ['압력이 대기압보다 낮아지는 곳', { v: 4, a: 0.35, h: 0, P: 20 }]],
    f: (p) => { const v2 = p.v / p.a, P2 = p.P + (0.5 * 1000 * (p.v ** 2 - v2 ** 2) - 1000 * G0 * p.h) / 1000; return { v2, P2 }; }, sh: (x) => { const t = clamp((x - 0.38) / 0.24, 0, 1); return t * t * (3 - 2 * t); }, init: () => { const r = new RNG(3); return { P: range(170, () => [r.u(), 2 * r.u() - 1]) }; },
    step(s, p, dt) { for (const q of s.P) { const A = 1 + (p.a - 1) * this.sh(q[0]); q[0] += (dt * 0.085 * p.v) / A; if (q[0] > 1) { q[0] -= 1; } } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4], 14) : g.cols(g.R, [0.62, 0.38], 26), c = this.f(p), S = this.sh, r0 = A.h * 0.12, X = (x) => A.x + x * A.w, yc = (x) => A.y + A.h * 0.74 - p.h * A.h * 0.13 * S(x) + (p.h < 0 ? -A.h * 0.06 : 0), rr = (x) => r0 * sqrt(1 + (p.a - 1) * S(x)), N = 60, up = range(N + 1, (i) => [X(i / N), yc(i / N) - rr(i / N)]), dn = range(N + 1, (i) => [X(i / N), yc(i / N) + rr(i / N)]); g.pl([...up, ...dn.slice().reverse()], null, 0, { fill: 's1/28', close: true }); const kp = (A.h * 0.42) / 60;
      for (const [x, P, i] of [[0.16, p.P, 1], [0.84, c.P2, 2]]) { const y = yc(x) - rr(x), H = P * kp, w = 9; g.re(X(x) - w, A.y + 4, 2 * w, y - A.y - 4, 'stage', null); if (P > 0) g.re(X(x) - w, max(A.y + 6, y - H), 2 * w, min(H, y - A.y - 6), 's1/45'); g.ln(X(x) - w, A.y + 4, X(x) - w, y, 'ink', 1.8); g.ln(X(x) + w, A.y + 4, X(x) + w, y, 'ink', 1.8); g.tx(`${fx(P, 1)} kPa`, X(x) + (i === 1 ? w + 5 : -w - 5), max(A.y + 14, y - max(H, 0)), 'ink', 12, i === 1 ? 'left' : 'right', 'middle', 600); }
      const gap = (L, x) => L.filter((q) => abs(q[0] - X(x)) > 9.5); for (const L of [up, dn]) { if (L === up) { for (const [a, b] of [[0, 0.16], [0.16, 0.84], [0.84, 1]]) g.pl(L.filter((q) => q[0] >= X(a) + (a ? 9 : -1) && q[0] <= X(b) - (b < 1 ? 9 : -1)), 'ink', 2.4); } else g.pl(L, 'ink', 2.4); } for (const [x, y] of s.P) g.ci(X(x), yc(x) + y * rr(x) * 0.92, 1.9, 's1'); g.ar(X(0.16) - 6, yc(0.16), X(0.16) - 6 + p.v * 9, yc(0.16), 's2', 3.4); g.ar(X(0.78), yc(0.78), X(0.78) + min(c.v2 * 9, A.w * 0.2), yc(0.78), 's2', 3.4); g.tx(`${fx(p.v, 1)} m/s`, X(0.16), yc(0.16) + rr(0.16) + 13, 'ink', 12, 'center', 'middle', 600); g.tx(`${fx(c.v2, 1)} m/s`, X(0.84), yc(0.84) + rr(0.84) + 13, 'ink', 12, 'center', 'middle', 600);
      const k1 = 0.5 * p.v ** 2, k2 = 0.5 * c.v2 ** 2, g2 = G0 * p.h, lo = min(0, c.P2, g2 < 0 ? g2 + 0 : 0), V = g.plot(B, { x: [0, 2], y: [min(lo * 1.15, 0), max(p.P + k1, c.P2 + k2 + max(g2, 0), p.P + k1 - min(g2, 0)) * 1.12], yl: '부피당 에너지 (kJ/m³)', xt: [[0.5, '굵은 곳'], [1.5, '다른 쪽']] }), bar = (x, L) => { let up_ = 0, dn_ = 0; for (const [v, c0] of L) { const b = v >= 0 ? up_ : dn_; g.re(V.X(x - 0.28), V.Y(b), V.X(x + 0.28) - V.X(x - 0.28), V.Y(b + v) - V.Y(b), c0); v >= 0 ? (up_ += v) : (dn_ += v); } }; bar(0.5, [[p.P, 's1'], [k1, 's2']]); bar(1.5, [[c.P2, 's1'], [k2, 's2'], [g2, 's4']]); g.leg([['압력', 's1'], ['운동', 's2'], ['높이', 's4']], V.b.x + V.b.w, V.b.y - 11, 'right');
    },
    read(s, p) { const c = this.f(p); return [['다른 쪽의 속력', fx(c.v2, 2) + ' m/s'], ['다른 쪽의 압력', fx(c.P2, 1) + ' kPa', c.P2 < -99 ? 'warn' : null], ['압력의 차이', fx(p.P - c.P2, 1) + ' kPa'], ...(c.P2 < -99 ? [['주의', '물이 끓어 기포가 생기는 압력', 'warn']] : [])]; } },
  q: [['관이 좁아지면 물의 압력은 커지는가, 작아지는가?', '작아진다. 좁은 곳에서 물이 빨라지려면 앞으로 미는 합력이 필요하고, 그 합력은 뒤쪽의 압력이 앞쪽보다 클 때만 생긴다.'], ['넓이가 절반이 되면 속력은 몇 배가 되는가? 지름이 절반이 되면?', '넓이가 절반이면 2배, 지름이 절반이면 넓이가 4분의 1이므로 4배가 된다.']],
  x: R`## 직관
강물은 폭이 좁아지는 곳에서 빨라진다. 같은 시간에 같은 양이 지나가야 하기 때문이다. 빨라지려면 무언가가 밀어 주어야 하는데, 그것이 압력의 차이다.
## 연속 방정식
밀도가 일정한 유체가 관을 흐르면 단위 시간에 지나는 부피가 어디서나 같다.
$$A_1v_1=A_2v_2$$
## 베르누이 정리의 유도
부피 $V$의 유체가 1에서 2로 옮겨 갈 때, 뒤의 유체는 $P_1V$만큼 일을 해 주고 앞의 유체는 $-P_2V$만큼 일을 한다. 이 일의 합이 운동 에너지와 위치 에너지의 변화와 같다.
$$(P_1-P_2)V=\tfrac12\rho V(v_2^2-v_1^2)¦+\rho Vg(h_2-h_1)$$
$V$로 나누어 정리하면 다음과 같다.
$$P+\tfrac12\rho v^2+\rho gh=\text{일정}$$
각 항은 단위 부피당 에너지다. $v=0$이면 $P=P_0+\rho gh$인 정지한 유체의 식이 된다.
## 쓰임새
- 벤투리관: 압력 차이로 유량을 측정한다.
- 피토관: 정면의 압력과 옆면의 압력 차이 $\tfrac12\rho v^2$로 속력을 구한다.
- 물탱크의 구멍에서 나오는 물의 속력은 $v=\sqrt{2gh}$다.
## 자주 하는 오해
빠르기 때문에 압력이 낮아지는 것이 아니라, 압력 차이가 유체를 빠르게 만든다. 서로 다른 흐름을 비교할 때는 이 식을 바로 쓸 수 없다. 처음의 에너지가 다를 수 있기 때문이다.`,
  lim: '점성과 난류가 없고, 압축되지 않으며, 시간에 따라 변하지 않는 흐름의 한 유선을 따라 성립한다. 실제 긴 관에서는 점성 때문에 굵기가 같아도 압력이 계속 낮아진다. 압력이 물의 증기압보다 낮아지면 기포가 생기는 공동 현상이 일어나 이 식을 쓸 수 없다.', next: ['airfoil', 'vortex-street'],
  terms: [['연속 방정식', 'continuity equation', '흐름에서 질량이 보존된다는 식. 압축되지 않으면 넓이와 속력의 곱이 일정하다.'], ['베르누이 정리', 'Bernoulli principle', '이상 유체의 유선을 따라 압력, 운동, 위치 에너지의 합이 일정하다는 정리.'], ['이상 유체', 'ideal fluid', '점성이 없고 압축되지 않는다고 가정한 유체.'], ['공동 현상', 'cavitation', '압력이 증기압보다 낮아져 액체 속에 기포가 생기는 현상.']],
  how: '물의 밀도는 1000 kg/m³이다. 세로관의 물기둥 높이는 압력에 비례하도록 축소해 그렸고, 입자의 속력 비율은 실제와 같다.' },

{ id: 'airfoil', t: '날개의 양력과 순환', en: 'lift and circulation', lv: 3, ib: [],
  s: '날개 주위의 흐름을 정확한 해로 그리고, 동시에 출발한 연기가 위아래로 갈라진 뒤 정말 함께 만나는지 확인한다.',
  sim: { ar: [1.06, 0.54], p: { a: ['받음각', '°', -5, 20, 0.5, 8], e: ['두께', '', 0.02, 0.2, 0.01, 0.1], k: ['휜 정도(캠버)', '', 0, 0.2, 0.01, 0.06], f: ['순환의 세기(쿠타 조건 = 100%)', '%', 0, 150, 5, 100] }, pre: [['휜 날개', { a: 6, e: 0.1, k: 0.1, f: 100 }], ['대칭 날개, 받음각 0', { a: 0, e: 0.12, k: 0, f: 100 }], ['순환이 없다면', { a: 10, e: 0.1, k: 0, f: 0 }]],
    get(p) { const key = [p.a, p.e, p.k, p.f].join(); if (this.key !== key) { this.key = key; const W = (this.W = wing(p.e, p.k, p.a * DEG, p.f / 100)); W.L = range(19, (i) => { let z = W.inv([-4.6, -2.5 + (i * 5) / 18]); const P = [W.rot(W.map(z))], D = (q) => { const w = W.dw(q), n = hypot(...w) || 1; return [w[0] / n, -w[1] / n]; }; for (let k = 0; k < 420; k++) { const h = 0.035, a = D(z), b = D([z[0] + (h / 2) * a[0], z[1] + (h / 2) * a[1]]); z = [z[0] + h * b[0], z[1] + h * b[1]]; const q = W.rot(W.map(z)); P.push(q); if (q[0] > 4.8) break; } return P; }); } return this.W; },
    init: () => ({ S: [], c: 0 }), on(s) { s.S = []; s.c = 0; }, step(s, p, dt) { const W = this.get(p), h = dt * 1.25; s.c -= h; if (s.c <= 0) { s.c = 1.5; s.S.push(range(44, (i) => W.inv([-4.4, -2.3 + (i * 4.6) / 43]))); if (s.S.length > 8) s.S.shift(); } const V = (z) => { const w = W.dw(z), d = W.dz(z), q = d[0] ** 2 + d[1] ** 2 + 1e-4; return [w[0] / q, -w[1] / q]; }; for (const L of s.S) for (let i = 0; i < L.length; i++) { const z = L[i], a = V(z), b = V([z[0] + (h / 2) * a[0], z[1] + (h / 2) * a[1]]); L[i] = [z[0] + h * b[0], z[1] + h * b[1]]; } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4], 14) : g.cols(g.R, [0.6, 0.4], 26), W = this.get(p), V = g.view(A, [-4.1, 4.1], [-2.3, 2.3]); g.clip(A, () => { for (const L of W.L) g.pl(L.map((q) => [V.X(q[0]), V.Y(q[1])]), 'sub/50', 1.1); for (const L of s.S) L.forEach((z, i) => { const q = W.rot(W.map(z)); g.ci(V.X(q[0]), V.Y(q[1]), 2.3, i < 22 ? 's2' : 's1'); }); g.pl(W.S.map((q) => [V.X(q.X[0]), V.Y(q.X[1])]), 'ink', 1.6, { fill: 'grid', close: true }); const L = W.CL * 0.75, o = W.rot([-1, 0]); if (abs(L) > 0.05) g.ar(V.X(o[0]), V.Y(o[1]), V.X(o[0]), V.Y(o[1] + L), 's3', 4.5); }); g.leg([['위로 지나는 연기', 's1'], ['아래로 지나는 연기', 's2'], ['양력', 's3']], A.x, A.y + 8);
      const top = W.S.filter((q) => sin(q.t - 0) * 1 >= -sin(W.b) && isFinite(q.cp)), up = [], dn = []; W.S.forEach((q, i) => { if (!isFinite(q.cp) || q.xc > 0.985) return; (i < 120 ? up : dn).push([q.xc, clamp(-q.cp, -1.3, 6)]); }); const U = g.plot(B, { x: [0, 1], y: [-1.2, max(2, min(5.5, max(...up.map((q) => q[1]), ...dn.map((q) => q[1])) * 1.1))], xl: '앞에서 뒤로 (시위의 비율)', yl: '−압력 계수(위쪽이 낮은 압력)' }); U.cv(up, 's1', 2.4); U.cv(dn, 's2', 2.4); g.leg([['윗면', 's1'], ['아랫면', 's2']], U.b.x + U.b.w, U.b.y + 7, 'right');
    },
    read(s, p) { const W = this.get(p); return [['양력 계수 C_L', fx(W.CL, 3)], ['얇은 날개 이론 2π sin(α+2h/c)', fx(TAU * sin(p.a * DEG + 2 * (p.k / 2)), 3)], ['순환 Γ/(Uc)', fx(W.G / W.c, 3)], ...(p.a > 14 ? [['실제 날개라면', '흐름이 떨어져 실속', 'warn']] : [])]; } },
  q: [['동시에 출발한 연기가 날개의 위아래로 갈라지면 뒤쪽 끝에서 다시 만나는가?', '만나지 않는다. 위쪽 연기가 먼저 도착한다. 위아래가 같은 시간에 지나야 한다는 흔한 설명은 틀렸으며, 위쪽은 그 가정이 예측하는 것보다도 더 빠르다.'], ['순환을 0으로 하면 받음각이 있어도 양력이 0이다. 이때 뒤쪽 끝의 흐름은 어떤 모습인가?', '아랫면의 공기가 뾰족한 뒤쪽 끝을 돌아 윗면으로 올라간다. 실제 공기는 점성 때문에 그렇게 급하게 돌지 못하고 끝에서 매끄럽게 떨어지며, 그 조건이 순환의 크기를 정한다.']],
  x: R`## 직관
날개는 지나가는 공기를 아래로 밀어 내고, 그 반작용으로 위로 밀린다. 같은 사실을 압력으로 말하면 윗면의 압력이 낮고 아랫면의 압력이 높다. 두 설명은 서로 다른 원인이 아니라 같은 현상을 다르게 계산한 것이다.
## 퍼텐셜 흐름
점성이 없고 소용돌이가 없는 2차원 흐름은 복소 퍼텐셜 $w(z)$로 나타나고 $\dfrac{dw}{dz}=u-iv$이다. 반지름 $a$인 원기둥 주위의 흐름은
$$w=U\left(\zeta e^{-i\alpha}+\frac{a^2e^{i\alpha}}{\zeta}\right)+\frac{i\Gamma}{2\pi}\ln\zeta$$
이다. $\Gamma$는 원기둥을 도는 순환으로, 어떤 값이든 방정식을 만족한다.
## 주콥스키 변환
$z=\zeta+1/\zeta$는 조금 옮긴 원을 뒤쪽이 뾰족한 날개 모양으로 바꾼다. 해가 정확히 옮겨지므로 화면의 흐름은 근사가 아니라 정확한 해다.
## 쿠타 조건
뒤쪽 끝에서 속도가 유한하려면
$$\Gamma=4\pi Ua\sin(\alpha+\beta)$$
이어야 한다. $\beta$는 휜 정도로 정해지는 각이다. 점성이 없는 이론에 점성의 결과를 한 줄로 넣은 것이다.
## 양력
쿠타–주콥스키 정리에 따라 단위 길이당 양력은
$$L'=\rho U\Gamma$$
이고, 얇은 날개에서는 $C_L\approx2\pi(\alpha+\alpha_0)$로 받음각에 비례한다. 이 이론에서 항력은 0이다(달랑베르의 역설).
## 순환은 어디서 오는가
처음 멈춰 있던 공기의 전체 순환은 0이다. 날개가 출발할 때 뒤쪽 끝에서 반대 방향의 출발 소용돌이가 떨어져 나가고, 날개에는 크기가 같고 부호가 반대인 순환이 남는다(켈빈의 정리).`,
  lim: '점성, 압축성, 날개 끝의 효과가 없는 2차원 흐름이다. 실제 날개는 받음각이 약 15도를 넘으면 윗면에서 흐름이 떨어져 양력이 급히 줄어드는 실속이 일어난다. 길이가 유한한 날개에서는 끝 소용돌이 때문에 양력이 줄고 유도 항력이 생긴다.', next: ['shock-tube', 'turbulence'],
  terms: [['순환', 'circulation', '닫힌 곡선을 따라 속도를 적분한 값.'], ['쿠타 조건', 'Kutta condition', '날개의 뾰족한 뒤쪽 끝에서 흐름이 매끄럽게 떨어진다는 조건.'], ['받음각', 'angle of attack', '날개의 시위와 흐름의 방향이 이루는 각.'], ['등각 사상', 'conformal map', '각도를 보존하는 복소 함수의 변환. 라플라스 방정식의 해를 해로 옮긴다.']],
  how: '흐름은 왼쪽에서 오른쪽으로 분다. 날개의 두께와 휨은 주콥스키 원의 중심 위치로 정한다. 연기는 매 순간의 정확한 속도로 옮기고, 압력 계수는 표면의 속력에서 베르누이 정리로 구한다.' },

{ id: 'convection', t: '대류의 시작과 레일리 수', en: 'Rayleigh–Bénard convection', lv: 3, ib: ['B.1'],
  s: '아래를 데운 유체층에서 온도 차이가 어느 값을 넘어야 순환이 시작되는지 찾고, 대류가 열을 얼마나 더 옮기는지 측정한다.',
  sim: { ar: [1.0, 0.54], p: { r: ['레일리 수(임계값 = 1)', '', -0.3, 1.9, 0.02, 1, { fmt: (v) => sig(10 ** v, 3) }], q: ['프란틀 수', '', -1, 1, 0.1, 0, { fmt: (v) => sig(10 ** v, 2) }] }, acts: { '흔들어 주기': (s) => { s.C = new Convect(s.C.Ra, s.C.Pr, 64, floor(Math.random() * 1e6)); s.H = []; } }, pre: [['임계값 아래', { r: -0.1, q: 0 }], ['막 시작된 대류', { r: 0.2, q: 0 }], ['강한 대류', { r: 1.7, q: 0 }]],
    init: (p) => { const C = new Convect(657.511 * 10 ** p.r, 10 ** p.q), r = new RNG(8); C.snap(); return { C, H: [], P: range(150, () => [r.u(), r.u()]), F: new Float32Array(64 * 33) }; }, on(s, p, k) { s.C.Ra = 657.511 * 10 ** p.r; s.C.Pr = 10 ** p.q; s.C.h0 = 0; },
    step(s, p, dt) { const C = s.C, n = C.n, t0 = C.t; for (let i = 0; i < 6; i++) C.step(4e-3); const f = C.snap(), h = C.t - t0, at = (a, x, z) => { const u = mod(x, 1) * n, w = clamp(z, 0, 1) * (n / 2), i = floor(u) % n, j = min(n / 2 - 1, floor(w)), a0 = u - floor(u), b = w - j, k = (i + 1) % n; return (a[j * n + i] * (1 - a0) + a[j * n + k] * a0) * (1 - b) + (a[(j + 1) * n + i] * (1 - a0) + a[(j + 1) * n + k] * a0) * b; }; for (const q of s.P) { q[0] = mod(q[0] + (h * at(f.u, q[0], q[1])) / C.L, 1); q[1] = clamp(q[1] + h * at(f.w, q[0], q[1]), 0.01, 0.99); } for (let j = 0; j <= 32; j++) for (let i = 0; i < 64; i++) s.F[j * 64 + i] = 1 - j / 32 + (j % 32 ? f.th[j * 64 + i] : 0); s.H.push([C.t, C.Nu]); if (s.H.length > 1200) s.H.shift(); },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, g.nar ? [0.36, 0.64] : [0.46, 0.54], 20), w = min(A.w, (A.h - 20) * 4 * Math.SQRT2), r = { x: A.x + (A.w - w) / 2, y: A.y + 12, w, h: min(A.h - 20, w / (4 * Math.SQRT2)) }; if (!s.H.length) for (let j = 0; j <= 32; j++) for (let i = 0; i < 64; i++) s.F[j * 64 + i] = 1 - j / 32; g.field(s.F, 64, 33, r, { map: 'div', lo: 0, hi: 1 }); g.re(r.x, r.y, r.w, r.h, null, 'line', 1); for (const [x, z] of s.P) g.ci(r.x + x * r.w, r.y + (1 - z) * r.h, 1.6, 'ink'); g.tx('차가운 판', r.x + r.w / 2, r.y - 7, 'sub', 11.5, 'center'); g.tx('뜨거운 판', r.x + r.w / 2, r.y + r.h + 9, 'sub', 11.5, 'center');
      const [C, D] = g.nar ? g.rows(B, [1, 1], 16) : g.cols(B, [0.6, 0.4], 26), H = s.H, t1 = H.length ? H[H.length - 1][0] : 1, t0 = H.length ? H[0][0] : 0, V = g.plot(C, { x: [t0, max(t1, t0 + 0.2)], y: [0, max(2.2, ...H.map((q) => q[1])) * 1.1], xl: '시간 (H²/κ)', yl: '누셀 수(전도만 있을 때 = 1)' }); V.hl(1, 'sub', '전도', [4, 4]); V.cv(H, 's2', 2.4); const M = range(33, (j) => { let a = 0; for (let i = 0; i < 64; i++) a += s.F[j * 64 + i] / 64; return [a, j / 32]; }), U = g.plot(D, { x: [0, 1], y: [0, 1], xl: '평균 온도', yl: '높이' }); U.cv([[1, 0], [0, 1]], 'sub', 1.4, [4, 4]); U.cv(M, 's1', 2.4);
    },
    read(s, p) { const q = 10 ** p.r; return [['레일리 수', sig(657.511 * q, 3)], ['누셀 수', fx(s.C.Nu ?? 1, 3)], ['약한 대류의 이론 3 − 2Ra_c/Ra', q > 1 ? fx(3 - 2 / q, 2) : '1 (대류 없음)'], ['가장 빠른 흐름', fx(s.C.um, 1) + ' κ/H']]; } },
  q: [['아래가 더 뜨거우면 언제나 대류가 일어나는가?', '일어나지 않는다. 온도 차이가 작으면 올라가던 덩어리가 열을 잃고 점성에 붙잡혀 멈춘다. 레일리 수가 임계값을 넘어야 부력이 이긴다.'], ['강한 대류에서 평균 온도는 높이에 따라 어떻게 변하는가?', '가운데는 거의 고르게 섞이고, 온도 변화는 위아래 판 근처의 얇은 경계층에 몰린다. 열은 결국 이 얇은 층을 전도로 통과해야 한다.']],
  x: R`## 직관
냄비의 물을 데우면 처음에는 조용하다가 어느 순간 뜨거운 물이 올라오고 찬 물이 내려가는 순환이 생긴다. 아무 방향도 정해 주지 않았는데 일정한 크기의 무늬가 저절로 나타난다.
## 무엇과 무엇의 경쟁인가
높이 $H$, 온도 차이 $\Delta T$인 층에서 부력은 순환을 일으키고 점성 $\nu$와 열 확산 $\kappa$는 막는다. 둘의 비가 레일리 수다.
$$Ra=\frac{g\alpha\,\Delta T\,H^3}{\nu\kappa}$$
프란틀 수 $Pr=\nu/\kappa$는 유체의 종류로 정해진다(공기 약 0.7, 물 약 7).
## 부시네스크 방정식
길이를 $H$, 시간을 $H^2/\kappa$로 나누면
$$\frac1{Pr}\left(\frac{\partial\mathbf u}{\partial t}+\mathbf u\cdot\nabla\mathbf u\right)=-\nabla p+Ra\,\theta\,\hat{\mathbf z}+\nabla^2\mathbf u$$
$$\frac{\partial\theta}{\partial t}+\mathbf u\cdot\nabla\theta=w+\nabla^2\theta$$
이다. $\theta$는 온도가 전도만 있을 때의 분포에서 벗어난 정도다.
## 선형 안정성
$\theta,w\propto\sin(\pi z)\,e^{ikx+\sigma t}$를 넣고 $\sigma=0$을 요구하면 경계가 미끄러운 경우
$$Ra(k)=\frac{(\pi^2+k^2)^3}{k^2}$$
이다. 가장 작은 값은 $k=\pi/\sqrt2$에서 $Ra_c=\dfrac{27\pi^4}4\approx657.5$다. 이것이 무늬의 크기를 정한다. 유체가 판에 붙어 있으면 $Ra_c\approx1708$이다.
## 열 수송
누셀 수 $Nu$는 전체 열 흐름을 전도만 있을 때의 값으로 나눈 것이다. 임계값 바로 위에서는
$$Nu\approx1+2\left(1-\frac{Ra_c}{Ra}\right)$$
이다. 온도와 흐름을 세 개의 모드로 줄이면 [[lorenz|로렌츠 방정식]]이 된다.
## 볼 수 있는 곳
지구의 맨틀, 별의 바깥층, 대기의 구름 줄에서 대류 무늬가 나타난다.`,
  lim: '2차원이며 위아래 경계에서 유체가 미끄러진다고 두었다. 실제 3차원 층에서는 육각형 무늬도 나타나고, 얇은 층에서 윗면이 공기와 닿아 있으면 부력보다 표면 장력의 차이(마랑고니 효과)가 무늬를 만들 수 있다. 레일리 수가 매우 크면 난류가 되어 이 격자로는 계산할 수 없다.', next: ['lorenz', 'turbulence'],
  terms: [['레일리 수', 'Rayleigh number', '부력이 점성과 열 확산을 이기는 정도를 나타내는 무차원 수.'], ['프란틀 수', 'Prandtl number', '운동량 확산과 열 확산의 비.'], ['누셀 수', 'Nusselt number', '전체 열 흐름과 전도에 의한 열 흐름의 비.'], ['선형 안정성 분석', 'linear stability analysis', '작은 교란이 자라는지 줄어드는지를 선형화한 방정식으로 판단하는 방법.']],
  how: '가로 4√2, 세로 1인 영역에서 부시네스크 방정식을 64×32 격자의 의사스펙트럼법으로 푼다. 좌우는 이어져 있다. 누셀 수는 매 순간의 부피 평균이라 처음에는 출렁일 수 있다.' },

{ id: 'shock-tube', t: '충격파관과 리만 문제', en: 'shock tube and Riemann problem', lv: 4, ib: [],
  s: '압력이 다른 두 기체를 막은 격막을 터뜨려 충격파, 접촉면, 팽창파가 갈라져 나가는 모습을 계산하고 정확한 해와 비교한다.',
  sim: { ar: [1.3, 0.58], re: true, p: { P: ['압력의 비 p_L/p_R', '', 0, 2, 0.05, 1, { fmt: (v) => sig(10 ** v, 3) }], r: ['밀도의 비 ρ_L/ρ_R', '', -0.5, 1.3, 0.05, 0.9, { fmt: (v) => sig(10 ** v, 3) }], g: ['비열비 γ', { a: '1.4 (이원자)', m: '1.667 (단원자)' }, 'a'], e: ['정확한 해 표시', true] }, pre: [['표준 문제(소드)', { P: 1, r: 0.9, g: 'a' }], ['강한 충격파', { P: 2, r: 1, g: 'a' }], ['단원자 기체', { P: 1, r: 0.9, g: 'm' }]],
    init(p) { const g = p.g === 'a' ? 1.4 : 5 / 3, L = [1, 0, 1], Q = [10 ** -p.r, 0, 10 ** -p.P], E = new Euler1D(L, Q, g), X = riemann(L, Q, g), v = max(abs(X.hl), X.Sr ?? X.hr); return { E, X, g, T: 0.42 / v }; }, step(s, p, dt, api) { let D = (dt * s.T) / 6.5; while (D > 1e-12 && s.E.t < s.T) D -= s.E.step(min(D, s.T - s.E.t)); if (s.E.t >= s.T - 1e-9) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.12, 0.88], 14), E = s.E, t = E.t, X = s.X, rn = [[X.Sr ?? X.hr, '충격파', 's8'], [X.u, '접촉면', 's4'], [X.hl, '팽창파', 's3'], [X.tl, null, 's3']], n = E.n, W = range(n, (i) => E.prim(i + 2)), F = new Float32Array(n * 2); W.forEach((w, i) => { F[i] = F[n + i] = w[0]; }); const r = { x: A.x + 38, y: A.y + 2, w: A.w - 48, h: A.h - 4 }; g.field(F, n, 2, r, { map: 'seq', lo: -0.1, hi: 1.05, smooth: false }); g.re(r.x, r.y, r.w, r.h, null, 'line', 1.3); g.tx('밀도', A.x, A.y + A.h / 2, 'sub', 11.5);
      const R3 = g.rows(B, [1, 1, 1], 14), um = max(X.u * 1.25, 0.1), D = [[0, '밀도', [0, 1.12], 's1'], [1, '속도', [-0.08 * um, um], 's2'], [2, '압력', [0, 1.12], 's7']]; D.forEach(([k, nm, y, c], j) => { const V = g.plot(R3[j], { x: [0, 1], y, yl: nm, xl: j === 2 ? '위치' : null, pad: [18, 10, j === 2 ? 33 : 12, 38], xt: j === 2 ? undefined : [] }); if (p.e && t > 0) V.cv(range(501, (i) => [i / 500, X.at((i / 500 - 0.5) / t)[k]]), 'ink', 1.3); for (let i = 0; i < n; i += 3) { const v = W[i][k]; g.ci(V.X((i + 0.5) / n), V.Y(clamp(v, y[0], y[1])), 1.9, c); } if (t > 0) for (const [v, l, q] of rn) { const x = 0.5 + v * t; V.vl(x, q, j === 0 ? l : null, [3, 4]); } });
    },
    read(s, p) { const X = s.X, cr = sqrt((s.g * 10 ** -p.P) / 10 ** -p.r); return [['충격파의 마하 수', X.Sr ? fx(X.Sr / cr, 3) : '충격파 없음'], ['가운데의 압력 p*', sig(X.p, 4)], ['가운데의 속도 u*', sig(X.u, 4)], ['충격파의 밀도 증가', X.Sr ? fx(X.r2 / 10 ** -p.r, 2) + '배' : '–']]; } },
  q: [['충격파와 접촉면 가운데 압력이 불연속인 곳은 어디인가?', '충격파다. 접촉면에서는 처음에 왼쪽과 오른쪽에 있던 기체가 맞닿아 있을 뿐이어서 압력과 속도가 같고 밀도와 온도만 다르다.'], ['압력의 비를 아무리 키워도 충격파 하나로 밀도를 한없이 높일 수 있는가?', '할 수 없다. 한계는 $(\\gamma+1)/(\\gamma-1)$배로, 이원자 기체에서 6배다. 강한 충격파의 에너지는 대부분 압축이 아니라 가열에 쓰인다.']],
  x: R`## 직관
압력이 높은 곳의 파동은 더 빨리 가므로, 뒤에서 따라온 압력 변화가 앞의 변화를 따라잡아 한 겹으로 겹친다. 그 겹친 벽이 충격파다. 반대로 압력이 낮아지는 변화는 갈수록 벌어진다.
## 오일러 방정식
질량, 운동량, 에너지의 보존 법칙을 한 줄로 쓰면
$$\partial_t\begin{pmatrix}\rho\\\rho u\\E\end{pmatrix}+\partial_x\begin{pmatrix}\rho u\\\rho u^2+p\\u(E+p)\end{pmatrix}=0$$
$$E=\frac p{\gamma-1}+\frac12\rho u^2$$
이다. 특성 속도는 $u-c,\,u,\,u+c$이고 $c=\sqrt{\gamma p/\rho}$이다.
## 랭킨–위고니오 조건
불연속면이 속력 $S$로 움직이면 보존량의 흐름이 이어져야 한다.
$$S\,[\mathbf U]=[\mathbf F]$$
정지한 기체로 들어가는 마하 수 $M$의 충격파에서는 다음과 같다.
$$\frac{p_2}{p_1}=1+\frac{2\gamma}{\gamma+1}(M^2-1)$$
$$\frac{\rho_2}{\rho_1}=\frac{(\gamma+1)M^2}{(\gamma-1)M^2+2}$$
엔트로피가 증가하는 방향인 압축 충격파만 허용된다.
## 자기 유사 해
처음 상태에 길이 척도가 없으므로 해는 $x/t$만의 함수다. 왼쪽 파동, 접촉면, 오른쪽 파동으로 나뉘고, 접촉면에서 압력과 속도가 같다는 조건이 $p^*$에 대한 방정식 하나를 준다.
## 수치 해석의 역할
리만 문제는 현대 압축성 유체 계산의 부품이다. 격자의 칸마다 경계에서 이 문제를 풀어 흐름을 정하면(고두노프 방법) 충격파의 속력이 저절로 맞는다. 화면의 점은 그런 방법으로 계산한 값이고 선은 정확한 해다.
## 나타나는 곳
초신성 잔해, 초음속기의 소닉 붐, 관성 핵융합의 압축, 충격파 쇄석술에서 같은 방정식을 푼다.`,
  lim: '점성과 열전도가 없는 1차원 이상 기체다. 실제 충격파는 분자의 평균 자유 경로의 몇 배 정도 두께를 가지며, 그 안에서는 연속체 방정식이 정확하지 않다. 매우 강한 충격파에서는 분자가 분해되고 이온화되어 비열비가 일정하지 않다.', next: ['turbulence', 'structure-formation'],
  terms: [['충격파', 'shock wave', '압력, 밀도, 온도가 매우 얇은 층에서 급격히 변하며 음속보다 빠르게 나아가는 파동.'], ['접촉 불연속', 'contact discontinuity', '압력과 속도는 같고 밀도와 온도가 다른 두 기체의 경계.'], ['팽창파', 'rarefaction wave', '압력이 매끄럽게 낮아지며 갈수록 넓어지는 파동.'], ['랭킨–위고니오 조건', 'Rankine–Hugoniot conditions', '충격파의 앞뒤 상태를 잇는 보존 법칙.']],
  how: '400개의 칸에서 이차 정확도의 유한 체적법(MUSCL–행콕, HLLC)을 쓴다. 왼쪽 기체의 밀도와 압력을 1로 두었다. 정확한 해는 압력에 대한 방정식을 이분법으로 풀어 얻는다.' },
];

import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, fx, sig, mod, exp, log, log10, floor, ceil, round, atan2, RNG, eigTri } from '../core/util.js';
import { contour } from './x20_cm.js';
const R = String.raw, S3 = sqrt(3);
// 시간에 따라 변하는 긴즈부르크–란다우 방정식. 길이는 0 K의 결맞음 길이, 자기장은 0 K의 상부 임계 자기장이 단위
export class TDGL {
  constructor(N = 96, h = 0.5, seed = 5) { Object.assign(this, { N, h, t: 0, r: new RNG(seed) }); this.a = new Float64Array(N * N); this.b = new Float64Array(N * N); this.c = new Float64Array(N * N); this.d = new Float64Array(N * N); this.seed(0.05); }
  seed(e) { for (let i = 0; i < this.N ** 2; i++) { this.a[i] = e * this.r.n(); this.b[i] = e * this.r.n(); } this.t = 0; }
  step(B, T, dt = 0.05) { const { N, h, a, b, c, d } = this, k = 1 / (h * h), g = 1 - T; for (let j = 0; j < N; j++) { const y = (j - N / 2 + 0.5) * h, C = cos(B * y * h), S = sin(B * y * h); for (let i = 0; i < N; i++) { const q = j * N + i, x = a[q], z = b[q]; let u = 0, v = 0, n = 0; if (i < N - 1) { u += C * a[q + 1] - S * b[q + 1]; v += C * b[q + 1] + S * a[q + 1]; n++; } if (i > 0) { u += C * a[q - 1] + S * b[q - 1]; v += C * b[q - 1] - S * a[q - 1]; n++; } if (j < N - 1) { u += a[q + N]; v += b[q + N]; n++; } if (j > 0) { u += a[q - N]; v += b[q - N]; n++; } const m = g - (x * x + z * z) - n * k; c[q] = x + dt * (m * x + k * u); d[q] = z + dt * (m * z + k * v); } } this.a = c; this.b = d; this.c = a; this.d = b; if (this.a[0] ** 2 + this.b[0] ** 2 < 1e-6) { const q = floor(this.r.u() * N * N); this.a[q] += 1e-3 * this.r.n(); this.b[q] += 1e-3 * this.r.n(); } this.t += dt; }
  rho() { let s = 0; for (let i = 0; i < this.a.length; i++) s += this.a[i] ** 2 + this.b[i] ** 2; return s / this.a.length; }
  mid() { const { N, a, b } = this; let s = 0, n = 0; for (let j = N >> 2; j < (3 * N) >> 2; j++) for (let i = N >> 2; i < (3 * N) >> 2; i++, n++) s += a[j * N + i] ** 2 + b[j * N + i] ** 2; return s / n; }
  vort(B) { const { N, h, a, b } = this, O = [], ph = (p, q, t) => { const C = cos(t), S = sin(t), u = C * a[q] - S * b[q], v = C * b[q] + S * a[q]; return atan2(a[p] * v - b[p] * u, a[p] * u + b[p] * v); }; for (let j = 0; j < N - 1; j++) { const y = (j - N / 2 + 0.5) * h; for (let i = 0; i < N - 1; i++) { const q = j * N + i; if (max(a[q] ** 2 + b[q] ** 2, a[q + 1] ** 2 + b[q + 1] ** 2, a[q + N] ** 2 + b[q + N] ** 2, a[q + N + 1] ** 2 + b[q + N + 1] ** 2) < 2e-4) continue; const s = ph(q, q + 1, B * y * h) + ph(q + 1, q + N + 1, 0) - ph(q + N, q + N + 1, B * (y + h) * h) - ph(q, q + N, 0) + B * h * h, n = round(s / TAU); if (n) O.push([i + 0.5, j + 0.5, n]); } } return O; }
}
// 실수 대칭 행렬의 고윳값: 하우스홀더 변환으로 삼중대각으로 만든 뒤 QL
export const eigSym = (A) => { const n = A.length; A = A.map((r) => Float64Array.from(r)); const d = new Float64Array(n), e = new Float64Array(n); for (let k = 0; k < n - 2; k++) { let s = 0; for (let i = k + 1; i < n; i++) s += A[i][k] ** 2; const al = -Math.sign(A[k + 1][k] || 1) * sqrt(s); e[k] = al; if (s < 1e-28) { e[k] = A[k + 1][k]; continue; } const v = new Float64Array(n); v[k + 1] = A[k + 1][k] - al; for (let i = k + 2; i < n; i++) v[i] = A[i][k]; let vv = 0; for (let i = k + 1; i < n; i++) vv += v[i] ** 2; if (vv < 1e-28) continue; const p = new Float64Array(n); let K = 0; for (let i = k + 1; i < n; i++) { let q = 0; for (let j = k + 1; j < n; j++) q += A[i][j] * v[j]; p[i] = (2 * q) / vv; K += p[i] * v[i]; } K /= vv; for (let i = k + 1; i < n; i++) p[i] -= K * v[i]; for (let i = k + 1; i < n; i++) for (let j = k + 1; j < n; j++) A[i][j] -= v[i] * p[j] + p[i] * v[j]; } if (n > 1) e[n - 2] = A[n - 1][n - 2]; for (let i = 0; i < n; i++) d[i] = A[i][i]; return eigTri(d, e, false).val; };
// 벌집 격자: 두 자리의 에너지 차 M, 다음 이웃 이동 t2 e^{±iφ}. 돌려주는 값은 (h0, hx, hy, hz)
export const hald = (x, y, M, t2, ph) => { const a = y / S3, b = x / 2 - y / (2 * S3), c = -x / 2 - y / (2 * S3), s = [x, -x / 2 + (S3 / 2) * y, -x / 2 - (S3 / 2) * y]; return [2 * t2 * cos(ph) * (cos(s[0]) + cos(s[1]) + cos(s[2])), cos(a) + cos(b) + cos(c), -(sin(a) + sin(b) + sin(c)), M - 2 * t2 * sin(ph) * (sin(s[0]) + sin(s[1]) + sin(s[2]))]; };
export const curv = (x, y, M, t2, ph) => { const e = 1e-3, n = (p, q) => { const h = hald(p, q, M, t2, ph), r = hypot(h[1], h[2], h[3]) || 1e-9; return [h[1] / r, h[2] / r, h[3] / r]; }, a = n(x, y), b = n(x + e, y), c = n(x - e, y), d = n(x, y + e), f = n(x, y - e), u = b.map((v, i) => (v - c[i]) / (2 * e)), w = d.map((v, i) => (v - f[i]) / (2 * e)); return (a[0] * (u[1] * w[2] - u[2] * w[1]) + a[1] * (u[2] * w[0] - u[0] * w[2]) + a[2] * (u[0] * w[1] - u[1] * w[0])) / 2; };
// 격자 게이지 방법의 천 수(아래 띠). 부호는 베리 곡률의 적분 ∫Ω/2π와 같게 맞춘다
export const chern = (M, t2, ph, n = 48) => { const G1 = [TAU, TAU / S3], G2 = [-TAU, TAU / S3], U = []; for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { const u = (i + 0.37) / n, v = (j + 0.21) / n, x = u * G1[0] + v * G2[0], y = u * G1[1] + v * G2[1], h = hald(x, y, M, t2, ph), c1 = x / 2 + (S3 / 2) * y, c2 = -x / 2 + (S3 / 2) * y, fr = 1 + cos(c1) + cos(c2), fi = -(sin(c1) + sin(c2)), E = sqrt(fr * fr + fi * fi + h[3] ** 2); let a, b; if (h[3] > 0) { a = [-fr, -fi]; b = [h[3] + E, 0]; } else { a = [h[3] - E, 0]; b = [fr, -fi]; } const N = hypot(...a, ...b); U.push([a[0] / N, a[1] / N, b[0] / N, b[1] / N]); } const L = (p, q) => { const a = U[p], b = U[q]; return atan2(a[0] * b[1] - a[1] * b[0] + a[2] * b[3] - a[3] * b[2], a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]); }; let s = 0; for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { const p = j * n + i, q = j * n + ((i + 1) % n), r = ((j + 1) % n) * n + ((i + 1) % n), t = ((j + 1) % n) * n + i; let f = L(p, q) + L(q, r) + L(r, t) + L(t, p); f = mod(f + PI, TAU) - PI; s += f; } return round(-s / TAU) + 0; };
export const ribbon = (k, n, M, t2, ph) => { const H = range(2 * n, () => new Float64Array(2 * n)), set = (i, j, v) => { H[i][j] += v; if (i !== j) H[j][i] += v; }; for (let r = 0; r < n; r++) { const a = 2 * r, b = a + 1; set(a, a, M + 2 * t2 * cos(k + ph)); set(b, b, -M + 2 * t2 * cos(k - ph)); set(a, b, 2 * cos(k / 2)); if (r < n - 1) { set(b, a + 2, 1); set(a, a + 2, 2 * t2 * cos(k / 2 - ph)); set(b, b + 2, 2 * t2 * cos(k / 2 + ph)); } } return eigSym(H); };
// 무질서한 사슬
export const lyap = (E, W, n = 3e5, seed = 11) => { const r = new RNG(seed); let a = 1, b = 0, s = 0; for (let i = 0; i < n; i++) { const c = (E - W * (r.u() - 0.5)) * a - b; b = a; a = c; if (i % 8 === 7) { const m = hypot(a, b); s += log(m); a /= m; b /= m; } } return s / n; };
export class Chain {
  constructor(n, W, seed) { const r = new RNG(seed); this.n = n; this.v = range(n, () => W * (r.u() - 0.5)); this.a = new Float64Array(n); this.b = new Float64Array(n); this.a[n >> 1] = 1; this.cr = new Float64Array(n); this.ci = new Float64Array(n); this.dr = new Float64Array(n); this.di = new Float64Array(n); }
  step(dt) { const { n, v, a, b, cr, ci, dr, di } = this, q = dt / 2; // (1 + iHq)ψ' = (1 − iHq)ψ, H = v − 이웃 이동
    for (let i = 0; i < n; i++) { const hr = v[i] * a[i] - (i ? a[i - 1] : 0) - (i < n - 1 ? a[i + 1] : 0), hi = v[i] * b[i] - (i ? b[i - 1] : 0) - (i < n - 1 ? b[i + 1] : 0); dr[i] = a[i] + q * hi; di[i] = b[i] - q * hr; } // 비대각 성분은 −iq
    let mr = 1, mi = q * v[0], D = mr * mr + mi * mi; cr[0] = (-q * mi) / D; ci[0] = (-q * mr) / D; let xr = (dr[0] * mr + di[0] * mi) / D, xi = (di[0] * mr - dr[0] * mi) / D; dr[0] = xr; di[0] = xi; for (let i = 1; i < n; i++) { mr = 1 - q * ci[i - 1]; mi = q * v[i] + q * cr[i - 1]; D = mr * mr + mi * mi; cr[i] = (-q * mi) / D; ci[i] = (-q * mr) / D; const ur = dr[i] - q * di[i - 1], ui = di[i] + q * dr[i - 1]; xr = (ur * mr + ui * mi) / D; xi = (ui * mr - ur * mi) / D; dr[i] = xr; di[i] = xi; } a[n - 1] = dr[n - 1]; b[n - 1] = di[n - 1]; for (let i = n - 2; i >= 0; i--) { a[i] = dr[i] - (cr[i] * a[i + 1] - ci[i] * b[i + 1]); b[i] = di[i] - (cr[i] * b[i + 1] + ci[i] * a[i + 1]); } }
  spread() { let s = 0, m = 0, q = 0; for (let i = 0; i < this.n; i++) { const p = this.a[i] ** 2 + this.b[i] ** 2, x = i - (this.n >> 1); s += p; m += p * x; q += p * x * x; } return { s, x2: q / s, m: m / s }; }
  // 에너지 E에 가장 가까운 고유 상태 (역반복법)
  state(E) { const { n, v } = this; let e = E, x = new Float64Array(n).fill(1); const r = new RNG(3); for (let i = 0; i < n; i++) x[i] = r.n(); for (let it = 0; it < 6; it++) { const c = new Float64Array(n), d = new Float64Array(n); let m = v[0] - e || 1e-12; c[0] = -1 / m; d[0] = x[0] / m; for (let i = 1; i < n; i++) { m = v[i] - e + c[i - 1]; if (abs(m) < 1e-13) m = 1e-13; c[i] = -1 / m; d[i] = (x[i] + d[i - 1]) / m; } for (let i = n - 2; i >= 0; i--) d[i] -= c[i] * d[i + 1]; let s = 0; for (const q of d) s += q * q; s = 1 / sqrt(s); for (let i = 0; i < n; i++) x[i] = d[i] * s; if (it >= 1) { let h = 0; for (let i = 0; i < n; i++) h += x[i] * (v[i] * x[i] - (i ? 2 * x[i - 1] : 0)); if (it < 4) e = h + 1e-11; else e = h + 1e-12; } } let h = 0; for (let i = 0; i < n; i++) h += x[i] * (v[i] * x[i] - (i ? 2 * x[i - 1] : 0)); return { E: h, x }; }
}
export default [
{ id: 'ginzburg-landau', t: '초전도체의 소용돌이', en: 'Ginzburg–Landau vortices', lv: 4, ib: [],
  s: '자기장과 온도를 바꾸며 초전도체에 자기 다발이 한 가닥씩 들어와 격자를 이루는 과정을 계산하고, 가닥의 수가 자기 선속과 맞는지 센다.',
  sim: { ar: [1.36, 0.58], p: { B: ['자기장 B/B_{c2}(0)', '', 0, 1.1, 0.01, 0.2, { d: 2 }], T: ['온도 T/T_c', '', 0, 1.2, 0.01, 0, { d: 2 }], v: ['그리는 양', { d: '초전도 전자의 밀도', p: '위상' }, 'd'] }, pre: [['소용돌이 격자', { B: 0.2, T: 0 }], ['센 자기장', { B: 0.5, T: 0 }], ['임계점 가까이', { B: 0.2, T: 0.65 }], ['자기장을 끄면', { B: 0, T: 0 }]], acts: { '급히 식히기': (s) => { s.G.seed(0.05); s.H = []; } }, init: () => ({ G: new TDGL(), H: [], V: [], w: 0 }),
    step(s, p, dt) { for (let i = 0; i < 12; i++) s.G.step(p.B, p.T); if (++s.w % 6 === 0) { s.V = s.G.rho() > 0.003 ? s.G.vort(p.B) : []; s.H.push([s.G.t, s.V.reduce((a, v) => a + v[2], 0), s.V.length]); if (s.H.length > 300) s.H.shift(); } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.62, 0.38], 14) : g.cols(g.R, [0.5, 0.5], 28), q = min(A.w, A.h), r = { x: A.x + (A.w - q) / 2, y: A.y + (A.h - q) / 2, w: q, h: q }, G = s.G, N = G.N, F = new Float64Array(N * N), m = max(0.12, 1 - p.T); for (let i = 0; i < N * N; i++) F[i] = (G.a[i] ** 2 + G.b[i] ** 2) / m; if (p.v === 'd') g.field(F, N, N, r, { map: 'seq', lo: 0, hi: 1.25 }); else g.field(F, N, N, r, { map: 'seq', lo: 0, hi: 1.2, paint: (d) => { for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const k = (N - 1 - j) * N + i, z = (j * N + i) * 4, t = atan2(G.b[k], G.a[k]), w = clamp(sqrt(F[k]) * 1.1, 0, 1); d[z] = 255 * w * (0.5 + 0.5 * cos(t)); d[z + 1] = 255 * w * (0.42 + 0.4 * cos(t - TAU / 3)); d[z + 2] = 255 * w * (0.5 + 0.5 * cos(t + TAU / 3)); d[z + 3] = 255; } } }); if (p.B === 0) for (const [x, y, n] of s.V) g.ci(r.x + (x / N) * q, r.y + q - (y / N) * q, 6, null, n > 0 ? 's2' : 's6', 2); g.re(r.x, r.y, q, q, null, 'line', 1.2); g.ln(r.x + 10, r.y + q - 12, r.x + 10 + q * (10 / 48), r.y + q - 12, 'ink', 2); g.tx('10 ξ', r.x + 14 + q * (10 / 48), r.y + q - 12, 'ink', 11.5, 'left', 'middle', 600, true);
      const [C, D] = g.nar ? g.cols(B, [0.44, 0.56], 12) : g.rows(B, [0.54, 0.46], 14), V = g.plot(C, { x: [0, 1.2], y: [0, 1.1], xl: '온도 T/T_c', yl: '자기장 B/B_{c2}(0)', nx: 3, ny: 3 }); V.area((t) => max(0, 1 - t), 's1/28', 0, 1); V.cv([[0, 1], [1, 0]], 's1', 2.4); V.cv([[0, 1.695], [1, 0]], 's1/70', 1.4, [5, 4]); V.tx('소용돌이 상태', 0.33, 0.28, 'ink', 11.5, 'center', 'middle', 600); V.tx('정상 상태', 0.92, 0.72, 'ink', 11.5, 'center', 'middle', 600); V.dot(p.T, p.B, 's2', 6); const fl = (p.B * (N * G.h) ** 2) / TAU, t0 = s.H[0]?.[0] || 0, t1 = max(t0 + 60, G.t), top = max(12, fl * 1.25, ...s.H.map((h) => max(abs(h[1]), p.B === 0 ? h[2] : 0)) ), W = g.plot(D, { x: [t0, t1], y: [0, top * 1.08], xl: '시간', yl: '소용돌이의 수', nx: 3, ny: 3 }); if (p.B > 0) W.hl(fl, 'sub', '자기 선속 ÷ Φ_0', [4, 4]); W.cv(s.H.map((h) => [h[0], p.B === 0 ? h[2] : h[1]]), 's2', 2.4);
    },
    read(s, p) { const G = s.G, fl = (p.B * (G.N * G.h) ** 2) / TAU, h = s.H.at(-1), m = G.rho(), sf = G.mid() < 2e-3 && G.t > 8, nm = m < 0.003; return [['소용돌이의 수', sf ? '–' : h ? String(p.B === 0 ? h[2] : h[1]).replace('-', '−') : '0'], ['자기 선속 ÷ Φ_0', fx(fl, 1)], ['초전도 전자의 평균 밀도', fx(m, 3)], ['상태', nm ? '정상' : sf ? '표면에만 초전도' : p.B > 0 ? '소용돌이 상태' : '초전도', nm || sf ? 'warn' : null]]; } },
  q: [['초전도체는 자기장을 밀어낸다고 배웠다. 그렇다면 자기장은 전혀 들어갈 수 없는가?', '제2종 초전도체에는 들어간다. 다만 아무 양이나 들어가지 못하고 $\\Phi_0=h/2e$만큼 묶인 가닥으로 들어간다. 가닥의 중심에서는 초전도가 깨져 있고 그 둘레로 전류가 돈다.'], ['자기장을 두 배로 늘리면 소용돌이가 더 굵어지는가, 많아지는가?', '많아진다. 한 가닥이 품는 자기 선속은 정해져 있기 때문이다. 가닥 사이가 좁아져 중심끼리 겹치게 되면 초전도가 완전히 사라진다. 그때의 자기장이 상부 임계 자기장이다.']],
  x: R`## 직관
욕조의 물이 빠질 때 생기는 소용돌이는 가운데가 비어 있다. 초전도체 속의 전류도 소용돌이를 만들고, 그 빈 가운데로 자기장이 지나간다.
## 질서 변수
초전도 전자쌍 전체를 복소수 함수 $\psi=|\psi|e^{i\theta}$ 하나로 나타낸다. $|\psi|^2$은 초전도 전자의 밀도, $\theta$는 모두가 공유하는 위상이다. 자유 에너지는
$$F=\int\left[-\alpha|\psi|^2+\frac\beta2|\psi|^4+\frac{|\boldsymbol D\psi|^2}{2m^*}\right]d^3r$$
이고 $\boldsymbol D=-i\hbar\nabla-2e\boldsymbol A$이다. $\alpha\propto T_c-T$이므로 $T_c$ 아래에서는 $\psi\ne0$이 유리하다. [[higgs|대칭 깨짐]]의 원형이 되는 이론이다.
## 선속의 양자화
소용돌이에서 멀리 떨어진 곳에서는 전류가 없으므로 $\hbar\nabla\theta=2e\boldsymbol A$이다. 한 바퀴 돌며 적분하면 $\theta$는 $2\pi$의 정수배만 변할 수 있으므로
$$\Phi=\oint\boldsymbol A\cdot d\boldsymbol l=n\frac h{2e}=n\Phi_0$$
이다. $\Phi_0=2.07\times10^{-15}$ Wb이다. 분모의 $2e$는 전자가 짝지어 있다는 증거다.
## 두 가지 길이
- 결맞음 길이 $\xi$: $\psi$가 회복되는 거리. 소용돌이 중심의 크기를 정한다.
- 침투 깊이 $\lambda$: 자기장이 스며드는 거리.

$\kappa=\lambda/\xi>1/\sqrt2$이면 경계를 만드는 데 에너지가 이득이어서 소용돌이가 생긴다(제2종). 아브리코소프가 1957년에 삼각형 격자를 예측했고 뒤에 실험으로 확인되었다.
## 상부 임계 자기장
자기장 속에서 $\psi$의 가장 낮은 운동 에너지는 [[quantum-hall|란다우 준위]]와 같은 식으로 $\hbar eB/m^*$이다. 이것이 $\alpha$를 넘으면 초전도가 사라진다.
$$B_{c2}(T)=\frac{\Phi_0}{2\pi\xi(T)^2}\propto1-\frac T{T_c}$$
이보다 센 자기장에서도 시료의 표면에는 $1.69B_{c2}$까지 얇은 초전도 층이 남는다(표면 초전도). 상도의 점선이 그 경계다.
## 응용
전류가 흐르면 소용돌이가 옆으로 밀리며 저항이 생긴다. 결함에 소용돌이를 붙들어 두면(고정) 강한 자기장에서도 저항 없이 큰 전류를 흘릴 수 있다. MRI와 핵융합 장치의 자석이 이 원리로 만들어진다.`,
  lim: '침투 깊이가 매우 큰 극한이어서 자기장이 시료 전체에서 고르다고 두었다. 이 극한에서는 하부 임계 자기장이 0이라 자기장을 완전히 밀어내는 상태가 나타나지 않는다. 시료는 한 변이 48ξ인 얇은 정사각형이고 가장자리의 영향으로 소용돌이 수가 선속보다 적다. 시간에 따른 변화는 임계 온도 근처에서만 정량적으로 옳다.', next: ['josephson', 'xy-model', 'higgs'],
  terms: [['질서 변수', 'order parameter', '질서가 생긴 정도를 나타내는 양.'], ['선속 양자', 'flux quantum', '초전도체를 지나는 자기 선속의 최소 단위. h/2e이다.'], ['제2종 초전도체', 'type-II superconductor', '자기장이 소용돌이 가닥으로 들어올 수 있는 초전도체.'], ['결맞음 길이', 'coherence length', '질서 변수가 변할 수 있는 가장 짧은 거리.'], ['아브리코소프 격자', 'Abrikosov lattice', '소용돌이들이 서로 밀어내며 이루는 삼각형 배열.']],
  how: '소용돌이의 수는 격자 한 칸을 돌 때 위상이 2π 바뀌는 곳을 세어 구한다. 자기장이 0일 때는 도는 방향이 반대인 두 종류를 다른 색으로 표시하며, 서로 만나 없어진다.' },

{ id: 'graphene', t: '그래핀과 홀데인 모형', en: 'graphene and Haldane model', lv: 4, ib: [],
  s: '벌집 격자의 전자가 질량 없는 입자처럼 행동하는 이유를 보고, 대칭을 깨는 두 가지 방법이 보통의 절연체와 위상 절연체로 갈라지는 것을 확인한다.',
  sim: { ar: [1.42, 0.6], still: true, p: { M: ['두 자리의 에너지 차이 M', '', 0, 1, 0.01, 0], t: ['다음 이웃으로의 이동 t_2', '', 0, 0.25, 0.005, 0.15, { d: 3 }], f: ['그 위상 φ', '°', -180, 180, 5, 90], v: ['오른쪽 위 그림', { b: '베리 곡률', e: '띠의 에너지' }, 'b'] }, pre: [['그래핀', { M: 0, t: 0, v: 'e' }], ['보통의 절연체', { M: 0.4, t: 0, v: 'b' }], ['홀데인 모형', { M: 0, t: 0.15, f: 90, v: 'b' }], ['바뀌는 순간', { M: 0.78, t: 0.15, f: 90, v: 'b' }]], init: () => ({}),
    c(s, p) { const k = [p.M, p.t, p.f].join(); if (s.k === k) return s; s.k = k; const f = p.f * DEG, n = 14, m = 90; s.B = range(m + 1, (i) => ribbon((TAU * i) / m, n, p.M, p.t, f)); s.n = n; const a = 3 * S3 * p.t * sin(f); s.m1 = p.M + a; s.m2 = p.M - a; s.gap = 2 * min(abs(s.m1), abs(s.m2)); { let g = Infinity; for (let j = 0; j < 40; j++) for (let i = 0; i < 40; i++) { const h = hald((i / 40) * TAU - (j / 40) * TAU, ((i + j) / 40) * (TAU / S3), p.M, p.t, f); g = min(g, 2 * hypot(h[1], h[2], h[3])); } s.gap = min(s.gap, g); } s.C = s.gap > 0.02 ? chern(p.M, p.t, f) : null; const N = 84, L = 4.9; s.N = N; s.L = L; s.F = new Float64Array(N * N); s.E = new Float64Array(N * N); let mx = 0; for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const x = -L + (2 * L * (i + 0.5)) / N, y = -L + (2 * L * (j + 0.5)) / N, h = hald(x, y, p.M, p.t, f), c = s.gap > 1e-3 ? curv(x, y, p.M, p.t, f) : 0; s.F[j * N + i] = Math.sign(c) * abs(c) ** 0.5; mx = max(mx, abs(s.F[j * N + i])); s.E[j * N + i] = hypot(h[1], h[2], h[3]); } s.mx = mx || 1; return s; },
    draw(g, s, p) {
      this.c(s, p); const [A, B] = g.nar ? g.rows(g.R, [0.52, 0.48], 14) : g.cols(g.R, [0.5, 0.5], 28), [C, D] = g.nar ? g.cols(B, [0.5, 0.5], 12) : g.rows(B, [0.56, 0.44], 16), V = g.plot(A, { x: [0, TAU], y: [-3.4, 3.4], xl: '띠 방향의 파수 k', yl: '에너지 (t)', xt: [[0, '0'], [TAU / 3, '2π/3'], [PI, 'π'], [(2 * TAU) / 3, '4π/3'], [TAU, '2π']] }), m = s.B.length - 1, top = s.C ? 's2' : 's4'; for (let q = 0; q < 2 * s.n; q++) if (q !== s.n && q !== s.n - 1) V.cv(s.B.map((v, i) => [(TAU * i) / m, v[q]]), q < s.n ? 's1/70' : 's7/70', 1.2); for (const q of [s.n - 1, s.n]) V.cv(s.B.map((v, i) => [(TAU * i) / m, v[q]]), top, 2.8); V.tx('가장자리가 있는 띠 모양 시료', PI, 3.1, 'ink', 11.5, 'center', 'middle', 600, true);
      const q = min(C.w, C.h - 6), r = { x: C.x + (C.w - q) / 2, y: C.y + (C.h - q) / 2 + 3, w: q, h: q }, P = (x, y) => [r.x + ((x + s.L) / (2 * s.L)) * q, r.y + q - ((y + s.L) / (2 * s.L)) * q]; if (p.v === 'b') g.field(s.F, s.N, s.N, r, { map: 'div', lo: -s.mx, hi: s.mx }); else g.field(s.E, s.N, s.N, r, { map: 'hot', lo: 3, hi: 0 }); const K = (4 * PI) / 3, X = range(6, (i) => P(K * cos((i * PI) / 3), K * sin((i * PI) / 3))); g.pl(X, 'ink', 1.6, { close: true }); X.forEach(([x, y], i) => { g.ci(x, y, 3.5, i % 2 ? 's6' : 's2', 'stage', 1.2); }); g.tx(p.v === 'b' ? '베리 곡률(아래 띠)' : '띠의 에너지 |E|', r.x + 6, r.y + 11, 'ink', 11.5, 'left', 'middle', 600, true); g.tx('K', X[0][0] - 12, X[0][1], 'ink', 12.5, 'center', 'middle', 700, true); g.tx("K'", X[3][0] + 13, X[3][1], 'ink', 12.5, 'center', 'middle', 700, true);
      const W = g.plot(D, { x: [-180, 180], y: [0, 7], xl: '위상 φ (°)', yl: 'M/t_2', xt: [[-180], [-90], [0], [90], [180]], ny: 3 }); W.area((x) => 3 * S3 * abs(sin(x * DEG)), 's2/28', 0, 180); W.area((x) => 3 * S3 * abs(sin(x * DEG)), 's6/28', -180, 0); W.fn((x) => 3 * S3 * abs(sin(x * DEG)), 'ink', 1.8); W.tx('C = +1', 90, 2, 'ink', 12, 'center', 'middle', 700); W.tx('C = −1', -90, 2, 'ink', 12, 'center', 'middle', 700); W.tx('C = 0', 0, 5.9, 'ink', 12, 'center', 'middle', 700); if (p.t > 0) W.dot(p.f, min(6.9, p.M / p.t), 's1', 6);
    },
    read(s, p) { this.c(s, p); return [['천 수 C', s.C == null ? '정해지지 않음' : (s.C > 0 ? '+' : '') + String(s.C).replace('-', '−'), s.C ? 'warn' : null], ['띠틈', fx(s.gap, 2) + ' t'], ['K와 K′의 질량', `${fx(s.m1, 2)}, ${fx(s.m2, 2)}`], ['가장자리 상태', s.C == null ? '–' : s.C ? '띠틈을 가로지른다' : '가로지르지 않는다']]; } },
  q: [['그래핀의 전자는 왜 질량이 없는 것처럼 행동하는가?', '두 띠가 K와 K′ 점에서 뾰족하게 만나고 그 근처의 에너지가 $E=\\pm\\hbar v|\\boldsymbol q|$로 운동량에 비례하기 때문이다. 빛의 $E=pc$와 같은 꼴이다. 두 자리가 똑같다는 대칭이 틈이 벌어지는 것을 막는다.'], ['두 자리의 에너지를 다르게 하면 틈이 열린다. 위상을 가진 다음 이웃 이동을 넣어도 틈이 열린다. 두 절연체는 같은 것인가?', '다르다. 앞의 것은 K와 K′의 질량 부호가 같고 천 수가 0이다. 뒤의 것은 부호가 반대이고 천 수가 ±1이어서, 틈을 닫지 않고는 서로 바꿀 수 없다. 그 증거가 가장자리를 따라 한 방향으로만 흐르는 상태다.']],
  x: R`## 직관
끈을 매듭짓지 않은 고리와 매듭지은 고리는 길이도 재료도 같을 수 있지만, 자르지 않고는 서로 바꿀 수 없다. 전자의 띠에도 이런 매듭이 있고, 그것을 세는 정수가 천 수다.
## 벌집 격자
단위 격자에 A, B 두 자리가 있으므로 파수마다 $2\times2$ 행렬이 된다.
$$H(\boldsymbol k)=\begin{pmatrix}M&f(\boldsymbol k)\\f^*(\boldsymbol k)&-M\end{pmatrix},\qquad f=t\sum_{i=1}^3e^{i\boldsymbol k\cdot\boldsymbol\delta_i}$$
$f(\boldsymbol k)=0$인 점이 브릴루앙 구역의 꼭짓점 K와 K′이다. 그 근처에서 전개하면
$$H\approx\hbar v(\pm q_x\sigma_x+q_y\sigma_y)+m\sigma_z$$
로 2차원 [[dirac|디랙 방정식]]이 된다. 그래핀에서 $v\approx10^6$ m/s로 빛의 속력의 약 1/300이다.
## 틈을 여는 두 가지 방법
- 두 자리의 에너지를 $\pm M$으로 다르게 한다. K와 K′의 질량이 모두 $M$이다. 육방정 질화붕소가 이런 절연체다.
- 홀데인(1988)은 다음 이웃으로 건너뛸 때 위상 $\pm\phi$를 얻게 했다. 자기 선속의 합은 0이지만 시간 되짚기 대칭이 깨진다. 두 점의 질량이
$$m_\pm=M\pm3\sqrt3\,t_2\sin\phi$$
가 되어 부호가 달라질 수 있다.

## 천 수
아래 띠의 베리 곡률 $\Omega$를 구역 전체에서 더하면 정수가 된다.
$$C=\frac1{2\pi}\int\Omega\,d^2k=\frac12\left[\text{sgn}(m_+)-\text{sgn}(m_-)\right]$$
질량이 있는 디랙 점 하나는 $\pm\frac12$을 기여한다. 천 수는 홀 전도도 $\sigma_{xy}=Ce^2/h$로 측정된다. 바깥 자기장이 없는데도 [[quantum-hall|양자 홀 효과]]가 생기는 것이다.
## 가장자리 상태
천 수가 다른 두 물질의 경계에서는 질량이 0을 지나야 하므로 틈이 닫힌다. 그 결과 가장자리를 따라 한쪽으로만 흐르는 상태가 생긴다. 되돌아갈 상태가 없어 불순물이 있어도 산란되지 않는다.
## 실현
홀데인 모형은 2013년 자성을 띤 위상 절연체 박막에서 관측된 양자 이상 홀 효과와, 2014년 빛으로 만든 격자에 가둔 원자 실험으로 이어졌다.`,
  lim: '이웃으로 건너뛰는 세기 t를 에너지의 단위로 한다. 전자끼리의 반발과 스핀은 무시했다. 띠 모양 시료의 폭이 14줄로 좁아 양쪽 가장자리 상태가 조금 섞인다. 베리 곡률은 약한 부분도 보이도록 제곱근으로 바꾸어 색을 입혔다. 천 수의 부호는 위상과 방향을 정하는 관례에 따라 달라진다.', next: ['quantum-hall', 'ssh', 'dirac'],
  terms: [['디랙 점', 'Dirac point', '두 띠가 뾰족하게 만나는 점.'], ['천 수', 'Chern number', '띠의 위상적 성질을 나타내는 정수.'], ['베리 곡률', 'Berry curvature', '파수가 변할 때 상태의 위상이 꼬이는 정도.'], ['가장자리 상태', 'edge state', '물질의 경계를 따라서만 존재하는 전자 상태.'], ['시간 되짚기 대칭', 'time-reversal symmetry', '시간을 거꾸로 돌려도 법칙이 같은 성질.']],
  how: '왼쪽은 지그재그 가장자리를 가진 띠 모양 시료의 에너지다. 가운데 두 줄을 굵게 그렸고 천 수가 0이 아니면 주황색이 된다. 오른쪽 아래는 홀데인의 상도다.' },

{ id: 'anderson', t: '앤더슨 국소화', en: 'Anderson localization', lv: 4, ib: [],
  s: '무질서한 사슬에 전자를 놓아 퍼지다가 멈추는 것을 확인하고, 고유 상태가 지수 함수로 줄어드는 길이를 재어 이론과 비교한다.',
  sim: { ar: [1.4, 0.6], re: true, p: { m: ['볼 것', { d: '퍼지는 파동', e: '고유 상태' }, 'd'], W: ['무질서의 세기 W/t', '', 0, 6, 0.1, 2], E: ['에너지 E/t', '', -1.9, 1.9, 0.05, 0, { if: (p) => p.m === 'e' }], s: ['시료 번호', '', 1, 20, 1, 1] }, pre: [['깨끗한 사슬', { m: 'd', W: 0 }], ['약한 무질서', { m: 'd', W: 1 }], ['센 무질서', { m: 'd', W: 4 }], ['고유 상태', { m: 'e', W: 2, E: 0 }]],
    init(p) { const n = 601, C = range(p.m === 'd' ? 12 : 1, (i) => new Chain(n, p.W, p.s * 100 + i)), L = p.W ? lyap(p.m === 'e' ? p.E : 0, p.W) : 0; return { C, L, t: 0, u: 0, H: [[0, 0]], S: p.m === 'e' ? C[0].state(p.E) : null }; },
    step(s, p, dt, api) { if (p.m === 'e') return api.stop(); for (let i = 0; i < 3; i++) { for (const c of s.C) c.step(0.2); s.u += 0.2; } s.H.push([s.u, sqrt(s.C.reduce((a, c) => a + c.spread().x2, 0) / s.C.length)]); if (s.u > (p.W < 0.6 ? 110 : 320)) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.46, 0.54], 14), [C, D] = p.m === 'd' ? (g.nar ? g.rows(B, [0.5, 0.5], 12) : g.cols(B, [0.5, 0.5], 28)) : [B, null], c = s.C[0], n = c.n, h = n >> 1, d = s.S ? s.S.x.map((v) => v * v) : range(n, (i) => c.a[i] ** 2 + c.b[i] ** 2), xi = s.L > 0 ? 1 / s.L : Infinity, z = p.m === 'e' ? h : clamp(p.W ? 7 * xi : h, 60, h), x0 = p.m === 'e' ? 0 : 0, top = max(...d) * 1.15, V = g.plot(A, { x: [-z, z], y: [0, top], xl: '위치 (격자점)', yl: '확률 |ψ|²', noy: true }); V.cl(() => { const y0 = V.Y(0), u = V.b.h * 0.2; for (let i = 0; i < n; i++) { const x = i - h; if (abs(x) > z || !p.W) continue; const q = (c.v[i] / 6) * u * 2; g.re(V.X(x) - max(0.5, V.sx * 0.4), y0 - V.b.h * 0.24 - max(q, 0), max(1, V.sx * 0.8), abs(q), 'sub/45'); } }); V.cv(range(n, (i) => [i - h, d[i]]), 's1', 2, null, 's1/30'); if (p.W) V.tx('회색: 자리마다의 에너지', -z * 0.98, top * 0.93, 'sub', 11.5);
      let pk = h; if (s.S) for (let i = 0; i < n; i++) if (d[i] > d[pk]) pk = i; const lo = -14, U = g.plot(C, { x: [-z, z], y: [lo, 0.3], xl: '위치 (격자점)', yl: 'log_{10}|ψ|²', ny: 4 }); U.cv(range(n, (i) => [i - h, log10(d[i] + 1e-30)]), 's1', 1.6); if (p.W) { const m = log10(d[pk] + 1e-30), b = p.m === 'e' ? m : -0.6, k = (-2 * s.L) / Math.LN10; U.cv([[-h, b + k * (pk + 0)], [pk - h, b], [h, b + k * (n - 1 - pk)]], 's2', 2.4, [6, 4]); U.tx('기울기 −2/ξ', z * 0.96, -1.2, 'ink', 11.5, 'right', 'middle', 600, true); } if (!D) return; const T = p.W < 0.6 ? 110 : 320, ym = p.W ? max(8, ...s.H.map((q) => q[1])) * 1.6 : 160, W = g.plot(D, { x: [0, T], y: [0, ym], xl: '시간 (ħ/t)', yl: '퍼진 거리 (격자점)' }); W.fn((t) => sqrt(2) * t, 'sub', 1.6, [5, 4]); W.cv(s.H, 's1', 2.6); if (xi < ym) W.hl(xi, 's2', '국소화 길이 ξ', [6, 4]); W.tx('무질서가 없을 때', min(T * 0.5, (ym / sqrt(2)) * 0.62), ym * 0.93, 'ink', 11.5, 'left', 'middle', 500, true);
    },
    read(s, p) { const E = p.m === 'e' ? p.E : 0, a = p.W ? (24 * (4 - E * E)) / (p.W * p.W) : Infinity; return [['국소화 길이 ξ(전달 행렬)', p.W ? fx(1 / s.L, 1) + '칸' : '∞'], ['약한 무질서의 근사식', p.W ? fx(a, 1) + '칸' : '∞'], p.m === 'd' ? ['지금까지 퍼진 거리', fx(s.H.at(-1)[1], 1) + '칸'] : ['찾은 고유 에너지', fx(s.S.E, 4) + ' t'], ['전도', p.W ? '긴 시료는 절연체' : '도체', p.W ? 'warn' : null]]; } },
  q: [['전자의 에너지가 모든 장애물보다 높으면 전자는 아무리 멀어도 나아갈 수 있는가?', '1차원에서는 그렇지 않다. 장애물마다 조금씩 반사된 파동이 겹쳐 간섭하고, 충분히 긴 거리에서는 되돌아오는 파동이 이긴다. 에너지로 막히는 것이 아니라 간섭으로 갇히는 것이다.'], ['무질서를 절반으로 줄이면 국소화 길이는 두 배가 되는가?', '네 배가 된다. 반사가 일어날 확률이 무질서의 제곱에 비례하므로 $\\xi\\propto1/W^2$이다.']],
  x: R`## 직관
안개 낀 숲에서 손전등을 비추면 빛이 여러 나무에 부딪혀 제멋대로 퍼진다. 알갱이라면 비틀거리며 조금씩 멀리 간다. 파동이라면 모든 경로가 간섭하고, 어떤 조건에서는 확산 자체가 멈춘다.
## 모형
자리마다 에너지 $\varepsilon_n$이 $[-W/2,W/2]$에서 무작위로 정해진 사슬이다.
$$i\hbar\frac{d\psi_n}{dt}=\varepsilon_n\psi_n-t(\psi_{n+1}+\psi_{n-1})$$
$W=0$이면 파동은 $\sqrt2\,t$에 비례해 퍼진다. $W>0$이면 처음에는 퍼지다가 $\xi$ 정도의 폭에서 멈춘다.
## 국소화 길이
정상 상태의 식을 이웃한 두 값의 전달로 쓰면
$$\begin{pmatrix}\psi_{n+1}\\\psi_n\end{pmatrix}=\begin{pmatrix}(\varepsilon_n-E)/t&-1\\1&0\end{pmatrix}\begin{pmatrix}\psi_n\\\psi_{n-1}\end{pmatrix}$$
이다. 무작위 행렬을 계속 곱하면 길이가 거의 언제나 지수 함수로 자란다(퓌르스텐베르크 정리). 그 자라는 비율이 [[lorenz|랴푸노프 지수]] $\gamma$이고
$$\xi=\frac1\gamma\approx\frac{24(4t^2-E^2)}{W^2}$$
이다. 한가운데($E=0$)에서는 이 근사가 조금 어긋나 실제로는 약 $105\,t^2/W^2$이다.
## 되돌아오는 경로
어떤 고리를 도는 경로와 그것을 거꾸로 도는 경로는 위상이 정확히 같다. 둘이 보강 간섭하면 출발점으로 돌아올 확률이 고전적인 값의 두 배가 된다. 이 효과가 확산을 늦추는 출발점이다. 자기장을 걸면 두 경로의 위상이 달라져 국소화가 약해진다.
## 차원에 따라
| 차원 | 결과 |
|---|---|
| 1차원 | 아무리 약한 무질서에도 모두 국소화된다 |
| 2차원 | 보통 모두 국소화되지만 길이가 지수적으로 길다 |
| 3차원 | $W_c\approx16.5\,t$에서 금속–절연체 전이가 있다 |

절대 0도에서 시료의 전기 저항이 길이에 비례하지 않고 지수 함수로 커지는 것이 국소화된 상태의 특징이다.
## 파동의 보편적 성질
전자가 아니어도 된다. 1958년 앤더슨의 예측 뒤에 빛, 소리, 차가운 원자에서 국소화가 직접 관측되었다.`,
  lim: '전자끼리의 상호작용과 진동이 없는 절대 0도의 사슬이다. 온도가 있으면 전자가 포논의 도움으로 건너뛰어 전도가 살아난다. 퍼진 거리는 서로 다른 시료 12개의 평균이고, 위의 그림은 그 가운데 하나다. 시료의 길이는 601칸이다.', next: ['percolation', 'phonon', 'brownian'],
  terms: [['국소화', 'localization', '파동이 한정된 영역에 갇혀 퍼지지 않는 현상.'], ['국소화 길이', 'localization length', '진폭이 1/e로 줄어드는 거리.'], ['전달 행렬', 'transfer matrix', '이웃한 자리의 진폭을 이어 주는 행렬.'], ['보강 간섭', 'constructive interference', '두 파동이 같은 위상으로 만나 커지는 것.']],
  how: '크랭크–니컬슨 방법으로 시간에 따라 푼다. 주황색 점선은 난수로 만든 행렬 30만 개를 곱해 얻은 국소화 길이의 기울기다. t는 이웃으로 건너뛰는 세기이며 에너지의 단위다.' },
];

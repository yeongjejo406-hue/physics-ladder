import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, fx, sig, mod, exp, log, log2, log10, floor, ceil, round, atan2, atan, asin, RNG, fft } from '../core/util.js';
const R = String.raw;
export const grov = (N, M) => { const t = asin(sqrt(M / N)); return { t, k: max(0, floor(PI / (4 * t))), P: (k) => sin((2 * k + 1) * t) ** 2 }; };
// 순수 위상 결어긋남: 환경 스핀 하나마다 cos(gt) − i cosθ sin(gt)
export const coh = (G, th, t) => { let a = 1, b = 0; const c = cos(th * DEG); for (const g of G) { const x = cos(g * t), y = -c * sin(g * t); [a, b] = [a * x - b * y, a * y + b * x]; } return [a, b]; };
export const ent = (r) => { const h = (q) => (q > 1e-12 ? -q * log2(q) : 0); return h((1 + r) / 2) + h((1 - r) / 2); };
// 란다우–제너: H = ½[[ε, Δ], [Δ, −ε]]. 중간점의 H로 정확한 회전을 이어 붙인다
export const lzStep = (c, e, D, h) => { const w = hypot(e, D) / 2, s = w ? sin(w * h) / w : h, k = cos(w * h), [a, b, x, y] = c, A = e / 2, B = D / 2; return [k * a + s * (A * b + B * y), k * b - s * (A * a + B * x), k * x + s * (B * b - A * y), k * y - s * (B * a - A * x)]; };
export const lzUp = (c, e, D) => { const t = atan2(D, e) / 2, C = cos(t), S = sin(t); return (C * c[0] + S * c[2]) ** 2 + (C * c[1] + S * c[3]) ** 2; };
export const lzGround = (e, D) => { const t = atan2(D, e) / 2; return [-sin(t), 0, cos(t), 0]; };
export const LZE = 14; export const lzEps = (t, p) => { const T1 = (LZE + (p.k === 'd' ? p.A : LZE)) / p.v; return p.k === 'd' && t > T1 ? p.A - p.v * (t - T1) : -LZE + p.v * t; };
export const lzT = (p) => (p.k === 'd' ? (2 * (LZE + p.A)) / p.v : (2 * LZE) / p.v);
export const lzRun = (p, n = 0) => { const T = lzT(p), N = n || ceil(T / 0.02), h = T / N; let c = lzGround(-LZE, p.D); for (let i = 0; i < N; i++) c = lzStep(c, lzEps((i + 0.5) * h, p), p.D, h); return lzUp(c, lzEps(T, p), p.D); };
// 구면 베셀 함수 j_l, n_l (l = 0…L)과 도함수
export const sph = (x, L) => { const n = [-cos(x) / x], j = new Array(L + 2).fill(0); n.push(n[0] / x - sin(x) / x); for (let l = 1; l <= L; l++) n.push(((2 * l + 1) / x) * n[l] - n[l - 1]); const S = L + 14 + ceil(x); let a = 0, b = 1e-280; const J = new Array(S + 1); for (let l = S; l >= 0; l--) { J[l] = b; const c = ((2 * l + 1) / x) * b - a; a = b; b = c; if (abs(b) > 1e220) { b *= 1e-220; a *= 1e-220; for (let q = l; q <= S; q++) J[q] *= 1e-220; } } const j0 = sin(x) / x, j1 = j0 / x - cos(x) / x, f = abs(j0) > abs(j1) ? j0 / J[0] : j1 / J[1]; for (let l = 0; l <= L + 1; l++) j[l] = J[l] * f; return { j, n, dj: (l) => (l ? j[l - 1] - ((l + 1) / x) * j[l] : -j[1]), dn: (l) => (l ? n[l - 1] - ((l + 1) / x) * n[l] : -n[1]) }; };
export const shifts = (k, g, hard, L) => { const o = sph(k, L); if (hard) return range(L + 1, (l) => ({ d: atan2(o.j[l], o.n[l]), t: 0 })).map((q, l) => ({ d: atan(o.j[l] / o.n[l]) })); const K = sqrt(k * k + g * g), i = sph(K, L); return range(L + 1, (l) => { const a = k * o.dj(l) * i.j[l] - K * o.j[l] * i.dj(l), b = k * o.dn(l) * i.j[l] - K * o.n[l] * i.dj(l); return { d: atan(a / b) }; }); };
// 우물에 묶인 상태의 수: 문턱 조건 j_{l−1}(g) = 0의 해를 센다
export const bound = (g, l, hard) => { if (hard) return 0; if (l === 0) return floor(g / PI + 0.5); let n = 0, a = null; for (let x = 0.05; x <= g; x += 0.02) { const v = sph(x, l).j[l - 1]; if (a != null && a * v < 0) n++; a = v; } return n; };
export const xsec = (k, g, hard) => { const L = ceil(k) + 7; return shifts(k, g, hard, L).map((q, l) => ((4 * (2 * l + 1)) / (k * k)) * sin(q.d) ** 2); }; // πa² 단위
// 1차원 디랙 방정식: 분리 연산자 방법. ħ = c = 1
export class Dirac {
  constructor(m, V, N = 1024, L = 90) { Object.assign(this, { m, N, L, h: L / N, t: 0 }); this.x = range(N, (i) => (i - N / 2) * this.h); this.p = range(N, (i) => (TAU * (i <= N / 2 ? i : i - N)) / L); this.V = this.x.map(V); this.a = [new Float64Array(N), new Float64Array(N)]; this.b = [new Float64Array(N), new Float64Array(N)]; }
  packet(x0, p0, w, sp) { const { N, a, b, x, p, m } = this; for (let i = 0; i < N; i++) { const g = exp(-((x[i] - x0) ** 2) / (4 * w * w)); a[0][i] = g * cos(p0 * x[i]); a[1][i] = g * sin(p0 * x[i]); } if (sp === 'z') { b[0].set(a[0]); b[1].set(a[1]); } else { fft(a[0], a[1]); for (let i = 0; i < N; i++) { const E = sqrt(p[i] ** 2 + m * m) || 1e-12, u = E + m, q = hypot(u, p[i]) || 1; b[0][i] = (a[0][i] * p[i]) / q; b[1][i] = (a[1][i] * p[i]) / q; a[0][i] *= u / q; a[1][i] *= u / q; } fft(a[0], a[1], true); fft(b[0], b[1], true); } const s = 1 / sqrt(this.norm()); for (const f of [...a, ...b]) for (let i = 0; i < N; i++) f[i] *= s; }
  norm() { let s = 0; for (let i = 0; i < this.N; i++) s += this.a[0][i] ** 2 + this.a[1][i] ** 2 + this.b[0][i] ** 2 + this.b[1][i] ** 2; return s * this.h; }
  pot(dt) { for (let i = 0; i < this.N; i++) { const v = this.V[i]; if (!v) continue; const c = cos(v * dt), s = -sin(v * dt); for (const f of [this.a, this.b]) { const x = f[0][i], y = f[1][i]; f[0][i] = x * c - y * s; f[1][i] = x * s + y * c; } } }
  step(dt) { const { N, a, b, p, m } = this; this.pot(dt / 2); fft(a[0], a[1]); fft(b[0], b[1]); for (let i = 0; i < N; i++) { const E = sqrt(p[i] ** 2 + m * m), c = cos(E * dt), s = E ? sin(E * dt) / E : dt, ms = m * s, ps = i === N / 2 ? 0 : p[i] * s, [ar, ai, br, bi] = [a[0][i], a[1][i], b[0][i], b[1][i]]; a[0][i] = c * ar + ms * ai + ps * bi; a[1][i] = c * ai - ms * ar - ps * br; b[0][i] = c * br - ms * bi + ps * ai; b[1][i] = c * bi + ms * br - ps * ar; } fft(a[0], a[1], true); fft(b[0], b[1], true); this.pot(dt / 2); this.t += dt; }
  mean() { let s = 0, v = 0, T = 0; const { N, a, b, x, h } = this; for (let i = 0; i < N; i++) { const q = a[0][i] ** 2 + a[1][i] ** 2 + b[0][i] ** 2 + b[1][i] ** 2; s += q * x[i]; if (x[i] > 0) T += q; v += 2 * (a[0][i] * b[0][i] + a[1][i] * b[1][i]); } return { x: s * h, v: v * h, T: T * h }; }
}
export const klein = (E, m, V0) => { const p = sqrt(E * E - m * m), W = E - V0; if (abs(W) <= m) return 0; const q = Math.sign(W) * sqrt(W * W - m * m), k = m === 0 ? 1 : (q * (E + m)) / ((W + m) * p); return (4 * k) / (1 + k) ** 2; };
export default [
{ id: 'grover', t: '그로버 검색: 양자 알고리즘', en: 'Grover search algorithm', lv: 3, ib: [],
  s: '정답의 진폭을 뒤집고 평균에 대해 되비추는 두 단계를 반복해, 확률이 자라다가 지나치면 다시 줄어드는 과정을 본다.',
  sim: { ar: [1.36, 0.58], re: true, p: { n: ['큐비트의 수', '', 2, 6, 1, 4], M: ['정답의 수', '', 1, 4, 1, 1, { if: (p) => p.n > 2 }] }, pre: [['4개 가운데 하나', { n: 2, M: 1 }], ['16개 가운데 하나', { n: 4, M: 1 }], ['64개 가운데 하나', { n: 6, M: 1 }], ['64개 가운데 넷', { n: 6, M: 4 }]], acts: { 측정: (s, p, api) => { let u = s.r.u(), i = 0; const N = s.a.length; while (i < N - 1 && (u -= s.a[i] ** 2) > 0) i++; s.meas = i; api.stop(); } },
    init: (p) => { const N = 2 ** p.n, M = p.n > 2 ? p.M : 1, r = new RNG(p.n * 7 + M), S = new Set(); while (S.size < M) S.add(floor(r.u() * N)); return { N, M, S, a: new Array(N).fill(1 / sqrt(N)), b: null, u: 0, k: 0, h: 0, r: new RNG(2), P: [[0, M / N]], meas: null }; },
    step(s, p, dt, api) { if (s.meas != null) return api.stop(); const g = grov(s.N, s.M); s.u += dt * (g.k > 4 ? 1.5 : 0.9); if (!s.b) { if (s.u < 0.5) return; s.u = 0; const f = s.a.map((v, i) => (s.S.has(i) ? -v : v)); if (s.h === 0) s.b = f; else { const m = s.a.reduce((x, y) => x + y, 0) / s.N; s.mean = m; s.b = s.a.map((v) => 2 * m - v); } return; } if (s.u >= 1) { s.a = s.b; s.b = null; s.u = 0; s.mean = null; if (s.h === 1) { s.k++; s.P.push([s.k, [...s.S].reduce((q, i) => q + s.a[i] ** 2, 0)]); if (s.k >= max(3, 2 * g.k + 1)) api.stop(); } s.h = 1 - s.h; } },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.5, 0.5], 16), N = s.N, e = s.b ? (1 - cos(PI * min(1, s.u))) / 2 : 0, v = s.a.map((x, i) => (s.b ? x + (s.b[i] - x) * e : x)), V = g.plot(A, { x: [0, N], y: [-1.05, 1.05], yl: s.meas != null ? '측정 결과' : s.h === 0 ? '진폭 (1단계: 정답의 부호를 뒤집는다)' : '진폭 (2단계: 평균에 대해 되비춘다)', xt: [], ny: 4 }), w = V.sx; v.forEach((x, i) => g.re(V.X(i) + w * 0.12, V.Y(0), w * 0.76, V.Y(x) - V.Y(0), s.S.has(i) ? 's2' : 's1')); if (s.mean != null) { V.hl(s.mean, 's4', '평균'); } else V.hl(v.reduce((a, b) => a + b, 0) / N, 's4/70'); if (s.meas != null) { const x = V.X(s.meas + 0.5); g.ar(x, V.b.y + 10, x, V.Y(max(0, v[s.meas])) - 6, 'ink', 3); g.tx(s.S.has(s.meas) ? '정답' : '오답', x, V.b.y + 3, 'ink', 13, 'center', 'middle', 700, true); }
      const [C, D] = g.nar ? g.cols(B, [0.36, 0.64], 12) : g.cols(B, [0.3, 0.7], 28), q = grov(N, s.M), r = min(C.w - 8, C.h - 26) / 2, X = C.x + C.w / 2, Y = C.y + C.h / 2 + 6; g.ci(X, Y, r, null, 'line', 1); g.ln(X, Y, X + r, Y, 'line', 1.3); g.ln(X, Y, X, Y - r, 'line', 1.3); const dir = (t, c, wd) => g.ar(X, Y, X + r * cos(t), Y - r * sin(t), c, wd); dir(q.t, 'sub', 1.6); const th = (2 * s.k + 1) * q.t, now = s.b ? (s.h === 0 ? th * 1 - 2 * th * e : -th + (th + 2 * q.t + th) * e) : s.h === 1 ? -th : th; dir(now, 's2', 3.2); g.tx('정답', X, Y - r - 9, 'ink', 11.5, 'center'); g.tx('오답', X + r - 4, Y + 11, 'ink', 11.5, 'right');
      const K = max(3, 2 * q.k + 1), W = g.plot(D, { x: [0, K], y: [0, 1.08], xl: '반복한 횟수', yl: '정답이 나올 확률', nx: min(K, 6), ny: 3 }); W.fn((k) => q.P(k), 's2/60', 1.6, [5, 4]); W.fn((k) => min(1, (k * s.M) / N), 'sub', 1.6, [2, 4]); for (const [k, y] of s.P) W.dot(k, y, 's2', 4.6); g.leg([['그로버', 's2'], ['고전', 'sub', true]], W.b.x + W.b.w, W.b.y - 11, 'right');
    },
    read(s, p) { const g = grov(s.N, s.M); return [['반복한 횟수', String(s.k)], ['정답이 나올 확률', fx(s.P.at(-1)[1] * 100, 1) + '%'], ['가장 좋은 횟수', `${g.k}번 (${fx(g.P(g.k) * 100, 1)}%)`], ['고전 탐색의 평균 질문 수', fx((s.N + 1) / (s.M + 1), 1) + '번']]; } },
  q: [['양자 컴퓨터는 모든 답을 동시에 확인하므로 한 번에 정답을 찾는가?', '아니다. 모든 입력을 겹쳐 계산해도 측정하면 하나만 무작위로 나온다. 정답의 진폭을 키우는 간섭 과정이 필요하고, 그 횟수가 $\\sqrt N$에 비례한다.'], ['반복을 많이 할수록 정답이 나올 확률이 계속 커지는가?', '아니다. 상태 벡터가 일정한 각도로 회전하므로 정답 방향을 지나치면 다시 멀어진다. 알맞은 횟수에서 멈춰야 한다.']],
  x: R`## 직관
정렬되지 않은 전화번호부에서 번호로 이름을 찾으려면 평균 절반을 뒤져야 한다. 양자 컴퓨터는 답의 후보를 파동처럼 겹쳐 놓고, 정답에서는 보강되고 오답에서는 상쇄되도록 간섭을 일으킨다.
## 알고리즘
처음에 $N=2^n$개의 상태를 고르게 겹친다. 그다음 두 단계를 되풀이한다.
1. 오라클: 정답의 진폭만 부호를 바꾼다. $O|x\rangle=(-1)^{f(x)}|x\rangle$
2. 확산: 모든 진폭을 평균에 대해 되비춘다. $a_x\to2\bar a-a_x$

첫 단계 뒤에는 정답만 평균보다 훨씬 아래에 있으므로, 되비추면 평균보다 훨씬 위로 올라간다.
## 기하학적 의미
정답들의 고른 겹침 $|w\rangle$와 오답들의 고른 겹침 $|r\rangle$이 만드는 평면만 보면 된다. 처음 상태는 $|r\rangle$에서 각도 $\theta$만큼 떨어져 있고
$$\sin\theta=\sqrt{\frac MN}$$
이다. 두 번의 반사를 이어서 하면 회전이 된다. 한 번 반복할 때마다 $2\theta$씩 돌아
$$P_k=\sin^2\big((2k+1)\theta\big)$$
이다. $P_k\approx1$이 되는 횟수는
$$k\approx\frac\pi{4\theta}\approx\frac\pi4\sqrt{\frac NM}$$
이다.
## 얼마나 빠른가
고전 탐색은 약 $N/2$번, 그로버 검색은 약 $0.79\sqrt N$번 묻는다. $N=10^{12}$이면 5천억 번과 79만 번의 차이다. 지수적인 가속은 아니며, 어떤 양자 알고리즘도 구조가 없는 탐색을 $\sqrt N$보다 빨리 할 수 없다는 것이 증명되어 있다.
## 필요한 것
중간에 [[decoherence|결맞음]]을 잃으면 간섭이 사라지고 고전 탐색과 같아진다.`,
  lim: '오차가 없는 이상적인 양자 컴퓨터를 상태 벡터로 계산했다. 오라클을 회로로 만드는 비용은 세지 않았다. 정답의 수를 미리 알지 못하면 멈출 때를 정하는 별도의 방법이 필요하다.', next: ['decoherence', 'bell', 'bloch'],
  terms: [['큐비트', 'qubit', '두 상태의 겹침을 가질 수 있는 양자 정보의 단위.'], ['오라클', 'oracle', '정답인지 아닌지를 판정해 부호로 표시하는 연산.'], ['진폭 증폭', 'amplitude amplification', '원하는 상태의 진폭을 반사 두 번으로 키우는 방법.'], ['간섭', 'interference', '진폭이 더해져 커지거나 상쇄되는 현상.']],
  how: '막대는 후보마다의 진폭이고 주황색이 정답이다. 왼쪽 아래의 화살표는 정답과 오답이 만드는 평면에서의 상태다. 측정 단추를 누르면 확률에 따라 결과 하나가 나온다.' },

{ id: 'decoherence', t: '결어긋남: 고전 세계가 나타나는 이유', en: 'decoherence', lv: 4, ib: [],
  s: '큐비트를 환경의 스핀 여러 개와 상호작용시켜 간섭무늬가 사라지는 과정을 정확히 계산하고, 환경이 크면 되돌아오지 않는 이유를 확인한다.',
  sim: { ar: [1.4, 0.6], re: true, p: { N: ['환경 스핀의 수', '', 1, 40, 1, 12], q: ['환경 스핀의 처음 방향', '°', 0, 90, 5, 90], s: ['결합 세기의 흩어짐', '', 0, 1, 0.05, 0.6] }, pre: [['스핀 하나', { N: 1, q: 90, s: 0 }], ['작은 환경: 되살아남', { N: 4, q: 90, s: 0 }], ['큰 환경', { N: 30, q: 90, s: 0.6 }], ['기록하지 못하는 환경', { N: 12, q: 0, s: 0.6 }]], init: (p) => { const r = new RNG(6); return { G: range(p.N, () => 1 + p.s * (2 * r.u() - 1)), u: 0 }; }, step(s, p, dt, api) { s.u += dt * 0.75; if (s.u > 10) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.42, 0.58], 14) : g.cols(g.R, [0.44, 0.56], 28), [C, D] = g.rows(B, [0.6, 0.4], 14), N = p.N, X = A.x + A.w / 2, Y = A.y + A.h / 2, sq = min(A.w, A.h), rg = sq * 0.38, rings = N <= 14 ? [N] : N <= 28 ? [ceil(N * 0.62), N - ceil(N * 0.62)] : [ceil(N * 0.45), ceil(N * 0.33), N - ceil(N * 0.45) - ceil(N * 0.33)], cr = min(sq * 0.085, (rg * PI) / max(rings[0], 6) * 0.82, rings.length > 1 ? sq * 0.052 : 1e9), se = sin(p.q * DEG); let k = 0; rings.forEach((n, i) => { const R0 = rg * (1 - 0.29 * i); for (let j = 0; j < n; j++, k++) { const a = (TAU * (j + (i % 2) * 0.5)) / n - PI / 2, x = X + R0 * cos(a), y = Y + R0 * sin(a), t = s.G[k] * s.u, q = cr * 0.92 * max(0.12, se); g.ci(x, y, cr, 'grid/45', 'line', 1); g.ln(x, y, x + q * cos(t - PI / 2), y + q * sin(t - PI / 2), 's1', 2.2); g.ln(x, y, x + q * cos(-t - PI / 2), y + q * sin(-t - PI / 2), 's2', 2.2); } }); const c0 = max(13, sq * 0.06); g.ci(X, Y, c0, 'stage', 'ink', 2); g.tx('0+1', X, Y, 'ink', 12, 'center', 'middle', 700); g.leg([['큐비트가 0일 때', 's1'], ['1일 때', 's2']], g.nar ? A.x : A.x + A.w / 2 - 92, A.y + 6, 'left', g.nar);
      const V = g.plot(C, { x: [0, 10], y: [0, 1.06], xl: '시간 (1/g)', yl: '결맞음 |r|' }), G2 = s.G.reduce((a, b) => a + b * b, 0) * se * se, f = (t) => hypot(...coh(s.G, p.q, t)); V.fn((t) => exp((-G2 * t * t) / 2), 'sub', 1.5, [5, 4]); V.fn(f, 's1/35', 1.6); V.cv(range(400, (i) => { const t = (s.u * i) / 399; return [t, f(t)]; }), 's1', 2.8); V.dot(s.u, f(s.u), 's1', 5.5); g.leg([['정확한 계산', 's1'], ['가우스 근사', 'sub', true]], V.b.x + V.b.w, V.b.y - 11, 'right');
      const [a, b] = coh(s.G, p.q, s.u), W = g.plot(D, { x: [-3, 3], y: [0, 2.1], yl: '이 큐비트로 만든 간섭무늬', noy: true, xt: [] }); W.area((x) => exp((-x * x) / 3) * (1 + a * cos(6 * x) - b * sin(6 * x)), 's3/30', -3, 3); W.fn((x) => exp((-x * x) / 3) * (1 + a * cos(6 * x) - b * sin(6 * x)), 's3', 2.2);
    },
    read(s, p) { const r = hypot(...coh(s.G, p.q, s.u)), G2 = s.G.reduce((a, b) => a + b * b, 0) * sin(p.q * DEG) ** 2; return [['결맞음 |r|', fx(r, 3)], ['순도 Tr ρ²', fx((1 + r * r) / 2, 3)], ['환경과의 얽힘 엔트로피', fx(ent(r), 3) + '비트'], ['가우스 근사의 결어긋남 시간', G2 > 1e-9 ? fx(sqrt(2 / G2), 2) + ' /g' : '∞']]; } },
  q: [['간섭이 사라지려면 환경이 큐비트의 에너지를 빼앗거나 세게 흔들어야 하는가?', '아니다. 이 모형에서 큐비트의 에너지는 전혀 변하지 않고 0과 1의 확률도 그대로다. 환경의 상태가 큐비트가 0인지 1인지에 따라 달라지는 것, 곧 정보가 새어 나가는 것만으로 간섭이 사라진다.'], ['환경 스핀이 처음부터 결합 방향(0°)을 향하고 있으면 어떻게 되는가?', '결맞음이 유지된다. 큐비트의 상태에 따라 위상만 달라질 뿐 환경의 상태는 변하지 않아 정보가 기록되지 않기 때문이다.']],
  x: R`## 직관
눈 위를 걸어간 사람은 어느 길로 갔는지 발자국으로 알 수 있다. 큐비트가 두 길을 겹쳐 지나가도 환경에 발자국이 남으면 간섭하지 않는다. 누가 발자국을 보는지는 상관없다.
## 얽힘으로 보는 결어긋남
처음 상태는 $\frac1{\sqrt2}(|0\rangle+|1\rangle)|E\rangle$이다. 상호작용
$$H=\frac\hbar2\sigma_z\sum_kg_k\sigma_z^{(k)}$$
아래에서 환경은 큐비트의 상태에 따라 다르게 변한다.
$$\frac1{\sqrt2}\left(|0\rangle|E_0(t)\rangle+|1\rangle|E_1(t)\rangle\right)$$
큐비트만 측정하는 사람에게는 환경을 평균한 밀도 행렬이 전부다.
$$\rho=\frac12\begin{pmatrix}1&r\\r^*&1\end{pmatrix},\qquad r=\langle E_1|E_0\rangle$$
비대각 성분 $r$이 간섭무늬의 뚜렷함이다. 두 환경 상태가 서로 직교하면 간섭이 사라진다.
## 정확한 답
환경 스핀이 결합 축에서 $\theta$만큼 기울어 있으면
$$r(t)=\prod_k\left[\cos(g_kt)-i\cos\theta\sin(g_kt)\right]$$
이다. 짧은 시간에는
$$|r|\approx\exp\left(-\frac{t^2}2\sin^2\theta\sum_kg_k^2\right)$$
이므로 결어긋남 시간은 $1/\sqrt N$에 비례해 짧아진다.
## 되돌아올 수 있는가
전체는 유니터리하게 변하므로 원리적으로는 되돌아온다. 스핀이 몇 개뿐이면 실제로 되살아난다. 그러나 결합 세기가 제각각이고 $N$이 크면 되돌아오는 시간이 $N$에 대해 지수적으로 길어져 사실상 일어나지 않는다. 열역학의 비가역성과 같은 구조다.
## 큰 물체
위치가 $\Delta x$만큼 떨어진 두 상태의 결어긋남 시간은 대략
$$\tau_D\approx\tau_R\left(\frac{\lambda_{dB}}{\Delta x}\right)^2$$
이다. $\tau_R$는 마찰로 멈추는 시간, $\lambda_{dB}$는 열적 드브로이 파장이다. 먼지 알갱이에서도 상상하기 어려울 만큼 짧다.
## 설명하지 못하는 것
결어긋남은 간섭이 보이지 않는 이유와 왜 하필 위치 같은 양이 뚜렷한지를 설명한다. 그러나 여러 결과 가운데 왜 하나만 경험하는지는 해석의 문제로 남는다.`,
  lim: '큐비트의 에너지가 변하지 않는 순수한 위상 결어긋남만 다룬다. 환경 스핀끼리의 상호작용과 환경의 요동은 없다. 아래 무늬는 이 큐비트가 두 경로를 나타낸다고 볼 때의 간섭무늬다.', next: ['bell', 'landau-zener', 'wigner'],
  terms: [['결어긋남', 'decoherence', '환경과 얽혀 간섭할 수 있는 성질을 잃는 과정.'], ['밀도 행렬', 'density matrix', '섞인 상태까지 나타낼 수 있는 양자 상태의 표현.'], ['순도', 'purity', '밀도 행렬 제곱의 대각합. 순수 상태이면 1이다.'], ['얽힘 엔트로피', 'entanglement entropy', '한 부분만 보았을 때 잃어버린 정보의 양.'], ['포인터 상태', 'pointer state', '환경과 상호작용해도 변하지 않아 살아남는 상태.']],
  how: '작은 원 하나가 환경 스핀 하나이고, 파란 바늘과 주황 바늘은 큐비트가 0일 때와 1일 때 그 스핀이 가리키는 방향이다. 두 바늘이 겹쳐 있으면 큐비트의 정보가 기록되지 않은 것이다.' },

{ id: 'landau-zener', t: '란다우–제너 전이', en: 'Landau–Zener transition', lv: 4, ib: [],
  s: '두 준위가 가까워졌다가 멀어질 때 빠르기에 따라 상태가 따라가거나 건너뛰는 확률을 계산하고, 두 번 지나갈 때의 간섭을 확인한다.',
  sim: { ar: [1.44, 0.6], re: true, p: { k: ['지나가는 방법', { s: '한 번', d: '갔다가 돌아오기' }, 's'], v: ['변화의 빠르기 v', '', 0.2, 6, 0.05, 1], D: ['준위의 틈 Δ', '', 0.2, 2, 0.05, 0.8], A: ['되돌아서는 지점', '', 1, 8, 0.05, 5, { if: (p) => p.k === 'd' }] }, pre: [['느리게: 따라간다', { k: 's', v: 0.3, D: 1 }], ['빠르게: 건너뛴다', { k: 's', v: 6, D: 0.6 }], ['반반', { k: 's', v: 1.45, D: 0.8 }], ['두 번 지나가기', { k: 'd', v: 1.45, D: 0.8, A: 5 }]],
    init(p) { const T = lzT(p); let F = null; if (p.k === 'd') F = range(176, (i) => { const A = 1 + i * 0.04; return [A, lzRun({ ...p, A }, ceil((2 * (LZE + A)) / p.v / 0.05))]; }); return { c: lzGround(-LZE, p.D), u: 0, T, H: [], F }; },
    step(s, p, dt, api) { const m = min(s.T - s.u, (s.T * dt) / 9), n = ceil(m / 0.02) || 1, h = m / n; for (let i = 0; i < n; i++) { s.c = lzStep(s.c, lzEps(s.u + h / 2, p), p.D, h); s.u += h; } s.H.push([s.u, lzUp(s.c, lzEps(s.u, p), p.D)]); if (s.u >= s.T - 1e-9) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.42, 0.58], 14) : g.cols(g.R, [0.46, 0.54], 28), [C, D] = g.rows(B, [0.52, 0.48], 14), e = lzEps(s.u, p), P = lzUp(s.c, e, p.D), z = 4, V = g.plot(A, { x: [-z, z], y: [-z / 2 - 0.35, z / 2 + 0.35], xl: '두 상태의 에너지 차이 ε', yl: '에너지', nx: 4, ny: 4 }), W = (x) => sqrt(x * x + p.D * p.D) / 2; V.fn((x) => x / 2, 'sub', 1.3, [5, 4]); V.fn((x) => -x / 2, 'sub', 1.3, [5, 4]); V.fn(W, 's2', 2.6); V.fn((x) => -W(x), 's1', 2.6); const x = clamp(e, -z, z); g.ci(V.X(x), V.Y(W(x)), 3 + 13 * sqrt(P), 's2/70', 's2', 1.5); g.ci(V.X(x), V.Y(-W(x)), 3 + 13 * sqrt(1 - P), 's1/70', 's1', 1.5); V.cv([[0, -p.D / 2], [0, p.D / 2]], 'ink', 2); V.tx('Δ', 0.14, 0, 'ink', 13, 'left', 'middle', 700, true); if (p.k === 'd') V.vl(p.A, 'sub', '되돌아서는 곳');
      const PL = exp((-PI * p.D ** 2) / (2 * p.v)), U = g.plot(C, { x: [0, s.T], y: [0, 1.06], xl: '시간', yl: '위쪽 준위에 있을 확률', ny: 3 }); U.hl(PL, 's4', p.k === 's' ? '란다우–제너 공식' : '한 번 지난 뒤'); U.cv(s.H, 's2', 2.4);
      if (p.k === 's') { const Q = g.plot(D, { x: [0, 6], y: [0, 1.06], xl: '변화의 빠르기 v', yl: '건너뛸 확률', ny: 3 }); Q.fn((v) => exp((-PI * p.D ** 2) / (2 * max(v, 1e-6))), 's4', 2.2); if (s.u >= s.T - 1e-9) Q.dot(p.v, P, 's2', 5.5, '계산'); } else { const Q = g.plot(D, { x: [1, 8], y: [0, 1.06], xl: '되돌아서는 지점', yl: '마지막에 위쪽에 있을 확률', ny: 3 }); Q.hl(4 * PL * (1 - PL), 'sub', '최대 4P(1−P)'); Q.cv(s.F, 's7', 2.2); if (s.u >= s.T - 1e-9) Q.dot(p.A, P, 's2', 5.5); }
    },
    read(s, p) { const PL = exp((-PI * p.D ** 2) / (2 * p.v)), P = lzUp(s.c, lzEps(s.u, p), p.D); return p.k === 's' ? [['위쪽 준위에 있을 확률', fx(P, 3)], ['공식 e^{−πΔ²/2v}', fx(PL, 3)], ['Δ²/v', fx(p.D ** 2 / p.v, 2)]] : [['마지막에 위쪽에 있을 확률', s.u >= s.T - 1e-9 ? fx(P, 3) : '–'], ['한 번 지날 때의 확률 P', fx(PL, 3)], ['확률만 더한 값 2P(1−P)', fx(2 * PL * (1 - PL), 3)], ['간섭으로 가능한 최댓값', fx(4 * PL * (1 - PL), 3)]]; } },
  q: [['변화를 아주 느리게 하면 계는 처음의 성질을 유지하는가, 처음의 준위를 유지하는가?', '준위를 유지한다. 가장 낮은 준위에 있던 계는 그대로 가장 낮은 준위에 남지만, 그 준위의 성질은 다른 상태로 바뀌어 있다. 아주 빠르면 반대로 성질이 유지되고 준위를 건너뛴다.'], ['교차점을 갔다가 되돌아오면 위쪽에 있을 확률은 한 번 지날 때의 확률을 더해 구하면 되는가?', '아니다. 두 경로의 진폭이 더해져 간섭한다. 되돌아서는 지점을 바꾸면 두 경로의 위상 차이가 달라져 확률이 0과 $4P(1-P)$ 사이를 오간다.']],
  x: R`## 직관
두 철로가 스치듯 가까워졌다가 멀어지는 곳을 기차가 지난다. 천천히 가면 휘어진 선로를 따라가고, 너무 빠르면 관성으로 건너편 선로로 넘어간다.
## 피해 가는 교차
두 상태의 에너지가 $\pm\varepsilon/2$로 엇갈리고 그 사이에 결합 $\Delta/2$가 있으면
$$H=\frac12\begin{pmatrix}\varepsilon&\Delta\\\Delta&-\varepsilon\end{pmatrix},\qquad E_\pm=\pm\frac12\sqrt{\varepsilon^2+\Delta^2}$$
이다. 두 준위는 만나지 않고 $\Delta$만큼의 틈을 남긴다.
## 공식
$\varepsilon=vt$로 고르게 바꾸면 처음 아래 준위에 있던 계가 위 준위로 건너뛸 확률은
$$P=\exp\left(-\frac{\pi\Delta^2}{2\hbar v}\right)$$
이다. 1932년 란다우, 제너, 슈튀켈베르크, 마요라나가 저마다 구했다.
## 유도의 뼈대
단열 상태를 따라가는 위상은 $\int(E_+-E_-)dt/\hbar$이다. 전이 진폭은 시간을 복소수로 넓혔을 때 두 준위가 만나는 점 $\varepsilon=\pm i\Delta$가 정한다.
$$P=\exp\left(-\frac2\hbar\,\text{Im}\int_0^{i\Delta/v}\sqrt{v^2t^2+\Delta^2}\,dt\right)$$
적분값은 $i\pi\Delta^2/4v$이므로 위의 식이 나온다. 이 문제에서는 근사가 아니라 정확한 결과다.
## 두 번 지나가면
첫 교차에서 갈라진 두 경로가 되돌아와 다시 만나면 마흐–첸더 간섭계가 된다.
$$P_2=4P(1-P)\sin^2\Phi$$
$\Phi$에는 두 경로의 동역학적 위상과 교차할 때 붙는 스토크스 위상이 들어 있다.
## 쓰임
- 고전의 [[adiabatic-invariant|단열 불변량]]에 대응하는 양자 정리(단열 정리)가 성립하는 조건: $\Delta^2\gg\hbar v$
- 분자의 충돌에서 전자가 옮겨 가는 반응, 태양 속 [[neutrino|중성미자]]의 물질 효과
- 초전도 큐비트의 제어와 단열 양자 계산의 한계`,
  lim: 'ħ=1인 단위를 쓴다. 준위가 두 개뿐이고 변화가 시간에 비례한다고 두었다. 유한한 범위(ε = ±14)에서 계산해 공식과 약간의 차이가 있고 끝부분에 작은 진동이 남는다.', next: ['adiabatic-invariant', 'neutrino', 'bloch'],
  terms: [['피해 가는 교차', 'avoided crossing', '결합 때문에 두 준위가 만나지 않고 비켜 가는 것.'], ['단열 정리', 'adiabatic theorem', '충분히 느리게 변하면 계가 같은 번호의 준위에 머문다는 정리.'], ['단열 상태', 'adiabatic state', '매 순간의 해밀토니안의 고유 상태.'], ['슈튀켈베르크 간섭', 'Stückelberg interference', '교차를 두 번 지날 때 두 경로가 만드는 간섭.']],
  how: '점의 크기는 그 준위에 있을 확률의 제곱근에 비례한다. 회색 점선은 결합이 없을 때의 에너지다. 시간의 전체 길이는 빠르기에 따라 다르지만 재생 시간은 같게 맞추었다.' },

{ id: 'scattering-resonance', t: '양자 산란과 공명', en: 'quantum scattering and resonance', lv: 4, ib: [],
  s: '둥근 퍼텐셜 우물에 물질파를 보내 부분파의 위상 이동으로 단면적을 구하고, 잠시 갇혔다가 나오는 공명 상태를 찾는다.',
  sim: { ar: [1.44, 0.6], re: true, p: { k: ['물질파의 파수 ka', '', 0.1, 6, 0.01, 1.2, { d: 2 }], g: ['우물의 세기 √(2mV_0)a/ħ', '', 0, 8, 0.05, 4.2, { d: 2, if: (p) => p.t === 'w' }], t: ['표적', { w: '끌어당기는 우물', h: '단단한 공' }, 'w'], v: ['그리는 양', { r: '파동(실수부)', p: '확률 밀도' }, 'r'] }, pre: [['p파 공명', { t: 'w', g: 3.0, k: 0.52 }], ['d파 공명', { t: 'w', g: 4.2, k: 1.2 }], ['람사우어 효과', { t: 'w', g: 4.1, k: 0.25 }], ['단단한 공', { t: 'h', k: 3 }]],
    init(p) { const nx = 120, ny = 90, X = 5, Y = 3.75, k = p.k, hard = p.t === 'h', L = ceil(k) + 5, S = shifts(k, p.g, hard, L), K = sqrt(k * k + p.g * p.g), nr = 260, rm = 6.4, T = range(nr, (i) => { const r = ((i + 0.5) / nr) * rm; if (r < 1) { if (hard) return null; const q = sph(K * r, L); return q.j; } const q = sph(k * r, L); return [q.j, q.n]; }), o = sph(k, L), inn = hard ? null : sph(K, L), Al = S.map((q, l) => { if (hard) return 0; const v = cos(q.d) * o.j[l] - sin(q.d) * o.n[l], w = k * (cos(q.d) * o.dj(l) - sin(q.d) * o.dn(l)); return abs(inn.j[l]) > abs(inn.dj(l)) * 0.5 ? v / inn.j[l] : w / (K * inn.dj(l)); }), re = new Float64Array(nx * ny), im = new Float64Array(nx * ny); for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const x = -X + (2 * X * (i + 0.5)) / nx, y = -Y + (2 * Y * (j + 0.5)) / ny, r = hypot(x, y), c = x / r, t = T[min(nr - 1, floor((r / rm) * nr))]; let a = 0, b = 0, P0 = 1, P1 = c; if (!t) { re[j * nx + i] = 0; continue; } const ins = r < 1; if (!ins) { a = cos(k * x); b = sin(k * x); } for (let l = 0; l <= L; l++) { const P = l === 0 ? 1 : l === 1 ? c : ((2 * l - 1) * c * P1 - (l - 1) * P0) / l; if (l > 1) { P0 = P1; P1 = P; } const d = S[l].d; let u, v; if (ins) { const q = Al[l] * t[l]; u = cos(d) * q; v = sin(d) * q; } else { const s = sin(d), h = [t[0][l], t[1][l]]; u = s * (-cos(d) * h[1] - sin(d) * h[0]); v = s * (cos(d) * h[0] - sin(d) * h[1]); } const m = l % 4, w = (2 * l + 1) * P; const [A, B] = m === 0 ? [u, v] : m === 1 ? [-v, u] : m === 2 ? [-u, -v] : [v, -u]; a += w * A; b += w * B; } re[j * nx + i] = a; im[j * nx + i] = b; }
      const C = range(240, (i) => { const q = 0.03 + (5.97 * i) / 239; return [q, xsec(q, p.g, hard)]; }), un = range(4, () => []); const prev = [0, 0, 0, 0]; const Q = range(500, (i) => 6 - (5.97 * i) / 499); for (const q of Q) { const D = shifts(q, p.g, hard, ceil(q) + 7); for (let l = 0; l < 4; l++) { let d = D[l].d; while (d - prev[l] > PI / 2) d -= PI; while (d - prev[l] < -PI / 2) d += PI; prev[l] = d; un[l].push([q, d]); } } for (let l = 0; l < 4; l++) { const n0 = (bound(p.g, l, hard) - round(un[l].at(-1)[1] / PI)) * PI; un[l] = un[l].map(([a, b]) => [a, b + n0]); } return { nx, ny, re, im, S, C, un, u: 0, F: new Float64Array(nx * ny) }; },
    step(s, p, dt) { s.u += dt * 3.2; },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.44, 0.56], 14) : g.cols(g.R, [0.5, 0.5], 28), w = min(A.w, (A.h * 4) / 3), r = { x: A.x + (A.w - w) / 2, y: A.y + (A.h - w * 0.75) / 2, w, h: w * 0.75 }, c = cos(s.u), d = sin(s.u), n = s.F.length; let m = 0; if (p.v === 'r') { for (let i = 0; i < n; i++) s.F[i] = s.re[i] * c + s.im[i] * d; g.field(s.F, s.nx, s.ny, r, { map: 'div', lo: -2, hi: 2 }); } else { for (let i = 0; i < n; i++) s.F[i] = s.re[i] ** 2 + s.im[i] ** 2; g.field(s.F, s.nx, s.ny, r, { map: 'seq', lo: 0, hi: 4 }); } g.clip(r, () => g.ci(r.x + w / 2, r.y + r.h / 2, w / 10, p.t === 'h' ? 'grid' : null, 'ink', 2)); g.re(r.x, r.y, r.w, r.h, null, 'line', 1.2); g.ar(r.x + 10, r.y + r.h - 14, r.x + 50, r.y + r.h - 14, 'ink', 2.4);
      const [C, D] = g.rows(B, [0.56, 0.44], 14), top = min(80, max(...s.C.filter((q) => q[0] > 0.12).map((q) => q[1].reduce((a, b) => a + b, 0))) * 1.08), V = g.plot(C, { x: [0, 6], y: [0, top], xl: '파수 ka', yl: '단면적 (πa²)' }), cl = ['s1', 's3', 's4', 's5']; cl.forEach((q, l) => V.cv(s.C.map(([k, v]) => [k, v[l]]), q, 1.6, [5, 4])); V.cv(s.C.map(([k, v]) => [k, v.reduce((a, b) => a + b, 0)]), 'ink', 2.4); const now = xsec(p.k, p.g, p.t === 'h').reduce((a, b) => a + b, 0); V.dot(p.k, now, 's2', 5.5); g.leg([['전체', 'ink'], ['l=0', cl[0], true], ['1', cl[1], true], ['2', cl[2], true], ['3', cl[3], true]], V.b.x + V.b.w, V.b.y - 11, 'right');
      const all = s.un.flat().map((q) => q[1] / PI), W = g.plot(D, { x: [0, 6], y: [min(-0.1, ...all) - 0.1, max(0.6, ...all) + 0.15], xl: '파수 ka', yl: '위상 이동 δ_l / π', ny: 3 }); cl.forEach((q, l) => W.cv(s.un[l].map(([k, v]) => [k, v / PI]), q, 2)); W.vl(p.k, 's2');
    },
    read(s, p) { const X = xsec(p.k, p.g, p.t === 'h'), T = X.reduce((a, b) => a + b, 0), l = X.indexOf(max(...X)), q = s.un[min(l, 3)].reduce((a, b) => (abs(b[0] - p.k) < abs(a[0] - p.k) ? b : a)); return [['전체 단면적', `${fx(T, 2)} πa²`], ['가장 큰 부분파', `l = ${l} (${fx((X[l] / T) * 100, 0)}%)`], ['그 위상 이동', l < 4 ? fx(q[1] / PI, 2) + ' π' : '–'], ['그 부분파의 최댓값', `${fx((4 * (2 * l + 1)) / p.k ** 2, 2)} πa²`]]; } },
  q: [['끌어당기는 힘이 셀수록 산란이 항상 많이 되는가?', '아니다. 위상 이동이 정확히 $\\pi$의 정수배가 되면 그 부분파는 전혀 산란되지 않은 것처럼 지나간다. 느린 전자가 아르곤이나 제논 기체를 거의 그대로 통과하는 람사우어 효과가 그 예다.'], ['표적의 단면적이 $\\pi a^2$보다 훨씬 클 수 있는가?', '있다. 파장이 표적보다 길면 파동은 표적의 크기를 모른다. 부분파 하나의 단면적은 최대 $4\\pi(2l+1)/k^2$까지 커질 수 있고 이 값은 표적의 크기와 관계없다.']],
  x: R`## 직관
빈 병의 입구에 바람을 불면 특정한 높이의 소리에서만 크게 울린다. 물질파도 퍼텐셜 우물의 울림과 맞는 에너지에서는 안에 오래 머물며 크게 산란된다.
## 부분파 전개
둥근 퍼텐셜에서는 각운동량이 보존되므로 평면파를 각운동량 $l$별로 나누어 따로 푼다. 멀리서 보면 퍼텐셜의 효과는 각 부분파의 위상을 $\delta_l$만큼 옮기는 것뿐이다.
$$f(\theta)=\frac1k\sum_l(2l+1)e^{i\delta_l}\sin\delta_l\,P_l(\cos\theta)$$
$$\sigma=\frac{4\pi}{k^2}\sum_l(2l+1)\sin^2\delta_l$$
에너지가 낮으면 $l\lesssim ka$인 부분파만 표적에 닿으므로 몇 개만 더하면 된다.
## 위상 이동 구하기
우물 안($r<a$)의 해는 $j_l(Kr)$, 밖의 해는 $\cos\delta_lj_l(kr)-\sin\delta_ln_l(kr)$이다. $r=a$에서 값과 기울기를 이으면
$$\tan\delta_l=\frac{kj_l'(ka)j_l(Ka)-Kj_l(ka)j_l'(Ka)}{kn_l'(ka)j_l(Ka)-Kn_l(ka)j_l'(Ka)}$$
이다. $K^2=k^2+2mV_0/\hbar^2$이다.
## 공명
$l\ge1$이면 원심력 장벽 $\hbar^2l(l+1)/2mr^2$이 우물을 둘러싼다. 에너지가 안쪽의 준위와 맞으면 파동이 장벽을 뚫고 들어가 오래 머문다. 이때 $\delta_l$이 $\pi/2$를 지나며 급히 $\pi$만큼 커지고
$$\sigma_l\approx\frac{4\pi(2l+1)}{k^2}\frac{(\Gamma/2)^2}{(E-E_0)^2+(\Gamma/2)^2}$$
이 된다(브라이트–위그너 식). 폭 $\Gamma$와 수명은 $\tau=\hbar/\Gamma$로 이어진다. 핵반응과 [[invariant-mass|입자 물리학]]에서 새로운 입자는 이런 봉우리로 나타난다.
## 레빈슨 정리
위상 이동은 우물에 묶인 상태의 수 $n_l$을 기억한다.
$$\delta_l(0)-\delta_l(\infty)=n_l\pi$$
아래 그래프의 왼쪽 끝 높이를 읽으면 묶인 상태의 수를 알 수 있다.`,
  lim: '경계가 날카로운 둥근 우물이고 스핀이 없는 입자다. 위상 이동에는 π의 정수배만큼의 자유가 있어, 왼쪽 끝을 묶인 상태의 수에 맞추어 이어 그렸다. 그림은 입사 방향을 지나는 단면이다.', next: ['invariant-mass', 'rutherford', 'gamow'],
  terms: [['부분파', 'partial wave', '각운동량이 정해진 파동 성분.'], ['위상 이동', 'phase shift', '퍼텐셜 때문에 멀리서의 파동이 밀린 정도.'], ['단면적', 'cross section', '산란이 일어나는 정도를 나타내는 넓이.'], ['공명', 'resonance', '특정한 에너지에서 입자가 잠시 갇혀 산란이 커지는 현상.'], ['람사우어 효과', 'Ramsauer–Townsend effect', '느린 전자가 어떤 기체를 거의 산란 없이 통과하는 현상.']],
  how: '왼쪽에서 들어온 평면파와 산란파를 더해 그린다. 원 안이 퍼텐셜 우물이다. 단면적은 πa²를 단위로 나타낸다.' },

{ id: 'dirac', t: '디랙 방정식: 떨림 운동과 클라인 터널링', en: 'Dirac equation', lv: 4, ib: [],
  s: '상대론적 전자의 파동 묶음을 직접 풀어 음의 에너지가 섞일 때의 떨림과, 높은 벽일수록 오히려 잘 통과하는 역설을 확인한다.',
  sim: { ar: [1.36, 0.58], re: true, p: { k: ['실험', { f: '자유 입자', z: '떨림 운동', k: '클라인 터널링' }, 'k'], m: ['질량 m', '', 0, 2, 0.05, 1], q: ['평균 운동량 p', '', 0.4, 3, 0.05, 1, { if: (p) => p.k !== 'z' }], V: ['계단의 높이 V_0', '', 0, 6, 0.05, 4, { if: (p) => p.k === 'k' }] }, pre: [['높은 벽을 통과', { k: 'k', m: 1, q: 1, V: 4 }], ['중간 높이: 반사', { k: 'k', m: 1, q: 1, V: 1.4 }], ['질량이 없을 때', { k: 'k', m: 0, q: 1, V: 4 }], ['떨림 운동', { k: 'z', m: 1 }], ['자유 입자', { k: 'f', m: 1, q: 1 }]],
    init(p) { const D = new Dirac(p.m, (x) => (p.k === 'k' && x > 0 ? p.V : 0)); if (p.k === 'z') D.packet(0, 0, 1.6, 'z'); else D.packet(p.k === 'k' ? -14 : -18, p.q, 2.6, 'p'); return { D, H: [[0, D.mean().x]] }; }, end: (p) => (p.k === 'z' ? 22 : 34),
    step(s, p, dt, api) { const n = 4, h = (dt * (p.k === 'z' ? 2.6 : 4.2)) / n; for (let i = 0; i < n; i++) s.D.step(h); s.H.push([s.D.t, s.D.mean().x]); if (s.D.t > (p.k === 'z' ? 22 : 34)) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.52, 0.48], 14), D = s.D, z = p.k === 'z' ? 16 : 30, E = sqrt(p.q ** 2 + p.m ** 2), V = g.plot(A, { x: [-z, z], y: [0, p.k === 'z' ? 0.26 : 0.24], xl: '위치 (ħ/mc 단위)', yl: '확률 밀도', noy: true }); if (p.k === 'k') { g.re(V.X(0), V.b.y, V.X(z) - V.X(0), V.b.h, 's4/18'); V.tx(`V_0 = ${fx(p.V, 2)}`, z * 0.96, V.y1 * 0.93, 'ink', 12, 'right', 'middle', 600); } const a = [], c = []; for (let i = 0; i < D.N; i++) { if (abs(D.x[i]) > z) continue; const u = D.a[0][i] ** 2 + D.a[1][i] ** 2, v = D.b[0][i] ** 2 + D.b[1][i] ** 2; a.push([D.x[i], u + v]); c.push([D.x[i], v]); } V.cv(a, 's1', 2.4, null, 's1/22'); V.cv(c, 's2', 1.6); g.leg([['전체', 's1'], ['아래 성분', 's2']], V.b.x + V.b.w, V.b.y - 11, 'right');
      const [C, F] = g.nar ? g.cols(B, [0.5, 0.5], 14) : g.cols(B, [0.44, 0.56], 28); if (p.k === 'k') { const hi = max(3.4, p.V + p.m + 0.8), W = g.plot(C, { x: [-1, 1], y: [-p.m - 1.6, hi], yl: '허용되는 에너지', xt: [[-0.5, '왼쪽'], [0.5, '오른쪽']], ny: 4 }); W.cl(() => { const bx = (x0, x1, y0, y1, q) => g.re(W.X(x0), W.Y(y1), W.X(x1) - W.X(x0), W.Y(y0) - W.Y(y1), q); bx(-1, 0, p.m, 20, 's1/35'); bx(-1, 0, -20, -p.m, 's8/35'); bx(0, 1, p.V + p.m, 20, 's1/35'); bx(0, 1, -20, p.V - p.m, 's8/35'); }); W.hl(E, 's2', 'E'); } else { const W = g.plot(C, { x: [-3, 3], y: [-3.6, 3.6], xl: '운동량', yl: '에너지', nx: 4, ny: 4 }); W.fn((q) => sqrt(q * q + p.m ** 2), 's1', 2.4); W.fn((q) => -sqrt(q * q + p.m ** 2), 's8', 2.4); if (p.k === 'f') W.dot(p.q, E, 's2', 6); else { W.dot(0, p.m, 's2', 6); W.dot(0, -p.m, 's2', 6); } }
      const T = p.k === 'z' ? 22 : 34, xs = s.H.map((q) => q[1]), lo = p.k === 'z' ? -0.4 : -20, up = p.k === 'z' ? max(1.2, ...xs) + 0.3 : 20, U = g.plot(F, { x: [0, T], y: [lo, up], xl: '시간', yl: '평균 위치', ny: 4 }); if (p.k === 'f') U.fn((t) => s.H[0][1] + (p.q / E) * t, 'sub', 1.6, [5, 4]); U.cv(s.H, 's3', 2.4);
    },
    read(s, p) { const q = s.D.mean(), E = sqrt(p.q ** 2 + p.m ** 2); if (p.k === 'k') { const T = klein(E, p.m, p.V); return [['에너지 E', fx(E, 2)], ['벽 너머에 있을 확률', fx(q.T, 3)], ['평면파의 투과율', fx(T, 3)], ['벽의 구간', p.V < E - p.m ? '보통의 투과' : p.V <= E + p.m ? '완전 반사' : '클라인 구간', p.V > E + p.m ? 'warn' : null]]; } return p.k === 'z' ? [['평균 속도', fx(q.v, 3) + ' c'], ['떨림의 진동수 2mc²/ħ', fx(2 * p.m, 2)], ['평균 위치', fx(q.x, 3)]] : [['평균 속도', fx(q.v, 3) + ' c'], ['pc²/E', fx(p.q / E, 3) + ' c'], ['평균 위치', fx(q.x, 2)]]; } },
  q: [['전자의 에너지보다 훨씬 높은 벽을 만들면 투과율은 항상 작아지는가?', '비상대론에서는 그렇다. 디랙 방정식에서는 벽이 $E+mc^2$보다 높아지면 벽 안의 음의 에너지 상태가 전자의 에너지와 같은 높이로 올라와 다시 잘 통과한다.'], ['힘을 받지 않는 상대론적 전자의 평균 위치는 항상 등속으로 움직이는가?', '양의 에너지 상태만 겹쳐 있으면 그렇다. 음의 에너지 성분이 섞이면 두 성분의 간섭으로 진동수 $2mc^2/\\hbar$의 떨림이 생긴다.']],
  x: R`## 직관
상대론의 에너지 식 $E^2=p^2c^2+m^2c^4$에는 해가 두 개 있다. 디랙은 음의 해를 버리지 않았고, 그것이 반입자의 예언으로 이어졌다.
## 1차원 디랙 방정식
시간과 공간을 똑같이 한 번씩만 미분하는 식을 찾으면 파동함수가 두 성분을 가져야 한다.
$$i\hbar\frac{\partial\psi}{\partial t}=\left(c\sigma_x\hat p+mc^2\sigma_z+V\right)\psi$$
제곱하면 에너지 식이 나온다. 속도 연산자는 $d\hat x/dt=c\sigma_x$로, 한 번 재면 언제나 $\pm c$다.
## 떨림 운동
자유 입자에서 $\hat x(t)$를 풀면
$$\hat x(t)=\hat x_0+\frac{c^2\hat p}{H}t+(\text{진동수 }2H/\hbar\text{인 항})$$
이다. 셋째 항은 양과 음의 에너지 성분이 함께 있을 때만 살아남는다. 전자에서는 크기가 $10^{-13}$ m, 각진동수가 $10^{21}$ rad/s 정도여서 직접 볼 수 없지만, 가둔 이온과 차가운 원자로 같은 방정식을 흉내 내어 관측했다.
## 클라인 역설
높이 $V_0$인 계단에서 투과율은
$$T=\frac{4\kappa}{(1+\kappa)^2},\qquad\kappa=\frac{p'}{p}\,\frac{E+mc^2}{E-V_0+mc^2}$$
이다($p'$는 벽 안의 운동량이고 오른쪽으로 나아가는 해를 고른다).
- $V_0<E-mc^2$: 보통의 투과
- $E-mc^2<V_0<E+mc^2$: 완전 반사
- $V_0>E+mc^2$: 음의 에너지 상태를 통해 다시 투과한다.

입자 하나의 이론으로는 이상하게 보이지만, 이런 센 전기장은 진공에서 전자와 양전자의 쌍을 만들어 낸다. 완전한 설명에는 양자장론이 필요하다.
## 질량이 없으면
$m=0$이면 $\sigma_x$가 보존되어 되돌아갈 수 없으므로 벽의 높이와 관계없이 모두 통과한다. [[graphene|그래핀]]의 전자가 벽에 수직으로 들어올 때 이 현상이 관측되었다.`,
  lim: 'ħ=c=1이고 길이와 에너지는 질량 1을 기준으로 한다. 한 방향의 운동만 다루며 쌍생성과 전자끼리의 상호작용은 없다. 파동 묶음에는 여러 운동량이 섞여 있어 통과한 비율이 평면파의 투과율과 조금 다르다.', next: ['graphene', 'tunneling', 'neutrino'],
  terms: [['디랙 방정식', 'Dirac equation', '스핀 1/2인 입자의 상대론적 파동 방정식.'], ['음의 에너지 상태', 'negative-energy state', '에너지 식의 음의 해. 반입자로 해석된다.'], ['떨림 운동', 'zitterbewegung', '양과 음의 에너지 성분이 간섭해 생기는 빠른 진동.'], ['클라인 터널링', 'Klein tunnelling', '상대론적 입자가 매우 높은 벽을 잘 통과하는 현상.']],
  how: '파동함수를 1024개의 점에 놓고 퍼텐셜과 운동 에너지의 작용을 번갈아 정확히 계산한다. 푸른 띠는 양의 에너지, 붉은 띠는 음의 에너지가 허용되는 구간이다.' },
];

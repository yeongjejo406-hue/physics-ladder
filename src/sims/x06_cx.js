import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, rk4, range, fx, sig, mod, exp, log, log10, floor, ceil, round, atan2, fft2, RNG, css, lerp } from '../core/util.js';
import { C as TH } from '../core/gfx.js';
const R = String.raw, RGB = (k) => TH.rgb[k] || [128, 128, 128];
export const binom = (n, k, p) => { let c = 1; for (let i = 0; i < k; i++) c = (c * (n - i)) / (i + 1); return c * p ** k * (1 - p) ** (n - k); };
export const lyap = (r) => { let x = 0.37, s = 0; for (let i = 0; i < 400; i++) x = r * x * (1 - x); for (let i = 0; i < 4000; i++) { x = r * x * (1 - x); s += log(max(1e-12, abs(r * (1 - 2 * x)))); } return s / 4000; };
export const period = (r) => { let x = 0.37; for (let i = 0; i < 20000; i++) x = r * x * (1 - x); const x0 = x; for (let i = 1; i <= 64; i++) { x = r * x * (1 - x); if (abs(x - x0) < 1e-7) return i; } return 0; };
export const lorenzF = (rho) => ([x, y, z]) => [10 * (y - x), x * (rho - z) - y, x * y - (8 / 3) * z];
// 억제–활성 반응–확산 (Barrio 외 1999의 축약 모형)
const BA = 0.899, BB = -0.91, BG = -0.899;
export const turingS = (k2, D, d) => { const a = BA - d * D * k2, b = BB - d * k2, t = a + b, q = t * t - 4 * (a * b - BG); return q >= 0 ? (t + sqrt(q)) / 2 : t / 2; };
export class Turing { constructor(D, r2, n = 128, seed = 3) { const N = n * n, r = new RNG(seed); Object.assign(this, { n, D, r2, u: new Float64Array(N), v: new Float64Array(N), a: new Float64Array(N), b: new Float64Array(N), t: 0 }); for (let i = 0; i < N; i++) { this.u[i] = (r.u() - 0.5) * 0.02; this.v[i] = (r.u() - 0.5) * 0.02; } this.set(D); } set(D) { this.D = D; this.d = 1.45; } step(h) { const { n, u, v, a, b, D, d, r2 } = this, r1 = 2.2; for (let j = 0; j < n; j++) { const J = j * n, U = ((j + n - 1) % n) * n, W = ((j + 1) % n) * n; for (let i = 0; i < n; i++) { const p = J + i, l = J + (i ? i - 1 : n - 1), r = J + (i === n - 1 ? 0 : i + 1), x = u[p], y = v[p], q = BA * r1 * x * y * y, s = r2 * x * y; a[p] = x + h * (d * D * (u[l] + u[r] + u[U + i] + u[W + i] - 4 * x) + BA * x - q + y - s); b[p] = y + h * (d * (v[l] + v[r] + v[U + i] + v[W + i] - 4 * y) + BB * y + q + BG * x + s); } } this.u = a; this.v = b; this.a = u; this.b = v; this.t += h; } spec() { const { n, u } = this, re = Float64Array.from(u), im = new Float64Array(n * n), P = new Float64Array(n / 2), C = new Float64Array(n / 2); let m = 0; for (const x of u) m += x / (n * n); for (let i = 0; i < n * n; i++) re[i] -= m; fft2(re, im, n); for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { const a = i < n / 2 ? i : i - n, b = j < n / 2 ? j : j - n, k = round(hypot(a, b)); if (k > 0 && k < n / 2) { P[k] += re[j * n + i] ** 2 + im[j * n + i] ** 2; C[k]++; } } let s = 0, w = 0, top = 0; for (let k = 1; k < n / 2; k++) top = max(top, P[k]); for (let k = 1; k < n / 2; k++) if (P[k] > 0.3 * top) { s += P[k] * k; w += P[k]; } return w ? ((s / w) * TAU) / n : 0; } }
// 스미기: 합집합 찾기
export class Perc { constructor(L, seed) { const N = L * L, r = new RNG(seed); this.L = L; this.w = Float32Array.from({ length: N }, () => r.u()); this.ord = Array.from({ length: N }, (_, i) => i).sort((a, b) => this.w[a] - this.w[b]); const p = new Int32Array(N).fill(-1), F = (i) => { while (p[i] >= 0) { if (p[p[i]] >= 0) p[i] = p[p[i]]; i = p[i]; } return i; }; let big = 0; const C = (this.curve = []); this.ord.forEach((s, k) => { p[s] = -1; this.on ||= new Uint8Array(N); this.on[s] = 1; big = max(big, 1); const x = s % L, y = (s / L) | 0; for (const q of [x ? s - 1 : -1, x < L - 1 ? s + 1 : -1, y ? s - L : -1, y < L - 1 ? s + L : -1]) if (q >= 0 && this.on[q]) { let a = F(s), b = F(q); if (a !== b) { if (p[a] > p[b]) [a, b] = [b, a]; p[a] += p[b]; p[b] = a; big = max(big, -p[a]); } } if (k % max(1, floor(N / 200)) === 0) C.push([(k + 1) / N, big / N]); }); }
  lab(p) { const { L, w } = this, N = L * L, id = new Int32Array(N).fill(-1), Q = new Int32Array(N), S = []; for (let s = 0; s < N; s++) { if (w[s] >= p || id[s] >= 0) continue; let h = 0, t = 0; const c = S.length; Q[t++] = s; id[s] = c; let lo = L, hi = 0; while (h < t) { const q = Q[h++], x = q % L, y = (q / L) | 0; lo = min(lo, y); hi = max(hi, y); const A = (r) => { if (w[r] < p && id[r] < 0) { id[r] = c; Q[t++] = r; } }; if (x) A(q - 1); if (x < L - 1) A(q + 1); if (y) A(q - L); if (y < L - 1) A(q + L); } S.push({ n: t, span: lo === 0 && hi === L - 1 }); } let b = 0; S.forEach((q, i) => { if (q.n > S[b].n) b = i; }); return { id, S, b }; } }
export class Sand { constructor(n, full, seed = 6) { this.n = n; this.r = new RNG(seed); this.z = new Uint8Array(n * n); if (full) for (let i = 0; i < n * n; i++) { const u = this.r.u(); this.z[i] = u < 0.0736 ? 0 : u < 0.2475 ? 1 : u < 0.5538 ? 2 : 3; } this.H = new Float64Array(20); this.m = new Uint8Array(n * n); this.st = new Int32Array(n * n * 4); this.k = 0; } add(c) { const { n, z, st, m } = this, s = c ?? this.r.i(n * n); let t = 0, a = 0; m.fill(0); z[s]++; if (z[s] >= 4) st[t++] = s; while (t) { const q = st[--t]; if (z[q] < 4) continue; z[q] -= 4; a++; m[q] = 1; const x = q % n, y = (q / n) | 0; if (z[q] >= 4) st[t++] = q; if (x && ++z[q - 1] >= 4 && z[q - 1] === 4) st[t++] = q - 1; if (x < n - 1 && ++z[q + 1] >= 4 && z[q + 1] === 4) st[t++] = q + 1; if (y && ++z[q - n] >= 4 && z[q - n] === 4) st[t++] = q - n; if (y < n - 1 && ++z[q + n] >= 4 && z[q + n] === 4) st[t++] = q + n; } this.k++; if (a) this.H[min(19, floor(log(a) / Math.LN2))]++; return a; } mean() { let s = 0; for (const v of this.z) s += v; return s / this.z.length; } }
export class DLA { constructor(n = 241, p = 1, seed = 4) { Object.assign(this, { n, p, r: new RNG(seed), a: new Int32Array(n * n), N: 1, R: 1, D: [0] }); this.a[((n * n) / 2) | 0] = 1; } add() { const { n, a, r, p } = this, c = (n / 2) | 0, Rm = c - 3; let t = r.u() * TAU, x = round((this.R + 4) * cos(t)), y = round((this.R + 4) * sin(t)); for (;;) { const d = hypot(x, y); if (d > this.R + 6) { const j = max(1, d - this.R - 3), f = r.u() * TAU; x = round(x + j * cos(f)); y = round(y + j * sin(f)); if (hypot(x, y) > 4 * this.R + 60) { t = r.u() * TAU; x = round((this.R + 4) * cos(t)); y = round((this.R + 4) * sin(t)); } continue; } const q = r.i(4), X = x + (q === 0) - (q === 1), Y = y + (q === 2) - (q === 3), s = (Y + c) * n + X + c; if (abs(X) >= c || abs(Y) >= c) { x = X; y = Y; continue; } if (a[s]) { if (r.u() < p) { const o = (y + c) * n + x + c; if (!a[o]) { a[o] = ++this.N; const g = hypot(x, y); this.R = max(this.R, g); this.D.push(g); return this.R < Rm; } } continue; } x = X; y = Y; } } dim() { const D = this.D.slice().sort((a, b) => a - b), Q = []; for (let r = 3; r < this.R * 0.62; r *= 1.18) { let k = 0; while (k < D.length && D[k] <= r) k++; Q.push([log10(r), log10(k)]); } if (Q.length < 4) return { Q, s: NaN, b: 0 }; const n = Q.length, mx = Q.reduce((a, q) => a + q[0], 0) / n, my = Q.reduce((a, q) => a + q[1], 0) / n, s = Q.reduce((a, q) => a + (q[0] - mx) * (q[1] - my), 0) / Q.reduce((a, q) => a + (q[0] - mx) ** 2, 0); return { Q, s, b: my - s * mx }; } }
export class Vicsek { constructor(N, L, seed = 2) { const r = (this.r = new RNG(seed)); Object.assign(this, { N, L, x: range(N, () => r.u() * L), y: range(N, () => r.u() * L), t: range(N, () => r.u() * TAU) }); } step(eta, v = 0.09) { const { N, L, x, y, t, r } = this, m = floor(L), C = range(m * m, () => []); for (let i = 0; i < N; i++) C[min(m - 1, floor((y[i] / L) * m)) * m + min(m - 1, floor((x[i] / L) * m))].push(i); const n = new Array(N); for (let i = 0; i < N; i++) { const a = min(m - 1, floor((x[i] / L) * m)), b = min(m - 1, floor((y[i] / L) * m)); let s = 0, c = 0; for (let q = -1; q < 2; q++) for (let k = -1; k < 2; k++) for (const j of C[((b + q + m) % m) * m + ((a + k + m) % m)]) { let dx = abs(x[i] - x[j]), dy = abs(y[i] - y[j]); if (dx > L / 2) dx = L - dx; if (dy > L / 2) dy = L - dy; if (dx * dx + dy * dy < 1) { s += sin(t[j]); c += cos(t[j]); } } n[i] = atan2(s, c) + eta * (r.u() - 0.5); } for (let i = 0; i < N; i++) { t[i] = n[i]; x[i] = mod(x[i] + v * cos(n[i]), L); y[i] = mod(y[i] + v * sin(n[i]), L); } } phi() { let s = 0, c = 0; for (const a of this.t) { s += sin(a); c += cos(a); } this.dir = atan2(s, c); return hypot(s, c) / this.N; } }
export default [
{ id: 'galton', t: '갈톤 보드와 정규분포', en: 'Galton board', lv: 1, ib: [],
  s: '못에 부딪힐 때마다 왼쪽이나 오른쪽으로 떨어지는 공을 모아, 하나하나는 예측할 수 없어도 전체의 모양은 예측할 수 있음을 확인한다.',
  sim: { ar: [1.12, 0.62], re: ['n', 'q'], p: { n: ['못의 줄 수', '', 4, 16, 1, 10], q: ['오른쪽으로 갈 확률', '%', 10, 90, 5, 50], v: ['1초에 떨어뜨리는 공', '개', 1, 60, 1, 12] }, acts: { '공 1000개 더하기': (s, p) => { for (let i = 0; i < 1000; i++) { let k = 0; for (let j = 0; j < p.n; j++) k += s.r.u() * 100 < p.q; s.H[k]++; s.N++; } } },
    init: (p) => ({ B: [], H: new Array(p.n + 1).fill(0), N: 0, c: 1, r: new RNG(floor(Math.random() * 1e6) + 1) }), step(s, p, dt) { s.c += dt * p.v; while (s.c >= 1) { s.c--; const b = range(p.n, () => (s.r.u() * 100 < p.q ? 1 : 0)); s.B.push({ b, u: -0.6 - s.c / max(1, p.v) }); } for (const q of s.B) q.u += dt * 7; s.B = s.B.filter((q) => { if (q.u < p.n + 0.9) return true; s.H[q.b.reduce((a, c) => a + c, 0)]++; s.N++; return false; }); },
    draw(g, s, p) {
      const n = p.n, A = g.R, hT = A.h * 0.56, dx = min(A.w / (n + 2), 44), dy = (hT - 22) / n, X0 = A.x + A.w / 2, X = (k, i) => X0 + (k - i / 2) * dx, Y = (i) => A.y + 14 + i * dy; for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) g.ci(X(j, i), Y(i) + dy * 0.45, 2.6, 'sub'); for (const q of s.B) { const i = clamp(floor(q.u), 0, n - 1), f = clamp(q.u - i, 0, 1); let k = 0; for (let j = 0; j < i; j++) k += q.b[j]; const x0 = X(k, i), x1 = q.u >= 0 ? X(k + q.b[i], i + 1) : x0, y = q.u < 0 ? Y(0) + q.u * dy : q.u >= n ? Y(n) + (q.u - n) * dy : Y(i) + (f + 0.0) * dy - 0.3 * dy * 4 * f * (1 - f) * (i > 0 || f > 0 ? 1 : 0); g.ci(q.u < 0 ? X0 : lerp(x0, x1, q.u >= n ? 1 : f), y, min(5, dx * 0.2), 's2'); }
      const yb = A.y + A.h - 20, h = yb - (A.y + hT + 12), E = range(n + 1, (k) => binom(n, k, p.q / 100)), m = max(...E, ...s.H.map((v) => v / max(1, s.N))) * 1.08; for (let k = 0; k <= n; k++) { const x = X(k, n), v = (s.H[k] / max(1, s.N) / m) * h; g.re(x - dx / 2 + 1.2, yb - v, dx - 2.4, v, 's1/70'); if (dx > 19 || k % 2 === 0) g.tx(k, x, yb + 10, 'sub', 11, 'center'); } g.ln(X(0, n) - dx / 2, yb, X(n, n) + dx / 2, yb, 'line', 1.5); g.pl(E.map((e, k) => [X(k, n), yb - (e / m) * h]), 's2', 2.2); g.leg([['모인 공의 비율', 's1'], ['계산한 확률', 's2']], A.x + A.w, A.y + 8, 'right', true);
    },
    read(s, p) { const m = s.H.reduce((a, v, k) => a + v * k, 0) / max(1, s.N), v = s.H.reduce((a, c, k) => a + c * (k - m) ** 2, 0) / max(1, s.N), q = p.q / 100; return [['모인 공', s.N + '개'], ['평균 칸(계산값)', `${fx(m, 2)} (${fx(p.n * q, 2)})`], ['퍼진 정도(계산값)', `${fx(sqrt(v), 2)} (${fx(sqrt(p.n * q * (1 - q)), 2)})`]]; } },
  q: [['공이 가운데로 많이 모이는 이유는 가운데로 끌어당기는 힘이 있기 때문인가?', '아니다. 가운데에 도착하는 길의 수가 가장 많기 때문이다. 10줄에서 맨 왼쪽 칸으로 가는 길은 1가지지만 가운데 칸으로 가는 길은 252가지다.'], ['공의 수를 늘리면 그래프의 폭이 좁아지는가?', '폭은 변하지 않는다. 울퉁불퉁한 정도가 줄어 계산한 곡선에 가까워질 뿐이다. 폭은 못의 줄 수가 정한다.']],
  x: R`## 직관
공 하나가 어디로 떨어질지는 알 수 없다. 그런데 많은 공을 떨어뜨리면 언제나 비슷한 종 모양이 나타난다. 무질서한 선택이 모여 규칙적인 모양을 만든다.
## 길의 수를 세기
못을 만날 때마다 왼쪽이나 오른쪽을 고르므로, $n$줄에서는 모두 $2^n$가지 길이 있다. 오른쪽을 $k$번 고른 공이 $k$번 칸에 들어간다. 두 방향의 확률이 같으면
$$\text{확률}=\frac{k\text{번 칸으로 가는 길의 수}}{2^n}$$
이다. 줄마다 길의 수를 적으면 파스칼의 삼각형이 된다.
## 평균과 퍼진 정도
오른쪽으로 갈 확률이 $p$이면 평균은 $np$, 퍼진 정도(표준편차)는 다음과 같다.
$$\sigma=\sqrt{np(1-p)}$$
줄을 4배로 늘려도 퍼진 정도는 2배만 커진다.
## 정규분포
줄의 수가 많아지면 모양이 정규분포라는 매끄러운 곡선에 가까워진다. 작은 우연이 많이 더해진 결과는 대체로 이 모양을 따른다. 여러 번 측정한 값의 오차가 종 모양으로 퍼지는 것도 같은 이유다.`,
  lim: '못마다 방향을 고르는 일이 서로 영향을 주지 않는다고 두었다. 실제 장치에서는 공이 옆으로 가던 속도가 남아 다음 못에서 같은 방향으로 가기 쉬워 조금 더 넓게 퍼진다.', next: ['brownian', 'boltzmann'],
  terms: [['확률', 'probability', '어떤 일이 일어날 가능성을 0과 1 사이의 수로 나타낸 것.'], ['정규분포', 'normal distribution', '평균을 중심으로 좌우가 대칭인 종 모양의 분포.'], ['표준편차', 'standard deviation', '값들이 평균에서 얼마나 퍼져 있는지를 나타내는 수.']],
  how: '공마다 정해진 확률로 방향을 무작위로 고른다. 공이 떨어지는 모습은 보기 쉽게 그린 것이고 충돌을 계산한 것은 아니다.' },

{ id: 'logistic', t: '로지스틱 사상과 혼돈으로 가는 길', en: 'logistic map', lv: 2, ib: [],
  s: '이차함수를 되풀이하는 간단한 규칙에서 하나의 값, 두 값의 반복, 그리고 예측할 수 없는 움직임이 차례로 나타나는 과정을 따라간다.',
  sim: { ar: [1.3, 0.6], pan: 'pan-y', p: { r: ['증가율 r', '', 0, 4, 0.001, 3.2, { d: 3 }], z: ['분기 그림의 범위', { a: '전체', b: '3.4~4', c: '주기 3의 창' }, 'b'] }, pre: [['한 값으로', { r: 2.8, z: 'a' }], ['두 값의 반복', { r: 3.2, z: 'b' }], ['네 값의 반복', { r: 3.5, z: 'b' }], ['혼돈', { r: 3.9, z: 'b' }], ['주기 3', { r: 3.835, z: 'c' }]], hint: '분기 그림을 눌러 r을 고른다.', acts: { '새 처음 값': (s) => { s.x = 0.05 + 0.9 * Math.random(); s.H = [s.x]; } },
    rg: { a: [0, 4], b: [3.4, 4], c: [3.82, 3.87] }, bif(z) { this.B ||= {}; if (!this.B[z]) { const W = 420, H = 260, F = new Float32Array(W * H), [a, b] = this.rg[z]; for (let i = 0; i < W; i++) { const r = a + ((b - a) * (i + 0.5)) / W; let x = 0.4; for (let k = 0; k < 700; k++) x = r * x * (1 - x); for (let k = 0; k < 900; k++) { x = r * x * (1 - x); const j = min(H - 1, floor(x * H)); F[j * W + i]++; } let m = 0; for (let j = 0; j < H; j++) m = max(m, F[j * W + i]); for (let j = 0; j < H; j++) if (F[j * W + i]) F[j * W + i] = 0.28 + 0.72 * min(1, F[j * W + i] / 28); } this.B[z] = F; } return this.B[z]; },
    init: () => ({ x: 0.13, H: [0.13], c: 0 }), step(s, p, dt) { s.c += dt * 6; while (s.c > 1) { s.c--; s.x = p.r * s.x * (1 - s.x); s.H.push(s.x); if (s.H.length > 60) s.H.shift(); } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.62, 0.38], 14) : g.rows(g.R, [0.66, 0.34], 14), [P, Q] = g.nar ? g.cols(A, [0.42, 0.58], 10) : g.cols(A, [0.4, 0.6], 26), V = g.plot(P, { x: [0, 1], y: [0, 1], xl: 'x_n', yl: 'x_{n+1}', nx: 2 }); V.fn((x) => p.r * x * (1 - x), 's1', 2.4); V.cv([[0, 0], [1, 1]], 'sub', 1.3); const W = []; s.H.slice(-26).forEach((x, i, a) => { if (i === 0) W.push([x, a.length === s.H.length ? 0 : x]); if (i < a.length - 1) { W.push([x, a[i + 1]]); W.push([a[i + 1], a[i + 1]]); } }); V.cv(W, 's2', 1.6); V.dot(s.x, s.x, 's2', 4.5);
      const [a, b] = this.rg[p.z], U = g.plot(Q, { x: [a, b], y: [0, 1], xl: '증가율 r', yl: '오래 지난 뒤의 x' }); g.field(this.bif(p.z), 420, 260, U.b, { map: 'seq', lo: 0, hi: 1 }); if (p.r >= a && p.r <= b) U.vl(p.r, 's2', null, []); s.U = U;
      const Z = g.plot(B, { x: [0, 59], y: [0, 1], xl: '반복 횟수', yl: 'x_n' }), H = s.H.map((x, i) => [i, x]); Z.cv(H, 's1/60', 1.3); for (const [i, x] of H) g.ci(Z.X(i), Z.Y(x), 2.6, 's1');
    },
    drag(s, p, x, y, ph, g, api) { const U = s.U; if (!U || (ph === 0 && !U.in(x, y))) return false; api.set('r', clamp(round(U.ix(x) * 1000) / 1000, 0, 4)); },
    read(s, p) { const q = [p.r].join(); if (s.k !== q) { s.k = q; s.P = period(p.r); s.L = p.r > 0 ? lyap(p.r) : -Infinity; } return [['되풀이되는 값의 수', s.P ? s.P + '개' : s.L > 0 ? '되풀이되지 않음' : '수렴이 매우 느림'], ['리아푸노프 지수', isFinite(s.L) ? fx(s.L, 3) : '−∞', s.L > 0 ? 'warn' : null], ['0이 아닌 평형값 1 − 1/r', p.r > 1 ? fx(1 - 1 / p.r, 3) : '없음']]; } },
  q: [['r = 2.8일 때 처음 값을 바꾸면 최종 값도 달라지는가?', '달라지지 않는다. 0과 1 사이의 어떤 값에서 시작해도 같은 평형값 1 − 1/r로 모인다. r이 3을 넘으면 이 평형이 불안정해져 두 값을 번갈아 오간다.'], ['r = 3.9에서 처음 값이 0.0001만 다른 두 수열은 언제까지 비슷한가?', '20번쯤 되풀이하면 전혀 다른 값이 된다. 차이가 한 번에 평균 $e^{\\lambda}$배로 커지기 때문이다. 규칙은 완전히 정해져 있는데도 오래 예측할 수 없다.']],
  x: R`## 직관
벌레의 수가 적으면 해마다 늘지만, 너무 많으면 먹이가 모자라 줄어든다. 이 두 효과를 가장 단순한 이차함수로 나타내고 해마다 되풀이해 보자.
$$x_{n+1}=r\,x_n(1-x_n)$$
$x_n$은 환경이 감당할 수 있는 최댓값에 대한 비율이다.
## 거미줄 그림
포물선 $y=rx(1-x)$과 직선 $y=x$를 그리고, 포물선까지 세로로, 직선까지 가로로 옮기기를 되풀이하면 수열이 눈에 보인다. 두 선이 만나는 곳이 평형이다.
## 평형의 안정성
$x=rx(1-x)$를 풀면 $x^*=0$과 $x^*=1-\frac1r$이다. 평형에서 조금 벗어난 차이는 한 번마다 포물선의 기울기만큼 곱해진다. 기울기는
$$f'(x^*)=r(1-2x^*)=2-r$$
이므로 $1<r<3$일 때 크기가 1보다 작아 평형으로 돌아온다.
## 주기 배가
$r=3$에서 두 값의 반복이, $r=1+\sqrt6\approx3.449$에서 네 값의 반복이 생긴다. 이후 갈라지는 간격은 일정한 비율로 줄어든다.
$$\frac{r_k-r_{k-1}}{r_{k+1}-r_k}\to4.669\ldots$$
이 비는 이차함수가 아니어도 봉우리가 하나인 매끄러운 함수라면 똑같이 나타난다. 전자 회로와 유체 실험에서도 비슷한 값이 측정되었다.
## 혼돈
$r\approx3.570$을 넘으면 대부분 되풀이되지 않는다. 이웃한 두 값의 차이가 커지는 평균 비율의 로그가 리아푸노프 지수다. 양수이면 혼돈이며, $r=4$에서는 정확히 $\ln2$다. 혼돈의 띠 사이에도 주기 3처럼 규칙적인 창이 나타난다.`,
  lim: '실제 생물의 수는 날씨, 천적, 나이 구조의 영향을 함께 받으므로 이 식으로 특정 집단을 예측할 수는 없다. 컴퓨터는 소수점 아래 약 16자리까지만 기억하므로, 혼돈일 때 오래 계산한 값은 정확한 수열과 다르다. 통계적인 모양은 믿을 수 있다.', next: ['double-pendulum', 'lorenz', 'standard-map'],
  terms: [['사상', 'map', '한 상태를 다음 상태로 보내는 규칙. 시간이 한 칸씩 띄엄띄엄 흐른다.'], ['분기', 'bifurcation', '매개변수가 어떤 값을 지날 때 움직임의 종류가 바뀌는 것.'], ['리아푸노프 지수', 'Lyapunov exponent', '가까운 두 상태가 벌어지는 평균 속도. 양수이면 혼돈이다.'], ['파이겐바움 상수', 'Feigenbaum constant', '주기 배가가 일어나는 간격의 비가 다가가는 값, 약 4.669.']],
  how: '분기 그림은 r마다 700번 되풀이한 뒤 900번의 값을 찍은 것이다. 리아푸노프 지수는 4000번의 평균이다.' },

{ id: 'lorenz', t: '로렌츠 끌개와 나비 효과', en: 'Lorenz attractor', lv: 3, ib: [],
  s: '거의 같은 상태에서 출발한 두 궤적이 같은 모양의 끌개 위에서 전혀 다른 길을 가는 과정을 따라가고, 벌어지는 속도를 측정한다.',
  sim: { ar: [1.24, 0.58], pan: 'pan-y', re: ['d'], p: { r: ['ρ (온도 차이의 세기)', '', 0, 60, 0.5, 28], d: ['처음 차이', '', -8, -1, 1, -5, { fmt: (v) => `10^{${String(v).replace('-', '−')}}` }] }, pre: [['고전적인 값', { r: 28, d: -5 }], ['한 점으로 수렴', { r: 14, d: -5 }], ['대류 없음', { r: 0.5, d: -5 }]], hint: '그림을 좌우로 끌어 회전시킨다.',
    init(p) { const f = lorenzF(28); let y = [1, 2, 20]; for (let i = 0; i < 2000; i++) y = rk4(y, (q) => f(q), 0.005); return { a: y, b: [y[0] + 10 ** p.d, y[1], y[2]], A: [], B: [], T: 0, H: [], yaw: 0.6, z: [Math.random() * 0] }; }, step(s, p, dt) { const f = lorenzF(p.r), n = 4, h = (dt * 1.1) / n; for (let i = 0; i < n; i++) { s.a = rk4(s.a, (q) => f(q), h); s.b = rk4(s.b, (q) => f(q), h); s.A.push(s.a); s.B.push(s.b); } while (s.A.length > 3200) { s.A.shift(); s.B.shift(); } s.T += dt * 1.1; s.H.push([s.T, log10(max(1e-14, hypot(...s.a.map((v, i) => v - s.b[i]))))]); if (s.H.length > 4000) s.H.shift(); if (!s.hd) s.yaw += dt * 0.08; },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.62, 0.38], 14) : g.cols(g.R, [0.6, 0.4], 26), c = cos(s.yaw), n = sin(s.yaw), S = min(A.w / 56, A.h / 54) * (p.r > 34 ? 34 / p.r + 0.0 : 1), X0 = A.x + A.w / 2, zc = max(6, p.r - 3), Y0 = A.y + A.h * 0.52, P = ([x, y, z]) => [X0 + (c * x + n * y) * S * 1.05, Y0 - (z - zc) * S]; g.clip(A, () => { g.pl(s.A.map(P), 's1/75', 1.2); g.pl(s.B.slice(-700).map(P), 's2/85', 1.2); g.ci(...P(s.b), 5, 's2', 'stage', 2); g.ci(...P(s.a), 5, 's1', 'stage', 2); }); g.leg([['첫째 궤적', 's1'], ['둘째 궤적', 's2']], A.x, A.y + 8);
      const t1 = max(35, s.T), V = g.plot(B, { x: [t1 - 35, t1], y: [min(-9, p.d - 1), 2.2], xl: '시간', yl: '두 궤적 사이의 거리(로그)', yt: range(6, (i) => { const v = -8 + 2 * i; return [v, `10^{${String(v).replace('-', '−')}}`]; }) }); if (p.r > 24.74 && p.r < 40) V.cv([[0, p.d], [40, p.d + (40 * 0.9056) / Math.LN10]], 'sub', 1.4, [5, 4]); V.cv(s.H, 's7', 2.2);
    },
    drag(s, p, x, y, ph, g) { if (ph === 0) { if (x > (g.nar ? g.W : g.W * 0.6) || (g.nar && y > g.H * 0.6)) return false; s.hd = [x, s.yaw]; } if (s.hd) s.yaw = s.hd[1] - (x - s.hd[0]) * 0.01; if (ph === 2) s.hd = null; },
    read(s, p) { const d = 10 ** (s.H.length ? s.H[s.H.length - 1][1] : p.d); let l = NaN; const H = s.H.filter((q) => q[1] < -0.2 && q[0] > 0.5), z = s.H.find((q) => q[1] >= -0.2); if (z && s.H[0][0] < 0.1) l = ((z[1] - p.d) * Math.LN10) / z[0]; return [['움직임의 종류', p.r <= 1 ? '정지(대류 없음)' : p.r < 24.74 ? '정상 상태로 수렴(긴 과도기 가능)' : '혼돈(일부 ρ는 주기적)'], ['두 궤적 사이의 거리', sig(d, 2)], ['벌어진 속도(측정)', p.r < 24.74 ? '벌어지지 않음' : isFinite(l) ? fx(l, 2) : '측정 중'], ['알려진 지수(ρ = 28)', '0.906']]; } },
  q: [['처음 차이를 1000분의 1로 줄이면 예측할 수 있는 시간은 1000배로 늘어나는가?', '늘어나지 않는다. 차이가 $e^{\\lambda t}$로 커지므로 늘어나는 시간은 $\\ln1000/\\lambda\\approx7.6$로 항상 일정한 양이다. 관측을 정밀하게 해도 예측 기간이 조금씩만 길어지는 이유다.'], ['두 궤적이 완전히 달라진 뒤에도 같은 점은 무엇인가?', '같은 끌개 위에 머문다. 어느 순간의 상태는 예측할 수 없지만, 얼마나 자주 어느 쪽 날개에 있는지 같은 통계는 예측할 수 있다. 날씨와 기후의 차이와 비슷하다.']],
  x: R`## 직관
1961년 로렌츠는 날씨 모형을 다시 계산하며 0.506127 대신 반올림한 0.506을 넣었다. 처음에는 비슷하던 결과가 얼마 뒤 전혀 달라졌다. 계산이 틀린 것이 아니라 방정식의 성질이었다.
## 방정식
[[convection|대류 방정식]]을 세 개의 모드로 줄이면 다음과 같다.
$$\dot x=\sigma(y-x)$$
$$\dot y=x(\rho-z)-y$$
$$\dot z=xy-\beta z$$
$x$는 순환의 세기, $y$는 오르내리는 유체의 온도 차이, $z$는 온도 분포가 직선에서 벗어난 정도다. 여기서는 $\sigma=10$, $\beta=8/3$이다.
## 평형과 안정성
- $\rho<1$: 원점만 안정하다. 대류가 없다.
- $1<\rho<24.74$: 두 평형 $x=y=\pm\sqrt{\beta(\rho-1)}$, $z=\rho-1$이 안정하다. 정상적인 대류다.
- $\rho>24.74$: 안정한 평형이 없다. 궤적은 갇힌 영역 안에서 영원히 되풀이되지 않는다.

## 부피가 줄어드는 흐름
$$\nabla\cdot\mathbf f=-(\sigma+1+\beta)=-13.67$$
이므로 상태 공간의 부피가 $e^{-13.67t}$로 줄어든다. 궤적은 결국 부피가 0인 집합에 붙는다. 그런데 한 방향으로는 계속 늘어나야 하므로, 늘이고 접기를 되풀이한 겹겹의 구조가 된다. 차원이 약 2.06인 기묘한 끌개다.
## 벌어지는 속도
$$|\delta(t)|\approx|\delta_0|\,e^{\lambda t},\qquad\lambda\approx0.906$$
오차 $\varepsilon$까지 허용할 때 예측할 수 있는 시간은 $t\approx\frac1\lambda\ln\frac{\varepsilon}{|\delta_0|}$이다. 거리가 끌개의 크기에 이르면 더 커지지 않는다.
## 의미
결정론적인 법칙이 예측 가능성을 보장하지 않는다. 필요한 정밀도가 시간에 따라 지수적으로 늘어나기 때문이다.`,
  lim: '대류를 세 개의 수로 줄인 모형이라 ρ가 크면 실제 유체의 대류를 정확히 나타내지 않는다. 표시한 궤적도 수치 오차 때문에 정확한 해에서 벗어나지만, 끌개의 모양과 통계는 믿을 수 있다. ρ가 약 24.06과 24.74 사이이면 처음 상태에 따라 혼돈과 정상 상태가 함께 나타난다.', next: ['turbulence', 'kuramoto'],
  terms: [['끌개', 'attractor', '시간이 지나면 궤적들이 다가가 머무는 상태의 집합.'], ['기묘한 끌개', 'strange attractor', '프랙탈 구조를 가지며 그 위의 운동이 혼돈인 끌개.'], ['나비 효과', 'butterfly effect', '처음 조건의 작은 차이가 시간이 지나며 크게 벌어지는 성질.'], ['소산계', 'dissipative system', '상태 공간의 부피가 줄어드는 계.']],
  how: '4차 룽게–쿠타법으로 적분하며 시간 간격은 약 0.005다. 점선은 문헌에 알려진 최대 리아푸노프 지수의 기울기다.' },

{ id: 'kuramoto', t: '동기화와 구라모토 모형', en: 'synchronization', lv: 3, ib: [],
  s: '저마다 다른 속도로 도는 진동자들을 약하게 이어, 결합이 문턱을 넘는 순간 스스로 박자를 맞추기 시작하는 모습을 관찰한다.',
  sim: { ar: [1.14, 0.54], p: { K: ['결합의 세기 K', '', 0, 4, 0.05, 1.6], g: ['고유 진동수가 퍼진 폭 γ', '', 0.1, 1, 0.05, 0.5] }, pre: [['문턱 아래', { K: 0.6, g: 0.5 }], ['문턱 바로 위', { K: 1.3, g: 0.5 }], ['강한 결합', { K: 3.5, g: 0.5 }]], acts: { '위상 흩뜨리기': (s) => { s.th = s.th.map(() => s.r.u() * TAU); } },
    init: () => { const N = 240, r = new RNG(12), w = range(N, (i) => tan(PI * ((i + 0.5) / N - 0.5))); return { N, r, w, th: range(N, () => r.u() * TAU), H: [], M: [] }; }, op(s) { let c = 0, n = 0; for (const t of s.th) { c += cos(t); n += sin(t); } return [hypot(c, n) / s.N, atan2(n, c)]; },
    step(s, p, dt) { const h = dt * 1.6, F = (th) => { let c = 0, n = 0; for (const t of th) { c += cos(t); n += sin(t); } c /= s.N; n /= s.N; return th.map((t, i) => p.g * s.w[i] + p.K * (n * cos(t) - c * sin(t))); }, a = F(s.th), b = F(s.th.map((t, i) => t + (h / 2) * a[i])); s.th = s.th.map((t, i) => t + h * b[i]); const r = this.op(s)[0]; s.H.push([s.t, r]); if (s.H.length > 1500) s.H.shift(); }, on(s) { s.k0 = s.t; },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.54, 0.46], 14) : g.cols(g.R, [0.46, 0.54], 26), rr = min(A.w, A.h - 18) * 0.43, X = A.x + A.w / 2, Y = A.y + A.h / 2 + 9, [r, f] = this.op(s); g.ci(X, Y, rr, null, 'line', 1.5); s.th.forEach((t, i) => { const lk = abs(p.g * s.w[i]) < p.K * r, q = rr * (0.93 + 0.1 * ((i * 0.618) % 1)); g.ci(X + q * cos(t), Y - q * sin(t), 3.4, lk ? 's1' : 's2/75'); }); g.ar(X, Y, X + r * rr * cos(f), Y - r * rr * sin(f), 's3', 5); g.leg([['박자가 맞은 것', 's1'], ['따로 도는 것', 's2'], ['평균', 's3']], A.x, A.y + 8);
      const [C, D] = g.nar ? g.cols(B, [1, 1], 14) : g.rows(B, [1, 1], 18), t1 = max(20, s.t), V = g.plot(C, { x: [t1 - 20, t1], y: [0, 1.05], xl: '시간 (s)', yl: '질서 변수 r' }); V.cv(s.H, 's3', 2.2); const Kc = 2 * p.g, U = g.plot(D, { x: [0, 4], y: [0, 1.05], xl: '결합의 세기 K', yl: '오래 지난 뒤의 r' }); U.cv([[0, 0], [Kc, 0], ...range(80, (i) => { const K = Kc + ((4 - Kc) * (i + 1)) / 80; return [K, sqrt(1 - Kc / K)]; })], 'sub', 2, [5, 4]); U.vl(Kc, 's8', 'K_c'); const q = s.H.slice(-180); U.dot(p.K, q.length ? q.reduce((a, b) => a + b[1], 0) / q.length : r, 's3', 6);
    },
    read(s, p) { const [r] = this.op(s), q = s.H.slice(-180), Kc = 2 * p.g; return [['질서 변수 r', fx(r, 2)], ['최근 3초 평균', fx(q.length ? q.reduce((a, b) => a + b[1], 0) / q.length : r, 2)], ['이론값', fx(p.K > Kc ? sqrt(1 - Kc / p.K) : 0, 2)], ['문턱 K_c = 2γ', fx(Kc, 2)]]; } },
  q: [['결합을 0에서 조금씩 키우면 동기화도 조금씩 늘어나는가?', '문턱 $K_c$까지는 거의 늘지 않다가 그 뒤에 빠르게 늘어난다. 박자가 맞은 무리가 커질수록 다른 진동자를 끄는 힘도 세져 스스로 강화되기 때문이다.'], ['박자가 맞은 뒤에도 따로 도는 진동자가 남는 이유는 무엇인가?', '고유 진동수가 평균에서 너무 멀어, 평균장이 끄는 힘 $Kr$로는 붙잡을 수 없기 때문이다.']],
  x: R`## 직관
공연장의 박수는 처음에는 제각각이다가 어느 순간 한 박자로 모인다. 지휘자가 없어도 서로의 소리를 듣고 조금씩 맞추기 때문이다. 반딧불이의 깜빡임, 심장 박동 조율 세포, 전력망의 발전기도 같은 문제다.
## 모형
진동자 $i$의 위상 $\theta_i$가 고유 진동수 $\omega_i$로 돌면서 모든 진동자와 약하게 이어져 있다.
$$\dot\theta_i=\omega_i+\frac KN\sum_{j=1}^N\sin(\theta_j-\theta_i)$$
질서 변수를 $re^{i\psi}=\frac1N\sum_je^{i\theta_j}$로 정의하면 식이 놀랍도록 단순해진다.
$$\dot\theta_i=\omega_i+Kr\sin(\psi-\theta_i)$$
모두가 하나의 평균장과만 상호작용하는 것과 같다.
## 자기 일관성
평균과 함께 도는 좌표계에서 $|\omega_i|<Kr$인 진동자는 $\sin(\theta_i-\psi)=\omega_i/Kr$에 고정되고 나머지는 계속 돈다. 고정된 무리만으로 $r$을 다시 계산하면
$$1=K\int_{-\pi/2}^{\pi/2}\cos^2\theta\;g(Kr\sin\theta)\,d\theta$$
이다. $r\to0$으로 보내면 문턱을 얻는다.
$$K_c=\frac2{\pi g(0)}$$
고유 진동수가 로런츠 분포(반폭 $\gamma$)이면 정확히 풀린다.
$$K_c=2\gamma,\qquad r=\sqrt{1-\frac{K_c}K}$$
## 상전이로 보기
$r$은 문턱 위에서 $(K-K_c)^{1/2}$로 커진다. 강자성체의 평균장 이론과 같은 지수다. 다만 여기서는 온도가 아니라 고유 진동수의 다양성이 질서를 방해한다.
## 사례
2000년 런던의 밀레니엄 다리는 개통일에 좌우로 크게 흔들렸다. 다리의 흔들림이 보행자의 걸음을 맞추고, 맞춰진 걸음이 흔들림을 키웠다는 설명이 이 모형으로 제시되었다.`,
  lim: '모든 진동자가 똑같이 연결되어 있고 진폭은 변하지 않는다고 두었다. 이웃끼리만 연결되면 1차원과 2차원에서는 전체 동기화가 일어나지 않을 수 있다. 진동자가 240개뿐이어서 문턱 근처와 아래에서도 r이 약 0.1 이하로 요동한다.', next: ['ising', 'josephson', 'vicsek'],
  terms: [['동기화', 'synchronization', '서로 다른 진동수의 진동자들이 상호작용으로 같은 진동수를 갖게 되는 현상.'], ['질서 변수', 'order parameter', '질서가 있는 정도를 나타내는 양. 여기서는 위상을 평균한 벡터의 길이다.'], ['평균장', 'mean field', '모든 상대의 영향을 하나의 평균으로 바꾸어 나타낸 것.']],
  how: '고유 진동수는 로런츠 분포를 240등분한 값이다. 표시한 진동수는 전체의 평균을 뺀 값이어서 박자가 맞은 무리는 거의 멈춘 것처럼 보인다.' },
];

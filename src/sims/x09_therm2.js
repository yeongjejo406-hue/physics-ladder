import { PI, TAU, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, fx, sig, mod, exp, log, log10, floor, ceil, round, bisect, atan2, RNG } from '../core/util.js';
import { C as TH } from '../core/gfx.js';
const R = String.raw, RGB = (k) => TH.rgb[k] || [128, 128, 128];
// 3차원 이상 기체: ∫√e/(exp((e−μ)/t)+σ)de, 밀도는 페르미 기체의 T=0 값(2/3)으로 고정
export const qI = (mu, t, sg, pw = 0.5) => { const X = sqrt(max(mu, 0) + 34 * t), n = 700, h = X / n; let s = 0; for (let i = 1; i <= n; i++) { const x = i * h, u = (x * x - mu) / t, d = sg > 0 ? exp(u) + 1 : sg < 0 ? Math.expm1(u) : exp(u); s += (2 * x ** (2 * pw + 1)) / d * (i === n ? 0.5 : 1); } if (sg < 0 && mu === 0 && pw === 0.5) s += t; return s * h; };
export const TCB = ((2 / 3) / (0.886226925 * 2.612375349)) ** (2 / 3);
export const muQ = (t, k) => (k === 'm' ? t * log((2 / 3) / (0.886226925 * t ** 1.5)) : k === 'f' ? bisect((m) => qI(m, t, 1) - 2 / 3, -60 * t - 2, 1.001) : t <= TCB ? 0 : bisect((m) => qI(m, t, -1) - 2 / 3, -60 * t - 2, -1e-9));
export const polyG = (s, z) => { let a = 0, p = 1; for (let k = 1; k < 4000; k++) { p *= z; const d = p / k ** s; a += d; if (d < 1e-9 * a) break; } return a; };
// 최적 당김 퍼텐셜의 세기를 바꾸며 한 일 (kT = 마찰 계수 = 처음 세기 = 1)
export const workRun = (k0, k1, tau, r) => { let x = r.n() / sqrt(k0), W = 0; const h0 = 0.04 / max(k0, k1), n = max(1, ceil(tau / h0)), h = tau / n, dk = (k1 - k0) / n; if (tau < 1e-6) return ((k1 - k0) * x * x) / 2; for (let i = 0; i < n; i++) { const k = k0 + dk * (i + 0.5); W += (dk * x * x) / 4; const e = exp(-k * h); x = x * e + sqrt((1 - e * e) / k) * r.n(); W += (dk * x * x) / 4; } return W; };
export class XY {
  constructor(L, T, seed = 3, cold) { const N = L * L, r = (this.r = new RNG(seed)); this.L = L; this.T = T; this.x = new Float64Array(N); this.y = new Float64Array(N); for (let i = 0; i < N; i++) { const a = cold ? 0 : r.u() * TAU; this.x[i] = cos(a); this.y[i] = sin(a); } this.d = 1.2; }
  h(i) { const { L, x, y } = this, c = i % L, r = i - c, a = r + (c + 1) % L, b = r + (c + L - 1) % L, u = (i + L) % (L * L), d = (i - L + L * L) % (L * L); return [x[a] + x[b] + x[u] + x[d], y[a] + y[b] + y[u] + y[d]]; }
  sweep() { const { L, x, y, r, T } = this, N = L * L; let ok = 0; for (let p = 0; p < 2; p++) for (let j = 0; j < L; j++) for (let c = (j + p) % 2; c < L; c += 2) { const i = j * L + c, [hx, hy] = this.h(i), a = (r.u() - 0.5) * 2 * this.d, C = cos(a), S = sin(a), X = x[i] * C - y[i] * S, Y = x[i] * S + y[i] * C, dE = -((X - x[i]) * hx + (Y - y[i]) * hy); if (dE <= 0 || r.u() < exp(-dE / T)) { const n = 1.5 - (X * X + Y * Y) / 2; x[i] = X * n; y[i] = Y * n; ok++; } } this.d = clamp(this.d * (ok / N > 0.5 ? 1.05 : 0.95), 0.1, PI); }
  over() { const { L, x, y } = this; for (let p = 0; p < 2; p++) for (let j = 0; j < L; j++) for (let c = (j + p) % 2; c < L; c += 2) { const i = j * L + c, [hx, hy] = this.h(i), q = hx * hx + hy * hy; if (q < 1e-12) continue; const k = (2 * (x[i] * hx + y[i] * hy)) / q; x[i] = k * hx - x[i]; y[i] = k * hy - y[i]; } }
  meas() { const { L, x, y } = this; let e = 0, sx = 0, sy = 0, cx = 0; for (let j = 0; j < L; j++) for (let c = 0; c < L; c++) { const i = j * L + c, a = j * L + (c + 1) % L, u = ((j + 1) % L) * L + c, cc = x[i] * x[a] + y[i] * y[a], cu = x[i] * x[u] + y[i] * y[u]; cx += cc + cu; sx += x[i] * y[a] - y[i] * x[a]; sy += x[i] * y[u] - y[i] * x[u]; } return { E: -cx / L / L, c: cx / 2 / L / L, s: (sx * sx + sy * sy) / 2 / L / L }; }
  vort() { const { L, x, y } = this, V = [], w = (a) => (a > PI ? a - TAU : a <= -PI ? a + TAU : a), t = range(L * L, (i) => atan2(y[i], x[i])); for (let j = 0; j < L; j++) for (let c = 0; c < L; c++) { const a = t[j * L + c], b = t[j * L + (c + 1) % L], d = t[((j + 1) % L) * L + (c + 1) % L], e = t[((j + 1) % L) * L + c], q = round((w(b - a) + w(d - b) + w(e - d) + w(a - e)) / TAU); if (q) V.push([c + 0.5, j + 0.5, q]); } return V; }
}
export default [
{ id: 'quantum-gas', t: '페르미온과 보손의 분포', en: 'quantum statistics', lv: 3, ib: [],
  s: '같은 밀도의 이상 기체를 식혀 가며, 한 상태에 하나만 들어가는 입자와 몇이든 들어가는 입자가 어떻게 다르게 쌓이는지 비교한다.',
  sim: { ar: [1.2, 0.56], p: { k: ['입자의 종류', { f: '페르미온', b: '보손', m: '고전 입자' }, 'f'], t: ['온도 T/T_F', '', 0.02, 2, 0.02, 0.1] }, pre: [['차가운 페르미온', { k: 'f', t: 0.04 }], ['응축한 보손', { k: 'b', t: 0.2 }], ['뜨거우면 모두 비슷하다', { k: 'f', t: 2 }]],
    rows: range(15, (i) => { const e = (i + 0.5) * 0.15; return [e, round(3 + 9 * sqrt(e))]; }), init: () => ({ r: new RNG(4), c: 1, O: null }), on(s) { s.c = 1; }, f: (e, t, k, mu) => { const u = (e - mu) / t; return k === 'f' ? 1 / (exp(u) + 1) : k === 'b' ? 1 / max(1e-9, Math.expm1(u)) : exp(-u); },
    step(s, p, dt) { s.c += dt; if (s.c < 0.8 && s.O) return; s.c = 0; const mu = muQ(p.t, p.k); s.O = this.rows.map(([e, g]) => range(g, () => { const n = this.f(e, p.t, p.k, mu), u = s.r.u(); if (p.k === 'f') return u < n ? 1 : 0; if (p.k === 'b') { const q = n / (1 + n); return floor(log(1 - u) / log(q)); } let k = 0, P = exp(-n), S = P; while (u > S && k < 30) { k++; P *= n / k; S += P; } return k; })); },
    draw(g, s, p) {
      if (!s.O) this.step(s, p, 0); const [A, B] = g.nar ? g.rows(g.R, [0.46, 0.54], 16) : g.cols(g.R, [0.46, 0.54], 28), mu = muQ(p.t, p.k), col = { f: 's1', b: 's2', m: 's3' }, y0 = A.y + A.h - 26, H = A.h - 44, Y = (e) => y0 - (e / 2.25) * H, w = min(24, (A.w - 54) / 17); g.tx('에너지 상태와 그 순간의 입자', A.x, A.y + 6, 'sub', 11.5); this.rows.forEach(([e, n], i) => { const X0 = A.x + A.w / 2 + 14 - (n * w) / 2; for (let j = 0; j < n; j++) { const x = X0 + (j + 0.5) * w, y = Y(e), c = s.O[i]?.[j] || 0; g.ln(x - w * 0.36, y + 5, x + w * 0.36, y + 5, 'sub/70', 1.4); if (c > 0) { const rr = min(w * 0.42, 3.2 + 1.5 * sqrt(c - 1)); g.ci(x, y + 4 - rr, rr, col[p.k]); if (c > 2) g.tx(c, x, y + 4 - rr, 'stage', 9.5, 'center', 'middle', 700); } } }); if (mu > 0) { g.ln(A.x + 30, Y(mu), A.x + A.w, Y(mu), 's8', 1.6, [5, 4]); g.tx('μ', A.x + 22, Y(mu), 'ink', 12.5, 'right', 'middle', 600); } if (p.k === 'b' && p.t < TCB) { const n0 = 1 - (p.t / TCB) ** 1.5; g.re(A.x + 30, y0 + 6, (A.w - 30) * n0, 13, 's2'); g.tx(`바닥상태에 ${fx(n0 * 100, 0)}%`, A.x + 36, y0 + 12.5, 'stage', 11, 'left', 'middle', 700); }
      const [C, D] = g.rows(B, [1, 1], 18), V = g.plot(C, { x: [0, 2.4], y: [0, 2.2], xl: '에너지 E/E_F', yl: '상태 하나의 평균 입자 수' }), U = g.plot(D, { x: [0, 2.4], y: [0, 1.15], xl: '에너지 E/E_F', yl: '에너지에 따른 입자 수' }); for (const k of ['f', 'b', 'm']) { const m = muQ(p.t, k), on = k === p.k; V.fn((e) => min(9, this.f(max(e, 1e-6), p.t, k, m)), col[k] + (on ? '' : '/45'), on ? 2.8 : 1.5); U.fn((e) => sqrt(e) * min(1e6, this.f(max(e, 1e-6), p.t, k, m)), col[k] + (on ? '' : '/45'), on ? 2.8 : 1.5); } U.fn((e) => sqrt(e), 'sub', 1.3, [4, 4]); g.leg([['페르미온', 's1'], ['보손', 's2'], ['고전', 's3']], V.b.x + V.b.w, V.b.y - 11, 'right');
    },
    read(s, p) { const k = p.k + p.t; if (s.k !== k) { s.k = k; const mu = muQ(p.t, p.k), E = p.k === 'm' ? 1.5 * p.t : qI(mu, p.t, p.k === 'f' ? 1 : -1, 1.5) / (2 / 3); s.R = [mu, E]; } return [['화학 퍼텐셜 μ/E_F', fx(s.R[0], 3)], ['입자 하나의 평균 에너지', fx(s.R[1], 3) + ' E_F'], ['고전 값(1.5 k_BT)과 비교', fx(s.R[1] / (1.5 * p.t), 2) + '배'], ...(p.k === 'b' ? [['응축 온도', fx(TCB, 3) + ' T_F']] : [])]; } },
  q: [['온도를 0에 가깝게 내려도 페르미온 기체의 압력이 사라지지 않는 이유는 무엇인가?', '낮은 상태가 이미 차 있어 나머지 입자가 높은 에너지 상태를 차지해야 하기 때문이다. 절대영도에서도 평균 에너지는 $\\tfrac35E_F$다. 백색왜성이 이 압력으로 버틴다.'], ['온도를 충분히 높이면 세 분포가 같아지는 이유는 무엇인가?', '상태 하나에 들어 있을 평균 입자 수가 1보다 훨씬 작아지기 때문이다. 같은 상태에 둘이 만날 일이 거의 없으면 겹쳐도 되는지 아닌지가 문제 되지 않는다.']],
  x: R`## 직관
영화관 좌석을 생각해 보자. 페르미온은 한 자리에 한 명만 앉을 수 있어, 앞자리가 차면 뒤로 밀려난다. 보손은 한 자리에 몇 명이든 앉을 수 있고, 이미 사람이 많은 자리를 오히려 좋아한다.
## 분포의 유도
에너지 $E$인 상태 하나만 떼어 보자. 온도 $T$, 화학 퍼텐셜 $\mu$인 저장체와 입자를 주고받을 때 $n$개가 들어 있을 확률은 $e^{-n(E-\mu)/k_BT}$에 비례한다. $x=e^{-(E-\mu)/k_BT}$라 하면
- 페르미온($n=0,1$): $\langle n\rangle=\dfrac{x}{1+x}$
- 보손($n=0,1,2,\dots$): $\langle n\rangle=\dfrac{\sum nx^n}{\sum x^n}=\dfrac{x}{1-x}$

이다. 정리하면 다음과 같다.
$$\langle n\rangle=\frac1{e^{(E-\mu)/k_BT}\pm1}$$
$+$가 페르미–디랙, $-$가 보스–아인슈타인 분포다. $E-\mu\gg k_BT$이면 둘 다 볼츠만 인자가 된다.
## 화학 퍼텐셜은 밀도가 정한다
상태 밀도 $g(E)\propto\sqrt E$에 분포를 곱해 더한 값이 전체 입자 수와 같아야 한다. 온도를 낮추면 $\mu$가 올라간다.
- 페르미온: $\mu\to E_F$. 페르미 에너지까지 꽉 찬 계단이 된다.
- 보손: $\mu$는 0을 넘을 수 없다. 0에 이른 뒤 남는 입자는 모두 바닥상태로 들어간다.
$$E_F=\frac{\hbar^2}{2m}\left(3\pi^2n\right)^{2/3}$$
## 규모
금속의 전도 전자는 $E_F$가 수 eV, 곧 $T_F$가 수만 K다. 상온은 $T/T_F\sim0.01$이라 전자 대부분이 얼어붙은 것과 같고, $E_F$ 근처의 $k_BT$ 폭에 있는 전자만 열을 받는다. 전자의 비열이 고전 이론보다 훨씬 작은 이유다.
$$C_V\approx\frac{\pi^2}2Nk_B\frac T{T_F}$$`,
  lim: '입자끼리의 상호작용을 무시한 균일한 3차원 기체다. 비교를 위해 세 종류의 입자에 같은 상태 밀도를 주었다. 실제로는 스핀에 따라 상태의 수가 다르다. 금속 안의 전자처럼 상호작용이 강해도 이 그림이 잘 맞는 것은 페르미 액체 이론으로 설명된다.', next: ['bec', 'white-dwarf', 'fermi-surface'],
  terms: [['페르미온', 'fermion', '스핀이 반정수이고 한 상태에 하나만 들어갈 수 있는 입자. 전자, 양성자, 중성자가 있다.'], ['보손', 'boson', '스핀이 정수이고 한 상태에 몇이든 들어갈 수 있는 입자. 광자, 헬륨-4 원자가 있다.'], ['페르미 에너지', 'Fermi energy', '절대영도에서 채워진 가장 높은 상태의 에너지.'], ['화학 퍼텐셜', 'chemical potential', '입자 하나를 더할 때의 자유 에너지 변화. 입자의 흐름을 정한다.']],
  how: '세 분포의 화학 퍼텐셜은 전체 입자 수가 같도록 수치 적분과 이분법으로 구한다. 왼쪽 그림은 그 분포에서 무작위로 뽑은 한 순간이며, 동그라미 속 숫자는 같은 상태에 있는 입자의 수다. 층마다 칸의 수는 상태 밀도를 어림한 것이다.' },

{ id: 'bec', t: '보스–아인슈타인 응축', en: 'Bose–Einstein condensation', lv: 4, ib: [],
  s: '가둔 원자 기체를 식히며 넓게 퍼진 구름 한가운데에 갑자기 뾰족한 봉우리가 솟는 순간을 찾고, 응축된 비율을 측정한다.',
  sim: { ar: [1.32, 0.58], p: { T: ['온도 T/T_c', '', 0.05, 1.6, 0.01, 1.2], N: ['원자의 수', '', 4, 7, 0.25, 5, { fmt: (v) => sig(10 ** v, 2) }], w: ['포획 진동수', 'Hz', 20, 300, 10, 100] }, acts: { '식히기': (s) => { s.go = -1; }, '데우기': (s) => { s.go = 1; } }, pre: [['응축 전', { T: 1.2 }], ['막 응축', { T: 0.92 }], ['거의 모두 응축', { T: 0.3 }]],
    z: (T) => (T <= 1 ? 1 : bisect((z) => polyG(3, z) - 1.2020569 / T ** 3, 0, 1)), prof(p) { const k = p.T + '/' + p.N; if (this.k !== k) { this.k = k; const z = this.z(p.T), n0 = max(0, 1 - p.T ** 3), a = range(241, (i) => { const r = i * 0.05; return (polyG(2, z * exp(-(r * r) / (2 * p.T))) * p.T * p.T) / (TAU * 1.2020569); }), Rc = 0.42 * (10 ** (p.N - 5) * max(n0, 1e-3)) ** 0.2 * 1.9; this.P = { z, n0, a, Rc }; } return this.P; },
    init: () => ({ go: 0, F: new Float32Array(128 * 128) }), step(s, p, dt, api) { if (s.go) { const v = p.T + s.go * dt * 0.16; if (v < 0.06 || v > 1.55) s.go = 0; api.set('T', clamp(v, 0.05, 1.6)); } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.58, 0.42], 14) : g.cols(g.R, [0.5, 0.5], 28), q = this.prof(p), S = min(A.w, A.h), r = { x: A.x + (A.w - S) / 2, y: A.y + (A.h - S) / 2, w: S, h: S }, W = 4.2, den = (d) => { const i = min(239, d / 0.05), j = floor(i), th = q.a[j] + (q.a[j + 1] - q.a[j]) * (i - j), c = d < q.Rc ? ((q.n0 * 5) / (TAU * q.Rc ** 2)) * (1 - (d / q.Rc) ** 2) ** 1.5 : 0; return [th, c]; }; for (let j = 0; j < 128; j++) for (let i = 0; i < 128; i++) { const d = hypot((i / 63.5 - 1) * W, (j / 63.5 - 1) * W), [t, c] = den(d); s.F[j * 128 + i] = 1 - exp(-(t + c) * 5.5); } g.field(s.F, 128, 128, r, { map: 'hot', lo: 0, hi: 1 }); g.re(r.x, r.y, r.w, r.h, null, 'line', 1); g.tx('가둠을 풀고 퍼지게 한 뒤의 그림자 사진', r.x + 6, r.y + 12, 'ink', 11.5, 'left', 'middle', 400, true);
      const [C, D] = g.nar ? g.cols(B, [1, 1], 14) : g.rows(B, [1, 1], 18), pk = max(...range(3, (i) => { const [t, c] = den(i * 0.1); return t + c; })), V = g.plot(C, { x: [-W, W], y: [0, max(0.24, pk * 1.12)], xl: '중심에서의 위치', yl: '원자의 밀도', yt: [] }); V.fn((x) => { const [t, c] = den(abs(x)); return t + c; }, 's2', 2.6); V.fn((x) => den(abs(x))[0], 's1', 1.8, [5, 4]); g.leg([['열적 구름', 's1', true]], V.b.x + V.b.w, V.b.y + 6, 'right'); const U = g.plot(D, { x: [0, 1.6], y: [0, 1.08], xl: '온도 T/T_c', yl: '응축된 비율' }); U.fn((t) => max(0, 1 - t ** 3), 's2', 2.4); U.fn((t) => max(0, 1 - t ** 1.5), 'sub', 1.3, [4, 4]); U.dot(p.T, q.n0, 's2', 6);
    },
    read(s, p) { const q = this.prof(p), N = 10 ** p.N, Tc = (1.054571817e-34 * TAU * p.w * (N / 1.2020569) ** (1 / 3)) / 1.380649e-23; return [['응축된 비율 1 − (T/T_c)³', fx(q.n0 * 100, 1) + '%'], ['임계 온도 T_c', sig(Tc * 1e9, 3) + ' nK'], ['현재 온도', sig(Tc * p.T * 1e9, 3) + ' nK'], ['바닥상태의 원자 수', q.n0 > 0 ? sig(q.n0 * N, 2) : '거의 없음']]; } },
  q: [['응축은 원자들이 서로 끌어당겨 한곳에 모이는 현상인가?', '아니다. 상호작용이 없는 이상 기체에서도 일어난다. 높은 상태들이 받아들일 수 있는 원자의 수에 한계가 있고, 넘치는 원자가 모두 바닥상태로 들어가기 때문이다.'], ['임계 온도에서 열에너지 $k_BT_c$는 진동자의 에너지 간격 $\\hbar\\omega$보다 작은가?', '훨씬 크다. 원자가 10만 개이면 약 44배다. 온도가 낮아서 바닥상태에 있는 것이 아니라, 보손의 통계가 바닥상태를 거시적으로 채운다.']],
  x: R`## 직관
온도를 낮추면 원자의 파동 묶음이 길어진다. 이웃한 원자의 파동이 서로 겹칠 만큼 길어지면 원자를 구별할 수 없고, 보손은 하나의 파동에 함께 들어간다. 수백만 개의 원자가 한 파동함수로 움직인다.
## 겹침의 조건
열적 드브로이 파장 $\lambda_T=\dfrac{h}{\sqrt{2\pi mk_BT}}$를 쓰면 균일한 기체의 응축 조건은
$$n\lambda_T^3=\zeta(3/2)\approx2.612$$
이다.
## 조화 퍼텐셜에서의 유도
상태 밀도는 $g(E)=\dfrac{E^2}{2(\hbar\omega)^3}$이다. $\mu=0$일 때 들뜬 상태가 받아들일 수 있는 최대 원자 수는
$$N_{\text{ex}}=\int_0^\infty\frac{g(E)\,dE}{e^{E/k_BT}-1}¦=\zeta(3)\left(\frac{k_BT}{\hbar\omega}\right)^3$$
이다. $N_{\text{ex}}=N$이 되는 온도가 임계 온도다.
$$k_BT_c=\hbar\omega\left(\frac N{\zeta(3)}\right)^{1/3}\approx0.94\,\hbar\omega N^{1/3}$$
$$\frac{N_0}N=1-\left(\frac T{T_c}\right)^3$$
균일한 기체라면 지수가 $3/2$이다(점선).
## 응축체의 파동함수
약하게 상호작용하는 응축체는 그로스–피타옙스키 방정식을 따른다.
$$i\hbar\partial_t\psi=\left[-\frac{\hbar^2\nabla^2}{2m}+V+\frac{4\pi\hbar^2a_s}m|\psi|^2\right]\psi$$
원자가 많으면 운동 에너지를 무시할 수 있어 밀도가 뒤집힌 포물선이 된다(토머스–페르미 근사). 화면의 뾰족한 봉우리가 이 모양이다.
## 질서와 대칭
응축체는 위상을 하나 골라 $U(1)$ 대칭을 자발적으로 깬다. 두 응축체를 겹치면 간섭무늬가 나타나고, 회전시키면 양자화된 소용돌이가 생긴다.
## 역사
1925년 아인슈타인이 예측했고, 1995년 루비듐 원자 약 2000개를 약 170 nK까지 식혀 처음 만들었다. 이 업적은 2001년 노벨 물리학상을 받았다.`,
  lim: '임계 온도와 응축 비율은 상호작용이 없는 이상 기체의 식이다. 원자가 유한하고 서로 밀어내면 $T_c$가 몇 % 낮아지고 전이가 조금 완만해진다. 사진의 봉우리 폭은 실제 비율을 어림한 것이다.', next: ['ginzburg-landau', 'josephson'],
  terms: [['보스–아인슈타인 응축', 'Bose–Einstein condensate', '보손의 거시적인 수가 하나의 양자 상태를 차지한 상태.'], ['열적 드브로이 파장', 'thermal de Broglie wavelength', '온도 T에서 입자의 전형적인 물질파 파장.'], ['비행시간 측정', 'time-of-flight imaging', '가둠을 없애고 퍼지게 한 뒤 모양을 찍어 처음의 속도 분포를 얻는 방법.'], ['거시적 점유', 'macroscopic occupation', '한 상태의 입자 수가 전체 입자 수에 비례하는 상황.']],
  how: '열적 구름은 이상 보스 기체의 정확한 분포(폴리로그 함수)로, 응축체는 토머스–페르미 모양으로 그린다. 임계 온도는 원자의 수와 포획 진동수로 계산하며 원자의 질량에는 의존하지 않는다.' },

{ id: 'jarzynski', t: '요동 정리와 자친스키 등식', en: 'fluctuation theorems', lv: 4, ib: [],
  s: '아주 작은 계를 빠르게 잡아당기는 실험을 수천 번 되풀이해, 열역학 제2법칙이 평균으로만 성립함과 그 뒤에 숨은 정확한 등식을 확인한다.',
  sim: { ar: [1.32, 0.58], re: true, p: { k: ['최종 세기 ÷ 처음 세기', '', -2, 3, 0.1, 2, { fmt: (v) => sig(2 ** v, 3) }], l: ['바꾸는 데 걸리는 시간(완화 시간 = 1)', '', -1.5, 1.2, 0.1, -0.3, { fmt: (v) => sig(10 ** v, 2) }] }, pre: [['빠르게 조이기', { k: 2, l: -1 }], ['천천히 조이기', { k: 2, l: 1 }], ['빠르게 풀기', { k: -2, l: -1 }]],
    init: () => ({ r: new RNG(floor(Math.random() * 1e6) + 1), F: new Float64Array(90), B: new Float64Array(90), n: 0, w: 0, e: 0, v: 0, x: 0.6, u: 0, tr: [] }), step(s, p, dt) { const K = 2 ** p.k, tau = 10 ** p.l, c = max(1, ceil(tau / (0.04 / max(1, K)))), m = max(6, floor(24000 / c)); const bin = (H, W) => { const i = floor((W + 4) * 7.5); if (i >= 0 && i < 90) H[i]++; }; for (let i = 0; i < m; i++) { const W = workRun(1, K, tau, s.r); s.n++; s.w += W; s.e += exp(-W); s.v += W < 0.5 * log(K) ? 1 : 0; bin(s.F, W); bin(s.B, -workRun(K, 1, tau, s.r)); } s.u += dt; const T = 2.6; if (s.u > T) { s.u = 0; s.x = s.r.n(); s.tr = []; } const f = clamp((s.u - 0.7) / 1.2, 0, 1), k = 1 + (K - 1) * f, h = (dt * (tau + 0.6)) / 1.2, q = exp(-k * h); s.x = s.x * q + sqrt((1 - q * q) / k) * s.r.n(); s.kn = k; },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.32, 0.68], 16) : g.cols(g.R, [0.34, 0.66], 28), K = 2 ** p.k, dF = 0.5 * log(K), k = s.kn || 1, V = g.view({ x: A.x, y: A.y + 20, w: A.w, h: A.h - 30 }, [-3.4, 3.4], [-0.6, 5], false); g.tx(k < 1.001 && K > 1 ? '실험 한 번: 준비' : '실험 한 번: 퍼텐셜의 세기를 바꾸는 중', A.x, A.y + 7, 'sub', 11.5); g.clip(A, () => { V.fn((x) => (x * x) / 2, 'sub', 1.4, [4, 4]); V.fn((x) => (k * x * x) / 2, 's1', 2.8); g.ci(V.X(s.x), V.Y((k * s.x * s.x) / 2) - 7, 7, 's2', 'stage', 2); });
      const N = s.n || 1, w = 1 / 7.5, top = max(...s.F, ...s.B) / N / w * 1.15 || 1, W0 = min(-1.5, dF - 2.5), W1 = max(4, dF + 4), U = g.plot(B, { x: [W0, W1], y: [0, top], xl: '한 일 W (k_BT 단위)', yl: '확률 밀도' }); const H = (L, c) => { L.forEach((v, i) => { const x = -4 + i * w; if (v && x > W0 && x < W1) g.re(U.X(x), U.Y(0), U.X(x + w) - U.X(x), U.Y(min(top, v / N / w)) - U.Y(0), c); }); }; U.cl(() => { H(s.F, 's1/50'); H(s.B, 's2/40'); }); U.vl(dF, 's3', 'ΔF', []); U.vl(s.w / N, 's1', '평균 일', [5, 4], false); g.leg([['앞으로 바꿀 때 W', 's1'], ['거꾸로 바꿀 때 −W', 's2']], U.b.x + U.b.w, U.b.y - 11, 'right');
    },
    read(s, p) { const N = s.n || 1, dF = 0.5 * log(2 ** p.k); return [['평균 일 ⟨W⟩', fx(s.w / N, 3) + ' k_BT'], ['−ln⟨e^{−W}⟩', fx(-log(s.e / N), 3) + ' k_BT'], ['자유 에너지 변화 ΔF(이론)', fx(dF, 3) + ' k_BT'], ['W < ΔF인 실험의 비율', fx((s.v / N) * 100, 1) + '%']]; } },
  q: [['한 번의 실험에서 한 일이 자유 에너지 변화보다 작게 나올 수 있는가?', '나올 수 있다. 분자 크기의 계에서는 열 요동이 도와주는 일이 자주 있다. 제2법칙 $\\langle W\\rangle\\ge\\Delta F$는 여러 번의 평균에 대한 말이다.'], ['매우 빠르게 바꾸면 평형에서 멀어진다. 그래도 지수 평균에서 얻은 값은 ΔF와 같은가?', '같다. 얼마나 빠르게 바꾸든 정확히 성립한다. 다만 빠를수록 드물게 나오는 작은 W가 평균을 좌우하므로 훨씬 많은 실험이 필요하다.']],
  x: R`## 직관
커다란 피스톤을 급히 누르면 언제나 필요한 것보다 많은 일을 한다. 그런데 분자 하나를 당길 때는 물 분자들이 우연히 밀어 주어 적은 일로 끝나는 경우가 있다. 이런 행운의 빈도가 제2법칙과 정확히 연결되어 있다.
## 상황
온도 $T$인 액체 속의 알갱이를 광학 집게가 세기 $k$로 붙잡는다. 세기를 $k_0$에서 $k_1$로 바꾸는 동안 한 일은
$$W=\int_0^\tau\frac{\partial U}{\partial k}\dot k\,dt=\int_0^\tau\tfrac12\dot k\,x(t)^2\,dt$$
이고, 두 평형 상태의 자유 에너지 차이는 $\Delta F=\tfrac12k_BT\ln(k_1/k_0)$이다.
## 자친스키 등식
$$\left\langle e^{-W/k_BT}\right\rangle=e^{-\Delta F/k_BT}$$
젠센 부등식 $\langle e^{-x}\rangle\ge e^{-\langle x\rangle}$을 쓰면 $\langle W\rangle\ge\Delta F$, 곧 제2법칙이 따라 나온다. 부등식이 등식의 결과가 된 셈이다.
## 크룩스의 정리
시간을 거꾸로 한 과정의 일 분포 $P_R$과 비교하면
$$\frac{P_F(W)}{P_R(-W)}=e^{(W-\Delta F)/k_BT}$$
이다. 두 분포가 만나는 곳이 정확히 $W=\Delta F$다. 양변에 $P_R(-W)e^{-W/k_BT}$를 곱하고 적분하면 자친스키 등식이 된다.
## 왜 성립하는가
미시적인 운동 방정식은 시간을 뒤집어도 성립한다. 어떤 경로와 그것을 거꾸로 돌린 경로의 확률의 비는 열원에 버린 열 $Q$로 정해진다.
$$\frac{P[\text{경로}]}{\tilde P[\text{역경로}]}=e^{Q/k_BT}$$
처음 상태의 평형 분포를 곱해 정리하면 크룩스의 정리가 된다.
## 쓰임새
RNA 고리를 광학 집게로 빠르게 폈다 접는 실험에서 접힘 자유 에너지를 구하는 데 쓰였다(2005년). 비평형 측정으로 평형의 값을 얻는 방법이다.`,
  lim: '관성을 무시할 수 있는 알갱이와 조화 퍼텐셜을 썼다. 등식 자체는 훨씬 일반적으로 성립하지만, 처음 상태가 평형이어야 한다. 바꾸는 폭이 크고 빠르면 지수 평균이 드문 사건에 지배되어, 유한한 횟수로 얻은 추정값은 한쪽으로 치우친다.', next: ['decoherence'],
  terms: [['자유 에너지', 'free energy', '온도가 일정할 때 계가 할 수 있는 최대의 일을 정하는 양.'], ['자친스키 등식', 'Jarzynski equality', '비평형 과정에서 한 일의 지수 평균이 자유 에너지 차이를 정확히 준다는 등식.'], ['크룩스의 정리', 'Crooks fluctuation theorem', '앞으로 가는 과정과 거꾸로 가는 과정의 일 분포를 잇는 정리.'], ['확률 열역학', 'stochastic thermodynamics', '요동하는 작은 계의 경로 하나하나에 열과 일을 정의하는 이론.']],
  how: '알갱이의 위치는 감쇠가 큰 랑주뱅 방정식의 정확한 확률 분포로 한 단계씩 옮긴다. 시간은 처음 퍼텐셜의 완화 시간, 에너지는 $k_BT$ 단위다. 막대그래프는 계속 쌓이며 매개변수를 바꾸면 다시 시작한다.' },

{ id: 'xy-model', t: 'XY 모형과 위상 상전이', en: 'XY model and BKT transition', lv: 4, ib: [],
  s: '평면에서 도는 화살표들의 격자에서 소용돌이와 반소용돌이가 짝지어 있다가 풀려나는 온도를 찾고, 뻣뻣함이 갑자기 사라지는지 측정한다.',
  sim: { ar: [1.36, 0.58], p: { T: ['온도 T/J', '', 0.1, 1.6, 0.02, 0.8], a: ['소용돌이 표시', true] }, pre: [['낮은 온도', { T: 0.4 }], ['전이 근처', { T: 0.9 }], ['높은 온도', { T: 1.3 }]], acts: { '무질서에서 식히기': (s) => { const t = s.X.T; s.X = new XY(64, t, floor(Math.random() * 1e6)); s.k = -600; }, '소용돌이 쌍 넣기': (s) => { const X = s.X, L = X.L; for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) { const a = atan2(j - 32, i - 20.5) - atan2(j - 32, i - 43.5); X.x[j * L + i] = cos(a); X.y[j * L + i] = sin(a); } s.k = 0; }, '기록 지우기': (s) => { s.M = {}; } },
    init: (p) => { const X = new XY(64, p.T, 3, true); for (let i = 0; i < 70; i++) { X.sweep(); X.over(); } return { X, M: {}, k: 0, H: [] }; }, on(s, p) { s.X.T = p.T; s.k = 0; }, step(s, p) { const X = s.X; X.sweep(); X.over(); const m = X.meas(); s.k++; s.E = m.E; if (s.k > 260) { const q = (s.M[p.T] ||= [0, 0, 0]); q[0] += m.c; q[1] += m.s; q[2]++; } if (s.k % 4 === 0 || !s.V) { s.V = X.vort(); s.H.push([s.t, s.V.length]); if (s.H.length > 260) s.H.shift(); } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.64, 0.36], 14) : g.cols(g.R, [0.5, 0.5], 28), S = min(A.w, A.h), r = { x: A.x + (A.w - S) / 2, y: A.y + (A.h - S) / 2, w: S, h: S }, X = s.X, L = X.L, V = (s.V ||= X.vort()), k = TH.dark ? [0.46, 0.4] : [0.66, 0.3]; g.field(X.x, L, L, r, { smooth: false, paint: (d) => { for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) { const a = atan2(X.y[j * L + i], X.x[j * L + i]), q = (j * L + i) * 4; d[q] = 255 * (k[0] + k[1] * cos(a)); d[q + 1] = 255 * (k[0] + k[1] * cos(a - TAU / 3)); d[q + 2] = 255 * (k[0] + k[1] * cos(a + TAU / 3)); d[q + 3] = 255; } } }); if (p.a) for (const [x, y, q] of V) { const Xp = r.x + ((x + 0.5) / L) * S, Yp = r.y + ((y + 0.5) / L) * S, z = max(3.4, S / 90); g.ci(Xp, Yp, z, q > 0 ? '#fff' : '#000', q > 0 ? '#000' : '#fff', 1.6); } g.re(r.x, r.y, r.w, r.h, null, 'line', 1);
      const [C, D] = g.nar ? g.cols(B, [1, 1], 14) : g.rows(B, [1, 1], 18), t1 = max(12, s.t), U = g.plot(C, { x: [t1 - 12, t1], y: [0, max(20, ...s.H.map((q) => q[1])) * 1.1], xl: '시간 (s)', yl: '소용돌이와 반소용돌이의 수' }); U.cv(s.H, 's2', 2); const W = g.plot(D, { x: [0, 1.6], y: [0, 1.05], xl: '온도 T/J', yl: '뻣뻣함 Υ/J' }); W.cv([[0, 0], [1.6, 3.2 / PI]], 'sub', 1.5, [5, 4]); W.vl(0.8929, 's8', 'T_{KT}', [3, 4]); W.fn((t) => 1 - t / 4, 'sub/60', 1.2, [2, 4], 0, 0.7); const Q = Object.entries(s.M).filter(([, m]) => m[2] > 80).map(([t, m]) => [+t, max(0, m[0] / m[2] - m[1] / m[2] / +t)]).sort((a, b) => a[0] - b[0]); if (Q.length > 1) W.cv(Q, 's1/60', 1.5); for (const q of Q) g.ci(W.X(q[0]), W.Y(q[1]), 4.2, 's1');
    },
    read(s, p) { const m = s.M[p.T], u = m && m[2] > 80 ? m[0] / m[2] - m[1] / m[2] / p.T : NaN; return [['소용돌이의 수', String(s.V ? s.V.length : 0)], ['칸마다의 에너지', fx(s.E ?? 0, 3) + ' J'], ['뻣뻣함 Υ(평균)', isFinite(u) ? fx(max(0, u), 2) + ' J' : '재는 중'], ['보편적인 뜀 2T/π', fx((2 * p.T) / PI, 2) + ' J']]; } },
  q: [['낮은 온도에서 소용돌이 하나만 있는 모습을 볼 수 있는가?', '거의 볼 수 없다. 소용돌이 하나의 에너지는 계의 크기의 로그에 비례해 커진다. 반대 방향의 짝과 함께 있으면 멀리서 서로 지워져 적은 에너지로 생길 수 있다.'], ['낮은 온도에서 화살표가 모두 한 방향으로 나란해지는가?', '무한히 큰 계에서는 그렇지 않다. 가까운 화살표끼리는 나란하지만 멀어질수록 천천히 어긋난다. 그래도 이 상태는 높은 온도의 무질서와 질적으로 다르며, 그 차이는 소용돌이가 묶여 있는지에 있다.']],
  x: R`## 직관
머리의 가마는 빗질로 없앨 수 없다. 옮기거나, 반대로 도는 가마와 만나게 해야 사라진다. 평면 화살표의 격자에도 이런 결함이 있고, 이들이 묶여 있는지 풀려 있는지가 물질의 상태를 나눈다.
## 모형
$$H=-J\sum_{\langle ij\rangle}\cos(\theta_i-\theta_j)$$
얇은 초유체와 초전도 막, 평면 자석이 이 모형으로 기술된다. $\theta$는 초유체에서 파동함수의 위상이다.
## 질서가 없는 질서
2차원에서는 머민–와그너 정리로 자발적인 자화가 없다. 느린 물결(스핀파)만 고려하면 상관 함수는 거듭제곱으로 줄어든다.
$$\langle\cos(\theta_0-\theta_r)\rangle\sim r^{-T/2\pi J}$$
높은 온도에서는 지수적으로 줄어든다. 두 모습 사이에 전이가 있어야 한다.
## 소용돌이의 자유 에너지
소용돌이 하나의 에너지는 $E=\pi J\ln(L/a)$, 놓일 수 있는 자리의 수는 $(L/a)^2$이므로 엔트로피는 $2\ln(L/a)$이다.
$$F=E-TS=(\pi J-2T)\ln\frac La$$
$T<\pi J/2$에서는 혼자 있는 소용돌이가 생기지 않고, 그 위에서는 저절로 늘어난다. 짝지은 소용돌이가 $J$를 약하게 하는 효과까지 넣으면 실제 전이 온도는 $T_{KT}\approx0.893J$로 낮아진다.
## 보편적인 뜀
뻣뻣함 $\Upsilon$은 전체를 조금 비틀 때 드는 에너지다. 전이 온도에서
$$\Upsilon(T_{KT})=\frac2\pi T_{KT}$$
의 값에서 0으로 갑자기 떨어진다. 이 비는 물질과 관계없이 같으며, 헬륨 막 실험에서 확인되었다.
## 의미
국소적인 질서 변수가 아니라 위상적인 결함의 결합으로 상을 구별한 첫 사례다. 코스털리츠와 사울리스는 이 연구로 2016년 노벨 물리학상을 받았다. 비열에는 뾰족한 봉우리가 없고 전이는 무한차로 분류된다.`,
  lim: '격자가 64×64로 작아 뻣뻣함의 뜀이 완만하게 보이고, 교차하는 온도가 0.893보다 조금 높게 나온다. 몬테카를로 방법은 평형의 통계만 옳게 주며, 화면의 움직임은 실제 시간에 따른 운동이 아니다.', next: ['ginzburg-landau', 'josephson'],
  terms: [['위상 결함', 'topological defect', '연속적으로 변형해 없앨 수 없는 배열. 소용돌이는 한 바퀴 돌 때 각이 2π만큼 변한다.'], ['BKT 전이', 'Berezinskii–Kosterlitz–Thouless transition', '묶여 있던 소용돌이 쌍이 풀리며 일어나는 2차원의 상전이.'], ['준장거리 질서', 'quasi-long-range order', '상관이 거듭제곱으로 천천히 줄어드는 상태.'], ['뻣뻣함', 'helicity modulus', '배열을 비트는 데 저항하는 정도. 초유체에서는 초유체 밀도에 해당한다.']],
  how: '색은 화살표의 방향이다. 흰 점은 소용돌이, 검은 점은 반소용돌이다. 메트로폴리스 방법과 에너지를 바꾸지 않는 뒤집기를 함께 쓴다. 온도를 바꾼 뒤 4초쯤 지나면 뻣뻣함을 재어 점으로 남긴다. 기울기 2/π인 점선과 만나는 곳이 전이 온도의 추정값이다.' },
];

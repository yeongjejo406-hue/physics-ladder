import { PI, TAU, DEG, sin, cos, sqrt, abs, hypot, min, max, clamp, range, lin, fx, sig, mod, exp, floor, round, log, log10, RNG, eigTri, tanh } from '../core/util.js';
const R = String.raw;
export class LJ { constructor(n, L, T) { const g = new RNG(8), a = 1.12, w = 10; this.n = n; this.L = L; this.x = new Float64Array(n); this.y = new Float64Array(n); this.u = new Float64Array(n); this.v = new Float64Array(n); this.fx = new Float64Array(n); this.fy = new Float64Array(n); this.nb = new Int16Array(n); for (let i = 0; i < n; i++) { const r = floor(i / w); this.x[i] = L / 2 + ((i % w) - (w - 1) / 2 + (r % 2 ? 0.25 : -0.25)) * a; this.y[i] = 0.62 + r * a * 0.866; this.u[i] = g.n() * sqrt(T); this.v[i] = g.n() * sqrt(T); } this.g = g; this.force(); } force() { const { n, x, y, fx: X, fy: Y, nb, L } = this; X.fill(0); Y.fill(-0.045); nb.fill(0); let U = 0; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) { const dx = x[i] - x[j]; if (dx > 2.5 || dx < -2.5) continue; const dy = y[i] - y[j], q = dx * dx + dy * dy; if (q > 6.25) continue; const s = 1 / max(q, 0.6), s3 = s * s * s, f = 24 * s * s3 * (2 * s3 - 1); X[i] += f * dx; Y[i] += f * dy; X[j] -= f * dx; Y[j] -= f * dy; U += 4 * s3 * (s3 - 1); if (q < 2.1) { nb[i]++; nb[j]++; } } for (let i = 0; i < n; i++) { const w = (d) => { if (d > 1.1) return 0; const s = 1 / max(d, 0.5), z = s ** 6; return 24 * s * z * (2 * z - 1) * (d < 1.1225 ? 1 : 0); }; X[i] += w(x[i] + 0.4) - w(L - x[i] + 0.4); Y[i] += w(y[i] + 0.4) - w(L - y[i] + 0.4); } this.U = U; } step(h, T) { const { n, x, y, u, v, fx: X, fy: Y } = this; for (let i = 0; i < n; i++) { u[i] += (h / 2) * X[i]; v[i] += (h / 2) * Y[i]; x[i] += h * u[i]; y[i] += h * v[i]; } this.force(); let K = 0; for (let i = 0; i < n; i++) { u[i] += (h / 2) * X[i]; v[i] += (h / 2) * Y[i]; K += u[i] * u[i] + v[i] * v[i]; } this.T = K / 2 / n; const c = sqrt(1 + (h / 0.35) * (T / max(this.T, 1e-3) - 1)); const k = clamp(c, 0.96, 1.04); for (let i = 0; i < n; i++) { u[i] *= k; v[i] *= k; } } }
const kT = 0.025852, NI = 1.0e10;
export const pn = (na, nd, V) => { const Vb = kT * log((10 ** na * 10 ** nd) / NI ** 2), e = 11.7 * 8.8541878e-14, q = 1.602177e-19, Na = 10 ** na, Nd = 10 ** nd, W = sqrt(((2 * e * max(Vb - V, 0.02)) / q) * (1 / Na + 1 / Nd)), xp = (W * Nd) / (Na + Nd), xn = (W * Na) / (Na + Nd); return { Vb, W: W * 1e4, xp: xp * 1e4, xn: xn * 1e4, Em: (q * Na * xp) / e }; };
export const sshE = (n, v, w, d, on, seed) => { const g = new RNG(seed), N = 2 * n, dg = new Float64Array(N), e = new Float64Array(N - 1); for (let i = 0; i < N - 1; i++) e[i] = (i % 2 ? w : v) + d * (g.u() * 2 - 1); for (let i = 0; i < N; i++) { const r = g.u() * 2 - 1; dg[i] = on ? d * r : 0; } return [dg, e]; };
export default [
{ id: 'md-states', t: '물질의 세 상태', en: 'states of matter', lv: 1, ib: ['B.1'],
  s: '서로 끌어당기는 입자 100개를 데우고 식히며, 고체·액체·기체의 차이가 배열과 움직임의 차이임을 확인한다.',
  sim: { ar: [0.96, 0.58], p: { T: ['온도(환산 단위)', '', 0.05, 1.6, 0.01, 0.2, { d: 2 }], c: ['색으로 표시', { n: '이웃한 입자의 수', v: '빠르기' }, 'n'] }, pre: [['고체', { T: 0.15 }], ['액체', { T: 0.42 }], ['기체', { T: 1.4 }]],
    init: (p) => ({ m: new LJ(100, 22, p.T), av: 5 }), step(s, p, dt) { for (let i = 0; i < 9; i++) s.m.step(0.0045, p.T); const a = Array.from(s.m.nb).reduce((x, y) => x + y, 0) / 100; s.av += (a - s.av) * 0.03; },
    draw(g, s, p) { const m = s.m, S = min(g.R.w, g.R.h), x0 = g.R.x + (g.R.w - S) / 2, y0 = g.R.y + (g.R.h - S) / 2, k = S / m.L; g.re(x0, y0, S, S, null, 'ink', 2.5, 4); for (let i = 0; i < m.n; i++) { const n = m.nb[i], v = hypot(m.u[i], m.v[i]), c = p.c === 'n' ? (n >= 5 ? 's1' : n >= 2 ? 's3' : 's2') : v < 0.45 ? 's1' : v < 1 ? 's3' : 's2'; g.ci(x0 + m.x[i] * k, y0 + S - m.y[i] * k, 0.5 * k, c, 'stage', 1); } g.leg(p.c === 'n' ? [['이웃 5개 이상', 's1'], ['2~4개', 's3'], ['0~1개', 's2']] : [['느림', 's1'], ['중간', 's3'], ['빠름', 's2']], x0 + 8, y0 + 13); },
    read(s, p) { const a = s.av; return [['현재 온도', fx(s.m.T, 2)], ['평균 이웃 수', fx(a, 1) + '개'], ['상태(어림)', a > 4.6 && p.T < 0.4 ? '고체에 가까움' : a > 3.6 ? '액체에 가까움' : a > 1.8 ? '액체와 기체가 섞임' : '기체에 가까움'], ['상호 작용 에너지', fx(s.m.U / 100, 2)]]; } },
  q: [['고체의 입자는 멈춰 있는가?', '멈춰 있지 않다. 제자리에서 진동한다. 온도를 낮출수록 진동이 작아진다.'], ['액체에서 기체로 바뀔 때 입자의 크기나 개수가 변하는가?', '변하지 않는다. 입자 사이의 거리와 움직임만 달라진다. 그래서 상태가 변해도 질량은 그대로이고 부피만 달라진다.']],
  x: R`## 직관
입자들은 서로 끌어당기면서 동시에 쉬지 않고 움직인다. 온도가 낮으면 끌어당기는 힘이 이겨 규칙적으로 모이고, 온도가 높으면 움직임이 이겨 흩어진다.
## 세 상태의 비교
- 고체: 규칙적으로 배열되어 제자리에서 진동한다. 모양과 부피가 일정하다.
- 액체: 가까이 붙어 있지만 자리를 바꾼다. 부피는 일정하고 모양은 그릇을 따른다.
- 기체: 멀리 떨어져 자유롭게 움직인다. 모양도 부피도 일정하지 않다.
## 상태 변화
열을 주면 융해, 기화, 승화(고체→기체)가 일어나고, 열을 빼면 응고, 액화가 일어난다. 상태가 변하는 동안 공급한 열은 입자 사이를 떼어 놓는 데 쓰여 온도가 변하지 않는다.
## 입자 사이의 힘
너무 가까우면 밀어내고 조금 멀면 끌어당긴다. 가장 편안한 거리가 있어 고체에서는 그 거리를 유지하며 육각형으로 쌓인다.`,
  lim: '평면 위에 있는 둥근 입자 100개의 모형이다. 실제 물질은 3차원이고, 물처럼 분자에 방향성이 있으면 얼 때 부피가 늘기도 한다. 고체가 전기를 통하는지 여부는 입자의 배열만으로 설명되지 않고 전자의 상태를 알아야 한다.', next: ['pn-junction', 'gas-law'],
  terms: [['융해', 'melting', '고체가 액체로 변하는 현상.'], ['기화', 'vaporization', '액체가 기체로 변하는 현상. 표면에서 일어나는 증발과 내부에서도 일어나는 끓음이 있다.'], ['입자 모형', 'particle model', '물질의 성질을 작은 입자의 배열과 운동으로 설명하는 모형.']],
  how: '레너드–존스 퍼텐셜로 상호 작용하는 입자의 운동을 속도 베를레 방법으로 적분하고 온도를 조절한다. 약한 중력을 넣어 고체와 액체가 바닥에 모이게 했다. 상태 판정은 이웃 수를 기준으로 한 어림이다.' },

{ id: 'pn-junction', t: '반도체와 p–n 접합', en: 'p–n junction', lv: 2, ib: [],
  s: '두 종류의 반도체를 붙였을 때 생기는 전위 장벽을 보고, 전압의 방향에 따라 전류가 흐르거나 막히는 이유를 확인한다.',
  sim: { ar: [1.14, 0.58], p: { V: ['걸어 준 전압', 'V', -3, 0.75, 0.05, 0], a: ['p형 불순물 농도', 'cm^{−3}', 15, 18, 0.1, 16.5, { fmt: (v) => sig(10 ** v, 2) }], d: ['n형 불순물 농도', 'cm^{−3}', 15, 18, 0.1, 16.5, { fmt: (v) => sig(10 ** v, 2) }] }, pre: [['평형', { V: 0 }], ['순방향', { V: 0.65 }], ['역방향', { V: -2 }]],
    init: () => { const g = new RNG(6); return { g, E: range(30, () => ({ x: g.u() * 0.9 + 0.55, h: g.u(), v: 0 })), H: range(30, () => ({ x: -g.u() * 0.9 - 0.55, h: g.u(), v: 0 })), fl: [] }; }, step(s, p, dt) { const q = pn(p.a, p.d, p.V), g = s.g, sc = 0.75, xn = min(0.95, q.xn * sc), xp = min(0.95, q.xp * sc), on = clamp((p.V - 0.35) / 0.35, 0, 1); const go = (L, sg, e1, e2) => { for (const c of L) { c.v += (g.n() * 2.4 - c.v * 3) * dt; const wall = sg * c.x < e1; c.x += (c.v - (on > 0 ? sg * 0.75 * on : 0)) * dt; if (!wall && sg * c.x < e1 && g.u() > on) { c.x = sg * (e1 + 0.01); c.v = abs(c.v) * sg; } if (sg * c.x > 1.6) { c.x = sg * 1.6; c.v = -abs(c.v) * sg; } if (sg * c.x < -(e2 + 0.35)) { s.fl.push([c.x, s.t]); c.x = sg * (1.4 + 0.2 * g.u()); c.v = 0; } } }; go(s.E, 1, xn, xp); go(s.H, -1, xp, xn); s.fl = s.fl.filter((f) => s.t - f[1] < 0.3); s.xn = xn; s.xp = xp; },
    draw(g, s, p) {
      const q = pn(p.a, p.d, p.V), [A, B] = g.split(0.6), V = g.view(A, [-1.65, 1.65], [-2.1, 2.05], false), sc = 0.75, xn = min(0.95, q.xn * sc), xp = min(0.95, q.xp * sc), H = q.Vb - p.V, k = 0.62, top = (x) => (x < -xp ? H : x > xn ? 0 : x < 0 ? H - ((H * xp) / (xn + xp)) * ((x + xp) / xp) ** 2 : ((H * xn) / (xn + xp)) * ((xn - x) / xn) ** 2), Ec = (x) => (top(x) - H / 2) * k + 0.62, Ev = (x) => Ec(x) - 1.12 * k * 1.05; g.re(V.X(-1.65), V.b.y, V.X(0) - V.X(-1.65), V.b.h, 's8/8'); g.re(V.X(0), V.b.y, V.X(1.65) - V.X(0), V.b.h, 's1/8'); g.re(V.X(-xp), V.b.y, V.X(xn) - V.X(-xp), V.b.h, 'sub/16'); const xs = lin(-1.65, 1.65, 140); V.cl(() => { g.pl([...xs.map((x) => [V.X(x), V.Y(Ev(x))]), [V.X(1.65), V.Y(-4)], [V.X(-1.65), V.Y(-4)]], null, 0, { fill: 's3/14', close: true }); }); V.cv(xs.map((x) => [x, Ec(x)]), 'ink', 2.4); V.cv(xs.map((x) => [x, Ev(x)]), 'ink', 2.4); g.tx('p형', V.X(-1.6), V.b.y + 11, 'ink', 14, 'left', 'middle', 700); g.tx('n형', V.X(1.6), V.b.y + 11, 'ink', 14, 'right', 'middle', 700); g.tx('공핍층', V.X((xn - xp) / 2), V.b.y + V.b.h - 9, 'ink', 12, 'center', 'middle', 600, true); g.tx('전도띠', V.X(1.6), V.Y(Ec(1.6)) + 13, 'sub', 11.5, 'right'); g.tx('원자가띠', V.X(-1.6), V.Y(Ev(-1.6)) - 13, 'sub', 11.5, 'left'); for (const c of s.E) g.ci(V.X(c.x), V.Y(Ec(c.x) + 0.1 + 0.42 * c.h), 4.2, 's1', 'stage', 1); for (const c of s.H) g.ci(V.X(c.x), V.Y(Ev(c.x) - 0.1 - 0.42 * c.h), 4.2, 'stage', 's8', 2); if (H > 0.04) { const x = V.X(-xp) - 14; g.ar(x, V.Y(Ec(1.6)), x, V.Y(Ec(-1.6)), 's4', 2.2); g.ar(x, V.Y(Ec(-1.6)), x, V.Y(Ec(1.6)), 's4', 2.2); g.tx(`${fx(H, 2)} eV`, x - 6, V.Y((Ec(1.6) + Ec(-1.6)) / 2), 'ink', 12, 'right', 'middle', 600, true); }
      const I = (v) => (exp(v / kT) - 1) / exp(0.68 / kT), W = g.plot(B, { x: [-3, 0.8], y: [-0.25, 3], xl: '전압 (V)', yl: '전류(0.68 V에서 1)' }); W.fn((v) => min(9, I(v)), 's2', 2.6); W.dot(p.V, min(I(p.V), 3), 's2', 6);
    },
    read(s, p) { const q = pn(p.a, p.d, p.V); return [['내부 전위 V_{bi}', fx(q.Vb, 2) + ' V'], ['공핍층의 폭', fx(q.W, 3) + ' μm'], ['남은 장벽', fx(max(0, q.Vb - p.V), 2) + ' eV'], ['상태', p.V > 0.02 ? '순방향' : p.V < -0.02 ? '역방향' : '평형']]; } },
  q: [['역방향 전압을 키우면 공핍층의 폭과 장벽은 어떻게 되는가?', '둘 다 커진다. 다수 운반자가 접합면에서 멀어져 전류가 거의 흐르지 않는다.'], ['한쪽의 불순물 농도만 높이면 공핍층은 어느 쪽으로 넓어지는가?', '농도가 낮은 쪽이다. 양쪽에서 드러난 전하의 양이 같아야 하므로 $N_Ax_p=N_Dx_n$이다.']],
  x: R`## 직관
n형에는 움직이는 전자가, p형에는 양공이 많다. 붙이면 경계에서 전자와 양공이 만나 사라지고, 움직일 수 없는 이온만 남아 전기장이 생긴다. 이 전기장이 더 이상의 확산을 막는 언덕이 된다.
## 에너지띠
고체 속 전자가 가질 수 있는 에너지는 띠를 이룬다. 꽉 찬 원자가띠와 빈 전도띠 사이의 틈이 크면 절연체, 작으면(규소 1.12 eV) 반도체다. 불순물을 조금 넣으면 전자(n형)나 양공(p형)이 크게 늘어난다.
## 장벽의 높이
평형에서 두 쪽의 페르미 준위가 같아지려면 띠가
$$V_{bi}=\frac{k_BT}{e}\ln\frac{N_AN_D}{n_i^2}$$
만큼 휘어야 한다. 공핍층의 폭은 푸아송 방정식을 두 번 적분해
$$W=\sqrt{\frac{2\varepsilon(V_{bi}-V)}{e}\left(\frac{1}{N_A}+\frac{1}{N_D}\right)}$$
이다.
## 정류 작용
장벽을 넘을 수 있는 전자의 비율은 볼츠만 인자에 비례한다. 순방향 전압 $V$가 장벽을 낮추면
$$I=I_0\left(e^{eV/k_BT}-1\right)$$
로 지수적으로 커지고, 역방향에서는 $-I_0$에서 멈춘다. 전자와 양공이 만나 빛을 내면 발광 다이오드, 빛이 전자–양공 쌍을 만들면 태양 전지다.`,
  lim: '공핍층에 움직이는 전하가 전혀 없다고 보고, 저항과 고전압에서의 항복을 무시했다. 순방향 전압이 $V_{bi}$에 가까우면 이 근사가 깨진다. 띠가 왜 생기는지는 많은 원자의 파동함수가 겹치는 효과로 설명해야 한다.', next: ['band-formation'],
  terms: [['에너지띠', 'energy band', '고체에서 전자가 가질 수 있는, 거의 연속적인 에너지 범위.'], ['양공', 'hole', '원자가띠의 빈자리. 양전하처럼 움직인다.'], ['공핍층', 'depletion layer', '접합면 근처에 운반자가 거의 없는 영역.'], ['다이오드', 'diode', '한쪽 방향으로만 전류를 잘 흘리는 소자.']],
  how: '300 K 규소의 공핍 근사 식을 쓴다($n_i=10^{10}$ cm⁻³). 입자의 움직임은 순방향과 역방향의 차이를 보이기 위한 개략도이며, 공핍층이 매우 넓으면 화면 안에 맞추어 자른다.' },

{ id: 'band-formation', t: '에너지띠의 형성', en: 'formation of energy bands', lv: 3, ib: [],
  s: '원자를 하나씩 늘어놓고 간격을 좁히며, 준위가 갈라져 띠가 되고 전자가 채워지는 방식이 금속과 절연체를 나누는 것을 본다.',
  sim: { still: true, ar: [1.12, 0.54], p: { N: ['원자의 수', '', 1, 40, 1, 12], a: ['원자 간격', 'nm', 0.2, 0.8, 0.005, 0.36, { d: 3 }], z: ['원자당 전자 수', '개', 1, 3, 1, 2] }, pre: [['원자 하나', { N: 1 }], ['원자 둘', { N: 2, a: 0.32 }], ['절연체', { N: 40, a: 0.45, z: 2 }], ['금속', { N: 40, a: 0.36, z: 1 }], ['띠가 겹친 금속', { N: 40, a: 0.23, z: 2 }]],
    ts: (a) => 1.25 * exp(-(a - 0.3) / 0.1), tp: (a) => 1.7 * exp(-(a - 0.3) / 0.12), lev(N, a) { const L = []; for (let k = 1; k <= N; k++) { const c = cos((PI * k) / (N + 1)); L.push([-3 - 2 * this.ts(a) * c, 0]); L.push([3 + 2 * this.tp(a) * c, 1]); } return L.sort((x, y) => x[0] - y[0]); }, init: () => ({}),
    draw(g, s, p) { const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4]) : g.cols(g.R, [0.58, 0.42]), y = [-9.5, 11], V = g.plot(A, { x: [0.2, 0.8], y, xl: '원자 간격 (nm)', yl: '에너지 (eV)' }); for (let k = 1; k <= p.N; k++) { const c = cos((PI * k) / (p.N + 1)); V.fn((a) => -3 - 2 * this.ts(a) * c, p.N > 20 ? 's1/50' : 's1', 1.2); V.fn((a) => 3 + 2 * this.tp(a) * c, p.N > 20 ? 's2/50' : 's2', 1.2); } V.vl(p.a, 'ink'); const L = this.lev(p.N, p.a), ne = min(p.z * p.N, 4 * p.N); L.forEach(([e], i) => { const f = ne - 2 * i; if (f > 0) g.ci(V.X(p.a) - (f > 1 ? 4 : 0), V.Y(e), 3.4, 's3', 'stage', 0.8); if (f > 1) g.ci(V.X(p.a) + 4, V.Y(e), 3.4, 's3', 'stage', 0.8); }); const W = g.plot(B, { x: [-1, 1], y, xt: [[-1, '−π/a'], [0, '0'], [1, 'π/a']], xl: '파수 k', yl: '분산 관계 E(k)' }); const Es = (q) => -3 - 2 * this.ts(p.a) * cos(PI * q), Ep = (q) => 3 + 2 * this.tp(p.a) * cos(PI * q); W.fn(Es, 's1', 2.2); W.fn(Ep, 's2', 2.2); const F = this.fermi(p); W.cl(() => { for (const [f, c] of [[Es], [Ep]]) for (let i = 0; i <= 60; i++) { const q = -1 + i / 30; if (f(q) <= F + 1e-6) g.ci(W.X(q), W.Y(f(q)), 2.7, 's3'); } }); W.hl(F, 's8', '채워진 곳까지', null, 'left'); },
    fermi(p) { const L = this.lev(200, p.a); return L[clamp(round(p.z * 100) - 1, 0, L.length - 1)][0]; },
    read(s, p) { const t = this.ts(p.a), u = this.tp(p.a), gap = 6 - 2 * t - 2 * u; const k = p.z % 2 === 1 ? '금속(띠가 일부만 참)' : gap <= 0 ? '금속(띠가 겹침)' : gap < 3 ? '반도체' : '절연체'; return [['아래 띠의 폭', fx(4 * t, 2) + ' eV'], ['위 띠의 폭', fx(4 * u, 2) + ' eV'], ['띠틈', gap > 0 ? fx(gap, 2) + ' eV' : '없음(겹침)'], ['많은 원자일 때', k]]; } },
  q: [['원자당 전자가 2개인데도 금속이 될 수 있는가?', '될 수 있다. 간격이 좁아 두 띠가 겹치면 위 띠의 아래쪽이 아래 띠의 위쪽보다 낮아 두 띠가 모두 일부만 찬다. 마그네슘 같은 2족 금속이 그 예다.'], ['원자 수를 2배로 늘리면 띠의 폭도 2배가 되는가?', '되지 않는다. 폭은 이웃 원자 사이의 겹침이 정하고 $4t$로 수렴한다. 원자가 많아지면 같은 폭 안에 준위가 더 촘촘해질 뿐이다.']],
  x: R`## 직관
같은 진자 둘을 용수철로 이으면 진동수가 둘로 갈라지고, 백 개를 이으면 백 개로 갈라진다. 같은 원자 $N$개를 가까이 놓으면 한 준위가 $N$개로 갈라져 띠가 된다.
## 강결합 모형
원자 $n$에 있는 상태를 $|n\rangle$, 이웃으로 옮겨 갈 진폭을 $-t$라 하면
$$\begin{aligned}\hat H=&\sum_n\varepsilon_0|n\rangle\langle n|\\&-t\sum_n\left(|n\rangle\langle n+1|+|n+1\rangle\langle n|\right)\end{aligned}$$
이다. $\psi_n=e^{ikna}$를 넣으면
$$E(k)=\varepsilon_0-2t\cos ka$$
를 얻는다. 띠의 폭은 $4t$이고, $t$는 파동함수의 겹침이라 간격에 따라 지수적으로 줄어든다.
## 블로흐 정리
주기 퍼텐셜에서 정상 상태는 $\psi_k(x)=e^{ikx}u_k(x)$, $u_k(x+a)=u_k(x)$로 쓸 수 있다. 결정이 완벽하면 전자는 원자에 부딪혀 멈추지 않고 파동으로 퍼진다. 저항은 불순물과 격자 진동처럼 주기성을 깨는 것에서 생긴다.
## 채우기
띠 하나에는 스핀을 포함해 $2N$개의 전자가 들어간다. 일부만 찬 띠에서는 작은 전기장으로도 전자가 옆 상태로 옮겨 가 전류가 흐른다. 꽉 찬 띠에서는 옮겨 갈 자리가 없다.
띠의 바닥 근처에서 $E\approx E_0+\dfrac{\hbar^2k^2}{2m^*}$이고, 유효 질량 $m^*=\hbar^2/(d^2E/dk^2)$이 격자의 효과를 대신한다.`,
  lim: '1차원 사슬이고 전자끼리의 반발을 무시했다. 반발이 크면 띠 이론으로는 금속이어야 할 물질이 절연체가 된다(모트 절연체). 준위와 옮겨 갈 진폭의 값은 개념을 보이기 위해 정한 것이다.', next: ['ssh', 'quantum-hall'],
  terms: [['강결합 모형', 'tight-binding model', '원자에 묶인 상태와 이웃으로의 이동만으로 띠를 기술하는 모형.'], ['블로흐 정리', 'Bloch’s theorem', '주기 퍼텐셜의 상태가 평면파와 주기 함수의 곱이라는 정리.'], ['유효 질량', 'effective mass', '격자 속 전자가 외부 힘에 반응하는 질량. 띠의 곡률로 정해진다.'], ['띠틈', 'band gap', '허용된 띠 사이의 금지된 에너지 구간.'], ['브릴루앙 영역', 'Brillouin zone', '서로 다른 결정 운동량을 한 번씩 포함하는 파수의 범위.']],
  how: '유한 사슬의 준위는 $E_j=\\varepsilon_0\\mp2t\\cos\\frac{j\\pi}{N+1}$의 정확한 해다. 두 오비탈의 혼성은 넣지 않았다. 오른쪽 그래프는 원자가 매우 많을 때의 결과다.' },

{ id: 'ssh', t: '위상 절연체와 가장자리 상태', en: 'topological insulator: SSH model', lv: 4, ib: [],
  s: '두 가지 결합이 번갈아 놓인 사슬에서, 겉보기에 같은 두 절연체가 정수로 구별되고 그 정수가 끝에 갇힌 상태의 유무를 정하는 것을 확인한다.',
  sim: { still: true, ar: [1.22, 0.58], p: { v: ['칸 안의 결합 v', '', 0, 2, 0.01, 0.5, { d: 2 }], d: ['무질서의 세기', '', 0, 0.6, 0.02, 0, { d: 2 }], o: ['무질서의 종류', { b: '결합(카이랄 대칭 유지)', s: '자리 에너지(대칭 깨짐)' }, 'b'] }, pre: [['위상 절연체', { v: 0.5, d: 0 }], ['전이점', { v: 1, d: 0 }], ['보통 절연체', { v: 1.5, d: 0 }], ['무질서에 버팀', { v: 0.5, d: 0.4, o: 'b' }]], n: 20,
    init: () => ({}), calc(s, p) { const k = [p.v, p.d, p.o].join(); if (s.k === k) return; s.k = k; const n = this.n, [dg, e] = sshE(n, p.v, 1, p.d, p.o === 's', 5), q = eigTri(dg, e); s.E = q.val; let m = n - 1; s.P = q.vec[m].map((x, i) => x * x / 2 + q.vec[m + 1][i] ** 2 / 2); s.amp = q.vec[m]; const kk = [p.d, p.o].join(); if (s.kk !== kk) { s.kk = kk; s.S = range(61, (i) => { const v = i / 30, [a, b] = sshE(n, v, 1, p.d, p.o === 's', 5); return [v, eigTri(a, b, false).val]; }); } },
    draw(g, s, p) {
      this.calc(s, p); const n = this.n, [A, B] = g.rows(g.R, [0.3, 0.7]), [C, D] = g.nar ? g.cols(B, [0.62, 0.38], 8) : g.cols(B, [0.62, 0.38]), x = (i) => A.x + 10 + ((A.w - 20) * (floor(i / 2) + (i % 2 ? 0.62 : 0.2))) / n, y = A.y + A.h * 0.78; g.tx('가운데 두 상태의 확률 분포', A.x, A.y + 5, 'sub', 11.5); for (let i = 0; i < 2 * n - 1; i++) g.ln(x(i), y, x(i + 1), y, i % 2 ? 's7' : 's4', i % 2 ? 3 : max(0.6, 3 * p.v)); const M = max(...s.P, 0.05); for (let i = 0; i < 2 * n; i++) { const h = (s.P[i] / M) * A.h * 0.5; if (h > 0.6) g.re(x(i) - 3, y - 6 - h, 6, h, i % 2 ? 's2' : 's1'); g.ci(x(i), y, 3.6, i % 2 ? 's2' : 's1'); }
      const V = g.plot(C, { x: [0, 2], y: [-3.1, 3.1], xl: '칸 안의 결합 v (칸 사이 결합 w = 1)', yl: `길이 ${n}칸 사슬의 에너지` }); for (let j = 0; j < 2 * n; j++) V.cv(s.S.map((q) => [q[0], q[1][j]]), j === n - 1 || j === n ? 's2' : 's1/55', j === n - 1 || j === n ? 2.4 : 1); V.vl(p.v, 'ink'); V.vl(1, 's4', '', [2, 4]);
      const U = g.view({ x: D.x, y: D.y + 18, w: D.w, h: D.h - 40 }, [-1.3, 3.2], [-2, 2]); g.tx('벡터 d(k)의 경로', D.x, D.y + 6, 'sub', 11.5); g.ln(U.X(-1.3), U.Y(0), U.X(3.2), U.Y(0), 'line', 1.2); g.ln(U.X(0), U.Y(-1.8), U.X(0), U.Y(1.8), 'line', 1.2); const wd = p.v < 1; U.cl(() => g.ci(U.X(p.v), U.Y(0), U.sx, wd ? 's3/18' : null, 's3', 2.6)); g.ci(U.X(0), U.Y(0), 5, 's8'); g.ci(U.X(p.v), U.Y(0), 2.5, 's3'); g.tx(wd ? '원점을 감음' : abs(p.v - 1) < 0.005 ? '원점을 지남' : '감지 않음', D.x + D.w / 2, D.y + D.h - 10, 'ink', 12.5, 'center', 'middle', 700);
    },
    read(s, p) { this.calc(s, p); const n = this.n; return [['감김 수(무질서 없음)', p.v < 0.995 ? '1' : p.v > 1.005 ? '0' : '정의되지 않음'], ['벌크 띠틈 2|v − w|', fx(2 * abs(p.v - 1), 2)], ['가장자리 준위의 에너지', p.v < 0.95 ? sig(s.E[n], 2) : '–'], ['가장자리 상태의 침투 깊이', p.v < 0.995 && p.v > 0 ? fx(-1 / log(p.v), 2) + ' 칸' : p.v === 0 ? '0 칸' : '–']]; } },
  q: [['결합의 무질서를 크게 해도 가운데 준위가 0에 남아 있는가? 자리 에너지의 무질서는 어떠한가?', '결합의 무질서에서는 띠틈이 닫히지 않는 한 0에 남는다. 카이랄 대칭이 에너지를 $\\pm E$ 쌍으로 묶기 때문이다. 자리 에너지의 무질서는 이 대칭을 깨므로 준위가 0에서 벗어난다.'], ['v = 0.5와 v = 1.5의 사슬은 띠틈의 크기가 같다. 띠 구조만 보고 두 상태를 구별할 수 있는가?', '에너지만으로는 구별할 수 없다. 벡터 $\\vec d(k)$가 원점을 감는 횟수, 곧 파동함수의 위상 구조가 다르다.']],
  x: R`## 직관
도넛과 공은 찢거나 붙이지 않고는 서로 바꿀 수 없고, 구멍의 수라는 정수로 구별된다. 절연체의 파동함수도 띠틈을 닫지 않고는 바뀌지 않는 정수를 가질 수 있다. 정수가 다른 두 물질이 맞닿으면 경계에서 띠틈이 닫혀야 하므로 그곳에 상태가 생긴다.
## 수–슈리퍼–히거 모형
칸마다 자리 A, B가 있고 결합이 $v,w$로 번갈아 놓인다.
$$H(k)=\vec d(k)\cdot\vec\sigma,\qquad d_x=v+w\cos k,\quad d_y=w\sin k,\quad d_z=0$$
$$E_\pm(k)=\pm\sqrt{v^2+w^2+2vw\cos k}$$
$v=w$에서만 띠틈이 닫힌다.
## 감김 수
카이랄 대칭 $\sigma_zH\sigma_z=-H$가 $d_z=0$을 강제해 $\vec d(k)$가 평면에 놓인다. $k$가 브릴루앙 영역을 한 바퀴 돌 때 원점을 감는 횟수는
$$\begin{aligned}\nu&=\frac{1}{2\pi}\int_{-\pi}^{\pi}dk\,\frac{d}{dk}\arg(d_x+id_y)\\&=\begin{cases}1&(w>v)\\0&(w<v)\end{cases}\end{aligned}$$
이다. 이 값에 $\pi$를 곱한 것이 띠의 베리 위상(자크 위상)이다.
## 가장자리 상태의 유도
$E=0$인 상태를 A 자리에만 두면 $v\psi_{A,n}+w\psi_{A,n+1}=0$이므로
$$\psi_{A,n}=\left(-\frac vw\right)^{n}\psi_{A,0}$$
이다. $v<w$일 때만 안쪽으로 줄어들어 규격화할 수 있다. 벌크의 정수가 가장자리 상태의 존재를 정하는 벌크–가장자리 대응의 가장 단순한 예다.
## 의의
같은 생각을 2차원으로 넓히면 양자 홀 효과의 천 수와 위상 절연체가 된다. 폴리아세틸렌, 광격자의 차가운 원자, 광자 결정에서 이 모형이 구현되었다.`,
  lim: '상호 작용이 없는 전자의 1차원 모형이다. 1차원의 위상적 성질은 카이랄 대칭이 있을 때만 보호되며, 칸의 경계를 어떻게 잡는지에 따라 감김 수의 이름표가 바뀐다. 물리적으로 의미 있는 것은 두 상의 차이와 실제 끝에서의 상태다. 사슬이 짧으면 양 끝의 상태가 섞여 에너지가 0에서 조금 갈라진다.', next: ['quantum-hall', 'geometric-phase'],
  terms: [['위상 불변량', 'topological invariant', '띠틈을 닫지 않는 연속 변형에서 변하지 않는 정수.'], ['감김 수', 'winding number', '닫힌 경로가 원점을 감는 횟수.'], ['가장자리 상태', 'edge state', '물질의 경계에 갇힌 상태. 벌크의 위상 불변량이 그 존재를 정한다.'], ['카이랄 대칭', 'chiral symmetry', '에너지 준위를 $\\pm E$ 쌍으로 묶는 대칭. 두 부분 격자 사이의 이동만 있을 때 성립한다.']],
  how: '40×40 삼중대각 해밀토니안을 QL 알고리즘으로 대각화한다. 무질서는 균일 분포 난수이며, 비교를 위해 같은 난수를 계속 쓴다.' },
];

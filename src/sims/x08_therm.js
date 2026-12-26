import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, fx, sig, mod, exp, log, log10, floor, ceil, round, bisect, RNG, lerp } from '../core/util.js';
const R = String.raw, KB = 1.380649e-23, NA = 6.02214076e23;
const MAT = { w: ['물', 4.18], o: ['식용유', 1.97], a: ['알루미늄', 0.9], f: ['철', 0.45], c: ['구리', 0.385] };
const EXP = { a: ['알루미늄', 23], c: ['구리', 17], f: ['철', 12], g: ['유리', 9], i: ['인바', 1.2] };
const CON = { c: ['구리', 398], a: ['알루미늄', 237], f: ['철', 80], g: ['유리', 1], w: ['나무', 0.15], s: ['스타이로폼', 0.035] };
const GAS = { H2: ['수소', 2.016], He: ['헬륨', 4.003], H2O: ['수증기', 18.02], N2: ['질소', 28.01], O2: ['산소', 32], CO2: ['이산화 탄소', 44.01], Xe: ['제논', 131.3] };
export const mbf = (v, M, T) => { const a = (M * 1e-3) / NA / (2 * KB * T); return 4 * PI * (a / PI) ** 1.5 * v * v * exp(-a * v * v); };
const erf = (x) => { const t = 1 / (1 + 0.5 * abs(x)), y = 1 - t * exp(-x * x - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))))); return x >= 0 ? y : -y; };
export const mbTail = (v, M, T) => { const u = v / sqrt((2 * KB * T * NA) / (M * 1e-3)); return 1 - erf(u) + (2 / sqrt(PI)) * u * exp(-u * u); };
export const etaW = (TK) => 2.414e-5 * 10 ** (247.8 / (TK - 140));
// 판데르발스 기체 (임계점 단위)
export const vdw = (V, T) => (8 * T) / (3 * V - 1) - 3 / (V * V);
const F0 = (V, T) => ((8 * T) / 3) * log(3 * V - 1) + 3 / V;
export function coex(T) { if (T >= 1) return null; const dP = (V) => (-24 * T) / (3 * V - 1) ** 2 + 6 / V ** 3; const a = bisect(dP, 0.36, 1), b = bisect(dP, 1, 60), Pa = max(1e-6, vdw(a, T)), Pb = vdw(b, T), root = (P) => [bisect((V) => vdw(V, T) - P, 0.3334, a), bisect((V) => vdw(V, T) - P, b, 4000)]; const P = bisect((P) => { const [l, g] = root(P); return F0(g, T) - F0(l, T) - P * (g - l); }, Pa, Pb - 1e-12); const [l, g] = root(P); return { P, l, g, a, b }; }
export default [
{ id: 'thermal-equilibrium', t: '열평형과 비열', en: 'thermal equilibrium', lv: 1, ib: ['B.1'],
  s: '온도가 다른 두 물체를 맞대어 놓고, 온도가 변하는 폭이 왜 서로 다른지와 마지막 온도가 어떻게 정해지는지 예측한다.',
  sim: { ar: [1.06, 0.52], re: true, p: { a: ['뜨거운 물체', Object.fromEntries(Object.entries(MAT).map(([k, v]) => [k, v[0]])), 'f'], m: ['뜨거운 물체의 질량', 'kg', 0.1, 2, 0.1, 1], T: ['뜨거운 물체의 온도', '°C', 30, 100, 1, 90], b: ['차가운 물체', Object.fromEntries(Object.entries(MAT).map(([k, v]) => [k, v[0]])), 'w'], n: ['차가운 물체의 질량', 'kg', 0.1, 2, 0.1, 1], U: ['차가운 물체의 온도', '°C', 0, 60, 1, 20] }, pre: [['같은 물끼리', { a: 'w', m: 1, T: 80, b: 'w', n: 1, U: 20 }], ['달군 쇠를 물에', { a: 'f', m: 1, T: 90, b: 'w', n: 1, U: 20 }], ['구리와 알루미늄', { a: 'c', m: 1, T: 90, b: 'a', n: 1, U: 20 }]],
    init(p) { const A = p.m * MAT[p.a][1], B = p.n * MAT[p.b][1], r = new RNG(5); return { A, B, x: p.T, y: p.U, Tf: (A * p.T + B * p.U) / (A + B), H: [[0, p.T, p.U]], P: range(64, () => [r.u() * TAU, r.u() * TAU, 0.7 + 0.6 * r.u()]) }; }, step(s, p, dt, api) { const C = (s.A * s.B) / (s.A + s.B), d = (s.x - s.y) * exp(-dt / 2.4), q = (s.x - s.y - d) * C; s.x -= q / s.A; s.y += q / s.B; s.H.push([s.t + dt, s.x, s.y]); if (s.t > 14) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.42, 0.58], 16) : g.cols(g.R, [0.46, 0.54], 28), h1 = 60 + 34 * Math.cbrt(p.m), h2 = 60 + 34 * Math.cbrt(p.n), k = min(1.7, (A.w - 24) / (h1 + h2), (A.h - 52) / max(h1, h2)), a = h1 * k, b = h2 * k, x0 = A.x + (A.w - a - b) / 2, yb = A.y + A.h - 24, box = (x, z, T, n, off, dir) => { const f = clamp(T / 100, 0, 1); g.re(x, yb - z, z, z, `s8/${round(8 + 55 * f)}`, 'ink', 2, 4); g.re(x, yb - z, z, z, `s1/${round(40 * (1 - f))}`, null, 0, 4); const N = 5, w = z / N, am = w * 0.05 * sqrt((T + 273) / 273) * (0.4 + 2.6 * f); for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) { const [u, v, q] = s.P[(i * N + j + off) % 64]; g.ci(x + (i + 0.5) * w + am * sin(s.t * 13 * q + u), yb - z + (j + 0.5) * w + am * cos(s.t * 14 * q + v), 2.7, 'ink'); } g.tx(n, x + z / 2, yb + 13, 'ink', 12.5, 'center', 'middle', 600); g.tx(`${fx(T, 1)} °C`, x + z / 2, yb - z - 12, 'ink', 14, 'center', 'middle', 700); }; box(x0, a, s.x, MAT[p.a][0], 0); box(x0 + a, b, s.y, MAT[p.b][0], 25); const d = (s.x - s.y) / 100, y = yb - min(a, b) / 2, L = 16 + 46 * abs(d); if (abs(s.x - s.y) > 0.3) { const q = d > 0 ? 1 : -1; g.ar(x0 + a - (L / 2) * q, y, x0 + a + (L / 2) * q, y, 's2', 4 + 8 * abs(d)); }
      const V = g.plot(B, { x: [0, 14], y: [0, 100], xl: '시간 (분)', yl: '온도 (°C)' }); V.hl(s.Tf, 'sub', `평형 온도 ${fx(s.Tf, 1)} °C`, [5, 4]); V.cv(s.H.map((q) => [q[0], q[1]]), 's8', 2.8); V.cv(s.H.map((q) => [q[0], q[2]]), 's1', 2.8);
    },
    read(s, p) { return [['잃은 열', fx(s.A * (p.T - s.x), 1) + ' kJ'], ['얻은 열', fx(s.B * (s.y - p.U), 1) + ' kJ'], ['온도 변화', `${fx(s.x - p.T, 1)}, ${fx(s.y - p.U, 1)} °C`], ['1 °C 올리는 데 필요한 열', `${fx(s.A, 2)}, ${fx(s.B, 2)} kJ`]]; } },
  q: [['같은 질량의 90 °C 쇠와 20 °C 물을 맞대면 평형 온도는 가운데인 55 °C인가?', '훨씬 낮은 약 27 °C다. 물은 1 °C 올리는 데 쇠보다 9배쯤 많은 열이 필요하므로 온도가 조금만 변한다.'], ['두 물체가 주고받은 열의 양은 어느 쪽이 더 큰가?', '같다. 외부로 새지 않으면 뜨거운 물체가 잃은 열은 모두 차가운 물체가 얻는다. 온도 변화가 다른 것은 질량과 비열이 다르기 때문이다.']],
  x: R`## 직관
뜨거운 국에 숟가락을 담가 두면 숟가락은 뜨거워지고 국은 조금 식는다. 두 온도가 같아지면 더 이상 변하지 않는다. 이 상태를 열평형이라 한다.
## 온도와 열
온도는 입자가 얼마나 활발하게 움직이는지를 나타낸다. 열은 온도가 높은 곳에서 낮은 곳으로 저절로 옮겨 가는 에너지다. 물체가 열을 가지고 있는 것이 아니라, 옮겨 가는 동안만 열이라 부른다.
## 비열
어떤 물질 1 kg의 온도를 1 °C 올리는 데 필요한 열을 비열이라 한다.
$$\text{열}=\text{비열}\times\text{질량}\times\text{온도 변화}$$
| 물질 | 비열 (kJ/(kg·°C)) |
|---|---|
| 물 | 4.18 |
| 식용유 | 1.97 |
| 알루미늄 | 0.90 |
| 철 | 0.45 |
| 구리 | 0.39 |
## 평형 온도
잃은 열과 얻은 열이 같다는 식을 세우면 된다.
$$c_1m_1(T_1-T)=c_2m_2(T-T_2)$$
$$T=\frac{c_1m_1T_1+c_2m_2T_2}{c_1m_1+c_2m_2}$$
## 물의 비열이 크다는 것
바닷가는 내륙보다 여름에 덜 덥고 겨울에 덜 춥다. 바닷물의 온도가 천천히 변하기 때문이다. 찜질 팩이나 난방용 물도 같은 성질을 이용한다.`,
  lim: '열이 밖으로 새지 않고, 물체 안의 온도가 고르며, 그 사이에 물이 끓거나 얼지 않는다고 가정했다. 비열도 온도에 따라 조금씩 달라진다. 온도가 변하는 빠르기는 보기 쉽게 정한 값이다.', next: ['conduction', 'heat-engine'],
  terms: [['열평형', 'thermal equilibrium', '맞닿은 물체의 온도가 같아져 더 이상 열이 옮겨 가지 않는 상태.'], ['비열', 'specific heat capacity', '물질 1 kg의 온도를 1 °C 올리는 데 필요한 열.'], ['열용량', 'heat capacity', '물체 전체의 온도를 1 °C 올리는 데 필요한 열. 비열과 질량의 곱이다.']],
  how: '열이 온도 차이에 비례하는 빠르기로 옮겨 간다고 두고 계산한다. 물체의 크기는 질량의 세제곱근에 비례하게 그렸고 물질마다 다른 밀도는 반영하지 않았다.' },

{ id: 'thermal-expansion', t: '열팽창과 바이메탈', en: 'thermal expansion', lv: 1, ib: [],
  s: '온도에 따라 물체의 길이가 얼마나 달라지는지 재고, 늘어나는 정도가 다른 두 금속을 붙이면 왜 휘는지 확인한다.',
  sim: { ar: [0.98, 0.5], p: { k: ['상황', { l: '긴 막대', b: '바이메탈' }, 'b'], a: ['위쪽(또는 막대)의 물질', Object.fromEntries(Object.entries(EXP).map(([k, v]) => [k, v[0]])), 'c'], b: ['아래쪽 물질', Object.fromEntries(Object.entries(EXP).map(([k, v]) => [k, v[0]])), 'f', { if: (p) => p.k === 'b' }], L: ['막대의 길이', 'm', 1, 100, 1, 25, { if: (p) => p.k === 'l' }], T: ['온도', '°C', -40, 200, 1, 120] }, pre: [['여름의 철길', { k: 'l', a: 'f', L: 25, T: 55 }], ['인바 막대', { k: 'l', a: 'i', L: 25, T: 55 }], ['온도 조절기', { k: 'b', a: 'c', b: 'f', T: 150 }]],
    init: () => { const r = new RNG(2); return { P: range(120, () => [r.u() * TAU, r.u() * TAU]) }; }, step() {}, cv: (p) => (1.5 * (EXP[p.a][1] - EXP[p.b][1]) * 1e-6 * (p.T - 20)) / 1e-3,
    draw(g, s, p) {
      const dT = p.T - 20, hot = clamp((p.T + 40) / 240, 0, 1);
      if (p.k === 'l') {
        const [A, B] = g.rows(g.R, [0.42, 0.58], 18), al = EXP[p.a][1] * 1e-6, dL = al * p.L * dT, x0 = A.x + 14, W = (A.w - 40) * 0.8, ex = 60, w = W * (1 + (dL / p.L) * ex), y = A.y + A.h * 0.42, h = 34; g.re(x0 - 12, y - 24, 12, h + 48, 'sub'); g.re(x0, y, w, h, `s8/${round(10 + 60 * hot)}`, 'ink', 2); const n = 22, am = 1.2 + 2.6 * hot; for (let i = 0; i < n; i++) for (let j = 0; j < 3; j++) { const [a, b] = s.P[i * 3 + j]; g.ci(x0 + ((i + 0.5) / n) * w + am * sin(s.t * 15 + a), y + ((j + 0.5) * h) / 3 + am * cos(s.t * 16 + b), 2.2, 'ink'); } g.ln(x0 + W, y - 22, x0 + W, y + h + 22, 'sub', 1.5, [4, 4]); g.tx('20 °C일 때의 길이', x0 + W, y - 30, 'sub', 11.5, 'center'); if (abs(w - W) > 2) g.ar(x0 + W, y + h + 14, x0 + w, y + h + 14, 's2', 3); g.tx(`${dL >= 0 ? '+' : ''}${fx(dL * 1000, 1)} mm`, x0 + max(w, W) - 6, y + h + 32, 'ink', 14, 'right', 'middle', 700); g.tx('늘어난 정도를 60배로 과장해 그렸다', x0, y + h + 32, 'sub', 11.5);
        const V = g.plot(B, { x: [-40, 200], y: [-60 * al * p.L * 1000 - 1, 180 * EXP.a[1] * 1e-6 * p.L * 1000 + 1], xl: '온도 (°C)', yl: '길이의 변화 (mm)' }); for (const k in EXP) if (k !== p.a) { V.fn((T) => EXP[k][1] * 1e-3 * p.L * (T - 20), 'sub/55', 1.4); V.tx(EXP[k][0], 196, EXP[k][1] * 1e-3 * p.L * 176, 'sub', 11, 'right', 'middle', 400, true); } V.fn((T) => al * 1000 * p.L * (T - 20), 's2', 2.8); V.dot(p.T, dL * 1000, 's2', 6, EXP[p.a][0], 'right'); return;
      }
      const A = g.R, c = this.cv(p), L = 0.1, S = min((A.w * 0.78) / L, (A.h * 0.78) / (2 * 0.03) / 1.0), x0 = A.x + A.w * 0.1, y0 = A.y + A.h * 0.52, th = 1e-3 * S * 5, N = 50, Q = (u, v) => { const a = c * u; const X = abs(c) < 1e-6 ? u : sin(a) / c, Y = abs(c) < 1e-6 ? 0 : -(1 - cos(a)) / c; return [x0 + X * S + v * sin(a), y0 - Y * S - v * cos(a)]; }, band = (v0, v1, col) => g.pl([...range(N + 1, (i) => Q((L * i) / N, v0)), ...range(N + 1, (i) => Q((L * (N - i)) / N, v1))], 'ink', 1.4, { fill: col, close: true }); g.re(x0 - 14, y0 - 32, 14, 64, 'sub'); band(0, th, 's2/80'); band(-th, 0, 's1/80'); const e = Q(L, 0), d = abs(c) < 1e-6 ? 0 : ((1 - cos(c * L)) / c) * 1000, on = d < 1.2, yc = y0 + -th - 4, xc = x0 + L * S - 12; g.ln(xc, yc - 40, xc, yc, 'ink', 3); g.ci(xc, yc, 4.5, 'ink'); g.pl([[x0 - 7, y0 - 32], [x0 - 7, A.y + 22], [xc - 34, A.y + 22]], 'ink', 1.6); g.pl([[xc, yc - 40], [xc, A.y + 22], [xc - 8, A.y + 22]], 'ink', 1.6); g.ci(xc - 21, A.y + 22, 13, on ? 's4' : 'grid', 'ink', 1.8); if (on) for (let i = 0; i < 8; i++) g.ln(xc - 21 + 17 * cos((i * PI) / 4), A.y + 22 + 17 * sin((i * PI) / 4), xc - 21 + 23 * cos((i * PI) / 4), A.y + 22 + 23 * sin((i * PI) / 4), 's4', 2); g.tx(on ? '붙어 있어 전기가 흐른다' : '떨어져서 끊어진다', x0 + 8, A.y + 44, 'ink', 12.5, 'left', 'middle', 600);
      g.tx(`위: ${EXP[p.a][0]} (${EXP[p.a][1]})`, x0 + 6, A.y + A.h - 26, 's2', 12.5, 'left', 'middle', 600); g.tx(`아래: ${EXP[p.b][0]} (${EXP[p.b][1]})`, x0 + 6, A.y + A.h - 9, 's1', 12.5, 'left', 'middle', 600); g.tx('괄호 안: 1 m가 1 °C마다 늘어나는 길이(µm)', A.x + A.w, A.y + A.h - 9, 'sub', 11.5, 'right');
    },
    read(s, p) { const dT = p.T - 20; if (p.k === 'l') { const d = EXP[p.a][1] * 1e-6 * p.L * dT * 1000; return [['온도 변화', fx(dT, 0) + ' °C'], ['길이의 변화', fx(d, 2) + ' mm'], ['1 m마다', fx(d / p.L, 3) + ' mm']]; } const c = this.cv(p), d = abs(c) < 1e-6 ? 0 : ((1 - cos(c * 0.1)) / c) * 1000; return [['끝이 움직인 거리', `${abs(d) < 0.05 ? '0' : fx(abs(d), 1)} mm`], ['휘는 방향', abs(d) < 0.05 ? '휘지 않음' : d > 0 ? '아래로' : '위로'], ['휜 원의 반지름', abs(c) < 1e-6 ? '∞' : fx(100 / abs(c), 0) + ' cm']]; } },
  q: [['구멍 뚫린 금속판을 가열하면 구멍은 커지는가, 작아지는가?', '커진다. 물체의 모든 길이가 같은 비율로 늘어나므로 구멍의 지름도 함께 늘어난다. 꽉 끼인 병뚜껑을 뜨거운 물로 데워 여는 것도 이 때문이다.'], ['바이메탈을 20 °C보다 차갑게 하면 어느 쪽으로 휘는가?', '가열할 때와 반대쪽으로 휜다. 더 많이 늘어나던 금속이 식을 때는 더 많이 줄어들기 때문이다.']],
  x: R`## 직관
철길의 이음매에 틈을 두고, 전깃줄을 여름에 느슨하게 거는 것은 온도에 따라 길이가 변하기 때문이다. 온도가 오르면 입자들이 더 크게 흔들려 평균 간격이 조금 벌어진다. 입자 자체가 커지는 것은 아니다.
## 얼마나 늘어나는가
늘어난 길이는 원래 길이와 온도 변화에 비례한다.
$$\Delta L=\alpha\,L\,\Delta T$$
$\alpha$는 물질마다 다른 값이다. 1 m짜리 막대가 1 °C 오를 때 알루미늄은 23 µm, 철은 12 µm쯤 늘어난다. 머리카락 굵기보다 작지만, 긴 다리에서는 수십 cm가 된다.
## 바이메탈
$\alpha$가 다른 두 금속을 붙이면, 가열할 때 한쪽이 더 늘어나려 하지만 서로 붙어 있어 혼자 늘어날 수 없다. 더 늘어난 쪽이 바깥이 되도록 휘어야 두 길이가 모두 맞는다. 다리미, 전기밥솥, 화재경보기의 온도 조절기에 쓰인다.
## 액체와 기체
액체는 고체보다, 기체는 액체보다 훨씬 많이 늘어난다. 온도계는 액체의 열팽창을 이용한다. 물은 예외로 0 °C에서 4 °C까지는 온도가 오를수록 부피가 줄어든다. 그래서 호수는 위부터 언다.`,
  lim: '늘어나는 정도가 온도와 관계없이 일정하다고 보았다. 넓은 온도 범위에서는 α도 변한다. 바이메탈은 두 금속의 두께와 단단함이 같다고 두었다. 양 끝이 막혀 늘어날 수 없으면 길이 대신 큰 힘이 생겨 철길이 휘거나 유리가 깨진다.', next: ['heating-curve', 'conduction'],
  terms: [['열팽창', 'thermal expansion', '온도가 오를 때 물체의 길이나 부피가 늘어나는 현상.'], ['선팽창 계수', 'coefficient of linear expansion', '온도가 1 °C 오를 때 길이가 늘어나는 비율.'], ['바이메탈', 'bimetallic strip', '열팽창 정도가 다른 두 금속을 붙여 온도에 따라 휘게 만든 장치.']],
  how: '바이메탈은 길이 10 cm, 전체 두께 1 mm이고 휜 정도는 과장하지 않았다(두께만 5배로 그렸다). 20 °C에서 곧은 상태로 붙였다고 두었다.' },

{ id: 'conduction', t: '열전도와 단열', en: 'thermal conduction', lv: 2, ib: ['B.1'],
  s: '두 겹으로 된 벽의 온도가 어떻게 자리 잡는지 계산하고, 열의 흐름을 결정하는 것이 어느 층인지 찾는다.',
  sim: { ar: [1.0, 0.52], p: { a: ['왼쪽 층', Object.fromEntries(Object.entries(CON).map(([k, v]) => [k, v[0]])), 'g'], A: ['왼쪽 층의 두께', 'cm', 0.5, 20, 0.5, 6], b: ['오른쪽 층', Object.fromEntries(Object.entries(CON).map(([k, v]) => [k, v[0]])), 'w'], B: ['오른쪽 층의 두께', 'cm', 0.5, 20, 0.5, 6], T: ['왼쪽의 온도', '°C', -10, 100, 1, 80], U: ['오른쪽의 온도', '°C', -10, 100, 1, 0] }, pre: [['유리와 나무', { a: 'g', A: 6, b: 'w', B: 6 }], ['단열재를 덧댄 벽', { a: 'g', A: 10, b: 's', B: 5 }], ['구리와 철', { a: 'c', A: 6, b: 'f', B: 6 }]], acts: { '다시 데우기': (s, p) => { s.y = null; s.t = 0; } },
    st(p) { const r1 = (p.A * 1e-2) / CON[p.a][1], r2 = (p.B * 1e-2) / CON[p.b][1], q = (p.T - p.U) / (r1 + r2); return { r1, r2, q, m: p.T - q * r1 }; }, init: () => ({ y: null, x: 0 }),
    step(s, p, dt) { const n = 80, N = 2 * n; s.y ||= new Array(N + 1).fill(min(p.T, p.U)); const L = [p.A * 1e-2, p.B * 1e-2], k = [CON[p.a][1], CON[p.b][1]], c = this.st(p), tau = ((c.r1 + c.r2) * (L[0] + L[1])) * 0.3, h = (dt / 1.3) * tau, y = s.y, a = [], b = [], cc = [], d = []; for (let i = 0; i <= N; i++) { if (i === 0 || i === N) { a[i] = 0; b[i] = 1; cc[i] = 0; d[i] = i ? p.U : p.T; continue; } const l = i <= n ? 0 : 1, r = i < n ? 0 : 1, dl = L[l] / n, dr = L[r] / n, gl = k[l] / dl, gr = k[r] / dr, C = (dl + dr) / 2 / h; a[i] = -gl; cc[i] = -gr; b[i] = C + gl + gr; d[i] = C * y[i]; } for (let i = 1; i <= N; i++) { const m = a[i] / b[i - 1]; b[i] -= m * cc[i - 1]; d[i] -= m * d[i - 1]; } y[N] = d[N] / b[N]; for (let i = N - 1; i >= 0; i--) y[i] = (d[i] - cc[i] * y[i + 1]) / b[i]; s.x += dt * clamp(log10(1 + abs(c.q)) * 0.16, 0.02, 1) * Math.sign(c.q); },
    draw(g, s, p) {
      const c = this.st(p), lo = min(p.T, p.U, 0) - 5, hi = max(p.T, p.U) + 8, V = g.plot(g.R, { x: [-2, p.A + p.B + 2], y: [lo, hi], xl: '벽의 위치 (cm)', yl: '온도 (°C)' }), y0 = V.b.y, h = V.b.h, X = V.X; g.re(X(0), y0, X(p.A) - X(0), h, 's1/16'); g.re(X(p.A), y0, X(p.A + p.B) - X(p.A), h, 's4/20'); g.ln(X(0), y0, X(0), y0 + h, 'ink', 1.6); g.ln(X(p.A), y0, X(p.A), y0 + h, 'ink', 1.6); g.ln(X(p.A + p.B), y0, X(p.A + p.B), y0 + h, 'ink', 1.6); g.tx(CON[p.a][0], (X(0) + X(p.A)) / 2, y0 + 12, 'ink', 13, 'center', 'middle', 600); g.tx(CON[p.b][0], (X(p.A) + X(p.A + p.B)) / 2, y0 + 12, 'ink', 13, 'center', 'middle', 600);
      const wd = clamp(1.5 + log10(1 + abs(c.q)) * 1.5, 1.5, 9); g.clip(V.b, () => { for (let i = -1; i < 9; i++) { const u = mod(s.x + i / 8, 1), x = V.b.x + u * V.b.w, d = Math.sign(c.q) || 1; if (abs(c.q) > 1e-6) g.al(0.35, () => g.ar(x - 13 * d, y0 + h - 22, x + 13 * d, y0 + h - 22, 's2', wd)); } }); V.cv([[-2, p.T], [0, p.T], [p.A, c.m], [p.A + p.B, p.U], [p.A + p.B + 2, p.U]], 'sub', 1.5, [5, 4]); if (s.y) { const n = 80; V.cv([[-2, p.T], ...s.y.map((t, i) => [i <= n ? (p.A * i) / n : p.A + (p.B * (i - n)) / n, t]), [p.A + p.B + 2, p.U]], 's8', 3); V.dot(p.A, s.y[n], 's8', 5.5, `${fx(s.y[n], 1)} °C`); } g.leg([['현재 온도', 's8'], ['정상 상태', 'sub', true]], V.b.x + V.b.w, V.b.y - 11, 'right');
    },
    read(s, p) { const c = this.st(p); return [['넓이 1 m²를 지나는 열(정상 상태)', sig(abs(c.q), 3) + ' W'], ['왼쪽 층의 열저항', sig(c.r1, 3) + ' m²·K/W'], ['오른쪽 층의 열저항', sig(c.r2, 3) + ' m²·K/W'], ['맞닿은 면의 온도', fx(c.m, 1) + ' °C']]; } },
  q: [['두 층을 지나는 열의 양은 정상 상태에서 서로 다른가?', '같다. 다르면 그 사이에 에너지가 쌓이거나 줄어 온도가 계속 변해야 한다. 같은 열이 지나가려면 잘 전달하지 않는 층에서 온도가 더 급하게 떨어져야 한다.'], ['벽의 콘크리트를 2배로 두껍게 하는 것과 얇은 단열재를 덧대는 것 가운데 어느 쪽이 효과적인가?', '대개 단열재다. 전체 열저항은 각 층의 $L/k$를 더한 값이므로 열전도율이 작은 층 하나가 대부분을 정한다.']],
  x: R`## 직관
같은 온도인데도 금속 손잡이는 나무 손잡이보다 차갑게 느껴진다. 금속이 손의 열을 더 빨리 빼앗기 때문이다. 손이 느끼는 것은 온도가 아니라 열이 빠져나가는 빠르기에 가깝다.
## 열전도의 법칙
두께 $\Delta x$, 넓이 $A$인 판의 양쪽 온도 차이가 $\Delta T$일 때 단위 시간에 지나는 열은 다음과 같다.
$$\frac{\Delta Q}{\Delta t}=kA\frac{\Delta T}{\Delta x}$$
$k$는 열전도율이다. 금속에서는 자유 전자가, 부도체에서는 입자의 진동이 에너지를 옮긴다.
| 물질 | k (W/(m·K)) |
|---|---|
| 구리 | 398 |
| 철 | 80 |
| 유리 | 1.0 |
| 나무 | 0.15 |
| 스타이로폼 | 0.035 |
## 겹친 층
정상 상태에서는 모든 층에 같은 열이 흐른다. 넓이당 열 흐름을 $q$라 하면 $\Delta T_i=q\,\dfrac{L_i}{k_i}$이므로
$$q=\frac{T_1-T_2}{L_1/k_1+L_2/k_2}$$
이다. $L/k$를 열저항이라 하며, 직렬로 연결한 저항처럼 더해진다. 온도 차이는 전압, 열 흐름은 전류에 해당한다.
## 정상 상태에 이르기까지
처음에는 온도 분포가 휘어 있다. 들어온 열과 나간 열이 다른 곳은 온도가 변하고, 결국 층마다 직선이 된다. 이 과정은 열 방정식 $\dfrac{\partial T}{\partial t}=\alpha\dfrac{\partial^2T}{\partial x^2}$을 따른다.
## 단열
스타이로폼과 솜은 작은 공간에 공기를 가두어 대류를 막는다. 멈춘 공기의 열전도율은 약 0.026으로 매우 작다.`,
  lim: '벽의 양 표면이 정해진 온도로 유지된다고 두었다. 실제로는 표면의 공기층에서 일어나는 대류와 복사도 열저항이 되므로, 얇은 유리창에서는 유리 자체보다 공기층의 저항이 더 크다. 두 층 사이의 틈은 무시했다.', next: ['brownian', 'heat-engine'],
  terms: [['열전도', 'conduction', '물질이 이동하지 않고 입자의 충돌이나 자유 전자로 에너지가 전달되는 과정.'], ['열전도율', 'thermal conductivity', '물질이 열을 얼마나 잘 전달하는지 나타내는 값.'], ['열저항', 'thermal resistance', '두께를 열전도율로 나눈 값. 층을 겹치면 더해진다.'], ['정상 상태', 'steady state', '흐름은 있지만 각 위치의 값이 시간에 따라 변하지 않는 상태.']],
  how: '두 층을 80칸씩 나누어 열 방정식을 음해법으로 푼다. 부피당 열용량은 모든 물질에서 같다고 두었고, 정상 상태에 이르는 시간은 몇 초가 되도록 조절했다. 아래 화살표의 굵기는 열 흐름의 로그에 따라 정했다.' },

{ id: 'maxwell-boltzmann', t: '맥스웰–볼츠만 속력 분포', en: 'Maxwell–Boltzmann distribution', lv: 3, ib: ['B.3'],
  s: '모두 같은 속력으로 출발한 분자들이 충돌만으로 정해진 분포에 이르는 과정을 보고, 분자의 질량과 온도가 분포를 어떻게 바꾸는지 비교한다.',
  sim: { ar: [0.98, 0.54], re: ['g', 'T', 'i'], p: { g: ['기체', Object.fromEntries(Object.entries(GAS).map(([k, v]) => [k, v[0]])), 'N2'], T: ['온도', 'K', 50, 1500, 10, 300], i: ['처음 상태', { m: '모두 같은 속력', e: '이미 평형' }, 'm'], v: ['기준 속력', 'm/s', 100, 6000, 50, 800] }, pre: [['상온의 질소', { g: 'N2', T: 300, i: 'm', v: 800 }], ['상온의 수소', { g: 'H2', T: 300, i: 'm', v: 3000 }], ['뜨거운 질소', { g: 'N2', T: 1200, i: 'm', v: 800 }]],
    init(p) { const r = new RNG(3), N = 4000, M = GAS[p.g][1], s0 = sqrt((KB * p.T * NA) / (M * 1e-3)), V = range(N, () => { if (p.i === 'e') return [r.n() * s0, r.n() * s0, r.n() * s0]; const z = 2 * r.u() - 1, f = r.u() * TAU, q = sqrt(1 - z * z), v = s0 * sqrt(3); return [v * q * cos(f), v * q * sin(f), v * z]; }); return { V, r, N, M, s0, c: 0, H: null }; }, step(s, p, dt) { if (s.t < 0.7 && p.i === 'm') return; const n = round(dt * 5000), { V, r, N } = s; for (let k = 0; k < n; k++) { const a = V[r.i(N)], b = V[r.i(N)]; if (a === b) continue; const g = hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) / 2, z = 2 * r.u() - 1, f = r.u() * TAU, q = sqrt(1 - z * z), u = [g * q * cos(f), g * q * sin(f), g * z]; for (let j = 0; j < 3; j++) { const m = (a[j] + b[j]) / 2; a[j] = m + u[j]; b[j] = m - u[j]; } s.c++; } s.H = null; },
    draw(g, s, p) {
      const M = s.M, vp = sqrt(2) * s.s0, vm = clamp(vp * 3.2, 300, 14000), n = 48, w = vm / n; if (!s.H || s.w !== w) { s.w = w; s.H = new Float64Array(n); for (const v of s.V) { const i = floor(hypot(...v) / w); if (i < n) s.H[i]++; } } const pk = mbf(vp, M, p.T), top = pk * 1.75, V = g.plot(g.R, { x: [0, vm], y: [0, top * 1000], xl: '속력 (m/s)', yl: '속력 1 m/s 구간의 확률 (×10⁻³)' }); s.H.forEach((c, i) => { const h = min(top, c / s.N / w) * 1000; g.re(V.X(i * w) + 0.6, V.Y(0), V.X(w) - V.X(0) - 1.2, V.Y(h) - V.Y(0), (i + 0.5) * w > p.v ? 's2/70' : 's1/55'); }); V.fn((v) => mbf(v, M, p.T) * 1000, 'ink', 2.4); if (p.g !== 'N2') V.fn((v) => mbf(v, 28.01, p.T) * 1000, 'sub', 1.6, [5, 4]); const vb = sqrt(8 / PI) * s.s0, vr = sqrt(3) * s.s0; [[vp, '최빈 속력', 's3', 0.13], [vb, '평균 속력', 's4', 0.21], [vr, '제곱평균제곱근 속력', 's8', 0.29]].forEach(([v, t, c, y]) => { g.ln(V.X(v), V.Y(0), V.X(v), V.b.y + V.b.h * y, c, 1.8); g.tx(t, V.X(v) + 5, V.b.y + V.b.h * y + 2, 'ink', 11.5, 'left', 'middle', 500, true); }); if (p.v < vm) V.vl(p.v, 's2', '기준 속력', [4, 4], false); g.leg([['시뮬레이션', 's1'], ['이론', 'ink'], ...(p.g !== 'N2' ? [['같은 온도의 질소', 'sub', true]] : [])], V.b.x + V.b.w, V.b.y + 7, 'right');
    },
    read(s, p) { const o = s.V.reduce((a, v) => a + (hypot(...v) > p.v), 0) / s.N; return [['최빈, 평균, 제곱평균제곱근', `${fx(sqrt(2) * s.s0, 0)}, ${fx(sqrt(8 / PI) * s.s0, 0)}, ${fx(sqrt(3) * s.s0, 0)} m/s`], ['분자 하나의 평균 충돌 횟수', fx((2 * s.c) / s.N, 1)], ['기준보다 빠른 분자(시뮬레이션)', fx(o * 100, 2) + '%'], ['기준보다 빠른 분자(이론)', (() => { const q = mbTail(p.v, s.M, p.T) * 100; return q < 1e-3 ? sig(q, 2) + '%' : fx(q, q < 0.1 ? 4 : 2) + '%'; })()]]; } },
  q: [['모든 분자가 같은 속력으로 출발하면 충돌한 뒤에도 같은 속력을 유지하는가?', '유지하지 않는다. 비스듬히 충돌하면 한쪽은 빨라지고 한쪽은 느려진다. 분자마다 평균 열 번쯤 충돌하면 맥스웰–볼츠만 분포와 거의 구별되지 않는다.'], ['절대온도를 4배로 올리면 평균 속력은 몇 배가 되는가? 아주 빠른 분자의 비율도 같은 배수로 늘어나는가?', '평균 속력은 2배가 된다. 아주 빠른 분자의 비율은 지수 함수를 따라 훨씬 크게 늘어난다. 화학 반응의 속도가 온도에 민감한 이유다.']],
  x: R`## 직관
기체 분자는 1초에 수십억 번 충돌하며 에너지를 주고받는다. 어떤 분자는 운 좋게 여러 번 얻고, 어떤 분자는 계속 잃는다. 개별 분자의 속력은 끊임없이 바뀌지만 전체의 분포는 한 모양으로 고정된다.
## 유도 1: 볼츠만 인자에서
에너지 $E=\tfrac12mv^2$인 상태의 확률은 $e^{-E/k_BT}$에 비례한다. 속도 공간에서 속력이 $v$와 $v+dv$ 사이인 부피는 $4\pi v^2dv$이므로
$$f(v)=4\pi\left(\frac{m}{2\pi k_BT}\right)^{3/2}v^2e^{-mv^2/2k_BT}$$
이다. 느린 쪽은 상태의 수가 적어서, 빠른 쪽은 볼츠만 인자가 작아서 확률이 줄어든다.
## 유도 2: 대칭에서
맥스웰의 처음 논증은 두 가지 가정만 쓴다. 세 방향의 속도 성분이 서로 독립이고, 분포가 방향에 의존하지 않는다는 것이다. $g(v_x)g(v_y)g(v_z)$가 $v_x^2+v_y^2+v_z^2$만의 함수가 되려면 $g$는 가우스 함수여야 한다.
## 특징적인 속력
$$v_p=\sqrt{\frac{2k_BT}m},\qquad\bar v=\sqrt{\frac{8k_BT}{\pi m}},\qquad v_{\text{rms}}=\sqrt{\frac{3k_BT}m}$$
비는 $1:1.128:1.225$로 온도나 기체와 관계없이 일정하다.
## 충돌이 분포를 만든다
볼츠만은 충돌이 $H=\int f\ln f\,d^3v$를 결코 늘리지 않으며, 맥스웰 분포에서만 변화가 멈춘다는 것을 보였다($H$ 정리).
## 결과
- 지구 대기에 수소와 헬륨이 거의 없는 이유: 상층 대기에서 탈출 속력(11.2 km/s)을 넘는 꼬리의 분자가 계속 새어 나간다.
- 반응 속도의 아레니우스 식 $e^{-E_a/k_BT}$
- 스펙트럼선의 도플러 폭 $\propto\sqrt{T/m}$`,
  lim: '분자 사이의 힘과 내부 운동, 양자 효과를 무시했다. 온도가 낮거나 밀도가 높아 입자 사이의 거리가 드브로이 파장과 비슷해지면 페르미–디랙 또는 보스–아인슈타인 분포를 써야 한다.', next: ['quantum-gas', 'brownian', 'boltzmann'],
  terms: [['속력 분포', 'speed distribution', '속력이 어떤 구간에 있을 확률을 나타내는 함수.'], ['최빈 속력', 'most probable speed', '분포가 가장 높은 속력.'], ['제곱평균제곱근 속력', 'root-mean-square speed', '속력의 제곱을 평균한 뒤 제곱근을 취한 값. 평균 운동 에너지에 대응한다.'], ['H 정리', 'H-theorem', '묽은 기체의 충돌이 엔트로피를 늘리는 방향으로만 분포를 바꾼다는 볼츠만의 정리.']],
  how: '분자 4000개의 3차원 속도에서 두 개씩 무작위로 골라, 운동량과 에너지를 보존하며 방향을 고르게 흩어지게 한다. 위치와 충돌 확률의 속도 의존성은 넣지 않았으며, 평형 분포는 이에 영향을 받지 않는다.' },

{ id: 'brownian', t: '브라운 운동과 확산', en: 'Brownian motion', lv: 3, ib: [],
  s: '물속의 작은 알갱이가 물 분자에 부딪혀 헤매는 거리를 재어, 거리의 제곱이 시간에 비례함과 볼츠만 상수가 드러나는 방식을 확인한다.',
  sim: { ar: [1.34, 0.58], re: true, p: { a: ['알갱이의 반지름', 'µm', 0.1, 2, 0.05, 0.5], T: ['물의 온도', '°C', 0, 90, 1, 20], v: ['빠르기', '배', 1, 20, 1, 8] }, pre: [['지름 1 µm', { a: 0.5, T: 20 }], ['더 작은 알갱이', { a: 0.1, T: 20 }], ['뜨거운 물', { a: 0.5, T: 85 }]],
    D: (p) => { const K = p.T + 273.15; return ((KB * K) / (6 * PI * etaW(K) * p.a * 1e-6)) * 1e12; }, init(p) { const N = 1000; return { N, P: range(N, () => [0, 0]), r: new RNG(floor(Math.random() * 1e6) + 1), D: this.D(p), tr: [[0, 0]], T: 0, M: [[0, 0]] }; }, step(s, p, dt, api) { const h = dt * p.v, k = sqrt(2 * s.D * h); let m = 0; for (const q of s.P) { q[0] += k * s.r.n(); q[1] += k * s.r.n(); m += q[0] ** 2 + q[1] ** 2; } s.T += h; s.tr.push([...s.P[0]]); if (s.tr.length > 5000) s.tr.shift(); s.M.push([s.T, m / s.N]); if (s.T > 120 * 1) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.52, 0.48], 14) : g.cols(g.R, [0.5, 0.5], 28), W = max(4, 3.1 * sqrt(2 * s.D * max(s.T, 6))), V = g.view(A, [-W, W], [-W, W]); g.clip(A, () => { for (let i = 1; i < s.N; i++) g.ci(V.X(s.P[i][0]), V.Y(s.P[i][1]), 1.8, 's1/65'); g.pl(s.tr.map((q) => [V.X(q[0]), V.Y(q[1])]), 's2', 1.5); g.ci(V.X(s.P[0][0]), V.Y(s.P[0][1]), 6, 's2', 'stage', 2); g.pl(range(91, (i) => [V.X(sqrt(4 * s.D * s.T) * cos((i * TAU) / 90)), V.Y(sqrt(4 * s.D * s.T) * sin((i * TAU) / 90))]), 'sub', 1.4, { dash: [5, 4] }); }); const u = [1, 2, 5, 10, 20, 50, 100].find((q) => q * V.sx > 38) || 100; g.ln(A.x + 8, A.y + A.h - 10, A.x + 8 + u * V.sx, A.y + A.h - 10, 'ink', 3); g.tx(`${u} µm`, A.x + 8 + (u * V.sx) / 2, A.y + A.h - 22, 'ink', 12, 'center', 'middle', 600, true); g.re(A.x, A.y, A.w, A.h, null, 'line', 1);
      const [C, D] = g.nar ? g.cols(B, [1, 1], 14) : g.rows(B, [1, 1], 18), t1 = max(20, s.T), ym = 4 * s.D * t1 * 1.25, U = g.plot(C, { x: [0, t1], y: [0, ym], xl: '시간 (s)', yl: '거리 제곱의 평균 (µm²)' }); U.cv([[0, 0], [t1, 4 * s.D * t1]], 'sub', 1.6, [5, 4]); U.cv(s.M, 's1', 2.4); const sg = sqrt(2 * s.D * s.T) || 1, n = 25, H = new Array(n).fill(0); for (const q of s.P) { const i = floor((q[0] / sg / 7 + 0.5) * n); if (i >= 0 && i < n) H[i]++; } const G = g.plot(D, { x: [-3.5 * sg, 3.5 * sg], y: [0, 0.55], xl: '한 방향으로 이동한 거리 (µm)', yl: '알갱이의 분포', noy: false, yt: [] }), bw = 7 / n; H.forEach((c, i) => { const x = (-3.5 + i * bw) * sg; g.re(G.X(x) + 0.6, G.Y(0), G.X(x + bw * sg) - G.X(x) - 1.2, G.Y(min(0.55, c / s.N / bw)) - G.Y(0), 's1/55'); }); G.fn((x) => exp(-((x / sg) ** 2) / 2) / sqrt(TAU), 's2', 2.2);
    },
    read(s, p) { const m = s.M[s.M.length - 1], K = p.T + 273.15, D = s.T > 1 ? m[1] / 4 / s.T : NaN, k = (D * 1e-12 * 6 * PI * etaW(K) * p.a * 1e-6) / K; return [['확산 계수(아인슈타인 관계)', sig(s.D, 3) + ' µm²/s'], ['측정한 확산 계수', isFinite(D) ? sig(D, 3) + ' µm²/s' : '–'], ['여기서 얻은 k_B', isFinite(k) ? sig(k * 1e23, 3) + '×10^{−23} J/K' : '–'], ['물의 점성도', fx(etaW(K) * 1000, 3) + ' mPa·s']]; } },
  q: [['알갱이가 4배 멀리 퍼지려면 시간은 몇 배 걸리는가?', '16배 걸린다. 퍼진 거리는 시간의 제곱근에 비례한다. 확산이 세포 크기에서는 빠르지만 사람 크기에서는 몹시 느린 이유다.'], ['알갱이의 확산을 재어 분자의 수를 셀 수 있는 이유는 무엇인가?', '확산 계수에 볼츠만 상수가 들어 있기 때문이다. 기체 상수 $R$은 따로 잴 수 있으므로 $N_A=R/k_B$로 아보가드로수를 얻는다. 페랭이 1908년부터 이 방법으로 분자의 실재를 확인했다.']],
  x: R`## 직관
물 위의 꽃가루에서 나온 작은 알갱이는 쉬지 않고 떨며 헤맨다. 살아 있어서가 아니라, 보이지 않는 물 분자가 사방에서 불규칙하게 때리기 때문이다.
## 랑주뱅 방정식
질량 $m$인 알갱이는 점성 저항과 무작위 힘을 함께 받는다.
$$m\dot v=-\gamma v+\xi(t),\qquad\gamma=6\pi\eta a$$
무작위 힘은 평균이 0이고 서로 다른 시각에서 상관이 없다.
## 거리 제곱의 평균
양변에 $x$를 곱하고 평균하면 $\langle x\xi\rangle=0$이고, 에너지 등분배 $m\langle v^2\rangle=k_BT$를 쓰면 시간이 충분히 지난 뒤
$$\langle x^2\rangle=\frac{2k_BT}\gamma t\equiv2Dt$$
이다. 2차원에서는 $\langle r^2\rangle=4Dt$이다. 이로부터 아인슈타인 관계를 얻는다.
$$D=\frac{k_BT}{6\pi\eta a}$$
## 요동과 소산
$D$는 알갱이가 흔들리는 정도, $\gamma$는 멈추게 하는 정도다. 둘이 온도로 묶이는 것은 우연이 아니다. 같은 분자들이 알갱이를 흔들기도 하고 멈추게도 하기 때문이다(요동–소산 정리).
## 확산 방정식
많은 알갱이의 농도 $n$은
$$\frac{\partial n}{\partial t}=D\nabla^2n$$
을 따르고, 한 점에서 출발하면 폭이 $\sqrt{2Dt}$인 가우스 분포가 된다. 한 걸음의 자세한 모양과 관계없이 이 결과가 나오는 것은 중심극한정리 때문이다.
## 더 짧은 시간
관성이 중요한 시간 $m/\gamma$(지름 1 µm에서 약 0.06 µs)보다 짧으면 $\langle x^2\rangle\propto t^2$이다. 이 영역은 21세기에 들어와서야 직접 측정되었다.`,
  lim: '알갱이끼리의 충돌, 벽의 영향, 가라앉는 효과를 무시했다. 실제 액체에서는 알갱이가 밀어낸 물이 되돌아와 짧은 시간의 무작위 힘에 약한 상관이 생긴다.', next: ['jarzynski', 'boltzmann', 'dla'],
  terms: [['브라운 운동', 'Brownian motion', '유체 속 작은 입자가 분자의 충돌로 불규칙하게 움직이는 현상.'], ['확산 계수', 'diffusion coefficient', '퍼지는 빠르기를 나타내는 값. 거리 제곱의 평균이 시간에 비례하는 정도다.'], ['아인슈타인 관계', 'Einstein relation', '확산 계수를 온도와 마찰 계수로 잇는 식.'], ['요동–소산 정리', 'fluctuation–dissipation theorem', '평형에서 요동의 크기와 외력에 대한 반응이 온도로 연결된다는 정리.']],
  how: '알갱이 1000개를 같은 점에서 출발시켜 겹쳐 그린 것이며, 서로 영향을 주지 않는다. 물의 점성도는 온도의 실험식으로 구한다. 점선 원의 반지름은 √(4Dt)다. 120초가 지나면 멈춘다.' },

{ id: 'van-der-waals', t: '실제 기체와 상전이', en: 'van der Waals gas', lv: 3, ib: [],
  s: '분자의 크기와 인력을 넣은 상태 방정식에서 기체와 액체가 함께 있는 구간을 찾고, 임계점 위에서 둘의 구별이 사라지는지 확인한다.',
  sim: { ar: [1.12, 0.54], still: true, pan: 'pan-y', p: { T: ['온도 T/T_c', '', 0.7, 1.4, 0.01, 0.9], V: ['부피 V/V_c', '', -0.4, 1, 0.01, 0.2, { fmt: (v) => sig(10 ** v, 3) }], g: ['기체', { CO2: '이산화 탄소', H2O: '물', N2: '질소', He: '헬륨' }, 'CO2'] }, pre: [['함께 있는 구간', { T: 0.9, V: 0.2 }], ['임계점', { T: 1, V: 0 }], ['초임계', { T: 1.2, V: 0 }]], hint: '그래프를 좌우로 끌어 부피를 바꾼다.',
    K: { CO2: [304.1, 7.38], H2O: [647.1, 22.06], N2: [126.2, 3.39], He: [5.19, 0.227] }, st(p) { const V = 10 ** p.V, c = coex(p.T); if (c && V > c.l && V < c.g) { const x = (c.g - V) / (c.g - c.l); return { V, c, P: c.P, x, k: '액체와 기체가 함께 있음' }; } return { V, c, P: vdw(V, p.T), x: c && V <= c.l ? 1 : 0, k: p.T >= 1 ? (p.T === 1 ? '임계 온도' : '초임계 유체') : V <= c.l ? '액체' : '기체' }; }, init: () => ({}),
    draw(g, s, p) {
      const [A, B] = g.nar ? g.cols(g.R, [0.26, 0.74], 12) : g.cols(g.R, [0.24, 0.76], 28), q = this.st(p), w = min(A.w - 16, 110), x = A.x + (A.w - w) / 2, yb = A.y + A.h - 26, H = A.h - 70, f = clamp((p.V + 0.42) / 1.42, 0.03, 1), h = H * (0.1 + 0.86 * f); g.ln(x, A.y + 10, x, yb, 'ink', 2.4); g.ln(x + w, A.y + 10, x + w, yb, 'ink', 2.4); g.ln(x, yb, x + w, yb, 'ink', 2.4); const yp = yb - h, vl = q.c ? (q.x * q.c.l) / q.V : 0, hl = q.k === '액체' ? h : q.x > 0 ? h * vl : 0; const den = clamp(1 / q.V, 0.02, 3); g.re(x + 1.5, yp, w - 3, h, p.T >= 1 ? `s7/${round(clamp(14 + 26 * den, 10, 80))}` : `s1/${round(clamp((q.c && q.V > q.c.l && q.V < q.c.g ? 1 / q.c.g : 1 / q.V) * 16, 5, 30))}`); if (hl > 0) { g.re(x + 1.5, yb - hl, w - 3, hl, 's1/75'); g.ln(x + 2, yb - hl, x + w - 2, yb - hl, 's1', 2); } g.re(x + 1.5, yp - 11, w - 3, 11, 'sub'); g.ln(x + w / 2, yp - 11, x + w / 2, max(A.y, yp - 44), 'sub', 6); g.tx(q.x > 0.02 && q.x < 0.98 ? '액체 + 기체' : q.k, A.x + A.w / 2, yb + 14, 'ink', 12, 'center', 'middle', 600);
      const V = g.plot(B, { x: [-0.4, 1], y: [0, 2], xl: '부피 V/V_c (로그 눈금)', yl: '압력 P/P_c', xt: [[-0.301, '0.5'], [0, '1'], [0.301, '2'], [0.699, '5'], [1, '10']] }); if (!this.dome) this.dome = range(60, (i) => { const T = 0.45 + 0.5499 * sin(((i + 0.5) / 60) * (PI / 2)); const c = coex(T); return [T, c.l, c.g, c.P]; }); const D = this.dome.filter((d) => isFinite(d[3])); V.cl(() => g.pl([...D.map((d) => [V.X(log10(d[1])), V.Y(d[3])]), [V.X(0), V.Y(1)], ...D.slice().reverse().map((d) => [V.X(log10(d[2])), V.Y(d[3])])], 's1', 1.6, { fill: 's1/14' })); for (const T of [0.8, 1, 1.2]) if (abs(T - p.T) > 0.005) V.fn((u) => { const v = 10 ** u; const c = coex(T); return c && v > c.l && v < c.g ? c.P : vdw(v, T); }, 'sub/45', 1.2); V.fn((u) => vdw(10 ** u, p.T), 's2', 1.6, [4, 4]); V.fn((u) => { const v = 10 ** u; return q.c && v > q.c.l && v < q.c.g ? q.c.P : vdw(v, p.T); }, 's2', 2.8); if (q.c) { const u0 = log10(q.c.l), u1 = log10(q.c.g), z = range(121, (i) => u0 + ((u1 - u0) * i) / 120); V.cl(() => g.pl(z.map((u) => [V.X(u), V.Y(vdw(10 ** u, p.T))]), null, 0, { fill: 's2/22', close: true })); } V.dot(0, 1, 'ink', 4, '임계점'); V.dot(p.V, clamp(q.P, 0, 2), 's2', 6.5); s.V = V;
    },
    drag(s, p, x, y, ph, g, api) { const V = s.V; if (!V || (ph === 0 && !V.in(x, y))) return false; api.set('V', clamp(round(V.ix(x) * 100) / 100, -0.4, 1)); },
    read(s, p) { const q = this.st(p), K = this.K[p.g]; return [['상태', q.k], ['온도', `${fx(p.T * K[0], 1)} K (${fx(p.T * K[0] - 273.15, 0)} °C)`], ['압력', sig(q.P * K[1], 3) + ' MPa'], ['액체인 분자의 비율', fx(q.x * 100, 0) + '%']]; } },
  q: [['두 상이 함께 있을 때 피스톤을 눌러 부피를 줄이면 압력은 올라가는가?', '올라가지 않는다. 기체가 액체로 바뀌면서 압력이 일정하게 유지된다. 기체가 모두 액체가 된 뒤에야 압력이 급하게 오른다.'], ['임계 온도보다 높은 온도에서 압력을 높이면 언젠가 액체 표면이 나타나는가?', '나타나지 않는다. 밀도가 연속적으로 커질 뿐이다. 그래서 임계점을 돌아가면 끓지 않고도 액체에서 기체로 옮겨 갈 수 있다.']],
  x: R`## 직관
이상 기체에는 액체가 없다. 분자가 크기도 없고 서로 끌지도 않기 때문이다. 이 두 가지를 가장 단순하게 고치면 액체와 임계점까지 나타난다.
## 상태 방정식
분자가 차지하는 부피 $b$만큼 움직일 공간이 줄고, 서로 끄는 힘 때문에 벽을 때리는 압력이 $a/v^2$만큼 줄어든다($v$는 1몰의 부피).
$$\left(P+\frac a{v^2}\right)(v-b)=RT$$
## 임계점
등온선이 처음으로 평평해지는 점에서 $\partial P/\partial v=\partial^2P/\partial v^2=0$이다. 풀면
$$v_c=3b,\qquad P_c=\frac a{27b^2},\qquad RT_c=\frac{8a}{27b}$$
이고, 이 값들로 나누면 기체의 종류가 식에서 사라진다(대응 상태의 원리).
$$\left(P_r+\frac3{V_r^2}\right)(3V_r-1)=8T_r$$
## 맥스웰 작도
$T<T_c$에서는 점선처럼 압력이 부피와 함께 커지는 구간이 생긴다. 압축률이 음수인 이 구간은 불안정해서 실제로는 두 상으로 나뉜다. 평형에서는 두 상의 화학 퍼텐셜이 같아야 하므로
$$\int_{V_l}^{V_g}\left[P(V)-P_{\text{평형}}\right]dV=0$$
이다. 수평선 위아래의 넓이가 같아지는 압력이 증기압이다.
## 지렛대 규칙
함께 있는 구간에서 액체의 비율은 $x=\dfrac{V_g-V}{V_g-V_l}$이다.
## 임계점 근처
$V_g-V_l\propto(T_c-T)^{\beta}$에서 이 이론은 $\beta=\tfrac12$을 예측한다. 실제 유체의 값은 약 0.326으로 3차원 이징 모형과 같다. 평균장 이론이 임계점 근처의 큰 요동을 무시하기 때문이다.`,
  lim: '정성적으로는 옳지만 정량적으로는 부정확하다. 예를 들어 이 식은 모든 기체에서 $P_cv_c/RT_c=0.375$를 예측하지만 실제 값은 대개 0.23에서 0.31 사이다. 점선의 일부 구간은 과열된 액체나 과냉각된 기체로 잠시 존재할 수 있다.', next: ['ising', 'quantum-gas'],
  terms: [['임계점', 'critical point', '액체와 기체의 구별이 사라지는 온도와 압력.'], ['맥스웰 작도', 'Maxwell construction', '등온선의 두 넓이를 같게 하여 상평형 압력을 구하는 방법.'], ['대응 상태의 원리', 'law of corresponding states', '임계점의 값으로 나눈 변수로 쓰면 여러 기체가 비슷한 식을 따른다는 원리.'], ['초임계 유체', 'supercritical fluid', '임계 온도와 임계 압력을 모두 넘은, 액체와 기체의 구별이 없는 상태.']],
  how: '굵은 선이 실제로 나타나는 등온선, 점선이 판데르발스 식 그대로의 값이다. 실린더의 높이는 부피의 로그에 따라 그렸다. 온도와 압력은 고른 기체의 임계값을 곱한 것이다.' },
];

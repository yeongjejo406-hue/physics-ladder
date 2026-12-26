import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, fx, sig, mod, exp, log, floor, round, atan2, RNG, cam } from '../core/util.js';
const R = String.raw, HB = 1.054571817e-34, K0 = 0.0380998; // ħ²/2m_e (eV·nm²)
// 불확정성: 위치를 Δx로, 운동량을 ħ/Δx로 나눈 분포
const BL = 1 / sqrt(1 / 12 - 1 / (2 * PI * PI)), S3 = 1 / sqrt(3), rt = sqrt(TAU);
export const SHP = { g: { x: (u) => exp((-u * u) / 2) / rt, q: (q) => (2 * exp(-2 * q * q)) / rt, s: 0.5 }, b: { x: (u) => (abs(u) < BL / 2 ? (2 / BL) * cos((PI * u) / BL) ** 2 : 0), q: (q) => { const z = (q * BL) / PI, d = 1 - z * z; return abs(d) < 1e-5 ? BL / (4 * PI) : ((4 * BL) / PI ** 3) * (cos((q * BL) / 2) / d) ** 2; }, s: PI / BL }, n: { x: (u) => (u * u * exp((-u * u) / (2 * S3 * S3))) / (S3 ** 3 * rt), q: (q) => { const a = 1 / (2 * S3); return (q * q * exp((-q * q) / (2 * a * a))) / (a ** 3 * rt); }, s: 1.5 } };
const PT = { e: [115.767, 'km/s', '전자'], p: [63.05, 'm/s', '양성자'], d: [0.10546, '×10^{−9} m/s', '먼지'] };
const cdf = (f, a, b, n = 1200) => { const c = [0]; for (let i = 0; i < n; i++) c.push(c[i] + f(a + ((b - a) * (i + 0.5)) / n)); return (u) => { const t = u * c[n]; let lo = 0, hi = n; while (hi - lo > 1) { const m = (lo + hi) >> 1; if (c[m] > t) hi = m; else lo = m; } return a + ((b - a) * (lo + (t - c[lo]) / (c[hi] - c[lo] || 1))) / n; }; };
// 대칭 삼중대각 행렬(비대각 성분이 모두 e)의 아래쪽 고윳값 m개: 스텀 수열로 값을, 양쪽 점화식을 이어 벡터를 구한다
export const lowTri = (d, e, m) => { const n = d.length, e2 = e * e, cnt = (x) => { let c = 0, q = 1; for (let i = 0; i < n; i++) { q = d[i] - x - (i ? e2 / q : 0); if (q === 0) q = 1e-300; if (q < 0) c++; } return c; }; let lo = Infinity, hi = -Infinity; for (const v of d) { lo = min(lo, v); hi = max(hi, v); } lo -= 2 * abs(e); hi += 2 * abs(e); const O = []; for (let k = 0; k < m; k++) { let a = lo, b = hi; for (let i = 0; i < 64; i++) { const c = (a + b) / 2; if (cnt(c) > k) b = c; else a = c; } const E = (a + b) / 2, P = new Float64Array(n), Q = new Float64Array(n); P[0] = d[0] - E; for (let i = 1; i < n; i++) P[i] = d[i] - E - e2 / (P[i - 1] || 1e-300); Q[n - 1] = d[n - 1] - E; for (let i = n - 2; i >= 0; i--) Q[i] = d[i] - E - e2 / (Q[i + 1] || 1e-300); let j = 0, g = Infinity; for (let i = 0; i < n; i++) { const q = abs(P[i] + Q[i] - d[i] + E); if (q < g) { g = q; j = i; } } const v = new Float64Array(n); v[j] = 1; for (let i = j - 1; i >= 0; i--) v[i] = (-e / P[i]) * v[i + 1]; for (let i = j + 1; i < n; i++) v[i] = (-e / Q[i]) * v[i - 1]; for (const w of O) if (abs(w.E - E) < 1e-6) { let s = 0; for (let i = 0; i < n; i++) s += v[i] * w.v[i]; for (let i = 0; i < n; i++) v[i] -= s * w.v[i]; } let s = 0; for (const x of v) s += x * x; s = 1 / sqrt(s); let f = 0; while (f < n - 1 && abs(v[f]) * s < 0.02) f++; if (v[f] < 0) s = -s; for (let i = 0; i < n; i++) v[i] *= s; O.push({ E, v }); } return O; };
const NW = 319, WX = 4, DXW = WX / (NW + 1), xw = (i) => -WX / 2 + (i + 1) * DXW, VT = 3;
export const well = { b: (x) => (abs(x) < 0.8 ? 0 : VT), h: (x) => min(VT, 1.17 * x * x), d: (x) => (abs(x) > 1.25 ? VT : abs(x) < 0.16 ? 1.5 : 0), t: (x) => (x < -1.3 ? VT : min(VT, 1.1 * (x + 1.3))), s: (x) => (abs(x) > 1.6 ? VT : x < -0.1 ? 0 : 0.7) };
export const levels = (V, m = 7) => lowTri(V.map((v) => v + (2 * K0) / DXW ** 2), -K0 / DXW ** 2, m).map((q) => ({ E: q.E, v: q.v.map((z) => z / sqrt(DXW)) }));
// 두 상태계의 회전: M' = Ω × M − 완화
export const blochStep = (M, W, T1, T2, h) => { const w = hypot(...W), a = w * h; let [x, y, z] = M; if (w > 0) { const [u, v, n] = W.map((q) => q / w), c = cos(a), s = sin(a), d = (u * x + v * y + n * z) * (1 - c); [x, y, z] = [x * c + (v * z - n * y) * s + u * d, y * c + (n * x - u * z) * s + v * d, z * c + (u * y - v * x) * s + n * d]; } const e = exp(-h / T2), f = exp(-h / T1); return [x * e, y * e, 1 + (z - 1) * f]; };
export const sgP = (a, b, k) => { const c2 = (t) => cos((t * DEG) / 2) ** 2; return k === 'u' ? c2(b - a) : k === 'c' ? c2(b) : c2(a) * c2(b - a) + (1 - c2(a)) * (1 - c2(b - a)); };
const phi = (n, x) => sqrt(2) * sin(n * PI * x);
export const pair = (k, a, b, x, y) => { const p = phi(a, x) * phi(b, y), q = phi(b, x) * phi(a, y); return k === 'c' ? (p * p + q * q) / 2 : a === b ? (k === 'b' ? p * p : 0) : (k === 'b' ? (p + q) ** 2 : (p - q) ** 2) / 2; };
export const sep = (k, a, b, n = 200) => { const P = new Float64Array(n); let m = 0; for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { const v = pair(k, a, b, (i + 0.5) / n, (j + 0.5) / n) / n / n, d = abs(i - j); P[d] += v; m += v * ((i - j) / n) ** 2; } return { P, r: sqrt(m) }; };
const KN = { c: '구별되는 입자', b: '보손', f: '페르미온' };
const L0 = [
{ id: 'uncertainty', t: '불확정성 원리', en: 'uncertainty principle', lv: 2, ib: [],
  s: '똑같이 준비한 입자를 여러 번 측정해 위치와 속도의 분포를 만들고, 한쪽을 좁히면 다른 쪽이 넓어지는 관계의 하한을 확인한다.',
  sim: { ar: [1.3, 0.5], re: true, p: { d: ['위치의 퍼짐 Δx', 'nm', 0.05, 0.5, 0.01, 0.15, { d: 2 }], k: ['파동함수의 모양', { g: '가우스', b: '상자 속 바닥상태', n: '봉우리 두 개' }, 'g'], m: ['입자', { e: '전자', p: '양성자', d: '먼지 10^{−15} kg' }, 'e'] }, pre: [['원자 크기의 전자', { d: 0.05, k: 'g', m: 'e' }], ['넓게 퍼진 전자', { d: 0.4, k: 'g', m: 'e' }], ['최솟값이 아닌 상태', { d: 0.15, k: 'n', m: 'e' }], ['먼지', { d: 0.15, k: 'g', m: 'd' }]],
    init: (p) => { const S = SHP[p.k]; return { r: new RNG(4), n: 0, X: new Float64Array(80), Q: new Float64Array(80), a: 0, b: 0, cx: cdf(S.x, -7, 7), cq: cdf(S.q, -12, 12) }; },
    step(s, p, dt, api) { const m = s.n < 60 ? 1 : 24; for (let i = 0; i < m; i++) { const x = s.cx(s.r.u()) * p.d, q = s.cq(s.r.u()) / p.d; s.a += x * x; s.b += q * q; const i1 = floor(((x + 1.6) / 3.2) * 80), i2 = floor(((q + 21.6) / 43.2) * 80); if (i1 >= 0 && i1 < 80) s.X[i1]++; if (i2 >= 0 && i2 < 80) s.Q[i2]++; s.n++; } if (s.n > 40000) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [1, 1], 16) : g.cols(g.R, [1, 1], 30), S = SHP[p.k], [c, u] = PT[p.m], pk = (f) => { let m = 0; for (let i = 0; i <= 400; i++) m = max(m, f(-6 + i * 0.03)); return m; }, D = (r, lim, H, f, dx, xl, yl, c1, sd) => { const top = (pk(f) / dx) * 1.2, V = g.plot(r, { x: [-lim, lim], y: [0, top], xl, yl, noy: true }), w = (2 * lim) / 80; if (s.n) for (let i = 0; i < 80; i++) { const h = H[i] / s.n / w; if (h) g.re(V.X(-lim + i * w) + 0.6, V.Y(min(h, top)), V.sx * w - 1.2, V.Y(0) - V.Y(min(h, top)), c1 + '/45'); } V.fn((x) => f(x / dx) / dx, c1, 2.4); const y = top * 0.93; V.cv([[-sd, y], [sd, y]], 'ink', 2); for (const q of [-sd, sd]) V.cv([[q, y - top * 0.03], [q, y + top * 0.03]], 'ink', 2); };
      D(A, 1.6, s.X, S.x, p.d, '위치 (nm)', '위치를 측정한 결과의 분포', 's1', p.d); D(B, 21.6 * c, s.Q, S.q, c / p.d, `속도 (${u.replace('×', '')})`, '속도를 측정한 결과의 분포', 's2', (S.s * c) / p.d);
    },
    read(s, p) { const S = SHP[p.k], [c, u] = PT[p.m]; return [['위치의 퍼짐 Δx', fx(p.d, 2) + ' nm'], ['속도의 퍼짐 Δv', `${sig((S.s * c) / p.d, 3)} ${u}`], ['Δx·Δp', fx(S.s, 3) + ' ħ (하한 0.5 ħ)'], [`측정 ${s.n}번씩에서 얻은 값`, s.n > 1 ? fx(sqrt((s.a / s.n) * (s.b / s.n)), 3) + ' ħ' : '–']]; } },
  q: [['측정 장치를 완벽하게 만들면 위치와 운동량을 동시에 정확히 알 수 있는가?', '없다. 불확정성은 장치의 오차가 아니라 상태의 성질이다. 위치가 좁게 정해진 파동은 여러 파장이 섞여 있어야 하므로 운동량이 하나로 정해져 있지 않다.'], ['먼지처럼 무거운 물체에서 불확정성을 느끼지 못하는 이유는 원리가 적용되지 않기 때문인가?', '적용된다. 다만 속도의 퍼짐이 $\\hbar/2m\\Delta x$로 질량에 반비례해, 먼지에서는 초속 $10^{-10}$ m 수준으로 측정할 수 없을 만큼 작다.']],
  x: R`## 직관
짧은 박수 소리의 음높이를 말하기는 어렵다. 음높이를 정하려면 소리가 여러 번 진동할 만큼 길어야 한다. 물질파도 같다. 한곳에 모인 파동은 파장이 정해지지 않고, 파장이 뚜렷한 파동은 넓게 퍼져 있다.
## 무엇이 퍼져 있는가
똑같은 상태로 준비한 입자를 많이 모아 절반은 위치를, 절반은 운동량을 잰다. 결과의 표준편차가 $\Delta x$와 $\Delta p$다. 어떤 상태에서도
$$\Delta x\,\Delta p\ge\frac\hbar2$$
이다.
## 유도
평균이 0인 상태에서 $f=x\psi$, $g=\hat p\psi$로 두면 $\Delta x^2=\langle f|f\rangle$, $\Delta p^2=\langle g|g\rangle$이다. 코시–슈바르츠 부등식에서
$$\Delta x^2\Delta p^2\ge|\langle f|g\rangle|^2\ge\left(\frac{\langle f|g\rangle-\langle g|f\rangle}{2i}\right)^2$$
이고, 오른쪽의 괄호는 $\langle x\hat p-\hat px\rangle/2i=\hbar/2$이다. 여기서 $x\hat p-\hat px=i\hbar$를 썼다. 등호는 $g$가 $f$의 순허수 배일 때, 곧 가우스 파동에서만 성립한다.
## 원자의 크기
전자를 반지름 $r$ 안에 가두면 운동량이 $\hbar/r$ 정도가 된다. 전체 에너지
$$E(r)\approx\frac{\hbar^2}{2mr^2}-\frac{ke^2}r$$
의 최솟값은 $r=\hbar^2/mke^2=0.053$ nm에 있다. 전자가 원자핵으로 떨어지지 않는 것은, 가까이 갈수록 가두는 데 드는 운동 에너지가 더 빨리 커지기 때문이다.
## 자주 하는 오해
- 위치를 재는 행위가 입자를 건드려서 생기는 오차가 아니다. 측정으로 생기는 교란에는 별도의 부등식이 있다.
- 한 입자를 한 번 잴 때의 정밀도에 대한 말이 아니다. 같은 상태를 여러 번 잰 분포에 대한 말이다.`,
  lim: '한 방향의 운동만 다루고 상대론을 무시했다. 막대는 이론 분포에서 무작위로 뽑은 모의 측정이다. 에너지와 시간의 관계 $\\Delta E\\Delta t\\gtrsim\\hbar/2$는 시간이 연산자가 아니어서 뜻과 유도가 다르다.', next: ['wave-packet', 'quantum-well', 'tunneling'],
  terms: [['불확정성 원리', 'uncertainty principle', '위치와 운동량의 표준편차를 곱한 값에 하한이 있다는 원리.'], ['표준편차', 'standard deviation', '측정값이 평균에서 퍼진 정도.'], ['바닥상태', 'ground state', '에너지가 가장 낮은 상태.']],
  how: '검은 막대는 표준편차의 범위다. 상자 속 바닥상태는 0.568ħ, 봉우리 두 개인 상태(진동자의 첫 들뜬 상태)는 1.5ħ이다.' },

{ id: 'quantum-well', t: '퍼텐셜 우물 직접 만들기', en: 'quantum well', lv: 3, ib: [],
  s: '퍼텐셜을 손으로 그려 바꾸면서 허용되는 에너지와 파동함수가 어떻게 달라지는지 보고, 두 상태를 겹쳐 전자가 출렁이는 주기를 구한다.',
  sim: { ar: [1.36, 0.58], re: ['k'], pan: 'pan-y', hint: '그래프를 옆으로 문질러 퍼텐셜을 그려 보세요', p: { k: ['처음 모양', { b: '상자', h: '포물선', d: '이중 우물', t: '기울어진 우물', s: '계단' }, 'b'], n: ['고른 상태 n', '', 1, 6, 1, 1], v: ['그리는 양', { w: '파동함수 ψ', d: '확률 밀도 |ψ|²' }, 'w'] }, pre: [['상자', { k: 'b', n: 1 }], ['포물선: 등간격', { k: 'h', n: 1 }], ['이중 우물: 갈라진 준위', { k: 'd', n: 1 }], ['계단', { k: 's', n: 3 }]],
    init: (p) => { const V = range(NW, (i) => well[p.k](xw(i))); return { V, L: levels(V), u: 0, e: false }; }, step(s, p, dt) { s.u += dt; },
    geo: (g) => (g.nar ? g.rows(g.R, [0.64, 0.36], 14) : g.cols(g.R, [0.62, 0.38], 28)), main(g, A, quiet) { return g[quiet ? 'view' : 'plot'](A, { x: [-2, 2], y: [-0.12, 3.15], xl: '위치 (nm)', yl: '에너지 (eV)' }); },
    draw(g, s, p) {
      const [A, B] = this.geo(g), V = this.main(g, A), P = range(NW, (i) => [xw(i), s.V[i]]), n = p.n - 1; s.fr = V; V.cl(() => g.pl([[V.X(-2), V.Y(-1)], [V.X(-2), V.Y(VT)], ...P.map(([x, y]) => [V.X(x), V.Y(y)]), [V.X(2), V.Y(VT)], [V.X(2), V.Y(-1)]], null, 0, { fill: 'grid', close: true })); V.cv(P, 'ink', 2.4); s.L.forEach((q, i) => { if (q.E > VT || i > 6) return; const on = i === n, k = p.v === 'w' ? 0.2 : 0.13; V.cv([[-2, q.E], [2, q.E]], on ? 's2' : 'sub/70', on ? 1.6 : 1, on ? null : [3, 4]); if (on || q.E < 3) V.cv(range(NW, (j) => [xw(j), q.E + k * (p.v === 'w' ? q.v[j] : q.v[j] ** 2)]), on ? 's2' : 's1/55', on ? 2.8 : 1.4); });
      const a = s.L[n], b = s.L[n + 1], w = b.E - a.E, ph = s.u * 2.2, W = g.plot(B, { x: [-2, 2], y: [0, 3.2], xl: '위치 (nm)', yl: `n = ${p.n}, ${p.n + 1}을 겹친 상태의 |Ψ|²`, noy: true }), D = range(NW, (j) => [xw(j), (a.v[j] ** 2 + b.v[j] ** 2) / 2 + a.v[j] * b.v[j] * cos(ph)]); W.cv([[-2, 0], ...D, [2, 0]], 's3', 2.4, null, 's3/25'); let m = 0; for (const [x, y] of D) m += x * y * DXW; W.vl(m, 's2', '평균 위치');
    },
    read(s, p) { const n = p.n - 1, a = s.L[n], b = s.L[n + 1]; let m = 0, q = 0, nd = 0, l = 0; for (let i = 0; i < NW; i++) { const d = a.v[i] ** 2 * DXW; m += d * xw(i); q += d * xw(i) ** 2; if (abs(a.v[i]) > 0.02) { const t = a.v[i] > 0 ? 1 : -1; if (l && t !== l) nd++; l = t; } } return [[`E_${p.n}`, fx(a.E, 3) + ' eV', a.E > VT ? 'warn' : null], ['마디의 수', String(nd)], ['위치의 퍼짐 Δx', fx(sqrt(max(0, q - m * m)), 3) + ' nm'], [`출렁이는 주기 h/(E_${p.n + 1}−E_${p.n})`, b.E - a.E > 1e-7 ? sig(4.135667 / (b.E - a.E), 3) + ' fs' : '∞']]; },
    drag(s, p, x, y, ph, g, api) { const V = s.fr; if (!V || (ph === 0 && !V.in(x, y, 4))) return false; const X = clamp(V.ix(x), -2, 2), Y = clamp(V.iy(y), 0, VT); if (ph === 0) s.pr = [X, Y]; const [X0, Y0] = s.pr, m = max(1, round(abs(X - X0) / 0.02)); for (let k = 0; k <= m; k++) { const cx = X0 + ((X - X0) * k) / m, cy = Y0 + ((Y - Y0) * k) / m; for (let i = 0; i < NW; i++) { const d = abs(xw(i) - cx); if (d < 0.13) s.V[i] += (cy - s.V[i]) * (1 - (d / 0.13) ** 2) ** 2 * (m > 3 ? 0.6 : 0.45); } } s.pr = [X, Y]; s.L = levels(s.V); s.e = true; } },
  q: [['우물의 폭을 넓히면 에너지 준위 사이의 간격은 넓어지는가, 좁아지는가?', '좁아진다. 같은 마디 수의 파동이 더 긴 파장을 가질 수 있으므로 운동 에너지가 줄어든다. 상자에서는 $E_n\\propto n^2/L^2$이다.'], ['똑같은 우물 두 개를 얇은 벽으로 나누어 놓으면 바닥 에너지는 하나인가, 둘인가?', '둘로 갈라진다. 두 우물의 파동이 같은 부호로 이어진 상태가 조금 낮고 반대 부호로 이어진 상태가 조금 높다. 그 차이가 터널링하는 빠르기를 정한다. 분자의 결합과 반결합 오비탈이 같은 원리다.']],
  x: R`## 직관
기타 줄의 양 끝을 고정하면 정해진 파장의 진동만 살아남는다. 전자의 물질파도 가두면 정해진 모양만 허용되고, 모양마다 에너지가 하나씩 정해진다.
## 방정식
$$-\frac{\hbar^2}{2m}\frac{d^2\psi}{dx^2}+V(x)\psi=E\psi$$
다시 쓰면 $\psi''=\dfrac{2m}{\hbar^2}(V-E)\psi$이다.
- $E>V$인 곳: 곡선이 축 쪽으로 휘어 물결친다. $E-V$가 클수록 파장이 짧다.
- $E<V$인 곳: 축에서 멀어지는 쪽으로 휘어 지수 함수처럼 줄거나 는다. 고전 입자가 갈 수 없는 곳에도 확률이 스며든다.

양쪽 멀리에서 $\psi\to0$이 되는 $E$는 띄엄띄엄하게만 있다. 이것이 양자화의 이유다.
## 풀 수 있는 두 경우
| 우물 | 에너지 | 간격 |
|---|---|---|
| 무한히 깊은 상자(폭 $L$) | $n^2\pi^2\hbar^2/2mL^2$ | 위로 갈수록 넓다 |
| 포물선 $\frac12m\omega^2x^2$ | $(n-\frac12)\hbar\omega$ | 모두 같다 |

## 마디
$n$번째 상태에는 마디가 $n-1$개 있다. 마디가 늘면 파동이 더 급하게 휘므로 에너지가 높다. 퍼텐셜을 어떻게 그려도 이 순서는 바뀌지 않는다.
## 시간에 따른 변화
에너지가 정해진 상태의 확률 밀도는 변하지 않는다. 두 상태를 겹치면
$$|\Psi|^2=\tfrac12\psi_a^2+\tfrac12\psi_b^2+\psi_a\psi_b\cos\frac{(E_b-E_a)t}\hbar$$
가 되어 주기 $h/(E_b-E_a)$로 출렁인다. 원자가 내보내는 빛의 진동수도 이 진동수다.
## 응용
반도체 층을 나노미터 두께로 쌓으면 실제로 원하는 모양의 우물을 만들 수 있다. 레이저 다이오드와 양자점 표시 장치의 색은 우물의 크기로 정한다.`,
  lim: '한 방향의 운동이고 양 끝(±2 nm)에는 무한히 높은 벽이 있다. 전자의 질량은 진공에서의 값이다. 반도체 안에서는 유효 질량이 훨씬 작아 간격이 넓다. 3 eV보다 높은 상태는 바깥벽에 갇힌 상태여서 표시하지 않는다.', next: ['tunneling', 'band-formation', 'identical'],
  terms: [['고유 상태', 'eigenstate', '에너지가 하나로 정해진 상태.'], ['마디', 'node', '파동함수가 0을 지나며 부호가 바뀌는 점.'], ['양자화', 'quantization', '허용되는 값이 띄엄띄엄한 것.'], ['이중 우물', 'double well', '벽을 사이에 둔 두 우물. 터널링으로 준위가 갈라진다.']],
  how: '위치를 0.0125 nm 간격으로 나누어 슈뢰딩거 방정식을 행렬의 고윳값 문제로 바꾸고, 낮은 고윳값 7개를 구한다. 그릴 때마다 다시 계산한다.' },

{ id: 'bloch', t: '블로흐 구와 라비 진동, 스핀 메아리', en: 'Bloch sphere and Rabi oscillation', lv: 3, ib: [],
  s: '두 상태 양자계를 구면 위의 화살표로 나타내어 전자기파로 돌리고, 어긋난 스핀들을 되돌려 메아리를 만드는 과정을 본다.',
  sim: { ar: [1.36, 0.58], re: ['k', 'O', 'D', 'T', 't', 'w'], pan: 'pan-y', hint: '구를 옆으로 끌어 돌려 보세요', p: { k: ['실험', { r: '라비 진동', e: '스핀 메아리' }, 'r'], O: ['구동 세기 Ω/2π', 'MHz', 0.1, 2, 0.05, 0.5, { if: (p) => p.k === 'r' }], D: ['진동수의 어긋남 Δ/2π', 'MHz', -2, 2, 0.05, 0, { if: (p) => p.k === 'r' }], T: ['결맞음 시간 T_2', 'µs', 2, 100, 1, 100], t: ['기다리는 시간 τ', 'µs', 1, 5, 0.25, 3, { if: (p) => p.k === 'e' }], w: ['스핀마다의 진동수 차이', 'MHz', 0.05, 0.5, 0.01, 0.2, { if: (p) => p.k === 'e' }] }, pre: [['공명', { k: 'r', O: 0.5, D: 0, T: 100 }], ['어긋난 진동수', { k: 'r', O: 0.5, D: 0.5, T: 100 }], ['결맞음을 잃음', { k: 'r', O: 0.5, D: 0, T: 4 }], ['스핀 메아리', { k: 'e', t: 3, w: 0.2, T: 100 }]],
    init(p) { const s = { y: -0.75, H: [], u: 0 }; if (p.k === 'r') s.M = [0, 0, 1]; else { const n = 31; s.S = range(n, (i) => { const q = (i + 0.5) / n, z = p.w * tan(PI * (q - 0.5) * 0.93) * 0.35; return { d: clamp(z, -3 * p.w, 3 * p.w), M: [0, 0, 1], c: i === 15 ? 's2' : i < 15 ? 's1' : 's3' }; }); s.ph = 0; } return s; },
    step(s, p, dt, api) {
      if (p.k === 'r') { const h = (dt * 1) / 4; for (let i = 0; i < 4; i++) { s.M = blochStep(s.M, [TAU * p.O, 0, TAU * p.D], p.T, p.T, h); s.u += h; } s.H.push([s.u, (1 - s.M[2]) / 2, ...s.M]); if (s.u > 8) api.stop(); return; }
      // 메아리: 0.4 µs 동안 π/2 펄스, 기다림 τ, 0.8 µs 동안 π 펄스, 기다림
      const a = 0.4, b = 0.8, T1 = a + p.t, T2 = T1 + b, h = (dt * 1.1) / 6; for (let i = 0; i < 6; i++) { const t = s.u, on = t < a ? [TAU / 4 / a, 0] : t >= T1 && t < T2 ? [0, PI / b] : [0, 0], pulse = on[0] || on[1]; for (const q of s.S) q.M = blochStep(q.M, [on[0], on[1], pulse ? 0 : TAU * q.d], 1e9, p.T, h); s.u += h; } let x = 0, y = 0; for (const q of s.S) { x += q.M[0]; y += q.M[1]; } s.H.push([s.u, hypot(x, y) / s.S.length]); if (s.u > T2 + p.t * 1.7) api.stop();
    },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.52, 0.48], 14) : g.cols(g.R, [0.46, 0.54], 28), r = min(A.w, A.h) * 0.4, X = A.x + A.w / 2, Y = A.y + A.h / 2, C = cam(s.y, 0.32), P = (v, k = 1) => { const [a, b, d] = C(v[0] * k, v[1] * k, v[2] * k); return [X + r * a, Y - r * b, d]; }, ring = (f, c) => { const F = [], K = []; for (let i = 0; i <= 72; i++) { const q = P(f((i * TAU) / 72)); (q[2] > 0 ? K : F).push(q); (q[2] > 0 ? F : K).push([NaN, NaN]); } g.pl(K, c + '/35', 1, { dash: [3, 4] }); g.pl(F, c, 1.2); }; g.ci(X, Y, r, 'grid/35', 'line', 1.4); ring((t) => [cos(t), sin(t), 0], 'sub'); ring((t) => [cos(t), 0, sin(t)], 'line'); for (const [v, n] of [[[0, 0, 1], '|0⟩'], [[0, 0, -1], '|1⟩'], [[1, 0, 0], 'x'], [[0, 1, 0], 'y']]) { const a = P(v), b = P(v, 1.15); g.ln(X, Y, a[0], a[1], 'sub/55', 1, [3, 4]); g.tx(n, b[0], b[1], 'ink', 13, 'center', 'middle', 600); }
      if (p.k === 'r') { g.pl(s.H.slice(-420).map((h) => P(h.slice(2))), 's2', 1.8); const q = P(s.M); g.ar(X, Y, q[0], q[1], 's1', 4); const w = hypot(p.O, p.D), ax = P([p.O / w, 0, p.D / w], 1.0); g.ln(X, Y, ax[0], ax[1], 's7', 2, [5, 4]); g.tx('회전축', ax[0], ax[1] + 14, 'ink', 11.5, 'center', 'middle', 500, true); const [U, L] = g.rows(B, [0.55, 0.45], 14), V = g.plot(U, { x: [0, 8], y: [0, 1.05], xl: '시간 (µs)', yl: '|1⟩일 확률' }); V.cv(s.H.map((h) => [h[0], h[1]]), 's1', 2.4); const W = g.plot(L, { x: [-2, 2], y: [0, 1.05], xl: '진동수의 어긋남 (MHz)', yl: '최대 확률', ny: 2 }); W.fn((d) => (p.O * p.O) / (p.O * p.O + d * d), 's7', 2.2); W.dot(p.D, (p.O * p.O) / (p.O * p.O + p.D * p.D), 's7', 5.5); return; }
      for (const q of s.S) { const a = P(q.M); g.ln(X, Y, a[0], a[1], q.c + '/70', 1.6); g.ci(a[0], a[1], 3, q.c); } let m = [0, 0, 0]; for (const q of s.S) m = m.map((v, i) => v + q.M[i] / s.S.length); const e = P(m); g.ar(X, Y, e[0], e[1], 'ink', 4.5); const a = 0.4, T1 = a + p.t, T2 = T1 + 0.8, V = g.plot(B, { x: [0, T2 + p.t * 1.7], y: [0, 1.15], xl: '시간 (µs)', yl: '합쳐진 신호의 크기' }); for (const [t0, t1, n] of [[0, a, 'π/2'], [T1, T2, 'π']]) { g.re(V.X(t0), V.b.y, V.X(t1) - V.X(t0), V.b.h, 's4/30'); g.tx(n, (V.X(t0) + V.X(t1)) / 2 + (t0 ? 0 : 4), V.b.y + 9, 'ink', 12, 'center', 'middle', 600); } V.fn((t) => exp(-t / p.T), 'sub', 1.4, [5, 4]); V.vl(T2 + p.t, 's2', '메아리'); V.cv(s.H, 's1', 2.6);
    },
    read(s, p) { if (p.k === 'r') { const w = hypot(p.O, p.D); return [['유효 라비 진동수', fx(w, 2) + ' MHz'], ['π 펄스의 길이', fx(1 / (2 * w), 2) + ' µs'], ['|1⟩일 확률', fx((1 - s.M[2]) / 2, 3)], ['화살표의 길이', fx(hypot(...s.M), 3)]]; } const T2 = 1.2 + p.t, q = s.H.filter((h) => h[0] > T2 + p.t * 0.6), m = q.length ? max(...q.map((h) => h[1])) : null; return [['지금의 신호', s.H.length ? fx(s.H.at(-1)[1], 3) : '0'], ['메아리가 생길 시각', fx(T2 + p.t, 2) + ' µs'], ['메아리의 크기', m == null ? '–' : fx(m, 3)], ['T_2만으로 줄어든 값', fx(exp(-(T2 + p.t) / p.T), 3)]]; },
    drag(s, p, x, y, ph) { if (ph === 0) { s.px = x; return; } s.y += (x - s.px) * 0.01; s.px = x; } },
  q: [['공명 진동수에서 조금 벗어난 전자기파를 오래 비추면 결국 |1⟩로 완전히 옮길 수 있는가?', '없다. 회전축이 기울어져 화살표가 아래 끝까지 가지 못한다. 최대 확률은 $\\Omega^2/(\\Omega^2+\\Delta^2)$이다.'], ['스핀들이 저마다 다른 속도로 돌아 신호가 사라졌다. 이 신호는 영영 잃어버린 것인가?', '아니다. 180° 펄스로 뒤집으면 앞서가던 스핀이 뒤처진 위치에 놓여, 같은 시간이 지난 뒤 모두 다시 모인다. 되돌릴 수 없는 것은 시간에 따라 무작위로 변하는 잡음 때문에 잃은 부분뿐이다.']],
  x: R`## 직관
운동장에서 여러 사람이 저마다 다른 속도로 출발했다고 하자. 일정한 시간이 지난 뒤 모두 뒤로 돌아 같은 속도로 달리면 동시에 출발선에 도착한다. 스핀 메아리가 바로 이것이다.
## 블로흐 구
두 상태계의 순수 상태는
$$|\psi\rangle=\cos\frac\theta2|0\rangle+e^{i\phi}\sin\frac\theta2|1\rangle$$
로 쓸 수 있다. $\theta$와 $\phi$를 구면 위의 각으로 삼으면 모든 상태가 점 하나에 대응한다. $|1\rangle$일 확률은 $(1-z)/2$다. 섞인 상태는 구의 안쪽에 있다.
## 회전
전자기파의 진동수로 함께 도는 좌표계에서 해밀토니안은
$$H=\frac\hbar2(\Omega\sigma_x+\Delta\sigma_z)$$
이고, 화살표는 축 $(\Omega,0,\Delta)$ 둘레를 진동수 $\Omega_{\text{유효}}=\sqrt{\Omega^2+\Delta^2}$로 돈다.
$$\frac{d\boldsymbol M}{dt}=\boldsymbol\Omega_{\text{유효}}\times\boldsymbol M$$
처음에 $|0\rangle$이면
$$P_1(t)=\frac{\Omega^2}{\Omega^2+\Delta^2}\sin^2\frac{\Omega_{\text{유효}}t}2$$
이다.
## 결맞음을 잃는 두 가지 방식
- 되돌릴 수 있는 것: 자리마다 자기장이 달라 회전 속도가 다르다. 신호는 $T_2^*$ 만에 사라지지만 메아리로 되살아난다.
- 되돌릴 수 없는 것: 주변의 무작위 요동. $T_2$로 나타내며 메아리의 크기도 $e^{-t/T_2}$로 줄어든다. 더 깊은 이유는 [[decoherence|환경과의 얽힘]]에서 다룬다.

## 응용
자기 공명 영상(MRI)은 물의 수소 핵 스핀이 만드는 메아리로 조직을 구별한다. 원자시계와 양자 컴퓨터의 게이트는 라비 진동의 시간을 정확히 끊어 만든다.`,
  lim: '회전하는 좌표계에서 빠르게 진동하는 항을 버린 근사(회전파 근사)를 썼다. 라비 진동에서는 $T_1=T_2$로 두었고, 메아리에서는 에너지 완화를 무시했다. 펄스가 켜진 동안의 어긋남도 무시했다.', next: ['decoherence', 'landau-zener', 'stern-gerlach'],
  terms: [['블로흐 구', 'Bloch sphere', '두 상태계의 상태를 점으로 나타내는 구.'], ['라비 진동', 'Rabi oscillation', '공명하는 전자기파 아래에서 두 상태 사이를 오가는 진동.'], ['π 펄스', 'pi pulse', '상태를 정확히 180° 돌리는 길이의 전자기파.'], ['결맞음 시간', 'coherence time', '겹침 상태의 위상 관계가 유지되는 시간. T₂로 쓴다.']],
  how: '메아리 실험에서는 진동수가 조금씩 다른 스핀 31개를 함께 계산한다. 파란색은 느린 스핀, 초록색은 빠른 스핀이고 굵은 화살표가 평균이다. 1초는 약 1 µs이다.' },

{ id: 'stern-gerlach', t: '슈테른–게를라흐 장치 이어 붙이기', en: 'Stern–Gerlach experiment', lv: 3, ib: [],
  s: '스핀을 재는 장치 세 개를 이어 붙여, 중간의 측정이 앞의 정보를 지우는 것과 측정하지 않고 합치면 지워지지 않는 것을 원자를 하나씩 세어 확인한다.',
  sim: { ar: [1.2, 0.54], re: true, p: { a: ['두 번째 장치의 각도', '°', 0, 180, 5, 90], b: ['세 번째 장치의 각도', '°', 0, 180, 5, 0], k: ['두 번째 장치 뒤에서', { u: '위쪽 빔만 통과', m: '둘 다 통과, 어느 쪽인지 기록', c: '둘 다 통과, 기록 없이 합침' }, 'u'] }, pre: [['정보가 지워짐', { a: 90, b: 0, k: 'u' }], ['기록하면', { a: 90, b: 0, k: 'm' }], ['기록하지 않으면', { a: 90, b: 0, k: 'c' }], ['조금씩 기울이기', { a: 45, b: 90, k: 'u' }]], init: () => ({ r: new RNG(8), A: [], n: [0, 0], w: 0, tot: 0, lost: 0 }),
    step(s, p, dt) { s.w += dt; const fast = s.t > 6; while (s.w > 0.09) { s.w -= 0.09; const u = () => s.r.u(), c2 = (t) => cos((t * DEG) / 2) ** 2, m1 = u() < 0.5, m2 = u() < c2(p.a); let m3 = null; if (m1) { if (p.k === 'c') m3 = u() < c2(p.b); else if (p.k === 'm' || m2) m3 = u() < (m2 ? c2(p.b - p.a) : 1 - c2(p.b - p.a)); } s.A.push({ x: 0, m1, m2, m3, j: (s.r.u() - 0.5) * 2 }); s.tot++; if (fast) for (let i = 0; i < 6; i++) if (u() < 0.5) { const q = u() < c2(p.a), z = p.k === 'c' ? u() < c2(p.b) : p.k === 'm' || q ? u() < (q ? c2(p.b - p.a) : 1 - c2(p.b - p.a)) : null; if (z != null) s.n[z ? 0 : 1]++; } } for (const a of s.A) a.x += dt * 0.34; s.A = s.A.filter((a) => { if (a.x < 1) return true; if (a.m3 != null) s.n[a.m3 ? 0 : 1]++; return false; }); if (s.n[0] + s.n[1] > 4e5) s.n = s.n.map((v) => round(v / 2)); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4], 14) : g.rows(g.R, [0.62, 0.38], 14), X = (u) => A.x + A.w * u, Y = A.y + A.h * 0.52, d = min(A.h * 0.2, 46), bx = [0.17, 0.43, 0.71], bw = A.w * 0.115, bh = min(A.h * 0.5, 120), sp = (u, a, b) => clamp((u - a) / (b - a), 0, 1), path = (q, u) => { let y = 0; y += (q.m1 ? -1 : 1) * d * sp(u, bx[0] - 0.02, bx[0] + 0.13); if (q.m1 && u > bx[1] - 0.05) { y = -d * (1 - sp(u, bx[0] + 0.13, bx[1] - 0.05)); y += (q.m2 ? -1 : 1) * d * sp(u, bx[1] - 0.02, bx[1] + 0.12) * (1 - sp(u, bx[1] + 0.13, bx[2] - 0.05)); if (u > bx[2] - 0.05) y = (q.m3 ? -1 : 1) * d * sp(u, bx[2] - 0.02, bx[2] + 0.12); } else if (q.m1) y = -d * sp(u, bx[0] - 0.02, bx[0] + 0.13) * (1 - sp(u, bx[0] + 0.13, bx[1] - 0.05)); return y; }, end = (q) => (!q.m1 ? bx[0] + 0.15 : p.k === 'u' && !q.m2 ? bx[1] + 0.14 : 1);
      const line = (q, a, b, c) => g.pl(range(60, (i) => { const u = a + ((b - a) * i) / 59; return [X(u), Y + path(q, u)]; }), c, 1.4); line({ m1: true, m2: true, m3: true }, 0.04, bx[1], 'line'); line({ m1: false }, bx[0], bx[0] + 0.15, 'line'); line({ m1: true, m2: true, m3: true }, bx[1], 0.97, 'line'); line({ m1: true, m2: false, m3: false }, bx[1], p.k === 'u' ? bx[1] + 0.14 : bx[2], 'line'); line({ m1: true, m2: true, m3: false }, bx[2] - 0.02, 0.97, 'line'); const stopR = (u, y) => g.re(X(u), Y + y - 11, 5, 22, 'ink'); stopR(bx[0] + 0.15, d); if (p.k === 'u') stopR(bx[1] + 0.14, d); if (p.k === 'm') for (const y of [-d, d]) { g.ci(X(bx[1] + 0.12), Y + y, 6, null, 's4', 2.4); }
      for (const q of s.A) { const e = end(q); if (q.x > e) continue; g.ci(X(q.x), Y + path(q, q.x) + q.j, 3, q.x < bx[0] ? 'sub' : q.x < bx[1] ? 's1' : q.x < bx[2] ? (p.k === 'c' ? 's1' : 's3') : 's2'); }
      bx.forEach((u, i) => { const x = X(u) - bw / 2, th = [0, p.a, p.b][i] * DEG; g.re(x, Y - bh / 2, bw, bh, 'stage/70', 'ink', 1.8, 6); const r = min(bw, 44) * 0.34; g.ar(X(u) - r * sin(th), Y + r * cos(th), X(u) + r * sin(th), Y - r * cos(th), ['s1', 's3', 's2'][i], 3.2); g.tx(`${[0, p.a, p.b][i]}°`, X(u), Y + bh / 2 + 13, 'ink', 12, 'center', 'middle', 600); }); g.re(A.x, Y - 14, X(0.05) - A.x, 28, 'grid', 'line', 1.2, 4); g.tx('원자', A.x + (X(0.05) - A.x) / 2, Y - 24, 'ink', 11.5, 'center'); for (const [y, t] of [[-d, '위'], [d, '아래']]) g.tx(t, X(0.985), Y + y, 'ink', 12, 'center', 'middle', 600);
      const n = s.n[0] + s.n[1], f = n ? s.n[0] / n : 0, V = g.plot(B, { x: [0, 180], y: [0, 1.05], xl: '세 번째 장치의 각도 (°)', yl: '마지막에 위로 갈 확률', xt: [[0], [45], [90], [135], [180]], ny: 3 }); V.fn((b) => sgP(p.a, b, p.k), 's2', 2.4); if (n) { const e = sqrt((max(f * (1 - f), 1e-4)) / n); V.cv([[p.b, f - 2 * e], [p.b, f + 2 * e]], 'ink', 2); V.dot(p.b, f, 'ink', 5.5, '센 결과', p.b > 120 ? 'right' : 'left'); }
    },
    read(s, p) { const n = s.n[0] + s.n[1]; return [['위로 간 원자', String(s.n[0])], ['아래로 간 원자', String(s.n[1])], ['위로 간 비율', n ? fx(s.n[0] / n, 3) : '–'], ['양자역학의 예측', fx(sgP(p.a, p.b, p.k), 3)]]; } },
  q: [['첫 장치에서 위로 간 원자만 골라 90° 돌린 장치를 지나게 한 뒤, 다시 처음 방향으로 재면 모두 위로 가는가?', '아니다. 절반은 아래로 간다. 90° 방향의 측정이 처음 방향의 정보를 지웠다. 두 방향의 스핀은 동시에 정해진 값을 가질 수 없다.'], ['두 번째 장치에서 갈라진 두 빔을 모두 통과시키면, 원자가 많아졌으니 아래로 가는 원자도 두 배가 되는가?', '어느 빔을 지났는지 기록이 남으면 그렇다. 기록 없이 합치면 아래로 가는 원자가 하나도 없다. 두 경로의 확률이 아니라 진폭이 더해져 아래쪽이 상쇄되기 때문이다.']],
  x: R`## 직관
빨간 공만 골라 크기를 잰 다음 색을 다시 보면 여전히 모두 빨갛다. 스핀은 그렇지 않다. 다른 방향을 재고 나면 처음에 골랐던 성질이 사라진다.
## 실험
1922년 슈테른과 게를라흐는 은 원자를 고르지 않은 자기장에 통과시켰다. 자석처럼 행동하는 원자가 받는 힘은
$$F_z=\mu_z\frac{\partial B_z}{\partial z}$$
이다. 방향이 제멋대로라면 넓게 퍼져야 하지만 두 줄로만 갈라졌다. 스핀 1/2인 입자의 각운동량 성분은 어느 방향으로 재도 $\pm\hbar/2$뿐이다.
## 각도와 확률
$z$축에서 $\theta$ 기울어진 방향의 위쪽 상태는
$$|\theta+\rangle=\cos\frac\theta2|z+\rangle+\sin\frac\theta2|z-\rangle$$
이다. 따라서 위로 고른 원자를 각도가 $\theta$만큼 다른 장치로 재면
$$P(+)=\cos^2\frac\theta2$$
이다. 스핀은 180° 돌려야 완전히 반대가 되고, 상태 벡터는 720° 돌려야 제자리로 온다.
## 세 가지 배열
두 번째 장치의 각도를 $a$, 세 번째를 $b$라고 하면
- 위쪽만 통과: $\cos^2\frac{b-a}2$
- 둘 다 통과하고 경로를 기록: $\cos^2\frac a2\cos^2\frac{b-a}2+\sin^2\frac a2\sin^2\frac{b-a}2$ (확률의 합)
- 기록 없이 합침: $\left(\cos\frac a2\cos\frac{b-a}2-\sin\frac a2\sin\frac{b-a}2\right)^2=\cos^2\frac b2$ (진폭의 합)

마지막 경우에는 두 번째 장치가 없는 것과 같다. 상태를 바꾸는 것은 자석이 아니라 어느 쪽으로 갔는지가 바깥에 남는 것이다.
## 이어지는 질문
원자가 미리 모든 방향의 답을 갖고 있다고 보면 안 되는가? 한 입자만으로는 배제하기 어렵지만, 얽힌 두 입자를 쓰면 실험으로 가릴 수 있다([[bell|벨 부등식]]).`,
  lim: '스핀 1/2인 원자가 이상적인 장치를 지난다고 두었다. 두 빔을 위상까지 맞춰 다시 합치는 것은 실제로 매우 어려우며, 비슷한 실험은 중성자와 원자의 간섭계로 이루어졌다. 원자의 궤적은 이해를 돕기 위한 그림이다.', next: ['bloch', 'bell', 'decoherence'],
  terms: [['스핀', 'spin', '입자가 본래 지닌 각운동량.'], ['측정', 'measurement', '여러 가능성 가운데 하나의 결과를 남기는 과정.'], ['확률 진폭', 'probability amplitude', '제곱하면 확률이 되는 복소수. 구별할 수 없는 경로에서는 진폭을 더한다.'], ['고르지 않은 자기장', 'inhomogeneous magnetic field', '위치에 따라 세기가 달라 작은 자석에 힘을 주는 자기장.']],
  how: '원자마다 난수로 결과를 정한다. 몇 초 뒤부터는 통계를 빨리 모으기 위해 화면에 보이지 않는 원자도 함께 센다. 세로 막대는 통계 오차의 두 배다.' },

{ id: 'identical', t: '똑같은 두 입자: 보손과 페르미온', en: 'identical particles', lv: 3, ib: [],
  s: '상자 속 두 입자의 위치를 함께 나타낸 확률 지도를 비교해, 힘이 없어도 보손은 모이고 페르미온은 서로를 피하는 이유를 확인한다.',
  sim: { ar: [1.36, 0.56], re: true, p: { k: ['입자의 종류', KN, 'f'], a: ['첫 상태 n_a', '', 1, 5, 1, 1], b: ['둘째 상태 n_b', '', 1, 5, 1, 2] }, pre: [['페르미온', { k: 'f', a: 1, b: 2 }], ['보손', { k: 'b', a: 1, b: 2 }], ['구별되는 입자', { k: 'c', a: 1, b: 2 }], ['같은 상태의 페르미온', { k: 'f', a: 2, b: 2 }]], init: (p) => { const n = 96, F = new Float64Array(n * n); let m = 0; for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { const v = pair(p.k, p.a, p.b, (i + 0.5) / n, (j + 0.5) / n); F[j * n + i] = v; m = max(m, v); } return { F, m, S: { c: sep('c', p.a, p.b), b: sep('b', p.a, p.b), f: sep('f', p.a, p.b) }, r: new RNG(3), D: [], near: 0, n: 0 }; },
    step(s, p, dt, api) { if (!s.m) return api.stop(); for (let i = 0; i < 60; i++) { const x = s.r.u(), y = s.r.u(); if (s.r.u() * s.m < pair(p.k, p.a, p.b, x, y)) { s.n++; if (abs(x - y) < 0.1) s.near++; s.D.push([x, y]); } } if (s.D.length > 700) s.D.splice(0, s.D.length - 700); if (s.n > 60000) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4], 14) : g.cols(g.R, [0.5, 0.5], 28), q = min(A.w - 42, A.h - 42), r = { x: A.x + (A.w - q) / 2 + 12, y: A.y + (A.h - q) / 2 - 8, w: q, h: q }; if (s.m) g.field(s.F, 96, 96, r, { map: 'seq', lo: 0, hi: s.m * 1.05 }); else { g.re(r.x, r.y, q, q, 'grid/40'); g.tx('이런 상태는 없다', r.x + q / 2, r.y + q / 2, 'ink', 14, 'center', 'middle', 700, true); } g.re(r.x, r.y, q, q, null, 'line', 1.2); g.ln(r.x, r.y + q, r.x + q, r.y, 's2/80', 1.6, [5, 4]); for (const [x, y] of s.D) g.ci(r.x + x * q, r.y + q - y * q, 1.5, 's4/80'); g.tx('입자 1의 위치', r.x + q, r.y + q + 14, 'sub', 11.5, 'right'); g.tx('입자 2의 위치', r.x, r.y - 11, 'sub', 11.5); g.tx('0', r.x, r.y + q + 14, 'sub', 11, 'center'); g.tx('두 입자가 만나는 선', r.x + q * 0.97, r.y + q * 0.12, 'ink', 11.5, 'right', 'middle', 500, true);
      const N = 200, pk = max(...['c', 'b', 'f'].map((k) => max(...s.S[k].P))) * N, V = g.plot(B, { x: [0, 1], y: [0, pk * 1.08], xl: '두 입자 사이의 거리 (상자의 폭 = 1)', yl: '거리의 분포', noy: true }); for (const [k, c] of [['c', 's6'], ['b', 's1'], ['f', 's8']]) V.cv(range(N - 1, (i) => { const j = i + 0; return [(j + (j ? 0 : 0.25)) / N, (j ? s.S[k].P[j] : 2 * s.S[k].P[0]) * N]; }), c, k === p.k ? 3.2 : 1.5, k === p.k ? null : [5, 4]); g.leg([['구별됨', 's6'], ['보손', 's1'], ['페르미온', 's8']], V.b.x + V.b.w, V.b.y - 11, 'right');
    },
    read(s, p) { const nr = (k) => { let t = 0; for (let i = 0; i < 20; i++) t += s.S[k].P[i] * (i ? 1 : 1); return t; }, S = s.S; return [['거리의 제곱 평균 제곱근', s.m ? fx(S[p.k].r, 3) + ' L' : '–'], ['구별되는 입자라면', fx(S.c.r, 3) + ' L'], ['0.1 L보다 가까울 확률', s.m ? fx(nr(p.k) * 100, 1) + '%' : '–'], ['모의 측정', s.n ? `${fx((s.near / s.n) * 100, 1)}% (${s.n}번)` : '–']]; } },
  q: [['두 페르미온 사이에 아무 힘이 없어도 서로 멀리 있을 확률이 큰가?', '그렇다. 자리를 바꾸면 파동함수의 부호가 바뀌어야 하므로, 같은 위치에서는 파동함수가 자기 자신의 음수와 같아야 한다. 그런 값은 0뿐이다. 힘이 아니라 대칭성이 만드는 효과다.'], ['두 페르미온을 모두 $n=2$ 상태에 넣을 수 있는가?', '스핀까지 같다면 넣을 수 없다. 반대칭으로 만든 파동함수가 어디에서나 0이 된다. 이것이 파울리 배타 원리이고, 원자의 껍질 구조와 물질의 단단함의 근원이다.']],
  x: R`## 직관
쌍둥이가 자리를 바꾸어 앉아도 차이를 알 수 없다면, 자리를 바꾸기 전과 뒤의 확률은 같아야 한다. 양자역학에서는 확률이 같다는 조건을 파동함수가 두 가지 방법으로만 만족할 수 있다.
## 교환 대칭
전자는 모두 완전히 똑같아 번호를 붙일 수 없다. 자리를 두 번 바꾸면 제자리이므로 한 번 바꿀 때 붙는 수는 $\pm1$이다.
$$\Psi(x_2,x_1)=\pm\Psi(x_1,x_2)$$
$+$인 입자가 보손(광자, 헬륨-4), $-$인 입자가 페르미온(전자, 양성자)이다. 스핀이 정수이면 보손, 반정수이면 페르미온이다.
## 두 입자의 파동함수
상태 $a$와 $b$에 하나씩 있으면
$$\Psi_\pm=\frac1{\sqrt2}\left[\phi_a(x_1)\phi_b(x_2)\pm\phi_b(x_1)\phi_a(x_2)\right]$$
이다. $x_1=x_2$에서 $\Psi_-=0$이고 $|\Psi_+|^2$은 구별되는 입자의 두 배다.
## 평균 거리
$$\langle(x_1-x_2)^2\rangle_\pm=\langle(x_1-x_2)^2\rangle_{\text{구별}}\mp2|\langle a|x|b\rangle|^2$$
이 차이를 교환 힘이라고 부르지만 실제 힘은 아니다. 두 입자가 멀리 떨어져 있어 파동함수가 겹치지 않으면 $\langle a|x|b\rangle=0$이 되어 구별되는 입자처럼 다룰 수 있다.
## 스핀까지 넣으면
전자의 전체 파동함수는 위치와 스핀을 함께 바꿀 때 반대칭이어야 한다. 두 스핀이 나란하면 위치 부분이 반대칭이 되어 전자들이 떨어지고 전기적 반발이 줄어든다. 원자에서 스핀이 나란한 배치가 유리한 이유(훈트 규칙)와 철의 자성이 여기서 나온다.
## 많은 입자
같은 원리가 입자가 많을 때 [[quantum-gas|축퇴압]]과 [[bec|보스–아인슈타인 응축]]을 만든다.`,
  lim: '두 입자 사이의 힘이 없고 한 방향으로만 움직인다고 두었다. 페르미온은 두 스핀이 나란한 경우다. 구별되는 입자의 지도는 어느 쪽이 상태 a에 있는지 묻지 않고 평균한 것이다.', next: ['quantum-gas', 'bec', 'white-dwarf'],
  terms: [['보손', 'boson', '자리를 바꾸어도 파동함수의 부호가 같은 입자. 스핀이 정수다.'], ['페르미온', 'fermion', '자리를 바꾸면 파동함수의 부호가 바뀌는 입자. 스핀이 반정수다.'], ['파울리 배타 원리', 'Pauli exclusion principle', '똑같은 페르미온 둘이 같은 상태에 있을 수 없다는 원리.'], ['교환 대칭', 'exchange symmetry', '똑같은 입자를 바꿀 때 파동함수가 지켜야 하는 성질.']],
  how: '색이 진할수록 두 입자를 그 위치에서 함께 발견할 확률이 크다. 노란 점은 확률에 따라 뽑은 모의 측정이다. 점선은 두 입자의 위치가 같은 곳이다.' },
];
export default L0;

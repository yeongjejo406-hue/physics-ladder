import { PI, TAU, DEG, sin, cos, sqrt, abs, hypot, min, max, clamp, rk4, range, lin, fx, sig, mod, atan2, asin, log, exp, floor, bisect } from '../core/util.js';
import { playWave } from '../core/run.js';
const R = String.raw;
// 슈바르츠실트 기하 (M = 1)
export const lightPath = (b, x0 = -26) => { const P = [[x0, b, 0]]; let r = hypot(x0, b), f0 = atan2(b, x0), y = [1 / r, sqrt(max(0, 1 / b ** 2 - (1 - 2 / r) / r ** 2))], psi = 0, lam = 0; for (let i = 0; i < 9000; i++) { const h = 0.004 + 0.012 * min(1, 1 / (y[0] * 6)); y = rk4(y, (q) => [q[1], 3 * q[0] * q[0] - q[0]], h); psi += h; if (y[0] <= 0) break; lam += h / (b * y[0] * y[0]); r = 1 / y[0]; const f = f0 - psi; P.push([r * cos(f), r * sin(f), lam]); if (y[0] > 0.5) return { P, cap: true, n: psi }; if (r > 34 && y[1] < 0) break; } return { P, cap: false, n: psi }; };
export const deflect = (b) => { if (b <= 3 * sqrt(3)) return NaN; let y = [0, 1 / b], s = 0; const h = 0.002; for (let i = 0; i < 60000; i++) { const z = rk4(y, (q) => [q[1], 3 * q[0] * q[0] - q[0]], h); if (z[0] < 0) return s + (h * y[0]) / (y[0] - z[0]) - PI; y = z; s += h; } return NaN; };
export const orbitGR = (p, e, n = 7) => { const k = (p - 3 - e * e) / (p * p), L = 1 / sqrt(k), f = (q) => [q[1], k - q[0] + 3 * q[0] * q[0]]; let y = [(1 + e) / p, 0], s = 0, tau = 0; const h = 0.01, P = [[p / (1 + e), 0, 0]], pk = [0]; while (pk.length <= n && s < 200) { const z = rk4(y, f, h); s += h; tau += h / (z[0] * z[0] * L); if (y[1] > 0 && z[1] <= 0) pk.push(s - h + (h * y[1]) / (y[1] - z[1])); y = z; if (z[0] > 0.5 || z[0] <= 0) break; P.push([cos(s) / z[0], sin(s) / z[0], tau]); } return { P, pre: pk.length > 2 ? (pk[pk.length - 1] - pk[1]) / (pk.length - 2) - TAU : NaN }; };
// 준성 근사 처프
const Ms = 4.925491e-6; // GM☉/c³ (s)
export const chirp = (m1, m2, D) => { const Mc = (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2, tc = Mc * Ms, f = (u) => (1 / PI) * (5 / (256 * u)) ** 0.375 * tc ** -0.625, ph = (u) => -2 * (u / (5 * tc)) ** 0.625, Ds = (D * 3.0856776e22) / 299792458, h = (u) => ((4 / Ds) * tc ** (5 / 3) * (PI * f(u)) ** (2 / 3)), fi = 1 / (6 ** 1.5 * PI * (m1 + m2) * Ms), ui = (5 / 256) * tc * (PI * tc * fi) ** (-8 / 3); return { Mc, f, ph, h, fi, ui }; };
export default [
{ id: 'weight-planets', t: '질량과 무게', en: 'mass and weight', lv: 1, ib: ['D.1'],
  s: '같은 공을 네 천체에서 동시에 떨어뜨려, 질량은 그대로인데 무게와 떨어지는 시간이 달라지는 것을 비교한다.',
  sim: { ar: [0.95, 0.5], re: true, p: { m: ['공의 질량', 'kg', 0.5, 10, 0.5, 2], h: ['떨어뜨리는 높이', 'm', 1, 20, 1, 10] },
    W: [['지구', 9.81, 's1'], ['달', 1.62, 's7'], ['화성', 3.71, 's2'], ['목성', 24.8, 's4']], init(p) { return { T: this.W.map((w) => sqrt((2 * p.h) / w[1])) }; }, step(s, p, dt, api) { if (s.t > s.T[1] + 0.2) api.stop(); },
    draw(g, s, p) { const C = g.cols(g.R, [1, 1, 1, 1], g.nar ? 6 : 16); this.W.forEach(([n, G, c], i) => { const r = C[i], y0 = r.y + 34, y1 = r.y + r.h - 58, d = min(0.5 * G * s.t * s.t, p.h), R0 = 6 + p.m * 0.8, cx = r.x + r.w / 2, y = y0 + ((y1 - y0 - R0) * d) / p.h; g.ln(cx, y0, cx, y1, 'grid', 2); g.re(r.x, y1, r.w, 5, c); g.tx(n, cx, r.y + 9, 'ink', 14, 'center', 'middle', 700); g.ci(cx, y, R0, c, 'stage', 1.5); g.ar(cx, y, cx, y + min(60, G * p.m * 0.28 + 6), 'ink', 2.5); g.tx(`${fx(p.m * G, 1)} N`, cx, y1 + 22, 'ink', 13.5, 'center', 'middle', 700); g.tx(s.t >= s.T[i] ? `${fx(s.T[i], 2)} s` : '낙하 중', cx, y1 + 42, 'sub', 12.5, 'center'); }); },
    read(s, p) { return [['질량(어디서나 같음)', fx(p.m, 1) + ' kg'], ['지구에서의 무게', fx(p.m * 9.81, 1) + ' N'], ['달에서의 무게', fx(p.m * 1.62, 1) + ' N'], ['경과 시간', fx(min(s.t, s.T[1]), 2) + ' s']]; } },
  q: [['공의 질량을 5배로 하면 지구에서 떨어지는 시간은 어떻게 되는가?', '변하지 않는다. 무게도 5배가 되지만 움직이기 어려운 정도(질량)도 5배가 되어 가속도가 같다.'], ['달에서 몸무게를 용수철저울과 양팔저울로 재면 각각 어떻게 나오는가?', '용수철저울은 무게를 재므로 약 6분의 1로 준다. 양팔저울은 질량을 비교하므로 지구와 같다.']],
  x: R`## 직관
질량은 물체에 들어 있는 양이라 어디서나 같고, 무게는 천체가 그 물체를 끌어당기는 힘이라 장소에 따라 다르다.
## 원리
$$\text{무게}=\text{질량}\times\text{중력 가속도}$$
지표 근처에서 1 kg에 작용하는 중력은 지구 약 9.8 N, 달 약 1.6 N, 화성 약 3.7 N이다.
## 떨어지는 시간
중력 가속도가 클수록 빨리 떨어진다. 높이 $h$에서 가만히 놓으면 $h=\frac12gt^2$이므로 $t=\sqrt{2h/g}$이다. 이 식에 질량은 없다.`,
  lim: '떨어지는 동안 중력이 일정하다고 보고 공기저항을 무시했다. 높이가 천체의 반지름과 비슷해지면 중력이 거리의 제곱에 반비례해 약해지는 것을 고려해야 한다.', next: ['kepler'],
  terms: [['질량', 'mass', '물체의 고유한 양이자 운동 상태를 바꾸기 어려운 정도. 단위는 kg이다.'], ['무게', 'weight', '물체에 작용하는 중력의 크기. 단위는 N이다.'], ['중력 가속도', 'gravitational acceleration', '중력만 받을 때의 가속도. 중력장의 세기와 같은 값이다.']],
  how: '지구 9.81, 달 1.62, 화성 3.71, 목성(1기압 고도) 24.8 m/s²를 사용했다. 목성에는 단단한 지면이 없으므로 바닥은 가상의 기준면이다.' },

{ id: 'kepler', t: '케플러 궤도와 중력 퍼텐셜', en: 'Kepler orbits', lv: 2, ib: ['D.1'],
  s: '같은 지점에서 속력만 바꿔 던졌을 때 원, 타원, 포물선, 쌍곡선이 나뉘는 기준이 역학적 에너지의 부호임을 확인한다.',
  sim: { ar: [1.14, 0.56], re: true, p: { k: ['처음 속력 / 원궤도 속력', '', 0.5, 1.6, 0.01, 1.2] }, pre: [['원', { k: 1 }], ['길쭉한 타원', { k: 0.6 }], ['탈출', { k: 1.42 }]],
    init(p) { const GM = 4 * PI * PI, a = 1 / (2 - p.k ** 2), b = p.k < 1.4142, T = b ? a ** 1.5 : 4, n = 720, F = (y) => { const r3 = hypot(y[0], y[1]) ** 3; return [y[2], y[3], (-GM * y[0]) / r3, (-GM * y[1]) / r3]; }; let y = [1, 0, 0, p.k * TAU]; const P = [y], ns = 30; for (let i = 0; i < n; i++) { for (let j = 0; j < ns; j++) y = rk4(y, F, T / n / ns); P.push(y); } return { P, T, a, b, e: abs(p.k ** 2 - 1), GM, n, E: (p.k * TAU) ** 2 / 2 - GM, rate: b ? T / 9 : 0.35, u: 0 }; },
    step(s, p, dt, api) { s.u += dt * s.rate; if (s.b) s.u %= s.T; else if (s.u >= s.T) { s.u = s.T; api.stop(); } },
    draw(g, s, p) {
      const [A, B] = g.split(0.62), xs = s.P.map((q) => q[0]), ys = s.P.map((q) => q[1]), i = min(s.n, floor((s.u / s.T) * s.n)), q = s.P[i], V = g.view(A, s.b ? [min(...xs) - 0.25, max(...xs) + 0.25] : [-2.5, 3], s.b ? [min(...ys) - 0.25, max(...ys) + 0.25] : [-1, 4]);
      const X = V.X(0), Y = V.Y(0); if (s.b) for (let k = 0; k < 12; k++) { const u = s.P.slice(k * 60, k * 60 + 61).map((w) => [V.X(w[0]), V.Y(w[1])]); g.pl([[X, Y], ...u], null, 0, { fill: k % 2 ? 's1/12' : 's1/28', close: true }); }
      V.cl(() => { V.cv(s.P, 's1', 2); g.ci(X, Y, 9, 's4'); const Q = [V.X(q[0]), V.Y(q[1])], f = V.sx * 0.05, r = hypot(q[0], q[1]), ag = s.GM / r / r; g.ar(Q[0], Q[1], Q[0] + q[2] * f, Q[1] - q[3] * f, 's3', 2.5, 'v'); const m = clamp(ag * V.sx * 0.0075, 12, 70); g.ar(Q[0], Q[1], Q[0] - (q[0] / r) * m, Q[1] + (q[1] / r) * m, 's8', 2.5, 'g'); g.ci(Q[0], Q[1], 6, 's1', 'stage', 2); });
      const K = (w) => (w[2] ** 2 + w[3] ** 2) / 2, U = (w) => -s.GM / hypot(w[0], w[1]), all = s.P.flatMap((w) => [K(w), U(w)]), W = g.plot(B, { x: [0, s.T], y: [min(...all) * 1.08, max(...all) * 1.08], xl: '시간 (년)', yl: '단위 질량당 에너지 (AU²/년²)' }), tt = (j) => (j * s.T) / s.n; W.cv(s.P.map((w, j) => [tt(j), K(w)]), 's3', 2); W.cv(s.P.map((w, j) => [tt(j), U(w)]), 's8', 2); W.hl(s.E, 'ink', '', null); W.vl(s.u, 'sub'); g.leg([['운동', 's3'], ['위치', 's8'], ['합', 'ink']], W.b.x + W.b.w, W.b.y - 11, 'right');
    },
    read: (s) => [['궤도', s.e < 0.005 ? '원' : s.b ? '타원' : abs(s.e - 1) < 0.01 ? '포물선' : '쌍곡선'], ['이심률', fx(s.e, 3)], ['공전 주기', s.b ? fx(s.T, 3) + ' 년' : '돌아오지 않음'], ['T²/a³', s.b ? fx(s.T ** 2 / s.a ** 3, 3) + ' 년²/AU³' : '–']] },
  q: [['처음 속력을 원궤도 속력의 몇 배로 해야 돌아오지 않는가?', '$\\sqrt2\\approx1.414$배다. 이때 전체 에너지가 0이 되고, 이 속력이 탈출 속력이다.'], ['파란 부채꼴의 넓이는 모두 같은가? 그 이유는 무엇인가?', '같다. 같은 시간 동안 쓸고 지나간 넓이이며, 중력이 항상 중심을 향해 돌림힘이 0이므로 각운동량이 보존되기 때문이다.']],
  x: R`## 직관
궤도 운동은 계속 떨어지는 운동이다. 옆으로 충분히 빨라서 떨어지는 만큼 지면이 휘어 달아날 뿐이다.
## 원리
$$F=\frac{GMm}{r^2},\qquad g=\frac{GM}{r^2},\qquad V_g=-\frac{GM}{r},\qquad g=-\frac{\Delta V_g}{\Delta r}$$
위치 에너지는 무한히 먼 곳을 0으로 잡으므로 항상 음수다.
## 케플러 제3법칙의 유도
원궤도에서 중력이 구심력이므로
$$\frac{GMm}{r^2}=\frac{mv^2}{r}\Rightarrow v=\sqrt{\frac{GM}{r}},\qquad T=\frac{2\pi r}{v}\Rightarrow T^2=\frac{4\pi^2}{GM}r^3$$
타원에서는 $r$ 대신 긴반지름 $a$를 쓴다.
## 에너지와 궤도의 모양
$E=\frac12mv^2-\dfrac{GMm}{r}$이 음수면 타원, 0이면 포물선, 양수면 쌍곡선이다. $E=0$에서 탈출 속력 $v_\text{esc}=\sqrt{2GM/r}$이 나온다. 원궤도에서는 $E=-\dfrac{GMm}{2r}$이므로, 대기 저항으로 에너지를 잃은 위성은 고도가 낮아지면서 오히려 빨라진다.`,
  lim: '한 천체가 훨씬 무겁고 두 천체만 있다고 가정했다. 세 번째 천체가 있으면 닫힌 식으로 된 일반해가 없고, 중력이 매우 강하면 타원 자체가 천천히 돈다.', next: ['three-body', 'geodesic'],
  terms: [['중력장의 세기', 'gravitational field strength', '단위 질량이 받는 중력. 단위는 N/kg이다.'], ['중력 퍼텐셜', 'gravitational potential', '무한원에서 그 점까지 단위 질량을 옮기는 데 드는 일. 항상 음수다.'], ['등퍼텐셜면', 'equipotential surface', '퍼텐셜이 같은 점들의 면. 장선과 항상 수직이다.'], ['탈출 속력', 'escape speed', '무한히 멀어질 수 있는 최소 속력. 전체 에너지가 0이 되는 조건이다.'], ['이심률', 'eccentricity', '원에서 벗어난 정도. 원은 0, 포물선은 1이다.']],
  how: '태양–행성 규모로 길이 1 AU, 시간 1년 단위를 쓰며 $GM=4\\pi^2$이다. 4차 룽게–쿠타법으로 한 주기를 21,600단계로 적분한다.' },

{ id: 'three-body', t: '제한 삼체 문제와 라그랑주 점', en: 'restricted three-body problem', lv: 3, ib: [],
  s: '두 천체와 함께 도는 좌표계에서 유효 퍼텐셜의 지형을 보고, 가벼운 물체가 머물 수 있는 곳과 갈 수 없는 곳을 찾는다.',
  sim: { tap: true, ar: [1, 0.72], re: ['mu'], hint: '화면을 누르면 그 자리에 물체를 가만히 놓는다(회전 좌표계 기준).', p: { mu: ['질량비 μ', '', 0.001, 0.5, 0.0005, 0.0125, { d: 4 }] }, pre: [['지구–달', { mu: 0.012 }], ['태양–목성', { mu: 0.001 }], ['같은 질량', { mu: 0.5 }]],
    init(p) { const m = p.mu, fx1 = (x) => x - ((1 - m) * (x + m)) / abs(x + m) ** 3 - (m * (x - 1 + m)) / abs(x - 1 + m) ** 3, e = 1e-4, L = [[bisect(fx1, -m + 0.05, 1 - m - e), 0], [bisect(fx1, 1 - m + e, 2), 0], [bisect(fx1, -2, -m - 0.05), 0], [0.5 - m, sqrt(3) / 2], [0.5 - m, -sqrt(3) / 2]], n = 150, F = new Float32Array(n * n), Ph = (x, y) => -(1 - m) / hypot(x + m, y) - m / hypot(x - 1 + m, y) - (x * x + y * y) / 2; for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) F[j * n + i] = Ph(-1.6 + (3.2 * (i + 0.5)) / n, -1.6 + (3.2 * (j + 0.5)) / n); const s = { L, F, n, Ph }; this.put(s, L[3][0] + 0.03, L[3][1] - 0.01); return s; },
    put(s, x, y) { s.y = [x, y, 0, 0]; s.tr = [[x, y]]; s.C = -2 * s.Ph(x, y); s.hit = ''; let k = 0; for (const f of s.F) if (-2 * f < s.C) k++; s.fb = k / s.F.length; }, drag(s, p, x, y, ph) { if (ph || !s.V?.in(x, y)) return false; this.put(s, s.V.ix(x), s.V.iy(y)); },
    step(s, p, dt) { if (s.hit) return; const m = p.mu; let T = dt * 2; const f = ([x, y, u, v]) => { const a = hypot(x + m, y) ** 3, b = hypot(x - 1 + m, y) ** 3; return [u, v, 2 * v + x - ((1 - m) * (x + m)) / a - (m * (x - 1 + m)) / b, -2 * u + y - ((1 - m) * y) / a - (m * y) / b]; }; let n = 0; while (T > 0 && n++ < 3000) { const r = min(hypot(s.y[0] + m, s.y[1]), hypot(s.y[0] - 1 + m, s.y[1])), h = min(T, 0.004, 0.02 * r ** 1.5 + 1e-6); s.y = rk4(s.y, f, h); T -= h; if (hypot(s.y[0] + m, s.y[1]) < 0.03 || hypot(s.y[0] - 1 + m, s.y[1]) < 0.012) { s.hit = '천체에 충돌'; break; } if (hypot(s.y[0], s.y[1]) > 8) { s.hit = '멀리 벗어남'; break; } } s.tr.push([s.y[0], s.y[1]]); if (s.tr.length > 1600) s.tr.shift(); },
    draw(g, s, p) {
      const V = (s.V = g.view(g.R, [-1.55, 1.55], [-1.5, 1.5])), m = p.mu, r = { x: V.X(-1.6), y: V.Y(1.6), w: 3.2 * V.sx, h: 3.2 * V.sy }, dk = document.documentElement.dataset.theme === 'dark', C = s.C, n = s.n; g.clip({ x: V.b.x, y: V.b.y, w: V.b.w, h: V.b.h }, () => g.field(s.F, n, n, r, { map: 'seq', lo: -1.45, hi: -2.6, paint: (d) => { for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { if (-2 * s.F[(n - 1 - j) * n + i] < C) { const q = (j * n + i) * 4; for (let k = 0; k < 3; k++) d[q + k] = d[q + k] * 0.55 + (dk ? [120, 60, 60] : [240, 190, 185])[k] * 0.45; } } } }));
      V.cv(s.tr, 's2', 2); g.ci(V.X(-m), V.Y(0), 5 + 9 * (1 - m), 's4', 'stage', 1.5); g.ci(V.X(1 - m), V.Y(0), 5 + 9 * m ** 0.33, 's7', 'stage', 1.5); s.L.forEach((q, i) => { const X = V.X(q[0]), Y = V.Y(q[1]); g.ln(X - 5, Y, X + 5, Y, 'ink', 2); g.ln(X, Y - 5, X, Y + 5, 'ink', 2); g.tx(`L_${i + 1}`, X + (i === 0 ? -8 : 8), Y - 11, 'ink', 12.5, i === 0 ? 'right' : 'left', 'middle', 700, true); }); g.ci(V.X(s.y[0]), V.Y(s.y[1]), 5.5, 's2', 'stage', 2); if (s.hit) g.tx(s.hit, g.W / 2, V.b.y + 16, 'ink', 14, 'center', 'middle', 700, true); g.tx(s.fb > 0.004 ? '붉은 영역: 이 에너지로 갈 수 없는 곳' : '이 에너지로는 거의 모든 곳에 갈 수 있음', V.b.x + 4, V.b.y + V.b.h - 10, 'ink', 11.5, 'left', 'middle', 400, true);
    },
    read(s, p) { const c = -2 * s.Ph(s.y[0], s.y[1]) - s.y[2] ** 2 - s.y[3] ** 2; return [['야코비 상수 C_J', fx(s.C, 4)], ['C_J의 수치 오차', sig(abs(c - s.C), 1)], ['L_4, L_5 선형 안정성', p.mu < 0.0385 ? '안정 (μ < 0.0385)' : '불안정 (μ > 0.0385)', p.mu < 0.0385 ? '' : 'warn'], ['경과', fx((s.t * 2) / TAU, 1) + ' 주기']]; } },
  q: [['L₄는 유효 퍼텐셜의 꼭대기인데도 물체가 그 주변에 머무는 이유는 무엇인가?', '내려가기 시작하면 코리올리 힘이 진행 방향의 옆으로 휘게 해 꼭대기 둘레를 돌게 한다. μ가 약 0.0385보다 작을 때만 가능하다.'], ['L₁ 근처에 가만히 놓은 물체는 어떻게 되는가?', '안장점이므로 조금만 벗어나도 한쪽 천체로 떨어진다. 실제 탐사선은 L₁, L₂ 둘레의 궤도를 주기적으로 보정하며 유지한다.']],
  x: R`## 직관
두 천체가 서로를 원으로 돌 때, 함께 회전하는 좌표계에서 보면 두 천체는 멈춰 있다. 대신 원심력과 코리올리 힘이 나타난다. 세 번째 물체가 힘의 평형을 이루는 점은 다섯 곳이다.
## 유효 퍼텐셜
길이를 두 천체의 거리, 시간을 $1/\omega$로 재고 $\mu=\dfrac{m_2}{m_1+m_2}$라 하면
$$\Phi=-\frac{1-\mu}{r_1}-\frac{\mu}{r_2}-\frac{x^2+y^2}{2},\qquad \ddot x-2\dot y=-\frac{\partial\Phi}{\partial x},\quad \ddot y+2\dot x=-\frac{\partial\Phi}{\partial y}$$
## 보존량
두 식에 $\dot x,\dot y$를 곱해 더하면 코리올리 항이 상쇄되어 야코비 상수 $C_J=-2\Phi-v^2$이 보존된다. $v^2\ge0$이므로 $-2\Phi<C_J$인 곳에는 들어갈 수 없다. 이 경계가 영속도 곡선이다.
## 안정성
$L_4,L_5$ 둘레에서 선형화하면 특성방정식 $\lambda^4+\lambda^2+\frac{27}{4}\mu(1-\mu)=0$을 얻는다. $\lambda^2$이 모두 음의 실수이려면 $27\mu(1-\mu)<1$, 곧 $\mu<0.0385$여야 한다. 지구–달($\mu\approx0.012$)과 태양–목성($\mu\approx0.001$)은 이를 만족한다.`,
  lim: '세 번째 물체의 질량을 무시했고, 두 천체의 궤도를 원으로, 운동을 한 평면 안으로 제한했다. 세 질량이 비슷한 일반 삼체 문제는 초기 조건에 민감한 카오스를 보인다.', next: ['geodesic', 'standard-map'],
  terms: [['라그랑주 점', 'Lagrange points', '회전 좌표계에서 두 천체의 중력과 원심력이 평형을 이루는 다섯 점.'], ['야코비 상수', 'Jacobi constant', '원형 제한 삼체 문제에서 유일하게 알려진 보존량.'], ['코리올리 힘', 'Coriolis force', '회전 좌표계에서 움직이는 물체에 나타나는, 속도에 수직인 관성력.'], ['영속도 곡선', 'zero-velocity curve', '주어진 에너지로 도달할 수 있는 영역의 경계.']],
  how: '천체에 가까울수록 간격을 줄이는 4차 룽게–쿠타법으로 적분한다. 야코비 상수의 변화량을 수치 오차의 지표로 표시한다.' },

{ id: 'geodesic', t: '슈바르츠실트 시공간의 측지선', en: 'Schwarzschild geodesics', lv: 4, ib: [],
  s: '블랙홀 주위에서 빛과 입자가 힘을 받지 않고도 휘는 경로를 계산해, 뉴턴 역학의 근사가 어디서 무너지는지 비교한다.',
  sim: { ar: [1, 0.66], re: true, p: { m: ['대상', { l: '빛', o: '입자 궤도' }, 'l'], b: ['충돌 변수 b', 'M', 3, 12, 0.02, 5.6, { if: (p) => p.m === 'l' }], P: ['반통경 p', 'M', 7, 40, 0.5, 14, { if: (p) => p.m === 'o' }], e: ['이심률 e', '', 0, 0.7, 0.05, 0.4, { if: (p) => p.m === 'o' }] }, pre: [['임계값 바로 바깥', { m: 'l', b: 5.2 }], ['포획', { m: 'l', b: 5 }], ['근일점 이동', { m: 'o', P: 14, e: 0.5 }]],
    init(p) { if (p.m === 'l') { const F = range(13, (i) => -9 + 1.5 * i).filter((b) => abs(b) > 0.1).map((b) => { const q = lightPath(abs(b)); return { ...q, P: b < 0 ? q.P.map((v) => [v[0], -v[1], v[2]]) : q.P }; }); const M = lightPath(p.b); return { F, M, al: deflect(p.b), rate: 9, i: 0 }; } const bad = p.P <= 6 + 2 * p.e; const M = orbitGR(max(p.P, 6.02 + 2 * p.e), p.e); return { M, pre: M.pre, rate: M.P[M.P.length - 1][2] / 26, i: 0, bad }; },
    step(s, p, dt, api) { s.u = (s.u || 0) + dt * s.rate; const P = s.M.P; while (s.i < P.length - 1 && P[s.i][2] < s.u) s.i++; if (s.i >= P.length - 1) api.stop(); },
    draw(g, s, p) {
      const l = p.m === 'l', q = l ? 0 : max(...s.M.P.map((v) => hypot(v[0], v[1]))) * 1.08, V = g.view(g.R, l ? [-13, 13] : [-q, q], l ? [-12, 12] : [-q, q]), X = V.X(0), Y = V.Y(0), S = V.sx; if (l) s.F.forEach((f) => V.cv(f.P, f.cap ? 's8/45' : 's1/45', 1.3)); g.ci(X, Y, 3 * S, null, 's4', 1.5); g.arc(X, Y, 3 * S, 0, TAU, 's4', 1.5); if (!l) g.arc(X, Y, 6 * S, 0, TAU, 'sub', 1.2, [5, 5]); g.ci(X, Y, 2 * S, '#000', 'ink', 1.5);
      V.cv(s.M.P, 's2/35', 1.5); V.cv(s.M.P.slice(0, s.i + 1), 's2', 2.8); const z = s.M.P[min(s.i, s.M.P.length - 1)]; g.ci(V.X(z[0]), V.Y(z[1]), 5, 's2', 'stage', 1.5); g.tx('광자 구면 3M', X, Y - 3 * S - 9, 'ink', 11.5, 'center', 'middle', 500, true); if (!l && 6 * S > 40) g.tx('최내 안정 원궤도 6M', X, Y + 6 * S + 10, 'ink', 11.5, 'center', 'middle', 500, true); if (2 * S > 24) g.tx('지평선', X, Y, '#fff', 11.5, 'center', 'middle', 500);
    },
    read(s, p) { return p.m === 'l' ? [['임계 충돌 변수 3√3 M', '5.196 M'], ['편향각(정확)', isNaN(s.al) ? '포획됨' : fx(s.al / DEG, 1) + '°', isNaN(s.al) ? 'warn' : ''], ['약한 장 근사 4M/b', fx(4 / p.b / DEG, 1) + '°'], ['선회', fx(s.M.n / TAU, 2) + ' 바퀴']] : [['1회 공전당 근일점 이동', fx(s.pre / DEG, 2) + '°'], ['1차 근사 6πM/p', fx((6 * PI) / p.P / DEG, 2) + '°'], ['근일점', fx(p.P / (1 + p.e), 1) + ' M'], ['원일점', fx(p.P / (1 - p.e), 1) + ' M']]; } },
  q: [['b를 5.2에 두면 빛은 어떻게 움직이는가?', '광자 구면 근처를 한 바퀴 넘게 돈 뒤 빠져나간다. 임계값에 다가갈수록 편향각이 로그적으로 발산한다.'], ['반통경 p를 40에서 10으로 줄이면 1차 근사식은 여전히 맞는가?', '점점 크게 틀린다. 근사식은 $M/p\\ll1$에서만 맞고, 강한 장에서는 정확한 값이 더 크다.']],
  x: R`## 직관
일반상대론에서 중력은 힘이 아니라 시공간의 굽은 정도다. 자유 낙하하는 입자와 빛은 굽은 시공간에서 가장 곧은 길, 측지선을 따라간다.
## 계량
$G=c=1$에서 구대칭 진공해는
$$\begin{aligned}ds^2=&-\left(1-\frac{2M}{r}\right)dt^2\\&+\left(1-\frac{2M}{r}\right)^{-1}dr^2+r^2d\Omega^2\end{aligned}$$
이다. 시간 이동과 회전 대칭(킬링 벡터)에서 보존량 $E,L$이 나온다.
## 궤도 방정식
$u=1/r$로 두고 $E,L$을 대입해 미분하면
$$\text{입자: }u''+u=\frac{M}{L^2}+3Mu^2,\qquad \text{빛: }u''+u=3Mu^2$$
를 얻는다. $3Mu^2$이 뉴턴 역학에 없는 항이다. 이를 섭동으로 처리하면 근일점은 공전마다 $\dfrac{6\pi M}{p}$만큼 이동하고, 빛은 $\dfrac{4M}{b}$만큼 휜다. 수성에 적용하면 100년에 약 43″가 되어 관측된 잔여 이동과 맞는다.
## 강한 장
빛의 원궤도는 $u''=0$에서 $r=3M$이고 불안정하다. 여기에 대응하는 충돌 변수 $b_c=3\sqrt3M$보다 작으면 포획된다. 블랙홀 그림자의 크기를 정하는 것이 이 값이다. 입자의 안정한 원궤도는 $r>6M$에서만 존재한다.`,
  lim: '회전하지 않고 전하가 없는 블랙홀이며 입자의 자체 중력과 중력파 방출을 무시했다. 실제 블랙홀은 회전하므로 커 계량을 써야 한다. $r=0$의 특이점은 이론 자체가 적용되지 않는 곳으로 해석된다.', next: ['gravitational-wave', 'friedmann'],
  terms: [['측지선', 'geodesic', '굽은 시공간에서 가속 없이 움직이는 경로.'], ['사건 지평선', 'event horizon', '그 안에서 나온 신호가 바깥에 도달할 수 없는 경계. 비회전 블랙홀에서는 $r=2M$이다.'], ['충돌 변수', 'impact parameter', '휘지 않았다면 중심에서 가장 가까웠을 거리.'], ['최내 안정 원궤도', 'innermost stable circular orbit', '안정한 원궤도 중 가장 안쪽 궤도. 비회전 블랙홀에서는 $6M$이다.']],
  how: '$u(\\phi)$의 미분방정식을 4차 룽게–쿠타법으로 적분한다. 길이는 $GM/c^2$ 단위이며 태양이라면 약 1.48 km다. 점의 움직임은 고유 시간(빛은 아핀 매개변수)에 맞췄다.' },

{ id: 'gravitational-wave', t: '중력파와 쌍성 병합', en: 'gravitational waves from binaries', lv: 4, ib: [],
  s: '서로를 돌던 두 블랙홀이 중력파로 에너지를 잃으며 다가갈 때, 파형의 진동수와 진폭이 어떻게 함께 커지는지 계산한다.',
  sim: { ar: [1.16, 0.6], re: true, p: { a: ['질량 1', 'M☉', 5, 60, 1, 36], b: ['질량 2', 'M☉', 5, 60, 1, 29], D: ['거리', 'Mpc', 100, 2000, 10, 410] }, pre: [['GW150914와 비슷한 값', { a: 36, b: 29, D: 410 }], ['가벼운 쌍성', { a: 8, b: 7, D: 410 }]],
    init(p) { const c = chirp(p.a, p.b, p.D), T = 0.3; return { c, T, u: T, tr: [] }; }, acts: { '소리로 듣기': (s) => playWave((t) => { const u = max(s.c.ui, s.T * 4 - t + s.c.ui); return s.c.h(u) * cos(s.c.ph(u)); }, s.T * 4) },
    step(s, p, dt, api) { const r = clamp(s.u / s.T, 0.12, 1) * 0.055; s.u -= dt * r; if (s.u <= s.c.ui) { s.u = s.c.ui; api.stop(); } },
    draw(g, s, p) {
      const c = s.c, [A, B] = g.rows(g.R, [0.5, 0.5]), [O, K] = g.cols(A, [1, 1]), ph = c.ph(s.u) / 2, M = p.a + p.b, sep = (u) => (u / s.T) ** 0.25, r = sep(s.u), V = g.view({ ...O, y: O.y + 14, h: O.h - 14 }, [-1.25, 1.25], [-1.25, 1.25]); g.tx('두 블랙홀의 궤도', O.x, O.y + 4, 'sub', 11.5); const S = (m) => 5 + m * 0.2; for (const [m, o, col, sg] of [[p.a, p.b, 's1', 1], [p.b, p.a, 's2', -1]]) { const q = (o / M) * r * 1.6, P = []; for (let i = 0; i < 40; i++) { const u = s.u + i * 0.00035, a = c.ph(u) / 2, z = (o / M) * sep(u) * 1.6 * sg; P.push([z * cos(a), z * sin(a)]); } V.cv(P, col + '/45', 2); g.ci(V.X(sg * q * cos(ph)), V.Y(sg * q * sin(ph)), S(m), '#000', col, 2.5); }
      const h = c.h(s.u) * cos(c.ph(s.u)), hx = c.h(s.u) * sin(c.ph(s.u)), hm = c.h(c.ui), e = 0.32 / hm, W = g.view({ ...K, y: K.y + 14, h: K.h - 14 }, [-1.5, 1.5], [-1.5, 1.5]); g.tx('지나가는 파동 속의 시험 입자(과장)', K.x, K.y + 4, 'sub', 11.5); W.cv(lin(0, TAU, 50).map((a) => [cos(a), sin(a)]), 'line', 1, [4, 4]); for (let i = 0; i < 16; i++) { const a = (TAU * i) / 16, x = cos(a), y = sin(a); W.dot(x + 0.5 * e * (h * x + hx * y), y + 0.5 * e * (hx * x - h * y), 's3', 4.5); }
      const F = g.plot(B, { x: [-s.T, 0.01], y: [-1.15, 1.15], xl: '병합까지 남은 시간 (s)', yl: `변형률 h (단위 ${sig(hm, 2)})` }), P = [], t0 = s.u; for (let u = s.T; u > t0; ) { P.push([-u, (c.h(u) * cos(c.ph(u))) / hm]); u -= min(0.0006, 0.03 / c.f(u)); } P.push([-t0, h / hm]); F.cv(P, 's1', 1.6); F.dot(-t0, h / hm, 's1', 5);
    },
    read: (s) => [['처프 질량', fx(s.c.Mc, 1) + ' M☉'], ['현재 진동수', fx(s.c.f(s.u), 0) + ' Hz'], ['현재 변형률', sig(s.c.h(s.u), 2)], ['근사 종료 진동수', fx(s.c.fi, 0) + ' Hz']] },
  q: [['두 질량을 모두 줄이면 끝나는 진동수는 높아지는가, 낮아지는가?', '높아진다. 최내 안정 원궤도의 크기가 전체 질량에 비례하므로 가벼울수록 더 작고 빠른 궤도까지 갈 수 있다.'], ['거리를 2배로 하면 변형률은 몇 배가 되는가?', '1/2배다. 전자기파 검출기는 에너지(진폭의 제곱)를 재지만 중력파 검출기는 진폭을 직접 재므로 거리에 1/r로만 줄어든다.']],
  x: R`## 직관
질량이 비대칭적으로 가속하면 시공간의 곡률이 물결처럼 퍼진다. 쌍성은 에너지를 잃어 가까워지고, 가까워질수록 빨라져 더 강한 파동을 낸다. 새소리처럼 높아지며 커지는 이 신호를 처프라 한다.
## 선형화
$g_{\mu\nu}=\eta_{\mu\nu}+h_{\mu\nu}$, $|h|\ll1$로 두고 로런츠 게이지를 쓰면 $\Box\bar h_{\mu\nu}=-\dfrac{16\pi G}{c^4}T_{\mu\nu}$가 된다. 물리적 자유도는 두 편광 $h_+,h_\times$뿐이다. 질량 보존과 운동량 보존 때문에 단극자와 쌍극자 복사가 없고, 사중극자가 가장 낮은 차수다.
$$h_{ij}^{TT}=\frac{2G}{c^4D}\ddot Q_{ij}^{TT},\qquad P=\frac{32}{5}\frac{G^4}{c^5}\frac{m_1^2m_2^2(m_1+m_2)}{r^5}$$
## 처프의 유도
$P=-\dfrac{dE}{dt}$, $E=-\dfrac{Gm_1m_2}{2r}$와 케플러 법칙을 결합하면 궤도 진동수의 2배인 중력파 진동수는
$$\dot f=\frac{96}{5}\pi^{8/3}\left(\frac{G\mathcal M}{c^3}\right)^{5/3}f^{11/3},\qquad \mathcal M=\frac{(m_1m_2)^{3/5}}{(m_1+m_2)^{1/5}}$$
를 따른다. $f$와 $\dot f$만 측정하면 처프 질량이, 여기에 진폭을 더하면 거리까지 정해진다. 그래서 병합 쌍성을 표준 사이렌이라 부른다.`,
  lim: '점입자의 뉴턴 궤도에 사중극자 복사만 넣은 최저차 근사다. 최내 안정 원궤도 이후의 병합과 울림은 이 식으로 기술할 수 없어 수치 상대론이 필요하며, 화면도 그 지점에서 멈춘다. 실제 검출 분석에는 고차 포스트뉴턴 보정과 우주론적 적색편이가 들어간다.', next: ['friedmann'],
  terms: [['변형률', 'strain', '중력파가 지나갈 때 길이의 상대 변화량. 지구에서 관측된 병합 신호는 $10^{-21}$ 정도다.'], ['처프 질량', 'chirp mass', '진동수가 변하는 속도를 정하는 두 질량의 조합.'], ['사중극자 복사', 'quadrupole radiation', '질량 사중극자의 시간 변화에서 나오는 중력파의 최저차 복사.'], ['편광', 'polarization', '중력파가 시험 입자를 늘이고 줄이는 두 독립 방식. 45° 돌린 관계인 +와 ×가 있다.']],
  how: '위 식의 해석해 $f\\propto\\tau^{-3/8}$를 사용한다. 궤도를 정면에서 본 경우의 진폭이며, 재생은 약 20배 이상 느리다. 소리는 실제 진동수 그대로다.' },
];

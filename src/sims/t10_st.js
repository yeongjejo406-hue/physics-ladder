import { PI, TAU, DEG, sin, cos, sinh, cosh, tanh, asinh, sqrt, abs, hypot, min, max, clamp, range, lin, fx, sig, mod, exp, floor, round, log, log10, rk4, RNG } from '../core/util.js';
const R = String.raw, acosh = Math.acosh;
export const lor = (b, x, t) => { const g = 1 / sqrt(1 - b * b); return [g * (x - b * t), g * (t - b * x)]; };
export const rocket = (a, d) => { const A = a * 1.03227, h = d / 2, T = (2 / A) * sqrt((1 + A * h) ** 2 - 1), tau = (2 / A) * acosh(1 + A * h), b = sqrt(1 - 1 / (1 + A * h) ** 2); return { A, T, tau, b, gm: 1 + A * h, x: (t) => (t < T / 2 ? (sqrt(1 + (A * t) ** 2) - 1) / A : d - (sqrt(1 + (A * (T - t)) ** 2) - 1) / A), v: (t) => { const q = A * min(t, T - t); return q / sqrt(1 + q * q); }, ta: (t) => (t < T / 2 ? asinh(A * t) / A : tau - asinh(A * (T - t)) / A) }; };
export function cosmos(Om, Ol, Or = 9e-5) { const f = ([a, b]) => [b, -Or / a ** 3 - Om / (2 * a * a) + Ol * a], run = (dir, lim) => { let y = [1, dir], t = 0; const P = [[0, 1]]; let i = 0; while (abs(t) < lim && i++ < 60000) { const h = 0.004 * min(1, y[0] ** 1.5 + 2e-6) * (y[0] > 3 ? 1 / y[0] : 1); y = rk4(y, (q) => { const [u, v] = f(q); return [u, v]; }, h); t += h; if (!(y[0] > 8e-4)) return { P, end: t, zero: true }; if (i % 6 === 0 || y[0] < 0.02) P.push([dir * t, y[0]]); if (y[0] > 8) break; if (dir < 0 && y[1] > 0 && y[0] > 1.6) return { P, end: t, zero: false, bounce: true }; } return { P, end: t, zero: false }; }; const b = run(-1, 12), a = run(1, 6); return { b, a, P: [...b.P.slice(1).reverse(), ...a.P], q0: Om / 2 + Or - Ol, Ok: 1 - Om - Ol - Or }; }
export default [
{ id: 'relative-velocity', t: '상대 속도와 기준계', en: 'relative velocity', lv: 1, ib: ['A.5'],
  s: '달리는 기차 안에서 위로 던진 공을 지면, 기차, 공과 함께 움직이는 사람의 눈으로 각각 본다.',
  sim: { ar: [0.8, 0.5], re: ['V', 'u'], p: { V: ['지면에 대한 기차의 속도', 'm/s', -8, 8, 0.5, 5], u: ['기차에 대한 공의 수평 속도', 'm/s', -5, 5, 0.5, 0], f: ['관찰자', { g: '지면에 선 사람', t: '기차 안의 사람', b: '공과 나란히 가는 사람' }, 'g'] },
    init: () => ({ k: 0, tr: [] }), step(s, p, dt) { s.k += dt; const T = 1.224; if (s.k > T + 0.5) { s.k = 0; s.tr = []; } const q = min(s.k, T); if (s.k <= T) s.tr.push([q, p.u * q, 6 * q - 4.9 * q * q]); },
    draw(g, s, p) { const V = g.view(g.R, [-7, 7], [-1.6, 6]), Fv = { g: 0, t: p.V, b: p.V + p.u }[p.f], q = min(s.k, 1.224), X = V.X, Y = V.Y, off = p.f === 'g' ? (-p.V * 1.224) / 2 : 0, xt = off + (p.V - Fv) * q, gx = off - Fv * q; g.clip({ x: 0, y: 0, w: g.W, h: g.H }, () => { g.re(0, Y(-0.75), g.W, g.H, 'grid'); for (let i = -14; i <= 14; i++) { const x = X(gx + i * 2.4); g.ln(x, Y(-0.75), x, Y(-0.35), 'sub', 2); if (i % 2 === 0) { g.ln(x + 14, Y(-0.75), x + 14, Y(1.3), 's6/60', 4); g.ci(x + 14, Y(1.9), 15, 's6/45'); } } const L = 3.4; g.re(X(xt - L), Y(4.6), 2 * L * V.sx, 5 * V.sy, 'stage/80', 's1', 3, 8); for (const z of [-2.2, 2.2]) { g.ci(X(xt + z), Y(-0.55), 11, 'ink'); } g.ln(X(xt - 0.02), Y(-0.38), X(xt), Y(1), 'ink', 4); g.ci(X(xt), Y(1.35), 8, 'ink'); const by = (y) => 1.6 + y, bx = xt + p.u * q; g.pl(s.tr.map(([t, x, y]) => [X(off + (p.V + p.u - Fv) * t), Y(by(y))]), 's2', 2.4, { dash: [5, 4] }); const yy = 6 * q - 4.9 * q * q; g.ci(X(bx), Y(by(yy)), 9, 's2', 'stage', 2); g.ar(X(bx), Y(by(yy)), X(bx + (p.V + p.u - Fv) * 0.3), Y(by(yy)), 's3', 3); if (p.V !== Fv) g.ar(X(xt) - 0, Y(4.95), X(xt + (p.V - Fv) * 0.3), Y(4.95), 's1', 3.5, `${fx(p.V - Fv, 1)} m/s`); }); },
    read(s, p) { const F = { g: 0, t: p.V, b: p.V + p.u }[p.f]; return [['이 관찰자가 본 기차', fx(p.V - F, 1) + ' m/s'], ['이 관찰자가 본 공(수평)', fx(p.V + p.u - F, 1) + ' m/s'], ['이 관찰자가 본 나무', fx(-F, 1) + ' m/s'], ['공이 떠 있는 시간', '1.22 s(모두 같음)']]; } },
  q: [['기차 안의 사람에게 똑바로 올라갔다 내려온 공은 지면의 사람에게 어떤 모양으로 보이는가?', '포물선이다. 공은 던져지기 전부터 기차와 같은 수평 속도를 가지고 있기 때문이다.'], ['세 관찰자가 모두 같은 값으로 재는 것은 무엇인가?', '떠 있는 시간, 올라간 높이, 가속도다. 속도와 경로의 모양은 관찰자마다 다르다.']],
  x: R`## 직관
버스에 앉아 있으면 옆 사람은 멈춰 있고 창밖의 나무가 뒤로 간다. 길에 선 사람에게는 반대다. 어느 쪽도 틀리지 않다. 속도는 항상 ‘무엇에 대한’ 속도인지 말해야 한다.
## 원리
$$\text{A가 본 B의 속도}=\text{B의 속도}-\text{A의 속도}$$
같은 직선 위에서 움직이면 지면에서 본 공의 속도는 기차의 속도와 기차에서 본 공의 속도를 더한 값이다.
$$u=u'+V$$
## 관성계
일정한 속도로 움직이는 기차 안에서는 공을 던지거나 물을 따르는 일이 지면에서와 똑같다. 창문을 가리면 움직이는지 알아낼 방법이 없다. 이를 갈릴레이의 상대성 원리라 한다. 기차가 속력을 바꾸거나 굽은 길을 돌면 구별할 수 있다.`,
  lim: '모든 관찰자의 시계가 똑같이 간다고 가정했다. 이 덧셈 규칙을 빛에 쓰면 틀린다. 빛의 속력은 누구에게나 같다는 실험 결과를 받아들이려면 시간과 길이가 관찰자마다 달라야 한다.', next: ['light-clock', 'spacetime'],
  terms: [['기준계', 'reference frame', '위치와 시간을 재는 기준이 되는 관찰자와 좌표.'], ['상대 속도', 'relative velocity', '한 관찰자가 본 다른 물체의 속도.'], ['관성계', 'inertial frame', '힘을 받지 않는 물체가 등속 직선 운동을 하는 기준계.']],
  how: '갈릴레이 변환을 그대로 적용한다. 공은 6 m/s로 위로 던지며 공기저항은 없다.' },

{ id: 'light-clock', t: '빛시계와 시간 지연', en: 'light clock and time dilation', lv: 2, ib: ['A.5'],
  s: '빛이 위아래로 오가는 시계를 옆으로 움직이면 왜 더 느리게 가는지, 빛의 속력이 일정하다는 조건만으로 유도한다.',
  sim: { ar: [0.94, 0.52], re: ['b'], p: { b: ['시계의 속력 v/c', '', 0, 0.98, 0.01, 0.6, { d: 2 }] }, pre: [['v = 0.6c', { b: 0.6 }], ['v = 0.8c', { b: 0.8 }], ['v = 0.98c', { b: 0.98 }]],
    init: () => ({}), step() {}, draw(g, s, p) {
      const gm = 1 / sqrt(1 - p.b ** 2), [A, B] = g.rows(g.R, [0.46, 0.54]), h = A.h - 44, c = h / 0.9, t = s.t, tri = (q) => { const m = mod(q, 2); return m < 1 ? m : 2 - m; }, D = (r, x, w, y, lab, n) => { g.ln(x - w / 2, r.y + 18, x + w / 2, r.y + 18, 'ink', 4); g.ln(x - w / 2, r.y + 18 + h, x + w / 2, r.y + 18 + h, 'ink', 4); g.ci(x, r.y + 18 + h * (1 - y), 6, 's4', 'ink', 1); g.tx(lab, x, r.y + 7, 'ink', 12.5, 'center', 'middle', 600); }; const T0 = 0.9; const x0 = A.x + 52, k0 = t / T0; D(A, x0, 62, tri(k0), '정지한 시계'); g.ln(x0, A.y + 18, x0, A.y + 18 + h, 's4/40', 1.5, [4, 4]); g.tx(`${floor(k0 / 2)}번 째깍`, x0 + 48, A.y + 18 + h / 2 - 12, 'ink', 17, 'left', 'middle', 700); g.tx('빛의 길이 = 2h', x0 + 48, A.y + 18 + h / 2 + 12, 'sub', 12.5);
      const h2 = B.h - 46, y0 = B.y + 18, k1 = t / T0 / gm, L = B.w - 70, vx = p.b * c, X = (q) => B.x + 34 + mod(q, L), xs = vx * t, P = [], w = 62 / gm; const n0 = max(0, t - 3.2); for (let i = 0; i <= 160; i++) { const q = n0 + ((t - n0) * i) / 160, a = X(vx * q); P.push([a, y0 + h2 * (1 - tri(q / T0 / gm))]); if (i && P[P.length - 1][0] < P[P.length - 2][0]) P.splice(P.length - 1, 0, [NaN, NaN]); } g.pl(P, 's4', 2.4); const x = X(xs); g.ln(x - w / 2, y0, x + w / 2, y0, 'ink', 4); g.ln(x - w / 2, y0 + h2, x + w / 2, y0 + h2, 'ink', 4); g.ci(x, y0 + h2 * (1 - tri(k1)), 6, 's4', 'ink', 1); g.ar(x + w / 2 + 6, y0 + h2 / 2, x + w / 2 + 6 + 46 * p.b, y0 + h2 / 2, 's1', 3); g.tx(`움직이는 시계: ${floor(k1 / 2)}번 째깍`, B.x + 2, B.y + 5, 'ink', 13.5, 'left', 'middle', 700);
      g.tx('빛은 두 시계에서 같은 속력으로 움직인다', B.x + 2, B.y + B.h - 4, 'sub', 12);
    },
    read(s, p) { const g = 1 / sqrt(1 - p.b ** 2); return [['로런츠 인자 γ', fx(g, 3)], ['1초의 길이', fx(g, 3) + ' s'], ['길이의 수축', fx(1 / g, 3) + '배'], ['두 시계의 읽음', `${fx(s.t / 1.8, 1)} : ${fx(s.t / 1.8 / g, 1)}`]]; } },
  q: [['움직이는 시계와 함께 가는 사람은 자기 시계가 느리다고 느끼는가?', '느끼지 않는다. 그에게는 자기 시계가 정지해 있고 빛이 똑바로 오간다. 오히려 상대방의 시계가 느리게 간다고 관측한다.'], ['속력이 광속의 10%이면 시간 지연은 몇 %인가?', '약 0.5%다. $\\gamma\\approx1+\\frac12(v/c)^2$이므로 일상의 속력에서는 측정하기 어려울 만큼 작다.']],
  x: R`## 직관
두 가지만 받아들인다. 등속으로 움직이는 모든 관찰자에게 물리 법칙이 같고, 진공에서 빛의 속력은 누구에게나 같다. 움직이는 시계의 빛은 비스듬한 더 먼 길을 가야 하는데 속력이 같으므로, 한 번 왕복하는 데 더 오래 걸린다.
## 유도
거울 사이의 거리를 $h$, 시계와 함께 가는 사람이 잰 왕복 시간을 $\Delta t_0=2h/c$라 하자. 지면에서 본 왕복 시간 $\Delta t$ 동안 시계는 $v\Delta t$를 이동하므로 피타고라스 정리에서
$$\left(\frac{c\Delta t}{2}\right)^2=h^2+\left(\frac{v\Delta t}{2}\right)^2$$
이고, 정리하면
$$\Delta t=\gamma\,\Delta t_0,\qquad \gamma=\frac{1}{\sqrt{1-v^2/c^2}}$$
이다. $\Delta t_0$는 두 사건이 같은 장소에서 일어나는 기준계의 시간으로 고유 시간이라 한다.
## 길이 수축
움직이는 물체의 길이는 운동 방향으로 $L=L_0/\gamma$로 측정된다.
## 증거
대기 상층에서 만들어진 뮤온은 평균 수명이 2.2 μs여서 광속으로도 약 660 m밖에 갈 수 없지만 지표에서 많이 검출된다. 지면에서는 뮤온의 시간이 느려진 것이고, 뮤온에게는 대기의 두께가 줄어든 것이다.`,
  lim: '등속 운동만 다룬다. 운동 방향에 수직인 길이가 변하지 않는다는 사실을 사용했으며, 이는 상대성 원리로 따로 보일 수 있다. 여러 사건의 순서와 동시성은 시공간 도표로 보는 것이 명확하다.', next: ['spacetime', 'relativistic-dynamics'],
  terms: [['고유 시간', 'proper time', '두 사건이 같은 장소에서 일어나는 기준계에서 잰 시간 간격. 가장 짧다.'], ['고유 길이', 'proper length', '물체가 정지한 기준계에서 잰 길이. 가장 길다.'], ['로런츠 인자', 'Lorentz factor', '$\\gamma=1/\\sqrt{1-v^2/c^2}$. 상대론적 효과의 크기를 정한다.']],
  how: '두 시계의 빛을 화면에서 같은 속력으로 움직인다. 움직이는 시계의 폭은 길이 수축을 반영했다.' },

{ id: 'spacetime', t: '시공간 도표와 로런츠 변환', en: 'spacetime diagrams', lv: 2, ib: ['A.5'],
  s: '두 사건을 끌어 옮기며 관찰자에 따라 동시성과 순서가 어떻게 달라지는지, 무엇이 끝내 변하지 않는지 확인한다.',
  sim: { still: true, ar: [1, 0.76], hint: '사건 A와 B를 끌어 옮길 수 있다.', p: { b: ['움직이는 관찰자의 속력 v/c', '', -0.9, 0.9, 0.01, 0.5, { d: 2 }], g: ['움직이는 관찰자의 격자', true] }, acts: { '동시인 두 사건': (s) => { s.E = [[-2, 2], [2, 2]]; }, '원인과 결과': (s) => { s.E = [[-1, 0], [0, 3]]; }, '빛으로 연결': (s) => { s.E = [[-1.5, -1], [1.5, 2]]; } },
    init: () => ({ E: [[-2, 2], [2, 2]] }), drag(s, p, x, y, ph) { const V = s.V; if (!V) return false; if (ph === 0) { const d = s.E.map((e) => hypot(V.X(e[0]) - x, V.Y(e[1]) - y)); const i = d[0] < d[1] ? 0 : 1; if (d[i] > 40) return false; s.i = i; } s.E[s.i] = [clamp(round(V.ix(x) * 10) / 10, -4.6, 4.6), clamp(round(V.iy(y) * 10) / 10, -4.4, 4.4)]; },
    draw(g, s, p) { const V = (s.V = g.plot(g.R, { x: [-5, 5], y: [-4.6, 4.6], eq: true, xl: 'x', yl: 'ct', pad: [20, 12, 22, 26] })), b = p.b, gm = 1 / sqrt(1 - b * b), L = 14; V.cl(() => { g.pl([[V.X(0), V.Y(0)], [V.X(9), V.Y(9)], [V.X(-9), V.Y(9)]], null, 0, { fill: 's4/12', close: true }); g.pl([[V.X(0), V.Y(0)], [V.X(9), V.Y(-9)], [V.X(-9), V.Y(-9)]], null, 0, { fill: 's4/12', close: true }); }); V.cv([[-9, -9], [9, 9]], 's4', 1.8); V.cv([[-9, 9], [9, -9]], 's4', 1.8); if (p.g) for (let i = -7; i <= 7; i++) if (i) { const q = i * gm; V.cv([[q * b - L, q - L * b], [q * b + L, q + L * b]], 's7/30', 1); V.cv([[q - L * b, q * b - L], [q + L * b, q * b + L]], 's7/30', 1); } V.cv([[-L, -L * b], [L, L * b]], 's7', 2.4); V.cv([[-L * b, -L], [L * b, L]], 's7', 2.4); for (let i = -4; i <= 4; i++) if (i) { g.ci(V.X(i * gm), V.Y(i * gm * b), 3, 's7'); g.ci(V.X(i * gm * b), V.Y(i * gm), 3, 's7'); } const e = min(4.7, 4.2 / max(abs(b), 0.01)); V.tx("x'", e, e * b - 0.35, 's7', 15, 'center', 'middle', 700); V.tx("ct'", min(4.6, 4.2) * b + 0.38, 4.2, 's7', 15, 'center', 'middle', 700); s.E.forEach((q, i) => { const c = i ? 's2' : 's1'; V.cv([[q[0] - L, q[1] - L * b], [q[0] + L, q[1] + L * b]], c, 1.4, [5, 5]); V.dot(q[0], q[1], c, 9); V.tx(i ? 'B' : 'A', q[0], q[1], 'stage', 12, 'center', 'middle', 700); }); },
    read(s, p) { const [A, B] = s.E, a = lor(p.b, ...A), b = lor(p.b, ...B), dt = B[1] - A[1], dx = B[0] - A[0], s2 = dt * dt - dx * dx, t2 = b[1] - a[1], o = (q) => (abs(q) < 0.005 ? '동시' : q > 0 ? 'A가 먼저' : 'B가 먼저'); return [['정지 관찰자: Δx, cΔt', `${fx(dx, 1)}, ${fx(dt, 1)} (${o(dt)})`], ['움직이는 관찰자', `${fx(b[0] - a[0], 2)}, ${fx(t2, 2)} (${o(t2)})`], ['불변 간격 (cΔt)² − Δx²', fx(s2, 2)], ['관계', abs(s2) < 0.02 ? '빛으로만 연결됨' : s2 > 0 ? '인과 관계 가능' : '인과 관계 불가능']]; } },
  q: [['‘동시인 두 사건’에서 속력을 양수로 하면 움직이는 관찰자에게는 어느 사건이 먼저인가?', '진행 방향 쪽의 사건 B가 먼저다. $t\'=\\gamma(t-vx/c^2)$에서 $x$가 클수록 시각이 이르다.'], ['어떤 관찰자를 골라도 순서를 뒤집을 수 없는 두 사건의 조건은 무엇인가?', '한 사건이 다른 사건의 빛원뿔 안(노란 영역과 같은 기울기 안)에 있는 경우다. 원인이 결과보다 먼저라는 사실은 모든 관찰자에게 같다.']],
  x: R`## 직관
지도를 돌리면 동서 거리와 남북 거리가 섞이지만 두 점 사이의 거리는 그대로다. 관찰자가 바뀌는 것은 시공간에서의 회전과 비슷하며, 시간과 공간이 섞이고 간격이 그대로 남는다.
## 로런츠 변환
$$x'=\gamma(x-vt),\qquad t'=\gamma\left(t-\frac{vx}{c^2}\right),\qquad u'=\frac{u-v}{1-uv/c^2}$$
$v\ll c$이면 갈릴레이 변환 $x'=x-vt$, $t'=t$로 돌아간다. 속도 덧셈 식에 $u=c$를 넣으면 항상 $u'=c$다.
## 도표 읽기
- $ct'$축은 움직이는 관찰자의 세계선이다. $ct$축과 이루는 각은 $\tan\theta=v/c$다.
- $x'$축은 그 관찰자에게 $t'=0$인 사건들의 모임이며, $x$축에서 같은 각만큼 기운다.
- 어떤 사건에서 $x'$축과 평행한 선을 그으면 그 관찰자의 동시선이 된다(점선).
- 두 관찰자의 눈금 간격이 다르다. 보라색 점이 $x'$, $ct'$의 1 단위다.
## 불변 간격
$$(\Delta s)^2=(c\Delta t)^2-(\Delta x)^2$$
변환식을 대입하면 교차항이 상쇄되어 모든 관찰자에게 같은 값이 된다. 양수면 $\Delta s/c$가 고유 시간이다.`,
  lim: '공간을 1차원으로 줄였고 두 관찰자가 등속으로 움직이며 중력이 없다고 가정했다. 간격의 부호는 $(c\\Delta t)^2$을 양으로 하는 IB의 표기를 따랐다. 대학원 단계의 일반상대론 화면에서는 반대 부호를 쓴다.', next: ['relativistic-dynamics', 'geodesic'],
  terms: [['사건', 'event', '시공간의 한 점. 언제 어디서 일어났는지로 지정한다.'], ['세계선', 'worldline', '한 물체가 시공간에 그리는 경로.'], ['동시성의 상대성', 'relativity of simultaneity', '떨어진 두 사건의 동시 여부가 관찰자에 따라 달라지는 것.'], ['시공간 간격', 'spacetime interval', '모든 관성계에서 같은 값을 갖는 두 사건 사이의 양.'], ['빛원뿔', 'light cone', '한 사건에서 나온 빛이 도달하는 시공간의 경계.']],
  how: '로런츠 변환을 그대로 계산한다. 시간축은 $ct$로 표시해 빛의 세계선이 45°가 되게 했다.' },

{ id: 'relativistic-dynamics', t: '상대론적 가속과 에너지–운동량', en: 'relativistic dynamics', lv: 3, ib: [],
  s: '일정한 가속감을 유지하며 먼 별까지 가는 우주선에서, 속력이 광속에 막히는 동안 에너지와 시간 지연이 어떻게 커지는지 계산한다.',
  sim: { ar: [1.18, 0.6], re: true, p: { a: ['우주선 안에서 느끼는 가속도', 'g', 0.2, 3, 0.1, 1], d: ['목적지까지의 거리', '광년', 0, 6.4, 0.01, 1, { fmt: (v) => sig(10 ** v, 2) }] }, pre: [['가장 가까운 별(4.2광년)', { a: 1, d: 0.62 }], ['은하 중심(약 2.7만 광년)', { a: 1, d: 4.43 }], ['안드로메다(약 250만 광년)', { a: 1, d: 6.4 }]],
    init(p) { const d = 10 ** p.d; return { d, k: rocket(p.a, d) }; }, step(s, p, dt, api) { s.u = min(1, (s.u || 0) + dt / 11); if (s.u >= 1) api.stop(); },
    draw(g, s, p) { const { k, d } = s, [A, B] = g.rows(g.R, [0.2, 0.8], 10), ta = (s.u || 0) * k.tau, inv = (q) => (q < k.tau / 2 ? sinh(k.A * q) / k.A : k.T - sinh(k.A * (k.tau - q)) / k.A), t = inv(ta), x = k.x(t), y = A.y + A.h * 0.6, x0 = A.x + 14, x1 = A.x + A.w - 14, X = x0 + ((x1 - x0) * x) / d; g.ln(x0, y, x1, y, 'line', 2); g.ci(x0, y, 8, 's1'); g.ci(x1, y, 8, 's4'); g.tx('지구', x0 - 8, y + 19, 'ink', 12); g.tx(`${sig(d, 2)} 광년`, x1 + 8, y + 19, 'ink', 12, 'right'); const f = ta < k.tau / 2 ? 1 : -1; g.pl([[X + 13 * f, y - 13], [X - 9 * f, y - 20], [X - 9 * f, y - 6]], null, 0, { fill: 'ink', close: true }); if ((s.u || 0) < 1) g.pl([[X - 10 * f, y - 17], [X - (20 + 5 * sin(s.t * 40)) * f, y - 13], [X - 10 * f, y - 9]], null, 0, { fill: 's2', close: true });
      const [P, Q] = g.nar ? g.rows(B, [1, 1], 8) : g.cols(B, [1, 1]), V = g.plot(P, { x: [0, k.tau], y: [0, 1.12], xl: '우주선의 시계 (년)', yl: '지구에서 본 속력 v/c' }), pt = lin(0, k.tau, 240); V.hl(1, 's8', '광속', [5, 4], 'left'); V.cv(pt.map((q) => [q, k.v(inv(q))]), 's1', 2.6); V.cl(() => V.cv([[0, 0], [min(k.tau / 2, 1.15 / k.A), k.A * min(k.tau / 2, 1.15 / k.A)]], 'sub', 1.5, [5, 4])); V.dot(ta, k.v(t), 's1', 6); g.leg([['상대론', 's1'], ['뉴턴 v = at', 'sub', 1]], V.b.x + V.b.w, V.b.y - 11, 'right'); const pm = sinh((k.A * k.tau) / 2), pp = min(pm, 6), W = g.plot(Q, { x: [0, max(pp, 0.8) * 1.05], y: [0, sqrt(1 + (max(pp, 0.8) * 1.05) ** 2) * 1.05], xl: '운동량 p/(mc)', yl: '에너지 E/(mc²)' }); W.fn((q) => sqrt(1 + q * q), 's1', 2.6); W.fn((q) => q, 's4', 1.5, [5, 4]); W.fn((q) => 1 + (q * q) / 2, 'sub', 1.5, [5, 4]); const pn = sinh(k.A * min(ta, k.tau - ta)); if (pn <= W.x1) W.dot(pn, sqrt(1 + pn * pn), 's1', 6); g.leg([['E² = (pc)² + (mc²)²', 's1'], ['빛 E = pc', 's4', 1]], W.b.x + W.b.w, W.b.y + W.b.h - 12, 'right'); s.now = [t, ta, k.v(t)]; },
    read(s) { const [t, ta] = s.now || [0, 0], k = s.k; return [['지구의 시계', sig(t, 3) + ' 년'], ['우주선의 시계', sig(ta, 3) + ' 년'], ['중간 지점의 최대 γ', sig(k.gm, 3)], ['도착까지(지구, 우주선)', `${sig(k.T, 3)}년, ${sig(k.tau, 3)}년`]]; } },
  q: [['거리를 100배로 늘리면 우주선 안의 여행 시간도 100배가 되는가?', '먼 거리에서는 그렇지 않다. 우주선의 시간은 거리의 로그에 비례해 늘어난다. $\\tau\\approx\\frac{2c}{a}\\ln\\frac{ad}{c^2}$이기 때문이다.'], ['엔진이 일정한 힘으로 계속 미는데 속력이 더 이상 거의 늘지 않으면 일은 어디로 가는가?', '운동 에너지는 계속 늘어난다. $E=\\gamma mc^2$에서 $v$가 $c$에 가까워져도 $\\gamma$에는 한계가 없다.']],
  x: R`## 직관
속력은 광속에 막히지만 에너지와 운동량에는 한계가 없다. 광속에 가까워질수록 같은 일이 속력 대신 $\gamma$를 키운다.
## 4-벡터
고유 시간 $\tau$로 미분하면 모든 관찰자에게 같은 규칙으로 변환되는 양을 얻는다.
$$u^\mu=\frac{dx^\mu}{d\tau}=\gamma(c,\vec v),\qquad p^\mu=mu^\mu=\left(\frac Ec,\vec p\right)$$
$p^\mu$의 불변 길이를 계산하면
$$E^2=(pc)^2+(mc^2)^2,\qquad \vec p=\gamma m\vec v,\qquad E=\gamma mc^2$$
이다. 작은 속력에서 $E\approx mc^2+\frac12mv^2$이고, 질량이 없으면 $E=pc$다. 충돌에서는 전체 4-운동량이 보존되며, 만들어진 입자의 질량은 붕괴 생성물의 $\sqrt{(\sum E)^2-(\sum\vec pc)^2}/c^2$으로 구한다.
## 일정한 고유 가속도
우주선의 순간 정지계에서 가속도가 $a$로 일정하면 $\dfrac{d(\gamma v)}{dt}=a$이다. 적분하면
$$v=\frac{at}{\sqrt{1+(at/c)^2}},\qquad x=\frac{c^2}{a}\left(\cosh\frac{a\tau}{c}-1\right),\qquad t=\frac ca\sinh\frac{a\tau}{c}$$
이다. 세계선이 쌍곡선이어서 쌍곡선 운동이라 한다. 절반은 가속, 절반은 감속하는 여행이 화면의 경우다.`,
  lim: '연료를 고려하지 않았다. 광자를 뿜는 이상적인 로켓도 1g로 4.2광년을 가속·감속하며 가려면 처음 질량이 나중 질량의 약 38배여야 하며, 거리가 늘면 이 비가 급격히 커진다. 우주 팽창과 성간 물질의 영향도 무시했으므로 수백만 광년의 결과는 특수상대론의 수학적 결과로만 보아야 한다.', next: ['geodesic', 'friedmann'],
  terms: [['4-벡터', 'four-vector', '로런츠 변환에서 시공간 좌표와 같은 방식으로 변하는 네 성분의 양.'], ['고유 가속도', 'proper acceleration', '순간 정지계에서 잰 가속도. 가속도계가 표시하는 값이다.'], ['정지 에너지', 'rest energy', '정지한 물체가 가진 에너지 $mc^2$.'], ['불변 질량', 'invariant mass', '계의 전체 에너지와 운동량에서 구한, 모든 기준계에서 같은 질량.']],
  how: '쌍곡선 운동의 정확한 식을 쓴다. $1g=1.032$ 광년/년²이며 화면은 우주선의 시간에 맞추어 진행한다.' },

{ id: 'friedmann', t: '프리드만 우주론', en: 'Friedmann cosmology', lv: 4, ib: [],
  s: '물질과 암흑에너지의 양을 바꾸며 우주의 팽창 역사를 적분하고, 나이와 운명이 어떻게 정해지는지 확인한다.',
  sim: { ar: [1.16, 0.58], re: true, p: { m: ['물질 Ω_m', '', 0, 2.5, 0.005, 0.315, { d: 3 }], l: ['암흑에너지 Ω_Λ', '', -0.5, 1.5, 0.005, 0.685, { d: 3 }], H: ['허블 상수 H_0', 'km/s/Mpc', 60, 80, 0.2, 67.4, { d: 1 }] }, pre: [['표준 모형(ΛCDM)', { m: 0.315, l: 0.685, H: 67.4 }], ['물질만, 평탄', { m: 1, l: 0, H: 67.4 }], ['다시 수축', { m: 2.2, l: 0, H: 67.4 }], ['텅 빈 우주', { m: 0, l: 0, H: 67.4 }]],
    init(p) { const c = cosmos(p.m, p.l, p.m || p.l ? 9e-5 : 0), r = cosmos(0.315, 0.685), g = new RNG(4), tH = 977.792 / p.H; return { c, r, tH, G: range(46, () => [g.u() * 2 - 1, g.u() * 2 - 1, 2 + g.u() * 3]), t0: c.b.zero ? -c.b.end * tH : c.P[0][0] * tH, t1: min(c.P[c.P.length - 1][0] * tH, 32) }; }, step(s, p, dt) { s.u = mod((s.u ?? 0) + dt / 13, 1); },
    draw(g, s, p) { const [A, B] = g.split(0.44), T = s.t0 + (s.t1 - s.t0) * (s.u ?? 0), P = s.c.P, tt = T / s.tH; let i = P.findIndex((q) => q[0] >= tt); if (i < 1) i = 1; const a = P[i - 1][1] + ((P[i][1] - P[i - 1][1]) * (tt - P[i - 1][0])) / (P[i][0] - P[i - 1][0] || 1), z = min(A.w, A.h), cx = A.x + A.w / 2, cy = A.y + z / 2, S = (z / 2) * 0.62 * max(a, 0.001); g.clip({ x: cx - z / 2, y: cy - z / 2, w: z, h: z }, () => { for (let k = -8; k <= 8; k++) { const q = k * 0.25 * S; if (abs(q) < z) { g.ln(cx + q, cy - 2 * S, cx + q, cy + 2 * S, 'grid', 1); g.ln(cx - 2 * S, cy + q, cx + 2 * S, cy + q, 'grid', 1); } } const h = clamp((1 / max(a, 0.05) - 1) / 6, 0, 1); for (const q of s.G) g.ci(cx + q[0] * S * 1.9, cy + q[1] * S * 1.9, q[2], h > 0.45 ? 's2' : h > 0.12 ? 's4' : 's1'); if (a < 0.03) g.ci(cx, cy, 30, 's4/80'); }); g.re(cx - z / 2, cy - z / 2, z, z, null, 'line', 1); g.tx(`척도 인자 a = ${fx(a, 2)}`, cx, cy + z / 2 - 13, 'ink', 13, 'center', 'middle', 700, true);
      const V = g.plot(B, { x: [min(-14.8, s.t0) - 0.6, 32], y: [0, 3.2], xl: '현재로부터의 시간 (10억 년)', yl: '척도 인자 a (현재 = 1)' }); V.cv(s.r.P.map((q) => [q[0] * s.tH, q[1]]), 'sub', 1.5, [5, 4]); V.cv(P.map((q) => [q[0] * s.tH, q[1]]), 's1', 2.8); V.vl(0, 'sub', '현재'); V.dot(T, min(a, 3.2), 's2', 6); g.leg([['설정한 우주', 's1'], ['표준 모형', 'sub', 1]], V.b.x + V.b.w, V.b.y - 11, 'right'); },
    read(s, p) { const c = s.c, k = c.Ok; return [['우주의 나이', c.b.zero ? fx(c.b.end * s.tH * 10, 1) + '억 년' : c.b.bounce ? '빅뱅이 없는 해' : '계산 범위 밖', c.b.zero ? '' : 'warn'], ['공간의 곡률 Ω_k', `${fx(k, 3)} (${abs(k) < 0.004 ? '평탄' : k > 0 ? '열린 공간' : '닫힌 공간'})`], ['현재의 팽창', c.q0 < 0 ? '가속' : '감속'], ['미래', c.a.zero ? fx(c.a.end * s.tH * 10, 0) + '억 년 뒤 수축' : '계속 팽창']]; } },
  q: [['암흑에너지를 0으로, 물질을 1로 하면 우주의 나이는 표준 모형보다 많은가, 적은가?', '적다. 과거의 팽창이 더 빨랐다가 감속한 것이 되어 약 97억 년이 나온다. 가장 오래된 별의 나이와 맞지 않아 암흑에너지를 지지하는 근거의 하나가 되었다.'], ['닫힌 공간(Ω_k < 0)이면 반드시 다시 수축하는가?', '암흑에너지가 없으면 그렇다. 양의 우주상수가 충분하면 닫힌 우주도 영원히 팽창한다. 기하와 운명은 별개의 문제다.']],
  x: R`## 직관
은하가 공간 속을 달아나는 것이 아니라 공간 자체가 늘어난다. 멀리 있을수록 사이의 공간이 많아 더 빨리 멀어진다. 얼마나 빨리 늘어나는지는 안에 든 에너지가 정한다.
## 계량
균일하고 등방적인 시공간은 척도 인자 하나로 기술된다.
$$ds^2=-c^2dt^2+a(t)^2\left[\frac{dr^2}{1-kr^2}+r^2d\Omega^2\right],\qquad 1+z=\frac{1}{a}$$
## 프리드만 방정식
이 계량과 완전 유체의 에너지–운동량 텐서를 아인슈타인 방정식 $G_{\mu\nu}+\Lambda g_{\mu\nu}=\frac{8\pi G}{c^4}T_{\mu\nu}$에 넣으면
$$\left(\frac{\dot a}{a}\right)^2=\frac{8\pi G}{3}\rho-\frac{kc^2}{a^2}+\frac{\Lambda c^2}{3},\qquad \frac{\ddot a}{a}=-\frac{4\pi G}{3}\left(\rho+\frac{3p}{c^2}\right)+\frac{\Lambda c^2}{3}$$
를 얻는다. 에너지 보존 $\dot\rho=-3\frac{\dot a}{a}(\rho+p/c^2)$에서 물질은 $a^{-3}$, 복사는 $a^{-4}$, 우주상수는 일정하게 변한다. 현재 값으로 나누면
$$H^2=H_0^2\left[\Omega_ra^{-4}+\Omega_ma^{-3}+\Omega_ka^{-2}+\Omega_\Lambda\right],\qquad t_0=\int_0^1\frac{da}{aH}$$
이다. $a$가 작을 때는 복사, 이어서 물질, 마지막에 $\Lambda$가 지배한다.
## 가속 팽창
$\ddot a>0$이려면 $p<-\rho c^2/3$인 성분이 필요하다. 1998년의 초신성 관측이 이를 지지했고, 우주배경복사와 은하 분포도 같은 매개변수를 가리킨다.`,
  lim: '큰 규모에서 완전히 균일하다고 가정했다. 암흑에너지를 시간에 따라 변하지 않는 우주상수로 두었으나 그 정체는 알려져 있지 않다. 우주배경복사와 근거리 거리 측정에서 얻은 $H_0$가 서로 어긋나는 문제(허블 긴장)도 해결되지 않았다. 아주 초기에는 양자중력이 필요하다.', next: ['higgs'],
  terms: [['척도 인자', 'scale factor', '우주의 상대적 크기를 나타내는 시간의 함수. 현재를 1로 둔다.'], ['적색편이', 'cosmological redshift', '팽창으로 빛의 파장이 늘어난 비율. $1+z=1/a$'], ['임계 밀도', 'critical density', '공간이 평탄해지는 밀도 $3H^2/8\\pi G$.'], ['암흑에너지', 'dark energy', '가속 팽창을 일으키는, 음의 압력을 가진 성분의 통칭.']],
  how: '가속도 방정식을 현재에서 과거와 미래로 4차 룽게–쿠타법으로 적분한다. 복사는 $\\Omega_r=9\\times10^{-5}$로 고정했고, 텅 빈 우주에서만 0으로 두었다. 기본값은 플랑크 위성 2018년 결과에 가까운 값이다.' },
];

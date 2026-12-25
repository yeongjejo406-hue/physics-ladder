import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, rk4, range, lin, fx, sig, mod, atan2, acos, cam } from '../core/util.js';
const R = String.raw;
const qmul = (a, b) => [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2], a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]];
const qrot = (q, v) => { const [w, x, y, z] = q, [a, b, c] = v, t = [2 * (y * c - z * b), 2 * (z * a - x * c), 2 * (x * b - y * a)]; return [a + w * t[0] + y * t[2] - z * t[1], b + w * t[1] + z * t[0] - x * t[2], c + w * t[2] + x * t[1] - y * t[0]]; };
const orbit = (s, p, x, y, ph) => { if (ph === 0) s.o = [x, y]; else if (s.o) { s.yaw += (x - s.o[0]) * 0.008; s.pit = clamp(s.pit + (y - s.o[1]) * 0.006, -1.4, 1.4); s.o = [x, y]; } };
const ball = (g, cx, cy, r) => { g.ci(cx, cy, r, 'grid/60', 'line', 1.2); };
export default [
{ id: 'lever', t: '지레와 돌림힘', en: 'lever and torque', lv: 1, ib: ['A.4'],
  s: '막대가 어느 쪽으로 기우는지는 힘의 크기만이 아니라 받침점까지의 거리에도 달려 있음을 확인한다.',
  sim: { ar: [0.82, 0.5], p: { m1: ['왼쪽 추', 'kg', 0.5, 6, 0.5, 4], d1: ['왼쪽 거리', 'm', 0.2, 2, 0.1, 1], m2: ['오른쪽 추', 'kg', 0.5, 6, 0.5, 2], d2: ['오른쪽 거리', 'm', 0.2, 2, 0.1, 1.5] }, pre: [['평형', { m1: 4, d1: 1, m2: 2, d2: 2 }], ['작은 추로 들기', { m1: 6, d1: 0.5, m2: 2, d2: 1.8 }]],
    init: () => ({ a: 0, w: 0 }), step(s, p, dt) { const G = 9.81, I = p.m1 * p.d1 ** 2 + p.m2 * p.d2 ** 2 + 2, n = 4, L = 15 * DEG; for (let i = 0; i < n; i++) { const t = (p.m2 * p.d2 - p.m1 * p.d1) * G * cos(s.a) * 0.35; s.w += ((t - 5 * s.w) / I) * (dt / n); s.a += s.w * (dt / n); if (abs(s.a) > L) { s.a = clamp(s.a, -L, L); s.w = 0; } } if (abs(p.m2 * p.d2 - p.m1 * p.d1) < 1e-9) { s.a *= 0.96; } },
    draw(g, s, p) {
      const V = g.view(g.R, [-2.5, 2.5], [-1.3, 1.6]), X0 = V.X(0), Y0 = V.Y(0), S = V.sx, P = (d, h = 0) => [X0 + (d * cos(s.a) + h * sin(s.a)) * S, Y0 + (d * sin(s.a) - h * cos(s.a)) * S], gy = V.Y(-0.75); g.ln(g.R.x, gy, g.R.x + g.R.w, gy, 'line', 2); g.pl([[X0, Y0], [X0 - 0.35 * S, gy], [X0 + 0.35 * S, gy]], 'sub', 2, { close: true, fill: 'grid' });
      g.pl([P(-2.2), P(2.2)], 'ink', 6); for (let d = -2; d <= 2; d += 0.5) { const a = P(d, 0.0), b = P(d, -0.09); g.ln(...a, ...b, 'sub', 1.5); }
      const D = (d, m, c) => { const z = 0.16 + 0.055 * m, q = P(d, 0.03 + z), w = z * S * 2; g.c.save(); g.c.translate(...q); g.c.rotate(s.a); g.re(-w / 2, -w / 2, w, w, c, null, 0, 4); g.tx(fx(m, 1), 0, 0, 'stage', 12, 'center', 'middle', 700); g.c.restore(); const f = P(d); g.ar(f[0], f[1] + 8, f[0], f[1] + 8 + m * 13, c, 3, `${fx(m * 9.81, 0)} N`); }; D(-p.d1, p.m1, 's1'); D(p.d2, p.m2, 's2');
      const t1 = p.m1 * p.d1 * 9.81, t2 = p.m2 * p.d2 * 9.81, k = 0.9 / max(t1, t2); g.arc(X0, Y0, 0.62 * S, PI + 0.25, PI + 0.25 + t1 * k * 1.2, 's1', 5); g.arc(X0, Y0, 0.62 * S, -0.25 - t2 * k * 1.2, -0.25, 's2', 5);
      for (const [a, b, c] of [[-p.d1, 0, 's1'], [0, p.d2, 's2']]) { const y = min(gy + 58, g.H - 26); g.ln(V.X(a), y, V.X(b), y, c, 2); g.ln(V.X(a), y - 5, V.X(a), y + 5, c, 2); g.ln(V.X(b), y - 5, V.X(b), y + 5, c, 2); g.tx(`${fx(b - a, 1)} m`, V.X((a + b) / 2), y + 13, 'ink', 12, 'center'); }
    },
    read(s, p) { const a = p.m1 * p.d1 * 9.81, b = p.m2 * p.d2 * 9.81; return [['왼쪽 돌림힘', fx(a, 1) + ' N·m'], ['오른쪽 돌림힘', fx(b, 1) + ' N·m'], ['상태', abs(a - b) < 0.05 ? '평형' : a > b ? '왼쪽으로 기움' : '오른쪽으로 기움']]; } },
  q: [['추의 무게가 왼쪽이 2배라면, 오른쪽 거리는 왼쪽의 몇 배여야 평형인가?', '2배다. 힘과 거리의 곱이 같아야 하므로 서로 반비례한다.'], ['긴 쪽을 작은 힘으로 눌러 무거운 물체를 들면 일도 줄어드는가?', '줄지 않는다. 힘이 작아진 만큼 더 긴 거리를 눌러야 하므로 한 일은 같다.']],
  x: R`## 직관
문을 밀 때 경첩에서 먼 손잡이를 미는 것이 쉽다. 같은 힘이라도 회전축에서 멀수록 회전시키는 효과가 크다.
## 원리
회전시키는 효과를 돌림힘이라 하고, 힘의 크기와 받침점에서 힘까지의 수직 거리를 곱해 나타낸다.
$$\text{돌림힘}=\text{힘}\times\text{거리}$$
양쪽 돌림힘이 같으면 막대는 회전하지 않는다. 이를 지레의 원리라 한다.
$$F_1d_1=F_2d_2$$
## 일의 원리
지레는 힘을 줄여 주지만 일을 줄여 주지는 않는다. 양쪽 끝이 움직인 거리의 비가 팔 길이의 비와 같기 때문이다.`,
  lim: '평형인지 아닌지만 다루었다. 평형이 아닐 때 얼마나 빨리 회전하는지 알려면 질량이 축에서 얼마나 떨어져 있는지, 곧 관성모멘트가 필요하다.', next: ['rolling'],
  terms: [['돌림힘', 'torque', '물체를 회전시키는 효과. 힘과 회전축까지의 수직 거리의 곱이며 토크라고도 한다.'], ['받침점', 'fulcrum', '지레가 회전하는 중심점.'], ['일의 원리', 'principle of work', '이상적인 도구를 써도 필요한 일의 양은 변하지 않는다는 원리.']],
  how: '막대의 질량을 무시하고, 기울어지는 속도는 보기 쉽도록 느리게 조절했다. 돌림힘 값은 막대가 수평일 때의 값이다.' },

{ id: 'rolling', t: '관성모멘트와 굴림운동', en: 'rolling and moment of inertia', lv: 2, ib: ['A.4'],
  s: '질량과 반지름이 같아도 질량이 어디에 분포하는지에 따라 경사면을 내려오는 순서가 달라진다.',
  sim: { ar: [1.02, 0.58], re: true, p: { a: ['경사각', '°', 5, 35, 1, 18], mu: ['마찰계수', '', 0.05, 1, 0.05, 0.6], L: ['경사면 길이', 'm', 1, 5, 0.5, 3] }, pre: [['미끄러지는 경우', { a: 35, mu: 0.1 }]],
    init(p) { const G = 9.81, t = p.a * DEG, S = [['상자(무마찰)', 0, 's5'], ['속이 찬 구', 0.4, 's1'], ['원판', 0.5, 's3'], ['속 빈 구', 2 / 3, 's4'], ['고리', 1, 's2']]; return { S: S.map(([n, c, k], i) => { const roll = i === 0 || tan(t) <= (p.mu * (1 + c)) / c, a = i === 0 ? G * sin(t) : roll ? (G * sin(t)) / (1 + c) : G * (sin(t) - p.mu * cos(t)), al = i === 0 ? 0 : roll ? a : (p.mu * G * cos(t)) / c; return { n, c, k, a, al, roll, T: sqrt((2 * p.L) / a) }; }) }; },
    step(s, p, dt, api) { if (s.t > s.S[4].T + 0.3) api.stop(); },
    draw(g, s, p) {
      const r = g.R, th = p.a * DEG, gap = g.nar ? 36 : 40, n = 5, w = r.w - 12, Lp = min((w - 20) / cos(th), (r.h - gap * n - 14) / max(sin(th), 0.05)), x0 = r.x + 18 + (w - 20 - Lp * cos(th)) / 2, y0 = r.y + (r.h - Lp * sin(th) - gap * (n - 1)) / 2 + 6, R0 = g.nar ? 11 : 13;
      s.S.forEach((o, i) => { const ya = y0 + i * gap, xb = x0 + Lp * cos(th), yb = ya + Lp * sin(th); g.ln(x0, ya, xb, yb, 'line', 2); const tt = min(s.t, o.T), d = 0.5 * o.a * tt * tt, u = d / p.L, X = x0 + u * Lp * cos(th) + R0 * sin(th), Y = ya + u * Lp * sin(th) - R0 * cos(th), phi = (0.5 * o.al * tt * tt) / 0.09; if (i === 0) { g.c.save(); g.c.translate(X, Y); g.c.rotate(th); g.re(-R0, -R0, 2 * R0, 2 * R0, o.k, null, 0, 2); g.c.restore(); } else { const hollow = i >= 3; g.ci(X, Y, R0 - (hollow ? 2 : 0), hollow ? 'stage' : o.k, hollow ? o.k : null, 4); if (i === 3) g.ci(X, Y, R0 - 2, o.k + '/30'); g.ln(X, Y, X + (R0 - 2) * cos(phi), Y + (R0 - 2) * sin(phi), hollow ? o.k : 'stage', 2.5); }
        g.tx(`${o.n}${i && !o.roll ? ' (미끄러짐)' : ''}`, x0 + Lp * cos(th) - 20, yb + 9, 'ink', 11.5, 'right', 'middle', 500, true); if (s.t >= o.T) g.tx(`${fx(o.T, 2)} s`, x0 + 4, ya + 13, 'ink', 12, 'left', 'middle', 700, true); });
    },
    read: (s) => s.S.slice(1).map((o) => [o.n, fx(o.a, 2) + ' m/s²']) },
  q: [['구의 질량을 10배로 늘리면 도착 시간은 달라지는가?', '달라지지 않는다. 가속도 식에서 질량과 반지름이 모두 약분되고 모양을 나타내는 계수 $c$만 남는다.'], ['경사가 가파르고 마찰이 작을 때 고리와 구 중 어느 쪽이 먼저 미끄러지기 시작하는가?', '고리다. 관성모멘트가 클수록 구르게 하는 데 더 큰 마찰력이 필요하다. 조건은 $\\tan\\theta\\le\\mu_s\\frac{1+c}{c}$이다.']],
  x: R`## 직관
내려오면서 잃은 위치 에너지는 앞으로 가는 운동과 도는 운동으로 나뉜다. 질량이 바깥에 있을수록 도는 데 에너지를 많이 써서 느리다.
## 정의
$$I=\sum_i m_ir_i^2=c\,mR^2,\qquad \tau=I\alpha,\qquad L=I\omega$$
$c$는 모양이 정한다. 속이 찬 구 2/5, 원판 1/2, 속 빈 구 2/3, 고리 1이다.
## 유도
미끄러지지 않는 조건은 $v=\omega R$이다. 두 식
$$mg\sin\theta-f=ma,\qquad fR=I\alpha=c\,mR^2\cdot\frac{a}{R}$$
에서 마찰력 $f=c\,ma$를 소거하면
$$a=\frac{g\sin\theta}{1+c}$$
를 얻는다. 필요한 마찰력 $f=\dfrac{c}{1+c}mg\sin\theta$가 최대 정지 마찰력 $\mu_s mg\cos\theta$를 넘으면 미끄러진다.
## 에너지로 확인
$mgh=\frac12mv^2(1+c)$이므로 $v^2=\dfrac{2gh}{1+c}$이고, 위의 가속도와 일치한다. 구를 때의 정지 마찰력은 접촉점이 순간적으로 멈춰 있어 일을 하지 않는다.`,
  lim: '회전축의 방향이 변하지 않는 경우만 다루었다. 팽이처럼 축이 움직이면 각운동량을 벡터로 다뤄야 한다. 정지·운동 마찰계수를 같은 값으로 두고 구름 저항을 무시했다.', next: ['gyroscope', 'intermediate-axis'],
  terms: [['관성모멘트', 'moment of inertia', '회전 운동의 변화에 저항하는 정도. 질량과 축까지 거리 제곱의 곱을 모두 더한 값이다.'], ['각운동량', 'angular momentum', '외부 돌림힘이 없으면 보존되는 회전 운동의 양. 고정축에서는 $L=I\\omega$다.'], ['각충격량', 'angular impulse', '돌림힘을 시간에 대해 적분한 값. 각운동량의 변화량과 같다.'], ['미끄러짐 없는 굴림', 'rolling without slipping', '접촉점의 속도가 0이어서 $v=\\omega R$이 성립하는 굴림.']],
  how: '각 물체의 가속도를 위 식으로 구해 등가속도 공식으로 움직인다. 회전 각도는 보기 쉽게 확대한 반지름 기준이다.' },

{ id: 'gyroscope', t: '팽이의 세차와 장동', en: 'precession and nutation', lv: 3, ib: [],
  s: '기울어진 팽이가 쓰러지지 않고 옆으로 도는 이유를 각운동량 벡터의 변화로 보고, 단순한 세차 공식이 언제 맞는지 확인한다.',
  sim: { pan: 'pan-y', ar: [1.05, 0.62], re: true, hint: '화면을 옆으로 끌면 보는 방향이 바뀐다.', p: { f: ['자전 속력', '회전/초', 4, 60, 1, 30], th: ['처음 기울기', '°', 10, 85, 1, 50], r: ['시작 방식', { drop: '가만히 놓기', push: '세차 속도로 밀기' }, 'drop'] }, pre: [['느린 팽이', { f: 9, th: 35, r: 'drop' }], ['부드러운 세차', { f: 40, th: 55, r: 'push' }]],
    init(p) { const m = 0.1, l = 0.05, r = 0.04, I3 = 0.5 * m * r * r, I1 = 0.25 * m * r * r + m * l * l, w = p.f * TAU, k = m * 9.81 * l, th = p.th * DEG; let f = 0; if (p.r === 'push') { const A = I1 * cos(th), B = I3 * w, D = B * B - 4 * A * k; f = abs(A) < 1e-9 ? k / B : D > 0 ? (B - sqrt(D)) / (2 * A) : k / B; } return { y: [th, 0, 0, 0], I1, I3, w, k, pf: (I1 * sin(th) ** 2) * f + I3 * w * cos(th), f0: f, tr: [], yaw: 0.5, pit: 0.38, lo: th, hi: th, ph: 0 }; },
    drag: orbit,
    F(s, y) { const S = sin(y[0]), c = cos(y[0]), f = (s.pf - s.I3 * s.w * c) / (s.I1 * S * S || 1e-9); return [y[1], S * c * f * f - ((s.I3 * s.w) / s.I1) * f * S + (s.k / s.I1) * S, f, s.w - f * c]; },
    step(s, p, dt, api) { const n = Math.ceil(dt / 0.0004), h = dt / n; for (let i = 0; i < n; i++) { s.y = rk4(s.y, (u) => this.F(s, u), h); if (s.y[0] > 100 * DEG) { s.fall = true; api.stop(); return; } } s.lo = min(s.lo, s.y[0]); s.hi = max(s.hi, s.y[0]); s.tr.push([s.y[0], s.y[2]]); if (s.tr.length > 900) s.tr.shift(); },
    draw(g, s, p) {
      const V = g.view(g.R, [-1.15, 1.15], [-0.35, 1.3]), C = cam(s.yaw, s.pit), P = (v) => { const q = C(...v); return [V.X(q[0]), V.Y(q[1])]; }, [th, , ph, ps] = s.y, ax = (t, f, r = 1) => [r * sin(t) * cos(f), r * sin(t) * sin(f), r * cos(t)];
      g.pl(lin(0, TAU, 60).map((a) => P([0.8 * cos(a), 0.8 * sin(a), 0])), 'line', 1.2); g.ln(...P([0, 0, 0]), ...P([0, 0, 1.15]), 'line', 1.2, [4, 4]); g.pl(s.tr.map(([t, f]) => P(ax(t, f, 1.1))), 's2', 1.8);
      const e = ax(th, ph), u = [cos(th) * cos(ph), cos(th) * sin(ph), -sin(th)], v = [-sin(ph), cos(ph), 0], ring = (r, z, a) => { const c = r * cos(a), d = r * sin(a); return P([e[0] * z + u[0] * c + v[0] * d, e[1] * z + u[1] * c + v[1] * d, e[2] * z + u[2] * c + v[2] * d]); };
      g.ln(...P([0, 0, 0]), ...P(ax(th, ph, 1.1)), 'ink', 4); g.pl(lin(0, TAU, 50).map((a) => ring(0.56, 0.7, a)), 's1', 3, { fill: 's1/35', close: true }); for (let i = 0; i < 4; i++) g.ln(...ring(0, 0.7, 0), ...ring(0.54, 0.7, ps * 0.12 + (i * PI) / 2), i ? 's1' : 's2', i ? 1.5 : 3); g.ci(...P([0, 0, 0]), 5, 'ink');
      g.ar(...P(ax(th, ph, 1.1)), ...P(ax(th, ph, 1.1 + min(0.45, p.f / 100))), 's3', 3, 'L'); const c0 = P(ax(th, ph, 0.7)); g.ar(c0[0], c0[1], c0[0], c0[1] + 34, 's8', 2.5, 'mg'); const tq = 0.32; g.ar(...P(ax(th, ph, 1.1)), ...P([ax(th, ph, 1.1)[0] + v[0] * tq, ax(th, ph, 1.1)[1] + v[1] * tq, ax(th, ph, 1.1)[2]]), 's4', 2.5, 'τ');
      if (s.fall) g.tx('자전이 느려 쓰러짐', g.W / 2, 22, 'ink', 14, 'center', 'middle', 700, true);
    },
    read(s) { const o = s.k / (s.I3 * s.w), a = s.t > 0.2 ? s.y[2] / s.t : 0; return [['평균 세차 각속도', fx(a, 2) + ' rad/s'], ['근사식 mgl/(I_3ω)', fx(o, 2) + ' rad/s'], ['장동 폭', fx((s.hi - s.lo) / DEG, 1) + '°'], ['장동 진동수(근사)', fx((s.I3 * s.w) / s.I1 / TAU, 1) + ' Hz']]; } },
  q: [['자전 속력을 2배로 하면 세차 각속도는 빨라지는가, 느려지는가?', '약 절반으로 느려진다. 각운동량이 클수록 같은 돌림힘이 방향을 바꾸는 비율이 작다.'], ['‘가만히 놓기’에서 꼭대기의 궤적에 뾰족한 점이 생기는 이유는 무엇인가?', '놓는 순간 세차 속도가 0이므로 먼저 떨어지기 시작하고, 떨어지며 세차가 생겨 다시 올라온다. 이 끄덕임이 장동이다.']],
  x: R`## 직관
중력의 돌림힘은 팽이를 눕히는 방향이 아니라 옆을 향한다. 돌림힘은 각운동량에 더해지는 벡터이므로, 이미 큰 각운동량이 있으면 크기는 거의 그대로이고 방향만 옆으로 돈다.
## 빠른 팽이 근사
$$\vec\tau=\frac{d\vec L}{dt},\qquad |d\vec L|=L\sin\theta\,d\phi=mgl\sin\theta\,dt\;\Rightarrow\;\Omega\approx\frac{mgl}{I_3\omega_3}$$
기울기 $\theta$가 약분되므로 빠른 팽이의 세차 속도는 기울기와 거의 무관하다.
## 정확한 운동
대칭 팽이의 라그랑지언에는 $\phi$와 $\psi$가 나타나지 않아 두 운동량 $p_\phi,p_\psi=I_3\omega_3$이 보존된다. 남는 방정식은 하나다.
$$I_1\ddot\theta=I_1\dot\phi^2\sin\theta\cos\theta-I_3\omega_3\dot\phi\sin\theta+mgl\sin\theta$$
기울기가 유효 퍼텐셜 안에서 진동하는 것이 장동이고, 빠른 팽이에서 그 각진동수는 약 $I_3\omega_3/I_1$이다.
## 근사의 조건
일정한 기울기의 세차가 존재하려면 $(I_3\omega_3)^2\ge4I_1mgl\cos\theta$여야 한다. 자전이 이보다 느리면 쓰러진다.`,
  lim: '축 대칭이고 받침점이 고정된 팽이이며 마찰로 자전이 느려지는 효과를 뺐다. 세 관성모멘트가 모두 다른 물체에서는 전혀 다른 불안정성이 나타난다.', next: ['intermediate-axis', 'geometric-phase'],
  terms: [['세차 운동', 'precession', '돌림힘 때문에 회전축의 방향이 일정한 축 둘레로 도는 운동.'], ['장동', 'nutation', '세차 중에 회전축의 기울기가 주기적으로 끄덕이는 운동.'], ['오일러 각', 'Euler angles', '강체의 방향을 나타내는 세 각도. 세차각, 장동각, 자전각으로 쓴다.'], ['유효 퍼텐셜', 'effective potential', '보존량을 대입해 여러 변수 문제를 한 변수 문제로 줄였을 때의 퍼텐셜.']],
  how: '질량 100 g, 반지름 4 cm인 원판이 받침점에서 5 cm 떨어진 경우를 4차 룽게–쿠타법으로 적분한다. 화면의 바퀴살은 실제보다 느리게 그린다.' },

{ id: 'intermediate-axis', t: '중간축 정리', en: 'intermediate axis theorem', lv: 3, ib: [],
  s: '외력이 없는데도 중간 관성모멘트 축으로 돌린 물체가 주기적으로 뒤집히는 이유를 각운동량 구면 위의 궤적으로 본다.',
  sim: { pan: 'pan-y', ar: [1.16, 0.55], re: true, hint: '화면을 옆으로 끌면 보는 방향이 바뀐다.', p: { ax: ['회전축', { 1: '최소 관성축', 2: '중간 관성축', 3: '최대 관성축' }, '2'], e: ['처음 흔들림', '°', 0.1, 10, 0.1, 1.5], b: ['가운데 변의 길이', '', 0.9, 2.8, 0.1, 2] },
    init(p) { const d = [3, p.b, 0.6], I = [d[1] ** 2 + d[2] ** 2, d[0] ** 2 + d[2] ** 2, d[0] ** 2 + d[1] ** 2].map((x) => x / 12), e = p.e * DEG, i = +p.ax - 1, L = [0, 0, 0]; L[i] = cos(e); L[(i + 1) % 3] = sin(e) * 0.8; L[(i + 2) % 3] = sin(e) * 0.6; const k = 6 * I[i], w = L.map((x, j) => (x * k) / I[j]); return { d, I, w, q: [1, 0, 0, 0], yaw: 0.7, pit: 0.3, tr: [], L0: L.map((x) => x * k), i, fl: [], sg: 1, E0: w.reduce((a, x, j) => a + (I[j] * x * x) / 2, 0) }; },
    drag: orbit,
    step(s, p, dt) { const I = s.I, n = 6, h = dt / n, f = (y) => { const [a, b, c, q0, q1, q2, q3] = y, dq = qmul([q0, q1, q2, q3], [0, a, b, c]).map((x) => x / 2); return [((I[1] - I[2]) / I[0]) * b * c, ((I[2] - I[0]) / I[1]) * c * a, ((I[0] - I[1]) / I[2]) * a * b, ...dq]; }; for (let k = 0; k < n; k++) { const y = rk4([...s.w, ...s.q], f, h); s.w = y.slice(0, 3); const m = hypot(...y.slice(3)); s.q = y.slice(3).map((x) => x / m); } s.tr.push(s.w.map((x, j) => x * I[j])); if (s.tr.length > 700) s.tr.shift(); const sg = Math.sign(s.w[s.i]); if (sg !== s.sg) { s.fl.push(s.t); s.sg = sg; } },
    draw(g, s, p) {
      const [A, B] = g.split(0.56), C = cam(s.yaw, s.pit), V = g.view(A, [-1.9, 1.9], [-1.7, 1.7]), Lm = hypot(...s.L0), z = s.L0.map((x) => x / Lm);
      // 각운동량 방향을 화면 위쪽으로 맞춘다
      const up = z, a = abs(up[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0], cr = (u, v) => [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]; let e1 = cr(a, up); const n1 = hypot(...e1); e1 = e1.map((x) => x / n1); const e2 = cr(up, e1), W = (v) => { const r = qrot(s.q, v); return [r[0] * e1[0] + r[1] * e1[1] + r[2] * e1[2], r[0] * e2[0] + r[1] * e2[1] + r[2] * e2[2], r[0] * up[0] + r[1] * up[1] + r[2] * up[2]]; };
      const [x, y, zz] = s.d.map((v) => v * 0.36), F = [[[x, y, zz], [x, -y, zz], [x, -y, -zz], [x, y, -zz], 's8'], [[-x, y, zz], [-x, -y, zz], [-x, -y, -zz], [-x, y, -zz], 's4'], [[x, y, zz], [-x, y, zz], [-x, y, -zz], [x, y, -zz], 's3'], [[x, -y, zz], [-x, -y, zz], [-x, -y, -zz], [x, -y, -zz], 's6'], [[x, y, zz], [-x, y, zz], [-x, -y, zz], [x, -y, zz], 's1'], [[x, y, -zz], [-x, y, -zz], [-x, -y, -zz], [x, -y, -zz], 's7']];
      g.ar(V.X(0), V.Y(-1.55), V.X(0), V.Y(1.6), 'sub', 2, 'L'); F.map((f) => { const P = f.slice(0, 4).map((v) => C(...W(v))); return { P, c: f[4], z: P.reduce((a, q) => a + q[2], 0) }; }).sort((a, b) => b.z - a.z).forEach((f) => g.pl(f.P.map((q) => [V.X(q[0]), V.Y(q[1])]), 'stage', 1.5, { fill: f.c, close: true }));
      const U = g.view({ x: B.x, y: B.y + 18, w: B.w, h: B.h - 18 }, [-1.25, 1.25], [-1.25, 1.25]), D = cam(0.75, 0.42), Q = (v) => { const q = D(...v); return [U.X(q[0]), U.Y(q[1]), q[2]]; }; g.tx('물체에 고정된 좌표에서 본 각운동량', B.x, B.y + 6, 'sub', 12); ball(g, U.X(0), U.Y(0), U.sx);
      const curve = (pts, c, w) => { for (let i = 1; i < pts.length; i++) { const a = Q(pts[i - 1]), b = Q(pts[i]); g.ln(a[0], a[1], b[0], b[1], a[2] > 0 ? c + '/22' : c, w); } };
      const I = s.I, lev = (ax0, t0) => { const v = [0, 0, 0]; v[ax0] = cos(t0); v[(ax0 + 1) % 3] = sin(t0) * 0.8; v[(ax0 + 2) % 3] = sin(t0) * 0.6; let y = v; const P = [y]; for (let i = 0; i < 260; i++) { y = rk4(y, (l) => [(1 / I[2] - 1 / I[1]) * l[1] * l[2], (1 / I[0] - 1 / I[2]) * l[2] * l[0], (1 / I[1] - 1 / I[0]) * l[0] * l[1]], 0.02); P.push(y); } return P; }; s.bg ||= [[0, 0.35], [0, 0.8], [2, 0.35], [2, 0.75], [0, PI - 0.35], [2, PI - 0.4], [1, 0.02]].map((q) => lev(...q)); s.bg.forEach((P, i) => curve(P, i === 6 ? 'sub' : 'line', i === 6 ? 1.6 : 1.1));
      curve(s.tr.filter((_, i) => i % 2 === 0).map((l) => l.map((x) => x / Lm)), 's2', 2.5); [['1 최소', [1, 0, 0]], ['2 중간', [0, 1, 0]], ['3 최대', [0, 0, 1]]].forEach(([n, v]) => { const q = Q(v); g.ci(q[0], q[1], 3.5, 'ink'); g.tx(n, q[0] + 7, q[1] - 9, 'ink', 11.5, 'left', 'middle', 600, true); }); const l = Q(s.w.map((x, j) => (x * I[j]) / Lm)); g.ci(l[0], l[1], 6, 's2', 'stage', 2);
    },
    read(s) { const E = s.w.reduce((a, x, j) => a + (s.I[j] * x * x) / 2, 0), L = hypot(...s.w.map((x, j) => x * s.I[j])), f = s.fl; return [['뒤집힘 횟수', String(f.length)], ['뒤집힘 간격', f.length > 1 ? fx((f[f.length - 1] - f[0]) / (f.length - 1), 2) + ' s' : '–'], ['에너지 변화', fx((E / s.E0 - 1) * 100, 4) + '%'], ['각운동량 변화', fx((L / hypot(...s.L0) - 1) * 100, 4) + '%']]; } },
  q: [['최소축, 중간축, 최대축 중 처음 흔들림이 작게 유지되지 않는 것은 어느 것인가?', '중간축뿐이다. 나머지 두 축에서는 궤적이 축 둘레의 작은 고리로 남는다.'], ['뒤집히는 동안 각운동량의 방향도 뒤집히는가?', '아니다. 공간에서 본 각운동량(회색 화살표)은 그대로이고, 물체가 그 둘레에서 자세를 바꾼다.']],
  x: R`## 직관
휴대폰을 화면이 보이게 던져 가로축으로 돌리면 도중에 반드시 옆으로 비틀린다. 긴 축이나 화면에 수직인 축으로 돌리면 그렇지 않다.
## 원리
외부 돌림힘이 없을 때 물체 고정 좌표의 오일러 방정식은 다음과 같다.
$$I_1\dot\omega_1=(I_2-I_3)\,\omega_2\omega_3\quad(\text{나머지는 순환})$$
## 안정성 유도
2번 축으로 돌며 $\omega_1,\omega_3$이 작다고 하면 $\omega_2$는 거의 일정하고
$$\ddot\omega_1=\frac{(I_2-I_3)(I_1-I_2)}{I_1I_3}\,\omega_2^2\,\omega_1$$
이다. $I_1<I_2<I_3$이면 계수가 양수이므로 흔들림이 지수적으로 커진다. 1번이나 3번 축에서는 같은 계산의 계수가 음수여서 작은 진동으로 남는다.
## 기하학적 설명
에너지와 각운동량의 크기가 모두 보존되므로, 각운동량은 구면 $|\vec L|=\text{일정}$과 타원체 $\sum L_i^2/2I_i=E$의 교선 위에서만 움직인다. 교선은 최소·최대축 둘레에서는 닫힌 고리이고, 중간축에서는 서로 교차하는 안장점이다. 회색 곡선이 그 경계선이다.
지수적으로 벌어지는 구간이 길기 때문에 처음 흔들림을 작게 하면 뒤집힘 간격은 로그적으로만 길어진다.`,
  lim: '완전한 강체이고 에너지를 잃지 않는다고 가정했다. 내부 마찰로 에너지가 조금씩 줄면 각운동량은 유지된 채 에너지가 가장 낮은 상태, 곧 최대 관성축 회전으로 옮겨 간다.', next: ['geometric-phase', 'standard-map'],
  terms: [['주축', 'principal axes', '관성 텐서가 대각화되는 세 직교 축. 이 축으로 돌면 각운동량과 각속도가 나란하다.'], ['오일러 방정식', 'Euler’s equations', '물체에 고정된 좌표계에서 쓴 강체 회전의 운동방정식.'], ['분리선', 'separatrix', '성질이 다른 궤도들의 영역을 나누는 경계 궤도.']],
  how: '오일러 방정식과 자세 사원수를 함께 4차 룽게–쿠타법으로 적분한다. 보존량의 상대 변화를 화면에 표시해 수치 오차를 확인할 수 있게 했다.' },

{ id: 'geometric-phase', t: '기하학적 위상', en: 'geometric phase', lv: 4, ib: [],
  s: '구면 위에서 벡터를 스스로 돌리지 않고 옮겨도 한 바퀴 뒤 방향이 달라진다. 이 각도가 푸코 진자와 양자 상태의 베리 위상으로 이어진다.',
  sim: { pan: 'pan-y', ar: [1.12, 0.56], re: ['th'], hint: '화면을 옆으로 끌면 보는 방향이 바뀐다.', p: { th: ['극에서 잰 각도 θ', '°', 5, 175, 1, 52] }, pre: [['적도', { th: 90 }], ['북극 근처', { th: 15 }], ['위도 36°', { th: 54 }]],
    init: () => ({ f: 0, yaw: 0.5, pit: 0.45 }), drag: orbit, step(s, p, dt, api) { s.f += dt * 0.9; if (s.f >= TAU) { s.f = TAU; api.stop(); } },
    draw(g, s, p) {
      const [A, B] = g.split(0.6), th = p.th * DEG, V = g.view(A, [-1.3, 1.3], [-1.3, 1.3]), C = cam(s.yaw, s.pit), Q = (v) => { const q = C(...v); return [V.X(q[0]), V.Y(q[1]), q[2]]; }, pt = (t, f) => [sin(t) * cos(f), sin(t) * sin(f), cos(t)]; ball(g, V.X(0), V.Y(0), V.sx);
      const cu = (P, c, w) => { for (let i = 1; i < P.length; i++) { const a = Q(P[i - 1]), b = Q(P[i]); g.ln(a[0], a[1], b[0], b[1], a[2] > 0 ? c + '/25' : c, w); } }; for (const f of range(6)) cu(lin(0, PI, 40).map((t) => pt(t, (f * PI) / 3)), 'line', 1); for (const t of [30, 60, 90, 120, 150]) cu(lin(0, TAU, 60).map((f) => pt(t * DEG, f)), 'line', 1);
      cu(lin(0, TAU, 90).map((f) => pt(th, f)), 's1', 2.5); const ar = (f, al, c, w) => { const o = pt(th, f), e1 = [cos(th) * cos(f), cos(th) * sin(f), -sin(th)], e2 = [-sin(f), cos(f), 0], k = 0.34, v = o.map((x, i) => x + k * (cos(al) * e1[i] + sin(al) * e2[i])), a = Q(o), b = Q(v); g.al(a[2] > 0.05 ? 0.3 : 1, () => g.ar(a[0], a[1], b[0], b[1], c, w)); };
      const a0 = PI / 2; for (let i = 0; i <= 16; i++) { const f = (TAU * i) / 16; if (f <= s.f + 1e-6) ar(f, a0 - cos(th) * f, 's2/60', 2); } ar(0, a0, 's3', 4); ar(s.f, a0 - cos(th) * s.f, 's2', 4);
      const W = g.plot(B, { x: [0, 360], y: [-370, 370], xt: [[0], [90], [180], [270], [360]], yt: [[-360], [-180], [0], [180], [360]], xl: '경도 이동 (°)', yl: '국소 방위 기준 벡터의 회전 (°)' }); W.cv([[0, 0], [360, -360 * cos(th)]], 's2/40', 2); W.cv([[0, 0], [s.f / DEG, (-cos(th) * s.f) / DEG]], 's2', 3); W.dot(s.f / DEG, (-cos(th) * s.f) / DEG, 's2', 5);
    },
    read(s, p) { const th = p.th * DEG, O = TAU * (1 - cos(th)); return [['경로가 둘러싼 입체각 Ω', fx(O, 3) + ' sr'], ['한 바퀴 뒤 어긋난 각', fx(mod(O / DEG, 360), 1) + '°'], ['푸코 진자의 하루 회전', fx(360 * abs(cos(th)), 1) + '°'], ['스핀 ½의 베리 위상 크기', fx(O / 2, 3) + ' rad']]; } },
  q: [['적도를 따라 한 바퀴 돌면 벡터는 얼마나 어긋나는가? 이유는 무엇인가?', '어긋나지 않는다. 적도는 측지선이어서 국소 방위가 이미 평행이동되고, 둘러싼 입체각 $2\\pi$는 한 바퀴와 구별되지 않는다.'], ['어긋난 각은 얼마나 빨리 움직였는지에 의존하는가?', '의존하지 않는다. 경로의 모양만으로 정해진다. 그래서 ‘기하학적’ 위상이라 부른다.']],
  x: R`## 직관
평평한 종이 위에서는 화살표의 방향을 유지하며 한 바퀴 돌면 처음 방향으로 돌아온다. 굽은 면에서는 돌아오지 않는다. 어긋난 각이 곧 둘러싼 영역의 곡률이다.
## 평행이동
국소 기저 $(\hat\theta,\hat\phi)$에서 벡터의 방향각을 $\alpha$라 하면 구면의 접속에서
$$\frac{d\alpha}{d\phi}=-\cos\theta$$
이고, 한 바퀴 뒤의 어긋남은 $2\pi$를 법으로
$$\Delta\alpha=2\pi(1-\cos\theta)=\Omega$$
이다. 임의의 닫힌 경로에서도 홀로노미는 둘러싼 입체각과 같다(가우스–보네 정리).
## 푸코 진자
지구 자전이 진자의 매달린 점을 위도선을 따라 옮긴다. 진동면은 평행이동되므로 위도 $\lambda$에서 하루에 $360^\circ\sin\lambda$만큼 돈다.
## 베리 위상
해밀토니안의 매개변수 $\vec R$을 천천히 한 바퀴 돌리면 고유상태는 동역학적 위상 외에
$$\gamma_n=i\oint\langle n|\nabla_{\!R}\,n\rangle\cdot d\vec R$$
를 얻는다. 자기장 방향을 돌리는 스핀 $s$에서는 $\gamma=-m\,\Omega$이므로 스핀 ½의 크기는 $\Omega/2$다. 이 접속은 전자기학의 벡터 퍼텐셜과 같은 수학적 구조를 가지며, 곡률의 근원은 축퇴점에 놓인 단극자처럼 보인다.`,
  lim: '상태가 비축퇴이고 변화가 충분히 느린 단열 조건을 가정했다. 축퇴가 있으면 위상이 행렬이 되는 비가환 홀로노미(윌첵–지)로, 단열이 아니면 아하로노프–아난단 위상으로 일반화된다.', next: ['aharonov-bohm', 'ssh'],
  terms: [['평행이동', 'parallel transport', '굽은 공간에서 벡터를 스스로 회전시키지 않고 옮기는 것.'], ['홀로노미', 'holonomy', '닫힌 경로를 따라 평행이동한 뒤 생기는 변환.'], ['베리 위상', 'Berry phase', '매개변수를 단열적으로 순환시킬 때 양자 상태가 얻는, 경로의 기하만으로 정해지는 위상.'], ['입체각', 'solid angle', '구면에서 차지하는 넓이를 반지름의 제곱으로 나눈 값. 전체 구면은 $4\\pi$다.']],
  how: '평행이동 방정식의 정확한 해를 그린다. 푸코 진자 값은 항성일 기준이며 진폭이 작고 마찰이 없는 경우다.' },
];

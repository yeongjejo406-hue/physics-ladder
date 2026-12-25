import { PI, TAU, DEG, sin, cos, sqrt, abs, hypot, min, max, clamp, rk4, range, lin, fx, sig, mod, log, random } from '../core/util.js';
import { col } from '../core/gfx.js';
const R = String.raw;
export default [
{ id: 'motion-graph', t: '운동과 그래프', en: 'motion graphs', lv: 1, ib: ['A.1'],
  s: '수레의 움직임을 위치–시간, 속도–시간 그래프와 나란히 놓고, 기울기와 넓이가 무엇을 뜻하는지 확인한다.',
  sim: { ar: [1.12, 0.62], re: true, p: { v0: ['처음 속도', 'm/s', -4, 6, 0.5, 4], a: ['가속도', 'm/s²', -2, 2, 0.1, -1.2] },
    pre: [['등속도', { v0: 3, a: 0 }], ['점점 빠르게', { v0: 0, a: 1 }], ['되돌아오기', { v0: 5, a: -1.6 }]],
    init: () => ({ T: 6 }), step(s, p, dt, api) { if (s.t + dt >= s.T) { s.t = s.T - dt; api.stop(); } },
    draw(g, s, p) {
      const x = (t) => p.v0 * t + (p.a * t * t) / 2, v = (t) => p.v0 + p.a * t, T = s.T, t = min(s.t, T), xs = lin(0, T, 60).map(x), vs = [p.v0, v(T), 0], lo = min(...xs, -1), hi = max(...xs, 1), pd = (hi - lo) * 0.08;
      const [A, B] = g.rows(g.R, [0.2, 0.8]), V = g.view(A, [lo - pd, hi + pd], [0, 1], false), y = A.y + A.h - 18;
      g.ln(A.x, y, A.x + A.w, y, 'line', 2); g.ln(V.X(0), y - 5, V.X(0), y + 5, 'ink', 2); g.tx('0', V.X(0), y + 12, 'sub', 11, 'center');
      const X = V.X(x(t)); g.re(X - 17, y - 21, 34, 14, 's1', null, 0, 3); g.ci(X - 9, y - 5, 5, 'ink'); g.ci(X + 9, y - 5, 5, 'ink'); g.ar(X, y - 30, X + v(t) * 13, y - 30, 's1', 3, abs(v(t)) > 0.3 ? 'v' : ''); 
      const [P, Q] = g.nar ? g.rows(B, [1, 1]) : g.cols(B, [1, 1]);
      const a = g.plot(P, { x: [0, T], y: [lo - pd, hi + pd], xl: '시간 (s)', yl: '위치 (m)' }); a.fn(x, 's1/30', 1.5, null, 0, T); a.fn(x, 's1', 2.5, null, 0, max(0.01, t)); const k = 0.8; a.cv([[t - k, x(t) - k * v(t)], [t + k, x(t) + k * v(t)]], 's2', 2); a.dot(t, x(t), 's1', 5);
      const b = g.plot(Q, { x: [0, T], y: [min(...vs) - 1, max(...vs) + 1], xl: '시간 (s)', yl: '속도 (m/s)' }); b.area(v, 's3/28', 0, max(0.01, t)); b.fn(v, 's1', 2.5, null, 0, T); b.dot(t, v(t), 's1', 5);
    },
    read: (s, p) => [['시간', fx(s.t, 1) + ' s'], ['위치', fx(p.v0 * s.t + (p.a * s.t ** 2) / 2, 1) + ' m'], ['속도', fx(p.v0 + p.a * s.t, 1) + ' m/s']] },
  q: [['‘되돌아오기’에서 수레가 가장 멀리 간 순간, 속도–시간 그래프는 어디를 지나는가?', '속도가 0인 시간축을 지난다. 위치 그래프의 접선(주황색)이 수평이 되는 순간과 같다.'], ['속도–시간 그래프에서 초록색 넓이의 값은 화면의 어떤 값과 항상 같은가?', '출발점으로부터의 변위(위치 값)와 같다. 시간축 아래의 넓이는 음의 변위로 센다.']],
  x: R`## 직관
속도는 위치가 얼마나 빨리 변하는지, 가속도는 속도가 얼마나 빨리 변하는지를 나타낸다. 위치 그래프가 가파를수록 빠르다.
## 원리
위치 그래프의 기울기가 속도이고, 속도 그래프의 기울기가 가속도다. 거꾸로 속도 그래프 아래의 넓이는 변위다.
$$v=\frac{\Delta x}{\Delta t},\qquad a=\frac{\Delta v}{\Delta t}$$
가속도가 일정하면 속도 그래프는 직선이고, 그 아래 사다리꼴의 넓이가 변위가 된다.
$$x=\tfrac12\,(v_0+v)\,t=v_0t+\tfrac12at^2$$`,
  lim: '운동이 한 직선 위에서만 일어나고 가속도가 일정하다고 가정했다. 방향이 바뀌거나 저항처럼 속력에 따라 변하는 힘이 있으면 성분을 나누거나 미분방정식을 풀어야 한다.',
  terms: [['변위', 'displacement', '처음 위치에서 나중 위치까지의 변화량. 방향을 포함하며 이동 거리와 다르다.'], ['속도', 'velocity', '단위 시간당 변위. 크기인 속력과 달리 방향이 있다.'], ['가속도', 'acceleration', '단위 시간당 속도의 변화량. 속력이 줄어드는 운동도 가속도 운동이다.']],
  how: '등가속도 공식의 값을 그대로 그린다. 근사가 없다.' },

{ id: 'projectile', t: '포물선 운동과 공기저항', en: 'projectile motion', lv: 2, ib: ['A.1'],
  s: '수평 등속도와 수직 등가속도가 합쳐져 포물선이 만들어지는 과정, 그리고 공기저항이 그 대칭을 깨는 방식을 비교한다.',
  sim: { ar: [0.92, 0.55], re: true, p: { v0: ['처음 속력', 'm/s', 5, 50, 1, 30], ang: ['발사각', '°', 5, 85, 1, 45], k: ['저항 계수 b/m', 'm^{−1}', 0, 0.05, 0.002, 0.01], w: ['천체', { e: '지구', m: '달', r: '화성' }, 'e'] },
    pre: [['30°와 60°', { ang: 60, k: 0 }], ['강한 저항', { v0: 45, ang: 45, k: 0.04 }]],
    init(p) {
      const G = { e: 9.81, m: 1.62, r: 3.71 }[p.w], a = p.ang * DEG, run = (k) => { let y = [0, 0, p.v0 * cos(a), p.v0 * sin(a)]; const P = [[0, 0, y[2], y[3]]], h = G < 2 ? 0.02 : 0.005; let n = 0, H = 0; while (n++ < 40000) { const z = rk4(y, (u) => { const V = hypot(u[2], u[3]); return [u[2], u[3], -k * V * u[2], -G - k * V * u[3]]; }, h); H = max(H, z[1]); if (z[1] < 0) { const f = y[1] / (y[1] - z[1]); P.push([y[0] + f * (z[0] - y[0]), 0, z[2], z[3]]); return { P, h, T: (n - 1 + f) * h, H, R: P[P.length - 1][0] }; } y = z; P.push(z); } return { P, h, T: n * h, H, R: y[0] }; };
      const A = run(0), B = run(p.k); return { A, B, G, rate: max(1, A.T / 6) };
    },
    step(s, p, dt, api) { s.u = (s.u || 0) + dt * s.rate; if (s.u > s.A.T) api.stop(); },
    draw(g, s, p) {
      const V = g.plot(g.R, { x: [0, s.A.R * 1.04 + 1], y: [0, max(s.A.H * 1.15, 2)], eq: true, base: true, left: true, xl: '수평 거리 (m)', yl: '높이 (m)' });
      const D = (o, c, dash, nm) => { const n = min(o.P.length - 1, Math.floor((s.u || 0) / o.h)); V.cv(o.P.filter((_, i) => i % 4 === 0 || i === o.P.length - 1), c + '/35', 1.5, dash); V.cv(o.P.slice(0, n + 1).filter((_, i) => i % 3 === 0 || i === n), c, 2.5, dash); const q = o.P[n], X = V.X(q[0]), Y = V.Y(q[1]), f = 34 / p.v0; g.ar(X, Y, X + q[2] * f, Y, 's3', 2); g.ar(X, Y, X, Y - q[3] * f, 's3', 2); V.dot(q[0], q[1], c, 6); };
      D(s.A, 's1', [6, 5]); if (p.k > 0) D(s.B, 's2'); g.leg(p.k > 0 ? [['진공', 's1', 1], ['공기저항', 's2'], ['속도 성분', 's3']] : [['진공', 's1', 1], ['속도 성분', 's3']], V.b.x + V.b.w - 4, V.b.y + 8, 'right');
    },
    read: (s, p) => [['도달거리(진공)', fx(s.A.R) + ' m'], ['도달거리(저항)', fx(s.B.R) + ' m'], ['최고 높이(저항)', fx(s.B.H) + ' m'], ['비행시간(저항)', fx(s.B.T, 2) + ' s'], ...(p.k ? [['종단속력', fx(sqrt(s.G / p.k)) + ' m/s']] : [])] },
  q: [['저항이 없을 때 30°와 60°의 도달거리는 어떤 관계인가?', '같다. $\\sin2\\theta$가 $\\theta$와 $90^\\circ-\\theta$에서 같은 값을 갖기 때문이다. 다만 60°가 더 높이, 더 오래 난다.'], ['저항이 있으면 도달거리가 최대인 각도는 45°보다 클까, 작을까?', '지면에서 쏘아 지면에 떨어지는 경우 45°보다 작아진다. 오래 떠 있을수록 저항으로 잃는 속력이 커지기 때문이다. 각도를 바꿔 가며 확인할 수 있다.']],
  x: R`## 직관
공은 옆으로 가는 운동과 위아래 운동을 동시에 한다. 두 운동은 저항이 없는 한 서로에게 영향을 주지 않는다.
## 원리
수평 방향에는 힘이 없으므로 등속도, 수직 방향에는 중력만 있으므로 등가속도 운동이다.
$$x=v_0\cos\theta\,t,\qquad y=v_0\sin\theta\,t-\tfrac12gt^2$$
## 유도
$t=x/(v_0\cos\theta)$를 $y$에 대입하면 $x$의 이차식, 즉 포물선이 된다. $y=0$이 되는 $x$를 구하면 도달거리다.
$$R=\frac{v_0^2\sin2\theta}{g}$$
## 저항이 있을 때
빠른 공에 작용하는 저항은 대략 속력의 제곱에 비례한다. 이때 가속도는 $-g\hat y-\frac{b}{m}|\vec v|\vec v$이고, 두 성분이 $|\vec v|$를 통해 얽히므로 따로 풀 수 없다. 오르막보다 내리막이 가파른 비대칭 곡선이 된다.`,
  lim: '회전하는 공의 양력(마그누스 효과), 바람, 높이에 따른 공기 밀도와 중력의 변화는 넣지 않았다. 사거리가 수백 km가 되면 지면이 평평하다는 가정이 깨지고 경로는 타원의 일부가 된다.',
  terms: [['도달거리', 'range', '발사 지점과 같은 높이로 돌아올 때까지의 수평 이동 거리.'], ['항력', 'drag', '유체가 물체의 상대 운동을 방해하는 힘. 빠를 때는 대략 속력의 제곱에 비례한다.'], ['종단속력', 'terminal speed', '저항력과 중력이 평형을 이루어 더 빨라지지 않는 속력.']],
  how: '4차 룽게–쿠타법으로 적분한다. 저항은 속력의 제곱에 비례하는 모형만 사용했다.' },

{ id: 'collision', t: '충돌과 운동량', en: 'collisions and momentum', lv: 2, ib: ['A.2'],
  s: '두 수레가 충돌할 때 무엇이 항상 보존되고 무엇이 그렇지 않은지, 질량중심 기준으로 보면 왜 단순해지는지 확인한다.',
  sim: { ar: [0.95, 0.52], re: true, p: { m1: ['수레 1 질량', 'kg', 0.5, 5, 0.5, 2], m2: ['수레 2 질량', 'kg', 0.5, 5, 0.5, 1], u1: ['수레 1 속도', 'm/s', -3, 5, 0.5, 3], u2: ['수레 2 속도', 'm/s', -5, 3, 0.5, -1], e: ['반발계수', '', 0, 1, 0.05, 1], f: ['기준계', { lab: '실험실', cm: '질량중심' }, 'lab'] },
    pre: [['탄성, 같은 질량', { m1: 1, m2: 1, u1: 3, u2: 0, e: 1 }], ['완전 비탄성', { m1: 2, m2: 1, u1: 3, u2: 0, e: 0 }], ['벽처럼 무거운 상대', { m1: 0.5, m2: 5, u1: 3, u2: 0, e: 1 }]],
    init(p) { const M = p.m1 + p.m2, vc = (p.m1 * p.u1 + p.m2 * p.u2) / M; return { x1: -3, x2: 2.4, v1: p.u1, v2: p.u2, w1: vc - (p.e * p.m2 * (p.u1 - p.u2)) / M, w2: vc + (p.e * p.m1 * (p.u1 - p.u2)) / M, vc, hit: false, r1: 0.35 + 0.09 * p.m1, r2: 0.35 + 0.09 * p.m2 }; },
    step(s, p, dt, api) { s.x1 += s.v1 * dt; s.x2 += s.v2 * dt; const g = s.x2 - s.r2 - (s.x1 + s.r1); if (!s.hit && g <= 0 && s.v1 > s.v2) { const back = -g / (s.v1 - s.v2); s.x1 -= s.v1 * back; s.x2 -= s.v2 * back; s.hit = true; s.v1 = s.w1; s.v2 = s.w2; s.x1 += s.v1 * back; s.x2 += s.v2 * back; s.th = 0; } if (s.hit) s.th += dt; if (s.th > 1.5 || s.t > 7) api.stop(); },
    draw(g, s, p) {
      const [A, B0] = g.rows(g.R, [0.36, 0.64]), B = { x: B0.x, y: B0.y + 20, w: B0.w, h: B0.h - 20 }, F = p.f === 'cm' ? s.vc : 0, t = s.t, V = g.view(A, [-5, 5], [0, 1], false), y = A.y + A.h - 14; g.ln(A.x, y, A.x + A.w, y, 'line', 2);
      const o = p.f === 'cm' ? (p.m1 * s.x1 + p.m2 * s.x2) / (p.m1 + p.m2) : 0;
      const K = (x, r, v, c, m) => { const X = V.X(x - o), w = r * V.sx * 2, h = 18 + m * 4; g.clip({ x: A.x, y: A.y, w: A.w, h: A.h + 4 }, () => { g.re(X - w / 2, y - h - 5, w, h, c, null, 0, 4); g.tx(`${m} kg`, X, y - h / 2 - 5, 'stage', 11.5, 'center', 'middle', 700); g.ar(X, y - h - 16, X + (v - F) * 13, y - h - 16, c, 3); g.tx(`${fx(v - F, 2)} m/s`, X, y - h - 30, 'ink', 11.5, 'center', 'middle', 600); }); };
      K(s.x1, s.r1, s.v1, 's1', p.m1); K(s.x2, s.r2, s.v2, 's2', p.m2); if (p.f === 'cm') { g.ln(V.X(0), A.y, V.X(0), y, 'sub', 1, [4, 4]); g.tx('질량중심', V.X(0), y + 10, 'sub', 11, 'center'); }
      const [P, Q] = g.cols(B, [1, 1]), q = (m, v) => m * (v - F), e = (m, v) => (m * (v - F) ** 2) / 2;
      const bars = (r, tt, f, neg) => { const b = [f(p.m1, p.u1), f(p.m2, p.u2)], a = [f(p.m1, s.w1), f(p.m2, s.w2)], M = max(...[...b, ...a, b[0] + b[1], a[0] + a[1]].map(abs), 1) * 1.15; const v = g.plot(r, { x: [0, 7], y: [neg ? -M : 0, M], xt: [[1.75, '충돌 전'], [5.25, '충돌 후']], yl: tt }); const D = (x0, u, on) => { g.al(on ? 1 : 0.28, () => { [[u[0], 's1'], [u[1], 's2'], [u[0] + u[1], 's3']].forEach(([z, c], i) => { const X = v.X(x0 + i * 0.85), w = 0.7 * v.sx; g.re(X, v.Y(0), w, v.Y(z) - v.Y(0), c); }); }); }; D(0.5, b, !s.hit); D(4, a, s.hit); };
      bars(P, '운동량 (kg·m/s)', q, true); bars(Q, '운동 에너지 (J)', e, false); g.leg([['수레 1', 's1'], ['수레 2', 's2'], ['합', 's3']], B.x + B.w, B0.y + 6, 'right');
    },
    read(s, p) { const P = p.m1 * p.u1 + p.m2 * p.u2, E = (p.m1 * p.u1 ** 2 + p.m2 * p.u2 ** 2) / 2, Ef = (p.m1 * s.w1 ** 2 + p.m2 * s.w2 ** 2) / 2; return [['총운동량', fx(P, 2) + ' kg·m/s'], ['충돌 후 속도', `${fx(s.w1, 2)}, ${fx(s.w2, 2)} m/s`], ['잃은 운동 에너지', E > 0 ? fx((1 - Ef / E) * 100, 0) + '%' : '0%'], ['질량중심 속도', fx(s.vc, 2) + ' m/s']]; } },
  q: [['반발계수를 1에서 0으로 낮추면 초록색(합) 막대는 두 그래프에서 각각 어떻게 변하는가?', '운동량의 합은 그대로다. 운동 에너지의 합만 줄어든다. 줄어든 만큼은 열, 소리, 변형으로 바뀐다.'], ['기준계를 질량중심으로 바꾸면 충돌 전후의 운동량 합은 얼마인가?', '항상 0이다. 그래서 각 수레는 되튀면서 속도의 방향이 뒤집히고 크기가 반발계수 배가 될 뿐이다.']],
  x: R`## 직관
두 수레가 서로 주고받는 힘은 크기가 같고 방향이 반대다. 한쪽이 얻은 운동량은 다른 쪽이 잃은 운동량이다.
## 원리
외력이 없으면 전체 운동량이 보존된다. 운동 에너지는 탄성 충돌일 때만 보존된다.
$$m_1u_1+m_2u_2=m_1v_1+m_2v_2$$
## 유도
뉴턴 제3법칙 $\vec F_{12}=-\vec F_{21}$을 접촉 시간 동안 적분하면 두 충격량의 합이 0이므로 운동량의 합은 변하지 않는다. 반발계수 $e=\dfrac{v_2-v_1}{u_1-u_2}$와 연립하면
$$v_{1,2}=v_\text{cm}\mp e\,\frac{m_{2,1}}{m_1+m_2}(u_1-u_2)$$
이고, 잃은 운동 에너지는 $\frac12\frac{m_1m_2}{m_1+m_2}(1-e^2)(u_1-u_2)^2$이다. 질량중심의 운동 에너지는 어떤 충돌로도 잃을 수 없다.`,
  lim: '일직선 위의 충돌만 다루고 수레의 회전과 바닥 마찰을 무시했다. 속력이 빛의 속력에 가까워지면 $p=mv$ 대신 $p=\\gamma mv$를 써야 보존 법칙이 유지된다.', next: ['least-action', 'relativistic-dynamics'],
  terms: [['운동량', 'momentum', '질량과 속도의 곱. 외력이 없는 계에서 보존된다.'], ['충격량', 'impulse', '힘을 시간에 대해 적분한 값. 운동량의 변화량과 같다.'], ['반발계수', 'coefficient of restitution', '충돌 후 멀어지는 상대 속력과 충돌 전 가까워지는 상대 속력의 비.'], ['질량중심계', 'centre-of-mass frame', '전체 운동량이 0이 되는 기준계.']],
  how: '충돌 순간을 선형 보간으로 찾고 위 공식으로 속도를 바꾼다. 접촉 시간은 0으로 둔다.' },

{ id: 'energy-track', t: '역학적 에너지와 퍼텐셜 우물', en: 'mechanical energy', lv: 2, ib: ['A.3'],
  s: '트랙 위의 공을 에너지 준위선과 겹쳐 보면서, 힘을 계산하지 않고도 갈 수 있는 곳과 없는 곳을 판단한다.',
  sim: { ar: [0.95, 0.55], re: ['h0', 'hm', 'm'], hint: '공을 끌어 출발 위치를 바꿀 수 있다.', p: { hm: ['가운데 언덕 높이', 'm', 0, 4, 0.1, 2], b: ['저항 계수', 'kg/s', 0, 1, 0.02, 0], m: ['질량', 'kg', 0.5, 5, 0.5, 1] },
    pre: [['언덕을 넘는다', { hm: 2, b: 0 }], ['저항으로 갇힌다', { hm: 2, b: 0.3 }]],
    init(p) { const s = { x: -3.55, v: 0, q: 0, L: [] }; s.y = (x) => p.hm * (1 - (x / 2.4) ** 2) ** 2 * (abs(x) < 2.4 ? 1 : 0) + (abs(x) >= 2.4 ? 2.4 * (abs(x) - 2.4) ** 2 : 0); s.dy = (x) => (s.y(x + 1e-4) - s.y(x - 1e-4)) / 2e-4; return s; },
    step(s, p, dt) { if (s.hold) return; const G = 9.81, n = 8, h = dt / n; for (let i = 0; i < n; i++) { const d = (u) => { const k = s.dy(u[0]), w = sqrt(1 + k * k); return [u[1] / w, (-G * k) / w - (p.b / p.m) * u[1]]; }; const u = rk4([s.x, s.v], d, h); s.q += p.b * ((s.v + u[1]) / 2) ** 2 * h; s.x = u[0]; s.v = u[1]; } },
    drag(s, p, x, y, ph, g) { const V = s.V; if (!V) return false; if (ph === 0 && hypot(x - V.X(s.x), y - V.Y(s.y(s.x))) > 34) return false; s.x = clamp(V.ix(x), -4, 4); s.v = 0; s.q = 0; s.hold = ph !== 2; },
    draw(g, s, p) {
      const G = 9.81, [A, B] = g.split(g.nar ? 0.62 : 0.68), V = (s.V = g.plot(A, { x: [-4.1, 4.1], y: [0, 6.6], xl: '수평 위치 (m)', yl: '높이 (m)' })), E = s.y(s.x) + (s.v * s.v) / 2 / G;
      const pts = lin(-4.1, 4.1, 120).map((x) => [x, s.y(x)]); V.cl(() => g.pl([...pts.map((q) => [V.X(q[0]), V.Y(q[1])]), [V.b.x + V.b.w, V.b.y + V.b.h], [V.b.x, V.b.y + V.b.h]], null, 0, { fill: 'grid', close: true })); V.cv(pts, 'ink', 2.5);
      V.hl(E, 's3', '역학적 에너지 / mg', [7, 4], 'left'); const X = V.X(s.x), Y = V.Y(s.y(s.x)), k = s.dy(s.x), w = sqrt(1 + k * k); g.ln(X, Y - 8, X, V.Y(E), 's1', 3); g.ci(X + (k / w) * 9, Y - 9 / w, 9, 's2', 'stage', 2); g.ar(X, Y - 9, X + (s.v / w) * 9, Y - 9 - ((s.v * k) / w) * 9, 's1', 2.5);
      const U = p.m * G * s.y(s.x), T = (p.m * s.v ** 2) / 2, M = max((U + T + s.q) * 1.12, 1), v = g.plot(B, { x: [0, 3.4], y: [0, M], xt: [[0.6, '위치'], [1.7, '운동'], [2.8, '열']], yl: '에너지 (J)' }); [[U, 's2'], [T, 's1'], [s.q, 's8']].forEach(([e, c], i) => g.re(v.X(0.2 + i * 1.1), v.Y(0), 0.8 * v.sx, v.Y(e) - v.Y(0), c));
    },
    read(s, p) { const G = 9.81, U = p.m * G * s.y(s.x), T = (p.m * s.v ** 2) / 2; return [['속력', fx(abs(s.v), 2) + ' m/s'], ['역학적 에너지', fx(U + T, 1) + ' J'], ['발생한 열', fx(s.q, 1) + ' J'], ['합계', fx(U + T + s.q, 1) + ' J']]; } },
  q: [['저항이 0일 때 질량을 5배로 바꾸면 공이 언덕을 넘는지 여부가 달라지는가?', '달라지지 않는다. 운동 에너지와 위치 에너지가 모두 질량에 비례하므로 질량이 약분된다.'], ['초록색 선이 트랙보다 낮아지는 구간에는 공이 왜 들어갈 수 없는가?', '그 구간에서는 운동 에너지가 음수여야 하기 때문이다. 고전역학에서는 불가능하지만, 양자역학에서는 [[tunneling|터널링]]으로 파동함수가 스며든다.']],
  x: R`## 직관
높은 곳의 공은 위치 에너지를, 빠른 공은 운동 에너지를 갖는다. 트랙이 어떤 모양이든 둘의 교환 비율은 높이 차이만으로 정해진다.
## 원리
$$E=\tfrac12mv^2+mgy$$
중력처럼 한 일이 경로와 무관한 힘을 **보존력**이라 하고, 이때 $F=-\dfrac{dU}{dx}$인 위치 에너지를 정의할 수 있다.
## 유도
뉴턴 제2법칙의 접선 성분에 속력을 곱하면 $mv\dfrac{dv}{dt}=-mg\dfrac{dy}{dt}$이고, 정리하면 $\dfrac{d}{dt}\left(\frac12mv^2+mgy\right)=0$이다. 트랙의 수직항력은 속도와 수직이라 일을 하지 않으므로 식에 나타나지 않는다.
저항이 있으면 역학적 에너지는 줄지만 발생한 열까지 더한 합계는 일정하다.`,
  lim: '공의 회전 에너지를 무시한 점입자 모형이다. 굴러가는 공은 에너지의 일부가 회전에 쓰여 더 느리다. 저항은 속력에 비례한다고 단순화했다.', next: ['rolling', 'least-action'],
  terms: [['보존력', 'conservative force', '한 일이 경로와 무관하고 처음과 나중 위치만으로 정해지는 힘.'], ['퍼텐셜 우물', 'potential well', '위치 에너지의 극솟값 주변. 에너지가 부족하면 그 안에 갇힌다.'], ['전환점', 'turning point', '운동 에너지가 0이 되어 방향이 바뀌는 위치.'], ['일률', 'power', '단위 시간당 전달되는 에너지. $P=Fv$로도 쓴다.']],
  how: '트랙을 따른 속력을 변수로 4차 룽게–쿠타법으로 적분하고, 열은 저항력이 한 일을 누적해 구한다.' },

{ id: 'least-action', t: '최소작용 원리와 라그랑지언', en: 'principle of stationary action', lv: 3, ib: [],
  s: '실제 경로에서 조금씩 벗어난 경로들의 작용을 계산해, 자연이 고르는 경로가 “최소”가 아니라 “정류” 조건임을 확인한다.',
  sim: { still: true, ar: [1.1, 0.55], p: { U: ['퍼텐셜', { g: '균일한 중력', k: '용수철' }, 'k'], T: ['운동 시간 ωT/π', '', 0.3, 1.9, 0.05, 0.7], n: ['변분 모드 n', '', 1, 3, 1, 1], e: ['변분 크기 ε', 'm', -1, 1, 0.02, 0.5] },
    pre: [['최소인 경우', { U: 'k', T: 0.7, n: 1, e: 0.5 }], ['최소가 아닌 경우', { U: 'k', T: 1.4, n: 1, e: 0.5 }]],
    init(p) { return {}; }, calc(p) { const w = 2, T = (p.T * PI) / w, G = 9.81, y1 = 0.6, A = p.U === 'g' ? (t) => (G * t * (T - t)) / 2 + (y1 * t) / T : (t) => (y1 * sin(w * t)) / sin(w * T), n = 600, S = (e) => { let s = 0; const h = T / n, y = (t) => A(t) + e * sin((p.n * PI * t) / T); for (let i = 0; i < n; i++) { const a = y(i * h), b = y((i + 1) * h), v = (b - a) / h, m = (a + b) / 2; s += (v * v / 2 - (p.U === 'g' ? G * m : (w * w * m * m) / 2)) * h; } return s; }; return { T, A, S, S0: S(0), w }; },
    draw(g, s, p) {
      const k = (s.k = p && this.calc(p)), [A, B] = g.split(0.52), ys = lin(0, k.T, 80).map(k.A), hi = max(...ys, 0.6) + 1.1, lo = min(...ys, 0) - 1.1;
      const V = g.plot(A, { x: [0, k.T], y: [lo, hi], xl: '시간 (s)', yl: '위치 (m)' }); for (const f of [-1, -0.75, -0.5, -0.25, 0.25, 0.5, 0.75, 1]) V.fn((t) => k.A(t) + f * sin((p.n * PI * t) / k.T), 'sub/30', 1); V.fn(k.A, 's1', 3); V.fn((t) => k.A(t) + p.e * sin((p.n * PI * t) / k.T), 's2', 2.5, [6, 4]); V.dot(0, k.A(0), 'ink', 5); V.dot(k.T, k.A(k.T), 'ink', 5); g.leg([['실제 경로', 's1'], ['시험 경로', 's2', 1]], V.b.x + V.b.w, V.b.y + 8, 'right');
      const P = lin(-1, 1, 41).map((e) => [e, k.S(e) - k.S0]), m = max(...P.map((q) => abs(q[1])), 0.2) * 1.2, W = g.plot(B, { x: [-1, 1], y: [-m, m], xl: '변분 크기 ε (m)', yl: '작용의 차이 S(ε) − S(0) (J·s, m = 1 kg)' }); W.cv(P, 's3', 2.5); W.dot(p.e, k.S(p.e) - k.S0, 's2', 6); W.dot(0, 0, 's1', 5);
    },
    read(s, p) { const k = s.k || this.calc(p), d = k.S(0.2) - k.S0; return [['S(0)', fx(k.S0, 3) + ' J·s'], ['S(ε) − S(0)', fx(k.S(p.e) - k.S0, 3) + ' J·s'], ['이 방향에서 실제 경로는', d > 1e-6 ? '극소' : d < -1e-6 ? '극대' : '평평함']]; } },
  q: [['어떤 모드 n을 골라도 오른쪽 곡선은 ε = 0에서 어떤 공통점을 갖는가?', '접선의 기울기가 0이다. 이것이 정류 조건 $\\delta S=0$이며 운동방정식과 동등하다.'], ['용수철에서 운동 시간을 반주기(ωT = π)보다 길게 하면 n = 1 곡선은 어떻게 되는가?', '위로 볼록해져 실제 경로가 그 방향의 극대가 된다. 다른 모드에서는 여전히 극소이므로 전체적으로는 안장점이다. “최소작용”은 정확히는 “정류작용”이다.']],
  x: R`## 직관
출발 시각과 도착 시각, 두 위치를 고정하고 그 사이의 모든 경로를 상상한다. 경로마다 작용이라는 수를 매기면, 실제 경로 근처에서는 경로를 조금 바꿔도 그 수가 일차적으로 변하지 않는다.
## 정의
$$S[x]=\int_{0}^{T}L(x,\dot x)\,dt,\qquad L=T_\text{운동}-U$$
## 유도
$x\to x+\varepsilon\eta(t)$, $\eta(0)=\eta(T)=0$을 넣고 $\varepsilon$의 일차항을 부분적분하면
$$\delta S=\varepsilon\int_0^T\left(\frac{\partial L}{\partial x}-\frac{d}{dt}\frac{\partial L}{\partial\dot x}\right)\eta\,dt=0$$
이 임의의 $\eta$에 대해 성립해야 하므로 오일러–라그랑주 방정식이 나온다. $L=\frac12m\dot x^2-U$이면 $m\ddot x=-U'(x)$, 곧 뉴턴의 제2법칙이다.
## 극소인가
용수철에서 이차항은 $\dfrac{mT}{4}\left[\left(\dfrac{n\pi}{T}\right)^2-\omega^2\right]\varepsilon^2$이므로 $T>\pi/\omega$이면 $n=1$ 방향으로 음수가 된다.
## 왜 유용한가
좌표를 자유롭게 고를 수 있고, 대칭성이 보존량과 직접 연결된다(뇌터 정리). 시간 이동 대칭은 에너지, 공간 이동 대칭은 운동량, 회전 대칭은 각운동량 보존에 대응한다.`,
  lim: '저항처럼 속력에 의존해 에너지를 잃는 힘은 이 형태로 직접 쓰기 어렵다. 왜 자연이 정류 조건을 따르는지는 고전역학 안에서 답할 수 없고, 양자역학의 [[path-integral|경로적분]]에서 간섭의 결과로 설명된다.', next: ['standard-map', 'path-integral'],
  terms: [['작용', 'action', '라그랑지언을 시간에 대해 적분한 값. 단위는 J·s로 플랑크 상수와 같다.'], ['라그랑지언', 'Lagrangian', '고전역학에서 운동 에너지에서 퍼텐셜 에너지를 뺀 함수.'], ['뇌터 정리', 'Noether’s theorem', '연속적인 대칭성마다 보존량이 하나씩 대응한다는 정리.'], ['일반화 좌표', 'generalized coordinates', '계의 배치를 지정하는 임의의 독립 변수. 각도처럼 길이가 아니어도 된다.']],
  how: '경로를 600개 선분으로 나누어 작용을 직접 수치 적분한다. 질량은 1 kg, ω는 2 rad/s로 고정했다.' },

{ id: 'standard-map', t: '해밀토니안 카오스와 KAM 정리', en: 'Hamiltonian chaos', lv: 4, ib: [],
  s: '주기적으로 걷어차이는 회전자의 위상공간에서, 규칙적인 궤도가 비선형성이 커질수록 어떻게 무너지는지 관찰한다.',
  sim: { tap: true, ar: [1.05, 0.72], re: ['K'], hint: '화면을 누르면 그 지점에서 새 궤도가 시작된다.', p: { K: ['걷어차기 세기 K', '', 0, 4, 0.01, 0.6] }, pre: [['적분 가능', { K: 0 }], ['임계점', { K: 0.97 }], ['카오스 바다', { K: 2.5 }]],
    acts: { '궤도 지우기': (s) => { s.o = []; s.cl = 1; } },
    init(p) { const o = []; for (let i = 0; i < 11; i++) o.push({ x: PI + 0.01, p: -PI + (TAU * (i + 0.5)) / 11, c: i % 8 }); for (let i = 1; i < 5; i++) o.push({ x: PI + i * 0.55, p: 0, c: (i + 3) % 8 }); return { o, nw: [], cl: 1, d: [1e-8, 0], ly: 0, n: 0 }; },
    step(s, p) { s.o.forEach((q, j) => { const L = j === s.o.length - 1; if (L) { q.d ||= [1, 0]; q.l ||= 0; q.n ||= 0; } for (let i = 0; i < 24; i++) { if (L) { const dp = q.d[1] + p.K * cos(q.x) * q.d[0], dx = q.d[0] + dp, r = hypot(dx, dp); q.l += log(r); q.n++; q.d = [dx / r, dp / r]; } q.p = mod(q.p + p.K * sin(q.x) + PI, TAU) - PI; q.x = mod(q.x + q.p, TAU); s.nw.push(q.x, q.p, q.c); } }); },
    theme(s) { s.cl = 1; },
    drag(s, p, x, y, ph) { if (ph || !s.V || !s.V.in(x, y)) return false; s.o.push({ x: mod(s.V.ix(x), TAU), p: s.V.iy(y), c: s.o.length % 8 }); if (s.o.length > 40) s.o.shift(); },
    draw(g, s, p) {
      const r = g.R, V = (s.V = g.plot(r, { x: [0, TAU], y: [-PI, PI], xt: [[0, '0'], [PI, 'π'], [TAU, '2π']], yt: [[-PI, '−π'], [0, '0'], [PI, 'π']], xl: '각도 θ', yl: '각운동량 p' })), b = V.b, d = g.d;
      if (!s.cv || s.cl || s.cv.width !== Math.round(b.w * d)) { s.cv = document.createElement('canvas'); s.cv.width = Math.round(b.w * d); s.cv.height = Math.round(b.h * d); s.cx = s.cv.getContext('2d'); s.cl = 0; }
      const N = s.nw, z = g.nar ? 1.6 : 1.4; s.cx.globalAlpha = 0.75; for (let c = 0; c < 8; c++) { s.cx.fillStyle = col('s' + (c + 1)); for (let i = 0; i < N.length; i += 3) if (N[i + 2] === c) s.cx.fillRect((N[i] / TAU) * s.cv.width, (0.5 - N[i + 1] / TAU) * s.cv.height, z, z); } s.nw = []; g.c.drawImage(s.cv, b.x, b.y, b.w, b.h);
    },
    read(s, p) { const q = s.o[s.o.length - 1]; const l = q?.n ? q.l / q.n : 0; return [['K', fx(p.K, 2)], ['마지막 궤도의 리아푸노프 지수', fx(l, 3)], ['판정', l > 0.02 ? '카오스' : '규칙적']]; } },
  q: [['K = 0에서 모든 궤도가 수평선인 이유는 무엇인가?', '걷어차기가 없으면 각운동량이 보존되기 때문이다. 자유도 1에 보존량 1개인 적분 가능계다.'], ['K를 0.6에서 1.2까지 올리면 위아래를 가로막던 곡선에 무슨 일이 생기는가?', '약 0.9716에서 마지막 KAM 곡선이 깨져, 하나의 카오스 궤도가 각운동량 방향으로 끝없이 퍼질 수 있게 된다.']],
  x: R`## 직관
일정한 간격으로 막대를 걷어차는데, 걷어차는 효과가 그 순간의 각도에 따라 달라진다. 걷어찰 때마다 위상공간에 점 하나를 찍는다. 규칙적인 궤도는 곡선을, 혼돈 궤도는 넓은 면을 채운다.
## 정의
해밀토니안 $H=\dfrac{p^2}{2}+K\cos\theta\sum_n\delta(t-n)$을 한 주기 적분하면 치리코프 표준 사상(standard map)이 된다.
$$p_{n+1}=p_n+K\sin\theta_n,\qquad \theta_{n+1}=\theta_n+p_{n+1}\pmod{2\pi}$$
야코비 행렬식이 1이므로 위상공간 넓이가 보존된다(리우빌 정리). 따라서 소산계와 달리 끌개가 없다.
## KAM 정리
회전수가 ‘충분히 무리수’인 불변 토러스는 작은 섭동에서도 변형될 뿐 살아남는다. 유리수 토러스는 깨져서 섬과 안장점의 사슬이 된다(푸앵카레–버코프 정리). 가장 늦게 깨지는 것은 회전수가 황금비인 곡선이며, 그 임계값은 $K_c\approx0.9716$으로 알려져 있다.
## 리아푸노프 지수
이웃한 두 궤도의 거리가 $e^{\lambda n}$으로 벌어질 때의 $\lambda$다. 접선 사상을 반복해 구하며, 양수면 카오스다. $K\gg1$에서는 $\lambda\approx\ln(K/2)$에 가까워진다.`,
  lim: '고전 결과다. 같은 계를 양자화하면 간섭 때문에 각운동량의 확산이 멈추는 동역학적 국소화가 나타난다. 자유도가 3 이상이면 KAM 토러스가 공간을 나누지 못해 아널드 확산이 가능하다.', next: ['double-pendulum', 'path-integral'],
  terms: [['위상공간', 'phase space', '위치와 운동량을 좌표로 하는 공간. 점 하나가 계의 상태 하나다.'], ['적분 가능계', 'integrable system', '자유도 수만큼 독립적인 보존량이 있어 운동이 토러스 위에 놓이는 계.'], ['KAM 정리', 'KAM theorem', '적분 가능계를 약하게 흔들어도 대부분의 불변 토러스가 살아남는다는 정리.'], ['리우빌 정리', 'Liouville’s theorem', '해밀토니안 흐름에서 위상공간의 부피가 보존된다는 정리.']],
  how: '사상을 배정밀도로 직접 반복한다. 리아푸노프 지수는 마지막에 추가한 궤도에서 계산하므로 반복 횟수가 늘수록 수렴한다.' },
];

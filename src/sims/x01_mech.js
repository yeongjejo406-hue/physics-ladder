import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, rk4, range, lin, fx, sig, mod, atan2, exp, log, tanh, sinh, asin, floor, ceil, round, RNG } from '../core/util.js';
const R = String.raw, G0 = 9.81;
const SURF = { ice: ['얼음', 0.1, 0.05], wood: ['나무', 0.4, 0.3], rub: ['고무판', 0.9, 0.7] };
// 로켓: 전체 질량 r(탑재체 1), 단 수 n, 구조비 e → 각 단의 질량비
export const stageRatio = (r, n, e) => 1 / (1 - (1 - e) * (1 - r ** (-1 / n)));
// ω(t)가 tanh 꼴로 변하는 조화 진동자의 뒤섞임 계수 |β|²
export const beta2 = (a, b, tau) => { const s = (x) => (x > 300 ? Infinity : sinh(x)), u = PI * tau * (b - a) / 2; if (PI * tau * max(a, b) > 300) return exp(2 * abs(u) - PI * tau * (a + b)); return s(u) ** 2 / (s(PI * tau * a) * s(PI * tau * b)); };
export default [
{ id: 'net-force', t: '힘의 합력과 마찰력', en: 'net force and friction', lv: 1, ib: ['A.2'],
  s: '물체를 끄는 힘을 조금씩 키우며 마찰력이 어떻게 맞서다가 어느 순간 물체가 움직이는지, 그 뒤 속력은 어떻게 변하는지 관찰한다.',
  sim: { ar: [1.0, 0.52], pan: 'pan-y', p: { F: ['당기는 힘', 'N', 0, 40, 1, 12], m: ['물체의 질량', 'kg', 1, 10, 0.5, 4], f: ['바닥', { ice: '얼음', wood: '나무', rub: '고무판' }, 'wood'] }, pre: [['아직 멈춰 있음', { F: 12, m: 4, f: 'wood' }], ['막 움직이기 시작', { F: 16, m: 4, f: 'wood' }], ['거의 마찰 없음', { F: 12, m: 4, f: 'ice' }]],
    hint: '화살표 끝을 좌우로 끌어도 당기는 힘이 바뀐다.', init: () => ({ x: 0, v: 0, f: 0, h: [] }),
    step(s, p, dt, api) { const N = p.m * G0, [, ms, mk] = SURF[p.f]; if (s.v <= 0 && p.F <= ms * N) { s.f = p.F; s.v = 0; } else { s.f = mk * N; s.v = max(0, s.v + ((p.F - s.f) / p.m) * dt); } s.x += s.v * dt; s.h.push([s.t, s.v]); if (s.h.length > 900) s.h.shift(); if (s.v > 40) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.44, 0.56]), S = g.nar ? 46 : 62, gy = A.y + A.h - 22, w = 34 + 3.4 * p.m, h = 26 + 2.6 * p.m, X = A.x + A.w * 0.4, k = (g.nar ? 2.6 : 5.2), N = p.m * G0, fr = s.v <= 0 ? min(p.F, SURF[p.f][1] * N) : s.f; g.re(A.x, gy, A.w, 12, p.f === 'ice' ? 's1/22' : p.f === 'wood' ? 's4/28' : 'sub/30'); g.ln(A.x, gy, A.x + A.w, gy, 'sub', 1.5);
      g.clip(A, () => { const o = mod(s.x, 1) * S; for (let x = X - ceil(A.w / S) * S - o; x < A.x + A.w + S; x += S) { g.ln(x, gy, x, gy + 7, 'sub', 1.4); } });
      g.re(X - w / 2, gy - h, w, h, 'grid', 'ink', 2, 4); g.tx(`${fx(p.m, 1)} kg`, X, gy - h / 2, 'ink', 12.5, 'center', 'middle', 600);
      const y1 = gy - h * 0.62, xe = X + w / 2; g.ar(xe, y1, xe + p.F * k, y1, 's1', 4); s.tip = [xe + p.F * k, y1, xe, k]; g.tx(`당기는 힘 ${fx(p.F, 0)} N`, xe + 4, y1 - 14, 'ink', 12); g.ar(X - w / 2, gy - 6, X - w / 2 - fr * k, gy - 6, 's2', 4); g.tx(`마찰력 ${fx(fr, 1)} N`, X - w / 2 - 6, gy - 22, 'ink', 12, 'right');
      const nt = p.F - fr; g.ar(X, gy - h - 14, X + nt * k, gy - h - 14, 's7', 4); g.tx(`합력 ${fx(nt, 1)} N`, X, gy - h - 30, 'ink', 12.5, 'center', 'middle', 600);
      const [P, Q] = g.cols(B, [1, 1], g.nar ? 12 : 26), fs = SURF[p.f][1] * N, fk = SURF[p.f][2] * N, V = g.plot(P, { x: [0, 40], y: [0, 40], xl: '당기는 힘 (N)', yl: '마찰력 (N)' }); V.cv([[0, 0], [fs, fs]], 's2', 2.4); if (fs < 40) { V.cv([[fs, fs], [fs, fk]], 's2', 1.4, [3, 4]); V.cv([[fs, fk], [40, fk]], 's2', 2.4); V.tx('최대 정지 마찰력', fs, fs + 3.2, 'ink', 11, fs > 22 ? 'right' : 'left', 'middle', 500, true); } V.dot(p.F, fr, 's1', 5.5);
      const T = max(6, s.t), W = g.plot(Q, { x: [T - 6, T], y: [0, max(4, ...s.h.map((q) => q[1])) * 1.1], xl: '시간 (s)', yl: '속력 (m/s)' }); W.cv(s.h, 's1', 2.4);
    },
    drag(s, p, x, y, ph, g, api) { if (!s.tip) return false; if (ph === 0 && (abs(y - s.tip[1]) > 30 || abs(x - s.tip[0]) > 40)) return false; api.set('F', clamp(round((x - s.tip[2]) / s.tip[3]), 0, 40)); },
    read(s, p) { const N = p.m * G0, fr = s.v <= 0 ? min(p.F, SURF[p.f][1] * N) : s.f; return [['마찰력의 종류', s.v > 0 ? '운동 마찰력' : p.F > 0 ? '정지 마찰력' : '없음'], ['합력', fx(p.F - fr, 1) + ' N'], ['가속도', fx((p.F - fr) / p.m, 2) + ' m/s²'], ['속력', fx(s.v, 1) + ' m/s']]; } },
  q: [['힘을 주는데도 물체가 멈춰 있다면 합력은 얼마인가?', '0이다. 정지 마찰력이 당기는 힘과 정확히 같은 크기로 맞서고 있기 때문이다. 정지 마찰력은 정해진 값이 아니라 필요한 만큼만 커진다.'], ['물체가 움직이기 시작한 뒤 힘을 그대로 두면 속력은 일정한가?', '일정하지 않다. 운동 마찰력은 최대 정지 마찰력보다 작아 합력이 남으므로 속력이 계속 증가한다. 합력이 0일 때만 속력이 일정하다.']],
  x: R`## 직관
무거운 상자를 밀 때 처음에는 꿈쩍하지 않다가 어느 힘을 넘으면 갑자기 움직인다. 움직인 뒤에는 처음보다 작은 힘으로도 계속 밀 수 있다.
## 합력
한 물체에 여러 힘이 작용하면, 물체는 그 힘들을 모두 더한 합력 하나를 받을 때와 똑같이 움직인다. 나란한 두 힘은 방향이 같으면 더하고 반대면 뺀다.
- 합력이 0이면 멈춰 있던 물체는 계속 멈춰 있고, 움직이던 물체는 같은 속도로 계속 움직인다.
- 합력이 0이 아니면 속도가 변한다. 변화는 합력이 클수록, 질량이 작을수록 빠르다.
$$\text{가속도}=\frac{\text{합력}}{\text{질량}}$$
## 마찰력
두 면이 맞닿아 있을 때 미끄러짐을 방해하는 힘이다. 바닥이 물체를 떠받치는 힘을 $N$이라 하면 다음과 같다.
- 정지 마찰력: $0$부터 $\mu_sN$까지 필요한 만큼
- 운동 마찰력: 속력과 거의 관계없이 $\mu_kN$
대개 $\mu_k<\mu_s$이다. 접촉한 넓이는 거의 영향을 주지 않는다.`,
  lim: '마찰 계수가 일정하다고 보았다. 실제로는 표면의 상태, 온도, 속력, 눌린 시간에 따라 변하며, 마찰의 원인은 두 면의 미세한 접촉점이 달라붙었다 떨어지는 데 있다. 공기 저항도 무시했다.', next: ['atwood', 'terminal-velocity'],
  terms: [['합력', 'net force', '한 물체에 작용하는 모든 힘을 더한 것과 같은 효과를 내는 하나의 힘.'], ['정지 마찰력', 'static friction', '미끄러지지 않은 두 면 사이에서 미끄러짐을 막는 힘. 최댓값이 있다.'], ['운동 마찰력', 'kinetic friction', '미끄러지고 있는 두 면 사이에서 운동을 방해하는 힘.']],
  how: '마찰 계수는 얼음 0.1과 0.05, 나무 0.4와 0.3, 고무판 0.9와 0.7(정지, 운동)로 정한 대푯값이다. 속력이 40 m/s에 이르면 멈춘다.' },

{ id: 'work-tools', t: '도르래, 빗면과 일의 원리', en: 'simple machines and work', lv: 1, ib: ['A.3'],
  s: '물체를 1 m 들어 올리는 여러 도구를 비교하며, 힘이 줄어든 만큼 당기는 거리가 늘어나 일의 양은 같아짐을 확인한다.',
  sim: { ar: [1.2, 0.52], re: ['k'], p: { k: ['도구', { f: '고정 도르래', m: '움직도르래', c: '복합 도르래', s: '빗면' }, 'm'], W: ['물체의 무게', 'N', 20, 200, 10, 120], w: ['움직이는 도르래의 무게', 'N', 0, 40, 5, 0, { if: (p) => p.k === 'm' || p.k === 'c' }], a: ['빗면의 기울기', '°', 10, 60, 5, 30, { if: (p) => p.k === 's' }] },
    calc: (p) => { if (p.k === 's') { const c = sin(p.a * DEG); return { n: 1 / c, F: p.W * c }; } const n = { f: 1, m: 2, c: 4 }[p.k]; return { n, F: (p.W + (n > 1 ? p.w : 0)) / n }; }, init: () => ({ h: 0 }), step(s, p, dt, api) { s.h = min(1, s.h + dt * 0.22); if (s.h >= 1) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4], 14) : g.cols(g.R, [0.5, 0.5], 26), c = this.calc(p), S0 = c.n * 1, h = s.h;
      if (p.k === 's') { const a = p.a * DEG, b = 1 / tan(a), S = min((A.w - 70) / b, (A.h - 78) / 1.15), x0 = A.x + (A.w - b * S) / 2, y0 = A.y + A.h - 24, x1 = x0 + b * S, y1 = y0 - S; g.pl([[x0, y0], [x1, y0], [x1, y1]], 'sub', 2, { close: true, fill: 'grid' }); g.arc(x0, y0, 30, -a, 0, 'sub', 1.5); g.tx(`${p.a}°`, x0 + 36, y0 - 9, 'ink', 12); g.ln(x1 + 12, y0, x1 + 12, y1, 'sub', 1.4); g.tx('1 m', x1 + 18, (y0 + y1) / 2, 'ink', 12); const z = 17, d = h / sin(a), q = (u, v) => [x0 + (u * cos(a)) * S - v * sin(a), y0 - (u * sin(a)) * S - v * cos(a)]; const o = (z * 0.9) / S, dd = o + d * (1 - (2 * o) / (1 / sin(a) + 1e-9)); g.pl([[-z, 0], [z, 0], [z, 2 * z], [-z, 2 * z]].map(([m, v]) => { const e = q(dd, v); return [e[0] + m * cos(a), e[1] - m * sin(a)]; }), 'ink', 2, { close: true, fill: 's4/70' }); const e = q(dd, z), L = 26 + c.F * 0.36; g.ar(e[0] + z * cos(a), e[1] - z * sin(a), e[0] + (z + L) * cos(a), e[1] - (z + L) * sin(a), 's1', 4); g.tx(`미는 힘 ${fx(c.F, 0)} N`, A.x + 4, A.y + 12, 'ink', 13, 'left', 'middle', 600); }
      else {
        const n = c.n, w = min(44, A.w / (n + 4)), x0 = A.x + A.w / 2 - (n * w) / 2 - 8, yt = A.y + 40, S = (A.h - 176) * 0.98, yl = A.y + A.h - 58 - h * S, r = w / 2 - 1, ym = yl - 26, xs = range(n + 1, (i) => x0 + i * w), hy = A.y + A.h - 46; g.re(x0 - 26, A.y + 4, n * w + 52, 7, 'sub/70'); const wh = (x, y) => { g.ci(x, y, r - 2, 'grid', 'sub', 1.6); g.ci(x, y, 2.5, 'ink'); }, top = n === 1 ? [0] : range(n / 2, (i) => 2 * i + 1), bot = n === 1 ? [] : range(n / 2, (i) => 2 * i);
        for (const i of top) { g.ln(xs[i] + w / 2, A.y + 10, xs[i] + w / 2, yt, 'sub', 2); wh(xs[i] + w / 2, yt); g.arc(xs[i] + w / 2, yt, w / 2, PI, TAU, 's1', 2.4); } for (const i of bot) { wh(xs[i] + w / 2, ym); g.arc(xs[i] + w / 2, ym, w / 2, 0, PI, 's1', 2.4); }
        xs.forEach((x, i) => { const a = i === 0 && n > 1 ? A.y + 11 : yt, b = i === n ? hy : n === 1 ? yl : ym; g.ln(x, a, x, b, 's1', 2.4); if (i < n) { g.ci(x, (a + b) / 2, 9, 'stage', 's1', 1.4); g.tx(i + 1, x, (a + b) / 2, 'ink', 11, 'center', 'middle', 600); } }); { const x = xs[n], o = mod(h * n, 0.25) * S; for (let y = yt + 6 + o; y < hy - 4; y += 0.25 * S) g.ci(x, y, 3, 's1'); }
        const lx = n === 1 ? xs[0] : (xs[0] + xs[n - 1]) / 2; if (n > 1) { g.ln(xs[0] + w / 2, ym, xs[n - 2] + w / 2, ym, 'sub', 3); g.ln(lx, ym, lx, yl, 'sub', 2.4); } g.re(lx - 24, yl, 48, 38, 's4/70', 'ink', 2, 4); g.tx(`${p.W} N`, lx, yl + 19, 'ink', 12, 'center', 'middle', 600); g.ar(xs[n], hy, xs[n], hy + 16 + c.F * 0.12, 's1', 4); g.tx(`당기는 힘 ${fx(c.F, 0)} N`, xs[n] + 12, hy - 4, 'ink', 13, 'left', 'middle', 600);
        g.ln(lx - 40, A.y + A.h - 20, lx - 40, A.y + A.h - 20 - h * S, 's2', 3); g.tx(`${fx(h, 2)} m`, lx - 45, A.y + A.h - 20 - (h * S) / 2, 'ink', 12, 'right');
      }
      const V = g.plot(B, { x: [0, max(4.2, S0 * 1.06)], y: [0, 220], xl: '힘을 준 거리 (m)', yl: '힘 (N)' }); g.re(V.X(0), V.Y(0), V.X(h) - V.X(0), V.Y(p.W) - V.Y(0), 's2/30', 's2', 1.6); g.re(V.X(0), V.Y(0), V.X(1) - V.X(0), V.Y(p.W) - V.Y(0), null, 's2', 1.2); g.re(V.X(0), V.Y(0), V.X(h * c.n) - V.X(0), V.Y(c.F) - V.Y(0), 's1/38', 's1', 1.6); g.re(V.X(0), V.Y(0), V.X(S0) - V.X(0), V.Y(c.F) - V.Y(0), null, 's1', 1.2); g.leg([['직접 들 때의 일', 's2'], ['도구로 한 일', 's1']], V.b.x + V.b.w, V.b.y + 8, 'right', true);
    },
    read(s, p) { const c = this.calc(p); return [['당기는 힘', fx(c.F, 1) + ' N'], ['1 m 올리는 데 당길 거리', fx(c.n, 2) + ' m'], ['도구로 한 일', fx(c.F * c.n, 0) + ' J'], ['직접 들 때의 일', fx(p.W, 0) + ' J']]; } },
  q: [['움직도르래 하나를 쓰면 힘이 절반이 된다. 줄은 얼마나 당겨야 물체가 1 m 올라가는가?', '2 m다. 물체를 받치는 두 가닥이 각각 1 m씩 짧아져야 하기 때문이다.'], ['움직이는 도르래에도 무게가 있으면 일의 양은 여전히 같은가?', '도구로 한 일이 더 커진다. 도르래까지 함께 들어 올려야 하기 때문이다. 일의 원리는 도구가 가볍고 마찰이 없는 이상적인 경우의 규칙이다.']],
  x: R`## 직관
가파른 길은 짧지만 힘들고, 완만한 길은 편하지만 길다. 힘과 거리 중 하나를 줄이면 다른 하나가 늘어난다.
## 일
힘을 준 방향으로 물체가 움직였을 때 힘과 이동 거리의 곱을 일이라 한다.
$$W=F\,s$$
그래프에서 일은 직사각형의 넓이다. 파란 직사각형은 낮고 길며, 주황 직사각형은 높고 짧지만 넓이가 같다.
## 받치는 줄의 수
줄 하나에 걸리는 힘은 어디서나 같다. 물체를 $n$가닥이 받치면 각 가닥은 무게의 $1/n$만 맡는다.
$$F=\frac{W}{n},\qquad s=n\,h$$
고정 도르래는 $n=1$이라 힘의 크기는 그대로이고 방향만 바뀐다.
## 빗면
기울기가 $\theta$인 빗면에서는 무게 중 빗면을 따라 내려가려는 성분만 이기면 된다.
$$F=W\sin\theta,\qquad s=\frac{h}{\sin\theta}$$
두 값을 곱하면 $\theta$가 사라지고 항상 $Wh$가 남는다.`,
  lim: '줄의 무게, 도르래 축의 마찰, 빗면의 마찰을 무시했다. 실제 도구의 효율은 100%보다 작고, 도르래를 많이 쓸수록 마찰로 잃는 일이 커진다.', next: ['atwood', 'energy-track'],
  terms: [['일', 'work', '힘과 힘의 방향으로 이동한 거리의 곱. 단위는 줄(J)이다.'], ['움직도르래', 'movable pulley', '물체와 함께 움직이며 두 가닥의 줄이 물체를 받치게 하는 도르래.'], ['효율', 'efficiency', '도구에 해 준 일 가운데 쓸모 있게 쓰인 일의 비율.']],
  how: '물체를 일정한 속력으로 천천히 들어 올리는 경우의 힘을 표시했다. 막 움직이기 시작할 때는 이보다 조금 큰 힘이 필요하다.' },

{ id: 'atwood', t: '연결된 물체와 장력', en: 'connected bodies and tension', lv: 2, ib: ['A.2'],
  s: '줄로 이어진 두 물체의 가속도와 장력을 구하고, 줄의 장력이 왜 추의 무게와 같지 않은지 자유 물체도로 확인한다.',
  sim: { ar: [1.12, 0.52], re: true, p: { k: ['배치', { a: '도르래 양쪽', t: '책상 위에서 끌기' }, 'a'], m1: ['물체 1', 'kg', 1, 10, 0.5, 3], m2: ['물체 2', 'kg', 1, 10, 0.5, 5], mu: ['책상의 마찰 계수', '', 0, 0.8, 0.05, 0.2, { if: (p) => p.k === 't' }], M: ['도르래의 질량', 'kg', 0, 8, 0.5, 0] }, pre: [['거의 같은 질량', { k: 'a', m1: 5, m2: 5.5, M: 0 }], ['무거운 도르래', { k: 'a', m1: 3, m2: 5, M: 8 }], ['책상과 추', { k: 't', m1: 5, m2: 3, mu: 0.2, M: 0 }]],
    calc(p) { const I = p.m1 + p.m2 + p.M / 2; if (p.k === 'a') { const a = ((p.m2 - p.m1) * G0) / I; return { a, T1: p.m1 * (G0 + a), T2: p.m2 * (G0 - a), f: 0 }; } const fm = p.mu * p.m1 * G0; if (p.m2 * G0 <= fm) return { a: 0, T1: p.m2 * G0, T2: p.m2 * G0, f: p.m2 * G0 }; const a = (p.m2 * G0 - fm) / I; return { a, T1: p.m1 * a + fm, T2: p.m2 * (G0 - a), f: fm }; },
    init(p) { return { x: p.k === 'a' ? 0 : -0.9, v: 0, c: this.calc(p) }; }, step(s, p, dt, api) { const L = 0.95; s.v += s.c.a * dt; s.x += s.v * dt; if (abs(s.x) > L) { s.x = clamp(s.x, -L, L); api.stop(); } if (abs(s.c.a) < 1e-9 && s.t > 3) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.52, 0.48], 14) : g.cols(g.R, [0.48, 0.52], 26), c = s.c, z = (m) => 26 + m * 2.4, bx = (x, y, m, k, n) => { const w = z(m); g.re(x - w / 2, y, w, w, k, null, 0, 4); g.tx(n, x, y + w / 2, 'stage', 13, 'center', 'middle', 700); };
      if (p.k === 'a') { const r = 22 + p.M * 2, cx = A.x + A.w / 2, cy = A.y + 14 + r, S = (A.h - r - 100) / 2, ym = cy + 16 + S; g.ln(cx, A.y, cx, cy, 'sub', 4); g.ci(cx, cy, r, 'grid', 'ink', 2); const th = (s.x * S) / r; for (let i = 0; i < 3; i++) g.ln(cx, cy, cx + (r - 3) * cos(th + (i * TAU) / 3), cy + (r - 3) * sin(th + (i * TAU) / 3), 'sub', 2); g.arc(cx, cy, r + 1, PI, TAU, 'ink', 2); const y1 = ym - s.x * S, y2 = ym + s.x * S; g.ln(cx - r, cy, cx - r, y1, 'ink', 2); g.ln(cx + r, cy, cx + r, y2, 'ink', 2); bx(cx - r - (p.M < 3 ? 6 : 0), y1, p.m1, 's1', '1'); bx(cx + r + (p.M < 3 ? 6 : 0), y2, p.m2, 's2', '2'); if (abs(c.a) > 1e-9) { const d = c.a > 0 ? 1 : -1; g.ar(cx + r + 48, ym + 10 - 20 * d, cx + r + 48, ym + 10 + 20 * d, 's7', 3); g.ar(cx - r - 48, ym + 10 + 20 * d, cx - r - 48, ym + 10 - 20 * d, 's7', 3); } }
      else { const r = 14 + p.M, ty = A.y + A.h * 0.34, xe = A.x + A.w * 0.68, S = min((A.w * 0.4) / 1.9, (A.h * 0.42) / 1.9); g.re(A.x, ty, xe - A.x, 10, 'sub/50'); g.re(A.x + 16, ty + 10, 10, A.h - (ty - A.y) - 14, 'sub/30'); const w1 = z(p.m1), yc = ty - w1 / 2, py = yc + r, px = xe + 6, x1 = A.x + A.w * 0.24 + (s.x + 0.95) * S; g.ln(xe - 4, ty + 4, px, py, 'sub', 4); g.ci(px, py, r, 'grid', 'ink', 2); g.ln(x1, yc, px, yc, 'ink', 2); const y2 = py + 22 + (s.x + 0.95) * S; g.ln(px + r, py, px + r, y2, 'ink', 2); g.arc(px, py, r, -PI / 2, 0, 'ink', 2); bx(x1, ty - w1, p.m1, 's1', '1'); bx(px + r, y2, p.m2, 's2', '2'); if (c.a > 1e-9) { g.ar(x1 - 20, ty - w1 - 14, x1 + 22, ty - w1 - 14, 's7', 3); } }
      const k = min(B.h / 2 - 44, 100) / max(p.m1 * G0, p.m2 * G0, c.T1, c.T2), F = g.cols(B, [1, 1], 8); const D = (r, i, m, T) => { const x = r.x + r.w / 2 - 12, y = r.y + r.h / 2 + 6, w = m * G0, col = i === 1 ? 's1' : 's2'; g.tx(`물체 ${i}에 작용하는 힘`, r.x + r.w / 2, r.y + 8, 'ink', 12.5, 'center', 'middle', 600); if (p.k === 't' && i === 1) { const kk = min(k, (r.w / 2 - 14) / max(T, 1)); g.ar(x + 12, y, x + 12 + T * kk, y, 's3', 3.5); g.tx(`장력 ${fx(T, 1)} N`, x + 14, y - 14, 'ink', 11.5); if (c.f > 0) { g.ar(x + 12, y, x + 12 - c.f * kk, y, 's8', 3.5); g.tx(`마찰력 ${fx(c.f, 1)} N`, x + 10, y + 16, 'ink', 11.5, 'right'); } g.ci(x + 12, y, 6, col); } else { g.ar(x, y, x, y - T * k, 's3', 3.5); g.tx(`장력`, x + 9, y - T * k * 0.62 - 7, 'ink', 11.5); g.tx(`${fx(T, 1)} N`, x + 9, y - T * k * 0.62 + 8, 'ink', 11.5); g.ar(x, y, x, y + w * k, 's4', 3.5); g.tx('무게', x + 9, y + w * k * 0.62 - 7, 'ink', 11.5); g.tx(`${fx(w, 1)} N`, x + 9, y + w * k * 0.62 + 8, 'ink', 11.5); g.ci(x, y, 6, col); const nt = (T - w) * k; if (abs(nt) > 3) { g.ar(x - 20, y, x - 20, y - nt, 's7', 4); g.tx('합력', x - 25, y - nt / 2, 'ink', 11.5, 'right'); } } }; D(F[0], 1, p.m1, c.T1); D(F[1], 2, p.m2, c.T2);
    },
    read(s, p) { const c = s.c; return [['가속도', fx(abs(c.a), 2) + ' m/s²'], ...(p.M > 0 ? [['장력 1, 장력 2', `${fx(c.T1, 1)}, ${fx(c.T2, 1)} N`]] : [['장력', fx(c.T1, 1) + ' N']]), ['물체 2의 무게', fx(p.m2 * G0, 1) + ' N'], ['속력', fx(abs(s.v), 2) + ' m/s']]; } },
  q: [['내려가는 물체 2에 걸린 줄의 장력은 물체 2의 무게와 비교해 큰가, 작은가?', '작다. 아래로 가속하려면 아래 방향 합력이 필요하므로 위로 당기는 장력이 무게보다 작아야 한다. 올라가는 물체에서는 반대로 장력이 무게보다 크다.'], ['도르래에 질량이 있으면 양쪽 장력은 같은가?', '다르다. 도르래의 회전을 빠르게 하려면 돌림힘이 필요하고, 그 돌림힘은 두 장력의 차이에서 나온다.']],
  x: R`## 직관
줄이 늘어나지 않으면 두 물체는 같은 크기의 속도와 가속도로 움직인다. 그래서 두 물체 전체를 한 덩어리로 보고 가속도를 구한 뒤, 하나씩 떼어 내어 장력을 구할 수 있다.
## 자유 물체도
물체 하나만 떼어 그리고 그 물체가 받는 힘만 표시한 그림이다. 위쪽을 양(+)으로, 물체 2가 내려가는 가속도의 크기를 $a$라 하면
$$T-m_1g=m_1a,\qquad m_2g-T=m_2a$$
이다. 두 식을 더하면 $T$가 사라진다.
$$a=\frac{m_2-m_1}{m_1+m_2}g,\qquad T=\frac{2m_1m_2}{m_1+m_2}g$$
## 책상 위의 물체를 끌 때
$$a=\frac{m_2g-\mu m_1g}{m_1+m_2}$$
$m_2\le\mu m_1$이면 움직이지 않고, 정지 마찰력이 장력과 같아진다.
## 도르래에 질량이 있을 때
원판형 도르래(질량 $M$, $I=\tfrac12MR^2$)에는 $(T_2-T_1)R=I\alpha$와 $a=R\alpha$가 더해진다. 결과는 분모에 $M/2$가 붙는 것이다.
$$a=\frac{m_2-m_1}{m_1+m_2+M/2}g$$
## 쓰임새
$m_1$과 $m_2$를 비슷하게 하면 가속도가 $g$보다 훨씬 작아져 시계로 재기 쉽다. 애트우드가 1784년에 이 장치로 등가속도 운동을 측정한 이유다.`,
  lim: '줄이 늘어나지 않고 질량이 없으며 도르래에서 미끄러지지 않는다고 가정했다. 줄의 질량을 고려하면 한쪽으로 넘어간 줄의 무게 때문에 가속도가 시간에 따라 커진다. 책상의 정지 마찰 계수와 운동 마찰 계수를 같은 값으로 두었다.', next: ['rolling', 'least-action'],
  terms: [['장력', 'tension', '팽팽한 줄이 양 끝의 물체를 당기는 힘.'], ['자유 물체도', 'free-body diagram', '한 물체에 작용하는 힘만 화살표로 나타낸 그림.'], ['구속 조건', 'constraint', '줄의 길이가 일정하다는 것처럼 물체들의 운동을 묶는 조건.']],
  how: '중력 가속도는 9.81 m/s²이다. 물체가 줄의 끝에 이르면 멈춘다. 화살표의 길이는 두 자유 물체도에서 같은 축척이다.' },

{ id: 'circular-motion', t: '원운동과 구심력', en: 'circular motion', lv: 2, ib: ['A.2', 'D.1', 'D.3'],
  s: '속력이 일정해도 방향이 바뀌면 가속도가 생긴다는 것을 속도 벡터의 차이로 확인하고, 줄이 끊어지면 어디로 가는지 예측한다.',
  sim: { ar: [1.14, 0.5], p: { r: ['반지름', 'm', 0.5, 3, 0.1, 2], v: ['속력', 'm/s', 1, 8, 0.1, 4], m: ['질량', 'kg', 0.2, 3, 0.1, 0.5], d: ['비교할 시간 간격', 's', 0.02, 0.6, 0.02, 0.2] }, acts: { '줄 끊기 / 다시 잇기': (s) => { s.cut = !s.cut; } },
    init: () => ({ th: -0.6, cut: false, q: null }), step(s, p, dt) { if (!s.cut) { s.th += (p.v / p.r) * dt; s.q = [p.r * cos(s.th), p.r * sin(s.th)]; s.u = [-p.v * sin(s.th), p.v * cos(s.th)]; s.tr = null; } else { s.tr ||= [...s.q]; s.q = [s.q[0] + s.u[0] * dt, s.q[1] + s.u[1] * dt]; if (hypot(...s.q) > 6.5) { s.cut = false; } } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.58, 0.42], 12) : g.cols(g.R, [0.54, 0.46], 26), V = g.view(A, [-3.5, 3.5], [-3.35, 3.35]), O = [V.X(0), V.Y(0)], q = s.q || [p.r * cos(s.th), p.r * sin(s.th)], u = s.u || [-p.v * sin(s.th), p.v * cos(s.th)], w = p.v / p.r, k = 0.26 * V.sx, P = (a) => [V.X(a[0]), V.Y(a[1])];
      g.ci(...O, p.r * V.sx, null, 'line', 1.6); g.ci(...O, 3.5, 'sub'); g.clip(A, () => {
        if (s.cut) { g.ln(...P(s.tr), ...P([s.tr[0] + s.u[0] * 9, s.tr[1] + s.u[1] * 9]), 'sub', 1.3, [4, 4]); g.tx('접선 방향으로 직선 운동', A.x + 4, A.y + A.h - 10, 'ink', 12); }
        else { const b = s.th + w * p.d, h = [p.r * cos(b), p.r * sin(b)], uh = [-p.v * sin(b), p.v * cos(b)]; g.ln(...O, ...P(q), 'ink', 1.8); g.ln(...O, ...P(h), 'line', 1.2, [3, 3]); g.ci(...P(h), 6, null, 's1', 1.6); g.ar(...P(h), P(h)[0] + uh[0] * k, P(h)[1] - uh[1] * k, 's1/50', 2.4); const c = p.r; const F = min(1.5, 0.55 + 0.03 * ((p.m * p.v * p.v) / p.r)) * V.sx; g.ar(...P(q), P(q)[0] - cos(s.th) * F, P(q)[1] + sin(s.th) * F, 's2', 3.6); }
        g.ar(...P(q), P(q)[0] + u[0] * k, P(q)[1] - u[1] * k, 's1', 3.2); g.ci(...P(q), 7 + p.m * 1.6, 'ink'); }); g.leg([['속도', 's1'], ['구심력(줄의 장력)', 's2']], A.x, A.y + 8);
      const H = g.view({ x: B.x, y: B.y + 22, w: B.w, h: B.h - 22 }, [-1.3, 1.3], [-1.25, 1.25]), o = [H.X(0), H.Y(0)], a = s.th + PI / 2, b = a + w * p.d, e = (t) => [H.X(cos(t)), H.Y(sin(t))]; g.tx('속도 벡터를 한 점에 모아 그린 그림', B.x, B.y + 8, 'sub', 12); g.ci(...o, H.sx, null, 'line', 1.3); if (!s.cut) { g.ar(...o, ...e(b), 's1/50', 2.6); g.ar(...o, ...e(a), 's1', 3.2); g.ar(...e(a), ...e(b), 's7', 3.6); const m = e((a + b) / 2), L = 1.16; g.tx('Δv', H.X(L * cos((a + b) / 2)), H.Y(L * sin((a + b) / 2)), 'ink', 13, 'center', 'middle', 600); } else { g.ar(...o, ...e(atan2(s.u[1], s.u[0])), 's1', 3.2); g.tx('속도가 변하지 않는다', H.X(0), H.Y(-1.12), 'ink', 12, 'center'); }
    },
    read(s, p) { const w = p.v / p.r, dv = 2 * p.v * abs(sin((w * p.d) / 2)); return [['주기', fx(TAU / w, 2) + ' s'], ['구심 가속도 v²/r', fx((p.v * p.v) / p.r, 2) + ' m/s²'], ['|Δv| ÷ Δt', fx(dv / p.d, 2) + ' m/s²'], ['필요한 구심력', fx((p.m * p.v * p.v) / p.r, 2) + ' N']]; } },
  q: [['줄이 끊어지면 공은 바깥쪽으로 튀어 나가는가?', '바깥쪽이 아니라 끊어진 순간의 접선 방향으로 직선 운동을 한다. 바깥으로 미는 힘은 없었고, 안쪽으로 당기던 힘이 사라졌을 뿐이다.'], ['비교할 시간 간격을 줄이면 Δv의 방향은 어디를 향하는가?', '두 속도 벡터에 점점 수직이 되어, 물체에서 원의 중심을 향하는 방향이 된다. 크기를 Δt로 나눈 값은 v²/r에 가까워진다.']],
  x: R`## 직관
자동차가 모퉁이를 돌 때 속도계의 눈금은 그대로여도 몸은 쏠린다. 속도는 크기와 방향을 함께 가진 양이어서, 방향만 바뀌어도 속도가 변한 것이다.
## 정의
각속도 $\omega=\Delta\theta/\Delta t$, 주기 $T=2\pi/\omega$, 속력 $v=r\omega$이다.
## 구심 가속도의 유도
시간 $\Delta t$ 동안 위치 벡터와 속도 벡터는 똑같이 $\Delta\theta=\omega\Delta t$만큼 회전한다. 오른쪽 그림에서 두 속도 벡터와 $\Delta v$는 이등변삼각형을 이루므로
$$|\Delta v|=2v\sin\frac{\Delta\theta}{2}\approx v\,\Delta\theta$$
이고, $\Delta t\to0$이면
$$a=\frac{|\Delta v|}{\Delta t}\to v\omega=\frac{v^2}{r}=r\omega^2$$
이다. 이때 $\Delta v$는 속도에 수직이며 중심을 향한다.
## 구심력
구심력은 새로운 종류의 힘이 아니라, 중심을 향하는 합력의 이름이다.
$$F=\frac{mv^2}{r}$$
줄에 매단 공에서는 장력, 달에서는 중력, 커브 길의 자동차에서는 마찰력, 자기장 속의 전자에서는 자기력이 이 역할을 한다.
## 일은 하지 않는다
힘이 항상 속도에 수직이므로 속력은 변하지 않는다.`,
  lim: '속력이 일정한 등속 원운동이다. 연직면에서 도는 공처럼 속력이 변하면 접선 방향 가속도가 더해진다. 회전하는 사람의 입장에서 나타나는 원심력은 좌표계를 회전시켰기 때문에 도입하는 관성력이다.', next: ['kepler', 'coriolis', 'lorentz-force'],
  terms: [['구심 가속도', 'centripetal acceleration', '원운동에서 중심을 향하는 가속도. $v^2/r$이다.'], ['각속도', 'angular velocity', '단위 시간 동안 회전한 각도.'], ['호도그래프', 'hodograph', '속도 벡터의 시작점을 한 점에 모아 끝점의 자취를 그린 그림.']],
  how: '줄의 질량과 중력을 무시한 수평면 위의 원운동이다. 구심력 화살표의 길이는 화면에 맞게 조절했다.' },

{ id: 'rocket', t: '로켓 방정식과 다단 분리', en: 'rocket equation', lv: 3, ib: [],
  s: '질량이 줄어드는 물체의 운동량 보존에서 로켓 방정식을 얻고, 빈 연료통을 버리는 것이 왜 유리한지 같은 질량으로 비교한다.',
  sim: { ar: [1.02, 0.52], re: true, p: { n: ['단의 수', { 1: '1단', 2: '2단', 3: '3단' }, '2'], u: ['분사 속도', 'km/s', 2, 4.6, 0.1, 3.2], r: ['전체 질량 ÷ 탑재체 질량', '', 5, 200, 5, 50], e: ['각 단에서 구조물의 비율', '%', 4, 20, 1, 10], g: ['중력 손실 포함', false] }, pre: [['1단', { n: '1', u: 3.2, r: 50, e: 10 }], ['2단', { n: '2', u: 3.2, r: 50, e: 10 }], ['3단', { n: '3', u: 3.2, r: 50, e: 10 }]],
    init(p) { const n = +p.n, e = p.e / 100, q = p.r ** (1 / n), S = []; let M = p.r; for (let i = 0; i < n; i++) { const next = M / q, st = M - next; S.push({ M, next, prop: st * (1 - e), str: st * e }); M = next; } return { S, i: 0, m: p.r, v: 0, H: [[0, 0]], T: 0, left: S[0].prop, drop: [], mark: [], id: n * p.u * log(stageRatio(p.r, n, e)) }; },
    step(s, p, dt, api) { const D = dt * 60, k = 6; for (let j = 0; j < k; j++) { if (s.i >= s.S.length) { api.stop(); return; } const S = s.S[s.i], h = D / k, md = (S.M * 0.02) / p.u, dm = min(md * h, s.left), t = dm / md; s.v += p.u * log(s.m / (s.m - dm)) - (p.g ? 0.00981 * t : 0); s.m -= dm; s.left -= dm; s.T += t; if (s.left <= 1e-12) { s.mark.push([s.T, s.v]); s.m = S.next; s.drop.push({ i: s.i, y: 0 }); s.i++; s.left = s.S[s.i]?.prop || 0; } } s.H.push([s.T, s.v]); for (const d of s.drop) d.y += dt * 60; },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.cols(g.R, [0.26, 0.74], 10) : g.cols(g.R, [0.24, 0.76], 26), n = s.S.length, H = A.h * 0.7, h = H / (n + 0.7), W = min(54, A.w * 0.62), cx = A.x + A.w / 2, yb = A.y + A.h - 54; g.clip(A, () => {
        const wd = (i) => W * (1 - 0.18 * i), ys = (i) => yb - (i + 1) * h, seg = (i, dy, f) => { const w = wd(i), y = ys(i) + dy, pf = f * (h - 12); g.re(cx - w / 2, y + 2, w, h - 4, 'grid', 'ink', 1.8, 4); g.re(cx - w / 2 + 4, y + h - 6 - pf, w - 8, pf, 's1/75'); g.pl([[cx - w * 0.2, y + h - 2], [cx + w * 0.2, y + h - 2], [cx + w * 0.3, y + h + 6], [cx - w * 0.3, y + h + 6]], 'ink', 1.5, { close: true, fill: 'sub/50' }); }; for (let i = n - 1; i >= 0; i--) { const d = s.drop.find((q) => q.i === i); if (d) { if (d.y < A.h) seg(i, d.y * (1 + d.y * 0.012), 0); } else seg(i, 0, i === s.i ? s.left / s.S[i].prop : 1); }
        const w = wd(n - 1) * 0.86, y = ys(n - 1); g.pl([[cx - w / 2, y], [cx - w / 2, y - h * 0.22], [cx, y - h * 0.62], [cx + w / 2, y - h * 0.22], [cx + w / 2, y]], 'ink', 1.8, { close: true, fill: 's4/80' }); if (s.i < n && !s.done) { const y0 = ys(s.i) + h + 7, L = 26 + 10 * sin(s.t * 40); g.pl([[cx - 8, y0], [cx, y0 + L], [cx + 8, y0]], null, 0, { fill: 's2', close: true }); } });
      const vm = max(p.g ? s.id : s.id, 8) * 1.12, V = g.plot(B, { x: [0, max(60, s.S.reduce((a, S) => a + (S.prop / (S.M * 0.02)) * p.u, 0)) * 1.04], y: [0, vm], xl: '시간 (s)', yl: '속도 (km/s)' }); V.hl(s.id, 's3', `치올콥스키 값 ${fx(s.id, 2)}`, [5, 4], 'left'); V.hl(7.8, 'sub', '낮은 지구 궤도의 속력 7.8', [2, 4]); V.cv(s.H, 's1', 2.8); s.mark.forEach((q, i) => V.dot(q[0], q[1], 's2', 5, i < n - 1 ? `${i + 1}단 분리` : null)); V.dot(...s.H[s.H.length - 1], 's1', 5);
    },
    read(s, p) { const q = stageRatio(p.r, +p.n, p.e / 100); return [['현재 속도', fx(s.v, 2) + ' km/s'], ['남은 질량', fx((s.m / p.r) * 100, 1) + '%'], ['한 단의 질량비 m_0/m_f', fx(q, 2)], ['이상적인 속도 변화', fx(s.id, 2) + ' km/s']]; } },
  q: [['같은 분사 속도로 최종 속도를 2배로 늘리려면 질량비를 2배로 하면 되는가?', '질량비를 제곱해야 한다. 속도 변화가 질량비의 로그에 비례하기 때문이다. 질량비 7로 부족했다면 49가 필요하다.'], ['전체 질량과 연료의 비율이 같은데 단을 나누면 왜 더 빨라지는가?', '다 쓴 연료통과 엔진까지 가속하는 데 연료를 쓰지 않아도 되기 때문이다. 3단 이후에는 이득이 줄고 구조가 복잡해진다.']],
  x: R`## 직관
얼음판 위에서 공을 뒤로 던지면 몸이 앞으로 간다. 로켓은 자신의 일부를 계속 뒤로 던져 앞으로 간다. 밀어 낼 바닥이나 공기는 필요하지 않다.
## 유도
외력이 없다고 하자. 시간 $dt$ 동안 질량이 $m$에서 $m+dm$($dm<0$)으로 줄고, $-dm$만큼의 가스가 로켓에 대해 속력 $u$로 뒤로 나간다. 운동량 보존은
$$mv=(m+dm)(v+dv)+(-dm)(v-u)$$
이고, 이차항 $dm\,dv$를 버리면
$$m\,dv=-u\,dm$$
이다. 양변을 $m$으로 나누어 적분하면 치올콥스키의 로켓 방정식을 얻는다.
$$\Delta v=u\ln\frac{m_0}{m_f}$$
걸린 시간이나 추력의 크기는 결과에 나타나지 않는다. 추력은 $T=u\,|\dot m|$이다.
## 질량비의 한계
연료통과 엔진의 비율 $\varepsilon$ 때문에 질량비는 한없이 커질 수 없다. 탑재체가 0이어도 $m_0/m_f\le1/\varepsilon$이므로 1단으로는 $\Delta v<u\ln(1/\varepsilon)$이다.
## 다단 로켓
$n$개의 단을 비슷하게 나누면 각 단의 $\Delta v$가 더해진다. 전체 질량 대 탑재체 질량의 비가 $\Lambda$이면
$$\Delta v=-n\,u\ln\!\left[\varepsilon+(1-\varepsilon)\Lambda^{-1/n}\right]$$
이고, $n\to\infty$에서 $(1-\varepsilon)\,u\ln\Lambda$로 수렴한다.
## 중력 손실
중력을 거슬러 연직으로 연소하는 동안에는 $g\,t_b$만큼 속도를 잃는다. 이때는 빨리 태울수록 유리하다.`,
  lim: '공기 저항, 고도에 따른 분사 속도의 변화, 비행 방향의 변화를 무시했고, 모든 단의 분사 속도와 구조 비율을 같게 두었다. 중력 손실은 연직 상승을 가정한 최댓값에 가깝다. 분사 속도가 빛의 속력에 가까우면 상대론적 로켓 방정식을 써야 한다.', next: ['relativistic-dynamics', 'hohmann'],
  terms: [['로켓 방정식', 'Tsiolkovsky rocket equation', '분사 속도와 질량비로 속도 변화를 주는 식.'], ['질량비', 'mass ratio', '연소 전 질량을 연소 후 질량으로 나눈 값.'], ['추력', 'thrust', '분사로 로켓이 받는 힘. 분사 속도와 질량 방출률의 곱이다.'], ['비추력', 'specific impulse', '추진제의 단위 무게가 내는 충격량. 분사 속도를 $g_0$로 나눈 값과 같다.']],
  how: '각 단은 점화 순간의 가속도가 20 m/s²가 되도록 일정한 비율로 연료를 태운다. 단 사이의 질량비는 모두 같다. 시간은 60배 빠르게 흐른다.' },

{ id: 'coriolis', t: '회전하는 좌표계와 코리올리 힘', en: 'rotating frames and the Coriolis force', lv: 3, ib: [],
  s: '같은 공의 운동을 밖에서 볼 때와 회전하는 원판 위에서 볼 때를 나란히 놓고, 두 설명을 잇는 관성력을 확인한다.',
  sim: { ar: [0.7, 0.5], re: true, p: { k: ['상황', { b: '원판 위에서 던진 공', f: '푸코 진자' }, 'b'], O: ['각속도 Ω', 'rad/s', -2, 2, 0.1, 0.8], v: ['공의 속력(원판 기준)', 'm/s', 0.5, 4, 0.1, 1.5, { if: (p) => p.k === 'b' }], a: ['던지는 방향', '°', -90, 90, 5, 0, { if: (p) => p.k === 'b' }] }, pre: [['중심을 향해 던지기', { k: 'b', O: 0.8, v: 1.5, a: 0 }], ['원판 위에 정지하도록', { k: 'b', O: 1, v: 1.6, a: 90 }], ['푸코 진자', { k: 'f', O: 0.3 }]],
    acc: (p) => (y) => { const [x, z, u, w] = y, k = p.k === 'f' ? 9 : 0, O = p.O; return [u, w, -k * x + 2 * O * w + O * O * x, -k * z - 2 * O * u + O * O * z]; },
    init(p) { const a = p.a * DEG, y = p.k === 'b' ? [-1.6, 0, p.v * cos(a), p.v * sin(a)] : [1.7, 0, 0, 0]; return { y, A: [], B: [] }; },
    step(s, p, dt, api) { const f = this.acc(p); for (let i = 0; i < 4; i++) s.y = rk4(s.y, (q) => f(q), dt / 4); const [x, z] = s.y, t = s.t + dt, c = cos(p.O * t), n = sin(p.O * t); s.B.push([x, z]); s.A.push([x * c - z * n, x * n + z * c]); const m = p.k === 'f' ? 2400 : 900; if (s.B.length > m) { s.B.shift(); s.A.shift(); } if (p.k === 'b' && hypot(x, z) > 2.7) api.stop(); },
    draw(g, s, p) {
      const F = g.cols(g.R, [1, 1], g.nar ? 8 : 30), t = s.t, [x, z, u, w] = s.y, Q = (r, rot, tr, tt, col) => { const q = { x: r.x, y: r.y + 24, w: r.w, h: r.h - 24 }, V = g.view(q, [-2.3, 2.3], [-2.3, 2.3]), P = (a, b) => { const c = cos(rot), n = sin(rot); return [V.X(a * c - b * n), V.Y(a * n + b * c)]; }; g.tx(tt, r.x + r.w / 2, r.y + 10, 'ink', 12.5, 'center', 'middle', 600); g.ci(V.X(0), V.Y(0), 2.2 * V.sx, 'grid', 'line', 1.5); for (let i = 0; i < 8; i++) { g.ln(V.X(0), V.Y(0), ...P(2.2 * cos((i * PI) / 4), 2.2 * sin((i * PI) / 4)), i === 0 ? 'sub' : 'line', i === 0 ? 2.4 : 1); } g.clip(q, () => g.pl(tr.map((a) => [V.X(a[0]), V.Y(a[1])]), col, 2.2)); return [V, P]; };
      const [V1, P1] = Q(F[0], p.O * t, s.A, g.nar ? '밖에서 본 모습' : '밖에서 본 모습(관성계)', 's1'), b1 = P1(x, z); g.ci(...b1, 7, 's1', 'stage', 2); const [V2, P2] = Q(F[1], 0, s.B, g.nar ? '원판 위에서 본 모습' : '원판 위에서 본 모습(회전계)', 's2'), b = P2(x, z), k = 0.3 * V2.sx, O = p.O; g.ar(...b, b[0] + u * k, b[1] - w * k, 's1', 2.6); g.ar(...b, b[0] + 2 * O * w * k * 0.7, b[1] + 2 * O * u * k * 0.7, 's7', 3.2); g.ar(...b, b[0] + O * O * x * k * 0.7, b[1] - O * O * z * k * 0.7, 's3', 3.2); g.ci(...b, 7, 's2', 'stage', 2);
      g.leg([['속도', 's1'], ['코리올리 힘', 's7'], ['원심력', 's3']], F[1].x + F[1].w, F[1].y + F[1].h - 4, 'right');
    },
    read(s, p) { const [x, z, u, w] = s.y; return p.k === 'b' ? [['코리올리 가속도 2Ωv', fx(2 * abs(p.O) * hypot(u, w), 2) + ' m/s²'], ['원심 가속도 Ω²r', fx(p.O ** 2 * hypot(x, z), 2) + ' m/s²'], ['원판 기준 속력', fx(hypot(u, w), 2) + ' m/s']] : [['진동면의 회전 주기', p.O ? fx(TAU / abs(p.O), 1) + ' s' : '회전하지 않음'], ['진동면이 회전한 각도', fx(-(p.O * s.t) / DEG, 0) + '°'], ['진자의 주기', fx(TAU / 3, 2) + ' s']]; } },
  q: [['밖에서 볼 때 던진 공이 직선으로 움직인다면, 원판 위에서는 어느 쪽으로 휘어 보이는가? (Ω > 0, 반시계 방향)', '진행 방향의 오른쪽으로 휜다. 공이 나아가는 동안 원판이 왼쪽으로 회전하기 때문이다. Ω의 부호를 바꾸면 왼쪽으로 휜다.'], ['푸코 진자의 진동면이 회전하는 것은 진자가 실제로 힘을 받아 비틀리기 때문인가?', '관성계에서는 진동면을 돌리는 힘이 없다. 진동면은 그대로이고 그 아래의 바닥이 회전한다.']],
  x: R`## 직관
회전하는 원판 위에서 공을 주고받으면 공이 저절로 휘는 것처럼 보인다. 공에 힘이 작용해서가 아니라 관찰자가 회전하고 있기 때문이다.
## 유도
회전 좌표계(각속도 $\boldsymbol\Omega$)에서 본 변화율과 관성계에서 본 변화율은 다음과 같이 연결된다.
$$\left(\frac{d\mathbf A}{dt}\right)_{\text{관성}}=\left(\frac{d\mathbf A}{dt}\right)_{\text{회전}}+\boldsymbol\Omega\times\mathbf A$$
위치에 두 번 적용하고 $\boldsymbol\Omega$가 일정하다고 두면
$$\mathbf a_{\text{관성}}=\mathbf a'+2\boldsymbol\Omega\times\mathbf v'+\boldsymbol\Omega\times(\boldsymbol\Omega\times\mathbf r)$$
이다. 회전계에서 뉴턴의 제2법칙을 그대로 쓰려면 두 항을 오른쪽으로 옮겨 힘처럼 다루어야 한다.
$$m\mathbf a'=\mathbf F¦\;\underbrace{-\,2m\boldsymbol\Omega\times\mathbf v'}_{\text{코리올리 힘}}¦\;\underbrace{-\,m\boldsymbol\Omega\times(\boldsymbol\Omega\times\mathbf r)}_{\text{원심력}}$$
코리올리 힘은 항상 속도에 수직이라 일을 하지 않는다.
## 지구에서
위도 $\lambda$에서 수평 운동에 영향을 주는 성분은 $\Omega\sin\lambda$이다. 푸코 진자의 진동면은 하루에 $360^\circ\sin\lambda$만큼 회전한다. 북위 36도에서는 약 $212^\circ$다.
대기의 큰 흐름은 기압 차에 의한 힘과 코리올리 힘이 거의 맞서면서 등압선을 따라 분다(지균풍). 그래서 북반구의 저기압 주위에서는 바람이 반시계 방향으로 분다.
## 규모의 비교
코리올리 힘의 중요성은 로스비 수 $Ro=\dfrac{v}{fL}$($f=2\Omega\sin\lambda$)로 판단한다. $Ro\ll1$인 대규모 대기 흐름에서는 결정적이고, $Ro$가 수천에 이르는 세면대의 소용돌이에서는 무시된다.`,
  lim: '일정한 각속도로 회전하는 평면만 다루었다. 회전이 빨라지거나 느려지면 오일러 힘 $-m\\dot{\\boldsymbol\\Omega}\\times\\mathbf r$이 추가된다. 진자는 진폭이 작은 단진동으로 근사했다.', next: ['geometric-phase', 'three-body'],
  terms: [['관성력', 'inertial (fictitious) force', '가속하는 좌표계에서 뉴턴 법칙을 쓰기 위해 도입하는 힘. 작용하는 상대 물체가 없다.'], ['코리올리 힘', 'Coriolis force', '회전계에서 움직이는 물체에 나타나는, 속도에 수직인 관성력.'], ['원심력', 'centrifugal force', '회전계에서 회전축의 바깥쪽으로 나타나는 관성력.'], ['로스비 수', 'Rossby number', '관성 효과와 코리올리 효과의 비.']],
  how: '회전계에서 관성력을 넣은 운동 방정식을 4차 룽게–쿠타법으로 적분하고, 그 결과를 좌표 변환해 왼쪽 그림을 그린다. 공의 경우 왼쪽 궤적이 직선이 되는 것이 계산의 확인이다.' },

{ id: 'phase-space', t: '위상공간과 리우빌 정리', en: 'phase space and Liouville theorem', lv: 3, ib: [],
  s: '처음 조건이 조금씩 다른 진자 무리를 위상공간의 한 덩어리로 놓고, 모양은 심하게 일그러져도 넓이가 보존되는지 측정한다.',
  sim: { ar: [0.92, 0.52], re: ['z'], p: { g: ['감쇠 γ', '/s', 0, 0.5, 0.02, 0], z: ['처음 덩어리의 크기', '', 0.1, 0.9, 0.05, 0.45] }, hint: '덩어리를 끌어 다른 처음 조건에서 시작한다.', pre: [['작은 덩어리', { g: 0, z: 0.3 }], ['큰 덩어리', { g: 0, z: 0.8 }], ['감쇠가 있을 때', { g: 0.2, z: 0.6 }]],
    ini(c, z) { const r = new RNG(5), P = []; while (P.length < 260) { const a = 2 * r.u() - 1, b = 2 * r.u() - 1; if (a * a + b * b < 1) P.push([c[0] + a * z, c[1] + b * z]); } const E = range(160, (i) => [c[0] + z * cos((TAU * i) / 160), c[1] + z * sin((TAU * i) / 160)]); return { c, P, E, A0: PI * z * z, u: 0 }; }, init(p) { return this.ini(this.c0 || [1.3, 0], p.z); }, end() { this.c0 = null; },
    area: (E) => { let a = 0; for (let i = 0; i < E.length; i++) { const p = E[i], q = E[(i + 1) % E.length]; a += p[0] * q[1] - q[0] * p[1]; } return abs(a) / 2; },
    step(s, p, dt, api) { const h = dt * 1.6, n = 2, k = h / n, F = (a, b) => -sin(a) - p.g * b, M = (q) => { let [x, v] = q; const a1 = F(x, v), v2 = v + (k / 2) * a1, a2 = F(x + (k / 2) * v, v2), v3 = v + (k / 2) * a2, a3 = F(x + (k / 2) * v2, v3), v4 = v + k * a3, a4 = F(x + k * v3, v4); q[0] = x + (k / 6) * (v + 2 * v2 + 2 * v3 + v4); q[1] = v + (k / 6) * (a1 + 2 * a2 + 2 * a3 + a4); }; for (let i = 0; i < n; i++) { s.P.forEach(M); s.E.forEach(M); } s.u += h; if (s.E.length < 6000) { const E = [], L = s.E.length; for (let i = 0; i < L; i++) { const a = s.E[i], b = s.E[(i + 1) % L]; E.push(a); if (hypot(a[0] - b[0], a[1] - b[1]) > 0.05) { const z = s.E[(i - 1 + L) % L], c = s.E[(i + 2) % L]; E.push([(9 * (a[0] + b[0]) - z[0] - c[0]) / 16, (9 * (a[1] + b[1]) - z[1] - c[1]) / 16]); } } s.E = E; } else api.stop(); },
    draw(g, s, p) {
      const V = g.plot(g.R, { x: [-PI, PI], y: [-2.6, 2.6], xl: '각도 θ (rad)', yl: '각속도 ω (√(g/L) 단위)', xt: [[-PI, '−π'], [-PI / 2, '−π/2'], [0, '0'], [PI / 2, 'π/2'], [PI, 'π']] }); for (const E of [-0.6, 0, 0.55]) { const k = sqrt((1 + E) / 2); V.cv(range(97, (i) => { const u = (i * TAU) / 96; return [2 * asin(k * sin(u)), 2 * k * cos(u)]; }), 'sub/45', 1); } for (const E of [1.6, 2.5]) for (const q of [1, -1]) V.fn((x) => q * sqrt(2 * (E + cos(x))), 'sub/45', 1); for (const q of [1, -1]) V.fn((x) => 2 * q * cos(x / 2), 's3', 1.8, [6, 4]);
      const lo = min(...s.E.map((q) => q[0])), hi = max(...s.E.map((q) => q[0])), a = Math.ceil((lo - PI) / TAU), b = floor((hi + PI) / TAU); V.cl(() => { for (let k = a; k <= b && k < a + 9; k++) { g.pl(s.E.map((q) => [V.X(q[0] - TAU * k), V.Y(q[1])]), 's1', 1.6, { fill: 's1/30', close: true }); for (const q of s.P) { const X = V.X(q[0] - TAU * k); if (X > V.b.x && X < V.b.x + V.b.w) g.ci(X, V.Y(q[1]), 1.7, 's2'); } } }); g.leg([['초기 조건의 덩어리', 's1'], ['진자 하나하나', 's2'], ['분리선', 's3', true]], V.b.x + V.b.w, V.b.y - 11, 'right'); s.V = V;
    },
    drag(s, p, x, y, ph, g, api) { const V = s.V; if (!V || (ph === 0 && !V.in(x, y))) return false; if (ph === 0) { const c = s.P.reduce((a, q) => [a[0] + q[0] / s.P.length, a[1] + q[1] / s.P.length], [0, 0]); if (!s.P.some((q) => hypot(V.X(mod(q[0] + PI, TAU) - PI) - x, V.Y(q[1]) - y) < 26)) return false; } const c = [clamp(V.ix(x), -3, 3), clamp(V.iy(y), -2.2, 2.2)]; this.c0 = c; Object.assign(s, this.ini(c, p.z), { t: 0, V }); },
    read(s, p) { const A = this.area(s.E); return [['지금 넓이', fx(A, 4)], ['처음 넓이', fx(s.A0, 4)], ['비율', fx((A / s.A0) * 100, 2) + '%'], ['이론값 e^{−γt}', fx(exp(-p.g * s.u) * 100, 2) + '%']]; } },
  q: [['감쇠가 없을 때 덩어리는 가늘고 길게 늘어난다. 넓이는 늘어나는가, 줄어드는가?', '변하지 않는다. 한 방향으로 늘어난 만큼 다른 방향으로 정확히 얇아진다. 이것이 리우빌 정리다.'], ['감쇠를 켜면 넓이가 줄어드는데, 이는 어떤 의미인가?', '서로 다른 처음 조건이 같은 최종 상태(정지)로 모여든다는 뜻이다. 처음 상태에 대한 정보가 진자의 좌표에서 사라져 주변의 열운동으로 옮겨 간다.']],
  x: R`## 직관
물체의 미래를 정하려면 위치와 운동량을 함께 알아야 한다. 이 둘을 축으로 하는 공간의 한 점이 하나의 상태이고, 시간이 흐르면 점이 정해진 길을 따라 흐른다.
## 해밀턴 방정식
$$\dot q=\frac{\partial H}{\partial p},\qquad\dot p=-\frac{\partial H}{\partial q}$$
진자에서는 $H=\tfrac12\omega^2-\cos\theta$(길이와 중력으로 무차원화)이다. 경로는 서로 만나지 않는다. 한 점에서 미래가 하나로 정해지기 때문이다.
## 리우빌 정리의 증명
위상공간의 흐름을 속도장 $\mathbf u=(\dot q,\dot p)$인 유체로 보자. 넓이의 변화율은 발산으로 정해진다.
$$\nabla\cdot\mathbf u=\frac{\partial\dot q}{\partial q}+\frac{\partial\dot p}{\partial p}¦=\frac{\partial^2H}{\partial q\,\partial p}-\frac{\partial^2H}{\partial p\,\partial q}=0$$
따라서 위상공간의 흐름은 압축되지 않으며, 어떤 영역의 부피도 보존된다.
## 감쇠가 있으면
$\dot\omega=-\sin\theta-\gamma\omega$이면 $\nabla\cdot\mathbf u=-\gamma$이므로 넓이가 $e^{-\gamma t}$로 줄어든다.
## 분리선
점선은 $E=1$인 경로로, 왔다 갔다 하는 진동과 한 방향으로 도는 회전을 나눈다. 분리선에 가까울수록 주기가 길어 이웃한 상태가 빠르게 벌어진다.
## 통계역학과의 연결
넓이가 보존되므로 위상공간의 부피를 상태의 수로 삼을 수 있다. 양자역학에서는 자유도마다 $h$의 부피가 상태 하나에 대응한다. 넓이는 보존되지만 덩어리가 실처럼 가늘어져 결국 뭉개 보면 퍼진 것처럼 보이는데, 이것이 가역적인 역학에서 비가역성이 나타나는 한 가지 방식이다.`,
  lim: '넓이의 보존은 자유도 하나인 경우다. 자유도가 여러 개이면 전체 부피뿐 아니라 각 $(q_i,p_i)$ 평면에 투영한 넓이의 합도 보존된다. 화면에서는 경계의 길이가 계속 늘어나므로 점의 수가 한계에 이르면 멈춘다.', next: ['standard-map', 'adiabatic-invariant', 'boltzmann'],
  terms: [['위상공간', 'phase space', '모든 위치와 운동량을 좌표로 하는 공간. 한 점이 계의 상태 하나를 나타낸다.'], ['리우빌 정리', 'Liouville theorem', '해밀턴 계의 흐름은 위상공간의 부피를 보존한다는 정리.'], ['해밀토니안', 'Hamiltonian', '위치와 운동량으로 나타낸 에너지. 시간 변화를 결정한다.'], ['분리선', 'separatrix', '서로 다른 종류의 운동을 나누는 위상공간의 경로.']],
  how: '덩어리의 경계를 이루는 점들을 4차 룽게–쿠타법으로 옮기고, 간격이 벌어지면 사이에 점을 보간해 넣어 다각형의 넓이를 계산한다. 각도는 한 바퀴를 하나의 구간으로 접어 그린다.' },

{ id: 'adiabatic-invariant', t: '단열 불변량', en: 'adiabatic invariants', lv: 4, ib: [],
  s: '진동자의 진동수를 천천히 또는 급하게 바꾸며 에너지는 변해도 E/ω는 거의 변하지 않음을 확인하고, 그 오차가 지수적으로 작아지는지 측정한다.',
  sim: { ar: [1.12, 0.54], re: true, p: { w: ['최종 진동수 ÷ 처음 진동수', '', 0.3, 3, 0.05, 2], l: ['변화에 걸리는 시간 τ', '', -1.3, 1, 0.05, 0.3, { fmt: (v) => fx(10 ** v, 2) }], f: ['처음 위상', '°', 0, 345, 15, 0] }, pre: [['천천히', { w: 2, l: 0.6, f: 0 }], ['갑자기', { w: 2, l: -1.3, f: 0 }], ['느슨해질 때', { w: 0.4, l: 0.5, f: 0 }]],
    W: (p, t) => { const T = 10 ** p.l; return sqrt(1 + ((p.w * p.w - 1) * (1 + tanh(t / T))) / 2); },
    init(p) { const T = 10 ** p.l, t0 = -max(9, 6 * T), a = p.f * DEG; return { t0, u: t0, y: [cos(a), -sin(a)], H: [], J0: 0.5, tr: [], b: beta2(1, p.w, T) }; },
    step(s, p, dt, api) { const D = min(dt * ((-2 * s.t0) / 11), -s.t0 - s.u), n = max(4, ceil(D / 0.02)), h = D / n; for (let i = 0; i < n; i++) { s.y = rk4(s.y, (q, t) => [q[1], -(this.W(p, t) ** 2) * q[0]], h, s.u); s.u += h; } const w = this.W(p, s.u), E = (s.y[1] ** 2 + (w * s.y[0]) ** 2) / 2; s.H.push([s.u, E / 0.5, w, E / w / 0.5]); s.tr.push([...s.y]); if (s.tr.length > 46) s.tr.shift(); if (s.u >= -s.t0 - 1e-9) api.stop(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.46, 0.54], 16) : g.cols(g.R, [0.42, 0.58], 28), w = this.W(p, s.u), J = (s.y[1] ** 2 + (w * s.y[0]) ** 2) / (2 * w), m = max(1.1, 1.1 * sqrt(p.w), 1.1 / sqrt(p.w)) * 1.12, V = g.plot(A, { x: [-m, m], y: [-m, m], eq: true, xl: '위치 x', yl: '운동량 p' }), E = (j, o) => range(91, (i) => [sqrt((2 * j) / o) * cos((i * TAU) / 90), sqrt(2 * j * o) * sin((i * TAU) / 90)]); V.cv(E(0.5, 1), 'sub', 1.4, [5, 4]); V.cl(() => g.pl(E(J, w).map((q) => [V.X(q[0]), V.Y(q[1])]), 's1', 2, { fill: 's1/20', close: true })); V.cv(s.tr, 's2', 2); V.dot(s.y[0], s.y[1], 's2', 5.5); g.leg([['처음 타원', 'sub', true], ['현재 타원', 's1']], V.b.x + V.b.w, V.b.y - 11, 'right');
      const ym = max(2, p.w * 1.15, ...s.H.map((q) => q[1] * 1.05)), U = g.plot(B, { x: [s.t0, -s.t0], y: [0, min(ym, 9.5)], xl: '시간 (1/ω_0 단위)', yl: '처음 값에 대한 비' }), T = 10 ** p.l; g.clip({ x: U.b.x, y: U.b.y, w: U.b.w, h: U.b.h }, () => g.re(U.X(-2 * T), U.b.y, U.X(2 * T) - U.X(-2 * T), U.b.h, 'grid')); U.cv(s.H.map((q) => [q[0], q[2]]), 's3', 1.8, [5, 4]); U.cv(s.H.map((q) => [q[0], q[1]]), 's2', 2.2); U.cv(s.H.map((q) => [q[0], q[3]]), 's1', 3); g.leg([['에너지 E', 's2'], ['진동수 ω', 's3', true], ['E/ω', 's1']], U.b.x + U.b.w, U.b.y - 11, 'right');
    },
    read(s, p) { const q = s.H[s.H.length - 1] || [0, 1, 1, 1]; return [['에너지의 비', fx(q[1], 3)], ['E/ω의 비', fx(q[3], 4)], ['위상을 평균한 이론값', fx(1 + 2 * s.b, 4)], ['섞임의 크기 |β|²', sig(s.b, 2)]]; } },
  q: [['진동수를 천천히 2배로 올리면 에너지는 어떻게 되는가?', '2배가 된다. E/ω가 보존되므로 에너지는 진동수에 비례한다. 양자역학에서 $E=\\hbar\\omega(n+\\tfrac12)$의 양자수 $n$이 유지되는 것과 같다.'], ['τ를 2배로 늘리면 E/ω의 오차도 절반으로 줄어드는가?', '훨씬 더 빠르게 줄어든다. 매끄러운 변화에서는 한 번의 실행에서 나타나는 오차가 $e^{-\\pi\\omega\\tau}$ 꼴로 지수적으로 작아진다. 그래서 단열 불변량은 근사이면서도 매우 정확하다.']],
  x: R`## 직관
진자의 줄을 천천히 당겨 짧게 하면 흔들림이 빨라지고 에너지도 커진다. 그러나 에너지와 진동수의 비는 변하지 않는다. 한 번 흔들리는 동안 줄의 길이가 거의 변하지 않는다는 것이 조건이다.
## 작용 변수
한 주기 동안의 경로가 위상공간에서 둘러싸는 넓이를 $2\pi$로 나눈 값을 작용 변수라 한다.
$$J=\frac1{2\pi}\oint p\,dq$$
조화 진동자의 경로는 반축이 $\sqrt{2E}/\omega$와 $\sqrt{2E}$인 타원이므로 $J=E/\omega$이다. 왼쪽 그림의 타원은 모양이 바뀌지만 넓이가 같다.
## 왜 보존되는가
$H(q,p;\lambda(t))$에서 작용–각 변수 $(J,\theta)$로 바꾸면
$$\dot J=-\dot\lambda\,\frac{\partial R(\theta,J)}{\partial\theta}$$
꼴이 된다. 오른쪽은 각 $\theta$에 대한 주기 함수의 미분이므로 한 주기 평균이 0이다. $\dot\lambda$가 거의 일정한 동안에는 변화가 쌓이지 않는다.
## 정확한 결과
$\omega^2(t)$가 $\tanh(t/\tau)$를 따라 변할 때는 정확히 풀린다. 나중의 진동은 진행하는 성분과 되돌아가는 성분의 합이며, 위상을 평균하면
$$\frac{\langle J_f\rangle}{J_i}=1+2|\beta|^2$$
$$|\beta|^2=\frac{\sinh^2\!\left[\frac{\pi\tau}2(\omega_2-\omega_1)\right]}{\sinh(\pi\tau\omega_1)\sinh(\pi\tau\omega_2)}$$
이다. $\tau\gg1/\omega$이면 $|\beta|^2\sim e^{-2\pi\tau\min(\omega_1,\omega_2)}$이고, 멱급수로는 보이지 않는 비섭동적 효과다.
## 같은 구조가 나타나는 곳
- 자기장 속 입자의 자기 모멘트 $\mu=mv_\perp^2/2B$: 자기 거울과 밴앨런대
- 양자 단열 정리와 [[landau-zener|란다우–제너 전이]]
- 팽창하는 우주의 입자 생성: 위 식의 $|\beta|^2$이 생성된 입자의 수가 된다.
- 플랑크 이전의 빈 변위 법칙: 공동을 천천히 팽창시키면 $E/\omega$가 보존된다.`,
  lim: '자유도가 하나이고 분리선을 지나지 않는 경우다. 진자가 진동에서 회전으로 넘어갈 때처럼 주기가 무한대가 되는 곳에서는 단열 조건이 깨지고 작용 변수가 불연속적으로 변한다. 여러 자유도의 진동수가 정수비에 가까우면 공명으로 불변성이 무너질 수 있다.', next: ['landau-zener', 'magnetic-mirror'],
  terms: [['단열 불변량', 'adiabatic invariant', '매개변수가 천천히 변할 때 거의 변하지 않는 양.'], ['작용 변수', 'action variable', '위상공간에서 주기 궤도가 둘러싸는 넓이를 2π로 나눈 값.'], ['보골류보프 계수', 'Bogoliubov coefficient', '시간에 따라 변하는 진동자의 처음 모드와 나중 모드를 잇는 계수 α, β.'], ['비섭동적', 'nonperturbative', '작은 매개변수의 거듭제곱 전개로는 나타나지 않는.']],
  how: '운동 방정식을 4차 룽게–쿠타법으로 적분한다. 처음 진동수를 1로, 처음 에너지를 1/2로 둔다. 회색 띠는 진동수가 주로 변하는 구간(±2τ)이다. 한 번의 실행 결과는 처음 위상에 따라 이론 평균의 위아래로 달라진다.' },
];

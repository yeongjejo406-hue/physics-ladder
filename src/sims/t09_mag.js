import { PI, TAU, DEG, sin, cos, sqrt, abs, hypot, min, max, clamp, range, lin, fx, sig, mod, exp, floor, round, RNG, atan2, rk4 } from '../core/util.js';
const R = String.raw, U0 = 4e-7 * PI;
const loopB = (x0, a, x, y) => { let bx = 0, by = 0; const n = 36; for (let i = 0; i < n; i++) { const f = (TAU * (i + 0.5)) / n, c = cos(f), r = hypot(x - x0, y - a * c, a * sin(f)); const q = 1 / max(r, 0.004) ** 3; bx += (a - y * c) * q; by += c * (x - x0) * q; } const k = ((U0 * a) / (4 * PI)) * (TAU / n); return [bx * k, by * k]; };
export const Bfield = (k, n, x, y) => { if (k === 'w') { const r2 = max(1e-5, x * x + y * y), q = U0 / TAU / r2; return [-y * q, x * q]; } if (k === 'l') return loopB(0, 0.05, x, y); let a = 0, b = 0; for (let i = 0; i < n; i++) { const q = loopB(-0.08 + (0.16 * i) / (n - 1), 0.04, x, y); a += q[0]; b += q[1]; } return [a, b]; };
const Mp = 1.67262e-27, Qe = 1.602177e-19;
export const PT = { p: ['양성자', Mp, Qe], a: ['알파 입자', 6.64466e-27, 2 * Qe], h: ['수소 음이온 H⁻', 1.6745e-27, -Qe] };
export const fluxM = (x, a = 0.03, m = 1) => (U0 * m * a * a) / (2 * (a * a + x * x) ** 1.5);
export class FDTD {
  constructor(nx, ny, sc) { const n = nx * ny; Object.assign(this, { nx, ny, n, S: 0.65, t: 0 }); this.E = new Float32Array(n); this.X = new Float32Array(n); this.Y = new Float32Array(n); this.a = new Float32Array(n); this.b = new Float32Array(n); this.d = new Float32Array(n); this.pec = new Uint8Array(n); this.eps = new Float32Array(n).fill(1); this.I = new Float32Array(n); const cx = nx / 2, cy = (ny - 1) / 2; for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const k = j * nx + i, y = j - cy; if (sc === 'd' && abs(i - 62) < 1.5 && !(abs(abs(y) - 13) < 3.5)) this.pec[k] = 1; if (sc === 'l') { const x = i - 74, R0 = 62, hh = 40; if (abs(y) < hh && abs(x) < sqrt(R0 * R0 - y * y) - sqrt(R0 * R0 - hh * hh)) this.eps[k] = 2.25; } if (sc === 'p') { const x = 24 + (y * y) / (4 * 28); if (i >= x - 1.8 && i <= x + 0.8 && abs(y) < 50) this.pec[k] = 1; } const e = min(i, j, nx - 1 - i, ny - 1 - j), s = e < 14 ? 0.32 * ((14 - e) / 14) ** 3 : 0; this.a[k] = (1 - s) / (1 + s); this.b[k] = this.S / (1 + s); this.d[k] = this.S / this.eps[k] / (1 + s); } this.sc = sc; }
  step(lam) { const { nx, ny, E, X, Y, a, b, d, pec, S, sc, I } = this; for (let j = 0; j < ny - 1; j++) for (let i = 0, k = j * nx; i < nx - 1; i++, k++) { X[k] = a[k] * X[k] - b[k] * (E[k + nx] - E[k]); Y[k] = a[k] * Y[k] + b[k] * (E[k + 1] - E[k]); } for (let j = 1; j < ny - 1; j++) for (let i = 1, k = j * nx + 1; i < nx - 1; i++, k++) { E[k] = pec[k] ? 0 : a[k] * E[k] + d[k] * (Y[k] - Y[k - 1] - X[k] + X[k - nx]); I[k] += 0.004 * (E[k] * E[k] - I[k]); } this.t++; const r = 1 - exp(-this.t * 0.02), w = r * sin((TAU * S * this.t) / lam); if (sc === 'v') E[(ny >> 1) * nx + (nx >> 1)] += 1.1 * w; else if (sc === 'p') E[(ny >> 1) * nx + 52] += 1.1 * w; else for (let j = 12; j < ny - 12; j++) E[j * nx + 18] += 0.62 * w * sin((PI * (j - 12)) / (ny - 24)) ** 0.5; }
  pulse(x, y) { for (let j = 0; j < this.ny; j++) for (let i = 0; i < this.nx; i++) if (!this.pec[j * this.nx + i]) this.E[j * this.nx + i] += 2.4 * exp(-((i - x) ** 2 + (j - y) ** 2) / 14); }
}
export default [
{ id: 'electromagnet', t: '전류가 만드는 자기장', en: 'magnetic field of a current', lv: 1, ib: ['D.2'],
  s: '직선 도선, 원형 고리, 솔레노이드 주위에 나침반을 늘어놓고, 전류의 방향과 세기를 바꾸면 자기장이 어떻게 달라지는지 본다.',
  sim: { still: true, ar: [0.86, 0.58], hint: '큰 나침반을 끌거나 원하는 곳을 눌러 자기장을 잰다.', p: { k: ['도선의 모양', { w: '직선 도선', l: '원형 고리', s: '솔레노이드' }, 's'], I: ['전류', 'A', -5, 5, 0.5, 3], n: ['감은 수', '', 4, 14, 1, 9, { if: (p) => p.k === 's' }] },
    init: () => ({ m: [0.09, 0.055] }), drag(s, p, x, y, ph) { if (!s.V || (ph === 0 && hypot(s.V.X(s.m[0]) - x, s.V.Y(s.m[1]) - y) > 42)) return false; s.m = [clamp(s.V.ix(x), s.V.x0, s.V.x1), clamp(s.V.iy(y), s.V.y0, s.V.y1)]; }, click(s, p, x, y) { if (s.V) s.m = [clamp(s.V.ix(x), s.V.x0, s.V.x1), clamp(s.V.iy(y), s.V.y0, s.V.y1)]; },
    draw(g, s, p) { const V = (s.V = g.view(g.R, [-0.15, 0.15], [-0.11, 0.11])), key = p.k + p.n + g.W + 'x' + g.H; if (s.key !== key) { s.key = key; const st = g.nar ? 36 : 44; s.gr = []; for (let y = V.b.y + st / 2; y < V.b.y + V.b.h; y += st) for (let x = V.b.x + st / 2; x < V.b.x + V.b.w; x += st) { const q = [V.ix(x), V.iy(y)]; s.gr.push([x, y, ...Bfield(p.k, p.n, ...q)]); } } const nd = (X, Y, bx, by, L, al) => { const m = hypot(bx, by) || 1, ux = bx / m, uy = -by / m, w = L * 0.2; g.al(al, () => { g.pl([[X + ux * L, Y + uy * L], [X - uy * w, Y + ux * w], [X + uy * w, Y - ux * w]], null, 0, { fill: 's8', close: true }); g.pl([[X - ux * L, Y - uy * L], [X - uy * w, Y + ux * w], [X + uy * w, Y - ux * w]], null, 0, { fill: 'sub', close: true }); }); }; const sg = p.I < 0 ? -1 : 1; for (const [X, Y, bx, by] of s.gr) nd(X, Y, bx * sg, by * sg, g.nar ? 13 : 16, p.I === 0 ? 0.12 : clamp(0.16 + (hypot(bx, by) * abs(p.I) * 1e6) / 45, 0.16, 1)); const W = (x, y, out) => { const X = V.X(x), Y = V.Y(y); g.ci(X, Y, 9, 'stage', 's4', 2.5); if (p.I === 0) return; if (out) g.ci(X, Y, 3, 's4'); else { g.ln(X - 5, Y - 5, X + 5, Y + 5, 's4', 2.4); g.ln(X - 5, Y + 5, X + 5, Y - 5, 's4', 2.4); } }; const o = p.I > 0; if (p.k === 'w') W(0, 0, o); else { const xs = p.k === 'l' ? [0] : range(p.n, (i) => -0.08 + (0.16 * i) / (p.n - 1)), a = p.k === 'l' ? 0.05 : 0.04; for (const x of xs) { g.ln(V.X(x), V.Y(a) + 9, V.X(x), V.Y(-a) - 9, 's4/28', 3); W(x, a, o); W(x, -a, !o); } } const b = Bfield(p.k, p.n, ...s.m), X = V.X(s.m[0]), Y = V.Y(s.m[1]); g.ci(X, Y, 25, 'stage', 'ink', 2.4); nd(X, Y, p.I ? b[0] * sg : 0, p.I ? b[1] * sg : 1, 20, 1); },
    read(s, p) { const b = Bfield(p.k, p.n, ...s.m); return [['나침반 위치의 자기장', sig(hypot(...b) * abs(p.I) * 1e6, 3) + ' μT'], ['지구 자기장(비교)', '약 50 μT'], ['점·가위표', '나오는·들어가는 전류']]; } },
  q: [['전류의 방향을 반대로 하면 나침반은 어떻게 되는가?', '모두 정확히 반대쪽을 가리킨다. 세기는 그대로다.'], ['솔레노이드의 감은 수를 늘리면 안쪽과 바깥쪽 중 어디가 더 뚜렷하게 세지는가?', '안쪽이다. 각 고리가 만드는 자기장이 안에서는 같은 방향으로 더해지고 밖에서는 서로 약해진다.']],
  x: R`## 직관
도선에 전류가 흐르면 옆에 놓인 나침반이 돌아간다. 전류가 주위에 자기장을 만들기 때문이다. 전기와 자기가 따로 있는 현상이 아니라는 첫 증거다.
## 방향
오른손 엄지를 전류 방향으로 두면 나머지 손가락이 감기는 방향이 자기장이다. 도선을 둥글게 감으면 손가락이 감기는 방향이 전류, 엄지가 고리 안의 자기장이다.
## 세기
- 전류가 셀수록 세다.
- 직선 도선에서는 멀어질수록 약하다. 거리가 2배면 절반이다.
- 솔레노이드 안에서는 거의 균일하고, 촘촘히 감을수록 세다.
## 전자석
솔레노이드 안에 철심을 넣으면 철이 자석이 되어 훨씬 세진다. 전류를 끊으면 자성이 거의 사라져 초인종, 릴레이, 전동기에 쓰인다.`,
  lim: '지구 자기장과 도선의 굵기를 무시했다. 자기장이 전류에서 나온다는 사실만 다루었으며, 자기장이 움직이는 전하에 어떤 힘을 주는지, 변하는 자기장이 무엇을 만드는지는 다음 단계에서 다룬다.', next: ['lorentz-force', 'induction'],
  terms: [['자기장', 'magnetic field', '자석이나 전류가 다른 자석과 움직이는 전하에 힘을 미치는 공간. 단위는 T이다.'], ['솔레노이드', 'solenoid', '도선을 원통 모양으로 촘촘히 감은 코일.'], ['전자석', 'electromagnet', '전류가 흐를 때만 자석이 되는 장치.']],
  how: '비오–사바르 법칙으로 고리를 36개 조각으로 나누어 더한다. 고리의 반지름은 5 cm, 솔레노이드는 반지름 4 cm·길이 16 cm이고 단면을 옆에서 본 모습이다.' },

{ id: 'lorentz-force', t: '전자기장 속의 대전 입자', en: 'charged particles in fields', lv: 2, ib: ['D.3'],
  s: '균일한 전기장과 자기장에 입자를 쏘아 원운동, 포물선, 직진이 나타나는 조건을 찾는다.',
  sim: { ar: [0.9, 0.56], re: true, p: { t: ['입자', { p: '양성자', a: '알파 입자', h: '수소 음이온' }, 'p'], v: ['처음 속력', '×10^5 m/s', 0.5, 5, 0.1, 2], B: ['자기장(화면 밖이 +)', 'T', -0.3, 0.3, 0.01, 0.1], E: ['전기장(위쪽이 +)', 'kV/m', -60, 60, 1, 0] }, pre: [['원운동', { B: 0.1, E: 0 }], ['포물선', { B: 0, E: 30 }], ['속도 선택기', { v: 2, B: 0.1, E: 20 }], ['표류', { v: 0.5, B: 0.15, E: 30 }]],
    init(p) { const [, m, q] = PT[p.t], v = p.v * 1e5; return { y: [0, 0, v, 0], tr: [[0, 0]], m, q, E: p.E * 1000, n: 0, T: 0 }; }, step(s, p, dt, api) { const h = (dt * 1.6e-7) / 6, k = s.q / s.m, B = p.B, E = s.E; for (let i = 0; i < 6; i++) { s.y = rk4(s.y, ([, , u, w]) => [u, w, k * w * B, k * (E - u * B)], h); } s.T += dt * 1.6e-7; s.tr.push([s.y[0], s.y[1]]); if (s.tr.length > 1500) s.tr.shift(); if (abs(s.y[0] - 0.02) > 0.16 || abs(s.y[1]) > 0.1) { s.n += dt; if (s.n > 1.2) api.reset(); } if (s.t > 14) api.reset(); },
    draw(g, s, p) { const V = g.view(g.R, [-0.035, 0.095], [-0.05, 0.05]), n = 7; if (p.B) for (let i = 0; i < n * 1.5; i++) for (let j = 0; j < n; j++) { const X = V.b.x + ((i + 0.5) * V.b.w) / (n * 1.5), Y = V.b.y + ((j + 0.5) * V.b.h) / n, a = 0.2 + abs(p.B) * 2.2; g.al(a, () => { if (p.B > 0) { g.ci(X, Y, 5, null, 's7', 1.4); g.ci(X, Y, 1.6, 's7'); } else { g.ln(X - 4, Y - 4, X + 4, Y + 4, 's7', 1.6); g.ln(X - 4, Y + 4, X + 4, Y - 4, 's7', 1.6); } }); } if (p.E) for (let i = 0; i < 6; i++) { const X = V.b.x + ((i + 0.5) * V.b.w) / 6, l = (p.E / 60) * V.b.h * 0.34; g.al(0.45, () => g.ar(X, V.b.y + V.b.h / 2 + l / 2 + 40 * Math.sign(p.E) * 0, X, V.b.y + V.b.h / 2 - l / 2, 's4', 3)); } V.cv(s.tr, 's1', 2.6); const [x, y, u, w] = s.y, X = V.X(x), Y = V.Y(y), k = 46 / (p.v * 1e5), Fx = s.q * w * p.B, Fy = s.q * (s.E - u * p.B), f = 46 / (abs(s.q) * max(abs(s.E), p.v * 1e5 * abs(p.B), 1)); g.ar(X, Y, X + u * k, Y - w * k, 's3', 3, 'v'); g.ar(X, Y, X + Fx * f, Y - Fy * f, 's8', 3, 'F'); g.ci(X, Y, 8, s.q > 0 ? 's8' : 's1', 'stage', 2); g.tx(s.q > 0 ? '+' : '−', X, Y, '#fff', 13, 'center', 'middle', 700); g.ln(V.X(0.075), V.b.y + V.b.h - 10, V.X(0.085), V.b.y + V.b.h - 10, 'ink', 3); g.tx('1 cm', V.X(0.08), V.b.y + V.b.h - 21, 'ink', 12, 'center'); },
    read(s, p) { const v = p.v * 1e5, r = p.B ? (s.m * v) / (abs(s.q) * abs(p.B)) : Infinity, u = hypot(s.y[2], s.y[3]); return [['궤도 반지름 mv/qB', p.B ? fx(r * 100, 2) + ' cm' : '–'], ['주기 2πm/qB', p.B ? fx(((TAU * s.m) / abs(s.q * p.B)) * 1e6, 3) + ' μs' : '–'], ['현재 속력', fx(u / 1e5, 2) + '×10^{5} m/s'], ['직진하는 속력 E/B', p.B && p.E ? fx(p.E / p.B / 100, 2) + '×10^{5} m/s' : '–']]; } },
  q: [['자기장만 있을 때 입자의 속력을 2배로 하면 한 바퀴 도는 시간은 어떻게 되는가?', '변하지 않는다. 반지름도 2배가 되어 둘레와 속력의 비가 같다. 사이클로트론이 일정한 진동수로 입자를 가속할 수 있는 이유다.'], ['속도 선택기를 통과하는 조건에 입자의 전하와 질량이 들어가는가?', '들어가지 않는다. $qE=qvB$에서 $q$가 약분되어 $v=E/B$만 남는다. 알파 입자로 바꾸어 확인할 수 있다.']],
  x: R`## 직관
전기장은 정지한 전하도 밀지만, 자기장은 움직이는 전하만 민다. 그 방향은 항상 속도와 수직이므로 빠르게 하지도 느리게 하지도 못하고 방향만 바꾼다.
## 원리
$$\vec F=q\left(\vec E+\vec v\times\vec B\right),\qquad F_\text{자기}=qvB\sin\theta$$
도선 속 전하들이 받는 힘을 모두 더하면 $F=BIL\sin\theta$이고, 평행한 두 도선은 단위 길이당 $\dfrac{F}{L}=\dfrac{\mu_0I_1I_2}{2\pi r}$로 서로 당기거나 민다.
## 자기장만 있을 때
자기력이 구심력이 된다.
$$qvB=\frac{mv^2}{r}\;\Rightarrow\;r=\frac{mv}{qB},\qquad T=\frac{2\pi m}{qB}$$
반지름을 재면 $m/q$를 알 수 있다(질량 분석기).
## 전기장만 있을 때
일정한 힘이므로 지표면의 포물선 운동과 같은 모양이다.
## 둘 다 있을 때
서로 수직이면 $v=E/B$인 입자만 직진한다. 다른 속도에서는 원운동과 일정한 표류 $\vec v_d=\dfrac{\vec E\times\vec B}{B^2}$가 겹친 사이클로이드형 궤도가 된다.`,
  lim: '속력이 광속보다 훨씬 작고, 원운동하는 전하가 내는 전자기파(싱크로트론 복사)를 무시했다. 광속에 가까우면 $r=\\gamma mv/qB$가 되어 주기가 속력에 따라 달라진다.', next: ['fdtd', 'aharonov-bohm'],
  terms: [['로런츠 힘', 'Lorentz force', '전기장과 자기장 속의 전하가 받는 전체 힘.'], ['사이클로트론 진동수', 'cyclotron frequency', '균일한 자기장에서 입자가 도는 진동수 $qB/2\\pi m$.'], ['속도 선택기', 'velocity selector', '수직인 전기장과 자기장으로 특정 속력의 입자만 통과시키는 장치.']],
  how: '운동방정식을 4차 룽게–쿠타법으로 적분한다. 화면의 1초는 실제 0.16 μs이다.' },

{ id: 'induction', t: '전자기 유도', en: 'electromagnetic induction', lv: 2, ib: ['D.4'],
  s: '자석을 코일에 넣고 빼며 자속과 유도 기전력의 그래프를 비교하고, 유도 전류의 방향이 정해지는 규칙을 찾는다.',
  sim: { pan: 'pan-y', ar: [1.06, 0.58], re: ['k'], hint: '‘손으로 움직이기’를 고르면 자석을 좌우로 끌 수 있다.', p: { k: ['방법', { a: '자석 왕복', h: '손으로 움직이기', g: '코일 회전(발전기)' }, 'a'], f: ['진동수', 'Hz', 0.1, 1.5, 0.05, 0.4, { if: (p) => p.k !== 'h' }], N: ['코일의 감은 수', '', 50, 500, 10, 200], m: ['자석의 세기', '', 0.5, 2, 0.1, 1] },
    init: () => ({ ph: 0, x: 0.14, vx: 0, H: [], e: 0, F: 0 }), flux(s, p) { return p.k === 'g' ? 2.09e-5 * p.m * cos(s.ph) : fluxM(s.x, 0.03, p.m); }, step(s, p, dt) { const o = s.x, f0 = this.flux(s, p); if (p.k !== 'h') { s.ph += TAU * p.f * dt; if (p.k === 'a') s.x = 0.14 * cos(s.ph); } else if (s.tx != null) s.x += (s.tx - s.x) * min(1, dt * 22); s.vx = (s.x - o) / dt; const f1 = this.flux(s, p); s.e = s.t > 0 ? (-p.N * (f1 - f0)) / dt : 0; s.F = f1; s.H.push([s.t, f1, s.e]); if (s.H.length > 460) s.H.shift(); },
    drag(s, p, x, y, ph) { if (p.k !== 'h' || !s.V) return false; s.tx = clamp(s.V.ix(x), -0.17, 0.17); },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.44, 0.56]), V = (s.V = g.view(A, [-0.19, 0.19], [-0.07, 0.07])), X = V.X, Y = V.Y, S = V.sx, em = p.N * 2.09e-5 * 2.2, gl = clamp(abs(s.e) / 0.12, 0, 1), cy = Y(0); const lx = X(0.135), ly = A.y + 20; if (p.k !== 'g') { const w = 0.05 * S, h = 0.022 * S, x = X(s.x); const back = () => { for (let i = -3; i <= 3; i++) { const c = X(0) + i * 5; g.c.beginPath(); g.c.ellipse(c, cy, 0.012 * S, 0.034 * S, 0, PI / 2, PI * 1.5); g.c.strokeStyle = 'rgba(200,140,20,.45)'; g.c.lineWidth = 3; g.c.stroke(); } }; back(); g.re(x - w, cy - h / 2, w, h, 's1'); g.re(x, cy - h / 2, w, h, 's8'); g.tx('S', x - w / 2, cy, '#fff', 14, 'center', 'middle', 700); g.tx('N', x + w / 2, cy, '#fff', 14, 'center', 'middle', 700); for (let i = -3; i <= 3; i++) { const c = X(0) + i * 5; g.c.beginPath(); g.c.ellipse(c, cy, 0.012 * S, 0.034 * S, 0, -PI / 2, PI / 2); g.c.strokeStyle = 'rgb(217,150,20)'; g.c.lineWidth = 3; g.c.stroke(); } if (abs(s.vx) > 0.02) g.ar(x, cy - h / 2 - 12, x + clamp(s.vx * 60, -70, 70), cy - h / 2 - 12, 's3', 3, 'v'); if (gl > 0.03) { const d = s.e > 0 ? 1 : -1; g.ar(X(0) + 15 + 0.012 * S, cy + d * 24, X(0) + 15 + 0.012 * S, cy - d * 24, 's2', 4, 'I'); } } else { g.re(A.x, cy - 0.045 * S, 0.07 * S, 0.09 * S, 's8/85', null, 0, 4); g.re(A.x + A.w - 0.07 * S, cy - 0.045 * S, 0.07 * S, 0.09 * S, 's1/85', null, 0, 4); g.tx('N', A.x + 0.035 * S, cy, '#fff', 17, 'center', 'middle', 700); g.tx('S', A.x + A.w - 0.035 * S, cy, '#fff', 17, 'center', 'middle', 700); for (let i = -2; i <= 2; i++) g.ar(X(-0.08), cy + i * 16, X(0.08), cy + i * 16, 'line', 1.4); const a = s.ph + PI / 2, L = 0.036 * S; g.ln(X(0) - L * cos(a), cy + L * sin(a), X(0) + L * cos(a), cy - L * sin(a), 's4', 6); g.ci(X(0), cy, 4, 'ink'); g.ar(X(0), cy, X(0) + 40 * cos(s.ph), cy - 40 * sin(s.ph), 's3', 2.5, 'n'); }
      g.ci(lx, ly, 15, `s4/${round(10 + 90 * gl)}`, 'ink', 1.6); g.tx('전구', lx, ly + 25, 'sub', 11.5, 'center');
      const [P, Q] = g.nar ? g.rows(B, [1, 1], 6) : g.cols(B, [1, 1]), T = max(7, s.t), fm = 2.09e-5 * p.m * 1e6 * 1.15, U = g.plot(P, { x: [T - 7, T], y: [p.k === 'g' ? -fm : 0, fm], xl: '', yl: '한 바퀴를 지나는 자속 Φ (μWb)' }); U.cv(s.H.map((q) => [q[0], q[1] * 1e6]), 's1', 2.5); const pk = max(0.02, ...s.H.map((q) => abs(q[2]))) * 1.15, W = g.plot(Q, { x: [T - 7, T], y: [-pk * 1000, pk * 1000], xl: '시간 (s)', yl: '유도 기전력 ε (mV)' }); W.cv(s.H.slice(1).map((q) => [q[0], q[2] * 1000]), 's2', 2.5);
    },
    read(s, p) { return [['자속 Φ', fx(s.F * 1e6, 1) + ' μWb'], ['유도 기전력', fx(s.e * 1000, 0) + ' mV'], ['자속의 변화', abs(s.e) < 0.002 ? '거의 없음' : s.e < 0 ? '증가 중' : '감소 중']]; } },
  q: [['자석이 코일 한가운데를 지나는 순간 자속은 최대인데 기전력은 왜 0인가?', '기전력은 자속의 크기가 아니라 변화율이기 때문이다. 최댓값에서는 순간적으로 변화가 없다.'], ['자석을 2배 빠르게 움직이면 기전력 그래프의 봉우리 높이와 넓이는 각각 어떻게 되는가?', '높이는 2배가 되고 폭은 절반이 되어 넓이는 같다. 넓이는 자속의 전체 변화량(감은 수를 곱한 값)이다.']],
  x: R`## 직관
코일은 자신을 지나는 자기장이 변하는 것을 싫어하는 것처럼 행동한다. 늘어나려 하면 줄이는 방향으로, 줄어들려 하면 채우는 방향으로 전류를 만든다.
## 원리
$$\Phi=BA\cos\theta,\qquad \varepsilon=-N\frac{\Delta\Phi}{\Delta t}$$
음의 부호가 렌츠 법칙이다.
## 렌츠 법칙과 에너지
부호가 반대라면 유도 전류가 자석을 더 끌어당기고, 더 빨라진 자석이 더 큰 전류를 만들어 에너지가 저절로 늘어난다. 렌츠 법칙은 에너지 보존의 요구다. 자석을 넣을 때 손이 한 일이 전기 에너지가 된다.
## 움직이는 도선
길이 $L$인 도선이 자기장에 수직으로 속력 $v$로 움직이면, 내부의 전하가 $qvB$를 받아 쌓이다가 $E=vB$에서 평형이 되므로 $\varepsilon=BvL$이다. 넓이가 $Lv\Delta t$만큼 변한다고 보아도 같은 결과가 나온다.
## 발전기
코일이 각속도 $\omega$로 돌면 $\Phi=BA\cos\omega t$이고
$$\varepsilon=NBA\omega\sin\omega t$$
이다. 회전 진동수를 2배로 하면 출력의 진동수와 최댓값이 모두 2배가 된다.`,
  lim: '유도 전류가 만드는 자기장(자체 유도)이 자석의 운동에 주는 되먹임을 넣지 않았다. 도선이 없어도 변하는 자기장은 공간에 전기장을 만든다. 그 반대 효과까지 합치면 전자기파가 된다.', next: ['fdtd'],
  terms: [['자속', 'magnetic flux', '어떤 면을 지나는 자기장의 총량. $\\Phi=BA\\cos\\theta$이고 단위는 Wb이다.'], ['패러데이 법칙', 'Faraday’s law', '유도 기전력이 자속의 시간 변화율에 비례한다는 법칙.'], ['렌츠 법칙', 'Lenz’s law', '유도 전류가 자속의 변화를 방해하는 방향으로 흐른다는 법칙.'], ['교류', 'alternating current', '방향과 크기가 주기적으로 바뀌는 전류.']],
  how: '자석을 자기 쌍극자(세기 1일 때 1 A·m²)로 보고 반지름 3 cm인 고리를 지나는 자속을 정확한 식으로 계산한다.' },

{ id: 'fdtd', t: '맥스웰 방정식과 전자기파', en: 'Maxwell’s equations and waves', lv: 3, ib: [],
  s: '전기장과 자기장이 서로를 만들며 퍼지는 과정을 격자에서 직접 계산해, 회절·굴절·반사가 모두 같은 방정식에서 나오는 것을 본다.',
  sim: { tap: true, ar: [0.94, 0.62], re: ['k'], hint: '화면을 누르면 그 자리에 짧은 펄스가 생긴다.', p: { k: ['장면', { v: '빈 공간', d: '금속 이중 슬릿', l: '유리 렌즈', p: '포물면 반사판' }, 'd'], l: ['파장', '격자', 8, 30, 1, 12], v: ['표시', { e: '순간 전기장', i: '평균 세기' }, 'e'] },
    init: (p) => ({ F: new FDTD(190, 132, p.k) }), step(s, p) { for (let i = 0; i < 4; i++) s.F.step(p.l); }, drag(s, p, x, y, ph) { if (ph || !s.r) return false; const r = s.r, i = ((x - r.x) / r.w) * 190, j = (1 - (y - r.y) / r.h) * 132; if (i < 4 || j < 4 || i > 186 || j > 128) return false; s.F.pulse(i, j); },
    draw(g, s, p) { const F = s.F, k = min(g.R.w / F.nx, (g.R.h - 18) / F.ny), r = (s.r = { x: g.R.x + (g.R.w - F.nx * k) / 2, y: g.R.y + (g.R.h - 18 - F.ny * k) / 2, w: F.nx * k, h: F.ny * k }); if (p.v === 'e') g.field(F.E, F.nx, F.ny, r, { map: 'div', lo: -1, hi: 1 }); else g.field(F.I, F.nx, F.ny, r, { map: 'hot', lo: 0, hi: p.k === 'v' ? 0.06 : 0.75 }); for (let j = 0; j < F.ny; j++) for (let i = 0, a = -1, t = 0; i <= F.nx; i++) { const q = j * F.nx + i, c = i < F.nx ? (F.pec[q] ? 1 : F.eps[q] > 1 ? 2 : 0) : 0; if (c !== t) { if (t) g.re(r.x + a * k, r.y + (F.ny - 1 - j) * k, (i - a) * k + 0.4, k + 0.5, t === 1 ? 'ink' : 's4/26'); a = i; t = c; } } g.re(r.x, r.y, r.w, r.h, null, 'line', 1); g.tx(p.v === 'e' ? '붉은색·푸른색: 화면에 수직인 전기장의 방향' : '밝을수록(라이트 모드에서는 진할수록) 센 빛', r.x, r.y + r.h + 12, 'sub', 11.5); },
    read: (s, p) => [['파장', p.l + ' 격자'], ['빛이 이동한 거리', fx(s.F.t * 0.65, 0) + ' 격자'], ['물체', { v: '없음', d: '완전 도체 벽', l: '굴절률 1.5', p: '완전 도체 반사판' }[p.k]]] },
  q: [['이중 슬릿에서 파장을 늘리면 밝은 줄기 사이의 각도는 어떻게 변하는가?', '커진다. $\\sin\\theta=n\\lambda/d$에서 $\\lambda$에 비례한다. 맥스웰 방정식만 풀었는데 간섭 공식이 그대로 나타난다.'], ['유리 렌즈 안에서 파장은 바깥보다 긴가, 짧은가?', '짧다. 진동수는 같고 속력이 $c/n$으로 줄어 파장이 $\\lambda/n$이 된다. 가운데가 두꺼워 그곳의 파면이 더 늦어지므로 파면이 휘어 한곳에 모인다.']],
  x: R`## 직관
변하는 자기장은 전기장을 만들고, 변하는 전기장은 자기장을 만든다. 한 번 흔들면 둘이 서로를 만들며 스스로 나아간다. 매질이 필요 없다.
## 방정식
$$\nabla\cdot\vec E=\frac{\rho}{\varepsilon_0},\quad \nabla\cdot\vec B=0,\quad \nabla\times\vec E=-\frac{\partial\vec B}{\partial t},\quad \nabla\times\vec B=\mu_0\vec J+\mu_0\varepsilon_0\frac{\partial\vec E}{\partial t}$$
## 파동방정식의 유도
전하와 전류가 없는 곳에서 세 번째 식의 회전을 취하고 $\nabla\times(\nabla\times\vec E)=\nabla(\nabla\cdot\vec E)-\nabla^2\vec E$를 쓰면
$$\nabla^2\vec E=\mu_0\varepsilon_0\frac{\partial^2\vec E}{\partial t^2},\qquad c=\frac{1}{\sqrt{\mu_0\varepsilon_0}}=2.998\times10^8\ \text{m/s}$$
이다. 전기와 자기 실험으로 정한 두 상수에서 빛의 속력이 나온다. 빛이 전자기파라는 결론의 근거다.
## 변위 전류가 없다면
네 번째 식에 $\partial\vec E/\partial t$ 항이 없으면 양변의 발산에서 $\nabla\cdot\vec J=0$이 되어 전하 보존 $\nabla\cdot\vec J=-\partial\rho/\partial t$와 모순된다. 맥스웰이 이 항을 더하면서 파동해가 나타났다.
## 에너지
단위 넓이당 전달되는 일률은 포인팅 벡터 $\vec S=\dfrac{1}{\mu_0}\vec E\times\vec B$이다.`,
  lim: '한 평면에서 변하고 전기장이 화면에 수직인 경우(TM 모드)만 계산했다. 유리의 굴절률이 진동수와 무관하고 금속은 완전 도체라고 두었다. 빛이 매우 약하면 에너지가 광자 단위로 도착한다는 사실은 이 방정식에 없다.', next: ['aharonov-bohm', 'photoelectric', 'spacetime'],
  terms: [['변위 전류', 'displacement current', '변하는 전기장이 전류처럼 자기장을 만드는 항.'], ['포인팅 벡터', 'Poynting vector', '전자기장의 에너지가 흐르는 방향과 세기를 나타내는 벡터.'], ['경계 조건', 'boundary condition', '두 매질의 경계에서 장이 만족해야 하는 조건. 도체 표면에서는 접선 방향 전기장이 0이다.'], ['유한 차분 시간 영역법', 'finite-difference time-domain method', '맥스웰 방정식을 격자와 시간 간격으로 나누어 직접 푸는 방법.']],
  how: '190×132 이 격자(Yee grid)에서 시간 간격 $c\\Delta t=0.65\\Delta x$로 계산하고, 가장자리에 정합된 손실층을 두어 반사를 줄인다. 파장이 격자 10칸 정도로 짧으면 수치 분산 때문에 속력이 약간 느려진다.' },

{ id: 'aharonov-bohm', t: '아하로노프–봄 효과와 게이지 대칭', en: 'Aharonov–Bohm effect', lv: 4, ib: [],
  s: '전자가 지나는 길에는 자기장이 전혀 없는데도, 두 길 사이에 갇힌 자속이 간섭 무늬를 옮기는 현상을 확인한다.',
  sim: { ar: [1.14, 0.58], re: ['f'], p: { f: ['솔레노이드 속 자속 Φ/(h/e)', '', 0, 2, 0.05, 0.25, { d: 2 }], g: ['게이지 변환의 세기', '', -1, 1, 0.1, 0], a: ['벡터 퍼텐셜 표시', true] }, pre: [['자속 0', { f: 0 }], ['반 양자', { f: 0.5 }], ['한 양자', { f: 1 }]],
    I: (y, f) => { const e = PI * y * 0.32, q = abs(e) < 1e-9 ? 1 : (sin(e) / e) ** 2; return q * cos(PI * y * 1.0 + PI * f) ** 2; }, init: (p) => ({ r: new RNG(9), H: new Float64Array(80), n: 0, last: [] }), step(s, p, dt) { let k = floor(dt * 420) + 1; while (k > 0) { const y = s.r.u() * 6 - 3; if (s.r.u() < this.I(y, p.f)) { s.H[floor(((y + 3) / 6) * 80)]++; s.n++; s.last.push([y, 1]); k--; } } if (s.last.length > 60) s.last.splice(0, s.last.length - 60); if (s.n > 40000) { s.H.fill(0); s.n = 0; } },
    A: (x, y, f, g) => { const r2 = max(x * x + y * y, 0.02); return [(-f * y) / TAU / r2 + g * (0.35 + 0.2 * y * cos(x)), (f * x) / TAU / r2 + g * 0.2 * sin(x)]; }, line(P, f, g) { let S = 0; for (let i = 1; i < P.length; i++) { const n = 200, [a, b] = [P[i - 1], P[i]]; for (let k = 0; k < n; k++) { const u = (k + 0.5) / n, q = this.A(a[0] + (b[0] - a[0]) * u, a[1] + (b[1] - a[1]) * u, f, g); S += (q[0] * (b[0] - a[0]) + q[1] * (b[1] - a[1])) / n; } } return S; },
    P1: [[-2.4, 0], [-0.2, 0.62], [2.4, 0]], P2: [[-2.4, 0], [-0.2, -0.62], [2.4, 0]],
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.52, 0.48]), V = g.view(A, [-2.7, 2.7], [-1.45, 1.45]), X = V.X, Y = V.Y; if (p.a) for (let i = -8; i <= 8; i++) for (let j = -4; j <= 4; j++) { const x = i * 0.31, y = j * 0.33; if (hypot(x, y) < 0.3 || abs(Y(y) - V.b.y - V.b.h / 2) > V.b.h / 2 - 4) continue; const q = this.A(x, y, p.f, p.g), m = hypot(...q); if (m > 0.004) { const l = min(20, 3 + m * 34) / m; g.ar(X(x) - (q[0] * l) / 2, Y(y) + (q[1] * l) / 2, X(x) + (q[0] * l) / 2, Y(y) - (q[1] * l) / 2, 's7/55', 1.5); } }
      for (const [a, b] of [[1.4, 0.72], [0.52, -0.52], [-0.72, -1.4]]) g.ln(X(-0.2), Y(a), X(-0.2), Y(b), 'ink', 4); g.pl(this.P1.map((q) => [X(q[0]), Y(q[1])]), 's1', 2.4); g.pl(this.P2.map((q) => [X(q[0]), Y(q[1])]), 's2', 2.4); g.ci(X(0.12), Y(0), 13, 's4/70', 's4', 2); g.tx('Φ', X(0.12), Y(0), 'ink', 13, 'center', 'middle', 700); g.ci(X(-2.4), Y(0), 6, 'ink'); g.tx('전자원', X(-2.4), Y(0) + 17, 'ink', 11.5, 'center'); g.ln(X(2.4), Y(1.3), X(2.4), Y(-1.3), 'sub', 4); g.tx('경로 1', X(-1.3), Y(0.52), 'ink', 12, 'center', 'middle', 600, true); g.tx('경로 2', X(-1.3), Y(-0.52), 'ink', 12, 'center', 'middle', 600, true); if (p.a) g.tx('보라색 화살표: 벡터 퍼텐셜 A', V.b.x + 2, V.b.y + V.b.h - 6, 'sub', 11.5);
      const W = g.plot(B, { x: [-3, 3], y: [0, 1.12], xl: '스크린 위의 위치 (무늬 간격 단위)', yl: '전자가 도착한 빈도' }), m = (s.n / 80) * 6 || 1; let nr = 0; for (let y = -3; y < 3; y += 0.01) nr += this.I(y, p.f) * 0.01; const bw = 6 / 80; for (let i = 0; i < 80; i++) g.re(W.X(-3 + i * bw) + 0.4, W.Y(0), bw * W.sx - 0.8, W.Y(min(1.12, ((s.H[i] / (s.n || 1) / bw) * nr))) - W.Y(0), 's3/55'); W.fn((y) => this.I(y, 0), 'sub', 1.3, [4, 4]); W.fn((y) => this.I(y, p.f), 's1', 2.4); g.leg([['Φ = 0', 'sub', 1], ['현재', 's1']], W.b.x + W.b.w, W.b.y - 11, 'right');
    },
    read(s, p) { const o = 0.12, sh = (P) => P.map((q) => [q[0] - o, q[1]]), a = this.line(sh(this.P1), p.f, p.g), b = this.line(sh(this.P2), p.f, p.g); return [['경로 1의 ∫A·dl / (h/e)', fx(a, 3)], ['경로 2의 ∫A·dl / (h/e)', fx(b, 3)], ['두 경로의 차이', fx(abs(b - a), 3)], ['무늬의 이동', fx(mod(p.f, 1), 2) + ' 간격']]; } },
  q: [['게이지 변환의 세기를 바꾸면 경로별 적분값과 간섭 무늬는 각각 어떻게 되는가?', '경로별 값은 변하지만 두 경로의 차이와 무늬는 변하지 않는다. 관측되는 것은 닫힌 경로의 적분, 곧 자속뿐이다.'], ['자속이 정확히 h/e의 정수배이면 솔레노이드가 있는지 무늬로 알 수 있는가?', '알 수 없다. 위상차가 $2\\pi$의 정수배여서 자속이 없을 때와 무늬가 같다.']],
  x: R`## 직관
고전적으로는 전자가 있는 곳의 자기장이 0이면 자기적인 효과가 없다. 양자역학에서는 전자가 두 길을 동시에 지나는 파동이므로, 두 길이 둘러싼 영역의 자속을 ‘느낀다’.
## 최소 결합
전하 $q$인 입자의 해밀토니안은 $\hat H=\dfrac{(\hat{\vec p}-q\vec A)^2}{2m}+q\varphi$이다. $\vec B=0$인 단순 연결 영역에서는 $\vec A=\nabla\chi$로 쓸 수 있고, 자유 입자의 해 $\psi_0$에 위상을 곱한
$$\psi=\psi_0\exp\!\left(\frac{iq}{\hbar}\int\vec A\cdot d\vec l\right)$$
이 해가 된다.
## 위상차의 유도
두 경로의 위상차에 스토크스 정리를 쓰면
$$\Delta\varphi=\frac q\hbar\oint\vec A\cdot d\vec l=\frac q\hbar\int\vec B\cdot d\vec S=2\pi\frac{\Phi}{h/q}$$
이다. 전자가 지나는 영역은 솔레노이드를 둘러싼, 구멍이 있는 공간이어서 $\chi$를 하나의 함수로 정의할 수 없다. 이 위상학적 성질이 효과의 근원이다.
## 게이지 대칭
$$\vec A\to\vec A+\nabla\chi,\qquad \varphi\to\varphi-\partial_t\chi,\qquad \psi\to e^{iq\chi/\hbar}\psi$$
의 변환에서 물리는 변하지 않는다. 위상을 시공간의 각 점에서 독립적으로 고를 수 있다는 국소 $U(1)$ 대칭을 요구하면, 미분을 공변 미분 $D_\mu=\partial_\mu+\frac{iq}{\hbar}A_\mu$로 바꿔야 하고 전자기장이 필연적으로 나타난다. 이를 비가환 군으로 확장한 것이 표준모형의 양–밀스 이론이다.`,
  lim: '무한히 길고 완전히 차폐된 솔레노이드와 결맞은 전자빔을 가정했다. 무늬의 위치만 정확하며 화면의 거리 비율은 개략적이다. $\\vec A$를 물리적 실재로 볼지, 비국소적인 $\\vec B$의 효과로 볼지에 대한 해석 논의는 계속되고 있으나, 예측되는 무늬는 같다.', next: ['geometric-phase', 'higgs', 'quantum-hall'],
  terms: [['벡터 퍼텐셜', 'vector potential', '회전을 취하면 자기장이 되는 벡터장. $\\vec B=\\nabla\\times\\vec A$'], ['게이지 변환', 'gauge transformation', '물리적 결과를 바꾸지 않으면서 퍼텐셜과 파동함수의 위상을 함께 바꾸는 변환.'], ['공변 미분', 'covariant derivative', '국소 위상 변환 아래에서 올바르게 변환되도록 접속을 더한 미분.'], ['자속 양자', 'flux quantum', '$h/e=4.136\\times10^{-15}$ Wb. 초전도체에서는 전자쌍 때문에 $h/2e$가 된다.']],
  how: '경로 적분은 두 꺾은선 경로를 따라 수치 적분한다. 전자의 도착 위치는 이론적 세기 분포에서 무작위로 뽑는다.' },
];

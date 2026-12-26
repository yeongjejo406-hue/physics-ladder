import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, fx, sig, mod, exp, log, log10, floor, ceil, round, atan2, RNG } from '../core/util.js';
const R = String.raw;
// 쿼크: 전하(1/3 단위), 질량(MeV), 기묘도
const QK = { u: [2, 2.2, 0], d: [-1, 4.7, 0], s: [-1, 93, -1] };
const BAR = { uuu: ['델타 Δ^{++}', 1232, '6×10^{−24}초'], duu: ['양성자 p', 938.3, '붕괴가 관측된 적 없음'], ddu: ['중성자 n', 939.6, '약 878초(홀로 있을 때)'], ddd: ['델타 Δ^−', 1232, '6×10^{−24}초'], suu: ['시그마 Σ^+', 1189.4, '8.0×10^{−11}초'], dsu: ['람다 Λ', 1115.7, '2.6×10^{−10}초'], dds: ['시그마 Σ^−', 1197.4, '1.5×10^{−10}초'], ssu: ['크시 Ξ^0', 1314.9, '2.9×10^{−10}초'], dss: ['크시 Ξ^−', 1321.7, '1.6×10^{−10}초'], sss: ['오메가 Ω^−', 1672.5, '8.2×10^{−11}초'] };
const MES = { ud: ['파이온 π^+', 139.6, '2.6×10^{−8}초'], du: ['파이온 π^−', 139.6, '2.6×10^{−8}초'], uu: ['파이온 π^0', 135, '8.4×10^{−17}초'], dd: ['파이온 π^0', 135, '8.4×10^{−17}초'], us: ['케이온 K^+', 493.7, '1.2×10^{−8}초'], su: ['케이온 K^−', 493.7, '1.2×10^{−8}초'], ds: ['케이온 K^0', 497.6, '두 가지 수명이 섞임'], sd: ['반케이온 K^0', 497.6, '두 가지 수명이 섞임'], ss: ['파이 φ', 1019.5, '1.6×10^{−22}초'] };
export const hadron = (F, k) => { const h = k === 'b' ? BAR[[...F].sort().join('')] : MES[F.slice(0, 2).join('')], q = k === 'b' ? F.reduce((a, f) => a + QK[f][0], 0) : QK[F[0]][0] - QK[F[1]][0], S = k === 'b' ? F.reduce((a, f) => a + QK[f][2], 0) : QK[F[0]][2] - QK[F[1]][2], m = (k === 'b' ? F : F.slice(0, 2)).reduce((a, f) => a + QK[f][1], 0); return { n: h[0], m: h[1], t: h[2], q: q / 3, S, mq: m, B: k === 'b' ? 1 : 0 }; };
// X선관: 특성선(keV)과 흡수단
export const ANO = { Cu: { n: '구리', Z: 29, K: 8.979, L: [[8.048, 100], [8.028, 51], [8.905, 17]] }, Mo: { n: '몰리브데넘', Z: 42, K: 20.0, L: [[17.479, 100], [17.374, 52], [19.608, 18]] }, W: { n: '텅스텐', Z: 74, K: 69.525, L: [[59.318, 100], [57.982, 58], [67.244, 32]] } };
const muAl = (E) => 2.7 * (1.0 * (30 / E) ** 3 + 0.16); // 1/cm 어림
export const xspec = (V, a, mm, n = 300, W = 125) => { const A = ANO[a], N = new Float64Array(n), h = W / n; let c = 0; for (let i = 0; i < n; i++) { const E = (i + 0.5) * h; if (E < V) N[i] = A.Z * (V / E - 1) * exp(-muAl(max(E, 1)) * (0.02 + mm / 10)); c += N[i]; } const U = V / A.K; let k = 0; if (U > 1) { const T = 0.06 * A.Z * V * (U - 1) ** 1.63 / (1 + 0.35 * (U - 1)); for (const [E, w] of A.L) { const g = (T * w) / 170 * exp(-muAl(E) * (0.02 + mm / 10)), i = floor(E / h); N[i] += g; k += g; } } return { N, h, k: k / (c + k || 1) }; };
// 불변 질량: 두 입자의 에너지와 사이각
export const imass = (a, b, th) => sqrt(2 * a * b * (1 - cos(th)));
export const PK = { z: { n: 'Z 보손 → 뮤온 두 개', M: 91.19, G: 2.495, w: [60, 120], f: 0.8, s: 22 }, h: { n: '힉스 보손 → 광자 두 개', M: 125.25, G: 0.004, w: [100, 160], f: 0.008, s: 28 }, n: { n: '새 입자 없음', M: 125.25, G: 0.004, w: [100, 160], f: 0, s: 28 } };
export const event = (r, k, res) => { const P = PK[k], sg = r.u() < P.f; let m; if (sg) do m = P.M + (P.G / 2) * tan(PI * (r.u() - 0.5)); while (m < P.w[0] - 8 || m > P.w[1] + 8); else { const [a, b] = [P.w[0] - 8, P.w[1] + 8], e = exp(-(b - a) / P.s); m = a - P.s * log(1 - r.u() * (1 - e)); } const pt = -14 * log(1 - r.u() * 0.97), g = sqrt(1 + (pt / m) ** 2), b = pt / m / g, c = 2 * r.u() - 1, s = sqrt(1 - c * c), E1 = (g * m * (1 + b * c)) / 2, E2 = (g * m * (1 - b * c)) / 2, t1 = atan2((m / 2) * s, (g * m * (b + c)) / 2), t2 = atan2((-m / 2) * s, (g * m * (b - c)) / 2), th = abs(t1 - t2), f = (sqrt(2) * res) / m, a1 = E1 * (1 + f * r.n()), a2 = E2 * (1 + f * r.n()); return { E1: a1, E2: a2, th: min(th, TAU - th), m: imass(max(a1, 0.1), max(a2, 0.1), th), sg, ph: r.u() * TAU }; };
// 한 고리 결합 상수
const MZ = 91.1876; export const as1 = (Q, nf) => 1 / (1 / 0.118 + ((33 - 2 * nf) / (6 * PI)) * log(Q / MZ));
const SM = [41 / 10, -19 / 6, -7], SS = [33 / 5, 1, -3], A0 = [59.01, 29.57, 1 / 0.118]; export const inv = (i, L, ss, Ls) => { const t = (L - log10(MZ)) * Math.LN10, ts = (Ls - log10(MZ)) * Math.LN10; return ss && L > Ls ? A0[i] - (SM[i] * ts + SS[i] * (t - ts)) / TAU : A0[i] - (SM[i] * t) / TAU; };
export const meet = (ss, Ls) => { let a = 4, b = 19; for (let i = 0; i < 60; i++) { const m = (a + b) / 2; if (inv(0, m, ss, Ls) > inv(1, m, ss, Ls)) a = m; else b = m; } return { L: a, a: inv(0, a, ss, Ls), d: inv(2, a, ss, Ls) - inv(0, a, ss, Ls) }; };
const CO = ['s8', 's6', 's1']; let BETA = false;
export default [
{ id: 'quarks', t: '쿼크로 강입자 만들기', en: 'quark model', lv: 2, ib: [],
  s: '쿼크를 골라 양성자와 중간자를 만들어 전하를 확인하고, 쿼크 하나를 끌어내면 혼자 나오지 않고 새 입자가 생기는 것을 본다.',
  sim: { ar: [1.24, 0.56], re: true, hint: '쿼크 하나를 멀리 끌어 보세요', p: { k: ['종류', { b: '중입자(쿼크 3개)', m: '중간자(쿼크와 반쿼크)' }, 'b'], a: ['첫째 쿼크', { u: 'u', d: 'd', s: 's' }, 'u'], b: ['둘째(중간자에서는 반쿼크)', { u: 'u', d: 'd', s: 's' }, 'u'], c: ['셋째 쿼크', { u: 'u', d: 'd', s: 's' }, 'd', { if: (p) => p.k === 'b' }] }, pre: [['양성자', { k: 'b', a: 'u', b: 'u', c: 'd' }], ['중성자', { k: 'b', a: 'u', b: 'd', c: 'd' }], ['파이온 π⁺', { k: 'm', a: 'u', b: 'd' }], ['오메가', { k: 'b', a: 's', b: 's', c: 's' }]], acts: { '중성자 붕괴 보기': (s, p, api) => { BETA = true; for (const [k, v] of Object.entries({ k: 'b', a: 'u', b: 'd', c: 'd' })) api.set(k, v); BETA = false; } },
    init(p) { const n = p.k === 'b' ? 3 : 2; return { k: p.k, F: [p.a, p.b, p.c].slice(0, n), r: new RNG(2), Q: range(n, (i) => ({ x: 0.55 * cos((TAU * i) / n + 1), y: 0.55 * sin((TAU * i) / n + 1), a: (TAU * i) / n, c: p.k === 'b' ? i : 0 })), gl: null, w: 0, hold: -1, out: [], msg: '', beta: BETA ? 0 : null }; },
    step(s, p, dt) {
      const n = s.Q.length; s.w += dt; s.Q.forEach((q, i) => { q.a += dt * 1.1; if (i === s.hold) return; const R0 = 0.52 + 0.14 * sin(s.t * 2.3 + i * 2), tx = R0 * cos(q.a), ty = R0 * sin(q.a) * 0.9; q.x += (tx - q.x) * min(1, dt * 7); q.y += (ty - q.y) * min(1, dt * 7); }); if (!s.gl && s.w > 0.55 && n > 1) { const i = floor(s.r.u() * n), j = (i + 1 + floor(s.r.u() * (n - 1))) % n; s.gl = { i, j, u: 0 }; s.w = 0; } if (s.gl) { s.gl.u += dt * 2.4; if (s.gl.u >= 1) { const { i, j } = s.gl; if (s.k === 'b') [s.Q[i].c, s.Q[j].c] = [s.Q[j].c, s.Q[i].c]; else { const c = (s.Q[0].c + 1 + floor(s.r.u() * 2)) % 3; s.Q[0].c = s.Q[1].c = c; } s.gl = null; } } for (const o of s.out) { o.x += o.vx * dt; o.y += o.vy * dt; o.t += dt; } s.out = s.out.filter((o) => o.t < 4);
      if (s.beta != null) { s.beta += dt * 0.55; if (s.beta > 1 && s.F.filter((f) => f === 'd').length === 2) s.F[s.F.lastIndexOf('d')] = 'u'; if (s.beta > 3.4) s.beta = null; }
    },
    geo(g) { const [A, B] = g.nar ? g.rows(g.R, [0.56, 0.44], 12) : g.cols(g.R, [0.56, 0.44], 26); return { A, B, X: A.x + A.w * 0.5, Y: A.y + A.h * 0.52, S: min(A.w, A.h) * 0.3 }; },
    draw(g, s, p) {
      const { A, B, X, Y, S } = this.geo(g), P = (q) => [X + q.x * S, Y - q.y * S], rq = S * 0.24, anti = (i) => s.k === 'm' && i === 1, name = (x, y, f, bar, c) => { g.tx(f, x, y + 0.5, c, 17, 'center', 'middle', 700); if (bar) g.ln(x - 5, y - 9, x + 5, y - 9, c, 2); }, ball = (x, y, f, c, bar) => { if (bar) { g.ci(x, y, rq, 'stage', CO[c], 5); name(x, y, f, true, 'ink'); } else { g.ci(x, y, rq, CO[c]); name(x, y, f, false, '#ffffff'); } }; const h = hadron(s.F, s.k), far = max(...s.Q.map((q) => hypot(q.x, q.y))); g.ci(X, Y, S * 1.02, 'grid/40', 'line', 1.2, [4, 4]); const cx = s.Q.reduce((a, q) => a + q.x, 0) / s.Q.length, cy = s.Q.reduce((a, q) => a + q.y, 0) / s.Q.length, C = s.hold >= 0 ? P({ x: 0, y: 0 }) : P({ x: cx, y: cy }); for (const q of s.Q) { const [x, y] = P(q), L = hypot(q.x, q.y), w = clamp(13 - 3 * L, 5, 12); if (s.k === 'b') g.ln(C[0], C[1], x, y, 's4/55', w); } if (s.k === 'm') g.ln(...P(s.Q[0]), ...P(s.Q[1]), 's4/55', 11);
      if (s.gl) { const [x1, y1] = P(s.Q[s.gl.i]), [x2, y2] = P(s.Q[s.gl.j]), L = hypot(x2 - x1, y2 - y1) || 1, nx = -(y2 - y1) / L, ny = (x2 - x1) / L, u = s.gl.u; g.pl(range(26, (i) => { const f = clamp(u - 0.18 + (0.36 * i) / 25, 0, 1), a = 5 * sin(i * 1.5); return [x1 + (x2 - x1) * f + nx * a, y1 + (y2 - y1) * f + ny * a]; }), 'ink', 2); } s.Q.forEach((q, i) => { const [x, y] = P(q); ball(x, y, s.F[i], q.c, anti(i)); }); for (const o of s.out) { const x = X + o.x * S, y = Y - o.y * S; g.ln(x - rq * 0.8, y, x + rq * 0.8, y, 's4/55', 10); ball(x - rq * 0.9, y, o.f[0], o.c, false); ball(x + rq * 0.9, y, o.f[1], o.c, true); g.tx(hadron(o.f, 'm').n, x, y + rq + 13, 'ink', 12, 'center', 'middle', 600, true); }
      if (s.beta != null && s.beta > 1) { const u = s.beta - 1, i = 2, [x, y] = P(s.Q[i]), wx = X + S * (0.9 + 0.7 * min(u, 1)), wy = Y - S * 0.95; if (u < 1) { g.pl(range(30, (k) => { const f = k / 29; return [x + (wx - x) * f, y + (wy - y) * f + 5 * sin(k * 1.3)]; }), 's7', 2.4); g.tx('W^−', wx + 8, wy, 'ink', 14, 'left', 'middle', 700, true); } else { const v = (u - 1) * S * 0.9; g.ar(wx, wy, wx + v, wy - v * 0.35, 's1', 2.6); g.tx('e^−', wx + v + 6, wy - v * 0.35, 'ink', 14, 'left', 'middle', 700, true); g.ar(wx, wy, wx + v * 0.8, wy + v * 0.7, 'sub', 2, null); g.tx('반중성미자', wx + v * 0.8 + 4, wy + v * 0.7 + 4, 'ink', 12, 'left', 'middle', 600, true); } }
      g.tx(h.n, A.x + 2, A.y + 10, 'ink', 17, 'left', 'middle', 700); if (s.msg) g.tx(s.msg, X, A.y + A.h - 8, 'ink', 12.5, 'center', 'middle', 600, true); if (s.hold >= 0) { const E = 0.9 * max(0, far - 0.8); g.tx(`끈에 쌓인 에너지 ${fx(E, 2)} GeV`, X, A.y + A.h - 26, 'ink', 12.5, 'center', 'middle', 600, true); }
      const row = B.h / 4.4, q3 = (v) => (v % 3 === 0 ? String(v / 3).replace('-', '−') : `${v < 0 ? '−' : '+'}${abs(v)}/3`); let y = B.y + row * 0.4; g.tx('전하 (e)', B.x, y, 'sub', 12); const parts = s.F.map((f, i) => (anti(i) ? -1 : 1) * QK[f][0]); let x = B.x; y += 24; parts.forEach((v, i) => { const w = g.tx(q3(v), x, y, CO[s.Q[i].c], 17, 'left', 'middle', 700); x += w + 9; if (i < parts.length - 1) { g.tx('그리고', x, y, 'stage', 1); } }); g.tx(`→ ${h.q > 0 ? '+' : h.q < 0 ? '−' : ''}${abs(h.q)}`, x + 4, y, 'ink', 17, 'left', 'middle', 700); y += row * 1.1; g.tx('질량 (MeV/c²)', B.x, y, 'sub', 12); y += 20; const W = B.w - 4, fr = clamp(h.mq / h.m, 0, 1); g.re(B.x, y - 8, W, 18, 's4/60', null, 0, 3); g.re(B.x, y - 8, max(2, W * fr), 18, 's2', null, 0, 3); y += 26; g.tx(`쿼크 질량의 합 ${fx(h.mq, 0)}`, B.x, y, 'ink', 12.5, 'left', 'middle', 600); g.tx(`입자의 질량 ${fx(h.m, 0)}`, B.x + W, y, 'ink', 12.5, 'right', 'middle', 600); g.tx('나머지는 글루온 장과 쿼크의 운동 에너지', B.x, y + 20, 'sub', 11.5);
    },
    read(s, p) { const h = hadron(s.F, s.k); return [['이름', h.n], ['전하', (h.q > 0 ? '+' : h.q < 0 ? '−' : '') + abs(h.q) + ' e'], ['중입자수, 기묘도', `${h.B}, ${String(h.S).replace('-', '−')}`], ['평균 수명', h.t]]; },
    drag(s, p, x, y, ph, g, api) { const { X, Y, S } = this.geo(g), qx = (x - X) / S, qy = (Y - y) / S; if (ph === 0) { let b = 0.34, k = -1; s.Q.forEach((q, i) => { const d = hypot(q.x - qx, q.y - qy); if (d < b) { b = d; k = i; } }); if (k < 0) return false; s.hold = k; s.msg = ''; return; } if (s.hold < 0) return; const q = s.Q[s.hold]; q.x = qx; q.y = qy; const L = hypot(qx, qy); if (0.9 * (L - 0.8) > 0.6) { const nf = s.r.u() < 0.5 ? 'u' : 'd', old = s.F[s.hold], anti = s.k === 'm' && s.hold === 1; s.out.push({ x: qx * 0.94, y: qy * 0.94, vx: (qx / L) * 0.45, vy: (qy / L) * 0.45, t: 0, f: anti ? [nf, old] : [old, nf], c: q.c }); s.F[s.hold] = nf; q.x = 0; q.y = 0; s.msg = '끈이 끊어지며 쿼크와 반쿼크가 새로 생겼다'; s.hold = -1; } if (ph === 2) s.hold = -1; } },
  q: [['양성자를 세게 때려 쿼크 하나를 떼어 내면 분수 전하를 가진 입자를 볼 수 있는가?', '없다. 떼어 내려고 할수록 쿼크 사이의 끈에 에너지가 쌓이고, 새 쿼크와 반쿼크를 만들 만큼 쌓이면 끈이 끊어지며 중간자가 생긴다. 나오는 입자의 전하는 언제나 정수다.'], ['양성자의 질량은 쿼크 세 개의 질량을 더한 값인가?', '아니다. 쿼크 질량의 합은 약 1%뿐이다. 나머지는 글루온 장의 에너지와 갇힌 쿼크의 운동 에너지이며 $m=E/c^2$로 질량이 된다.']],
  x: R`## 직관
레고 조각 몇 가지로 수많은 모양을 만들 듯, 1950~60년대에 쏟아져 나온 수십 가지 입자는 쿼크 세 종류의 조합으로 정리되었다.
## 쿼크의 종류
| 쿼크 | 전하 | 질량(MeV/c²) |
|---|---|---|
| 위 u | +2/3 | 2.2 |
| 아래 d | −1/3 | 4.7 |
| 기묘 s | −1/3 | 93 |

더 무거운 맵시(c), 바닥(b), 꼭대기(t) 쿼크도 있다. 반쿼크는 전하의 부호가 반대다.
## 조합의 규칙
쿼크는 빨강, 초록, 파랑으로 이름 붙인 색전하를 지닌다. 자연에 홀로 나타나는 입자는 색이 상쇄된 것뿐이다.
- 중입자: 세 가지 색이 하나씩. 양성자 uud, 중성자 udd
- 중간자: 색과 그 반색. 파이온, 케이온

양성자의 전하는 $\frac23+\frac23-\frac13=1$, 중성자는 $\frac23-\frac13-\frac13=0$이다. 색이 필요한 이유는 Ω⁻(sss)에서 드러난다. 똑같은 쿼크 셋이 같은 상태에 있으려면 [[identical|배타 원리]] 때문에 서로를 구별할 성질이 하나 더 있어야 한다.
## 강한 상호작용
쿼크는 글루온을 주고받으며 색을 바꾼다. 거리가 멀어져도 힘이 줄지 않아 에너지가 거리에 비례해 커진다. 기울기는 1 fm마다 약 0.9 GeV로, 무게로 치면 약 15톤의 힘이다. 반대로 아주 가까운 거리에서는 힘이 약해진다([[running-coupling|점근적 자유성]]).
## 베타 붕괴
중성자의 d 쿼크 하나가 u로 바뀌며 W 보손을 내보내고, W는 곧 전자와 반중성미자가 된다.
$$n(udd)\to p(uud)+e^-+\bar\nu_e$$
쿼크의 종류를 바꿀 수 있는 것은 약한 상호작용뿐이다.
## 증거
1968년 스탠퍼드 선형 가속기에서 전자를 양성자에 세게 쏘자, [[rutherford|러더퍼드 산란]]처럼 크게 튕겨 나오는 전자가 많았다. 양성자 안에 점처럼 작은 알갱이가 있다는 뜻이다.`,
  lim: '쿼크의 위치와 끈은 이해를 돕기 위한 그림이다. 실제 양성자 안에는 끊임없이 생기고 사라지는 쿼크 쌍과 글루온이 가득하다. π⁰은 uū와 dd̄가 섞인 상태이고, uds 조합에는 Λ와 Σ⁰ 두 입자가 있다. 끈이 끊어지는 에너지는 어림값이다.', next: ['running-coupling', 'invariant-mass', 'decay'],
  terms: [['쿼크', 'quark', '강입자를 이루는 기본 입자. 전하가 1/3의 배수다.'], ['강입자', 'hadron', '쿼크로 이루어진 입자. 중입자와 중간자가 있다.'], ['색전하', 'color charge', '강한 상호작용의 근원이 되는 성질. 빨강, 초록, 파랑 세 가지다.'], ['글루온', 'gluon', '강한 상호작용을 전달하는 입자. 스스로도 색을 지닌다.'], ['색가둠', 'color confinement', '색을 지닌 입자가 홀로 나타나지 않는 현상.']],
  how: '색이 채워진 원은 쿼크, 테두리만 있는 원은 반쿼크다. 물결선은 글루온이다. 질량과 수명은 입자 자료집의 값을 반올림한 것이다.' },

{ id: 'x-ray', t: 'X선은 어떻게 나오는가', en: 'X-ray production', lv: 3, ib: [],
  s: '전자를 금속에 충돌시켜 나오는 X선을 하나씩 세어 스펙트럼을 만들고, 끊기는 에너지와 뾰족한 특성선이 각각 무엇으로 정해지는지 확인한다.',
  sim: { ar: [1.36, 0.58], re: ['V', 'a', 'f'], p: { V: ['관전압', 'kV', 10, 120, 1, 50], a: ['표적', { Cu: '구리', Mo: '몰리브데넘', W: '텅스텐' }, 'Mo'], f: ['알루미늄 거르개', 'mm', 0, 5, 0.1, 0], x: ['가로축', { E: '에너지', l: '파장' }, 'E'] }, pre: [['몰리브데넘 50 kV', { V: 50, a: 'Mo', f: 0 }], ['특성선이 없을 때', { V: 18, a: 'Mo', f: 0 }], ['의료 촬영', { V: 80, a: 'W', f: 2.5 }], ['구리 40 kV', { V: 40, a: 'Cu', f: 0 }]],
    init: (p) => { const S = xspec(p.V, p.a, p.f), n = S.N.length, C = [0]; for (let i = 0; i < n; i++) C.push(C[i] + S.N[i]); return { S, C, H: new Float64Array(n), n: 0, r: new RNG(5), el: [], ph: [], w: 0, ev: 0, kind: 0 }; },
    pick: (s) => { const t = s.r.u() * s.C.at(-1); let a = 0, b = s.C.length - 1; while (b - a > 1) { const m = (a + b) >> 1; if (s.C[m] > t) b = m; else a = m; } return a; },
    step(s, p, dt, api) { for (let k = 0; k < 160; k++) { s.H[this.pick(s)]++; s.n++; } s.w += dt; if (s.w > 0.12) { s.w = 0; s.el.push({ x: 0, y: s.r.u() - 0.5 }); } for (const e of s.el) e.x += dt * 0.9; const hit = s.el.filter((e) => e.x >= 1); s.el = s.el.filter((e) => e.x < 1); for (const e of hit) if (s.r.u() < 0.45) { const i = this.pick(s); s.ph.push({ u: 0, E: (i + 0.5) * s.S.h, a: (0.25 + 0.5 * s.r.u()) * PI }); } for (const q of s.ph) q.u += dt * 0.55; s.ph = s.ph.filter((q) => q.u < 1); s.ev += dt * 0.42; if (s.ev > 1) { s.ev = 0; s.kind = p.V > ANO[p.a].K ? 1 - s.kind : 0; } if (s.n > 4e6) api.stop(); },
    draw(g, s, p) {
      const A0 = ANO[p.a], [A, B] = g.nar ? g.rows(g.R, [0.46, 0.54], 14) : g.cols(g.R, [0.42, 0.58], 28), [C, D] = g.nar ? g.cols(A, [0.56, 0.44], 14) : g.rows(A, [0.5, 0.5], 12), y0 = C.y + C.h * 0.36, xt = C.x + C.w * 0.74, xc = C.x + C.w * 0.14; g.re(C.x + 2, y0 - C.h * 0.24, C.w - 4, C.h * 0.48, null, 'line', 1.6, 16); g.pl(range(7, (i) => [xc + (i % 2 ? 4 : -4), y0 - 15 + i * 5]), 's2', 2.6); g.pl([[xt, y0 - 24], [xt + C.w * 0.14, y0 - 24], [xt + C.w * 0.14, y0 + 24], [xt + 18, y0 + 24]], null, 0, { fill: 'sub', close: true }); g.tx('음극', xc, y0 - C.h * 0.24 - 9, 'ink', 11.5, 'center'); g.tx(`표적 ${A0.n}`, xt + C.w * 0.06, y0 - C.h * 0.24 - 9, 'ink', 11.5, 'center'); for (const e of s.el) g.ci(xc + 8 + (xt + 8 - xc - 8) * e.x ** 1.6, y0 + e.y * 14 * (1 - e.x * 0.5), 2.6, 's1'); for (const q of s.ph) { const L = 14 + q.u * C.h * 0.5, x = xt + 8 + L * cos(q.a), y = y0 + L * sin(q.a), n = 14, lam = clamp(260 / q.E, 3, 14); g.al(1 - q.u * 0.7, () => g.pl(range(n * 2, (i) => { const d = i - n; return [x + d * cos(q.a) + 3.4 * sin((d / lam) * TAU) * -sin(q.a), y + d * sin(q.a) + 3.4 * sin((d / lam) * TAU) * cos(q.a)]; }), 's7', 1.8)); }
      const X = D.x + D.w / 2, Y = D.y + D.h / 2 + 4, rm = min(D.w, D.h) * 0.43, rr = [0.36, 0.68, 1].map((v) => v * rm), u = s.ev, wav = (x1, y1, x2, y2, c, k) => { const L = hypot(x2 - x1, y2 - y1), a = atan2(y2 - y1, x2 - x1); g.pl(range(40, (i) => { const d = (L * i) / 39, w = 4 * sin((d / k) * TAU); return [x1 + d * cos(a) - w * sin(a), y1 + d * sin(a) + w * cos(a)]; }), c, 2); }; rr.forEach((r, i) => { g.ci(X, Y, r, null, 'line', 1.2); g.tx('KLM'[i], X + r * 0.71 + 7, Y - r * 0.71 - 3, 'sub', 11); }); g.ci(X, Y, 6, 's8'); const T = [2, 8, 8]; T.forEach((n, i) => { for (let j = 0; j < n; j++) { const a = (TAU * j) / n + i * 0.4; if (s.kind && i === 0 && j === 0 && u > 0.3) continue; if (s.kind && i === 1 && j === 1 && u > 0.5) continue; g.ci(X + rr[i] * cos(a), Y + rr[i] * sin(a), 3, 's1'); } });
      if (s.kind) { const kx = X + rr[0], ky = Y, la = TAU / 8 + 0.4, lx = X + rr[1] * cos(la), ly = Y + rr[1] * sin(la); if (u < 0.3) { const f = u / 0.3; g.ci(X - rm + (kx - X + rm) * f, Y - rm * 0.6 + (ky - Y + rm * 0.6) * f, 3.6, 's2'); } else { const f = min(1, (u - 0.3) / 0.35); g.ci(kx + rm * 1.1 * f, ky + rm * 0.5 * f, 3.2, 's1'); g.ci(kx + rm * 1.0 * f, ky - rm * 0.55 * f, 3.6, 's2'); if (u < 0.5) g.ci(kx, ky, 4, null, 's1', 1.4); } if (u > 0.5) { const f = min(1, (u - 0.5) / 0.15); g.ci(lx + (kx - lx) * f, ly + (ky - ly) * f, 3.2, 's1'); if (f < 1) g.ln(lx, ly, kx, ky, 's1/60', 1.2, [3, 3]); if (u > 0.65) { const v = (u - 0.65) / 0.35, a = 1.1; wav(X + rm * (0.4 + v * 0.7) * cos(a), Y + rm * (0.4 + v * 0.7) * sin(a), X + rm * (0.75 + v * 0.7) * cos(a), Y + rm * (0.75 + v * 0.7) * sin(a), 's7', 6); } } g.tx('빈자리를 채우며: 특성 X선', D.x + D.w / 2, D.y + 5, 'ink', 11.5, 'center', 'middle', 600, true); } else { const f = u, pt = (q) => { const x = -1.15 + 2.1 * q, y = q < 0.55 ? -0.18 : -0.18 + (q - 0.55) * 1.6; return [X + rm * x, Y + rm * y]; }; g.pl(range(30, (i) => pt((f * i) / 29)), 's2/60', 1.6); g.ci(...pt(f), 3.6, 's2'); if (f > 0.55) { const v = (f - 0.55) / 0.45; wav(X + rm * v * 0.75, Y - rm * (0.15 + v * 0.8), X + rm * (0.2 + v * 0.75), Y - rm * (0.45 + v * 0.8), 's7', 12); } g.tx('휘며 느려질 때: 제동 복사', D.x + D.w / 2, D.y + 5, 'ink', 11.5, 'center', 'middle', 600, true); }
      const N = s.S.N, h = s.S.h, tot = s.C.at(-1), hc = 12.39842; if (p.x === 'E') { const xm = min(125, max(p.V * 1.12, 12)), sm = (i) => N[i] / tot, top = max(...N) / tot, cap = Math.min(top, 6 * [...N].sort((a, b) => b - a)[5] / tot) * 1.12, V = g.plot(B, { x: [0, xm], y: [0, cap], xl: 'X선의 에너지 (keV)', yl: '광자의 수 (상대값)', noy: true }); for (let i = 0; i < N.length && i * h < xm; i++) if (s.H[i]) g.re(V.X(i * h) + 0.4, V.Y(min(cap, s.H[i] / s.n)), max(1, V.sx * h - 0.8), V.Y(0) - V.Y(min(cap, s.H[i] / s.n)), 's1/60'); V.cv(range(N.length, (i) => [(i + 0.5) * h, sm(i)]), 's1', 1.6); V.vl(p.V, 's2', '전자의 에너지', [5, 4]); if (p.V > A0.K) { V.tx('Kα', A0.L[0][0], cap * 0.94, 'ink', 12.5, 'right', 'middle', 700, true); V.tx('Kβ', A0.L[2][0], cap * 0.8, 'ink', 12.5, 'left', 'middle', 700, true); } return; }
      const l0 = hc / p.V, lm = min(4, l0 * 6), nb = 160, dl = lm / nb, Q = new Float64Array(nb), G = new Float64Array(nb); for (let i = 1; i < N.length; i++) { const a = hc / ((i + 1) * h), b = hc / (i * h); for (let j = floor(a / dl); j < min(nb, b / dl); j++) { const w = (min(b, (j + 1) * dl) - max(a, j * dl)) / (b - a); Q[j] += (N[i] * w) / tot; G[j] += (s.H[i] * w) / max(1, s.n); } } const st = [...Q].sort((a, b) => b - a), cap = min(st[0], st[5] * 5) * 1.12, V = g.plot(B, { x: [0, lm], y: [0, cap], xl: '파장 (Å)', yl: '광자의 수 (상대값)', noy: true }); for (let j = 0; j < nb; j++) if (G[j]) g.re(V.X(j * dl) + 0.4, V.Y(min(cap, G[j])), max(1, V.sx * dl - 0.8), V.Y(0) - V.Y(min(cap, G[j])), 's1/60'); V.cv(range(nb, (j) => [(j + 0.5) * dl, Q[j]]), 's1', 1.6); V.vl(l0, 's2', '가장 짧은 파장', [5, 4]);
    },
    read(s, p) { const A = ANO[p.a]; let e = 0, n = 0; s.S.N.forEach((v, i) => { e += v * (i + 0.5) * s.S.h; n += v; }); return [['가장 짧은 파장 hc/eV', sig(12.39842 / p.V, 3) + ' Å'], ['Kα선의 에너지', p.V > A.K ? fx(A.L[0][0], 1) + ' keV' : `없음 (${fx(A.K, 1)} kV 필요)`, p.V > A.K ? null : 'warn'], ['모즐리 법칙의 예측', fx(0.0102 * (A.Z - 1) ** 2, 1) + ' keV'], ['평균 에너지', fx(e / n, 1) + ' keV']]; } },
  q: [['관전압을 높이면 특성선의 위치가 오른쪽으로 옮겨 가는가?', '아니다. 특성선의 에너지는 표적 원자의 준위 차이로 정해져 전압과 관계없다. 전압이 바꾸는 것은 연속 스펙트럼의 끝과 전체 세기다. 전압이 K 껍질을 이온화할 만큼 높지 않으면 특성선은 아예 나타나지 않는다.'], ['50 kV로 가속한 전자가 60 keV의 X선을 낼 수 있는가?', '없다. 전자 하나가 가진 에너지가 50 keV이므로 광자 하나의 에너지는 그 이하다. 이 경계는 [[photoelectric|광전효과]]의 문턱을 거꾸로 본 것이며 플랑크 상수를 재는 방법이 된다.']],
  x: R`## 직관
달리던 자동차가 급히 멈추면 운동 에너지가 열과 소리로 나온다. 빠른 전자가 금속 안에서 급히 꺾이거나 멈추면 그 에너지의 일부가 X선으로 나온다.
## 제동 복사
전자가 원자핵 가까이를 지나며 가속도를 받으면 전자기파를 낸다. 한 번에 얼마를 잃는지는 정해져 있지 않으므로 연속 스펙트럼이 된다. 다만 한 광자가 가져갈 수 있는 에너지는 전자의 에너지를 넘지 못한다.
$$h\nu_{\text{최대}}=eV\quad\Rightarrow\quad\lambda_{\text{최소}}=\frac{hc}{eV}=\frac{12.4\ \text{Å}}{V(\text{kV})}$$
크레이머스의 근사에 따르면 에너지가 $E$와 $E+dE$ 사이인 광자의 수는
$$N(E)\propto Z\left(\frac{E_0}E-1\right)$$
이다.
## 특성 X선
전자의 에너지가 K 껍질의 결합 에너지보다 크면 안쪽 전자를 쳐낼 수 있다. 빈자리를 L 껍질의 전자가 채우면 Kα, M 껍질의 전자가 채우면 Kβ가 나온다.
## 모즐리 법칙
빈자리를 채우는 L 전자가 느끼는 전하는 남은 K 전자 하나가 가리므로 $(Z-1)e$로 볼 수 있다. [[bohr|보어 모형]]을 쓰면
$$\begin{aligned}E_{K\alpha}&=13.6\ \text{eV}\,(Z-1)^2\left(1-\frac14\right)\\&=10.2\ \text{eV}\,(Z-1)^2\end{aligned}$$
이다. 1913년 모즐리는 이 관계로 원자 번호가 원자량의 순서가 아니라 핵의 전하임을 밝혔다. 텅스텐처럼 무거운 원자에서는 상대론 효과 때문에 실제 값이 더 크다.
## 거르개와 의료 영상
낮은 에너지의 X선은 몸을 통과하지 못하고 피폭만 늘린다. 알루미늄 판을 놓으면 흡수가 대략 $1/E^3$에 비례하므로 낮은 에너지가 먼저 없어지고 평균 에너지가 올라간다.`,
  lim: '특성선과 연속 스펙트럼의 세기 비율, 알루미늄의 흡수는 어림식이다. 표적 속에서 전자가 점점 느려지는 것과 X선이 표적 자체에 흡수되는 것은 간단히 처리했다. L선(텅스텐 약 8~11 keV)은 생략했다. 전자 에너지의 99% 이상은 실제로 열이 된다.', next: ['crystal-diffraction', 'bohr', 'radiation'],
  terms: [['제동 복사', 'bremsstrahlung', '전하가 급히 감속하거나 꺾이며 내는 전자기파.'], ['특성 X선', 'characteristic X-ray', '원자의 안쪽 껍질 사이 전이에서 나오는 정해진 에너지의 X선.'], ['K 흡수단', 'K-edge', 'K 껍질 전자를 떼어 낼 수 있는 최소 에너지.'], ['모즐리 법칙', 'Moseley\'s law', '특성 X선 진동수의 제곱근이 원자 번호에 비례한다는 법칙.']],
  how: '막대는 이론 분포에서 광자를 하나씩 뽑아 센 모의 측정이고 선은 이론이다. 특성선이 너무 높아 그래프를 벗어나면 위쪽을 잘라 표시한다.' },

{ id: 'invariant-mass', t: '불변 질량으로 새 입자 찾기', en: 'invariant mass and discovery', lv: 3, ib: [],
  s: '충돌에서 나온 두 입자의 에너지와 사이각으로 부모 입자의 질량을 계산해 쌓고, 우연한 출렁임과 진짜 신호를 가르는 데 필요한 자료의 양을 확인한다.',
  sim: { ar: [1.36, 0.58], re: true, p: { k: ['찾는 입자', { z: 'Z 보손 → 뮤온 2개', h: '힉스 보손 → 광자 2개', n: '새 입자가 없는 경우' }, 'h'], r: ['검출기의 질량 분해능', 'GeV', 0.5, 6, 0.1, 1.6], v: ['1초에 모으는 사건', '', 1, 4, 0.1, 3.3, { fmt: (v) => sig(10 ** v, 2) + '개' }] }, pre: [['Z 보손: 뚜렷한 신호', { k: 'z', r: 1.6, v: 2.3 }], ['힉스 보손: 묻힌 신호', { k: 'h', r: 1.6, v: 3.3 }], ['분해능이 나쁠 때', { k: 'h', r: 5, v: 3.3 }], ['새 입자가 없는 경우', { k: 'n', r: 1.6, v: 3.3 }]],
    init: (p) => ({ r: new RNG(p.k === 'n' ? 13 : 7), H: new Float64Array(60), n: 0, e: null, w: 1, c: 0, T: [], sb: 0, on: 0 }),
    win: (p) => { const P = PK[p.k], h = 1.4 * hypot(p.r, P.G / 2); return [P.M - h, P.M + h]; },
    // 신호 구간에 들어갈 배경의 비율 (지수 함수의 적분), 곁구간에서 크기를 맞춘다
    bg(s, p) { const P = PK[p.k], [a, b] = this.win(p), F = (x, y) => exp(-x / P.s) - exp(-y / P.s), pad = 2.2 * hypot(p.r, P.G), lo = [P.w[0], P.M - pad], hi = [P.M + pad, P.w[1]]; let n = 0; const h = (P.w[1] - P.w[0]) / 60; let A = 0; s.H.forEach((v, i) => { const x0 = P.w[0] + i * h, x1 = x0 + h; if (x1 <= lo[1] || x0 >= hi[0]) { n += v; A += F(x0, x1); } }); return { B: A ? (n * F(a, b)) / A : 0, k: A ? n / A : 0 }; },
    step(s, p, dt, api) { const P = PK[p.k], h = (P.w[1] - P.w[0]) / 60, [a, b] = this.win(p); s.c += 10 ** p.v * dt; let N = floor(s.c); s.c -= N; while (N-- > 0) { const e = event(s.r, p.k, p.r); s.w += 0; if (e.m < P.w[0] || e.m >= P.w[1]) continue; s.n++; s.H[floor((e.m - P.w[0]) / h)]++; if (e.m >= a && e.m < b) s.on++; s.last = e; } s.w += dt; if (s.w > 0.8 && s.last) { s.w = 0; s.e = s.last; } if (s.n > 50) { const B = this.bg(s, p).B, z = B > 0 ? (s.on - B) / sqrt(B) : 0, L = s.T.at(-1); if (!L || s.n > L[0] * 1.035) s.T.push([s.n, z]); } if (s.n > 4e5) api.stop(); },
    draw(g, s, p) {
      const P = PK[p.k], [A, B] = g.nar ? g.rows(g.R, [0.36, 0.64], 12) : g.cols(g.R, [0.36, 0.64], 26), [C, D] = g.rows(B, [0.62, 0.38], 14), X = A.x + A.w / 2, Y = A.y + A.h * 0.46, r = min(A.w, A.h * 0.86) * 0.46; for (const q of [0.3, 0.55, 0.78, 1]) g.ci(X, Y, r * q, q === 1 ? null : null, 'line', q > 0.5 ? 1.6 : 1); if (s.e) { const e = s.e, c = p.k === 'z' ? 's2' : 's4'; [[e.ph, e.E1], [e.ph + e.th, e.E2]].forEach(([a, E], i) => { const L = r * clamp(0.28 + E / 110, 0.3, 1.0), x = X + L * cos(a), y = Y - L * sin(a); if (p.k === 'z') { const k = (i ? 1 : -1) * 0.12; g.pl(range(20, (j) => { const f = j / 19, b = a + k * (f - 1); return [X + r * f * cos(b), Y - r * f * sin(b)]; }), c, 2.6); } else { g.ln(X, Y, X + r * 0.55 * cos(a), Y - r * 0.55 * sin(a), c + '/60', 1.6, [4, 4]); for (let j = -2; j <= 2; j++) { const b = a + j * 0.055, q = L * (1 - 0.13 * abs(j)); g.ln(X + r * 0.56 * cos(b), Y - r * 0.56 * sin(b), X + max(r * 0.58, q) * cos(b), Y - max(r * 0.58, q) * sin(b), c, 4); } } g.tx(`${fx(E, 0)} GeV`, X + r * 1.0 * cos(a), Y - r * 1.0 * sin(a), 'ink', 12, 'center', 'middle', 600, true); }); g.tx(`사이각 ${fx(e.th / DEG, 0)}°`, X, Y + r + 14, 'ink', 12, 'center'); g.tx(`불변 질량 ${fx(e.m, 1)} GeV`, X, Y + r + 32, 'ink', 13.5, 'center', 'middle', 700); }
      const h = (P.w[1] - P.w[0]) / 60, q = this.bg(s, p), F = (x) => q.k * (exp(-x / P.s) - exp(-(x + h) / P.s)), top = max(8, ...s.H) * 1.12, lo = p.k === 'z' ? 0 : 0, V = g.plot(C, { x: P.w, y: [lo, top], xl: '두 입자의 불변 질량 (GeV)', yl: `사건 수 (${fx(h, 0)} GeV마다)` }); const [a, b] = this.win(p); V.cl(() => g.re(V.X(a), V.b.y, V.X(b) - V.X(a), V.b.h, 's2/16')); s.H.forEach((v, i) => { const x = V.X(P.w[0] + (i + 0.5) * h), e = sqrt(v); g.ln(x, V.Y(v - e), x, V.Y(v + e), 'ink/70', 1.2); g.ci(x, V.Y(v), 2.2, 'ink'); }); V.fn((x) => F(x - h / 2), 's8', 2, [6, 4]);
      const W = g.plot(D, { x: [0, max(1000, s.n) * 1.05], y: [min(-2, ...s.T.map((t) => t[1])) - 0.5, max(6, ...s.T.map((t) => t[1])) * 1.08], xl: '모은 사건 수', yl: '유의성 (σ)', ny: 3 }); W.hl(5, 's2', '발견 기준 5σ'); W.hl(3, 'sub'); W.cv(s.T, 's1', 2.2);
    },
    read(s, p) { const B = this.bg(s, p).B, z = s.T.at(-1)?.[1] ?? 0; return [['모은 사건', String(s.n)], ['신호 구간의 사건', String(s.on)], ['배경의 예상', fx(B, 0) + (B > 0 ? ` ± ${fx(sqrt(B), 0)}` : '')], ['유의성', fx(z, 1) + 'σ', z >= 5 ? 'warn' : null]]; } },
  q: [['자료를 네 배로 모으면 신호의 유의성은 네 배가 되는가?', '두 배가 된다. 신호는 자료에 비례하지만 배경의 출렁임도 제곱근에 비례해 커지므로 $S/\\sqrt B\\propto\\sqrt N$이다.'], ['새 입자가 없는 자료에서도 3σ가 넘는 봉우리가 나타날 수 있는가?', '있다. 한 곳에서 우연히 3σ를 넘을 확률은 약 0.1%이지만 수십 개의 칸을 살펴보면 어딘가에서 나타날 가능성이 꽤 크다. 그래서 입자 물리학은 5σ를 발견의 기준으로 삼는다.']],
  x: R`## 직관
불꽃놀이의 파편이 날아간 방향과 속력을 모두 재면 터지기 전의 폭죽을 알아낼 수 있다. 눈 깜짝할 사이에 붕괴해 직접 볼 수 없는 입자도 파편으로 알아낸다.
## 불변 질량
여러 입자의 에너지와 운동량을 더해
$$M^2c^4=\left(\sum E\right)^2-\left|\sum\boldsymbol p\right|^2c^2$$
를 만들면 기준계에 관계없이 값이 같다. 이 입자들이 하나의 입자에서 나왔다면 에너지와 운동량이 보존되므로 $M$은 부모의 질량이다. 질량을 무시할 수 있는 두 입자라면
$$M^2c^4=2E_1E_2(1-\cos\theta)$$
가 된다. 부모가 얼마나 빨리 움직였는지는 상관없다.
## 봉우리의 모양
수명이 $\tau$인 입자의 질량은 $\Gamma=\hbar/\tau$만큼 퍼져 있다.
$$\frac{dN}{dM}\propto\frac{\Gamma^2/4}{(M-M_0)^2+\Gamma^2/4}$$
Z 보손의 폭은 2.5 GeV로 직접 보인다. 힉스 보손의 폭은 표준 모형에서 0.004 GeV로, 보이는 폭은 모두 검출기의 분해능이다.
## 신호와 배경
관계없는 두 입자를 짝지으면 매끄러운 배경이 된다. 봉우리 양옆에서 배경의 크기를 정하고 봉우리 자리까지 이어 예상 값 $B$를 얻는다. 실제로 센 수에서 뺀 $S$가 우연히 나올 수 있는 크기 $\sqrt B$의 몇 배인지를 유의성이라고 한다.
$$Z\approx\frac S{\sqrt B}$$
분해능이 좋으면 신호가 좁은 구간에 모여 배경이 줄어드므로 같은 자료로도 유의성이 커진다.
## 발견의 기준
5σ는 배경만으로 그런 초과가 생길 확률이 약 350만분의 1이라는 뜻이다. 가설이 참일 확률은 아니다. 2012년 힉스 보손의 발견은 두 실험이 각각 5σ 수준의 초과를 같은 질량에서 보았기 때문에 받아들여졌다.`,
  lim: '모두 모의로 만든 사건이며 실제 실험의 자료가 아니다. 신호와 배경의 비율은 실제와 비슷한 크기로 골랐고 배경은 단순한 지수 함수다. 붕괴는 한 평면 위에서 일어난다고 두었다. 실제 분석은 사건을 여러 묶음으로 나누고 계통 오차를 함께 맞춘다.', next: ['higgs', 'scattering-resonance', 'quarks'],
  terms: [['불변 질량', 'invariant mass', '입자들의 에너지와 운동량으로 계산한, 기준계와 관계없는 질량.'], ['배경', 'background', '찾는 신호와 비슷해 보이는 다른 과정의 사건.'], ['유의성', 'significance', '초과가 우연한 출렁임의 몇 배인지 나타낸 값.'], ['분해능', 'resolution', '측정값이 참값에서 퍼지는 정도.'], ['다른 곳 보기 효과', 'look-elsewhere effect', '여러 곳을 살필수록 우연한 초과를 볼 확률이 커지는 효과.']],
  how: '빨간 점선은 신호 구간을 뺀 양옆에서 맞춘 배경이다. 세로 막대는 통계 오차(√N)다. 주황색 띠가 신호를 세는 구간이다.' },

{ id: 'running-coupling', t: '거리에 따라 변하는 힘의 세기', en: 'running coupling constants', lv: 4, ib: [],
  s: '진공이 전하를 가리거나 퍼뜨리는 효과로 결합 상수가 에너지에 따라 달라지는 것을 계산하고, 세 힘이 한 점에서 만나는지 시험한다.',
  sim: { ar: [1.3, 0.56], p: { k: ['살펴볼 것', { q: '강한 상호작용의 세기', u: '세 힘의 통일' }, 'q'], L: ['에너지 Q', '', 0, 3, 0.01, 1.96, { fmt: (v) => sig(10 ** v, 3) + ' GeV', if: (p) => p.k === 'q' }], n: ['쿼크의 종류 수 n_f', '', 0, 20, 1, 5, { if: (p) => p.k === 'q' }], M: ['에너지 Q', '', 2, 18, 0.05, 15, { fmt: (v) => `10^{${fx(v, 1)}} GeV`, if: (p) => p.k === 'u' }], s: ['초대칭 입자를 더한다', false, { if: (p) => p.k === 'u' }], T: ['초대칭 입자의 질량', '', 2.5, 7, 0.1, 3, { fmt: (v) => `10^{${fx(v, 1)}} GeV`, if: (p) => p.k === 'u' && p.s }] }, pre: [['점근적 자유성', { k: 'q', n: 5, L: 1.96 }], ['쿼크가 너무 많으면', { k: 'q', n: 18, L: 1.96 }], ['표준 모형의 세 힘', { k: 'u', s: false }], ['초대칭을 더하면', { k: 'u', s: true, T: 3 }]],
    init: () => { const r = new RNG(9); return { G: range(130, () => [(0.12 + 0.88 * r.u() ** 0.8), r.u() * TAU, r.u() * TAU, 0.4 + r.u()]), P: range(46, () => [0.2 + 0.78 * r.u(), r.u() * TAU, r.u() * TAU, 0.4 + r.u()]) }; }, step() {},
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.4, 0.6], 14) : g.cols(g.R, [0.36, 0.64], 28), t = s.t || 0; if (p.k === 'q') { const X = A.x + A.w / 2, Y = A.y + A.h * 0.5, r = min(A.w, A.h) * 0.46, pr = r * clamp(1 - (p.L - 0) / 3.4, 0.1, 1); g.ci(X, Y, r, 'grid/35', 'line', 1.2); s.G.forEach(([d, a, f, w]) => { const q = r * d * (1 + 0.03 * sin(t * 3 * w + f)), b = a + 0.12 * sin(t * w * 2 + f); g.ci(X + q * cos(b), Y + q * sin(b), 2.6, 's8/80'); }); s.P.slice(0, round(p.n * 2.3)).forEach(([d, a, f, w]) => { const q = r * d, b = a + 0.1 * sin(t * w * 2 + f), L = r * 0.05 * (1 + 0.25 * sin(t * 3 * w + f)), x = X + q * cos(b), y = Y + q * sin(b); g.ln(x - L * cos(b), y - L * sin(b), x + L * cos(b), y + L * sin(b), 'sub', 1.4); g.ci(x - L * cos(b), y - L * sin(b), 3.6, 'stage', 's8', 1.8); g.ci(x + L * cos(b), y + L * sin(b), 3.6, 's8'); }); g.ci(X, Y, r * 0.07, 's8', 'ink', 2); g.ci(X, Y, pr, null, 's2', 2.6); g.tx('들여다보는 거리', X, Y + pr + 12 > A.y + A.h - 6 ? Y + pr - 12 : Y + pr + 12, 'ink', 12, 'center', 'middle', 600, true); } else { const K = meet(p.s, p.T), w = A.w / 3, y1 = A.y + A.h - 30, H = A.h - 66, v = [0, 1, 2].map((i) => inv(i, p.M, p.s, p.T)), N = ['전자기(U(1))', '약한', '강한'], cl = ['s1', 's3', 's8']; v.forEach((q, i) => { const h = (H * clamp(q, 0, 70)) / 70, x = A.x + w * (i + 0.5); g.re(x - w * 0.28, y1 - h, w * 0.56, h, cl[i], null, 0, 3); g.tx(fx(q, 1), x, y1 - h - 11, 'ink', 13, 'center', 'middle', 700); g.tx(N[i], x, y1 + 13, 'ink', 11.5, 'center'); }); g.tx(`Q = 10^{${fx(p.M, 1)}} GeV에서 1/α`, A.x, A.y + 8, 'ink', 12.5, 'left', 'middle', 600); }
      if (p.k === 'q') { const top = 0.8, V = g.plot(B, { x: [0, 3], y: [0, top], xl: '에너지 Q (GeV)', yl: '결합 상수 α_s', xt: [[0, '1'], [1, '10'], [2, '100'], [3, '1000']] }), f = (n) => (L) => { const a = as1(10 ** L, n); return a > 0 && a < 6 ? a : NaN; }; if (p.n !== 5) V.fn(f(5), 'sub', 1.6, [5, 4]); V.fn(f(p.n), 's8', 2.8); V.dot(log10(MZ), 0.118, 'ink', 5); V.tx('기준값 0.118', log10(MZ), 0.205, 'ink', 12, 'center', 'middle', 600, true); const a = as1(10 ** p.L, p.n); if (a > 0 && a < top) V.dot(p.L, a, 's2', 6); return; }
      const V = g.plot(B, { x: [2, 18], y: [0, 65], xl: '에너지 Q (GeV)', yl: '1/α', xt: [2, 6, 10, 14, 18].map((v) => [v, `10^{${v}}`]) }); [['s1', 0], ['s3', 1], ['s8', 2]].forEach(([c, i]) => { if (p.s) V.fn((L) => inv(i, L, false, 0), c + '/40', 1.4, [5, 4]); V.fn((L) => inv(i, L, p.s, p.T), c, 2.6); }); V.vl(p.M, 's2'); g.leg([['전자기', 's1'], ['약한', 's3'], ['강한', 's8']], V.b.x + V.b.w, V.b.y - 11, 'right');
    },
    read(s, p) { if (p.k === 'q') { const Q = 10 ** p.L, a = as1(Q, p.n), b = 33 - 2 * p.n, Lm = b > 0 ? MZ * exp(-(6 * PI) / (b * 0.118)) : null; return [['α_s(Q)', a > 0 && a < 6 ? fx(a, 3) : '계산이 깨짐', a > 0 && a < 1 ? null : 'warn'], ['들여다보는 거리 ħc/Q', sig(0.19733 / Q, 2) + ' fm'], ['세기가 발산하는 에너지', Lm ? (Lm > 1e-3 ? sig(Lm * 1000, 2) + ' MeV' : '매우 작음') : '없음'], ['에너지가 커지면', b > 0 ? '약해진다' : '강해진다', b > 0 ? null : 'warn']]; } const K = meet(p.s, p.T); return [['U(1)과 약한 힘이 만나는 곳', `10^{${fx(K.L, 1)}} GeV`], ['그곳의 1/α', fx(K.a, 1)], ['강한 힘과의 차이', (K.d > 0 ? '+' : '−') + fx(abs(K.d), 1), abs(K.d) > 1.5 ? 'warn' : null]]; } },
  q: [['전하 주위의 진공이 쌍으로 갈라져 전하를 가리면, 가까이 다가갈수록 전하는 커 보이는가, 작아 보이는가?', '커 보인다. 가리는 구름 안쪽으로 들어가기 때문이다. 전자기력이 그러하며 $1/\\alpha$는 먼 거리의 137에서 Z 보손의 질량 에너지에서 약 128로 줄어든다.'], ['강한 상호작용은 왜 반대로 가까울수록 약해지는가?', '글루온 자신이 색전하를 지니기 때문이다. 쿼크의 색전하가 글루온 구름으로 퍼져 나가 있어, 안쪽으로 들어갈수록 품고 있는 색전하가 줄어든다.']],
  x: R`## 직관
안개 속의 전등은 가까이 갈수록 밝기가 또렷해진다. 진공도 비어 있지 않아 안개처럼 힘의 세기를 바꾼다. 어떤 거리에서 재느냐에 따라 전하의 크기가 달라진다.
## 재규격화군 방정식
에너지 척도 $Q$에서 잰 결합 상수는
$$\frac{d\alpha^{-1}}{d\ln Q}=-\frac b{2\pi}$$
를 따른다(한 고리 근사). 따라서 $1/\alpha$는 $\ln Q$에 대해 직선이다.
$$\frac1{\alpha(Q)}=\frac1{\alpha(M_Z)}-\frac b{2\pi}\ln\frac Q{M_Z}$$
$b>0$이면 에너지가 커질수록 세지고, $b<0$이면 약해진다.
## 강한 상호작용
$$b_3=-11+\frac{2n_f}3$$
$-11$은 글루온의 반가림 효과, $2n_f/3$은 쿼크 쌍의 가림 효과다. 쿼크의 종류가 16개 이하이면 글루온이 이겨 점근적 자유성이 나타난다. 1973년 그로스, 윌첵, 폴리처가 발견했다.
$$\alpha_s(Q)=\frac{12\pi}{(33-2n_f)\ln(Q^2/\Lambda^2)}$$
$Q$가 $\Lambda\sim$ 수백 MeV에 가까워지면 $\alpha_s$가 1을 넘어 섭동 계산이 무너진다. 그 아래에서는 [[quarks|쿼크가 갇힌다]]. 양성자의 크기와 질량은 이 척도가 정한다. 질량이 없는 이론에서 에너지 척도가 저절로 생기는 것을 차원 변환이라고 한다.
## 세 힘의 통일
표준 모형의 세 결합 상수는
$$b=\left(\frac{41}{10},-\frac{19}6,-7\right)$$
로 변한다. $10^{13}$~$10^{17}$ GeV에서 서로 가까워지지만 한 점에서 만나지는 않는다. 1 TeV 근처에 초대칭 입자가 있다고 하면 $b=\left(\frac{33}5,1,-3\right)$이 되어 $10^{16}$ GeV에서 놀랄 만큼 정확히 만난다.
## 어떻게 볼 것인가
한 점에서 만나는 것은 대통일 이론의 간접적인 근거로 여겨져 왔다. 그러나 대형 강입자 충돌기는 지금까지 초대칭 입자를 찾지 못했고, 대통일이 예언하는 양성자 붕괴도 관측되지 않았다.`,
  lim: '한 고리 근사이고 문턱에서의 자세한 보정은 없다. 낮은 에너지에서는 쿼크의 종류 수가 질량을 지날 때마다 달라져야 하지만 여기서는 고정했다. U(1)의 결합 상수에는 대통일 이론의 관례인 5/3을 곱했다. 왼쪽 그림의 구름은 가림과 반가림을 나타낸 비유다.', next: ['quarks', 'higgs', 'invariant-mass'],
  terms: [['결합 상수', 'coupling constant', '상호작용의 세기를 나타내는 차원 없는 수.'], ['재규격화군', 'renormalization group', '에너지 척도를 바꿀 때 이론의 상수가 변하는 방식을 다루는 방법.'], ['점근적 자유성', 'asymptotic freedom', '거리가 가까울수록 강한 상호작용이 약해지는 성질.'], ['진공 편극', 'vacuum polarization', '진공에서 가상의 입자쌍이 전하를 가리는 현상.'], ['대통일 이론', 'grand unified theory', '세 가지 힘이 높은 에너지에서 하나라고 보는 이론.']],
  how: '왼쪽의 빨간 점은 글루온에 실려 퍼진 색전하, 짝지은 원은 가리는 쿼크 쌍이다. 주황색 원은 에너지 Q로 들여다볼 수 있는 거리다.' },
];

import { ceil, PI, TAU, sin, cos, sqrt, abs, hypot, min, max, clamp, range, lin, fx, sig, mod, exp, floor, log, pow, round, RNG, nm2rgb, css, tanh, sinh, random } from '../core/util.js';
const R = String.raw, SB = 5.670374e-8;
const RES = { ci: 2.1, lf: 334, cw: 4.18, lv: 2260, cs: 2.0 }; // kJ/(kg·K), kJ/kg
export const heatT = (q) => { const { ci, lf, cw, lv, cs } = RES; let a = 20 * ci; if (q < a) return [-20 + q / ci, 0, 0]; q -= a; if (q < lf) return [0, q / lf, 0]; q -= lf; a = 100 * cw; if (q < a) return [q / cw, 1, 0]; q -= a; if (q < lv) return [100, 1, q / lv]; return [100 + (q - lv) / cs, 1, 1]; };
export const planck = (l, T) => { const x = 0.0143877688 / (l * T); return x > 600 ? 0 : (3.7417719e-16 / l ** 5) / (exp(x) - 1); };
const kelvin = (T) => { const t = clamp(T, 1000, 40000) / 100; const r = t <= 66 ? 255 : 329.7 * (t - 60) ** -0.1332, g = t <= 66 ? 99.47 * log(t) - 161.12 : 288.12 * (t - 60) ** -0.0755, b = t >= 66 ? 255 : t <= 19 ? 0 : 138.52 * log(t - 10) - 305.04; return [r, g, b].map((v) => clamp(round(v), 0, 255)); };
const RG = 8.314462, GM = 5 / 3;
export function cycle(k, Th, Tc, r) { const V1 = 0.005, P = [], leg = (n, V0, Vf, T, kind) => { const L = []; for (let i = 0; i <= 40; i++) { const u = i / 40, V = V0 + (Vf - V0) * u, t = T(u, V); L.push([V, (RG * t) / V, t]); } P.push({ n, kind, L }); }; const g = GM - 1; if (k === 'c') { const V2 = V1 * r, V3 = V2 * (Th / Tc) ** (1 / g), V4 = V1 * (Th / Tc) ** (1 / g); leg('등온 팽창', V1, V2, () => Th, 'h'); leg('단열 팽창', V2, V3, (u, V) => Th * (V2 / V) ** g, 'a'); leg('등온 압축', V3, V4, () => Tc, 'c'); leg('단열 압축', V4, V1, (u, V) => Tc * (V4 / V) ** g, 'a'); } else { const V2 = V1 * r, Ta = Tc * r ** g, Tb = Th / r ** g; leg('등적 가열', V1, V1, (u) => Ta + (Th - Ta) * u, 'h'); leg('단열 팽창', V1, V2, (u, V) => Th * (V1 / V) ** g, 'a'); leg('등적 냉각', V2, V2, (u) => Tb + (Tc - Tb) * u, 'c'); leg('단열 압축', V2, V1, (u, V) => Tc * (V2 / V) ** g, 'a'); } let S = 0, W = 0, Qh = 0, Qc = 0; for (const l of P) { for (let i = 0; i < l.L.length; i++) { if (i) { const a = l.L[i - 1], b = l.L[i]; S += RG * (1.5 * log(b[2] / a[2]) + log(b[0] / a[0])); } l.L[i][3] = S; } const a = l.L[0], b = l.L[40], dU = 1.5 * RG * (b[2] - a[2]), w = l.kind === 'a' ? -dU : abs(b[0] - a[0]) < 1e-12 ? 0 : RG * a[2] * log(b[0] / a[0]), q = dU + w; W += w; if (q > 1e-9) Qh += q; else Qc -= q; } return { P, W, Qh, Qc, ok: W > 0 }; }
export const Tc2 = 2 / log(1 + sqrt(2));
export const onsager = (T) => (T >= Tc2 ? 0 : (1 - sinh(2 / T) ** -4) ** 0.125);
export class Ising { constructor(L, T, H, seed, up) { this.L = L; this.g = new RNG(seed); this.s = new Int8Array(L * L); for (let i = 0; i < L * L; i++) this.s[i] = up ? 1 : this.g.u() < 0.5 ? 1 : -1; this.set(T, H); } set(T, H) { this.T = T; this.H = H; this.p = new Float64Array(20); for (let e = -4; e <= 4; e += 2) for (const s of [-1, 1]) this.p[(e + 4) + (s > 0 ? 1 : 0)] = exp(-(2 * s * (e + H)) / T); } sweep() { const { L, s, p, g } = this, n = L * L; for (let c = 0; c < 2; c++) for (let y = 0; y < L; y++) { const yu = ((y + 1) % L) * L, yd = ((y + L - 1) % L) * L, y0 = y * L; for (let x = (y + c) % 2; x < L; x += 2) { const i = y0 + x, h = s[yu + x] + s[yd + x] + s[y0 + ((x + 1) % L)] + s[y0 + ((x + L - 1) % L)], q = p[h + 4 + (s[i] > 0 ? 1 : 0)]; if (q >= 1 || g.u() < q) s[i] = -s[i]; } } } stat() { const { L, s, H } = this; let m = 0, e = 0; for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) { const v = s[y * L + x]; m += v; e -= v * (s[y * L + ((x + 1) % L)] + s[((y + 1) % L) * L + x]) + H * v; } return { m: m / L / L, e: e / L / L }; } }
export default [
{ id: 'heating-curve', t: '비열과 상태 변화', en: 'heating curve', lv: 1, ib: ['B.1'],
  s: '얼음을 일정한 세기로 가열할 때 온도가 오르다가 멈추는 구간이 생기는 이유를 열의 쓰임으로 구분한다.',
  sim: { ar: [1.04, 0.52], re: ['m', 'P'], p: { m: ['물질의 양(얼음→물)', 'kg', 0.1, 1, 0.1, 0.2], P: ['가열기의 일률', 'W', 100, 1000, 50, 400] },
    init: (p) => { const Q = 20 * RES.ci + RES.lf + 100 * RES.cw + RES.lv + 20 * RES.cs; return { Q, T: (Q * p.m * 1000) / p.P, q: 0 }; }, step(s, p, dt, api) { s.q += (dt / 22) * s.Q; if (s.q >= s.Q) { s.q = s.Q; api.stop(); } },
    draw(g, s, p) {
      const [A, B] = g.split(0.4), [T, a, b] = heatT(s.q), cx = A.x + A.w / 2, w = min(A.w * 0.5, 170), h = A.h * 0.74, y1 = A.y + A.h - 26, lv = (1 - b) * h * 0.62; g.pl([[cx - w / 2, y1 - h], [cx - w / 2, y1], [cx + w / 2, y1], [cx + w / 2, y1 - h]], 'ink', 3); if (a > 0 && lv > 1) g.re(cx - w / 2 + 2, y1 - lv, w - 4, lv - 1, 's1/40'); const r = new RNG(5); if (a < 1) for (let i = 0; i < 12; i++) { const z = 25 * sqrt(1 - a) + 4, x = cx - w / 2 + 14 + r.u() * (w - 44), y = a > 0 ? y1 - lv + r.u() * 18 - 8 : y1 - 26 - r.u() * h * 0.36; if (i < 12 * (1 - a * 0.7)) { g.c.save(); g.c.translate(x + 10, y + 8); g.c.rotate(r.u() * 1.2 - 0.6); g.re(-z / 2, -z / 2, z, z, 's1/75', 'stage', 1.5, 4); g.c.restore(); } else r.u(); } if (T >= 100 && b < 1) for (let i = 0; i < 16; i++) { const x = cx - w / 2 + 10 + ((i * 37) % (w - 20)), y = y1 - mod(s.t * 60 + i * 29, max(4, lv)); g.ci(x, y, 3 + (i % 3), null, 's1', 1.3); } if (b > 0) for (let i = 0; i < 26 * b + 4; i++) { const x = cx - w / 2 + 8 + ((i * 53) % (w - 16)), y = y1 - h * 1.12 + mod(i * 31 - s.t * 26, h * 0.62 + 16); g.ci(x, y, 2.4, 's5/70'); } const fl = 6 + 2 * sin(s.t * 13); for (let i = -2; i <= 2; i++) g.pl([[cx + i * 17 - 5, y1 + 22], [cx + i * 17, y1 + 14 - fl], [cx + i * 17 + 5, y1 + 22]], null, 0, { fill: 's2', close: true });
      const tm = s.T > 600 ? 60 : 1, V = g.plot(B, { x: [0, s.T / tm], y: [-28, 128], yt: [[-20], [0], [50], [100]], xl: tm > 1 ? '가열 시간 (분)' : '가열 시간 (s)', yl: '온도 (°C)' }), P = lin(0, s.Q, 400).map((q) => [((q / s.Q) * s.T) / tm, heatT(q)[0]]); V.cv(P, 's2/35', 2); V.cv(P.slice(0, max(2, floor((s.q / s.Q) * 400))), 's2', 3); V.dot(((s.q / s.Q) * s.T) / tm, T, 's2', 5);
    },
    read(s, p) { const [T, a, b] = heatT(s.q), st = a === 0 ? '얼음' : a < 1 ? '얼음과 물' : b === 0 ? '물' : b < 1 ? '물과 수증기' : '수증기'; return [['온도', fx(T, 1) + ' °C'], ['상태', st], ['공급한 열', fx(s.q * p.m, 0) + ' kJ'], ['지금 열의 쓰임', (a > 0 && a < 1) || (b > 0 && b < 1) ? '상태 변화(잠열)' : '온도 상승']]; } },
  q: [['얼음이 녹는 동안 계속 가열하는데 온도가 오르지 않는 이유는 무엇인가?', '공급한 열이 입자의 평균 운동 에너지가 아니라 입자 사이의 결합을 느슨하게 하는 데 쓰이기 때문이다.'], ['그래프에서 물이 끓는 구간이 얼음이 녹는 구간보다 훨씬 긴 이유는 무엇인가?', '물의 기화열(2260 kJ/kg)이 융해열(334 kJ/kg)의 약 7배이기 때문이다. 입자를 완전히 떼어 놓는 데 더 많은 에너지가 든다.']],
  x: R`## 직관
열을 주면 온도가 오르거나 상태가 바뀐다. 한 번에 한 가지씩 일어나므로 그래프가 기울어진 구간과 평평한 구간으로 나뉜다.
## 온도가 변할 때
$$Q=mc\Delta T$$
비열 $c$는 1 kg의 온도를 1 °C 올리는 데 필요한 열이다. 비열이 클수록 천천히 뜨거워지고 천천히 식는다. 물의 비열은 얼음이나 수증기의 약 2배여서 물 구간의 기울기가 가장 완만하다.
## 상태가 변할 때
$$Q=mL$$
잠열 $L$은 1 kg의 상태를 바꾸는 데 필요한 열이다. 상태가 변하는 동안 온도는 일정하다.
## 열평형
온도가 다른 두 물체가 접촉하면 온도가 같아질 때까지 뜨거운 쪽에서 차가운 쪽으로 열이 이동한다. 외부로 새지 않으면 잃은 열과 얻은 열이 같다.`,
  lim: '열이 밖으로 새지 않고 1기압이며, 비열이 온도와 무관하다고 가정했다. 압력이 달라지면 끓는점이 변한다. 온도가 입자의 운동과 어떻게 연결되는지는 기체 분자 모형에서 다룬다.', next: ['gas-law', 'md-states'],
  terms: [['비열', 'specific heat capacity', '물질 1 kg의 온도를 1 K 올리는 데 필요한 에너지.'], ['잠열', 'latent heat', '온도 변화 없이 상태를 바꾸는 데 드는 1 kg당 에너지.'], ['내부 에너지', 'internal energy', '입자들의 무작위 운동 에너지와 상호 위치 에너지의 합.'], ['열평형', 'thermal equilibrium', '접촉한 물체들의 온도가 같아 알짜 열 이동이 없는 상태.']],
  how: '비열과 잠열은 1기압의 대표값(얼음 2.1, 물 4.18, 수증기 2.0 kJ/(kg·K), 융해열 334, 기화열 2260 kJ/kg)이다. 화면은 전체 과정을 22초로 압축한다.' },

{ id: 'gas-law', t: '기체 분자 운동과 이상기체', en: 'kinetic theory of gases', lv: 2, ib: ['B.3'],
  s: '벽에 부딪히는 입자의 충격량으로 압력을 직접 측정해 이상기체 법칙과 비교하고, 입자가 커지면 얼마나 벗어나는지 확인한다.',
  sim: { ar: [1.16, 0.58], re: ['N'], p: { V: ['부피', '', 0.4, 1, 0.01, 1, { d: 2 }], T: ['온도', 'K', 100, 900, 10, 300], N: ['입자 수', '', 20, 240, 10, 120], d: ['입자의 크기', '', 0, 4, 0.5, 1] }, pre: [['등온 압축', { V: 0.5, T: 300 }], ['등적 가열', { V: 1, T: 600 }], ['실제 기체 효과', { N: 240, V: 0.4, d: 4 }]],
    kT: (T) => 0.12 * (T / 300), init(p) { const g = new RNG(11 + p.N), k = sqrt(this.kT(p.T)), P = range(p.N, () => [g.u() * p.V, g.u(), g.n() * k, g.n() * k]); let sx = 0, sy = 0; P.forEach((q) => { sx += q[2]; sy += q[3]; }); P.forEach((q) => { q[2] -= sx / p.N; q[3] -= sy / p.N; }); const s = { P, V: p.V, imp: 0, tm: 0, pr: null, H: new Float64Array(24), hn: 0 }; this.fix(s, p); return s; },
    fix(s, p) { const e = s.P.reduce((a, q) => a + q[2] ** 2 + q[3] ** 2, 0) / 2 / s.P.length, k = sqrt(this.kT(p.T) / e); s.P.forEach((q) => { q[2] *= k; q[3] *= k; }); s.H.fill(0); s.hn = 0; s.imp = s.tm = 0; s.pr = null; }, on(s, p, k) { if (k === 'V') { const f = p.V / s.V; s.P.forEach((q) => (q[0] *= f)); s.V = p.V; } if (k !== 'N' && s.P) this.fix(s, p); },
    step(s, p, dt) { const D = p.d * 0.008, r = D / 2, n = max(3, ceil(3.5 * sqrt(p.T / 300))), h = dt / n, L = s.V, P = s.P; for (let u = 0; u < n; u++) { for (const q of P) { q[0] += q[2] * h; q[1] += q[3] * h; if (q[0] < r && q[2] < 0) { s.imp -= 2 * q[2]; q[2] = -q[2]; } else if (q[0] > L - r && q[2] > 0) { s.imp += 2 * q[2]; q[2] = -q[2]; } if (q[1] < r && q[3] < 0) { s.imp -= 2 * q[3]; q[3] = -q[3]; } else if (q[1] > 1 - r && q[3] > 0) { s.imp += 2 * q[3]; q[3] = -q[3]; } } if (D > 0) for (let i = 0; i < P.length; i++) { const a = P[i]; for (let j = i + 1; j < P.length; j++) { const b = P[j], x = b[0] - a[0]; if (x > D || x < -D) continue; const y = b[1] - a[1], q = x * x + y * y; if (q >= D * D || q === 0) continue; const wx = b[2] - a[2], wy = b[3] - a[3], vn = wx * x + wy * y; if (vn >= 0) continue; const w2 = wx * wx + wy * wy, tc = (vn + sqrt(vn * vn + w2 * (D * D - q))) / w2; if (tc > 1.5 * h) { const m = vn / q; a[2] += m * x; a[3] += m * y; b[2] -= m * x; b[3] -= m * y; continue; } a[0] -= a[2] * tc; a[1] -= a[3] * tc; b[0] -= b[2] * tc; b[1] -= b[3] * tc; const cx = b[0] - a[0], cy = b[1] - a[1], m = (wx * cx + wy * cy) / (D * D); a[2] += m * cx; a[3] += m * cy; b[2] -= m * cx; b[3] -= m * cy; a[0] += a[2] * tc; a[1] += a[3] * tc; b[0] += b[2] * tc; b[1] += b[3] * tc; } } } s.tm += dt; if (s.tm > 14) { s.imp *= 0.5; s.tm *= 0.5; } s.pr = s.imp / s.tm / (2 * L + 2); const vm = 4 * sqrt(this.kT(p.T)); s.k = (s.k || 0) + 1; if (s.k % 6 === 0) { for (const q of P) { const b = floor((hypot(q[2], q[3]) / vm) * 24); if (b < 24) s.H[b]++; } s.hn += P.length; } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.56, 0.44]) : g.cols(g.R, [0.54, 0.46]), S = min(A.w, A.h - 4), x0 = A.x + (A.w - S) / 2, y0 = A.y + (A.h - S) / 2 + 2, X = (v) => x0 + v * S, r = max(1.8, p.d * 0.004 * S), vm = 3.2 * sqrt(this.kT(900)); g.re(x0, y0, S, S, 'grid/70'); g.re(x0, y0, s.V * S, S, 'stage'); for (const q of s.P) { const v = clamp(hypot(q[2], q[3]) / vm, 0, 1); g.ci(X(q[0]), y0 + (1 - q[1]) * S, r, v < 0.33 ? 's1' : v < 0.6 ? 's3' : 's2'); } g.pl([[X(s.V), y0], [x0, y0], [x0, y0 + S], [X(s.V), y0 + S]], 'ink', 3); g.re(X(s.V), y0, 9, S, 'sub', 'ink', 1.5); g.ln(X(s.V) + 9, y0 + S / 2, min(X(s.V) + 60, x0 + S + 20), y0 + S / 2, 'sub', 6);
      const [P, Q] = g.nar ? g.cols(B, [1, 1], 10) : g.rows(B, [1, 1]), n0 = (120 * this.kT(300)) / 1, f = (V) => (p.N * this.kT(p.T)) / V / n0, W = g.plot(P, { x: [0.3, 1.05], y: [0, max(f(0.4) * 1.1, 1)], xl: '부피 V', yl: '압력 P / P_0' }); W.fn(f, 's1', 2); if (s.pr != null && s.tm > 0.4) W.dot(s.V, s.pr / n0, 's2', 6); const vx = 4 * sqrt(this.kT(p.T)), kT = this.kT(p.T), pd = (v) => (v / kT) * exp((-v * v) / 2 / kT), Z = g.plot(Q, { x: [0, vx], y: [0, 0.78 / sqrt(kT)], xl: '속력', yl: '입자의 비율', noy: true }), bw = vx / 24; if (s.hn) for (let i = 0; i < 24; i++) g.re(Z.X(i * bw) + 0.5, Z.Y(0), bw * Z.sx - 1, Z.Y(s.H[i] / s.hn / bw) - Z.Y(0), 's3/60'); Z.fn(pd, 'ink', 1.8);
    },
    read(s, p) { const n0 = 120 * this.kT(300), id = (p.N * this.kT(p.T)) / p.V, m = s.pr; return [['측정한 압력', m == null || s.tm < 0.4 ? '측정 중' : fx(m / n0, 2) + ' P_0'], ['NkT/V', fx(id / n0, 2) + ' P_0'], ['PV/(NkT)', m == null || s.tm < 0.4 ? '–' : fx(m / id, 2)], ['입자가 차지한 비율', fx(((p.N * PI * (p.d * 0.004) ** 2) / p.V) * 100, 1) + '%']]; } },
  q: [['온도를 그대로 두고 부피를 절반으로 줄이면 압력이 2배가 되는 이유를 입자로 설명하면?', '입자의 속력은 그대로지만 벽까지의 거리가 짧아져 단위 넓이에 부딪히는 횟수가 2배가 되기 때문이다.'], ['입자 크기를 최대로 키우고 압축하면 PV/(NkT)는 1보다 커지는가, 작아지는가?', '커진다. 입자가 움직일 수 있는 실제 공간이 줄어 더 자주 부딪힌다. 이 모형에는 인력이 없어 1보다 작아지지는 않는다.']],
  x: R`## 직관
기체의 압력은 수많은 입자가 벽을 때리는 평균 효과다. 더 많은 입자가, 더 좁은 곳에서, 더 빠르게 움직일수록 압력이 크다.
## 이상기체 법칙
$$PV=nRT=Nk_BT$$
온도 일정에서 $P\propto1/V$(보일), 압력 일정에서 $V\propto T$(샤를), 부피 일정에서 $P\propto T$(게이뤼삭)가 모두 들어 있다. 온도는 절대온도여야 한다.
## 유도
질량 $m$인 입자가 길이 $L$인 상자의 벽에 부딪히면 운동량이 $2mv_x$ 변하고, 다시 부딪힐 때까지 $2L/v_x$가 걸린다. 평균 힘은 $mv_x^2/L$이다. $N$개를 더하고 $\overline{v_x^2}=\frac13\overline{v^2}$을 쓰면
$$P=\frac13\rho\,\overline{v^2},\qquad \overline{E_k}=\frac32k_BT$$
를 얻는다. 온도는 입자의 평균 운동 에너지를 나타낸다. 단원자 이상기체의 내부 에너지는 $U=\frac32Nk_BT$이다.
## 2차원 화면
화면의 기체는 평면에서 움직이므로 $\overline{E_k}=k_BT$이고 속력 분포는 $f(v)\propto v\,e^{-mv^2/2k_BT}$다.`,
  lim: '이상기체는 입자의 크기와 상호 작용을 무시한다. 압력이 높거나 온도가 낮아 액화에 가까워지면 틀린다. 판데르발스 식은 크기와 인력을 근사적으로 보정한다. 인력이 있는 입자의 움직임은 [[md-states|분자 동역학]]에서 볼 수 있다.', next: ['boltzmann', 'heat-engine'],
  terms: [['이상기체', 'ideal gas', '입자의 크기와 상호 작용을 무시한 기체 모형.'], ['볼츠만 상수', 'Boltzmann constant', '온도와 에너지를 잇는 상수. $k_B=1.38\\times10^{-23}$ J/K'], ['몰', 'mole', '입자 $6.02214076\\times10^{23}$개를 묶은 단위.'], ['브라운 운동', 'Brownian motion', '작은 입자가 주변 분자의 불규칙한 충돌로 떠도는 운동.']],
  how: '탄성 충돌하는 원판의 운동을 계산하고, 벽이 받은 충격량을 둘레와 시간으로 나누어 압력을 구한다. $P_0$는 입자 120개, 300 K, 부피 1일 때의 이상기체 값이다. 측정값은 통계적으로 흔들린다.' },

{ id: 'heat-engine', t: '열기관과 열역학 법칙', en: 'heat engines', lv: 2, ib: ['B.4'],
  s: '순환 과정을 압력–부피와 온도–엔트로피 그래프에서 동시에 따라가며, 열의 일부가 반드시 버려져야 하는 이유를 확인한다.',
  sim: { ar: [1.18, 0.6], re: true, p: { k: ['순환 과정', { c: '카르노', o: '오토' }, 'c'], h: ['고온 T_h', 'K', 400, 900, 10, 600], c: ['저온 T_c', 'K', 250, 390, 10, 300], r: ['부피비', '', 1.4, 3.5, 0.1, 2], b: ['역방향(냉장고·열펌프)', false] },
    init: (p) => ({ C: cycle(p.k, p.h, p.c, p.r), u: 0 }), step(s, p, dt) { if (s.C.ok) s.u = mod(s.u + (p.b ? -1 : 1) * dt * 0.55, 4); },
    draw(g, s, p) {
      const C = s.C, all = C.P.flatMap((l) => l.L), [A, B] = g.nar ? g.rows(g.R, [0.55, 0.45]) : g.cols(g.R, [0.56, 0.44]), [D, E] = g.nar ? g.cols(B, [0.4, 0.6], 8) : g.rows(B, [0.42, 0.58]), Vm = max(...all.map((q) => q[0])) * 1000, Pm = max(...all.map((q) => q[1])) / 1000; if (!C.ok) { g.tx('이 조건에서는 압축 후 온도가 T_h보다 높아', g.W / 2, g.H * 0.4, 'ink', 14, 'center', 'middle', 600); g.tx('열기관으로 작동하지 않는다. T_h를 높이거나 부피비를 줄인다.', g.W / 2, g.H * 0.4 + 24, 'sub', 13, 'center'); return; }
      const V = g.plot(A, { x: [0, Vm * 1.08], y: [0, Pm * 1.1], xl: '부피 (L)', yl: '압력 (kPa)' }), S0 = min(...all.map((q) => q[3])), S1 = max(...all.map((q) => q[3])), T = g.plot(E, { x: [S0 - (S1 - S0) * 0.12, S1 + (S1 - S0) * 0.12], y: [200, max(...all.map((q) => q[2])) * 1.08], xl: '엔트로피 변화 (J/K)', yl: '온도 (K)' }); V.cl(() => g.pl(all.map((q) => [V.X(q[0] * 1000), V.Y(q[1] / 1000)]), null, 0, { fill: 's3/22', close: true })); T.cl(() => g.pl(all.map((q) => [T.X(q[3]), T.Y(q[2])]), null, 0, { fill: 's3/22', close: true })); const col = { h: 's8', c: 's1', a: 'sub' }; C.P.forEach((l) => { V.cv(l.L.map((q) => [q[0] * 1000, q[1] / 1000]), col[l.kind], 3); T.cv(l.L.map((q) => [q[3], q[2]]), col[l.kind], 3); });
      const i = min(3, floor(s.u)), f = (s.u - i) * 40, k = min(39, floor(f)), a = C.P[i].L[k], b = C.P[i].L[k + 1], z = a.map((v, j) => v + (b[j] - v) * (f - k)); V.dot(z[0] * 1000, z[1] / 1000, 'ink', 6); T.dot(z[3], z[2], 'ink', 6); g.tx(`넓이 = 한 일 ${fx(C.W, 0)} J`, V.b.x + V.b.w - 6, V.b.y + 10, 'ink', 12, 'right', 'middle', 600, true);
      const cx = D.x + D.w / 2, w = min(D.w * 0.52, 90), hh = D.h - 46, h = 14 + ((hh - 24) * z[0] * 1000) / Vm, yb = D.y + D.h - 24, tt = clamp((z[2] - 250) / 650, 0, 1), kd = C.P[i].kind; g.re(cx - w / 2, yb - h, w, h, `s8/${round(8 + tt * 55)}`); g.pl([[cx - w / 2, yb - hh], [cx - w / 2, yb], [cx + w / 2, yb], [cx + w / 2, yb - hh]], 'ink', 2.5); g.re(cx - w / 2 + 1, yb - h - 8, w - 2, 8, 'sub'); g.ln(cx, yb - h - 8, cx, yb - hh - 6, 'sub', 5); const nm = p.b ? { '등온 팽창': '등온 압축', '단열 팽창': '단열 압축', '등온 압축': '등온 팽창', '단열 압축': '단열 팽창', '등적 가열': '등적 방열', '등적 냉각': '등적 흡열' }[C.P[i].n] : C.P[i].n; g.tx(nm, cx, D.y + D.h - 6, 'ink', 12.5, 'center', 'middle', 700); if (kd !== 'a') { const inn = (kd === 'h') !== p.b, y = yb - h / 2, x = cx - w / 2; inn ? g.ar(x - 24, y, x - 2, y, col[kd], 4) : g.ar(x - 2, y, x - 24, y, col[kd], 4); g.tx('Q', x - 13, y - 13, 'ink', 12, 'center', 'middle', 700); }
    },
    read(s, p) { const C = s.C; if (!C.ok) return [['상태', '작동 불가', 'warn']]; return p.b ? [['저온에서 뽑은 열', fx(C.Qc, 0) + ' J'], ['넣어 준 일', fx(C.W, 0) + ' J'], ['냉장고 성능계수', fx(C.Qc / C.W, 2)], ['열펌프 성능계수', fx(C.Qh / C.W, 2)]] : [['흡수한 열 Q_h', fx(C.Qh, 0) + ' J'], ['버린 열 Q_c', fx(C.Qc, 0) + ' J'], ['열효율', fx((C.W / C.Qh) * 100, 1) + '%'], ['카르노 한계', fx((1 - p.c / p.h) * 100, 1) + '%']]; } },
  q: [['카르노 기관의 효율을 높이려면 부피비와 온도 중 무엇을 바꿔야 하는가?', '온도다. 부피비를 키우면 한 번에 하는 일은 늘지만 효율은 $1-T_c/T_h$로 변하지 않는다.'], ['같은 최고·최저 온도에서 오토 순환의 효율이 카르노보다 낮은 이유는 무엇인가?', '열을 최고 온도 한 곳에서만 받지 않고 더 낮은 온도에서도 받으며, 최저 온도보다 높은 온도에서도 버리기 때문이다. 온도–엔트로피 그래프에서 직사각형을 다 채우지 못한다.']],
  x: R`## 직관
뜨거운 곳에서 차가운 곳으로 흐르는 열의 일부를 일로 바꾸는 장치가 열기관이다. 물레방아가 물을 아래로 흘려보내야 돌듯이, 열기관도 열의 일부를 버려야 처음 상태로 돌아온다.
## 제1법칙
$$Q=\Delta U+W,\qquad W=\int P\,dV,\qquad \Delta U=\tfrac32nR\Delta T$$
한 순환에서는 $\Delta U=0$이므로 $W=Q_h-Q_c$이고, 압력–부피 그래프로 둘러싸인 넓이와 같다. 단열 과정에서는 $PV^{5/3}$이 일정하다(단원자).
## 제2법칙과 엔트로피
$$\Delta S=\frac{\Delta Q}{T},\qquad S=k_B\ln\Omega$$
고립계의 엔트로피는 줄지 않는다. 고온부가 잃은 엔트로피 $Q_h/T_h$보다 저온부가 얻은 $Q_c/T_c$가 작을 수 없으므로
$$\eta=1-\frac{Q_c}{Q_h}\le1-\frac{T_c}{T_h}$$
이다. 등호는 모든 과정이 가역인 카르노 기관에서 성립한다.
## 동등한 두 표현
- 클라우지우스: 일 없이 열이 저온에서 고온으로 옮겨 갈 수 없다.
- 켈빈: 한 열원에서 받은 열을 모두 일로 바꾸는 순환 기관은 없다.`,
  lim: '모든 과정을 무한히 천천히 진행하는 준정적 과정으로 가정해 출력(단위 시간당 일)은 0에 가깝다. 실제 기관은 마찰과 유한한 온도차 때문에 효율이 더 낮다. 엔트로피가 왜 늘어나는지는 입자의 배열 수로 설명해야 한다.', next: ['boltzmann'],
  terms: [['엔트로피', 'entropy', '계가 가질 수 있는 미시 상태 수의 로그에 비례하는 양.'], ['카르노 순환', 'Carnot cycle', '등온 과정 둘과 단열 과정 둘로 이루어진 가역 순환.'], ['단열 과정', 'adiabatic process', '열의 출입이 없는 과정.'], ['성능계수', 'coefficient of performance', '냉장고나 열펌프가 옮긴 열과 넣어 준 일의 비.']],
  how: '단원자 이상기체 1몰의 가역 순환을 해석식으로 계산한다. 최소 부피는 5 L로 두었다.' },

{ id: 'greenhouse', t: '온실효과와 에너지 균형', en: 'greenhouse effect', lv: 2, ib: ['B.2'],
  s: '지표와 대기 한 층의 복사 에너지 수지를 맞추어, 대기의 적외선 흡수가 지표 온도를 얼마나 올리는지 계산한다.',
  sim: { ar: [1.12, 0.56], p: { S: ['태양 상수', 'W/m²', 1000, 1800, 1, 1361], a: ['행성 알베도', '', 0, 0.7, 0.01, 0.3], e: ['대기의 적외선 방사율', '', 0, 1, 0.01, 0.78] }, pre: [['현재 지구', { S: 1361, a: 0.3, e: 0.78 }], ['대기 없음', { S: 1361, a: 0.3, e: 0 }], ['온실기체 증가', { S: 1361, a: 0.3, e: 0.84 }], ['얼음 행성', { S: 1361, a: 0.6, e: 0.78 }]],
    eq: (p) => ((p.S * (1 - p.a)) / 4 / SB / (1 - p.e / 2)) ** 0.25, init(p) { const T = this.eq(p); return { T, h: [[0, T]], yr: 0 }; }, step(s, p, dt) { const C = 2.1e8, y = dt * 1.6, n = 4; for (let i = 0; i < n; i++) s.T += (((p.S * (1 - p.a)) / 4 - (1 - p.e / 2) * SB * s.T ** 4) / C) * ((y / n) * 3.156e7); s.yr += y; s.h.push([s.yr, s.T]); if (s.h.length > 1500) s.h.shift(); },
    draw(g, s, p) {
      const [A, B] = g.split(0.62), F = SB * s.T ** 4, I = p.S / 4, y0 = A.y + 6, y1 = A.y + A.h * 0.44, y2 = A.y + A.h - 26, w = (q) => clamp(q / 22, 0, 26), X = (u) => A.x + A.w * u; g.re(A.x, y1 - 15, A.w, 30, `s1/${round(8 + p.e * 34)}`); g.tx('대기', A.x + 6, y1, 'ink', 12.5, 'left', 'middle', 700); const wb = clamp((s.T - 230) / 90, 0, 1); g.re(A.x, y2, A.w, 20, wb < 0.42 ? 's1/60' : wb < 0.72 ? 's6/60' : 's2/70'); g.tx(`지표 ${fx(s.T - 273.15, 1)} °C`, A.x + A.w / 2, y2 + 10, 'ink', 13, 'center', 'middle', 700);
      const fl = (x, a, b, q, c, n, sx = 0, off = 0) => { if (q < 1) return; const k = w(q); g.pl([[x - k / 2, a], [x + k / 2, a], [x + sx + k / 2, b], [x + sx - k / 2, b]], null, 0, { fill: c + '/70', close: true }); const d = b > a ? 1 : -1; g.pl([[x + sx - k / 2 - 5, b], [x + sx + k / 2 + 5, b], [x + sx, b + d * 11]], null, 0, { fill: c, close: true }); g.tx(fx(q, 0), x + sx / 2 + k / 2 + 5, (a + b) / 2 + off, 'ink', 12.5, 'left', 'middle', 700, true); }; fl(X(0.17), y0, y2 - 12, I * (1 - p.a), 's4'); fl(X(0.3), y1 - 18, y0 + 11, I * p.a, 's4', '', 10); fl(X(0.48), y2, y1 + 27, F, 's8'); fl(X(0.66), y1 - 15, y0 + 11, (1 - p.e) * F + (p.e / 2) * F, 's8'); fl(X(0.8), y1 + 15, y2 - 12, (p.e / 2) * F, 's2'); g.tx('흡수한 햇빛', X(0.17), y2 - 32, 'ink', 11, 'center', 'middle', 400, true); g.tx('반사', X(0.33), y0 + 3, 'ink', 11, 'left', 'middle', 400, true); g.tx('지표 복사', X(0.48), y2 - 20, 'ink', 11, 'center', 'middle', 400, true); g.tx('우주로 나감', X(0.7), y0 + 3, 'ink', 11, 'left', 'middle', 400, true); if (p.e > 0.02) g.tx('되돌아옴', X(0.8), y2 - 32, 'ink', 11, 'center', 'middle', 400, true);
      const T = s.h.map((q) => q[1] - 273.15), e = this.eq(p) - 273.15, x1 = max(30, s.yr), V = g.plot(B, { x: [max(0, x1 - 30), x1], y: [min(...T, e) - 4, max(...T, e) + 4], xl: '지난 시간 (년)', yl: '지표 평균 온도 (°C)' }); V.hl(e, 's3', '평형'); V.cv(s.h.map((q) => [q[0], q[1] - 273.15]), 's8', 2.5); V.dot(s.yr, s.T - 273.15, 's8', 5);
    },
    read(s, p) { const n = ((p.S * (1 - p.a)) / 4 / SB) ** 0.25; return [['현재 지표 온도', fx(s.T, 1) + ' K'], ['평형 온도', fx(this.eq(p), 1) + ' K'], ['대기가 없다면', fx(n, 1) + ' K'], ['온실효과', '+' + fx(this.eq(p) - n, 1) + ' K']]; } },
  q: [['방사율을 0.78에서 0.84로 올린 직후, 우주로 나가는 복사는 어떻게 변하는가?', '바로 줄어든다. 들어오는 양보다 적어지므로 지표가 데워지고, 다시 같은 양이 나갈 때까지 온도가 오른다. 최종적으로 나가는 양은 처음과 같다.'], ['빙하가 녹아 알베도가 줄면 온도 변화는 증폭되는가, 완화되는가?', '증폭된다. 더 많은 햇빛을 흡수해 더 따뜻해지고 얼음이 더 녹는 양의 되먹임이다.']],
  x: R`## 직관
지구는 햇빛으로 에너지를 받고 적외선으로 내보낸다. 대기는 햇빛은 대체로 통과시키지만 적외선은 많이 흡수해 절반을 지표로 되돌린다. 지표는 햇빛과 대기 복사를 함께 받으므로 더 따뜻해진다.
## 들어오는 에너지
지구가 가로막는 햇빛의 단면은 $\pi R^2$이고 표면은 $4\pi R^2$이므로 평균은 $S/4$이다. 알베도 $\alpha$만큼 반사하고 남은 $\dfrac{S(1-\alpha)}{4}\approx238$ W/m²를 흡수한다.
## 한 층 대기 모형의 유도
방사율 $\varepsilon$인 물체는 $\varepsilon\sigma T^4$을 내보내고, 같은 비율 $\varepsilon$만큼 흡수한다(키르히호프 법칙).
- 대기: $\varepsilon\sigma T_s^4=2\varepsilon\sigma T_a^4$
- 지표: $\dfrac{S(1-\alpha)}{4}+\varepsilon\sigma T_a^4=\sigma T_s^4$
$T_a$를 소거하면
$$T_s=\left[\frac{S(1-\alpha)}{4\sigma(1-\varepsilon/2)}\right]^{1/4}$$
이다. $\varepsilon=0$이면 약 255 K, $\varepsilon=0.78$이면 약 288 K다.
## 온실기체
CO₂, H₂O, CH₄, N₂O 분자는 진동 에너지 준위의 차이가 적외선 광자의 에너지와 맞아 흡수가 일어난다. N₂와 O₂는 진동해도 전기 쌍극자가 변하지 않아 적외선을 거의 흡수하지 않는다. 인간 활동에 의한 온실기체 증가가 이 효과를 강화한다.`,
  lim: '대기를 온도가 균일한 한 층으로, 지구를 한 점으로 단순화했다. 실제 대기는 파장마다 투과율이 다르고 대류와 증발이 열을 옮기며 구름 되먹임이 있다. 방사율 0.78은 관측 온도에 맞춘 유효 값이므로 정량적 기후 예측에 쓸 수 없다.', next: ['blackbody'],
  terms: [['알베도', 'albedo', '입사한 복사 가운데 반사·산란되는 비율.'], ['방사율', 'emissivity', '같은 온도의 흑체와 비교한 복사 세기의 비.'], ['태양 상수', 'solar constant', '지구 궤도에서 햇빛에 수직인 단위 넓이가 받는 일률. 약 1361 W/m²'], ['양의 되먹임', 'positive feedback', '처음 변화를 더 크게 만드는 과정.']],
  how: '지표의 열용량을 깊이 약 50 m의 물층에 해당하는 $2.1\\times10^8$ J/(m²·K)로 두고 시간에 따라 적분한다.' },

{ id: 'blackbody', t: '흑체복사', en: 'black-body radiation', lv: 2, ib: ['B.1', 'E.5'],
  s: '온도에 따라 복사 스펙트럼의 봉우리와 넓이가 어떻게 변하는지 보고, 고전 이론이 짧은 파장에서 실패하는 모습을 비교한다.',
  sim: { still: true, ar: [0.92, 0.56], p: { T: ['온도', 'K', 1500, 12000, 50, 5772], r: ['고전 이론(레일리–진스) 비교', false], n: ['기준 온도 곡선 표시', true] }, pre: [['백열전구 2700 K', { T: 2700 }], ['태양 5772 K', { T: 5772 }], ['시리우스 9900 K', { T: 9900 }]],
    init: () => ({}), draw(g, s, p) { const T = p.T, lm = 2897.77 / T, x1 = clamp(lm * 5, 1.6, 3), k = 1e-12, M = max(planck(lm * 1e-6, T) * k, p.n ? 0 : 0) * 1.12, V = g.plot(g.R, { x: [0, x1], y: [0, M], xl: '파장 (μm)', yl: '분광 복사 (kW/(m²·nm))' }); for (let l = 380; l < 750; l += 5) if (l / 1000 < x1) g.re(V.X(l / 1000), V.b.y, 5e-3 * V.sx + 0.6, V.b.h, css(nm2rgb(l), 0.2)); if (p.n) for (const t of [3000, 4000, 5000, 6000, 8000]) if (abs(t - T) > 200) { V.fn((l) => (l < 0.02 ? 0 : planck(l * 1e-6, t) * k), 'sub/70', 1.2); const y = planck((2897.77 / t) * 1e-6, t) * k; if (y < M * 0.95 && y > M * 0.06) V.tx(`${t} K`, 2897.77 / t, y, 'sub', 11, 'left', 'bottom', 400, true); } V.area((l) => (l < 0.02 ? 0 : planck(l * 1e-6, T) * k), 's2/18', 0.02, x1); V.fn((l) => (l < 0.02 ? 0 : planck(l * 1e-6, T) * k), 's2', 3); if (p.r) V.fn((l) => (l < 0.02 ? 1e9 : ((2 * PI * 2.99792458e8 * 1.380649e-23 * T) / (l * 1e-6) ** 4) * k), 's7', 2, [6, 4]); V.vl(lm, 'ink', `λ_{max} ${fx(lm * 1000, 0)} nm`); const c = kelvin(T), z = 46, X = V.b.x + V.b.w - z - 6, Y = V.b.y + (p.r ? 34 : 24); g.ci(X + z / 2, Y + z / 2, z / 2, css(c), 'ink', 1.2); g.tx('겉보기 색', X + z / 2, Y + z + 11, 'ink', 11.5, 'center', 'middle', 400, true); if (p.r) g.leg([['플랑크', 's2'], ['레일리–진스', 's7', 1]], V.b.x + V.b.w, V.b.y + 8, 'right'); },
    read(s, p) { let v = 0; for (let l = 380; l < 750; l += 5) v += planck((l + 2.5) * 1e-9, p.T) * 5e-9; const m = SB * p.T ** 4; return [['가장 센 파장', fx(2897.77 / p.T * 1000, 0) + ' nm'], ['1 m²의 전체 복사', sig(m / 1e6, 3) + ' MW'], ['가시광선 비율', fx((v / m) * 100, 1) + '%'], ['태양(5772 K) 대비', fx((p.T / 5772) ** 4, 2) + '배']]; } },
  q: [['온도를 2배로 하면 전체 복사는 몇 배가 되는가?', '16배다. 슈테판–볼츠만 법칙에서 온도의 네제곱에 비례한다.'], ['고전 이론은 긴 파장과 짧은 파장 중 어디에서 맞는가?', '긴 파장에서 맞는다. $hc/\\lambda\\ll k_BT$이면 에너지의 양자화가 드러나지 않는다. 짧은 파장에서는 무한대로 발산하며, 이를 자외선 파탄이라 한다.']],
  x: R`## 직관
달군 쇠는 붉게, 더 뜨거우면 노랗고 희게 빛난다. 재질과 무관하게 온도만으로 정해지는 이 빛이 흑체복사다.
## 두 법칙
$$\lambda_\text{max}T=2.90\times10^{-3}\ \text{m·K},\qquad \frac{L}{A}=\sigma T^4$$
별의 색에서 표면 온도를, 온도와 광도에서 반지름을 알 수 있다. 거리 $d$에서의 겉보기 밝기는 $b=\dfrac{L}{4\pi d^2}$이다.
## 플랑크의 식
$$M(\lambda,T)=\frac{2\pi hc^2}{\lambda^5}\,\frac{1}{e^{hc/\lambda k_BT}-1}$$
## 왜 양자가 필요한가
고전적으로 상자 속 전자기파의 모든 진동 모드는 평균 에너지 $k_BT$를 갖는다. 짧은 파장일수록 모드가 많으므로 전체 에너지가 무한해진다. 플랑크는 진동자의 에너지가 $hf$의 정수배만 가능하다고 두었다. 그러면 평균 에너지는
$$\bar E=\frac{\sum nhf\,e^{-nhf/k_BT}}{\sum e^{-nhf/k_BT}}=\frac{hf}{e^{hf/k_BT}-1}$$
이 되어, $hf\gg k_BT$인 모드는 사실상 얼어붙는다. 두 법칙은 이 식을 미분하고 적분하면 나온다.`,
  lim: '모든 파장을 완전히 흡수하는 이상적인 물체이며 열평형 상태라고 가정했다. 실제 물체는 파장마다 방사율이 다르고, 별빛에는 별의 대기가 만드는 흡수선이 있다.', next: ['photoelectric', 'boltzmann', 'friedmann'],
  terms: [['흑체', 'black body', '모든 파장의 복사를 완전히 흡수하는 이상적인 물체.'], ['빈의 변위 법칙', 'Wien’s displacement law', '가장 센 복사의 파장이 절대온도에 반비례한다는 법칙.'], ['광도', 'luminosity', '별이 단위 시간에 내보내는 전체 에너지.'], ['자외선 파탄', 'ultraviolet catastrophe', '고전 이론이 짧은 파장에서 무한한 복사를 예측하는 문제.']],
  how: '플랑크 식의 값을 그대로 그리고 가시광선(380–750 nm) 비율은 수치 적분한다. 겉보기 색은 색온도의 근사식이다.' },

{ id: 'boltzmann', t: '볼츠만 분포와 엔트로피', en: 'Boltzmann distribution', lv: 3, ib: [],
  s: '에너지 양자를 아무 규칙 없이 주고받게만 해도 지수 분포가 나타나는 것을 보고, 온도와 엔트로피의 통계적 의미를 확인한다.',
  sim: { ar: [1.16, 0.56], re: ['q', 'i'], p: { q: ['입자당 평균 양자 수', '', 1, 8, 1, 3], i: ['처음 상태', { e: '모두 똑같이', o: '한 곳에 몰아서' }, 'e'], v: ['초당 교환 횟수', '', 1, 40, 1, 8, { fmt: (v) => `${v}×900` }] }, M: 30,
    init(p) { const n = 900, a = new Int32Array(n); if (p.i === 'e') a.fill(p.q); else for (let i = 0; i < 90; i++) a[405 + i] = p.q * 10; return { a, g: new RNG(3), S: [], F: new Float32Array(n), tk: 0 }; }, step(s, p, dt) { const n = 900, k = p.v * 900 * dt; s.tk += k; while (s.tk > 1) { s.tk--; const i = s.g.i(n), j = s.g.i(n); if (s.a[i] > 0) { s.a[i]--; s.a[j]++; } } s.c = (s.c || 0) + 1; if (s.c % 4 === 1) { s.S.push([s.t, this.ent(s)]); if (s.S.length > 500) s.S.shift(); } },
    ent(s) { const h = {}; for (const v of s.a) h[v] = (h[v] || 0) + 1; let e = 0; for (const k in h) { const p = h[k] / 900; e -= p * log(p); } return e; },
    draw(g, s, p) { const [A, B] = g.nar ? g.rows(g.R, [0.46, 0.54]) : g.cols(g.R, [0.46, 0.54]), z = min(A.w, A.h), r = { x: A.x + (A.w - z) / 2, y: A.y, w: z, h: z }; for (let i = 0; i < 900; i++) s.F[i] = s.a[i]; g.field(s.F, 30, 30, r, { map: 'hot', lo: 0, hi: p.q * 4, smooth: false }); g.re(r.x, r.y, z, z, null, 'line', 1); const [P, Q] = g.nar ? g.cols(B, [0.6, 0.4], 6) : g.rows(B, [0.6, 0.4]), nx = max(10, p.q * 5), h = new Float64Array(nx + 1); for (const v of s.a) if (v <= nx) h[v]++; const x = p.q / (1 + p.q), V = g.plot(P, { x: [-0.5, nx + 0.5], y: [0, 1.18 / (1 + p.q) + 0.02], xl: '가진 양자 수 n', yl: '입자의 비율' }), w = max(1, V.sx * 0.72); for (let i = 0; i <= nx; i++) g.re(V.X(i) - w / 2, V.Y(0), w, V.Y(min(h[i] / 900, V.y1)) - V.Y(0), 's2'); V.cv(range(nx + 1, (i) => [i, (1 - x) * x ** i]), 'ink', 2, [5, 3]); const Sm = (1 + p.q) * log(1 + p.q) - p.q * log(p.q), t1 = max(6, s.t), W = g.plot(Q, { x: [max(0, t1 - 30), t1], y: [0, Sm * 1.15], xl: '시간 (s)', yl: '분포의 S/(Nk_B)' }); W.hl(Sm, 's3', '최댓값'); W.cv(s.S, 's2', 2.2); },
    read(s, p) { const Sm = (1 + p.q) * log(1 + p.q) - p.q * log(p.q); return [['온도 k_BT/ε', fx(1 / log(1 + 1 / p.q), 2)], ['현재 S/(Nk_B)', fx(this.ent(s), 3)], ['평형 S/(Nk_B)', fx(Sm, 3)], ['전체 양자 수(보존)', String(p.q * 900)]]; } },
  q: [['평형에 도달한 뒤 가장 많은 입자가 가진 에너지는 평균값인가?', '아니다. 0이 가장 많다. 분포는 $n$이 커질수록 일정한 비율로 줄어든다.'], ['‘한 곳에 몰아서’ 시작한 상태로 저절로 돌아갈 수 있는가?', '교환 규칙은 되돌아가는 것을 금지하지 않는다. 다만 그런 배열의 수가 전체에 비해 상상할 수 없이 적어 사실상 관찰되지 않는다. 이것이 제2법칙의 통계적 의미다.']],
  x: R`## 직관
돈을 무작위로 1원씩 주고받게 하면 모두 비슷해질 것 같지만, 실제로는 가난한 쪽이 많고 부유한 쪽이 드문 지수 분포가 된다. 그런 배열의 수가 압도적으로 많기 때문이다.
## 미시 상태의 수
고립계의 기본 가정은 ‘가능한 미시 상태는 모두 같은 확률’이다. 양자 $Q$개를 입자 $N$개에 나누는 방법은
$$\Omega=\binom{Q+N-1}{Q},\qquad S=k_B\ln\Omega$$
이다. $\bar n=Q/N$이고 $N$이 크면 스털링 근사로 $\dfrac{S}{Nk_B}=(1+\bar n)\ln(1+\bar n)-\bar n\ln\bar n$이다.
## 볼츠만 인자의 유도
입자 하나가 에너지 $E$를 가지면 나머지(열저장고)의 상태 수는 $\Omega_R(U-E)$이다.
$$P(E)\propto e^{S_R(U-E)/k_B}\approx e^{S_R(U)/k_B}\,e^{-E/k_BT},\qquad \frac1T\equiv\frac{\partial S}{\partial U}$$
온도는 에너지를 조금 받을 때 엔트로피가 얼마나 늘어나는지의 역수다. 두 계가 접촉하면 전체 엔트로피가 늘어나는 방향, 곧 $T$가 큰 쪽에서 작은 쪽으로 에너지가 흐른다.
## 분배 함수
$$Z=\sum_ie^{-E_i/k_BT},\qquad \langle E\rangle=-\frac{\partial\ln Z}{\partial\beta},\qquad F=-k_BT\ln Z$$
이 모형에서는 $Z=\dfrac{1}{1-e^{-\varepsilon/k_BT}}$이므로 $\dfrac{k_BT}{\varepsilon}=\dfrac{1}{\ln(1+1/\bar n)}$이다.`,
  lim: '입자가 서로 구별되고 상호 작용이 약하다고 가정했다(아인슈타인 고체). 동일한 입자가 같은 상태를 차지할 수 있을 만큼 밀집하면 보스–아인슈타인 또는 페르미–디랙 분포를 써야 한다. 상호 작용이 강하면 상전이가 나타난다.', next: ['ising'],
  terms: [['미시 상태', 'microstate', '모든 입자의 상태를 낱낱이 지정한 배열.'], ['볼츠만 인자', 'Boltzmann factor', '에너지 $E$인 상태의 상대적 확률 $e^{-E/k_BT}$.'], ['분배 함수', 'partition function', '모든 상태의 볼츠만 인자를 더한 값. 열역학 양이 모두 여기서 나온다.'], ['바른틀 앙상블', 'canonical ensemble', '온도가 정해진 열저장고와 에너지를 교환하는 계의 통계적 모임.']],
  how: '입자 900개 가운데 무작위로 고른 하나가 다른 하나에게 양자 1개를 준다. 이 규칙은 모든 미시 상태를 같은 확률로 방문한다. 화면의 엔트로피는 분포로부터 $-\\sum p\\ln p$로 계산한 값이다.' },

{ id: 'ising', t: '이징 모형과 재규격화', en: 'Ising model and renormalization', lv: 4, ib: [],
  s: '이웃끼리 나란해지려는 단순한 규칙에서 임계 온도가 나타나는 것을 보고, 확대·축소해도 같은 모습인 임계점의 척도 불변성을 확인한다.',
  sim: { ar: [1.16, 0.56], p: { T: ['온도 k_BT/J', '', 1, 4, 0.01, 2.27], H: ['외부 자기장 H/J', '', -0.5, 0.5, 0.01, 0], b: ['블록 스핀 크기', { 1: '원래 격자', 2: '2×2', 4: '4×4', 8: '8×8' }, '1'] }, pre: [['질서', { T: 1.7, H: 0 }], ['임계점', { T: 2.27, H: 0 }], ['무질서', { T: 3.4, H: 0 }]], acts: { '무작위로 섞기': (s, p) => { s.I = new Ising(128, p.T, p.H, Date.now() % 1e6, false); s.h = []; }, '모두 위로': (s, p) => { s.I = new Ising(128, p.T, p.H, Date.now() % 1e6, true); s.h = []; } },
    init: (p) => ({ I: new Ising(128, p.T, p.H, 21, false), h: [], F: new Float32Array(128 * 128) }), on(s, p) { if (s.I) { s.I.set(p.T, p.H); s.h = []; } }, step(s) { for (let i = 0; i < 4; i++) s.I.sweep(); s.st = s.I.stat(); s.h.push([abs(s.st.m), s.st.e]); if (s.h.length > 300) s.h.shift(); },
    draw(g, s, p) { const [A, B] = g.split(0.64), z = min(A.w, A.h), r = { x: A.x + (A.w - z) / 2, y: A.y, w: z, h: z }, b = +p.b, n = 128 / b, S = s.I.s, F = s.F; for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) { let t = 0; for (let j = 0; j < b; j++) for (let i = 0; i < b; i++) t += S[(y * b + j) * 128 + x * b + i]; F[y * n + x] = t > 0 ? 1 : t < 0 ? 0 : S[y * b * 128 + x * b] > 0 ? 1 : 0; } g.field(F, n, n, r, { map: 'seq', lo: -0.12, hi: 1.25, smooth: false }); g.re(r.x, r.y, z, z, null, 'line', 1); const V = g.plot(B, { x: [1, 4], y: [0, 1.08], xl: '온도 k_BT/J', yl: '자발 자화 |m|' }); V.vl(Tc2, 's4', 'T_c', [4, 4], false); V.fn((T) => onsager(T), 's1', 2.2, null, 1, Tc2); g.ln(V.X(Tc2), V.Y(0), V.X(4), V.Y(0), 's1', 2.2); if (s.h.length) { const m = s.h.reduce((a, q) => a + q[0], 0) / s.h.length; V.dot(p.T, m, 's2', 6); } g.leg([['정확한 해(H = 0)', 's1'], ['측정 평균', 's2']], V.b.x + V.b.w, V.b.y + 8, 'right'); },
    read(s, p) { const n = s.h.length || 1, m = s.h.reduce((a, q) => a + q[0], 0) / n, e = s.h.reduce((a, q) => a + q[1], 0) / n; return [['평균 자화 |m|', fx(m, 3)], ['스핀당 에너지', fx(e, 3) + ' J'], ['온사거의 정확한 값', fx(onsager(p.T), 3)], ['T/T_c', fx(p.T / Tc2, 3)]]; } },
  q: [['임계점에서 블록 크기를 2×2, 4×4, 8×8로 바꾸면 그림의 전체적인 인상은 달라지는가?', '거의 달라지지 않는다. 모든 크기의 덩어리가 섞여 있기 때문이다. 임계 온도 아래에서는 한 색으로, 위에서는 잡음으로 변해 간다.'], ['온도를 1.7에 두고 자기장을 +0.1에서 −0.1로 바꾸면 자화가 바로 뒤집히는가?', '바로 뒤집히지 않을 수 있다. 준안정 상태에 머물다가 반대 방향의 핵이 충분히 커져야 뒤집힌다. 1차 상전이의 특징이다.']],
  x: R`## 직관
각 자리의 스핀은 이웃과 나란하면 에너지가 낮고, 온도는 이를 흩트리려 한다. 온도를 낮추면 어느 순간 전체가 한 방향으로 정렬한다. 규칙에는 어느 방향인지가 정해져 있지 않으므로 계가 스스로 대칭을 깬다.
## 모형
$$E=-J\sum_{\langle ij\rangle}s_is_j-H\sum_is_i,\qquad s_i=\pm1$$
2차원 정사각 격자의 정확한 해(온사거)에서 $\dfrac{k_BT_c}{J}=\dfrac{2}{\ln(1+\sqrt2)}\approx2.269$이고, 자화는
$$|m|=\left[1-\sinh^{-4}\!\left(\frac{2J}{k_BT}\right)\right]^{1/8}\quad(T<T_c)$$
이다.
## 재규격화군
$b\times b$ 스핀을 하나로 묶고 길이를 $b$로 나누면 새로운 결합 상수 $K'=R_b(K)$를 가진 비슷한 모형이 된다($K=J/k_BT$). 반복하면
- $K<K_c$: $K\to0$ (완전한 무질서)
- $K>K_c$: $K\to\infty$ (완전한 질서)
- $K=K_c$: 고정점. 상관 길이가 무한대여서 척도를 바꿔도 변하지 않는다.
고정점에서 선형화한 고윳값 $b^{y}$가 임계 지수를 정한다. $\xi\sim|T-T_c|^{-\nu}$에서 $\nu=1/y_t$이고, 2차원 이징에서는 $\nu=1$, $\beta=1/8$이다.
## 보편성
미시적 세부는 고정점 근처에서 무관해진다. 그래서 자석의 임계점과 액체–기체의 임계점이 같은 임계 지수를 갖는다.`,
  lim: '유한한 128×128 격자이므로 임계점의 특이성이 둥글게 나타나고, 임계점 근처에서는 평형에 이르는 시간이 매우 길다(임계 감속). 다수결 블록 변환은 근사이며, 실제로는 다음 이웃 결합 등 새로운 상호 작용이 생긴다. 측정 평균은 기다릴수록 정확해진다.', next: ['higgs', 'ssh'],
  terms: [['자발적 대칭 깨짐', 'spontaneous symmetry breaking', '법칙은 대칭인데 실현된 상태는 대칭이 아닌 현상.'], ['상관 길이', 'correlation length', '스핀의 요동이 서로 영향을 미치는 거리. 임계점에서 발산한다.'], ['재규격화군', 'renormalization group', '척도를 바꿀 때 이론의 매개변수가 어떻게 변하는지 추적하는 방법.'], ['보편성', 'universality', '미시적으로 다른 계들이 같은 임계 지수를 갖는 성질.']],
  how: '체커보드 순서의 메트로폴리스 알고리즘으로 한 화면에 4회씩 훑는다. 경계는 주기적이며 평균은 최근 300화면의 값이다.' },
];

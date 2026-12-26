import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, rk4, range, lin, fx, sig, mod, atan2, asin, acos, exp, log, floor, ceil, round, bisect, RNG, nm2rgb, css, cosh, random, cam, sum } from '../core/util.js';
import { playWave } from '../core/run.js';
const R = String.raw, self = (id) => L0.find((c) => c.id === id).sim;
// 음색: 배음의 상대 크기
const HAR = { s: [1], v: range(9, (i) => 1 / (i + 1)), c: range(9, (i) => (i % 2 ? 0.04 : 1 / (i + 1))) }, tone = (w, x) => { let s = 0; const h = HAR[w]; for (let i = 0; i < h.length; i++) s += h[i] * sin((i + 1) * x); return s / (w === 's' ? 1 : w === 'v' ? 1.75 : 1.05); };
// 정수 차수 베셀 함수 (주기 함수의 사다리꼴 적분)
export const Jn = (m, x) => { let s = 0; const N = 48 + 2 * ceil(abs(x)); for (let i = 0; i < N; i++) { const t = (TAU * i) / N; s += cos(m * t - x * sin(t)); } return s / N; };
export const zeroJ = (m, n) => { let x = m === 0 ? 1 : m, c = 0, p = Jn(m, x); for (;;) { const y = Jn(m, x + 0.1); if (p * y < 0 && ++c === n) return bisect((u) => Jn(m, u), x, x + 0.1); p = y; x += 0.1; } };
// 분광 반사율 → sRGB (Wyman 외 2013의 등색 함수 근사)
const gs = (x, m, a, b) => exp(-0.5 * ((x - m) / (x < m ? a : b)) ** 2), CM = range(41, (i) => { const l = 380 + 10 * i; return [l, 1.056 * gs(l, 599.8, 37.9, 31) + 0.362 * gs(l, 442, 16, 26.7) - 0.065 * gs(l, 501.1, 20.4, 26.2), 0.821 * gs(l, 568.8, 46.9, 40.5) + 0.286 * gs(l, 530.9, 16.3, 31.1), 1.217 * gs(l, 437, 11.8, 36) + 0.681 * gs(l, 459, 26, 13.8)]; }), NW = [1, 2, 3].map((k) => CM.reduce((a, q) => a + q[k], 0));
const enc = (u) => { u = clamp(u, 0, 1); return round(255 * (u <= 0.0031308 ? 12.92 * u : 1.055 * u ** (1 / 2.4) - 0.055)); };
export const refl2rgb = (f, gain = 1) => { let X = 0, Y = 0, Z = 0; for (const [l, x, y, z] of CM) { const r = f(l); X += r * x; Y += r * y; Z += r * z; } X = (X / NW[0]) * 0.9505 * gain; Y = (Y / NW[1]) * gain; Z = (Z / NW[2]) * 1.089 * gain; return [enc(3.2406 * X - 1.5372 * Y - 0.4986 * Z), enc(-0.9689 * X + 1.8758 * Y + 0.0415 * Z), enc(0.0557 * X - 0.204 * Y + 1.057 * Z)]; };
// 박막의 반사율 (공기–막–바탕, s와 p 편광 평균)
export const film = (l, d, n, ns, th) => { const s = sin(th), c1 = cos(th), c2 = sqrt(1 - (s / n) ** 2), c3 = sqrt(max(0, 1 - (s / ns) ** 2)), ph = (4 * PI * n * d * c2) / l, A = (a, b) => (a * a + b * b + 2 * a * b * cos(ph)) / (1 + a * a * b * b + 2 * a * b * cos(ph)); return (A((c1 - n * c2) / (c1 + n * c2), (n * c2 - ns * c3) / (n * c2 + ns * c3)) + A((n * c1 - c2) / (n * c1 + c2), (ns * c2 - n * c3) / (ns * c2 + n * c3))) / 2; };
// 광자 흐름: 결맞은 빛, 열광, 단일 원자
export class Photons {
  constructor(k, r, seed = 11) { Object.assign(this, { k, r, rnd: new RNG(seed), t: 0, a: 1, b: 0, D: [[], []], H: new Float64Array(80), N1: 0, N2: 0, T: 0, P: new Float64Array(40), W: 0, wn: 0, wi: 0, ev: [], up: false, next: 0 }); if (k === 'a') this.next = this.wait(); }
  wait() { const W = this.W0 ?? max(0.2, this.r), u = () => -log(1 - this.rnd.u()); return u() / W + u(); }
  add(t) { const d = this.rnd.u() < 0.5 ? 0 : 1; this.ev.push([t, d]); const o = this.D[1 - d], me = this.D[d]; for (let i = o.length - 1; i >= 0 && t - o[i] < 4; i--) { const q = d ? t - o[i] : o[i] - t, b = floor((q + 4) * 10); if (b >= 0 && b < 80) this.H[b]++; } me.push(t); if (me.length > 400) me.splice(0, 200); d ? this.N2++ : this.N1++; const w = floor(t / this.w); while (this.wi < w) { this.P[min(39, this.wn)]++; this.W++; this.wn = 0; this.wi++; } this.wn++; }
  run(T) { const e = this.t + T, { r, rnd } = this; this.ev = this.ev.filter((q) => q[0] > this.t - 24); if (this.k === 'a') { while (this.next < e) { this.add(this.next); this.next += this.wait(); } } else { const h = 0.02, f = exp(-h), g = sqrt((1 - f * f) / 2); for (let t = this.t; t < e - 1e-9; t += h) { let I = 1; if (this.k === 't') { this.a = f * this.a + g * rnd.n(); this.b = f * this.b + g * rnd.n(); I = this.a ** 2 + this.b ** 2; } let m = r * I * h, L = exp(-m), q = rnd.u(), c = 0, F = L; while (q > F && c < 12) { c++; L *= m / c; F += L; } if (c) { const z = range(c, () => t + h * rnd.u()).sort((a, b) => a - b); z.forEach((u) => this.add(u)); } } } this.t = e; const w = floor(e / this.w); while (this.wi < w) { this.P[min(39, this.wn)]++; this.W++; this.wn = 0; this.wi++; } this.T += T; }
  g2(b) { const n = (this.N1 * this.N2 * 0.1) / this.T; return n ? this.H[b] / n : 0; }
}
Photons.prototype.w = 0.2;
const lgG = (z) => { const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5]; let x = z, y = z, t = x + 5.5; t -= (x + 0.5) * log(t); let s = 1.000000000190015; for (const q of c) s += q / ++y; return -t + log((2.5066282746310005 * s) / x); };
const L0 = [
{ id: 'sound', t: '소리의 높이, 크기, 음색', en: 'pitch, loudness and timbre', lv: 1, ib: ['C.2'], tr: 'wave',
  s: '스피커가 공기를 앞뒤로 흔드는 모습과 그 파형을 함께 보며, 진동수, 진폭, 파형이 각각 소리의 무엇을 정하는지 듣고 비교한다.',
  sim: { ar: [1.16, 0.54], p: { f: ['진동수', 'Hz', 100, 1000, 10, 300], A: ['진폭', '', 0.1, 1, 0.05, 0.7], w: ['파형', { s: '순음', v: '현악기와 비슷한 음', c: '관악기와 비슷한 음' }, 's'], T: ['공기의 온도', '°C', -10, 40, 1, 20] }, acts: { '소리 듣기': (s, p) => { playWave((t) => tone(p.w, TAU * p.f * t), 1.4, 0.03 + 0.2 * p.A); } }, pre: [['낮은 소리', { f: 150 }], ['높은 소리', { f: 600 }], ['같은 높이, 다른 음색', { f: 300, w: 'v' }]],
    c: (p) => 331.3 * sqrt(1 + p.T / 273.15), init: () => { const r = new RNG(4); return { ph: 0, P: range(620, () => [r.u() * 1.06 - 0.03, r.u()]) }; }, step(s, p, dt) { s.ph += dt * TAU * 0.8 * (p.f / 300); },
    draw(g, s, p) {
      const [A, B, C] = g.rows(g.R, [0.3, 0.36, 0.34], 16), c = this.c(p), lam = c / p.f, L = g.nar ? 2 : 3, x0 = A.x + 34, w = A.w - 34, a = p.A * 0.13 * lam, k = TAU / lam, y = A.y + 14, h = A.h - 20; g.re(x0, y, w, h, null, 'line', 1.4); g.clip({ x: x0, y, w, h }, () => { for (const [u, v] of s.P) { const x = u * L, X = x0 + ((x - a * tone(p.w, k * x - s.ph)) / L) * w; g.ci(X, y + v * h, 1.5, 's1'); } }); const z = -a * tone(p.w, -s.ph), xc = x0 - 12 + (z / L) * w; g.pl([[A.x, y + h * 0.36], [A.x + 9, y + h * 0.36], [xc, y + 3], [xc, y + h - 3], [A.x + 9, y + h * 0.64], [A.x, y + h * 0.64]], 'ink', 1.6, { close: true, fill: 'sub/40' }); g.tx('공기 입자(움직임을 크게 과장)', x0, A.y + 4, 'sub', 11.5);
      const o = ((s.ph / TAU) % 1) * lam; let q = o + lam * 0.25; if (q + lam < L) { const X = x0 + (q / L) * w, X2 = x0 + ((q + lam) / L) * w; g.ln(X, y + h + 6, X2, y + h + 6, 's2', 2.4); g.ln(X, y + h + 1, X, y + h + 11, 's2', 2.4); g.ln(X2, y + h + 1, X2, y + h + 11, 's2', 2.4); g.tx('파장', (X + X2) / 2, y + h + 6, 'ink', 11.5, 'center', 'middle', 600, true); }
      const V = g.plot(B, { x: [0, 10], y: [-1.15, 1.15], xl: '시간 (ms)', yl: '마이크가 받은 공기의 압력 변화', yt: [[0, '0']] }); V.fn((t) => p.A * tone(p.w, (TAU * p.f * t) / 1000), 's1', 2.4); const T = 1000 / p.f, t0 = 0.25 * T; if (t0 + T < 10) { V.g.ln(V.X(t0), V.Y(1.04), V.X(t0 + T), V.Y(1.04), 's2', 2.4); V.tx('주기', t0 + T / 2, 1.04, 'ink', 11.5, 'center', 'middle', 600, true); }
      const U = g.plot(C, { x: [0, 5], y: [0, 1.1], xl: '진동수 (kHz)', yl: '소리에 섞인 성분의 크기', noy: false, yt: [[0, '0'], [1, '1']] }); HAR[p.w].forEach((b, i) => { const f = ((i + 1) * p.f) / 1000; if (f < 5) g.re(U.X(f) - 3.5, U.Y(0), 7, U.Y(b * p.A) - U.Y(0), i ? 's1/60' : 's1'); });
    },
    read(s, p) { const c = this.c(p); return [['주기', fx(1000 / p.f, 2) + ' ms'], ['파장', fx(c / p.f, 2) + ' m'], ['소리의 속력', fx(c, 0) + ' m/s'], ['높이를 정하는 것', '진동수']]; } },
  q: [['진동수를 2배로 하면 파장과 소리의 속력은 어떻게 되는가?', '파장은 절반이 되고 속력은 그대로다. 소리의 속력은 공기의 온도가 정하고, 진동수는 음원이 정한다. 진동수가 2배인 소리는 한 옥타브 높게 들린다.'], ['같은 높이와 크기인데도 피아노와 바이올린을 구별할 수 있는 이유는 무엇인가?', '파형이 다르기 때문이다. 가장 낮은 성분은 같아도 그 정수배인 배음이 섞인 비율과 시간에 따른 변화가 달라 음색이 달라진다.']],
  x: R`## 직관
스피커의 판이 앞뒤로 움직이면 앞의 공기가 눌렸다 성겨지기를 반복하고, 그 빽빽하고 성긴 무늬가 퍼져 나간다. 공기 입자 자체는 제자리에서 흔들릴 뿐 귀까지 날아오지 않는다.
## 소리의 세 가지 특징
- 높이: 1초에 진동하는 횟수인 진동수(Hz)가 클수록 높다.
- 크기: 진폭이 클수록 크다.
- 음색: 파형이 다르면 음색이 다르다.
## 파장과 속력
한 주기 $T$ 동안 파동은 한 파장만큼 나아간다.
$$\text{속력}=\text{파장}\times\text{진동수}$$
공기 중에서 소리는 20 °C일 때 1초에 약 343 m를 간다. 온도가 높을수록 조금 빨라진다.
## 종파
입자가 흔들리는 방향과 파동이 나아가는 방향이 나란하므로 소리는 종파다. 매질이 필요하므로 진공에서는 전달되지 않는다.
## 들을 수 있는 범위
사람은 보통 20 Hz에서 20 000 Hz까지 듣는다. 나이가 들면 높은 소리부터 듣기 어려워진다. 20 000 Hz보다 높은 소리를 초음파라 한다.`,
  lim: '실제 악기의 소리는 시작과 끝에서 파형이 계속 변하며, 이 변화도 음색을 구별하는 데 중요하다. 사람이 느끼는 크기는 진폭에 비례하지 않고 진동수에 따라서도 달라진다.', next: ['beats', 'standing-wave', 'fourier'],
  terms: [['진동수', 'frequency', '1초 동안 진동하는 횟수. 단위는 헤르츠(Hz)다.'], ['진폭', 'amplitude', '진동의 중심에서 가장 멀리 벗어난 정도.'], ['음색', 'timbre', '파형의 차이로 구별되는 소리의 특징.'], ['종파', 'longitudinal wave', '매질의 진동 방향이 파동의 진행 방향과 나란한 파동.']],
  how: '공기 입자의 움직임은 실제보다 크게 과장했고 시간은 수백 배 느리게 했다. 음색은 배음의 비율을 단순하게 정해 만든 예이며 특정 악기의 측정값이 아니다.' },

{ id: 'beats', t: '맥놀이', en: 'beats', lv: 2, ib: [], tr: 'wave',
  s: '진동수가 조금 다른 두 소리를 겹쳐 소리의 크기가 주기적으로 변하는 이유를 두 파동의 위상 차이로 확인한다.',
  sim: { ar: [1.12, 0.54], p: { f: ['첫째 소리의 진동수', 'Hz', 200, 600, 1, 440], d: ['진동수의 차이', 'Hz', 0, 20, 0.5, 4], a: ['둘째 소리의 진폭', '', 0, 1, 0.05, 1] }, acts: { '소리 듣기(3초)': (s, p) => { playWave((t) => sin(TAU * p.f * t) + p.a * sin(TAU * (p.f + p.d) * t), 3, 0.2); } }, init: () => ({ u: 0 }), step(s, p, dt) { s.u = (s.u + dt * 0.08) % 1; },
    draw(g, s, p) {
      const [A, B, C] = g.rows(g.R, [0.34, 0.33, 0.33], 14), ev = (t) => sqrt(1 + p.a ** 2 + 2 * p.a * cos(TAU * p.d * t)), V = g.plot(A, { x: [0, 1], y: [-2.2, 2.2], xl: '시간 (s)', yl: '합쳐진 소리의 크기' }); V.cl(() => { const P = range(301, (i) => [V.X(i / 300), V.Y(ev(i / 300))]), Q = range(301, (i) => [V.X(1 - i / 300), V.Y(-ev(1 - i / 300))]); g.pl([...P, ...Q], null, 0, { fill: 's3/45', close: true }); g.pl(P, 's3', 2); g.pl(Q, 's3', 2); }); const T = 12 / p.f, t0 = s.u; V.vl(t0, 'ink', '아래 그래프의 시각', []);
      const ph = mod(TAU * p.d * t0 + PI, TAU) - PI, U = g.plot(B, { x: [0, T * 1000], y: [-1.3, 1.3], yl: '두 소리 따로', yt: [[0, '0']], pad: [20, 10, 6, 38], xt: [] }), f1 = (t) => sin((TAU * p.f * t) / 1000), f2 = (t) => p.a * sin((TAU * (p.f + p.d) * t) / 1000 + ph); U.fn(f1, 's1', 2.2); U.fn(f2, 's2', 2.2); g.leg([['첫째', 's1'], ['둘째', 's2']], U.b.x + U.b.w, U.b.y - 10, 'right');
      const W = g.plot(C, { x: [0, T * 1000], y: [-2.2, 2.2], xl: '시간 (ms)', yl: '두 소리의 합' }); W.fn((t) => f1(t) + f2(t), 's3', 2.4);
    },
    read(s, p) { const ph = mod(p.d * s.u * 360 + 180, 360) - 180; return [['맥놀이 진동수', fx(p.d, 1) + ' Hz'], ['들리는 높이', fx(p.f + p.d / 2, 1) + ' Hz'], ['지금 위상차', fx(ph, 0) + '°'], ['지금 진폭', fx(sqrt(1 + p.a ** 2 + 2 * p.a * cos(ph * DEG)), 2)]]; } },
  q: [['440 Hz와 444 Hz 소리굽쇠를 함께 울리면 1초에 몇 번 커졌다 작아지는가?', '4번이다. 두 진동의 위상차가 1초에 4바퀴 돌기 때문이다.'], ['둘째 소리의 진폭을 줄이면 가장 작아지는 순간에 소리가 완전히 사라지는가?', '사라지지 않는다. 진폭이 다르면 완전히 상쇄될 수 없고, 가장 작은 값은 두 진폭의 차이다.']],
  x: R`## 직관
걸음 폭이 조금 다른 두 사람이 나란히 걸으면 발이 맞았다가 어긋나기를 되풀이한다. 두 소리도 어느 순간 마루와 마루가 만나 커지고, 잠시 뒤 마루와 골이 만나 작아진다.
## 유도
진폭이 같은 두 진동을 더하면, 삼각함수의 합을 곱으로 바꾸는 공식으로 다음을 얻는다.
$$\sin2\pi f_1t+\sin2\pi f_2t¦=2\cos\!\left[\pi(f_1-f_2)t\right]\sin\!\left[2\pi\frac{f_1+f_2}2t\right]$$
빠른 부분은 두 진동수의 평균으로 진동하고, 느린 부분이 그 진폭을 바꾼다. 귀는 진폭의 부호를 구별하지 못하므로, 코사인의 한 주기에 두 번 커진다.
$$f_{\text{맥놀이}}=|f_1-f_2|$$
## 벡터로 보기
두 진동을 회전하는 화살표로 나타내면 둘 사이의 각은 $2\pi(f_1-f_2)t$로 늘어난다. 합의 길이는
$$\sqrt{A_1^2+A_2^2+2A_1A_2\cos2\pi(f_1-f_2)t}$$
이다. 진폭이 다를 때도 쓸 수 있는 식이다.
## 쓰임새
기준음과 함께 울려 맥놀이가 사라질 때까지 줄을 조절하면 악기를 정확히 조율할 수 있다. 움직이는 물체에서 반사된 파동과 원래 파동의 맥놀이로 속도를 측정하는 장치도 있다.`,
  lim: '진동수의 차이가 약 15 Hz를 넘으면 귀는 크기의 변화를 따로 느끼지 못하고 거친 소리로 듣는다. 차이가 더 커지면 두 음으로 나뉘어 들린다. 이 경계는 사람과 음역에 따라 다르다.', next: ['wave-packet', 'coupled-oscillators'],
  terms: [['맥놀이', 'beats', '진동수가 비슷한 두 파동이 겹쳐 세기가 주기적으로 변하는 현상.'], ['위상차', 'phase difference', '두 진동이 한 주기 안에서 어긋난 정도.'], ['포락선', 'envelope', '빠르게 진동하는 파형의 진폭이 그리는 매끄러운 곡선.']],
  how: '위 그래프는 1초 동안의 진폭을, 아래 두 그래프는 표시한 시각부터 12번 진동하는 동안을 확대해 보인다.' },

{ id: 'coupled-oscillators', t: '결합 진동자와 정규모드', en: 'coupled oscillators and normal modes', lv: 3, ib: [], tr: 'wave',
  s: '용수철로 이어진 진자들의 복잡한 운동을 몇 개의 단순한 진동으로 분해하고, 에너지가 진자 사이를 오가는 이유를 찾는다.',
  sim: { ar: [1.18, 0.56], re: ['N', 'i', 'n'], p: { N: ['진자의 수', '', 2, 8, 1, 2], c: ['결합의 세기 κ/ω_0²', '', 0.02, 1, 0.02, 0.1], i: ['처음 상태', { one: '첫째만 당기기', mode: '정규모드 하나' }, 'one'], n: ['모드 번호', '', 1, 8, 1, 2, { if: (p) => p.i === 'mode' }] }, hint: '추를 끌었다 놓으면 새 처음 조건이 된다.', pre: [['두 진자의 에너지 교환', { N: 2, c: 0.1, i: 'one' }], ['반대로 흔들리는 모드', { N: 2, c: 0.1, i: 'mode', n: 2 }], ['여덟 개의 진자', { N: 8, c: 0.4, i: 'one' }]],
    md: (N) => range(N, (n) => { const v = range(N, (j) => cos(((j + 0.5) * n * PI) / N)), z = sqrt(sum(v.map((q) => q * q))); return v.map((q) => q / z); }), w: (p, n) => 2.6 * sqrt(1 + 4 * p.c * sin((n * PI) / 2 / p.N) ** 2),
    init(p) { const M = this.md(p.N), x = p.i === 'one' ? range(p.N, (j) => (j ? 0 : 1)) : M[min(p.n, p.N) - 1].map((v, _, a) => v / max(...a.map(abs))); return { M, a: M.map((m) => sum(m.map((v, j) => v * x[j]))), b: range(p.N, () => 0), u: 0, H: [] }; }, on(s, p, k) { if (k === 'c') { this.re0(s, p, this.pos(s, p), this.vel(s, p)); } },
    pos: (s, p) => { const S = self('coupled-oscillators'); return range(p.N, (j) => sum(s.M.map((m, n) => { const w = S.w(s.pc ? { ...p, c: s.pc } : p, n); return m[j] * (s.a[n] * cos(w * s.u) + (s.b[n] / w) * sin(w * s.u)); }))); }, vel: (s, p) => { const S = self('coupled-oscillators'); return range(p.N, (j) => sum(s.M.map((m, n) => { const w = S.w(s.pc ? { ...p, c: s.pc } : p, n); return m[j] * (-s.a[n] * w * sin(w * s.u) + s.b[n] * cos(w * s.u)); }))); },
    re0(s, p, x, v) { s.a = s.M.map((m) => sum(m.map((q, j) => q * x[j]))); s.b = s.M.map((m) => sum(m.map((q, j) => q * v[j]))); s.u = 0; s.pc = p.c; }, step(s, p, dt) { s.pc = p.c; s.u += dt; const x = this.pos(s, p); s.H.push([s.t, x[0], x[p.N - 1]]); if (s.H.length > 1500) s.H.shift(); },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.46, 0.54], 16), x = s.hold || this.pos(s, p), N = p.N, dx = min(A.w / (N + 0.6), 110), x0 = A.x + A.w / 2 - (dx * (N - 1)) / 2, L = A.h - 38, y0 = A.y + 6, am = min(dx * 0.42, 0.5 * L), q = x.map((v, j) => { const u = clamp(v, -1.4, 1.4) * am; return [x0 + j * dx + u, y0 + sqrt(max(0, L * L - u * u))]; }); g.re(x0 - 26, y0 - 6, dx * (N - 1) + 52, 6, 'sub/70'); q.forEach(([X, Y], j) => { g.ln(x0 + j * dx, y0, X, Y, 'sub', 1.8); if (j < N - 1) { const a = [x0 + j * dx + (X - x0 - j * dx) * 0.62, y0 + (Y - y0) * 0.62], b = [x0 + (j + 1) * dx + (q[j + 1][0] - x0 - (j + 1) * dx) * 0.62, y0 + (q[j + 1][1] - y0) * 0.62], n = 9; g.pl(range(2 * n + 1, (i) => { const f = i / (2 * n); return [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f + (i === 0 || i === 2 * n ? 0 : i % 2 ? 5 : -5)]; }), 's4', 1.6); } }); q.forEach(([X, Y], j) => g.ci(X, Y, 11, j === 0 ? 's1' : j === N - 1 ? 's2' : 'sub', 'stage', 2)); s.q = q; s.gm = [x0, dx, am];
      const [C, D] = g.nar ? g.rows(B, [1, 1], 14) : g.cols(B, [0.6, 0.4], 26), t1 = max(20, s.t), V = g.plot(C, { x: [t1 - 20, t1], y: [-1.25, 1.25], xl: '시간 (s)', yl: '변위' }); V.cv(s.H.map((h) => [h[0], h[1]]), 's1', 1.8); V.cv(s.H.map((h) => [h[0], h[2]]), 's2', 1.8); g.leg([['첫째', 's1'], ['마지막', 's2']], V.b.x + V.b.w, V.b.y - 11, 'right');
      const am2 = s.a.map((a, n) => hypot(a, s.b[n] / this.w(p, n))), wm = this.w(p, N - 1) / 2.6, U = g.plot(D, { x: [0.95, max(1.3, wm * 1.05)], y: [0, max(...am2, 0.5) * 1.2], xl: '정규 진동수 ω_n/ω_0', yl: '모드의 진폭' }); am2.forEach((a, n) => { const X = U.X(this.w(p, n) / 2.6); g.ln(X, U.Y(0), X, U.Y(a), 's7', 4); g.ci(X, U.Y(a), 4, 's7'); });
    },
    drag(s, p, x, y, ph, g, api) { if (ph === 0) { s.g = s.q.findIndex((q) => hypot(q[0] - x, q[1] - y) < 26); if (s.g < 0) return false; s.hold = this.pos(s, p); } if (s.g < 0) return; s.hold[s.g] = clamp((x - s.gm[0] - s.g * s.gm[1]) / s.gm[2], -1.2, 1.2); this.re0(s, p, s.hold, range(p.N, () => 0)); if (ph === 2) { s.hold = null; s.H = []; s.t = 0; } },
    read(s, p) { const w = range(p.N, (n) => this.w(p, n)); return [['가장 낮은 진동수', fx(w[0] / TAU, 3) + ' Hz'], ['가장 높은 진동수', fx(w[p.N - 1] / TAU, 3) + ' Hz'], ...(p.N === 2 ? [['에너지가 옮겨 가는 시간', fx(PI / (w[1] - w[0]), 1) + ' s']] : []), ['정규모드의 수', String(p.N)]]; } },
  q: [['두 진자 가운데 하나만 당겼다 놓으면 잠시 뒤 그 진자가 멈춘다. 에너지는 어디로 갔는가?', '다른 진자로 옮겨 갔다. 처음 상태는 두 정규모드를 같은 크기로 섞은 것이고, 두 모드의 진동수가 달라 맥놀이가 생기기 때문이다.'], ['정규모드 하나로 시작하면 모드의 진폭 막대는 시간에 따라 변하는가?', '변하지 않는다. 선형계에서는 정규모드들이 서로 에너지를 주고받지 않는다. 어떤 운동이든 막대의 높이는 처음 조건에서 정해진다.']],
  x: R`## 직관
이어진 진자들은 서로 간섭해 복잡하게 움직인다. 그런데 특별한 방식으로 시작하면 모든 진자가 같은 진동수로 박자를 맞춘다. 그런 특별한 움직임의 수는 진자의 수와 정확히 같고, 나머지 모든 운동은 이들의 합이다.
## 운동 방정식
$$\ddot x_j=-\omega_0^2x_j+\kappa(x_{j+1}-2x_j+x_{j-1})$$
행렬로 쓰면 $\ddot{\mathbf x}=-\mathsf K\mathbf x$이다. 모든 물체가 같은 진동수로 움직이는 해 $\mathbf x=\mathbf v\cos\omega t$를 넣으면 고윳값 문제가 된다.
$$\mathsf K\,\mathbf v=\omega^2\mathbf v$$
$\mathsf K$가 대칭이므로 고유벡터는 서로 직교하고, 어떤 처음 상태든 이들로 분해된다.
## 두 진자
$$\omega_1=\omega_0,\qquad\omega_2=\sqrt{\omega_0^2+2\kappa}$$
첫째는 나란히 흔들려 용수철이 늘어나지 않는 모드, 둘째는 반대로 흔들리는 모드다. 하나만 당기면 두 모드가 반씩 섞여
$$x_1=\cos\frac{\omega_2-\omega_1}2t\,\cos\frac{\omega_2+\omega_1}2t$$
가 되고, 시간 $\pi/(\omega_2-\omega_1)$마다 에너지가 완전히 옮겨 간다.
## 여러 개일 때
양 끝이 자유로우면
$$\omega_n^2=\omega_0^2+4\kappa\sin^2\frac{n\pi}{2N}$$
이다($n=0,\dots,N-1$). $N\to\infty$에서 모드 번호는 파수가 되고, 이 식은 격자를 지나는 파동의 분산 관계가 된다.
## 쓰임새
분자의 진동 스펙트럼, 건물과 다리의 내진 설계, 전기 회로의 결합 공진이 모두 이 고윳값 문제다.`,
  lim: '진폭이 작아 복원력이 변위에 비례하고 감쇠가 없다고 가정했다. 비선형 항이 있으면 모드들이 에너지를 주고받으며, 이를 처음 계산한 페르미–파스타–울람–칭구 문제에서는 예상과 달리 에너지가 고르게 퍼지지 않았다.', next: ['phonon', 'soliton', 'kuramoto'],
  terms: [['정규모드', 'normal mode', '모든 부분이 같은 진동수로 진동하는 운동의 형태.'], ['고윳값 문제', 'eigenvalue problem', '행렬을 곱해도 방향이 변하지 않는 벡터와 그 배율을 찾는 문제.'], ['결합', 'coupling', '한 진동자의 운동이 다른 진동자에 힘을 주는 연결.']],
  how: '정규모드의 정확한 해를 더해 매 순간의 위치를 구하므로 수치 오차가 쌓이지 않는다. 결합을 바꾸면 그 순간의 위치와 속도에서 이어서 계산한다.' },

{ id: 'drum', t: '막의 진동과 베셀 함수', en: 'vibrating membrane', lv: 3, ib: [], tr: 'wave',
  s: '둥근 북의 진동 모드를 고르고 소리를 비교하며, 북소리의 높이가 현악기만큼 뚜렷하지 않은 이유를 진동수의 비로 설명한다.',
  sim: { ar: [1.2, 0.54], p: { m: ['지름 방향 마디선의 수 m', '', 0, 5, 1, 1], n: ['원형 마디선의 수 n(테두리 포함)', '', 1, 4, 1, 2], v: ['보는 방법', { t: '비스듬히', c: '위에서' }, 't'] }, pre: [['기본 진동', { m: 0, n: 1 }], ['반반씩', { m: 1, n: 1 }], ['복잡한 모드', { m: 4, n: 3 }]], acts: { '이 모드의 소리': (s, p) => { const f = 130 * (zeroJ(p.m, p.n) / 2.404826); playWave((t) => sin(TAU * f * t) * exp(-3 * t), 1.6, 0.22); }, '북을 친 소리': () => { const K = self('drum').list(); playWave((t) => sum(K.map(([m, n, a]) => ((Jn1(m, a * 0.45) / a) * sin((TAU * 130 * a * t) / 2.404826) * exp(-(2 + 0.5 * a) * t)))), 1.4, 0.24); } },
    list() { return (this.L ||= range(6, (m) => range(4, (n) => [m, n + 1, zeroJ(m, n + 1)])).flat().sort((a, b) => a[2] - b[2]).slice(0, 14)); }, md(p) { const k = p.m + '-' + p.n; if (this.k !== k) { this.k = k; const a = (this.a = zeroJ(p.m, p.n)); this.T = range(121, (i) => Jn(p.m, (a * i) / 120)); this.mx = max(...this.T.map(abs)); } return this; }, init: () => ({ ph: 0 }), step(s, p, dt) { s.ph += dt * 2.2 * (zeroR(p) / 2.404826) ** 0.6; },
    draw(g, s, p) {
      const M = this.md(p), [A, B] = g.nar ? g.rows(g.R, [0.62, 0.38], 14) : g.cols(g.R, [0.54, 0.46], 28), J = (r) => { const u = r * 120, i = min(119, floor(u)); return (M.T[i] + (M.T[i + 1] - M.T[i]) * (u - i)) / M.mx; }, c = cos(s.ph);
      if (p.v === 'c') { const S = min(A.w, A.h), r = { x: A.x + (A.w - S) / 2, y: A.y + (A.h - S) / 2, w: S, h: S }, N = 128, F = (s.F ||= new Float32Array(N * N)); for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const x = (2 * (i + 0.5)) / N - 1, y = (2 * (j + 0.5)) / N - 1, q = hypot(x, y); F[j * N + i] = q < 1 ? c * J(q) * cos(p.m * atan2(y, x)) : 0; } g.field(F, N, N, r, { map: 'div', lo: -1, hi: 1 }); const X = r.x + S / 2, Y = r.y + S / 2; g.ci(X, Y, S / 2 - 1, null, 'ink', 2); g.c.save(); for (let i = 1; i < p.n; i++) g.ci(X, Y, ((zeroJ(p.m, i) / M.a) * S) / 2, null, 'ink', 1.2); for (let i = 0; i < p.m; i++) { const a = ((i + 0.5) * PI) / p.m; g.ln(X - (S / 2) * cos(a), Y + (S / 2) * sin(a), X + (S / 2) * cos(a), Y - (S / 2) * sin(a), 'ink', 1.2); } g.c.restore(); }
      else { const C = cam(0.5, 0.62), S = min(A.w * 0.47, A.h * 0.56), X0 = A.x + A.w / 2, Y0 = A.y + A.h * 0.52, P = (r, t) => { const z = 0.42 * c * J(r) * cos(p.m * t), q = C(r * cos(t), r * sin(t), z); return [X0 + q[0] * S, Y0 - q[1] * S, z]; }, nr = 12, nt = 48; for (let i = 1; i <= nr; i++) for (let k = 0; k < nt; k++) { const a = P(i / nr, (k * TAU) / nt), b = P(i / nr, ((k + 1) * TAU) / nt), z = (a[2] + b[2]) / 0.84; g.ln(a[0], a[1], b[0], b[1], i === nr ? 'ink' : z > 0.03 ? 's8/' + round(35 + 65 * min(1, z)) : z < -0.03 ? 's1/' + round(35 + 65 * min(1, -z)) : 'sub/60', i === nr ? 2.4 : 1.4); } for (let k = 0; k < nt; k += 2) { const L = range(nr + 1, (i) => P(i / nr, (k * TAU) / nt)); g.pl(L, 'sub/40', 1); } }
      const K = this.list(), U = g.plot(B, { x: [0.8, 4.6], y: [0, 1.15], xl: '기본 진동수에 대한 비', yl: '진동수의 배치', noy: true }); for (const q of K) { const x = q[2] / 2.404826; if (x < 4.6) g.ln(U.X(x), U.Y(0.62), U.X(x), U.Y(1.06), 's1/70', 2.2); } for (let i = 1; i < 5; i++) g.ln(U.X(i), U.Y(0), U.X(i), U.Y(0.42), 's2', 2.6); const x = M.a / 2.404826; if (x < 4.6) g.ln(U.X(x), U.Y(0.55), U.X(x), U.Y(1.12), 's8', 4); g.tx('둥근 막', U.b.x + 4, U.Y(0.9), 'ink', 12, 'left', 'middle', 600, true); g.tx('줄', U.b.x + 4, U.Y(0.2), 'ink', 12, 'left', 'middle', 600, true); g.leg([['선택한 모드', 's8']], U.b.x + U.b.w, U.b.y - 11, 'right');
    },
    read(s, p) { const a = this.md(p).a; return [['베셀 함수의 영점 α', fx(a, 3)], ['기본 진동수에 대한 비', fx(a / 2.404826, 3)], ['마디선의 수', `지름 ${p.m}, 원 ${p.n}`], ['겹침(축퇴)', p.m ? '방향이 다른 2개' : '없음']]; } },
  q: [['줄에서는 둘째 진동수가 기본 진동수의 정확히 2배다. 둥근 막에서는 몇 배인가?', '약 1.59배(m=1, n=1)다. 정수비가 아니므로 여러 모드가 함께 울리면 파형이 규칙적으로 되풀이되지 않고, 뚜렷한 높이 대신 둥둥거리는 소리로 들린다.'], ['북의 한가운데를 치면 m이 1 이상인 모드도 소리가 나는가?', '거의 나지 않는다. m≥1인 모드는 중심이 마디이기 때문이다. 가장자리 쪽을 치면 이 모드들이 살아나 음색이 달라진다.']],
  x: R`## 직관
줄을 튕기면 양 끝이 묶인 파동만 남듯, 북의 막에서는 둥근 테두리에서 0이 되는 무늬만 남는다. 무늬는 원과 지름 모양의 마디선으로 나뉜다.
## 파동 방정식
$$\frac{\partial^2u}{\partial t^2}=c^2\nabla^2u,\qquad c=\sqrt{\frac{T}{\sigma}}$$
$T$는 단위 길이당 장력, $\sigma$는 단위 넓이당 질량이다. 극좌표에서 $u=R(r)\cos m\theta\cos\omega t$로 분리하면
$$R''+\frac1rR'+\left(k^2-\frac{m^2}{r^2}\right)R=0$$
이고, 중심에서 유한한 해가 베셀 함수 $J_m(kr)$이다.
## 경계 조건
반지름 $a$인 테두리에서 $J_m(ka)=0$이어야 하므로 $k=\alpha_{mn}/a$이다. $\alpha_{mn}$은 $J_m$의 $n$번째 영점이다.
$$\omega_{mn}=\frac{c\,\alpha_{mn}}a$$
| 모드 (m, n) | 영점 | 진동수의 비 |
|---|---|---|
| (0, 1) | 2.405 | 1 |
| (1, 1) | 3.832 | 1.593 |
| (2, 1) | 5.136 | 2.136 |
| (0, 2) | 5.520 | 2.295 |
| (3, 1) | 6.380 | 2.653 |
## 축퇴
$m\ge1$이면 $\cos m\theta$와 $\sin m\theta$가 같은 진동수를 갖는다. 원의 회전 대칭 때문이다. 막이 조금이라도 비대칭이면 둘이 갈라져 맥놀이가 들린다.
## 양자역학과의 연결
원형 울타리에 갇힌 전자의 파동함수도 같은 방정식과 같은 경계 조건을 따른다. 구리 표면에 철 원자를 둥글게 늘어놓은 양자 울타리에서 $J_0$ 모양의 무늬가 관측되었다.`,
  lim: '막의 뻣뻣함과 공기의 영향을 무시했다. 팀파니에서는 막 앞뒤 공기의 관성이 진동수를 옮겨 (1,1), (2,1), (3,1) 모드가 2:3:4에 가까워지므로 음높이가 들린다. 금속판의 무늬(클라드니 도형)는 뻣뻣함이 지배하는 다른 방정식을 따른다.', next: ['fraunhofer', 'hydrogen'],
  terms: [['베셀 함수', 'Bessel function', '원통이나 원 모양의 문제에서 반지름 방향의 해로 나타나는 함수.'], ['마디선', 'nodal line', '진동하는 막에서 항상 움직이지 않는 선.'], ['축퇴', 'degeneracy', '서로 다른 모드가 같은 진동수나 에너지를 갖는 것.'], ['변수 분리', 'separation of variables', '해를 각 변수의 함수의 곱으로 놓아 편미분 방정식을 나누는 방법.']],
  how: '베셀 함수는 적분 표현을 수치로 계산하고 영점은 이분법으로 찾는다. 소리는 기본 진동수를 130 Hz로 두고 모드마다 감쇠하는 사인파를 더한 것이다.' },

{ id: 'color-mix', t: '빛의 삼원색과 물감의 삼원색', en: 'colour mixing', lv: 1, ib: [], tr: 'opt',
  s: '세 가지 색의 빛을 겹쳐 흰빛을 만들고, 색 필터를 겹쳐 검은색을 만들며 두 방법이 왜 반대로 작동하는지 비교한다.',
  sim: { still: true, ar: [1.16, 0.54], p: { m: ['섞는 방법', { a: '빛 겹치기', s: '색 필터 겹치기' }, 'a'], r: ['빨강 빛', '%', 0, 100, 1, 100, { if: (p) => p.m === 'a' }], g: ['초록 빛', '%', 0, 100, 1, 100, { if: (p) => p.m === 'a' }], b: ['파랑 빛', '%', 0, 100, 1, 100, { if: (p) => p.m === 'a' }], c: ['청록 필터의 진하기', '%', 0, 100, 1, 100, { if: (p) => p.m === 's' }], n: ['자홍 필터의 진하기', '%', 0, 100, 1, 100, { if: (p) => p.m === 's' }], y: ['노랑 필터의 진하기', '%', 0, 100, 1, 100, { if: (p) => p.m === 's' }] }, hint: '원을 끌어 겹치는 부분을 바꾼다.', pre: [['노란빛 만들기', { m: 'a', r: 100, g: 100, b: 0 }], ['분홍빛', { m: 'a', r: 100, g: 45, b: 55 }], ['필터로 초록', { m: 's', c: 100, n: 0, y: 100 }]],
    init: () => ({ P: [[0, 0.36], [-0.33, -0.21], [0.33, -0.21]] }), ch: (p) => (p.m === 'a' ? [p.r, p.g, p.b].map((v) => v / 100) : [p.c, p.n, p.y].map((v) => 1 - v / 100)),
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.66, 0.34], 14) : g.cols(g.R, [0.58, 0.42], 26), a = p.m === 'a', c = this.ch(p), S = min(A.w, A.h * 1.02), X0 = A.x + A.w / 2, Y0 = A.y + A.h / 2 + 4, k = S * 0.5, x = g.c; g.re(A.x, A.y, A.w, A.h, a ? '#000' : '#fff', 'line', 1); s.q = s.P.map((q) => [X0 + q[0] * k, Y0 - q[1] * k]); s.k = [X0, Y0, k]; x.save(); x.beginPath(); x.rect(A.x, A.y, A.w, A.h); x.clip(); x.globalCompositeOperation = a ? 'lighter' : 'multiply'; s.q.forEach((q, i) => { const v = enc(c[i]), z = a ? [0, 0, 0] : [255, 255, 255]; z[i] = v; x.fillStyle = css(z); x.beginPath(); x.arc(q[0], q[1], k * 0.55, 0, TAU); x.fill(); }); x.restore(); (a ? ['빨강', '초록', '파랑'] : ['청록', '자홍', '노랑']).forEach((n, i) => { const q = s.q[i], d = hypot(q[0] - X0, q[1] - Y0) || 1, u = [(q[0] - X0) / d, (q[1] - Y0) / d]; g.tx(n, q[0] + u[0] * k * 0.33, q[1] + u[1] * k * 0.33, a ? '#fff' : '#000', 13, 'center', 'middle', 700); });
      const [C, D] = g.nar ? g.cols(B, [0.42, 0.58], 16) : g.rows(B, [0.5, 0.5], 18); g.tx('셋이 모두 겹친 곳의 색', C.x, C.y + 7, 'ink', 12, 'left', 'middle', 600); g.re(C.x, C.y + 18, C.w, C.h - 20, css(c.map(enc)), 'line', 1.5, 4); g.tx('눈에 들어오는 빛의 양', D.x, D.y + 7, 'ink', 12, 'left', 'middle', 600); const h = (D.h - 22) / 3; [['빨강', '#e5383b'], ['초록', '#2fa84f'], ['파랑', '#2f6fed']].forEach(([n, f], i) => { const y = D.y + 20 + i * h; g.tx(n, D.x, y + h * 0.4, 'ink', 12); g.re(D.x + 34, y + h * 0.14, D.w - 80, h * 0.5, 'grid'); g.re(D.x + 34, y + h * 0.14, (D.w - 80) * c[i], h * 0.5, f); g.tx(fx(c[i] * 100, 0) + '%', D.x + D.w, y + h * 0.4, 'ink', 12, 'right'); });
    },
    drag(s, p, x, y, ph) { if (ph === 0) { let b = 1e9; s.g = -1; s.q.forEach((q, i) => { const d = hypot(q[0] - x, q[1] - y); if (d < s.k[2] * 0.5 && d < b) { b = d; s.g = i; } }); if (s.g < 0) return false; s.o = [s.P[s.g][0] - (x - s.k[0]) / s.k[2], s.P[s.g][1] + (y - s.k[1]) / s.k[2]]; } if (s.g >= 0) s.P[s.g] = [clamp((x - s.k[0]) / s.k[2] + s.o[0], -0.9, 0.9), clamp(-(y - s.k[1]) / s.k[2] + s.o[1], -0.55, 0.55)]; },
    read(s, p) { const c = this.ch(p), [r, G, b] = c, n = r > 0.85 && G > 0.85 && b > 0.85 ? '흰색' : r < 0.05 && G < 0.05 && b < 0.05 ? '검은색' : abs(r - G) < 0.12 && abs(G - b) < 0.12 ? '회색' : r > 0.7 && G > 0.7 && b < 0.4 ? '노랑' : r < 0.4 && G > 0.7 && b > 0.7 ? '청록' : r > 0.7 && G < 0.4 && b > 0.7 ? '자홍' : r >= G && r >= b ? '붉은 계열' : G >= b ? '초록 계열' : '푸른 계열'; return [['셋이 겹친 곳의 색', n], ['섞을수록', p.m === 'a' ? '밝아진다' : '어두워진다'], ['원리', p.m === 'a' ? '빛을 더한다' : '빛을 뺀다']]; } },
  q: [['빨강 빛과 초록 빛을 겹치면 무슨 색으로 보이는가?', '노랑이다. 노란 단색광이 만들어진 것은 아니다. 눈의 빨강과 초록 감지 세포가 함께 자극되어 노란빛을 볼 때와 같은 신호가 생긴다.'], ['청록 필터와 노랑 필터를 겹치면 왜 초록만 남는가?', '청록 필터는 빨강을, 노랑 필터는 파랑을 흡수하기 때문이다. 둘을 모두 지나갈 수 있는 것은 초록뿐이다.']],
  x: R`## 직관
어두운 방에서 손전등을 하나씩 더 비추면 벽은 점점 밝아진다. 반대로 종이에 물감을 덧칠하면 반사되는 빛이 줄어 점점 어두워진다.
## 빛의 삼원색
빨강, 초록, 파랑 빛의 세기를 조절해 겹치면 여러 가지 색을 만들 수 있다.
- 빨강 + 초록 = 노랑
- 초록 + 파랑 = 청록
- 빨강 + 파랑 = 자홍
- 세 빛을 모두 같은 세기로 = 흰색
휴대폰 화면을 확대하면 빨강, 초록, 파랑의 작은 점만 보인다.
## 물체의 색
물체는 받은 빛의 일부를 흡수하고 나머지를 반사한다. 빨간 사과는 빨간빛을 주로 반사한다. 초록 빛만 비추면 반사할 빨간빛이 없어 어둡게 보인다.
## 물감의 삼원색
청록, 자홍, 노랑은 각각 빨강, 초록, 파랑을 흡수한다. 겹칠수록 흡수되는 빛이 늘어난다. 인쇄에서는 여기에 검은 잉크를 더해 쓴다.
## 왜 세 가지인가
빛의 성질이 아니라 사람 눈의 성질이다. 눈에는 서로 다른 파장에 민감한 세 종류의 원뿔 세포가 있어, 세 신호의 비율이 같으면 같은 색으로 느낀다.`,
  lim: '필터는 한 가지 색의 빛만 흡수하는 이상적인 경우로 그렸다. 실제 잉크는 다른 색도 조금씩 흡수해 셋을 겹쳐도 완전한 검은색이 되지 않는다. 화면이 낼 수 있는 색의 범위는 사람이 볼 수 있는 범위보다 좁다.', next: ['spectrum', 'thin-film'],
  terms: [['빛의 삼원색', 'primary colours of light', '빨강, 초록, 파랑. 섞어서 여러 색을 만들 수 있는 세 가지 빛.'], ['가산 혼합', 'additive mixing', '빛을 더해 색을 만드는 방법. 섞을수록 밝아진다.'], ['감산 혼합', 'subtractive mixing', '흡수로 빛을 빼 색을 만드는 방법. 섞을수록 어두워진다.'], ['원뿔 세포', 'cone cell', '색을 구별하는 눈의 감각 세포.']],
  how: '퍼센트는 빛의 세기에 비례하는 값이며, 화면에 맞는 값으로 변환해 표시한다. 화면의 기종과 밝기 설정에 따라 실제로 보이는 색은 조금 다르다.' },

{ id: 'mirror', t: '거울과 상', en: 'mirrors and images', lv: 1, ib: [], tr: 'opt',
  s: '평면거울, 오목거울, 볼록거울 앞에서 물체를 옮기며 상의 위치, 크기, 방향이 어떻게 변하는지 빛의 경로로 찾는다.',
  sim: { still: true, ar: [0.9, 0.5], p: { k: ['거울', { p: '평면', c: '오목', v: '볼록' }, 'c'], a: ['물체의 거리', 'cm', 5, 120, 1, 75], f: ['초점 거리', 'cm', 15, 50, 1, 30, { if: (p) => p.k !== 'p' }] }, hint: '물체 화살표를 좌우로 끌어 옮긴다.', pan: 'pan-y', pre: [['면도 거울', { k: 'c', a: 18, f: 40 }], ['멀리 있는 물체', { k: 'c', a: 110, f: 30 }], ['상점의 안전 거울', { k: 'v', a: 80, f: 40 }]],
    img: (p) => { if (p.k === 'p') return { b: -p.a, m: 1 }; const f = p.k === 'c' ? p.f : -p.f, d = 1 / f - 1 / p.a; if (abs(d) < 1e-6) return { b: Infinity, m: Infinity }; const b = 1 / d; return { b, m: -b / p.a }; },
    draw(g, s, p) {
      const V = g.view(g.R, [-135, 78], [-52, 52]), H = 20, { b, m } = this.img(p), f = p.k === 'p' ? 0 : p.k === 'c' ? p.f : -p.f, X = V.X, Y = V.Y, q = V.sx, ym = 46; s.V = V; g.ln(V.b.x, Y(0), V.b.x + V.b.w, Y(0), 'line', 1.4); g.re(X(0), V.b.y, V.b.x + V.b.w - X(0), V.b.h, 'grid/55'); const cur = (y) => (f ? (-y * y) / (4 * f) : 0), M = range(41, (i) => { const y = -ym + (2 * ym * i) / 40; return [X(cur(y)), Y(y)]; }); g.pl(M, 'ink', 4); for (let i = 0; i < 40; i += 2) g.ln(M[i][0] + 2, M[i][1], M[i][0] + 9, M[i][1] + 7, 'sub', 1.2);
      if (f) { for (const [x, n] of [[-f, 'F'], [-2 * f, 'C']]) { g.ci(X(x), Y(0), 4, 'sub'); g.tx(n, X(x), Y(0) + 14, 'ink', 12, 'center', 'middle', 600); } }
      const a = p.a, rays = [[H, 's1']]; if (f && abs(a - f) > 3) rays.push([(-H * f) / (a - f), 's3']); rays.push([0, 's2']); if (!f) rays.push([26, 's3']);
      for (const [y0, c] of rays) { if (abs(y0) > 60) continue; const x0 = cur(y0), sl = (y0 - H) / a - (f ? y0 / f : 0); g.clip(V.b, () => { g.ln(X(-a), Y(H), X(x0), Y(y0), c, 2); g.ln(X(x0), Y(y0), X(-140), Y(y0 + sl * 140), c, 2); g.ln(X(x0), Y(y0), X(80), Y(y0 - sl * 80), c, 1.3, [4, 5]); }); const mx = -a * 0.45, my = H + (y0 - H) * 0.55, k = 7 / hypot(a, y0 - H); g.ar(X(mx) - 0.5, Y(my), X(mx) + a * k, Y(my) - (y0 - H) * k, c, 2); }
      g.ar(X(-a), Y(0), X(-a), Y(H), 's4', 5); g.tx('물체', X(-a), Y(0) + 14, 'ink', 12, 'center', 'middle', 600, true); if (isFinite(b) && abs(b) < 600) g.clip(V.b, () => { g.ar(X(-b), Y(0), X(-b), Y(m * H), b > 0 ? 's7' : 's7/60', 5); g.tx(b > 0 ? '실상' : '허상', X(-b), Y(0) + (m > 0 ? 14 : -14), 'ink', 12, 'center', 'middle', 600, true); });
    },
    drag(s, p, x, y, ph, g, api) { const V = s.V; if (ph === 0 && (abs(V.X(-p.a) - x) > 34 || abs(y - V.Y(8)) > 60)) return false; api.set('a', clamp(round(-V.ix(x)), 5, 120)); },
    read(s, p) { const { b, m } = this.img(p); return isFinite(b) ? [['상의 위치', b > 0 ? `거울 앞 ${fx(b, 0)} cm` : `거울 뒤 ${fx(-b, 0)} cm`], ['상의 종류', b > 0 ? '실상(스크린에 맺힘)' : '허상'], ['방향', m > 0 ? '바로 선 상' : '거꾸로 선 상'], ['크기', fx(abs(m), 2) + '배']] : [['상의 위치', '맺히지 않음'], ['반사된 빛', '나란하게 나아간다']]; } },
  q: [['평면거울로 전신을 보려면 거울의 길이는 키의 몇 배여야 하는가?', '절반이면 된다. 거울이 나와 상의 한가운데에 있으므로 눈과 발, 눈과 머리를 잇는 빛이 거울을 지나는 폭은 키의 절반이다. 거울에서 멀어져도 이 비율은 같다.'], ['오목거울에서 물체를 초점보다 가까이 가져가면 상은 어떻게 바뀌는가?', '거꾸로 선 실상이 사라지고 거울 뒤에 바로 선 큰 허상이 생긴다. 화장용 확대 거울이 이 경우다.']],
  x: R`## 직관
눈은 빛이 꺾인 사실을 모르고, 들어온 빛을 거꾸로 곧게 연장한 곳에 물체가 있다고 느낀다. 그 연장선이 만나는 곳이 상이다.
## 반사 법칙
빛이 거울 면에 수직인 선과 이루는 각은 들어올 때와 나갈 때가 같다.
$$\text{입사각}=\text{반사각}$$
## 세 가지 거울
- 평면거울: 거울 뒤쪽 같은 거리에 같은 크기의 허상이 생긴다.
- 오목거울: 나란한 빛을 초점에 모은다. 물체가 초점 밖이면 거꾸로 선 실상, 초점 안이면 확대된 허상이 생긴다.
- 볼록거울: 빛을 퍼뜨린다. 항상 작고 바로 선 허상이 생기며 넓은 범위를 볼 수 있다.
## 상을 찾는 방법
물체의 한 점에서 나온 빛 가운데 경로를 알기 쉬운 것 두 개만 그리면 된다.
- 축에 나란한 빛은 반사된 뒤 초점(F)을 지난다.
- 초점을 지나온 빛은 반사된 뒤 축에 나란하게 나아간다.
- 거울의 중심에 닿은 빛은 축에 대해 대칭으로 반사된다.
## 더 나아가기
거울에서 물체까지의 거리 $a$, 상까지의 거리 $b$, 초점 거리 $f$는 다음을 만족한다. 허상이면 $b$가, 볼록거울이면 $f$가 음수다.
$$\frac1a+\frac1b=\frac1f$$`,
  lim: '빛이 축에 가깝고 거의 나란한 경우의 근사다. 공 모양 거울의 가장자리에 닿은 빛은 초점에서 조금 벗어나 상이 흐려지므로, 망원경에는 포물면 거울을 쓴다. 굽은 거울은 그림에서 보기 쉽게 모양을 과장했다.', next: ['lens'],
  terms: [['실상', 'real image', '빛이 실제로 모여 스크린에 맺힐 수 있는 상.'], ['허상', 'virtual image', '빛이 그곳에서 나온 것처럼 보이지만 실제로 모이지는 않는 상.'], ['초점', 'focal point', '나란한 빛이 반사된 뒤 모이거나, 그곳에서 퍼져 나온 것처럼 보이는 점.']],
  how: '빛은 거울 중심면에서 꺾이는 것으로 계산하고, 굽은 면은 그림으로만 나타냈다. C는 거울 면을 이루는 원의 중심이며 초점 거리의 2배 위치에 있다.' },
];
const Jn1 = (m, x) => Jn(m, x), ZC = {}, zeroR = (p) => (ZC[p.m + '-' + p.n] ||= zeroJ(p.m, p.n));
export default L0;

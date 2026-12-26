import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, lin, fx, sig, mod, exp, floor, round, log, fft, RNG, nm2rgb, css, cosh, sinh, asin, random, atan2 } from '../core/util.js';
const R = String.raw, HC = 1239.842;
const LINES = { H: ['수소', [[656.3, 1], [486.1, 0.7], [434, 0.45], [410.2, 0.3], [397, 0.2]]], He: ['헬륨', [[447.1, 0.5], [471.3, 0.2], [492.2, 0.3], [501.6, 0.5], [587.6, 1], [667.8, 0.6], [706.5, 0.4]]], Na: ['나트륨', [[498.3, 0.12], [568.8, 0.2], [589, 1], [589.6, 0.95], [616, 0.15]]], Ne: ['네온', [[540.1, 0.35], [585.2, 0.9], [588.2, 0.4], [594.5, 0.4], [603, 0.35], [609.6, 0.5], [614.3, 0.7], [621.7, 0.4], [626.6, 0.5], [633.4, 0.6], [638.3, 0.6], [640.2, 1], [650.7, 0.8], [659.9, 0.4], [667.8, 0.4], [692.9, 0.5], [703.2, 0.6]]], Hg: ['수은', [[404.7, 0.5], [435.8, 0.9], [546.1, 1], [577, 0.6], [579.1, 0.6]]] };
const fac = (n) => { let r = 1; for (let i = 2; i <= n; i++) r *= i; return r; };
const Lag = (k, a, x) => { if (k === 0) return 1; let p = 1, q = 1 + a - x; for (let i = 1; i < k; i++) [p, q] = [q, ((2 * i + 1 + a - x) * q - (i + a) * p) / (i + 1)]; return q; };
const Leg = (l, m, x) => { let p = 1; const s = sqrt(max(0, 1 - x * x)); for (let i = 1; i <= m; i++) p *= -(2 * i - 1) * s; if (l === m) return p; let q = x * (2 * m + 1) * p; for (let i = m + 2; i <= l; i++) [p, q] = [q, ((2 * i - 1) * x * q - (i + m - 1) * p) / (i - m)]; return q; };
export const Rnl = (n, l, r) => { const p = (2 * r) / n; return sqrt(((2 / n) ** 3 * fac(n - l - 1)) / (2 * n * fac(n + l))) * exp(-p / 2) * p ** l * Lag(n - l - 1, 2 * l + 1, p); };
export const Ylm = (l, m, c) => sqrt((((2 * l + 1) / (4 * PI)) * fac(l - m)) / fac(l + m)) * Leg(l, m, c);
// 구간별 상수 퍼텐셜의 투과율 (전달 행렬, ħ = m = 1)
export const Tk = (E, segs, Vr = 0) => { const kq = (V) => { const d = 2 * (E - V); return d >= 0 ? [sqrt(d), 0] : [0, sqrt(-d)]; }; const mul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]], add = (a, b) => [a[0] + b[0], a[1] + b[1]], div = (a, b) => { const d = b[0] ** 2 + b[1] ** 2; return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d]; }; const kr = kq(Vr); if (kr[0] === 0) return 0; let u = [1, 0], d = mul([0, 1], kr); for (let i = segs.length - 1; i >= 0; i--) { const [V, a] = segs[i]; let k = kq(V); if (hypot(...k) < 1e-9) k = [1e-9, 0]; const ka = [k[0] * a, k[1] * a], c = [cos(ka[0]) * cosh(ka[1]), -sin(ka[0]) * sinh(ka[1])], s = [sin(ka[0]) * cosh(ka[1]), cos(ka[0]) * sinh(ka[1])], n = add(mul(c, u), mul([-1, 0], div(mul(s, d), k))), m = add(mul(mul(k, s), u), mul(c, d)); u = n; d = m; } const k0 = kq(0), A = add(u, div(d, mul([0, 1], k0))); return ((4 * kr[0]) / k0[0]) / (A[0] ** 2 + A[1] ** 2); };
export class Wave1D { constructor(V, E, sig, x0, N = 512, L = 128) { Object.assign(this, { N, L, dx: L / N }); this.x = range(N, (i) => -L / 2 + i * this.dx); this.V = Float64Array.from(this.x, V); const k0 = sqrt(2 * E); this.k0 = k0; this.re = new Float64Array(N); this.im = new Float64Array(N); let s = 0; this.x.forEach((x, i) => { const a = exp(-((x - x0) ** 2) / (4 * sig * sig)); this.re[i] = a * cos(k0 * x); this.im[i] = a * sin(k0 * x); s += a * a * this.dx; }); const z = 1 / sqrt(s); for (let i = 0; i < N; i++) { this.re[i] *= z; this.im[i] *= z; } this.out = [0, 0]; this.k = range(N, (i) => (TAU / L) * (i < N / 2 ? i : i - N)); this.mask = Float64Array.from(this.x, (x) => { const e = L / 2 - abs(x); return e < 9 ? 1 - 0.09 * ((9 - e) / 9) ** 2 : 1; }); } step(h) { const { N, re, im, V, k } = this; if (h !== this.h) { this.h = h; this.a = Float64Array.from(V, (v) => cos((v * h) / 2)); this.b = Float64Array.from(V, (v) => -sin((v * h) / 2)); this.c = Float64Array.from(k, (q) => cos((q * q * h) / 2)); this.d = Float64Array.from(k, (q) => -sin((q * q * h) / 2)); } const m = (A, B) => { for (let i = 0; i < N; i++) { const r = re[i] * A[i] - im[i] * B[i]; im[i] = re[i] * B[i] + im[i] * A[i]; re[i] = r; } }; m(this.a, this.b); fft(re, im); m(this.c, this.d); fft(re, im, true); m(this.a, this.b); for (let i = 0; i < N; i++) { const q = this.mask[i]; if (q < 1) { const p = (re[i] ** 2 + im[i] ** 2) * this.dx; this.out[this.x[i] > 0 ? 1 : 0] += p * (1 - q * q); re[i] *= q; im[i] *= q; } } } prob(a, b) { let s = 0; for (let i = 0; i < this.N; i++) if (this.x[i] >= a && this.x[i] < b) s += (this.re[i] ** 2 + this.im[i] ** 2) * this.dx; return s; } }
export default [
{ id: 'spectrum', t: '원소의 지문, 선스펙트럼', en: 'line spectra', lv: 1, ib: ['E.1'],
  s: '기체 방전관의 빛을 분광기로 나누어 보고, 원소마다 다른 선의 위치로 미지 시료의 성분을 알아낸다.',
  sim: { still: true, ar: [1.08, 0.58], re: [], p: { e: ['시료', { H: '수소', He: '헬륨', Na: '나트륨', Ne: '네온', Hg: '수은', q: '미지 시료' }, 'H'], m: ['보는 방법', { e: '방출(방전관)', a: '흡수(기체를 통과한 백색광)' }, 'e'], r: ['기준 스펙트럼 함께 보기', true] }, acts: { '새 미지 시료': (s, p, api) => { const k = Object.keys(LINES), i = floor(random() * 5); let j = floor(random() * 4); if (j >= i) j++; s.q = [k[i], k[j]]; s.show = false; api.set('e', 'q'); }, '정답 확인': (s) => { s.show = true; } },
    init: () => ({ q: ['He', 'Hg'], show: false }), draw(g, s, p) { const r = g.R, n = p.r ? 5 : 0, H = r.h - 40, h0 = n ? H * 0.34 : H * 0.6, x0 = r.x + 52, w = r.w - 58, X = (l) => x0 + ((l - 380) / 345) * w; const strip = (y, h, L, ab) => { if (ab) for (let i = 0; i < w; i += 1) { const l = 380 + (345 * i) / w; g.re(x0 + i, y, 1.4, h, css(nm2rgb(l))); } else g.re(x0, y, w, h, '#000'); for (const [l, a] of L) { const x = X(l); if (x < x0 || x > x0 + w) continue; if (ab) g.re(x - 1.1, y, 2.4, h, `rgba(0,0,0,${0.45 + 0.55 * a})`); else { const c = nm2rgb(l, 0.6); g.re(x - 4, y, 8, h, css(c, 0.22 * a)); g.re(x - 1.2, y, 2.4, h, css(c, 0.35 + 0.65 * a)); } } }; const L = p.e === 'q' ? s.q.flatMap((k) => LINES[k][1]) : LINES[p.e][1]; g.tx(p.e === 'q' ? '미지' : LINES[p.e][0], r.x, r.y + 14 + h0 / 2, 'ink', 14, 'left', 'middle', 700); strip(r.y + 14, h0, L, p.m === 'a'); if (n) { const h = (H - h0 - 24) / 5 - 7; Object.values(LINES).forEach(([nm, l], i) => { const y = r.y + 14 + h0 + 20 + i * (h + 7); g.tx(nm, r.x, y + h / 2, 'ink', 12.5); strip(y, h, l, false); }); } for (let l = 400; l <= 700; l += 50) { g.ln(X(l), r.y + r.h - 24, X(l), r.y + r.h - 18, 'sub', 1.5); g.tx(String(l), X(l), r.y + r.h - 9, 'sub', 11.5, 'center'); } g.tx('nm', x0 - 8, r.y + r.h - 9, 'sub', 11.5, 'right'); },
    read(s, p) { return p.e === 'q' ? [['미지 시료의 성분', s.show ? s.q.map((k) => LINES[k][0]).join(', ') : '두 원소가 섞여 있음'], ['방법', '선의 위치를 기준과 비교']] : [['가장 센 선', LINES[p.e][1].reduce((a, b) => (b[1] > a[1] ? b : a))[0] + ' nm'], ['표시한 선의 수', String(LINES[p.e][1].length)]]; } },
  q: [['같은 원소의 방출선과 흡수선은 위치가 같은가?', '같다. 원자가 내놓을 수 있는 빛과 흡수할 수 있는 빛의 에너지가 같기 때문이다.'], ['햇빛 스펙트럼의 검은 선으로 태양 대기의 성분을 알 수 있는 이유는 무엇인가?', '태양 표면의 연속적인 빛이 대기를 지날 때 그곳의 원소가 자기 고유의 파장만 흡수하기 때문이다. 헬륨은 1868년 개기일식 때 태양 가장자리의 방출선에서 지구보다 먼저 발견되었다.']],
  x: R`## 직관
백열전구의 빛을 프리즘으로 나누면 무지개처럼 이어지지만, 네온사인의 빛을 나누면 몇 가닥의 선만 나타난다. 선의 위치는 원소마다 달라서 지문처럼 쓸 수 있다.
## 세 가지 스펙트럼
- 연속 스펙트럼: 뜨거운 고체나 짙은 기체가 내는 이어진 띠
- 방출 스펙트럼: 옅은 기체가 내는 밝은 선
- 흡수 스펙트럼: 연속적인 빛이 옅은 기체를 지난 뒤 생기는 검은 선
## 무엇을 뜻하는가
빛의 색은 빛알 하나의 에너지에 대응한다. 특정한 색만 나온다는 것은 원자가 에너지를 아무 값이나 주고받지 못하고 정해진 몇 가지 양만 주고받는다는 뜻이다. 불꽃 반응에서 나트륨이 노란색, 구리가 청록색을 내는 것도 같은 원리다.`,
  lim: '선의 위치만 다루었고, 왜 그 위치인지는 설명하지 않았다. 표시한 세기는 상대적인 대푯값이며 방전 조건에 따라 달라진다. 수소의 선이 규칙적인 간격을 이루는 이유는 보어 모형에서 설명한다.', next: ['bohr'],
  terms: [['스펙트럼', 'spectrum', '빛을 파장에 따라 나누어 늘어놓은 것.'], ['방출선', 'emission line', '원자가 에너지를 잃으며 내는 특정 파장의 빛.'], ['흡수선', 'absorption line', '원자가 특정 파장의 빛을 흡수해 생기는 어두운 선.']],
  how: '가시광선 영역의 주요 선만 골라 실제 파장 위치에 그렸다. 나트륨의 노란 선은 589.0 nm와 589.6 nm 두 개가 겹쳐 보인다.' },

{ id: 'bohr', t: '보어 모형과 에너지 준위', en: 'Bohr model', lv: 2, ib: ['E.1'],
  s: '전자가 준위 사이를 옮겨 갈 때 나오는 빛의 파장을 계산하고, 앞 단계에서 본 수소의 선이 어디에서 오는지 확인한다.',
  sim: { ar: [1.12, 0.56], re: ['n', 'm', 'Z', 'k'], p: { n: ['높은 준위 n', '', 2, 7, 1, 3], m: ['낮은 준위 n\'', '', 1, 6, 1, 2], k: ['과정', { e: '방출', a: '흡수' }, 'e'], Z: ['핵의 전하 Z', '', 1, 3, 1, 1] }, pre: [['Hα 붉은 선', { n: 3, m: 2, Z: 1 }], ['라이먼 α', { n: 2, m: 1, Z: 1 }], ['이온화에 가까움', { n: 7, m: 1, Z: 1 }]],
    E: (p) => 13.605693 * p.Z ** 2 * (1 / p.m ** 2 - 1 / p.n ** 2), init: () => ({}), step(s, p, dt) { if (s.t > 4.4) s.t = -dt; },
    draw(g, s, p) {
      const [A, B] = g.split(0.5), ok = p.n > p.m, E = this.E(p), lam = HC / E, vis = lam > 380 && lam < 750, c = vis ? css(nm2rgb(lam)) : 's5', cx = A.x + A.w / 2, cy = A.y + A.h / 2, S = min(A.w, A.h) / 2 - 6, r = (n) => S * (0.13 + 0.87 * ((n - 1) / 6) ** 1.25), t = s.t, up = p.k === 'a', t0 = 1.6, from = up ? p.m : p.n, to = up ? p.n : p.m, q = clamp((t - t0) / 0.3, 0, 1); for (let n = 1; n <= 7; n++) g.ci(cx, cy, r(n), null, n === p.n || n === p.m ? 'ink' : 'line', n === p.n || n === p.m ? 1.8 : 1); g.ci(cx, cy, 8, 's8'); g.tx(`+${p.Z}`, cx, cy, '#fff', 10.5, 'center', 'middle', 700); if (ok) { const R0 = r(from) + (r(to) - r(from)) * q, a = 0.6 + t * 1.1; const ex = cx + R0 * cos(a), ey = cy + R0 * sin(a); const wave = (d, sg) => { const P = []; for (let i = 0; i <= 60; i++) { const u = i / 60, l = 54 * u; P.push([cx + (R0 * 0 + d + l) * cos(-0.55), cy + (d + l) * sin(-0.55) + 7 * sin(u * TAU * clamp(3200 / lam, 1.4, 9)) * sin(PI * u)]); } g.pl(P, c, 3); }; if (up && t < t0) wave(S * 1.15 * (1 - t / t0), -1); if (!up && t > t0 + 0.15) wave((t - t0) * S * 0.55, 1); g.ci(ex, ey, 7, 's1', 'stage', 2); } else g.tx('n이 n\'보다 커야 한다', cx, cy - 30, 'ink', 14, 'center', 'middle', 700, true);
      const Z2 = p.Z ** 2, V = g.plot(B, { x: [0, 1], y: [-14.6 * Z2, 0.9 * Z2], xt: [], yl: '에너지 (eV)' }); for (let n = 1; n <= 7; n++) { const e = (-13.6057 * Z2) / n / n; g.ln(V.X(0.04), V.Y(e), V.X(0.72), V.Y(e), n === p.n || n === p.m ? 'ink' : 'sub/70', n === p.n || n === p.m ? 2.6 : 1.3); if (n < 4) g.tx(`n = ${n}`, V.X(0.75), V.Y(e) + (n === 3 ? 3 : 0), 'ink', 12); } g.ln(V.X(0.04), V.Y(0), V.X(0.72), V.Y(0), 's4', 1.5, [4, 3]); g.tx('이온화', V.X(0.75), V.Y(0) - 7, 'ink', 12); if (ok) { const a = V.Y((-13.6057 * Z2) / p.n ** 2), b = V.Y((-13.6057 * Z2) / p.m ** 2); g.ar(V.X(0.36), up ? b : a, V.X(0.36), up ? a : b, c, 3.5); g.tx(`${fx(E, 2)} eV`, V.X(0.33), (a + b) / 2, 'ink', 13, 'right', 'middle', 700, true); }
    },
    read(s, p) { if (p.n <= p.m) return [['전이', '선택할 수 없음', 'warn']]; const E = this.E(p), l = HC / E; return [['광자의 에너지', fx(E, 3) + ' eV'], ['파장', l < 1e4 ? fx(l, 1) + ' nm' : fx(l / 1000, 2) + ' μm'], ['빛의 종류', l < 380 ? '자외선' : l < 750 ? '가시광선' : '적외선'], ['계열', ['라이먼', '발머', '파셴', '브래킷', '푼트', '험프리스'][p.m - 1]]]; } },
  q: [['준위 번호가 커질수록 이웃한 준위의 간격은 어떻게 되는가?', '좁아진다. 에너지가 $1/n^2$에 비례해 0으로 다가가기 때문이다. 이 앱의 첫 화면에 있는 네 선이 그 간격이다.'], ['핵의 전하를 2로 바꾸면(He⁺) 같은 전이의 파장은 몇 배가 되는가?', '1/4배다. 에너지가 $Z^2$에 비례하기 때문이다.']],
  x: R`## 직관
줄에 정상파가 정해진 진동수에서만 생기듯, 원자 속 전자도 정해진 상태만 가질 수 있다. 상태 사이를 옮길 때 에너지 차이만큼을 광자 하나로 내놓거나 받는다.
## 원리
$$E_n=-\frac{13.6}{n^2}\ \text{eV},\qquad hf=\frac{hc}{\lambda}=E_\text{높은}-E_\text{낮은}$$
음의 부호는 속박되어 있다는 뜻이고, $n=1$에서 떼어 내려면 13.6 eV가 필요하다.
## 유도
보어는 각운동량이 양자화된다고 가정했다.
$$mvr=\frac{nh}{2\pi}$$
전기력이 구심력이라는 조건 $\dfrac{ke^2}{r^2}=\dfrac{mv^2}{r}$과 함께 풀면
$$r_n=\frac{n^2h^2}{4\pi^2mke^2}=n^2\times0.0529\ \text{nm},\qquad E_n=-\frac{ke^2}{2r_n}=-\frac{2\pi^2mk^2e^4}{n^2h^2}$$
가 된다. 드브로이 파장으로 보면 이 가정은 원둘레가 파장의 정수배라는 조건 $2\pi r=n\lambda$와 같다.
## 확인
$n=3\to2$에서 1.89 eV, 약 656 nm로 관측된 수소의 붉은 선과 맞는다.`,
  lim: '전자가 정해진 원 궤도를 돈다는 그림은 옳지 않다. 전자가 둘 이상인 원자의 스펙트럼, 선의 세기, 바닥상태의 각운동량이 0이라는 사실을 설명하지 못한다. 핵을 움직이지 않는 것으로 두어 파장이 실제보다 약 0.05% 짧게 계산된다.', next: ['hydrogen', 'matter-wave'],
  terms: [['에너지 준위', 'energy level', '속박된 계가 가질 수 있는 띄엄띄엄한 에너지 값.'], ['바닥상태', 'ground state', '에너지가 가장 낮은 상태.'], ['들뜬상태', 'excited state', '바닥상태보다 에너지가 높은 상태.'], ['이온화 에너지', 'ionization energy', '바닥상태의 전자를 떼어 내는 데 필요한 최소 에너지.']],
  how: '에너지와 파장은 정확한 식으로 계산한다. 궤도의 반지름은 $n^2$에 비례하지만 한 화면에 담기 위해 간격을 줄여 그렸다.' },

{ id: 'photoelectric', t: '광전효과', en: 'photoelectric effect', lv: 2, ib: ['E.2'],
  s: '빛의 세기와 진동수를 따로 바꾸어, 전자가 튀어나올지와 얼마나 많이 나오는지를 각각 무엇이 정하는지 구분한다.',
  sim: { ar: [1.12, 0.6], re: ['m'], p: { m: ['금속', { Cs: '세슘 2.1 eV', Na: '나트륨 2.3 eV', Zn: '아연 4.3 eV', Cu: '구리 4.7 eV' }, 'Na'], l: ['빛의 파장', 'nm', 150, 700, 5, 400], I: ['빛의 세기', '%', 0, 100, 5, 60], V: ['전극 사이의 전압', 'V', -5, 5, 0.1, 0.5] }, pre: [['문턱 아래, 강한 빛', { m: 'Na', l: 600, I: 100, V: 2 }], ['문턱 위, 약한 빛', { m: 'Na', l: 400, I: 15, V: 2 }], ['정지 전압 근처', { m: 'Na', l: 400, I: 60, V: -0.8 }]], W: { Cs: 2.1, Na: 2.3, Zn: 4.3, Cu: 4.7 },
    init: () => ({ e: [], ph: [], a: 0, b: 0, g: new RNG(2) }), I: (V, K, r) => (K <= 0 ? 0 : V >= 0 ? r : V <= -K ? 0 : r * (1 + V / K) ** 1.5), step(s, p, dt) { const Ep = HC / p.l, K = Ep - this.W[p.m], g = s.g, rate = (p.I / 100) * 34 * (3 / Ep); s.a += rate * dt; while (s.a > 1) { s.a--; s.ph.push({ y: g.u() * 0.76 + 0.12, u: 0 }); } for (const q of s.ph) q.u += dt * 1.9; const hit = s.ph.filter((q) => q.u >= 1); s.ph = s.ph.filter((q) => q.u < 1); for (const q of hit) if (K > 0 && g.u() < 0.6) s.e.push({ x: 0, y: q.y, k: K * (1 - g.u() ** 1.6 * 0.95), v: 0, d: 1 }); for (const e of s.e) { const w = e.k + p.V * e.x; if (w <= 0.0001) e.d = -1; e.x += e.d * sqrt(max(w, 0.02)) * 0.42 * dt; } s.e = s.e.filter((e) => e.x < 1 && e.x >= 0); if (s.e.length > 160) s.e.splice(0, 40); },
    draw(g, s, p) {
      const Ep = HC / p.l, W = this.W[p.m], K = Ep - W, [A, B] = g.rows(g.R, [0.44, 0.56]), x0 = A.x + A.w * 0.2, x1 = A.x + A.w * 0.86, y0 = A.y + 8, h = A.h - 16, c = p.l < 380 ? 's7' : css(nm2rgb(p.l)); g.re(x0 - 26, y0, x1 - x0 + 52, h, 'grid/50', 'line', 1.4, 18); g.re(x0 - 9, y0 + h * 0.08, 9, h * 0.84, 'sub'); g.re(x1, y0 + h * 0.08, 9, h * 0.84, 'sub'); if (p.I) g.pl([[x0 + (x1 - x0) * 0.62, y0 - 6], [x0 + (x1 - x0) * 0.92, y0 - 6], [x0, y0 + h * 0.9], [x0, y0 + h * 0.1]], null, 0, { fill: c, close: true }); g.al(0.72, () => { if (p.I) g.pl([[x0 + (x1 - x0) * 0.62, y0 - 6], [x0 + (x1 - x0) * 0.92, y0 - 6], [x0, y0 + h * 0.9], [x0, y0 + h * 0.1]], null, 0, { fill: 'stage', close: true }); }); for (const q of s.ph) { const X = x0 + (x1 - x0) * 0.77 * (1 - q.u), Y = y0 - 6 + (h * q.y + 6) * q.u; g.ci(X, Y, 4, c, 'ink', 0.8); } for (const e of s.e) g.ci(x0 + (x1 - x0) * e.x, y0 + h * e.y, 3.8, 's1', 'stage', 1); g.tx(p.V >= 0 ? '−' : '+', x0 - 18, y0 + h / 2, 'ink', 18, 'center', 'middle', 700); g.tx(p.V >= 0 ? '+' : '−', x1 + 19, y0 + h / 2, 'ink', 18, 'center', 'middle', 700); if (K <= 0) g.tx('전자가 나오지 않음', (x0 + x1) / 2, y0 + h - 14, 'ink', 14, 'center', 'middle', 700, true);
      const [P, Q] = g.cols(B, [1, 1], 10), r = ((p.I / 100) * 3) / Ep, V = g.plot(P, { x: [-5, 5], y: [0, 1.35], xl: '전압 (V)', yl: '광전류(상대값)', noy: true }); V.fn((v) => this.I(v, K, r), 's2', 2.6); V.dot(p.V, this.I(p.V, K, r), 's2', 6); if (K > 0 && K < 5) V.vl(-K, 'sub', '−V_s'); const f1 = 2, U = g.plot(Q, { x: [0, f1], y: [-5, 5], xl: '진동수 (10^{15} Hz)', yl: 'K_{max} (eV)' }); U.cv([[W / 4.135667, 0], [f1, f1 * 4.135667 - W]], 's1', 2.6); U.cv([[0, -W], [W / 4.135667, 0]], 's1', 1.5, [4, 4]); U.dot(Ep / 4.135667, max(K, K), K > 0 ? 's1' : 's8', 6);
    },
    read(s, p) { const Ep = HC / p.l, K = Ep - this.W[p.m]; return [['광자의 에너지 hf', fx(Ep, 2) + ' eV'], ['일함수 Φ', fx(this.W[p.m], 1) + ' eV'], ['최대 운동 에너지', K > 0 ? fx(K, 2) + ' eV' : '방출 없음', K > 0 ? '' : 'warn'], ['정지 전압 V_s', K > 0 ? fx(K, 2) + ' V' : '–']]; } },
  q: [['문턱 진동수보다 낮은 빛을 최대 세기로 오래 비추면 전자가 나오는가?', '나오지 않는다. 광자 하나의 에너지가 일함수보다 작으면 광자가 아무리 많아도 전자 하나를 떼어 낼 수 없다. 파동으로만 보면 에너지가 쌓여 언젠가 나와야 한다.'], ['빛의 세기를 2배로 하면 정지 전압은 달라지는가?', '달라지지 않는다. 튀어나오는 전자의 수만 늘어난다. 정지 전압은 전자 하나의 최대 운동 에너지, 곧 진동수로 정해진다.']],
  x: R`## 직관
자판기에 동전을 넣을 때, 가격보다 작은 동전은 아무리 많이 넣어도 하나씩만 판정되면 물건이 나오지 않는다. 빛도 $hf$짜리 알갱이로 하나씩 전자와 만난다.
## 원리
$$E_\text{max}=hf-\Phi$$
$\Phi$는 전자를 금속에서 떼어 내는 데 필요한 최소 에너지다. $hf_0=\Phi$인 $f_0$를 문턱 진동수라 한다. 역전압을 걸어 전류가 0이 되는 정지 전압은 $eV_s=E_\text{max}$이다.
## 그래프
$E_\text{max}$를 $f$에 대해 그리면 금속의 종류와 무관하게 기울기가 $h$인 직선이고, 세로축 절편이 $-\Phi$다. 밀리컨이 이 기울기로 $h$를 측정했다.
## 파동설로 설명되지 않는 것
1. 문턱 진동수가 있다.
2. 최대 운동 에너지가 세기와 무관하다.
3. 약한 빛에서도 즉시 전자가 나온다.
## 콤프턴 산란
X선이 전자와 부딪혀 파장이 길어지는 현상은 광자가 운동량 $p=h/\lambda$도 가진다는 증거다.
$$\Delta\lambda=\frac{h}{m_ec}(1-\cos\theta)$$`,
  lim: '일함수는 표면 상태와 결정면에 따라 달라지는 대푯값이다. 전류–전압 곡선의 중간 모양은 개략적이며, 두 전극의 일함수 차이(접촉 전위)를 무시했다. 매우 강한 레이저에서는 광자 여러 개를 동시에 흡수할 수도 있다.', next: ['matter-wave', 'wigner'],
  terms: [['광자', 'photon', '에너지 $hf$, 운동량 $h/\\lambda$를 가진 빛의 알갱이.'], ['일함수', 'work function', '금속 표면에서 전자를 떼어 내는 데 필요한 최소 에너지.'], ['정지 전압', 'stopping potential', '광전류를 0으로 만드는 역방향 전압.'], ['콤프턴 산란', 'Compton scattering', '광자가 전자와 충돌해 에너지를 잃고 파장이 길어지는 현상.']],
  how: '전자의 최대 운동 에너지는 정확한 식으로, 방출 시점과 개별 에너지는 난수로 정한다. 광자의 수는 세기를 $hf$로 나눈 값에 비례한다.' },

{ id: 'matter-wave', t: '물질파와 전자 이중 슬릿', en: 'matter waves', lv: 2, ib: ['E.2'],
  s: '전자를 하나씩 보내도 점이 쌓이면 간섭 무늬가 되는 것을 보고, 어느 슬릿을 지났는지 알아내면 무늬가 사라지는 것을 확인한다.',
  sim: { ar: [1.08, 0.58], re: ['U', 'd', 'w'], p: { U: ['가속 전압', 'V', 20, 500, 10, 100], d: ['슬릿 간격', 'nm', 30, 120, 5, 60], w: ['지나간 슬릿을 측정', false], n: ['초당 전자 수', '', 1, 3, 1, 2, { fmt: (v) => ['20개', '200개', '2000개'][v - 1] }] },
    lam: (U) => 1.2264261 / sqrt(U), I(x, p) { const l = this.lam(p.U), s = (x * 1e-3) / 1, b = p.d / 3.5, q = (PI * b * s) / l, e = abs(q) < 1e-9 ? 1 : (sin(q) / q) ** 2; return e * (p.w ? 0.5 : cos((PI * p.d * s) / l) ** 2); }, init: () => ({ g: new RNG(floor(random() * 1e6)), H: new Float64Array(100), N: 0, nw: [], a: 0, cl: 1 }), theme(s) { s.redo = 1; },
    step(s, p, dt) { s.a += [20, 200, 2000][p.n - 1] * dt; while (s.a > 1 && s.N < 60000) { s.a--; let x, k = 0; do x = s.g.u() * 16 - 8; while (s.g.u() > this.I(x, p) && k++ < 999); s.nw.push([x, s.g.u()]); s.H[min(99, floor(((x + 8) / 16) * 100))]++; s.N++; } },
    draw(g, s, p) { const [A, B] = g.rows(g.R, [0.56, 0.44]), V = g.plot(B, { x: [-8, 8], y: [0, 1.15], xl: '스크린 위의 위치 (mm), 거리 1 m', yl: '도착한 전자의 분포' }), r = { x: V.b.x, y: A.y, w: V.b.w, h: A.h }, d = g.d; if (!s.cv || s.cv.width !== round(r.w * d) || s.cl) { s.cv = document.createElement('canvas'); s.cv.width = round(r.w * d); s.cv.height = round(r.h * d); s.cx = s.cv.getContext('2d'); s.cl = 0; } s.cx.fillStyle = 'rgba(120,235,180,.8)'; const z = 1.5 * d; for (const q of s.nw) s.cx.fillRect(((q[0] + 8) / 16) * s.cv.width, q[1] * s.cv.height, z, z); s.nw = []; g.re(r.x, r.y, r.w, r.h, '#06130d'); g.c.drawImage(s.cv, r.x, r.y, r.w, r.h); g.tx(`전자 ${s.N}개`, r.x + 8, r.y + 14, '#d9ffe9', 13, 'left', 'middle', 700); let nr = 0; for (let x = -8; x < 8; x += 0.02) nr += this.I(x, p) * 0.02; const bw = 0.16, tp = p.w ? 2 : 1; for (let i = 0; i < 100; i++) g.re(V.X(-8 + i * bw) + 0.3, V.Y(0), bw * V.sx - 0.6, V.Y(min(1.15, (s.H[i] / (s.N || 1) / bw) * nr * tp)) - V.Y(0), 's3/60'); V.fn((x) => this.I(x, p) * tp, 's1', 2.2); },
    read(s, p) { const l = this.lam(p.U); return [['드브로이 파장', fx(l, 4) + ' nm'], ['무늬 간격 λL/d', fx((l / p.d) * 1000, 2) + ' mm'], ['전자의 속력', sig(5.93097e5 * sqrt(p.U), 3) + ' m/s'], ['슬릿 간격 / 파장', fx(p.d / l, 0) + '배']]; } },
  q: [['전자를 하나씩 간격을 두고 보내는데 무엇과 간섭하는가?', '다른 전자가 아니라 자기 자신의 두 경로와 간섭한다. 각 전자의 도착 확률이 두 슬릿을 지나는 파동을 더한 뒤 제곱한 값으로 정해진다.'], ['가속 전압을 4배로 하면 무늬 간격은 어떻게 되는가?', '절반이 된다. 운동량이 $\\sqrt{U}$에 비례해 2배가 되고 파장이 절반이 되기 때문이다.']],
  x: R`## 직관
전자는 스크린에 항상 점 하나로 도착한다. 그러나 어디에 도착할지는 파동의 규칙을 따른다. 점 몇 개로는 무작위처럼 보이지만 수천 개가 쌓이면 간섭 무늬가 드러난다.
## 드브로이 관계
$$\lambda=\frac hp$$
빛에서 성립하는 $p=h/\lambda$를 모든 입자로 확장한 것이다. 전압 $U$로 가속한 전자는 $\frac{p^2}{2m}=eU$이므로
$$\lambda=\frac{h}{\sqrt{2meU}}\approx\frac{1.226\ \text{nm}}{\sqrt{U/\text{V}}}$$
이다. 100 V에서 약 0.12 nm로 결정의 원자 간격과 비슷해, 결정에 의한 전자 회절로 처음 확인되었다. 야구공의 파장은 $10^{-34}$ m 정도여서 회절을 볼 수 없다.
## 확률 해석
두 슬릿의 진폭을 $\psi_1,\psi_2$라 하면
$$P=|\psi_1+\psi_2|^2=|\psi_1|^2+|\psi_2|^2+2\,\mathrm{Re}(\psi_1^*\psi_2)$$
이고 마지막 항이 간섭이다. 어느 슬릿인지 구별할 수 있는 흔적이 남으면 두 경우가 더 이상 겹치지 않아 이 항이 사라지고 $P=|\psi_1|^2+|\psi_2|^2$이 된다.`,
  lim: '스크린이 충분히 멀고 전자빔의 에너지가 균일하다고 가정했다. 파동이 시간에 따라 어떻게 움직이는지는 슈뢰딩거 방정식이 정한다. 파동함수가 무엇을 뜻하는지에 대해서는 여러 해석이 있으나, 예측하는 확률은 같다.', next: ['tunneling', 'path-integral'],
  terms: [['물질파', 'matter wave', '운동량을 가진 모든 입자에 대응하는 파동. 드브로이 파라고도 한다.'], ['파동–입자 이중성', 'wave–particle duality', '하나의 대상이 실험에 따라 파동과 입자의 성질을 보이는 것.'], ['확률 진폭', 'probability amplitude', '절댓값의 제곱이 확률이 되는 복소수.']],
  how: '이론적 확률분포에서 난수로 도착 위치를 뽑는다. 슬릿 폭은 간격의 1/3.5로 두었고 전자의 상대론적 효과는 무시했다(500 V에서 0.05% 미만).' },

{ id: 'tunneling', t: '슈뢰딩거 방정식과 터널링', en: 'Schrödinger equation and tunnelling', lv: 3, ib: [],
  s: '파동 묶음을 장벽에 부딪혀 일부가 통과하는 과정을 직접 계산하고, 투과 확률이 장벽의 높이와 폭에 얼마나 민감한지 측정한다.',
  sim: { ar: [1.0, 0.54], re: true, p: { k: ['퍼텐셜', { b: '장벽', s: '계단', w: '우물', d: '이중 장벽' }, 'b'], E: ['평균 에너지 E', '', 0.3, 3, 0.02, 1], V: ['퍼텐셜의 크기 V_0', '', 0.2, 3, 0.02, 1.2], a: ['폭 a', '', 0.5, 6, 0.1, 1.5, { if: (p) => p.k !== 's' }], r: ['실수부 표시', true] }, pre: [['터널링', { k: 'b', E: 1, V: 1.2, a: 1.5 }], ['고전적으로 통과할 경우', { k: 'b', E: 1.6, V: 1.2, a: 3 }], ['공명 투과', { k: 'd', E: 0.94, V: 2, a: 0.8 }]],
    seg: (p) => ({ b: [[p.V, p.a]], s: [], w: [[-p.V, p.a]], d: [[p.V, p.a], [0, 3], [p.V, p.a]] }[p.k]), init(p) { const sg = this.seg(p), Vr = p.k === 's' ? p.V : 0, E = [0]; sg.forEach((q) => E.push(E[E.length - 1] + q[1])); const f = (x) => { if (p.k === 's') return x >= 0 ? p.V : 0; for (let i = 0; i < sg.length; i++) if (x >= E[i] && x < E[i + 1]) return sg[i][0]; return 0; }, sm = (x) => { let s = 0; for (let i = 0; i < 5; i++) s += f(x + (0.25 * (i - 2)) / 5) / 5; return s; }, W = new Wave1D(sm, p.E, 5, -24), k0 = sqrt(2 * p.E); let T = 0, N = 0; for (let k = max(0.02, k0 - 0.5); k < k0 + 0.5; k += 0.004) { const w = exp(-2 * 25 * (k - k0) ** 2); T += w * Tk((k * k) / 2, sg, Vr); N += w; } return { W, end: E[E.length - 1], T0: Tk(p.E, sg, Vr), Tav: T / N, stop: (24 + 46) / k0 + 12 }; },
    step(s, p, dt, api) { const T = dt * 11, n = Math.ceil(T / 0.05); for (let i = 0; i < n; i++) s.W.step(T / n); s.u = (s.u || 0) + T; if (s.u > s.stop + 60) api.stop(); },
    draw(g, s, p) { const W = s.W, V = g.plot(g.R, { x: [-55, 55], y: [-0.1, 0.19], xl: '위치 x (ħ = m = 1 단위)', yl: '|ψ|²', yt: [[0], [0.05], [0.1], [0.15]] }), k = 0.055, x1 = s.end; const Vx = (v) => v * k; if (p.k === 's') g.re(V.X(0), V.Y(0), V.X(55) - V.X(0), V.Y(Vx(p.V)) - V.Y(0), 's4/35', 's4', 1.4); else { let x = 0; for (const [v, a] of this.seg(p)) { if (v) g.re(V.X(x), V.Y(0), max(1.5, a * V.sx), V.Y(Vx(v)) - V.Y(0), 's4/40', 's4', 1.4); x += a; } } V.hl(Vx(p.E), 's8', 'E', [6, 4], 'left'); const P = W.x.map((x, i) => [x, W.re[i] ** 2 + W.im[i] ** 2]).filter((q) => abs(q[0]) < 55); V.cl(() => g.pl([[V.X(-55), V.Y(0)], ...P.map((q) => [V.X(q[0]), V.Y(q[1])]), [V.X(55), V.Y(0)]], null, 0, { fill: 's1/28', close: true })); if (p.r) V.cv(W.x.map((x, i) => [x, W.re[i] * 0.24]).filter((q) => abs(q[0]) < 55), 's3', 1.2); V.cv(P, 's1', 2.4); g.leg([['확률밀도', 's1'], ...(p.r ? [['파동함수의 실수부', 's3']] : []), ['퍼텐셜', 's4']], V.b.x + V.b.w, V.b.y - 11, 'right'); },
    read(s, p) { const W = s.W, R0 = W.prob(-99, 0) + W.out[0], T = W.prob(s.end, 99) + W.out[1]; return [['오른쪽에 있을 확률', fx(T * 100, 1) + '%'], ['왼쪽에 있을 확률', fx(R0 * 100, 1) + '%'], ['이론값(묶음 평균)', fx(s.Tav * 100, 1) + '%'], ['에너지 E의 평면파', fx(s.T0 * 100, 1) + '%']]; } },
  q: [['장벽의 폭을 1.5에서 3으로 2배 늘리면 투과 확률은 절반이 되는가?', '훨씬 더 줄어든다. $T\\approx e^{-2\\kappa a}$로 폭에 대해 지수적으로 감소한다. 이 민감성이 원자 하나의 높이를 구별하는 주사 터널링 현미경의 원리다.'], ['에너지가 장벽보다 높으면 항상 100% 통과하는가?', '아니다. 일부가 반사된다. 고전 입자와 달리 파동은 퍼텐셜이 급하게 변하는 곳에서 반사된다. 폭이 반파장의 정수배일 때만 완전히 투과한다.']],
  x: R`## 직관
고전적인 공은 에너지가 부족하면 언덕을 넘지 못한다. 파동함수는 언덕 안에서 갑자기 0이 되지 못하고 지수적으로 줄어들며 스며든다. 언덕이 얇으면 반대편까지 남은 진폭이 있어 그곳에서 발견될 수 있다.
## 방정식
$$i\hbar\frac{\partial\psi}{\partial t}=\left[-\frac{\hbar^2}{2m}\frac{\partial^2}{\partial x^2}+V(x)\right]\psi$$
$E$가 정해진 정상 상태에서는 $-\dfrac{\hbar^2}{2m}\psi''+V\psi=E\psi$이다.
## 장벽 투과의 유도
장벽 밖에서 $k=\sqrt{2mE}/\hbar$, 안에서 $\kappa=\sqrt{2m(V_0-E)}/\hbar$이다. 경계에서 $\psi$와 $\psi'$이 연속이라는 조건 네 개를 풀면
$$\begin{aligned}T&=\left[1+\frac{V_0^2\sinh^2\kappa a}{4E(V_0-E)}\right]^{-1}\\&\approx\frac{16E(V_0-E)}{V_0^2}e^{-2\kappa a}\quad(\kappa a\gg1)\end{aligned}$$
이다. 천천히 변하는 퍼텐셜에서는 $T\sim\exp\left(-\frac2\hbar\int\sqrt{2m(V-E)}\,dx\right)$로 확장된다(WKB 근사).
## 확률의 보존
$|\psi|^2$의 전체 적분은 변하지 않는다. 연속 방정식 $\partial_t|\psi|^2+\partial_xj=0$에서 $j=\frac{\hbar}{m}\mathrm{Im}(\psi^*\psi')$이다.
## 나타나는 곳
알파 붕괴, 별의 핵융합, 플래시 메모리, 터널 다이오드가 모두 이 현상을 쓴다.`,
  lim: '비상대론적 입자 하나, 1차원, 시간에 따라 변하지 않는 퍼텐셜을 가정했다. 파동 묶음에는 여러 에너지가 섞여 있어 투과 확률이 평면파의 값과 다르다. 높은 에너지 성분이 더 잘 통과하므로 투과된 묶음은 평균적으로 더 빠르다.', next: ['path-integral', 'gamow', 'band-formation'],
  terms: [['파동함수', 'wave function', '계의 양자 상태를 나타내는 복소 함수. $|\\psi|^2$이 확률밀도다.'], ['터널링', 'tunnelling', '고전적으로 금지된 영역을 양자 입자가 통과하는 현상.'], ['정상 상태', 'stationary state', '확률밀도가 시간에 따라 변하지 않는, 에너지가 정해진 상태.'], ['공명 투과', 'resonant tunnelling', '두 장벽 사이의 준속박 상태와 에너지가 맞을 때 투과율이 크게 높아지는 현상.']],
  how: '512개 격자점에서 분할 연산자 푸리에 방법으로 적분한다. 가장자리에서 흡수한 확률은 해당 방향의 확률에 더한다. 이론값은 전달 행렬로 구한 투과율을 묶음의 운동량 분포로 평균한 값이다.' },

{ id: 'hydrogen', t: '수소 원자의 오비탈', en: 'hydrogen orbitals', lv: 3, ib: [],
  s: '양자수 세 개를 바꾸며 전자의 확률 분포가 어떤 모양과 마디를 갖는지 보고, 보어 궤도와 무엇이 다른지 비교한다.',
  sim: { still: true, ar: [1.2, 0.56], p: { n: ['주양자수 n', '', 1, 6, 1, 3], l: ['궤도 양자수 l', '', 0, 5, 1, 1], m: ['자기 양자수 |m|', '', 0, 5, 1, 0], v: ['표시', { d: '확률밀도', s: '파동함수의 부호' }, 'd'] }, pre: [['1s', { n: 1, l: 0, m: 0 }], ['2p', { n: 2, l: 1, m: 0 }], ['3d', { n: 3, l: 2, m: 0 }], ['보어 궤도와 비교 (n=5, l=4)', { n: 5, l: 4, m: 4 }]],
    on(s, p, k, api) { if (p.l > p.n - 1) api.set('l', p.n - 1); else if (p.m > p.l) api.set('m', p.l); }, init: () => ({}), draw(g, s, p) { const l = min(p.l, p.n - 1), m = min(p.m, l), key = [p.n, l, m, p.v].join(), N = 140, L = p.n * p.n * 1.75 + 4.5; if (s.key !== key) { s.key = key; s.F = new Float32Array(N * N); let M = 0; for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { const x = -L + (2 * L * (i + 0.5)) / N, z = -L + (2 * L * (j + 0.5)) / N, r = hypot(x, z), a = Rnl(p.n, l, r) * Ylm(l, m, z / r) * (x < 0 && m % 2 ? -1 : 1); s.F[j * N + i] = a; M = max(M, abs(a)); } for (let i = 0; i < N * N; i++) { const q = s.F[i] / M; s.F[i] = p.v === 'd' ? abs(q) ** 0.9 : Math.sign(q) * abs(q) ** 0.6; } } const [A, B] = g.split(0.66), z = min(A.w, A.h), r = { x: A.x + (A.w - z) / 2, y: A.y, w: z, h: z }; g.field(s.F, N, N, r, p.v === 'd' ? { map: 'seq', lo: 0, hi: 1 } : { map: 'div', lo: -1, hi: 1 }); g.re(r.x, r.y, z, z, null, 'line', 1); const sc = z / 2 / L, bar = p.n < 2 ? 2 : p.n < 4 ? 5 : 20; g.ln(r.x + 10, r.y + z - 12, r.x + 10 + bar * sc, r.y + z - 12, 'ink', 3); g.tx(`${bar} a_0`, r.x + 10, r.y + z - 25, 'ink', 12, 'left', 'middle', 600, true); g.tx('z', r.x + z / 2 + 8, r.y + 12, 'ink', 13); g.ln(r.x + z / 2, r.y + 4, r.x + z / 2, r.y + 20, 'ink', 1.4); const P = lin(0, L * 1.25, 320).map((q) => [q, (q * Rnl(p.n, l, q)) ** 2]), V = g.plot(B, { x: [0, L * 1.25], y: [0, max(...P.map((q) => q[1])) * 1.15], xl: '핵에서의 거리 r (a_0)', yl: '거리 r에서 발견될 확률밀도 r²R²' }); V.cv(P, 's1', 2.5); V.vl(p.n ** 2, 's4', '보어 반지름 n²a_0'); V.vl((3 * p.n * p.n - l * (l + 1)) / 2, 's2', '평균', [4, 4], false); },
    read(s, p) { const l = min(p.l, p.n - 1); return [['에너지', fx(-13.6057 / p.n ** 2, 3) + ' eV'], ['평균 거리 ⟨r⟩', fx((3 * p.n * p.n - l * (l + 1)) / 2, 1) + ' a_0'], ['마디: 지름 / 각', `${p.n - l - 1} / ${l}`], ['각운동량의 크기', fx(sqrt(l * (l + 1)), 2) + ' ħ']]; } },
  q: [['1s 상태의 각운동량은 얼마인가? 보어 모형의 예측과 같은가?', '0이다. 보어 모형은 $\\hbar$를 예측하므로 틀렸다. 전자는 핵 둘레를 돌고 있는 것이 아니다.'], ['n이 크고 l = n − 1이면 확률 분포는 어떤 모양에 가까워지는가?', '반지름 $n^2a_0$ 근처의 고리에 모인다. 양자수가 클 때 고전적인 원 궤도에 가까워지는 대응 원리의 예다.']],
  x: R`## 직관
전자는 핵 둘레에 퍼진 3차원 정상파다. 줄의 정상파가 마디 수로 구별되듯, 오비탈은 지름 방향과 각 방향의 마디 수로 구별된다.
## 변수 분리
구대칭 퍼텐셜 $V=-\dfrac{ke^2}{r}$에서 $\psi=R(r)Y_l^m(\theta,\phi)$로 나누면 각 부분은 각운동량의 고유함수가 된다.
$$\hat L^2Y_l^m=l(l+1)\hbar^2Y_l^m,\qquad \hat L_zY_l^m=m\hbar Y_l^m$$
$u=rR$로 두면 지름 방정식은 1차원 문제와 같아진다.
$$-\frac{\hbar^2}{2m_e}u''+\left[-\frac{ke^2}{r}+\frac{l(l+1)\hbar^2}{2m_er^2}\right]u=Eu$$
괄호 안의 둘째 항이 원심력 장벽이다. $r\to\infty$에서 0이 되는 해는 다음 에너지에서만 존재한다.
$$E_n=-\frac{13.6\ \text{eV}}{n^2},\qquad n=1,2,\dots;\quad l=0,\dots,n-1;\quad m=-l,\dots,l$$
## 축퇴
에너지가 $l$에 무관한 것은 $1/r$ 퍼텐셜에만 있는 추가 대칭(라플라스–룽게–렌츠 벡터) 때문이다. 스핀까지 세면 축퇴도는 $2n^2$이다. 다른 전자가 핵을 가리는 원자에서는 이 축퇴가 풀려 주기율표의 순서가 정해진다.`,
  lim: '핵이 고정된 점전하이고 전자가 하나이며 비상대론적이라고 가정했다. 스핀–궤도 결합과 상대론적 보정은 준위를 약 $\\alpha^2\\sim10^{-4}$ 비율로 가른다(미세 구조). 2s와 2p의 작은 차이(램 이동)는 양자전기역학이 있어야 설명된다.', next: ['bell', 'path-integral'],
  terms: [['오비탈', 'orbital', '원자 속 전자 하나의 공간 파동함수.'], ['양자수', 'quantum number', '상태를 지정하는 이산적인 값. 보존량의 고윳값에 대응한다.'], ['축퇴', 'degeneracy', '서로 다른 상태가 같은 에너지를 갖는 것.'], ['구면 조화 함수', 'spherical harmonics', '구면 위의 정상파. 각운동량의 고유함수다.']],
  how: '정확한 해(연관 라게르·르장드르 함수)를 핵을 지나는 단면에서 계산한다. 옅은 부분이 보이도록 밝기를 압축했다. $m\\ne0$이면 실수 조합의 단면이다.' },

{ id: 'bell', t: '얽힘과 벨 부등식', en: 'entanglement and Bell inequality', lv: 4, ib: [],
  s: '얽힌 두 입자의 측정 결과를 모아 상관을 계산하고, 미리 정해진 값을 나눠 가진다는 어떤 설명으로도 이 상관을 만들 수 없음을 확인한다.',
  sim: { ar: [1.12, 0.56], re: ['q', 'k'], p: { q: ['측정 각도의 간격 θ', '°', 0, 90, 1, 45], k: ['세계의 모형', { q: '양자역학', h: '국소 숨은 변수' }, 'q'], n: ['측정 속도', '', 1, 3, 1, 2, { fmt: (v) => ['느리게', '보통', '빠르게'][v - 1] }] },
    init: () => ({ C: [[0, 0], [0, 0], [0, 0], [0, 0]], g: new RNG(floor(random() * 1e6)), a: 0, L: null, N: 0 }), one(s, p) { const g = s.g, t = p.q * DEG, i = g.i(2), j = g.i(2), a = i ? 2 * t : 0, b = j ? 3 * t : t; let A, B; if (p.k === 'q') { A = g.u() < 0.5 ? 1 : -1; B = g.u() < (1 - A * cos(a - b)) / 2 ? 1 : -1; if (A === 1) B = g.u() < sin((a - b) / 2) ** 2 ? 1 : -1; else B = g.u() < cos((a - b) / 2) ** 2 ? 1 : -1; } else { const l = g.u() * TAU; A = cos(a - l) >= 0 ? 1 : -1; B = cos(b - l) >= 0 ? -1 : 1; } const c = s.C[i * 2 + j]; c[0] += A * B; c[1]++; s.N++; s.L = [i, j, A, B, s.t]; },
    step(s, p, dt) { s.a += [4, 150, 4000][p.n - 1] * dt; while (s.a > 1 && s.N < 400000) { s.a--; this.one(s, p); } }, S(s) { const E = s.C.map((c) => (c[1] ? c[0] / c[1] : 0)), v = s.C.map((c, i) => (c[1] ? (1 - E[i] ** 2) / c[1] : 1)); return { E, S: abs(E[0] - E[1] + E[2] + E[3]), e: sqrt(v[0] + v[1] + v[2] + v[3]) }; },
    draw(g, s, p) { const [A, B] = g.rows(g.R, [0.42, 0.58]), t = p.q * DEG, cy = A.y + A.h * 0.46, r = min(A.h * 0.3, A.w * 0.13), xa = A.x + r + 14, xb = A.x + A.w - r - 14, cx = A.x + A.w / 2; g.ln(xa + r + 6, cy, cx - 16, cy, 'line', 1.6, [5, 5]); g.ln(cx + 16, cy, xb - r - 6, cy, 'line', 1.6, [5, 5]); g.ci(cx, cy, 13, 's7', 'stage', 2); g.tx('얽힌 쌍', cx, cy + 27, 'ink', 12, 'center'); const k = s.L, on = k && s.t - k[4] < 0.4; const D = (x, an, nm, sel, out) => { g.ci(x, cy, r, 'grid/70', 'line', 1.4); an.forEach((a, i) => { const c = on && sel === i ? 's2' : 'sub/60', X = r * 0.95 * sin(a), Y = r * 0.95 * cos(a); g.ar(x - X, cy + Y, x + X, cy - Y, c, on && sel === i ? 3.4 : 1.8); }); g.tx(nm, x, cy - r - 12, 'ink', 13, 'center', 'middle', 700); if (on) g.tx(out > 0 ? '+1' : '−1', x, cy + r + 15, out > 0 ? 's8' : 's1', 17, 'center', 'middle', 700); }; D(xa, [0, 2 * t], '앨리스', on ? k[0] : -1, k?.[2]); D(xb, [t, 3 * t], '밥', on ? k[1] : -1, k?.[3]);
      const V = g.plot(B, { x: [0, 90], y: [0, 3.05], xt: [[0], [22.5, '22.5'], [45], [67.5, '67.5'], [90]], xl: '각도 간격 θ (°)', yl: '|S| = |E(a,b) − E(a,b′) + E(a′,b) + E(a′,b′)|' }), q = (d) => abs(3 * cos(d * DEG) - cos(3 * d * DEG)), h = (d) => { const e = (x) => { x = mod(x * DEG, TAU); if (x > PI) x = TAU - x; return -1 + (2 * x) / PI; }; return abs(3 * e(d) - e(3 * d)); }; V.hl(2, 's8', '고전적 한계 2', [6, 4], 'left'); V.hl(2 * sqrt(2), 's4', '양자 한계 2√2', [6, 4], 'left'); V.fn(q, 's1', 2.4); V.fn(h, 's3', 2.2, [5, 4]); const z = this.S(s); if (s.N > 8) { const X = V.X(p.q); g.ln(X, V.Y(min(3.05, z.S + 2 * z.e)), X, V.Y(max(0, z.S - 2 * z.e)), 's2', 3); V.dot(p.q, min(3.05, z.S), 's2', 6); } g.leg([['양자', 's1'], ['숨은 변수', 's3', 1], ['측정', 's2']], V.b.x + V.b.w, V.b.y + V.b.h - 12, 'right'); },
    read(s, p) { const z = this.S(s); return [['측정한 쌍', String(s.N)], ['|S|', s.N > 8 ? `${fx(z.S, 3)} ± ${fx(z.e, 3)}` : '–'], ['고전적 한계와의 차이', s.N > 8 ? fx((z.S - 2) / z.e, 1) + ' 표준오차' : '–', z.S - 2 > 5 * z.e && s.N > 8 ? 'warn' : ''], ['E(a,b), E(a,b′)', `${fx(z.E[0], 2)}, ${fx(z.E[1], 2)}`]]; } },
  q: [['θ = 45°에서 숨은 변수 모형으로 측정 수를 아무리 늘려도 |S|가 2를 넘는가?', '넘지 않는다. 잠깐 넘더라도 통계적 요동이며 수가 늘면 2로 수렴한다. 양자역학 모형은 2.828로 수렴한다.'], ['앨리스가 측정 각도를 바꾸면 밥의 결과만 보고 그 사실을 알 수 있는가?', '알 수 없다. 밥의 결과는 언제나 +1과 −1이 반반이다. 상관은 두 기록을 나중에 비교해야 드러나므로 광속보다 빠른 통신은 불가능하다.']],
  x: R`## 직관
장갑 한 켤레를 나누어 상자에 넣고 멀리 보낸 뒤 열면 결과가 상관되지만 신비롭지 않다. 처음부터 정해져 있었기 때문이다. 벨은 이런 ‘미리 정해진 값’으로 만들 수 있는 상관에 한계가 있음을 보였고, 실험은 그 한계를 넘는다.
## CHSH 부등식의 유도
국소 실재론에서는 결과가 $A(a,\lambda),B(b,\lambda)=\pm1$로, 공통 원인 $\lambda$와 자기 쪽 설정만으로 정해진다. 각 $\lambda$에 대해
$$\begin{aligned}&A(a)\left[B(b)-B(b')\right]\\&+A(a')\left[B(b)+B(b')\right]=\pm2\end{aligned}$$
이다. 두 괄호 중 하나는 0, 다른 하나는 ±2이기 때문이다. $\lambda$에 대해 평균하면 $|S|\le2$이다.
## 양자역학의 예측
단일항 상태 $|\Psi^-\rangle=\frac{1}{\sqrt2}\left(|{\uparrow\downarrow}\rangle-|{\downarrow\uparrow}\rangle\right)$에서
$$E(a,b)=\langle\vec\sigma\cdot\vec a\otimes\vec\sigma\cdot\vec b\rangle=-\cos(a-b)$$
이고, 화면의 각도 배치에서 $|S|=|3\cos\theta-\cos3\theta|$이므로 $\theta=45^\circ$에서 $2\sqrt2$다. 이보다 클 수 없다는 것이 치렐손 한계다.
## 무엇을 포기해야 하는가
측정 설정의 선택이 자유롭다면, 결과가 측정 전에 정해져 있다는 가정과 먼 곳의 설정에 영향받지 않는다는 가정을 함께 유지할 수 없다. 2015년 이후 주요 허점을 동시에 막은 실험들이 위반을 확인했다. 이 상관은 양자 암호의 안전성 검증에 쓰인다.`,
  lim: '검출 효율이 100%이고 잡음이 없으며 두 측정이 공간적으로 분리되었다고 가정했다. 숨은 변수 모형은 한 가지 예일 뿐이며, 다른 모든 국소 모형도 2를 넘지 못한다는 것은 위의 증명이 보장한다. 국소성이나 측정 독립성을 포기하는 해석은 배제되지 않는다.', next: ['aharonov-bohm'],
  terms: [['얽힘', 'entanglement', '전체 상태를 각 부분의 상태의 곱으로 쓸 수 없는 성질.'], ['국소 실재론', 'local realism', '결과가 미리 정해져 있고 먼 곳의 행위에 즉시 영향받지 않는다는 가정.'], ['치렐손 한계', 'Tsirelson’s bound', '양자역학에서 CHSH 값의 최댓값 $2\\sqrt2$.'], ['무신호 원리', 'no-signalling principle', '한쪽의 측정으로 다른 쪽에 정보를 보낼 수 없다는 성질.']],
  how: '양자 모형은 이론적 결합 확률에서, 숨은 변수 모형은 공통 방향 $\\lambda$를 무작위로 뽑아 결과를 정한다. 오차 막대는 표준오차의 2배다.' },

{ id: 'path-integral', t: '경로적분과 고전 극한', en: 'path integral', lv: 4, ib: [],
  s: '가능한 모든 경로에 화살표를 하나씩 주어 더하면, 플랑크 상수가 작아질수록 왜 고전 경로 근처만 살아남는지 확인한다.',
  sim: { still: true, ar: [1.18, 0.6], p: { h: ['ħ의 상대적 크기', '', 0.02, 1, 0.01, 0.25, { d: 2 }], w: ['열어 둔 경로의 범위', '', 0.1, 2, 0.05, 2, { d: 2 }], c: ['범위의 중심', '', -1.5, 1.5, 0.05, 0, { d: 2 }], g: ['균일한 힘', '', -1, 1, 0.1, 0] }, pre: [['모든 경로', { w: 2, c: 0, h: 0.25 }], ['고전 경로 근처만', { w: 0.6, c: 0, h: 0.1 }], ['고전 경로를 막음', { w: 0.6, c: 1.2, h: 0.1 }], ['고전 극한', { w: 2, c: 0, h: 0.02 }]],
    init: () => ({}), ph: (y, p) => (y - 0.6 * p.g) ** 2 / p.h, draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.46, 0.54]), V = g.plot(A, { x: [0, 1], y: [-2, 2], xt: [[0, 'A'], [0.5, '중간'], [1, 'B']], yt: [[-2], [-1], [0], [1], [2]], yl: '경로의 중간 지점 y' }), y0 = 0.6 * p.g, lo = max(-2, p.c - p.w), hi = min(2, p.c + p.w), w = 0.5 * p.g, path = (y) => lin(0, 1, 24).map((t) => [t, y * (1 - abs(2 * t - 1)) + (y - y0) * 0 + 4 * t * (1 - t) * 0]); for (let y = -2; y <= 2.001; y += 0.1) { const on = y >= lo - 1e-9 && y <= hi + 1e-9; V.cv([[0, 0], [0.5, y], [1, 0]], on ? 's7/55' : 'line/60', on ? 1.3 : 1); } if (lo > -2) V.cv([[0.5, -2], [0.5, lo]], 'ink', 5); if (hi < 2) V.cv([[0.5, hi], [0.5, 2]], 'ink', 5); V.cv([[0, 0], [0.5, y0], [1, 0]], 's1', 3); V.dot(0, 0, 'ink', 6); V.dot(1, 0, 'ink', 6); 
      const n = 900, D = 4 / n; let a = 0, b = 0; const P = [[0, 0]]; for (let i = 0; i < n; i++) { const y = -2 + D * (i + 0.5); if (y < lo || y > hi) continue; const f = this.ph(y, p); a += cos(f) * D; b += sin(f) * D; P.push([a, b]); } s.amp = hypot(a, b) / sqrt(PI * p.h); s.P = P; const [C, E] = g.nar ? g.cols(B, [0.54, 0.46], 8) : g.cols(B, [1, 1]), W = g.plot(C, { x: [-2, 2], y: [-1.5, 1.5], yt: [], noy: true, xl: '중간 지점 y', yl: '각 경로의 화살표 e^{iS/ħ}' }); W.cl(() => { if (lo > -2) g.re(W.X(-2), W.b.y, W.X(lo) - W.X(-2), W.b.h, 'line/45'); if (hi < 2) g.re(W.X(hi), W.b.y, W.X(2) - W.X(hi), W.b.h, 'line/45'); }); W.fn((y) => cos(this.ph(y, p)), 's1', 1.6); W.vl(y0, 's1', '고전 경로'); const Z = g.nar ? 13 : 22; for (let i = 0; i <= Z; i++) { const y = -2 + (4 * i) / Z, f = this.ph(y, p), X = W.X(y), Y = W.Y(-1.22), l = min(9, (W.b.w / Z) * 0.45); if (y >= lo && y <= hi) g.ar(X - l * cos(f), Y + l * sin(f), X + l * cos(f), Y - l * sin(f), 's7', 1.8); }
      const m = max(sqrt(PI * p.h) * 0.95, 0.12), k = (a) => a, U = g.view({ x: E.x, y: E.y + 18, w: E.w, h: E.h - 18 }, [-0.35 * m, 1.05 * m], [-0.35 * m, 1.05 * m]); g.tx('화살표를 이어 붙인 합', E.x, E.y + 7, 'sub', 11.5); U.cv(P, 's7', 1.8); g.ar(U.X(0), U.Y(0), U.X(a), U.Y(b), 's2', 4); },
    read(s, p) { return [['전체 진폭(모든 경로 대비)', fx((s.amp || 0) * 100, 0) + '%'], ['도착 확률의 상대값', fx((s.amp || 0) ** 2, 2)], ['기여하는 폭 √(πħ)', fx(sqrt(PI * p.h), 2)]]; } },
  q: [['ħ를 줄이면 이어 붙인 화살표의 나선은 어디에서 감기고 어디에서 펴지는가?', '고전 경로 근처에서만 펴지고 나머지에서는 촘촘히 감긴다. 펴진 부분이 전체 합을 거의 다 만든다. 고전 경로는 이웃한 경로의 위상이 같은 유일한 곳이다.'], ['범위를 고전 경로 근처의 좁은 구간으로 줄이면 도착 확률이 오히려 커질 수 있는가?', '그렇다. 서로 지우던 경로를 막으면 합이 100%를 넘을 수 있다. 회절에서 가장자리를 가리면 가운데가 더 밝아지는 프레넬 영역과 같은 원리다.']],
  x: R`## 직관
이중 슬릿에서는 두 길의 진폭을 더했다. 슬릿을 수없이 뚫고, 그런 판을 수없이 겹쳐 세우면 결국 빈 공간이 되고, 더해야 할 것은 모든 경로가 된다.
## 정식화
$$\langle x_B,T|x_A,0\rangle=\int\mathcal D[x(t)]\,e^{iS[x]/\hbar},\qquad S=\int_0^TL(x,\dot x)\,dt$$
모든 경로가 같은 크기로 기여하고 위상만 다르다. 시간을 $N$ 조각으로 나누고 각 조각에서 $e^{-iHT/\hbar}$에 위치의 완전성 관계를 끼워 넣으면 슈뢰딩거 방정식과 동등함을 보일 수 있다.
## 화면의 계산
자유 입자가 중간 시각에 $y$를 지나는 꺾은선 경로의 작용은
$$S(y)-S_\text{고전}=\frac{2m}{T}(y-y_c)^2$$
이다. 이 경로들의 합은 프레넬 적분이며, 이어 붙인 화살표는 코르뉘 나선을 그린다.
## 고전 극한
$S\gg\hbar$이면 $\delta S\ne0$인 곳에서 이웃한 경로의 위상이 빠르게 돌아 상쇄된다. 살아남는 것은 $\delta S=0$, 곧 [[least-action|정류작용 원리]]의 경로다. 고전역학의 원리가 간섭의 결과로 유도된다.
## 확장
$t\to-i\tau$로 돌리면(윅 회전) $e^{iS/\hbar}$가 $e^{-S_E/\hbar}$가 되어 통계역학의 분배 함수와 같은 형태가 된다. 장의 모든 배치에 대한 합으로 바꾸면 양자장론이 되고, 격자 위에서 [[ising|이징 모형]]과 같은 방법으로 계산할 수 있다.`,
  lim: '무한히 많은 경로 가운데 한 번 꺾인 경로만 더했으므로 정성적인 그림이다. 이차식인 작용에서는 이 축약이 결과의 구조를 바꾸지 않지만 일반적인 퍼텐셜에서는 그렇지 않다. 실시간 경로적분의 수학적 측도는 엄밀하게 정의하기 어렵고, 유클리드 형태에서만 확률론적으로 잘 정의된다.', next: ['higgs', 'aharonov-bohm'],
  terms: [['전파인자', 'propagator', '한 지점에서 다른 지점으로 가는 확률 진폭.'], ['정류 위상 근사', 'stationary phase approximation', '위상이 정류하는 점 근처만으로 진동 적분을 근사하는 방법.'], ['윅 회전', 'Wick rotation', '시간을 허수로 돌려 진동하는 적분을 감쇠하는 적분으로 바꾸는 방법.'], ['코르뉘 나선', 'Cornu spiral', '이차 위상을 가진 화살표를 이어 붙일 때 생기는 나선.']],
  how: '중간 지점 $-2\\le y\\le2$를 900개로 나누어 화살표를 직접 더한다. 진폭의 기준은 범위가 무한할 때의 값 $\\sqrt{\\pi\\hbar}$이다. 단위는 $2m/T=1$이 되도록 잡았다.' },
];

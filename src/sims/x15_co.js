import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, fx, sig, mod, exp, log, floor, ceil, round, atan2, acos, asin, RNG, nm2rgb, css } from '../core/util.js';
const R = String.raw, CL = 299792.458, YR = 365.25;
const hm = (h) => { const m = round(mod(h, 24) * 2) / 2; return `${floor(m)}시${m % 1 ? ' 30분' : ''}`; };
export const phaseName = (a) => { a = mod(a, 360); return a < 6 || a > 354 ? '삭' : a < 84 ? '초승달' : a <= 96 ? '상현달' : a < 174 ? '차오르는 달' : a <= 186 ? '보름달' : a < 264 ? '이지러지는 달' : a <= 276 ? '하현달' : '그믐달'; };
// 가장자리가 어두운 별 앞을 지나는 행성: 가려진 빛의 비율. z는 중심 사이 거리, k는 반지름의 비(별의 반지름 단위)
const QN = 16, QR = range(QN, (i) => sqrt((i + 0.5) / QN));
export const blocked = (z, k, u1 = 0.4, u2 = 0.26) => { if (z >= 1 + k) return 0; let s = 0; const M = 40; for (const r of QR) for (let j = 0; j < M; j++) { const a = (TAU * (j + 0.5)) / M, x = z + k * r * cos(a), y = k * r * sin(a), q = x * x + y * y; if (q < 1) { const m = 1 - sqrt(1 - q); s += 1 - u1 * m - u2 * m * m; } } return ((s / (QN * M)) * k * k) / (1 - u1 / 3 - u2 / 6); };
export const planet = (p) => { const P = 10 ** p.P, Rs = p.M ** 0.8, a = (p.M * (P / YR) ** 2) ** (1 / 3), k = (p.r * 0.10276) / Rs, A = (a * 215.03) / Rs, b = A * cos(p.i * DEG), K = 28.4329 * p.m * sin(p.i * DEG) * p.M ** (-2 / 3) * (P / YR) ** (-1 / 3), q = (1 + k) ** 2 - b * b, T = q > 0 ? (P / PI) * asin(min(1, sqrt(q) / A / sin(p.i * DEG))) * 24 : 0; return { P, Rs, a, k, A, b, K, T }; };
export default [
{ id: 'moon-phase', t: '달의 위상과 일식·월식', en: 'phases of the Moon and eclipses', lv: 1, ib: [],
  s: '달을 끌어 지구 둘레를 돌리며 모양과 뜨는 시각이 바뀌는 까닭을 찾고, 일식과 월식이 달마다 일어나지 않는 이유를 확인한다.',
  sim: { ar: [1.3, 0.6], p: { n: ['태양과 교점 사이의 각', '°', 0, 90, 1, 60] }, pre: [['보통의 달', { n: 60 }], ['태양이 교점에 있을 때', { n: 0 }], ['교점에서 조금 벗어남', { n: 9 }]], hint: '달을 끌어 보세요', acts: { 삭: (s, p, api) => { s.a = 0; api.stop(); }, 상현: (s, p, api) => { s.a = 90; api.stop(); }, 보름: (s, p, api) => { s.a = 180; api.stop(); }, 하현: (s, p, api) => { s.a = 270; api.stop(); } }, init: () => ({ a: 40 }), step(s, p, dt) { s.a = mod(s.a + dt * 24, 360); }, lat: (a, n) => 5.145 * sin((a + n) * DEG),
    geo(g) { const [A, B] = g.nar ? g.rows(g.R, [0.54, 0.46], 14) : g.cols(g.R, [0.54, 0.46], 28); const X = A.x + A.w * 0.46, Y = A.y + A.h / 2, r = min(A.w * 0.4, A.h * 0.44); return { A, B, X, Y, r }; },
    draw(g, s, p) {
      const { A, B, X, Y, r } = this.geo(g), e = r * 0.2, m = r * 0.105, half = (x, y, q, c1, c2) => { g.ci(x, y, q, c2, 'line', 1); g.c.save(); g.c.beginPath(); g.c.rect(x, y - q - 1, q + 1, 2 * q + 2); g.c.clip(); g.ci(x, y, q, c1); g.c.restore(); }; for (let i = 0; i < 5; i++) { const y = Y + (i - 2) * r * 0.42; g.ar(A.x + A.w - 2, y, A.x + A.w - 34, y, 's4', 2.4); } g.tx('햇빛', A.x + A.w - 18, Y - r * 0.84 - 14, 'ink', 12, 'center', 'middle', 600); g.ci(X, Y, r, null, 'line', 1.3, [4, 4]); half(X, Y, e, 's1', '#16202c'); const lb = r * 0.2 + 13; for (const [t, x, y, al] of [['낮 12시', X + lb - 6, Y, 'left'], ['저녁 6시', X, Y - lb, 'center'], ['밤 12시', X - lb + 6, Y, 'right'], ['아침 6시', X, Y + lb, 'center']]) g.tx(t, x, y, 'sub', 11, al); const al = s.a * DEG, mx = X + r * cos(al), my = Y - r * sin(al); half(mx, my, m, '#f4efdf', '#2a313b'); g.ci(mx, my, m + 4, null, 's2', 1.6); g.tx('북쪽 하늘 위에서 내려다본 모습', A.x, A.y + 7, 'sub', 11.5);
      const [C, D] = g.nar ? g.cols(B, [0.36, 0.64], 16) : g.rows(B, [0.5, 0.5], 18), q = min(C.w * 0.42, C.h * 0.36), cx = C.x + C.w / 2, cy = C.y + C.h * 0.5, a = s.a * DEG, be = this.lat(s.a, p.n), k = cos(a), sg = mod(s.a, 360) < 180 ? 1 : -1; g.tx(phaseName(s.a), cx, cy - q - 14, 'ink', 14, 'center', 'middle', 700); const off = mod(s.a + 180, 360) - 180, sol = abs(off) < 2.2 && abs(be) < 1.48, lun = abs(s.a - 180) < 1.2 && hypot(s.a - 180, be) < 0.96;
      if (sol) { g.ci(cx, cy, q * 0.8, 's4'); const d = max(0, abs(be) - 0.95) * Math.sign(be || 1); g.ci(cx + (off / 0.533) * 1.6 * q, cy - (d / 0.533) * 1.6 * q, q * 0.79, '#0b0e13', 'line', 1); } else { g.ci(cx, cy, q, '#242b35', 'line', 1.2); const P = []; for (let i = 0; i <= 40; i++) { const t = -PI / 2 + (PI * i) / 40; P.push([cx + sg * q * cos(t), cy + q * sin(t)]); } for (let i = 40; i >= 0; i--) { const t = -PI / 2 + (PI * i) / 40; P.push([cx + sg * k * q * cos(t), cy + q * sin(t)]); } g.pl(P, null, 0, { fill: '#f4efdf', close: true }); if (lun) { const U = q / 0.259; g.c.save(); g.c.beginPath(); g.c.arc(cx, cy, q, 0, TAU); g.c.clip(); g.ci(cx - (s.a - 180) * U, cy + be * U, 0.7 * U, '#7a2415'); g.c.restore(); } }
      const V = g.plot(D, { x: [0, 360], y: [-6.2, 6.2], xl: '태양에서 잰 달의 방향 (°)', yl: '달의 황위 (°)', xt: [[0], [90], [180], [270], [360]], ny: 4 }); for (const [x, h, c] of [[0, 1.48, 's4/55'], [360, 1.48, 's4/55'], [180, 0.96, 's8/55']]) g.re(V.X(max(0, x - 7)), V.Y(h), V.X(min(360, x + 7)) - V.X(max(0, x - 7)), V.Y(-h) - V.Y(h), c); V.fn((v) => this.lat(v, p.n), 's1', 2.4); V.dot(s.a, be, 's2', 6); if (D.h > 90) { V.tx('일식', 12, -4.6, 'ink', 11.5, 'left', 'middle', 600, true); V.tx('월식', 180, -4.6, 'ink', 11.5, 'center', 'middle', 600, true); }
    },
    read(s, p) { const a = s.a, f = (1 - cos(a * DEG)) / 2, b0 = abs(this.lat(0, p.n)), sl = b0 < 1.48, lu = b0 < 0.96; return [['위상', phaseName(a)], ['빛나는 부분', fx(f * 100, 0) + '%'], ['뜨는 때, 지는 때(어림)', `${hm(6 + a / 15)}, ${hm(18 + a / 15)}`], ['이 무렵의 식', sl ? (lu ? '일식과 월식' : '일식만') : '없음']]; },
    drag(s, p, x, y, ph, g, api) { const { X, Y, r } = this.geo(g); if (ph === 0) { const d = hypot(x - X, y - Y); if (d < r * 0.55 || d > r * 1.4) return false; api.stop(); } s.a = mod(atan2(Y - y, x - X) / DEG, 360); } },
  q: [['초승달이 가늘게 보이는 것은 지구의 그림자가 달을 가리기 때문인가?', '아니다. 달은 언제나 태양 쪽 절반이 빛난다. 그 절반 가운데 우리가 보는 부분이 달의 위치에 따라 달라지는 것이다. 지구의 그림자에 가려지는 현상은 월식이며 보름달일 때만 일어난다.'], ['달은 한 달에 한 번 태양과 지구 사이를 지난다. 왜 일식은 매달 일어나지 않는가?', '달의 궤도가 지구의 궤도에 대해 약 5° 기울어져 있기 때문이다. 대개 달은 태양의 위나 아래로 비켜 지나간다. 달이 두 궤도면이 만나는 교점 가까이에서 삭이나 망이 될 때만 식이 일어난다.']],
  x: R`## 직관
어두운 방에서 전등 하나를 켜고 공을 든 팔을 뻗은 채 제자리에서 한 바퀴 돌면, 공의 밝은 부분이 가늘어졌다가 둥글어진다. 달의 모양 변화도 같은 원리다.
## 위상
달의 절반은 늘 햇빛을 받는다. 태양에서 잰 달의 방향을 $\theta$라고 하면 우리에게 보이는 빛나는 부분의 비율은
$$f=\frac{1-\cos\theta}2$$
이다. 삭($0^\circ$)에서 0, 상현($90^\circ$)에서 절반, 보름($180^\circ$)에서 1이다.
## 뜨고 지는 시각
| 위상 | 뜨는 때 | 남쪽에 오는 때 | 지는 때 |
|---|---|---|---|
| 삭 | 아침 6시 | 낮 12시 | 저녁 6시 |
| 상현 | 낮 12시 | 저녁 6시 | 밤 12시 |
| 보름 | 저녁 6시 | 밤 12시 | 아침 6시 |
| 하현 | 밤 12시 | 아침 6시 | 낮 12시 |

초저녁 서쪽 하늘에서 초승달을, 새벽 동쪽 하늘에서 그믐달을 보게 되는 이유를 이 표에서 읽을 수 있다. 달은 하루에 약 12°씩 동쪽으로 옮겨 가므로 매일 약 50분씩 늦게 뜬다.
## 한 달의 길이
달이 별을 기준으로 한 바퀴 도는 데는 27.3일이 걸린다. 그동안 지구도 태양 둘레를 약 27° 돌기 때문에, 같은 위상이 되려면 이틀쯤 더 걸려 29.5일이 된다.
## 식
- 일식: 달이 태양을 가린다. 삭일 때 달이 교점 가까이에 있어야 한다.
- 월식: 달이 지구의 그림자에 들어간다. 보름일 때 달이 교점 가까이에 있어야 한다.

태양이 교점 방향을 지나는 때는 약 반년마다 한 번씩 온다. 그때를 중심으로 한 달 남짓한 기간에만 식이 일어날 수 있다.`,
  lim: '뜨고 지는 시각은 춘분이나 추분 무렵 적도 근처에서의 어림값이다. 실제로는 계절과 위도에 따라 달라진다. 지구, 달, 거리의 크기 비율은 실제와 다르다. 달 궤도가 타원인 것은 무시했다.', next: ['parallax', 'kepler'],
  terms: [['위상', 'phase', '달의 빛나는 부분이 보이는 모양.'], ['삭', 'new moon', '달이 태양과 같은 방향에 있어 보이지 않는 때.'], ['망', 'full moon', '달이 태양의 반대쪽에 있어 둥글게 보이는 때. 보름달이다.'], ['교점', 'node', '달의 궤도면과 지구의 궤도면이 만나는 선 위의 두 점.']],
  how: '식이 일어나는 조건은 평균 거리에서의 겉보기 크기로 정했다. 삭일 때 황위가 1.48°보다 작으면 지구 어딘가에서 일식이 보이고, 보름일 때 0.96°보다 작으면 달이 지구의 본그림자에 닿는다.' },

{ id: 'parallax', t: '연주 시차로 별의 거리 재기', en: 'stellar parallax', lv: 2, ib: ['E.5'],
  s: '지구가 태양 둘레를 도는 동안 가까운 별이 먼 별을 배경으로 흔들리는 폭을 재어 거리를 구한다.',
  sim: { ar: [1.3, 0.58], re: ['d', 'b', 'm'], p: { d: ['별까지의 거리', 'pc', 1, 20, 0.1, 2.6], b: ['별의 황위', '°', 0, 90, 1, 40], m: ['고유 운동', '″/년', 0, 6, 0.05, 0] }, pre: [['프록시마 센타우리', { d: 1.3, b: 45, m: 0 }], ['시리우스', { d: 2.6, b: 40, m: 0 }], ['백조자리 61', { d: 3.5, b: 52, m: 0 }], ['직녀성', { d: 7.7, b: 62, m: 0 }], ['고유 운동까지', { d: 2.6, b: 40, m: 1.35 }]], init: () => { const r = new RNG(9); return { u: 0, S: range(46, () => [2 * r.u() - 1, 2 * r.u() - 1, 0.6 + 1.6 * r.u() ** 3]) }; }, step(s, p, dt) { s.u += dt * 0.16; if (p.m > 0 && s.u > 3) s.u = 0; },
    pos: (t, p) => { const w = 1 / p.d, th = t * TAU; return [-w * sin(th) + p.m * t * 0.8, w * sin(p.b * DEG) * cos(th) + p.m * t * 0.6]; },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.44, 0.56], 16) : g.cols(g.R, [0.44, 0.56], 28), th = s.u * TAU, X = A.x + A.w / 2, Y = A.y + A.h - 34, rx = min(A.w * 0.3, 110), ry = rx * 0.26, top = A.y + 22, ys = Y - 40 - (A.h - 120) * clamp(0.25 + 0.75 * (log(p.d) / log(20)), 0, 1) * 0.86, ex = X + rx * cos(th), ey = Y - ry * sin(th); for (const [a, b, q] of s.S.slice(0, 30)) g.ci(X + a * A.w * 0.48, top + b * 9, q * 0.8, 'sub'); g.tx('아주 먼 별들', A.x, A.y + 5, 'sub', 11.5); g.el(X, Y, rx, ry, 0, null, 'line', 1.4); g.ci(X, Y, 8, 's4'); const f = (ys - top) / (Y - ys), tx = X + (X - ex) * f; g.ln(ex, ey, tx, top + (ey - Y) * -0.05, 's2', 1.6); g.ln(X, Y, X, ys, 'sub', 1.2, [4, 4]); g.ci(X, ys, 6.5, 's8', 'stage', 2); g.ci(ex, ey, 6, 's1', 'stage', 2); g.ci(tx, top, 5, null, 's8', 2); g.tx('태양', X + 12, Y + 2, 'ink', 11.5); g.tx('지구', ex + (ex > X ? 10 : -10), ey + 13, 'ink', 11.5, ex > X ? 'left' : 'right'); g.tx('가까운 별', X + 12, ys, 'ink', 11.5, 'left', 'middle', 600, true);
      const w = 1 / p.d, span = p.m > 0 ? max(1.2 * w, p.m * 1.55) : [0.06, 0.12, 0.25, 0.5, 1.2].find((v) => v > w * 1.12) || 1.2, cx = p.m > 0 ? p.m * 1.2 : 0, cy = p.m > 0 ? p.m * 0.9 : 0, V = g.plot(B, { x: [cx - span, cx + span], y: [cy - span, cy + span], eq: true, xl: '하늘에서의 위치 (각초)', yl: '(각초)' }); V.cl(() => { for (const [a, b, q] of s.S) g.ci(V.X(cx + a * span * 1.7), V.Y(cy + b * span * 1.2), q, 'sub/70'); }); const n = p.m > 0 ? 360 : 90, T = p.m > 0 ? 3 : 1; V.cv(range(n + 1, (i) => this.pos((i / n) * T, p)), 's8/45', 1.6, [4, 4]); if (p.m > 0) V.cv(range(max(2, round(s.u * 120)), (i) => this.pos(i / 120, p)), 's8', 2.4); const q = this.pos(s.u, p); if (p.m === 0) { V.cv([[0, 0], [w, 0]], 'ink', 1.6); V.tx('p', w / 2, 0, 'ink', 13, 'center', 'bottom', 700); } V.dot(...q, 's8', 6.5);
    },
    read(s, p) { const w = 1 / p.d; return [['연주 시차 p = 1/d', sig(w, 3) + '″'], ['거리', `${fx(p.d * 3.2616, 1)}광년`], ['천문단위로', sig(p.d * 206265, 3) + ' AU'], ['같은 각으로 보이는 2 cm 동전까지', fx((0.02 * 206265) / w / 1000, 1) + ' km']]; } },
  q: [['별까지의 거리가 두 배가 되면 연주 시차는 어떻게 되는가?', '절반이 된다. 시차가 매우 작은 각이어서 거리에 반비례한다.'], ['연주 시차는 반년 동안 별이 움직인 각의 전체 폭인가?', '아니다. 전체 폭의 절반이다. 지구와 태양 사이의 거리 1 AU를 별에서 바라본 각으로 정의한다.']],
  x: R`## 직관
팔을 뻗어 엄지를 세우고 두 눈을 번갈아 감으면 엄지가 배경에 대해 움직여 보인다. 엄지가 가까울수록 크게 움직인다. 지구 궤도의 양 끝은 천문학자의 두 눈이다.
## 정의
지구와 태양 사이의 평균 거리 1 AU를 별에서 볼 때의 각이 연주 시차 $p$다. 각이 매우 작으므로 $\tan p\approx p$이고
$$d=\frac{1\ \text{AU}}p$$
이다.
## 파섹
시차가 1각초인 거리를 1파섹(pc)으로 정한다. 1라디안은 206 265각초이므로
$$1\ \text{pc}=206\,265\ \text{AU}=3.26\ \text{광년}$$
이고
$$d\,(\text{pc})=\frac1{p\,(\text{각초})}$$
이다.
## 하늘에 그리는 궤적
지구에서 본 별의 위치는 지구 궤도를 뒤집어 투영한 모양이다. 별의 황위를 $\beta$라고 하면 긴반지름이 $p$, 짧은반지름이 $p\sin\beta$인 타원이 된다. 황극 방향의 별은 원을, 황도 위의 별은 선분을 그린다. 별이 스스로 움직이면(고유 운동) 타원이 풀려 구불구불한 선이 된다.
## 측정의 역사와 한계
시차가 보이지 않는다는 점은 오랫동안 지구가 움직이지 않는다는 근거로 쓰였다. 1838년 베셀이 백조자리 61의 시차를 처음 측정했다. 대기의 흔들림 때문에 지상에서는 약 0.01각초가 한계이고, 가이아(Gaia) 위성은 밝은 별의 시차를 약 0.00002각초까지 측정한다. 더 먼 거리는 시차로 눈금을 맞춘 밝기 기준별과 [[hubble|적색편이]]로 잰다.`,
  lim: '왼쪽 그림의 각도와 거리는 크게 과장했다. 태양 다음으로 가까운 별도 시차가 1각초보다 작다. 지구 궤도를 원으로 두었고, 빛의 속력 때문에 생기는 더 큰 광행차(20.5각초)는 이미 보정했다고 본다.', next: ['hr-diagram', 'hubble', 'aberration'],
  terms: [['연주 시차', 'annual parallax', '1 AU를 별에서 바라본 각. 거리에 반비례한다.'], ['파섹', 'parsec', '연주 시차가 1각초인 거리. 3.26광년.'], ['고유 운동', 'proper motion', '별이 1년 동안 하늘에서 움직이는 각.'], ['황위', 'ecliptic latitude', '지구의 궤도면에서 잰 각도.']],
  how: '보기에 있는 별의 거리와 황위는 측정값을 반올림한 것이다. 고유 운동의 방향은 임의로 정했다.' },

{ id: 'hubble', t: '우주의 팽창과 허블–르메트르 법칙', en: 'Hubble–Lemaître law', lv: 2, ib: ['C.5'],
  s: '아무 은하나 골라 관측자로 삼고 다른 은하의 거리와 속도를 그려, 팽창에 중심이 없다는 것과 우주의 나이를 어림하는 방법을 확인한다.',
  sim: { ar: [1.36, 0.58], p: { H: ['허블 상수 H_0', 'km/s/Mpc', 50, 100, 1, 70], s: ['은하의 고유 운동', 'km/s', 0, 1000, 50, 300], v: ['속도 화살표', true] }, pre: [['우주배경복사로 구한 67', { H: 67, s: 300 }], ['초신성으로 구한 73', { H: 73, s: 300 }], ['고유 운동이 없을 때', { s: 0 }]], hint: '은하를 눌러 관측자를 바꾸세요', init: () => { const r = new RNG(31), G = [[0, 0, 0, 0]]; while (G.length < 58) { const x = 200 * r.u() - 100, y = 160 * r.u() - 80; if (G.every((q) => hypot(q[0] - x, q[1] - y) > 9)) G.push([x, y, r.n(), r.n()]); } return { G, c: 0, u: 0 }; }, step(s, p, dt) { s.u += dt * 0.3; if (s.u > 1.5) s.u = 0; },
    data: (s, p) => { const [cx, cy, ca, cb] = s.G[s.c]; return s.G.map(([x, y, a, b], i) => { if (i === s.c) return null; const dx = x - cx, dy = y - cy, d = hypot(dx, dy), vr = p.H * d + (p.s * ((a - ca) * dx + (b - cb) * dy)) / d; return { i, d, v: vr, dx, dy }; }).filter(Boolean); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.5, 0.5], 14) : g.cols(g.R, [0.52, 0.48], 28), D = this.data(s, p), V = g.view(A, [-122, 122], [-92, 92]), [cx, cy] = s.G[s.c], e = 1 + 0.22 * min(1, s.u); g.clip(A, () => { g.re(A.x, A.y, A.w, A.h, '#0a0d12'); s.G.forEach(([x, y], i) => { const X = V.X(cx + (x - cx) * e), Y = V.Y(cy + (y - cy) * e), X0 = V.X(x), Y0 = V.Y(y); if (i !== s.c) { g.ci(X0, Y0, 2.4, null, '#6b7787', 1); if (p.v) { const q = D.find((d) => d.i === i), L = (q.v / q.d) * 0.0026 * V.sx; g.ar(X0, Y0, X0 + q.dx * L, Y0 - q.dy * L, '#f5a11c99', 1.4); } } g.el(X, Y, i === s.c ? 7 : 4.6, i === s.c ? 4.4 : 2.7, (i * 1.3) % 3, i === s.c ? 's2' : '#c9d9ee'); }); }); g.tx('관측자', V.X(cx), V.Y(cy) - 15, 'ink', 12, 'center', 'middle', 600, true);
      const xm = max(100, ...D.map((q) => q.d)) * 1.05, W = g.plot({ x: B.x, y: B.y, w: B.w, h: B.h - 52 }, { x: [0, xm], y: [-800, xm * 105], xl: '거리 (Mpc)', yl: '멀어지는 속도 (km/s)' }), H = D.reduce((a, q) => a + q.d * q.v, 0) / D.reduce((a, q) => a + q.d * q.d, 0); W.cv([[0, 0], [xm, H * xm]], 's2', 2.2); for (const q of D) W.dot(q.d, q.v, 's1', 3.6);
      const far = D.reduce((a, q) => (q.d > a.d ? q : a)), z = far.v / CL, sx = B.x + 62, sw = B.w - 66; for (const [k, zz, y, n] of [[0, 0, B.y + B.h - 40, '실험실'], [1, z, B.y + B.h - 17, '먼 은하']]) { g.tx(n, sx - 8, y + 7, 'ink', 11.5, 'right'); for (let i = 0; i < sw; i += 2) { const w = 400 + (300 * i) / sw, [r, gg, b] = nm2rgb(w); g.re(sx + i, y, 2.4, 14, `rgb(${r},${gg},${b})`); } for (const l of [410.2, 434, 486.1, 656.3]) { const w = l * (1 + zz); if (w < 700) g.ln(sx + ((w - 400) / 300) * sw, y, sx + ((w - 400) / 300) * sw, y + 14, '#000000', 2.2); } }
    },
    read(s, p) { const D = this.data(s, p), H = D.reduce((a, q) => a + q.d * q.v, 0) / D.reduce((a, q) => a + q.d * q.d, 0), f = D.reduce((a, q) => (q.d > a.d ? q : a)); return [['맞춘 기울기', fx(H, 1) + ' km/s/Mpc'], ['허블 시간 1/H_0', fx(9777.9 / H, 0) + '억 년'], ['가장 먼 은하의 거리', fx(f.d, 0) + ' Mpc'], ['그 은하의 적색편이 z', fx(f.v / CL, 4)]]; },
    tap: true, drag(s, p, x, y, ph, g) { const A = g.nar ? g.rows(g.R, [0.5, 0.5], 14)[0] : g.cols(g.R, [0.52, 0.48], 28)[0], V = g.view(A, [-122, 122], [-92, 92]); let b = 26, k = -1; s.G.forEach(([X, Y], i) => { const d = hypot(V.X(X) - x, V.Y(Y) - y); if (d < b) { b = d; k = i; } }); if (k >= 0) { s.c = k; s.u = 0; } } },
  q: [['모든 은하가 우리에게서 멀어진다면 우리가 우주의 중심에 있는 것인가?', '아니다. 다른 은하를 관측자로 골라도 똑같이 모든 은하가 멀어지고 비례 관계도 같다. 공간 전체가 고르게 늘어나면 어디에서 보아도 자신이 중심처럼 보인다.'], ['허블 상수가 크면 우주의 나이는 더 많다고 추정되는가, 적다고 추정되는가?', '적다. 팽창이 빠를수록 지금의 거리까지 벌어지는 데 걸린 시간이 짧다. 팽창 속도가 일정했다면 나이는 $1/H_0$이다.']],
  x: R`## 직관
건포도가 박힌 빵 반죽이 고르게 부풀면 어느 건포도에서 보아도 다른 건포도가 모두 멀어진다. 멀리 있는 건포도일수록 사이에 있는 반죽이 많아 더 빨리 멀어진다.
## 법칙
두 은하의 거리가 척도 인자 $a(t)$에 비례해 $d=a(t)\,\chi$로 늘어나면
$$v=\dot a\,\chi=\frac{\dot a}a\,d=H\,d$$
이다. 비례 상수 $H$는 같은 시각이면 어디에서나 같고, 지금의 값을 $H_0$이라고 쓴다.
## 적색편이
빛이 오는 동안 공간이 늘어나므로 파장도 함께 늘어난다.
$$1+z=\frac{\lambda_{\text{관측}}}{\lambda_{\text{방출}}}=\frac{a_{\text{지금}}}{a_{\text{방출}}}$$
가까운 은하에서는 $z\approx v/c$여서 [[doppler|도플러 효과]]와 같은 식이 된다. 아래의 두 스펙트럼에서 수소 흡수선이 통째로 붉은 쪽으로 옮겨 간 것을 볼 수 있다.
## 우주의 나이
팽창 속도가 일정했다면 모든 은하가 모여 있던 때는
$$t=\frac dv=\frac1{H_0}$$
전이다. $H_0=70$ km/s/Mpc이면 약 140억 년이다. 실제 나이(약 138억 년)와 비슷한 것은 초기의 감속과 최근의 가속이 거의 상쇄되기 때문이다. 자세한 계산은 [[friedmann|프리드만 방정식]]에서 다룬다.
## 허블 긴장
우주배경복사로 추정한 값은 약 67, 가까운 우주의 초신성과 세페이드로 잰 값은 약 73 km/s/Mpc이다. 두 값의 차이는 추정된 오차보다 크며, 측정의 문제인지 새로운 물리인지 논의가 이어지고 있다.`,
  lim: '은하는 임의로 뿌린 점이며 실제 관측 자료가 아니다. 고유 운동은 무작위로 넣었지만 실제로는 은하단의 중력을 따라 무리 지어 움직인다. 직선 관계는 $z$가 1보다 훨씬 작을 때의 근사다. 은하 자체나 태양계는 중력과 전자기력으로 묶여 있어 팽창하지 않는다.', next: ['friedmann', 'doppler', 'cmb'],
  terms: [['허블 상수', 'Hubble constant', '지금 우주의 팽창률. 거리 1 Mpc마다 늘어나는 후퇴 속도로 나타낸다.'], ['적색편이', 'redshift', '빛의 파장이 원래보다 길어지는 현상과 그 비율.'], ['척도 인자', 'scale factor', '우주의 크기를 나타내는 비율. 지금을 1로 둔다.'], ['특이 속도', 'peculiar velocity', '우주 팽창을 뺀 은하 자신의 운동 속도.']],
  how: '밝은 점은 시간이 지나 공간이 22% 늘어난 뒤의 위치이고, 작은 원은 처음 위치다. 그래프는 처음 위치의 거리와 속도로 그린다. 기울기는 원점을 지나는 최소제곱 직선으로 구한다.' },

{ id: 'exoplanet', t: '외계 행성 찾기', en: 'exoplanet detection', lv: 2, ib: ['C.5'],
  s: '행성이 별 앞을 지날 때의 밝기 감소와 별이 흔들릴 때의 도플러 이동을 함께 재어, 보이지 않는 행성의 크기와 질량을 구한다.',
  sim: { ar: [1.36, 0.6], p: { r: ['행성의 반지름', 'R_{목성}', 0.09, 2, 0.01, 1.36], m: ['행성의 질량', 'M_{목성}', 0.003, 5, 0.001, 0.69, { d: 3 }], P: ['공전 주기', '', 0, 3.7, 0.01, 0.55, { fmt: (v) => { const d = 10 ** v; return d > 700 ? fx(d / YR, 1) + '년' : sig(d, 3) + '일'; } }], i: ['궤도 경사', '°', 80, 90, 0.05, 86.7], M: ['별의 질량', 'M_☉', 0.1, 1.5, 0.05, 1.15], n: ['측정 잡음', true] }, pre: [['HD 209458 b', { r: 1.36, m: 0.69, P: 0.547, i: 86.7, M: 1.15 }], ['지구와 태양', { r: 0.09, m: 0.003, P: 2.563, i: 90, M: 1 }], ['목성과 태양', { r: 1, m: 1, P: 3.637, i: 90, M: 1 }], ['가려지지 않는 궤도', { r: 1.36, m: 0.69, P: 0.547, i: 80, M: 1.15 }]], re: false,
    init: () => { const r = new RNG(12); return { u: -0.12, N: range(400, () => r.n()) }; }, step(s, p, dt) { s.u += dt * (abs(mod(s.u + 0.5, 1) - 0.5) < 0.14 ? 0.05 : 0.16); if (s.u > 0.88) s.u -= 1; }, c: planet,
    draw(g, s, p) {
      const c = planet(p), [A, B, C] = g.nar ? g.rows(g.R, [0.36, 0.32, 0.32], 14) : (() => { const [a, b] = g.cols(g.R, [0.42, 0.58], 28), [x, y] = g.rows(b, [0.5, 0.5], 16); return [a, x, y]; })(), S = min(A.w, A.h) * (g.nar ? 0.4 : 0.34), X = A.x + A.w / 2, Y = A.y + A.h * (g.nar ? 0.56 : 0.48), th = s.u * TAU, W = (c.T / 24 / c.P) * 1.15 || 0.02, ph = s.u, px = c.A * sin(th), pz = cos(th), py = c.b * cos(th), T = clamp(3400 + 2400 * (p.M - 0.1), 3000, 6600), col = T < 4200 ? '#f08a4b' : T < 5400 ? '#f7c56b' : '#ffe9b0'; const gr = g.c.createRadialGradient(X, Y, 0, X, Y, S); gr.addColorStop(0, '#fffdf4'); gr.addColorStop(0.62, col); gr.addColorStop(1, '#c9803a'); g.c.fillStyle = gr; g.c.beginPath(); g.c.arc(X, Y, S, 0, TAU); g.c.fill(); if (pz > 0) { const x = X + px * S, y = Y + py * S; if (x > A.x - 20 && x < A.x + A.w + 20) { g.ln(max(A.x, X - S * 1.5), Y + c.b * S, min(A.x + A.w, X + S * 1.5), Y + c.b * S, 'sub/60', 1, [3, 4]); g.ci(x, y, max(1.6, c.k * S), '#12161c', 'sub/70', 1); } } else g.tx('행성이 별 뒤쪽에 있다', X, Y, '#12161c', 12, 'center', 'middle', 600); g.tx('지구에서 본 별', X, A.y + 6, 'sub', 11.5, 'center');
      const D = blocked(c.b, c.k), dm = max(D, c.k * c.k, 1e-5), sg = p.n ? 6e-5 : 0, xr = max(0.004, c.T ? W : 0.03), V = g.plot(B, { x: [-xr, xr], y: [1 - max(1.35 * dm, 4 * sg), 1 + max(0.25 * dm, 3 * sg)], xl: '공전 주기에 대한 시각', yl: '별의 밝기', nx: g.nar ? 4 : 6, ny: 4, pad: [20, 10, 33, 58] }), fl = (f) => { const t = f * TAU; return cos(t) > 0 ? 1 - blocked(hypot(c.A * sin(t), c.b * cos(t)), c.k) : 1; }; if (p.n) for (let i = 0; i < 120; i++) { const f = -xr + (2 * xr * (i + 0.5)) / 120; g.ci(V.X(f), V.Y(fl(f) + sg * s.N[i]), 1.8, 's1/70'); } V.cv(range(161, (i) => { const f = -xr + (2 * xr * i) / 160; return [f, fl(f)]; }), 's1', 2.2); if (abs(ph) < xr) V.dot(ph, fl(ph), 's1', 5.5);
      const sv = p.n ? 1.5 : 0, Km = max(c.K, sv * 1.6, 0.05), U = g.plot(C, { x: [-0.12, 0.88], y: [-1.5 * Km, 1.5 * Km], xl: '공전 주기에 대한 시각', yl: '별의 시선 속도 (m/s)', ny: 4, nx: 5, pad: [20, 10, 33, 58] }); if (p.n) for (let i = 0; i < 60; i++) { const f = -0.12 + (i + 0.5) / 60; g.ci(U.X(f), U.Y(-c.K * sin(f * TAU) + sv * s.N[200 + i]), 1.9, 's2/70'); } U.fn((f) => -c.K * sin(f * TAU), 's2', 2.2); U.dot(ph, -c.K * sin(th), 's2', 5.5);
    },
    read(s, p) { const c = planet(p), D = c.T ? blocked(c.b, c.k) : 0; return [['밝기 감소', D ? (D > 1e-3 ? fx(D * 100, 2) + '%' : fx(D * 1e6, 0) + ' ppm') : '없음', D ? null : 'warn'], ['가리는 시간', c.T ? fx(c.T, 1) + '시간' : '–'], ['별의 속도 진폭 K', sig(c.K, 3) + ' m/s'], ['궤도 반지름', sig(c.a, 3) + ' AU']]; } },
  q: [['별의 시선 속도만 재면 행성의 질량을 정확히 알 수 있는가?', '최솟값만 알 수 있다. 측정되는 것은 $m\\sin i$이고 궤도의 기울기 $i$를 모르기 때문이다. 행성이 별 앞을 지나는 것이 함께 관측되면 $i$가 90°에 가깝다는 것을 알게 되어 질량이 정해진다.'], ['초기에 발견된 행성에 별과 아주 가까운 거대 행성이 많았던 이유는 우주에 그런 행성이 가장 흔하기 때문인가?', '아니다. 무겁고 가까울수록 별을 크게 흔들고 자주 가리므로 찾기 쉬웠던 것이다. 관측 방법이 만드는 치우침(선택 효과)이다. 이를 보정하면 작은 행성이 훨씬 흔하다.']],
  x: R`## 직관
가로등 앞을 지나는 나방은 직접 보이지 않아도 불빛이 살짝 어두워지는 것으로 알 수 있다. 또 무거운 아이와 손을 잡고 도는 어른이 조금씩 흔들리듯, 별도 행성과 함께 돌며 흔들린다.
## 식 현상으로 크기 재기
행성이 별 앞을 지나면 가려진 넓이만큼 어두워진다.
$$\frac{\Delta F}F\approx\left(\frac{R_p}{R_\star}\right)^2$$
목성은 태양 빛의 약 1%, 지구는 0.0084%를 가린다. 별의 가장자리는 가운데보다 어두워서 밝기 곡선의 바닥이 둥글다.
## 시선 속도로 질량 재기
별과 행성은 공통 질량 중심을 돈다. 운동량이 상쇄되므로 $M_\star v_\star=m_pv_p$이다. 케플러 제3법칙으로 $v_p$를 구해 넣으면
$$K=\left(\frac{2\pi G}P\right)^{1/3}\frac{m_p\sin i}{M_\star^{2/3}}$$
이다($m_p\ll M_\star$, 원 궤도). 별빛의 스펙트럼선은
$$\frac{\Delta\lambda}\lambda=\frac{v}c$$
만큼 움직인다. 목성이 태양을 흔드는 속도는 12.5 m/s, 지구는 0.09 m/s이다.
## 두 방법을 합치면
크기와 질량을 모두 알면 평균 밀도를 얻는다. 밀도로 암석 행성인지 기체 행성인지 가를 수 있다.
## 발견의 역사
1995년 마요르와 쿠엘로가 페가수스자리 51의 흔들림(진폭 약 56 m/s, 주기 4.23일)에서 태양과 비슷한 별을 도는 첫 행성을 찾았다. HD 209458 b는 별을 가리는 것이 처음 관측된 행성이다.`,
  lim: '원 궤도이고 별의 반지름은 질량의 0.8제곱에 비례한다고 두었다. 그래서 실제 측정값과 몇 % 다를 수 있다. 측정 점은 실제 자료가 아니라 이론 곡선에 무작위 잡음(밝기 60 ppm, 속도 1.5 m/s)을 더한 모의 자료다. 별의 흑점과 맥동은 무시했다.', next: ['doppler', 'kepler', 'hohmann'],
  terms: [['식 현상(통과)', 'transit', '행성이 별 앞을 지나며 별빛을 가리는 현상.'], ['시선 속도', 'radial velocity', '관측자를 향하거나 멀어지는 방향의 속도.'], ['주연 감광', 'limb darkening', '별의 가장자리가 가운데보다 어둡게 보이는 현상.'], ['선택 효과', 'selection effect', '관측 방법 때문에 특정한 대상이 더 많이 발견되는 치우침.']],
  how: '별의 밝기는 가장자리가 어두운 별(이차 감광 법칙, 계수 0.40과 0.26)에서 행성이 가린 부분을 수치 적분해 구한다. 행성이 별 앞을 지날 때는 천천히 재생한다.' },
];

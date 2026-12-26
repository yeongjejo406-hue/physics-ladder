import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, range, fx, sig, mod, exp, log, log10, floor, ceil, round, atan2, asin, sinh } from '../core/util.js';
import { C as TH } from '../core/gfx.js';
import { fieldLines, MOTION, mirB, boris, PIC, growTS } from './x12_mag.js';
const R = String.raw, RGB = (k) => TH.rgb[k] || [128, 128, 128], CC = 29.9792458;
// 배열 인자 |AF|²/N²
export const af2 = (N, d, del, th) => { const p = (TAU * d * sin(th) - del) / 2, s = sin(p); return abs(s) < 1e-9 ? 1 : (sin(N * p) / (N * s)) ** 2; };
export default [
{ id: 'waveguide', t: '도파관과 차단 진동수', en: 'waveguide', lv: 3, ib: [],
  s: '금속 관 속을 지나는 전자기파가 어느 진동수 아래에서는 왜 전혀 전달되지 않는지, 두 평면파의 지그재그 반사로 이해한다.',
  sim: { ar: [1.12, 0.54], p: { f: ['진동수', 'GHz', 2, 20, 0.1, 10], a: ['관의 폭 a', 'cm', 1, 5, 0.1, 2.3], m: ['모드 번호 m', '', 1, 3, 1, 1], r: ['두 평면파로 나누어 보기', true] }, pre: [['전달됨', { f: 10, a: 2.3, m: 1 }], ['차단 바로 위', { f: 6.8, a: 2.3, m: 1 }], ['차단됨', { f: 5, a: 2.3, m: 1 }]], c(p) { const fc = (p.m * CC) / (2 * p.a), k = (TAU * p.f) / CC, kc = (p.m * PI) / p.a, d = k * k - kc * kc; return { fc, k, kc, on: d > 0, kz: sqrt(abs(d)) }; }, init: () => ({ ph: 0, F: new Float32Array(200 * 40) }), step(s, p, dt) { s.ph += dt * TAU * 0.7 * (p.f / 10); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.4, 0.6], 18) : g.rows(g.R, [0.46, 0.54], 18), c = this.c(p), L = 14, r = { x: A.x + 4, y: A.y + 18, w: A.w - 8, h: min(A.h - 24, ((A.w - 8) / L) * p.a * 1.6) }; r.y = A.y + 16 + (A.h - 22 - r.h) / 2; for (let j = 0; j < 40; j++) { const x = ((j + 0.5) / 40) * p.a, S = sin(c.kc * x); for (let i = 0; i < 200; i++) { const z = ((i + 0.5) / 200) * L; s.F[j * 200 + i] = S * (c.on ? sin(c.kz * z - s.ph) : exp(-c.kz * z) * sin(-s.ph)); } } g.field(s.F, 200, 40, r, { map: 'div', lo: -1, hi: 1 }); g.ln(r.x, r.y, r.x + r.w, r.y, 'ink', 4); g.ln(r.x, r.y + r.h, r.x + r.w, r.y + r.h, 'ink', 4); g.tx('위에서 본 관 속의 전기장(화면에 수직한 성분)', A.x + 2, A.y + 5, 'sub', 11.5); g.tx(`${fx(L, 0)} cm`, r.x + r.w, A.y + 5, 'sub', 11.5, 'right');
      if (p.r && c.on) { const t = c.kz / c.kc, dz = p.a * t, S = r.w / L; g.clip(r, () => { for (const [q, col] of [[0, 's4'], [1, 's3']]) { const P = []; let z = -dz * 2 * q * 0, up = q; for (let i = 0; i < 40 && z < L + dz; i++) { P.push([r.x + z * S, up ? r.y : r.y + r.h]); z += dz; up = 1 - up; } g.pl(P, col, 2); } }); }
      const [C, D] = g.nar ? g.rows(B, [0.62, 0.38], 14) : g.cols(B, [0.56, 0.44], 28), V = g.plot(C, { x: [0, 5], y: [0, 21], xl: '관을 따라간 파수 k_z (rad/cm)', yl: '진동수 (GHz)' }); V.fn((k) => (k * CC) / TAU, 'sub', 1.4, [4, 4]); for (const m of [1, 2, 3]) V.fn((k) => (CC / TAU) * sqrt(k * k + ((m * PI) / p.a) ** 2), m === p.m ? 's1' : 's1/35', m === p.m ? 2.8 : 1.4); V.hl(c.fc, 's8', `차단 ${fx(c.fc, 2)} GHz`, [5, 4]); if (c.on) V.dot(c.kz, p.f, 's2', 6); else V.dot(0, p.f, 's2', 6);
      const vg = c.on ? c.kz / c.k : 0, vp = c.on ? c.k / c.kz : Infinity, bar = (y, v, t, col) => { const w = D.w - 10, q = min(1, v / 2.5); g.tx(t, D.x, y - 13, 'ink', 12, 'left', 'middle', 500); g.re(D.x, y, w, 13, 'grid'); g.re(D.x, y, w * q, 13, col); g.ln(D.x + w * 0.4, y - 3, D.x + w * 0.4, y + 16, 'ink', 1.6); g.tx(isFinite(v) ? fx(v, 3) + ' c' : '–', D.x + w, y - 13, 'ink', 12, 'right', 'middle', 600); }; const y0 = D.y + D.h * 0.24; bar(y0, vp, '위상 속도(무늬가 움직이는 속력)', 's7'); bar(y0 + min(58, D.h * 0.42), vg, '군속도(에너지가 가는 속력)', 's3'); g.tx('세로줄: 빛의 속력 c', D.x, y0 + min(58, D.h * 0.42) + 30, 'sub', 11.5);
    },
    read(s, p) { const c = this.c(p); return [['차단 진동수', fx(c.fc, 2) + ' GHz'], ['상태', c.on ? '전달됨' : '차단됨', c.on ? null : 'warn'], [c.on ? '관 속의 파장' : '1/e로 줄어드는 길이', fx(c.on ? TAU / c.kz : 1 / c.kz, 2) + ' cm'], ['자유 공간의 파장', fx(CC / p.f, 2) + ' cm']]; } },
  q: [['관의 폭을 절반으로 줄이면 차단 진동수는 어떻게 되는가?', '2배가 된다. 폭 방향으로 반파장이 들어가야 하므로 폭이 좁을수록 더 짧은 파장, 곧 더 높은 진동수가 필요하다.'], ['위상 속도가 빛보다 빠르다면 정보를 빛보다 빨리 보낼 수 있는가?', '보낼 수 없다. 위상 속도는 무늬의 마루가 움직이는 속력일 뿐이다. 신호의 에너지는 군속도로 가며 $v_pv_g=c^2$이므로 항상 c보다 느리다.']],
  x: R`## 직관
전자레인지 문의 작은 구멍으로 안은 들여다보이지만 마이크로파는 나오지 못한다. 구멍이 가시광선의 파장보다는 훨씬 크고 마이크로파의 파장보다는 훨씬 작기 때문이다. 도파관도 같은 원리로 긴 파장을 막는다.
## 경계 조건
완전한 도체의 표면에서는 전기장의 나란한 성분이 0이다. 폭이 $a$인 관에서 $E_y$가 양쪽 벽에서 0이 되려면
$$E_y=E_0\sin\frac{m\pi x}{a}\,e^{i(k_zz-\omega t)}$$
이어야 한다. 파동 방정식에 넣으면 다음과 같다.
$$k_z^2=\frac{\omega^2}{c^2}-\left(\frac{m\pi}a\right)^2$$
## 차단
$k_z$가 실수이려면
$$f>f_c=\frac{mc}{2a}$$
이어야 한다. 이보다 낮으면 $k_z=i\kappa$가 되어 $e^{-\kappa z}$로 줄어들 뿐 에너지를 나르지 못한다.
## 지그재그로 보기
사인 함수를 두 지수 함수로 나누면 비스듬한 두 평면파가 된다. 벽에서 반사되며 나아가는 파동이다. 진행 방향과 이루는 각이 $\theta$이면
$$\cos\theta=\frac{k_z}{k}=\sqrt{1-\left(\frac{f_c}f\right)^2}$$
이다. $f\to f_c$에서는 벽 사이를 수직으로 오갈 뿐 앞으로 가지 못한다.
## 두 가지 속도
$$v_p=\frac\omega{k_z}=\frac c{\cos\theta},\qquad v_g=\frac{d\omega}{dk_z}=c\cos\theta$$
## 질량과의 유사성
분산 관계 $\omega^2=c^2k_z^2+\omega_c^2$은 상대론적 입자의 $E^2=(pc)^2+(mc^2)^2$과 같은 꼴이다. 관에 갇힌 빛은 정지 질량 $\hbar\omega_c/c^2$을 가진 입자처럼 행동한다. 여분 차원에 갇힌 장이 질량을 갖는다는 칼루자–클라인 이론의 생각도 같은 구조다.`,
  lim: '벽을 완전한 도체로 두었고, 전기장이 진행 방향에 수직이며 높이 방향으로 고른 모드($\\text{TE}_{m0}$)만 다루었다. 실제 벽에서는 표면 전류 때문에 조금씩 감쇠한다. 광섬유는 금속 벽 대신 굴절률 차이에 의한 전반사로 빛을 가둔다.', next: ['fdtd', 'wave-packet'],
  terms: [['도파관', 'waveguide', '파동을 벽으로 가두어 한 방향으로 보내는 구조.'], ['차단 진동수', 'cutoff frequency', '그 아래에서는 모드가 전파하지 못하는 진동수.'], ['모드', 'mode', '경계 조건을 만족하는 정해진 장의 모양.'], ['소멸파', 'evanescent wave', '진동하며 나아가지 않고 거리에 따라 지수적으로 줄어드는 장.']],
  how: '정확한 해를 그린 것이다. 세로 방향은 보기 쉽게 1.6배로 늘렸다. 폭 2.3 cm는 실제로 8~12 GHz 대역에 쓰는 도파관의 폭과 비슷하다.' },

{ id: 'radiation', t: '가속하는 전하의 복사', en: 'radiation from accelerated charge', lv: 3, ib: [],
  s: '전하가 멈추거나 흔들릴 때 전기력선에 생긴 꺾임이 빛의 속력으로 퍼져 나가는 모습에서 전자기파가 어떻게 생기는지 본다.',
  sim: { ar: [1.2, 0.56], re: ['k', 'b'], p: { k: ['운동', { s: '갑자기 멈춤', o: '진동', c: '원운동', u: '등속 운동' }, 's'], b: ['최대 속력 v/c', '', 0.05, 0.9, 0.01, 0.5] }, pre: [['느린 진동(쌍극자)', { k: 'o', b: 0.2 }], ['빠른 원운동(싱크로트론)', { k: 'c', b: 0.85 }], ['빠른 등속 운동', { k: 'u', b: 0.85 }]], init: () => ({ u: 0 }), step(s, p, dt) { s.u += dt * 0.75; if ((p.k === 's' || p.k === 'u') && s.u > 5.6) s.u = 0; },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.68, 0.32], 14) : g.cols(g.R, [0.64, 0.36], 26), V = g.view(A, [-3.6, 3.6], [-3.4, 3.4]), t = p.k === 'o' || p.k === 'c' ? s.u + 8 : s.u, L = fieldLines(p.k, p.b, t, 24, 7.5, 0.025), M = MOTION[p.k](p.b), q = M.r(t), v = M.v(t); g.clip(A, () => { if (p.k === 's' && t > 1.2) { const R1 = t - 1.2, x0 = 0; g.ci(V.X(x0), V.Y(0), R1 * V.sx, null, 's4/60', 7); } for (const P of L) g.pl(P.map((z) => [V.X(z[0]), V.Y(z[1])]), 's1', 1.5); if (p.k === 'c') g.ci(V.X(0), V.Y(0), (p.b / 1.25) * V.sx, null, 'sub', 1.2, [3, 3]); g.ci(V.X(q[0]), V.Y(q[1]), 6.5, 's8', 'stage', 2); if (hypot(...v) > 0.02) g.ar(V.X(q[0]), V.Y(q[1]), V.X(q[0]) + v[0] * 60, V.Y(q[1]) - v[1] * 60, 's2', 3.4); }); g.leg([['전기력선', 's1'], ['속도', 's2'], ...(p.k === 's' ? [['꺾임이 지나는 곳', 's4']] : [])], A.x, A.y + 8);
      const b = p.b, lin = p.k !== 'c', f = (a) => (p.k === 'u' ? 0 : lin ? sin(a) ** 2 / (1 - b * cos(a)) ** 5 : (cos(a) - b) ** 2 / (1 - b * cos(a)) ** 5); let m = 1e-9; for (let i = 0; i < 360; i++) m = max(m, f(i * DEG)); s.pk = p.k === 'u' ? NaN : range(361, (i) => i * 0.5).reduce((a, d) => (f(d * DEG) > f(a * DEG) ? d : a), 0); const S = min(B.w, B.h - 24) * 0.46, X = B.x + B.w / 2, Y = B.y + 18 + (B.h - 18) / 2; g.tx('방향에 따른 복사의 세기(최대 속력일 때)', B.x, B.y + 6, 'sub', 11.5); g.ci(X, Y, S, null, 'line', 1); g.ln(X - S, Y, X + S, Y, 'line', 1); g.ln(X, Y - S, X, Y + S, 'line', 1); if (p.k !== 'u') { const k = lin && b < 0.02 ? 1 : 1; g.pl(range(361, (i) => { const a = i * DEG, r = (S * f(a)) / m; return [X + r * cos(a), Y - r * sin(a)]; }), 's4', 2, { fill: 's4/30', close: true }); g.ar(X, Y, X + S * 0.55, Y, 's2', 2.6); g.tx('속도 방향', X + S * 0.55, Y + 13, 'sub', 11, 'center'); } else g.tx('복사가 없다', X, Y - 12, 'ink', 13, 'center', 'middle', 600);
    },
    read(s, p) { const g2 = 1 / (1 - p.b * p.b), g = sqrt(g2); return [['로런츠 인자 γ', fx(g, 3)], ['복사가 가장 센 방향', p.k === 'u' ? '복사 없음' : p.k === 'c' ? '속도 방향(앞쪽)' : `속도에서 ${fx(s.pk ?? 90, 1)}°`], ['같은 가속도의 느린 전하와 비교한 세기', p.k === 'u' ? '–' : fx(p.k === 'c' ? g2 ** 2 : g2 ** 3, 2) + '배'], ['지난 시간', fx(s.u, 1) + ' (거리/c)']]; } },
  q: [['일정한 속도로 움직이는 전하도 전자기파를 내는가?', '내지 않는다. 전기력선이 전하와 함께 움직이며 진행 방향에 수직인 쪽으로 빽빽해질 뿐 꺾임이 생기지 않는다. 전하와 함께 움직이는 관찰자에게는 정지한 전하이므로 당연한 결과다.'], ['전하가 멈춘 뒤, 멀리 있는 전기력선은 어디를 가리키는가?', '전하가 계속 움직였다면 있었을 곳을 가리킨다. 멈췄다는 소식이 빛의 속력으로 전해지므로, 아직 소식이 닿지 않은 바깥은 예전의 운동을 기준으로 한 모양 그대로다.']],
  x: R`## 직관
긴 줄의 한쪽 끝을 갑자기 흔들면 꺾임이 줄을 따라 퍼져 나간다. 전기력선도 전하에 붙은 줄과 비슷하다. 전하가 급히 움직이면 안쪽의 새 전기력선과 바깥쪽의 옛 전기력선이 이어지며 옆으로 꺾이고, 그 꺾임이 빛의 속력으로 달아난다. 이것이 전자기파다.
## 라모어 공식의 유도
속력 $v\ll c$인 전하가 시간 $\tau$ 동안 멈춘 뒤 시간 $t$가 지났다고 하자. 두께 $c\tau$인 껍질 안에서 전기력선은 옆으로 $vt\sin\theta$, 반지름 방향으로 $c\tau$만큼 이어진다.
$$\frac{E_\theta}{E_r}=\frac{vt\sin\theta}{c\tau}$$
$E_r=\dfrac{q}{4\pi\varepsilon_0r^2}$, $r=ct$, 가속도 $a=v/\tau$를 넣으면
$$E_\theta=\frac{qa\sin\theta}{4\pi\varepsilon_0c^2r}$$
이다. $1/r^2$이 아니라 $1/r$로 줄어들므로, 넓이 $4\pi r^2$에 대해 더한 에너지가 멀리서도 일정하다. 모두 더하면
$$P=\frac{q^2a^2}{6\pi\varepsilon_0c^3}$$
이다.
## 빠르게 움직일 때
상대론 효과로 방출된 방향이 앞쪽으로 모인다. 세기의 방향 분포는 가속도가 속도와 나란할 때
$$\frac{dP}{d\Omega}\propto\frac{\sin^2\theta}{(1-\beta\cos\theta)^5}$$
이고, 전체 세기는 $\gamma^6$배, 원운동에서는 $\gamma^4$배가 된다. 복사는 각도 $\sim1/\gamma$ 안에 몰린다.
## 나타나는 곳
- 안테나: 전자가 진동하며 전파를 낸다.
- X선관: 전자가 금속에 부딪혀 급히 멈추며 제동 복사를 낸다.
- 방사광 가속기: 원운동하는 전자가 접선 방향으로 강한 빛을 낸다.
- 하늘이 파란 이유: 공기 분자 속 전자가 빛에 흔들려 진동수의 네제곱에 비례하는 빛을 다시 낸다.

## 원자의 문제
원운동하는 전자는 이 식대로라면 약 $10^{-11}$초 만에 핵으로 떨어져야 한다. 원자가 안정하다는 사실이 고전 물리의 한계를 드러냈다.`,
  lim: '전하의 운동을 미리 정해 놓고 전기장을 구했다. 복사로 에너지를 잃어 운동이 바뀌는 효과(복사 반작용)는 넣지 않았다. 그림은 운동이 일어나는 평면의 전기력선이며, 원운동의 방향 분포도 궤도 평면 안의 값이다.', next: ['fdtd', 'phased-array', 'x-ray'],
  terms: [['라모어 공식', 'Larmor formula', '느린 전하가 가속될 때 내는 복사의 세기. 가속도의 제곱에 비례한다.'], ['지연 시각', 'retarded time', '지금 관측되는 장이 전하를 떠난 과거의 시각.'], ['제동 복사', 'bremsstrahlung', '전하가 급히 감속되며 내는 복사.'], ['싱크로트론 복사', 'synchrotron radiation', '빠른 전하가 원운동하며 앞쪽으로 몰아 내는 복사.']],
  how: '전하의 정지계에서 고르게 나온 방향을 광행차 식으로 바꾸고, 각 점을 빛의 속력으로 퍼뜨려 전기력선을 얻는다. 이 방법은 리에나르–비헤르트 장의 전기력선과 정확히 일치한다. 거리의 단위는 빛이 단위 시간에 가는 거리다.' },

{ id: 'phased-array', t: '안테나 배열과 빔 조향', en: 'phased array', lv: 3, ib: [],
  s: '나란히 놓인 안테나의 위상만 조금씩 어긋나게 해 전파의 빔을 돌리고, 간격이 너무 넓으면 왜 엉뚱한 빔이 생기는지 확인한다.',
  sim: { ar: [1.16, 0.56], p: { N: ['안테나의 수', '', 1, 16, 1, 8], d: ['안테나 사이의 간격 d/λ', '', 0.1, 1.5, 0.05, 0.5], a: ['이웃한 안테나의 위상 차이', '°', -180, 180, 5, 60], s: ['빔을 자동으로 움직이기', false] }, pre: [['정면으로', { N: 8, d: 0.5, a: 0 }], ['30° 옆으로', { N: 8, d: 0.5, a: 90 }], ['간격이 너무 넓음', { N: 8, d: 1.2, a: 60 }], ['안테나 하나', { N: 1, d: 0.5, a: 0 }]], init: () => ({ ph: 0, c: 0 }), step(s, p, dt, api) { s.ph += dt * TAU * 0.9; if (p.s) { s.c += dt; const a = round((130 * sin(s.c * 0.8)) / 5) * 5; if (a !== p.a) api.set('a', a); } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.62, 0.38], 16) : g.cols(g.R, [0.58, 0.42], 26), nx = 132, W = 15, H = (W * A.h) / A.w, ny = max(40, round((nx * A.h) / A.w)), del = p.a * DEG, key = [p.N, p.d, p.a, nx, ny].join(); if (s.key !== key) { s.key = key; const C = (s.C = new Float32Array(nx * ny)), S = (s.S = new Float32Array(nx * ny)); s.F = new Float32Array(nx * ny); for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const x = ((i + 0.5) / nx - 0.5) * W, y = ((j + 0.5) / ny) * H - 0.6; let c = 0, q = 0; for (let n = 0; n < p.N; n++) { const r = max(0.12, hypot(x - (n - (p.N - 1) / 2) * p.d, y)), f = TAU * r + n * del, a = 1 / sqrt(r); c += a * cos(f); q += a * sin(f); } C[j * nx + i] = c; S[j * nx + i] = q; } } const co = cos(s.ph), si = sin(s.ph), k = 1.6 / sqrt(p.N) / (p.N > 1 ? 1.25 : 0.9); for (let i = 0; i < nx * ny; i++) s.F[i] = (s.C[i] * co + s.S[i] * si) * k; g.field(s.F, nx, ny, A, { map: 'div', lo: -1.3, hi: 1.3 }); g.re(A.x, A.y, A.w, A.h, null, 'line', 1); const X = (x) => A.x + (x / W + 0.5) * A.w, Y = (y) => A.y + A.h - ((y + 0.6) / H) * A.h; for (let n = 0; n < p.N; n++) g.ci(X((n - (p.N - 1) / 2) * p.d), Y(0), 5, 's4', 'stage', 1.6); const sn = del / (TAU * p.d); if (p.N > 1 && abs(sn) <= 1) { const t = asin(sn), l = min(H * 0.86, (W * 0.48) / max(0.2, abs(sin(t)))); g.ln(X(0), Y(0), X(l * sin(t)), Y(l * cos(t)), 's4', 2, [7, 5]); }
      const U = g.plot(B, { x: [-90, 90], y: [0, 1.08], xl: '정면에서 벗어난 각 (°)', yl: '멀리서 본 세기(최대 = 1)', xt: [[-90], [-60], [-30], [0], [30], [60], [90]] }); U.area((t) => af2(p.N, p.d, del, t * DEG), 's1/25'); U.fn((t) => af2(p.N, p.d, del, t * DEG), 's1', 2.4); if (p.N > 1 && abs(sn) <= 1) U.vl(asin(sn) / DEG, 's4', '빔', [5, 4]);
    },
    read(s, p) { const sn = (p.a * DEG) / (TAU * p.d), t0 = abs(sn) <= 1 ? asin(sn) : NaN, g = []; for (let m = -3; m <= 3; m++) if (m && abs(sn + m / p.d) <= 1) g.push(asin(sn + m / p.d) / DEG); const bw = p.N > 1 && isFinite(t0) ? (0.886 / (p.N * p.d * cos(t0))) / DEG : NaN; return [['빔의 방향', p.N === 1 ? '모든 방향' : isFinite(t0) ? fx(t0 / DEG, 1) + '°' : '배열을 따라감'], ['빔의 폭(반값)', isFinite(bw) && bw < 120 ? '약 ' + fx(bw, 0) + '°' : '–'], ['격자 로브', p.N > 1 && g.length ? g.map((v) => fx(v, 0) + '°').join(', ') : '없음', p.N > 1 && g.length ? 'warn' : null], ['정면 세기(하나일 때의)', `${p.N ** 2}배까지`]]; } },
  q: [['안테나의 수를 2배로 늘리면 빔의 폭과 최대 세기는 어떻게 되는가?', '폭은 절반이 되고 최대 세기는 4배가 된다. 전체 전력은 2배인데 절반의 폭에 모이기 때문이다.'], ['간격이 파장과 같으면 정면 말고 어느 방향으로 또 빔이 나가는가?', '배열을 따라가는 ±90° 방향이다. 이웃한 안테나의 경로차가 정확히 한 파장이 되어 다시 위상이 맞는다. 회절격자의 1차 극대와 같은 현상이다.']],
  x: R`## 직관
운동장에 나란히 선 사람들이 동시에 발을 구르면 물결이 정면으로 간다. 왼쪽 사람부터 조금씩 늦게 구르면 물결이 비스듬히 간다. 안테나를 움직이지 않고도 위상만으로 빔의 방향을 바꿀 수 있다.
## 배열 인자
간격이 $d$인 $N$개의 안테나가 위상을 $\delta$씩 앞서거나 늦춰 같은 세기로 낸 파동을 각 $\theta$인 먼 곳에서 더한다. 이웃한 파동의 위상차는 $\psi=kd\sin\theta-\delta$이므로 등비급수의 합이 된다.
$$\left|\sum_{n=0}^{N-1}e^{in\psi}\right|^2=\frac{\sin^2(N\psi/2)}{\sin^2(\psi/2)}$$
## 빔의 방향
$\psi=0$인 방향에서 모두 보강된다.
$$\sin\theta_0=\frac{\delta}{kd}=\frac{\delta}{2\pi}\frac\lambda d$$
## 빔의 폭
첫째 영점은 $N\psi/2=\pi$에서 나타난다. 전체 길이가 $L=Nd$이면 폭은
$$\Delta\theta\approx0.886\,\frac{\lambda}{L\cos\theta_0}$$
이다. 회절 한계와 같은 식이다. 큰 안테나가 더 좁은 빔을 만드는 이유다.
## 격자 로브
$\psi=2\pi m$도 보강 조건이다. 원하지 않는 방향의 빔을 막으려면
$$d<\frac{\lambda}{1+|\sin\theta_0|}$$
이어야 한다. 그래서 간격을 대개 반 파장으로 한다.
## 쓰임새
- 5세대 이동 통신과 위성 인터넷 단말은 사용자를 향해 빔을 전자적으로 돌린다.
- 의료용 초음파는 같은 방법으로 소리를 모으고 훑는다.
- 전파 망원경 배열은 거꾸로 받은 신호를 위상을 맞추어 더해 지구 크기의 망원경처럼 쓴다.`,
  lim: '안테나 하나하나가 모든 방향으로 고르게 낸다고 두고, 안테나끼리의 영향(상호 결합)을 무시했다. 2차원 그림이라 파동의 진폭이 거리의 제곱근에 반비례한다. 세기를 고르게 하지 않고 가운데를 세게 하면 옆으로 새는 작은 빔을 줄일 수 있지만 빔이 넓어진다.', next: ['fraunhofer', 'fdtd'],
  terms: [['위상 배열', 'phased array', '여러 안테나의 위상을 조절해 빔의 방향을 바꾸는 장치.'], ['배열 인자', 'array factor', '안테나의 배치와 위상으로 정해지는 방향별 세기.'], ['격자 로브', 'grating lobe', '간격이 넓을 때 생기는, 원하지 않는 방향의 강한 빔.'], ['상반성', 'reciprocity', '보내는 방향 분포와 받는 방향 분포가 같은 성질.']],
  how: '각 안테나에서 퍼지는 원형 파동을 더해 그린다. 노란 점이 안테나이고, 화면의 가로 길이는 파장의 15배다. 빔의 폭은 안테나가 여러 개일 때의 근사식이다.' },

{ id: 'magnetic-mirror', t: '자기 거울과 플라스마 가둠', en: 'magnetic mirror', lv: 3, ib: ['D.3'],
  s: '자기장이 센 곳에서 입자가 튕겨 돌아오는 이유를 보존되는 자기 모멘트로 설명하고, 어떤 입자가 새어 나가는지 예측한다.',
  sim: { ar: [1.14, 0.54], re: true, p: { a: ['가운데에서 속도와 자기장의 각', '°', 5, 88, 1, 60], R: ['거울비 B_{끝}/B_{가운데}', '', 1.5, 6, 0.1, 3] }, pre: [['갇힌 입자', { a: 60, R: 3 }], ['새어 나가는 입자', { a: 28, R: 3 }], ['경계 바로 위', { a: 37, R: 3 }]],
    init(p) { const v = 0.055, a = p.a * DEG; return { r: [0.24, (v * sin(a)) * 1, 0], v: [v * sin(a), 0, v * cos(a)], v0: v, tr: [], M: [], T: 0, k: p.R - 1 }; }, step(s, p, dt, api) { const D = dt * 26, n = ceil(D / 0.06); for (let i = 0; i < n; i++) { [s.r, s.v] = boris(s.r, s.v, s.k, D / n); if (i % 2 === 0) s.tr.push([s.r[2], s.r[0]]); } s.T += D; const B = mirB(...s.r, s.k), b = hypot(...B), vp = (s.v[0] * B[0] + s.v[1] * B[1] + s.v[2] * B[2]) / b, v2 = s.v[0] ** 2 + s.v[1] ** 2 + s.v[2] ** 2; s.vp = vp; s.vt = sqrt(max(0, v2 - vp * vp)); s.M.push([s.t, (v2 - vp * vp) / b / (s.v0 * sin(p.a * DEG)) ** 2, vp / s.v0]); while (s.tr.length > 2600) s.tr.shift(); if (s.M.length > 1500) s.M.shift(); if (abs(s.r[2]) > 1.3) { s.lost = true; api.stop(); } },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.52, 0.48], 18), V = g.view(A, [-1.32, 1.32], [-0.52, 0.52], false), k = p.R - 1; g.clip(A, () => { for (const r0 of [0.1, 0.24, 0.38, 0.52]) for (const q of [1, -1]) g.pl(range(81, (i) => { const z = -1.35 + (2.7 * i) / 80; return [V.X(z), V.Y((q * r0) / sqrt(1 + k * z * z))]; }), 'sub/65', 1.4); g.ln(V.X(-1.32), V.Y(0), V.X(1.32), V.Y(0), 'line', 1, [3, 4]); for (const z of [-1, 1]) { g.re(V.X(z) - 7, V.Y(0.5), 14, V.Y(0.36) - V.Y(0.5), 's4'); g.re(V.X(z) - 7, V.Y(-0.36), 14, V.Y(-0.5) - V.Y(-0.36), 's4'); } g.pl(s.tr.map((q) => [V.X(q[0]), V.Y(q[1])]), 's1', 1.4); g.ci(V.X(s.r[2]), V.Y(s.r[0]), 6, 's2', 'stage', 2); }); g.tx('코일', V.X(1), V.Y(0.5) - 2, 'sub', 11.5, 'center', 'middle', 400, true); g.tx('옆에서 본 모습(자기력선과 입자의 궤적)', A.x, A.y + 6, 'sub', 11.5, 'left', 'middle', 400, true); if (s.lost) g.tx('새어 나갔다', V.X(0), V.Y(-0.4), 's8', 15, 'center', 'middle', 700, true);
      const [C, D] = g.cols(B, g.nar ? [1, 1] : [0.42, 0.58], g.nar ? 14 : 28), W = g.plot(C, { x: [-1.1, 1.1], y: [0, 1.1], xl: '나란한 속도 v∥/v', yl: '수직인 속도 v⊥/v', nx: 3 }), ac = asin(1 / sqrt(p.R)); W.cl(() => { for (const q of [1, -1]) g.pl([[W.X(0), W.Y(0)], [W.X(q * 1.5 * cos(0)), W.Y(0)], [W.X(q * 1.5 * cos(ac)), W.Y(1.5 * sin(ac))]], null, 0, { fill: 's8/28', close: true }); }); W.cv(range(61, (i) => [cos((i * PI) / 60), sin((i * PI) / 60)]), 'sub', 1.4); const a = p.a * DEG; W.dot(cos(a), sin(a), 's4', 5, '가운데', cos(a) > 0.5 ? 'right' : 'left'); W.dot((s.vp ?? s.v0 * cos(a)) / s.v0, (s.vt ?? s.v0 * sin(a)) / s.v0, 's2', 5.5); W.tx('새는 영역', 0.62, 0.12, 's8', 11.5, 'center', 'middle', 600);
      const t1 = max(12, s.t), U = g.plot(D, { x: [t1 - 12, t1], y: [-1.1, 1.35], xl: '시간 (s)', yl: '처음 값에 대한 비' }); U.cv(s.M.map((q) => [q[0], q[2]]), 's2', 1.8); U.cv(s.M.map((q) => [q[0], q[1]]), 's7', 2.6); g.leg([['μ', 's7'], ['v∥', 's2']], U.b.x + U.b.w, U.b.y - 11, 'right');
    },
    read(s, p) { const ac = asin(1 / sqrt(p.R)) / DEG, z = p.a > ac ? sqrt((1 / sin(p.a * DEG) ** 2 - 1) / (p.R - 1)) : NaN, m = s.M.length ? s.M[s.M.length - 1][1] : 1; return [['새지 않는 최소 각', fx(ac, 1) + '°'], ['예측', p.a > ac ? '갇힌다' : '새어 나간다', p.a > ac ? null : 'warn'], ['튕기는 위치(이론)', isFinite(z) ? fx(z, 2) + ' (끝 = 1)' : '–'], ['자기 모멘트의 비', fx(m, 3)]]; } },
  q: [['자기력은 일을 하지 않는다. 그런데 무엇이 입자를 되돌려 보내는가?', '자기력선이 모이는 곳에서는 자기장에 비스듬한 성분이 생겨, 자기력이 약한 쪽을 향하는 성분을 갖는다. 속력은 그대로이고 나란한 운동이 회전 운동으로 바뀔 뿐이다.'], ['입자의 속력을 2배로 높이면 더 쉽게 새어 나가는가?', '그렇지 않다. 새는지는 가운데에서의 각도와 거울비로만 정해지고 속력과는 관계없다. 다만 너무 빨라 회전 반지름이 커지면 자기 모멘트가 보존되지 않게 된다.']],
  x: R`## 직관
팔을 모으면 빨리 도는 피겨 선수처럼, 입자는 자기장이 센 곳으로 갈수록 빨리 회전한다. 전체 속력은 일정하므로 회전에 쓴 만큼 앞으로 가는 속도가 줄고, 다 쓰면 멈췄다가 돌아온다.
## 자기 모멘트의 보존
회전하는 입자는 작은 고리 전류와 같고, 그 자기 모멘트는
$$\mu=\frac{mv_\perp^2}{2B}$$
이다. 한 번 회전하는 동안 자기장이 조금만 변하면 $\mu$는 거의 일정하다. 이는 회전 운동의 작용 변수 $\oint p\,dq$에 비례하는 [[adiabatic-invariant|단열 불변량]]이다.
## 튕기는 조건
에너지 보존 $v^2=v_\parallel^2+v_\perp^2$과 $v_\perp^2\propto B$를 함께 쓰면
$$v_\parallel^2=v^2\left(1-\frac{B}{B_0}\sin^2\alpha_0\right)$$
이다. $B=B_0/\sin^2\alpha_0$인 곳에서 $v_\parallel=0$이 되어 되돌아온다. 끝의 자기장이 $B_m$이면
$$\sin^2\alpha_0>\frac{B_0}{B_m}=\frac1{R_m}$$
인 입자만 갇힌다. 나머지는 손실 원뿔로 빠져나간다.
## 힘으로 보기
평균하면 입자는 자기장의 기울기를 따라 힘을 받는다.
$$F_\parallel=-\mu\frac{\partial B}{\partial z}$$
전하의 부호와 관계없이 센 곳에서 밀려난다.
## 자연과 실험실
- 밴앨런대: 지구 자기장의 두 극이 거울 역할을 해 전자와 양성자를 가둔다. 새어 나온 입자가 대기와 부딪히면 오로라가 된다.
- 핵융합: 거울 장치는 끝으로 새는 입자를 막기 어려워, 자기력선을 고리로 이은 토카막이 주류가 되었다.
- 우주선의 가속: 움직이는 자기 거울 사이를 오가며 에너지를 얻는다(페르미 가속).`,
  lim: '입자 하나만 다루고 입자끼리의 충돌을 무시했다. 실제 플라스마에서는 충돌로 각도가 바뀌어 갇힌 입자도 조금씩 손실 원뿔로 들어간다. 자기장은 축 근처에서만 정확한 모양이다. 회전 반지름이 자기장이 변하는 길이에 비해 충분히 작아야 자기 모멘트가 보존된다.', next: ['adiabatic-invariant', 'two-stream'],
  terms: [['자기 거울', 'magnetic mirror', '자기장이 센 곳에서 대전 입자가 되돌아오는 구조.'], ['자기 모멘트', 'magnetic moment', '회전하는 입자의 고리 전류와 넓이의 곱. 천천히 변하는 자기장에서 보존된다.'], ['손실 원뿔', 'loss cone', '갇히지 않고 빠져나가는 속도 방향의 영역.'], ['거울비', 'mirror ratio', '끝과 가운데의 자기장 세기의 비.']],
  how: '운동 방정식을 에너지를 정확히 보존하는 보리스 방법으로 적분한다. 세로 방향은 조금 늘려 그렸다. 붉은 부분이 새어 나가는 속도 방향이다.' },

{ id: 'two-stream', t: '이류 불안정성과 입자–격자법', en: 'two-stream instability', lv: 4, ib: [],
  s: '반대로 흐르는 두 전자 빔이 스스로 만든 전기장으로 뭉쳐 위상공간의 소용돌이가 되는 과정을 입자 수만 개로 계산하고, 성장률을 이론과 비교한다.',
  sim: { ar: [1.32, 0.58], re: true, p: { k: ['파수 k v_0/ω_p', '', 0.2, 1.4, 0.02, 0.62], v: ['빔 안의 속도 퍼짐 v_{th}/v_0', '', 0, 0.6, 0.02, 0.04], m: ['상자 안의 파동 수', '', 1, 3, 1, 2] }, pre: [['가장 빠른 성장', { k: 0.62, v: 0.04, m: 2 }], ['짧은 파장은 안정', { k: 1.2, v: 0.04, m: 1 }], ['뜨거운 빔은 안정', { k: 0.62, v: 0.6, m: 1 }]],
    init(p) { const P = new PIC(1, p.v, p.k / p.m, p.m); return { P, H: [[0, log10(P.W())]], a: new Float32Array(180 * 110), b: new Float32Array(180 * 110), g: growTS(p.k) }; }, step(s, p, dt) { const n = max(1, round(dt * 120)); for (let i = 0; i < n; i++) s.P.step(0.1); s.H.push([s.P.t, log10(max(1e-14, s.P.W()))]); if (s.H.length > 2000) s.H.shift(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.6, 0.4], 16) : g.cols(g.R, [0.58, 0.42], 28), P = s.P, V = g.plot(A, { x: [0, P.L], y: [-3, 3], xl: '위치 x (v₀/ω_p)', yl: '속도 v/v₀' }), nx = 180, ny = 110; s.a.fill(0); s.b.fill(0); for (let i = 0; i < P.N; i++) { const a = min(nx - 1, floor((P.x[i] / P.L) * nx)), b = floor(((P.v[i] + 3) / 6) * ny); if (b >= 0 && b < ny) (i % 2 ? s.a : s.b)[b * nx + a]++; } const c1 = RGB('s1'), c2 = RGB('s2'), bg = RGB('stage'), k = 5.5; g.field(s.a, nx, ny, V.b, { smooth: false, paint: (d) => { for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const q = (ny - 1 - j) * nx + i, o = (j * nx + i) * 4, u = 1 - exp((-(s.a[q] + s.b[q]) * 2.2) / k), f = s.a[q] / (s.a[q] + s.b[q] || 1); for (let z = 0; z < 3; z++) d[o + z] = bg[z] * (1 - u) + (c1[z] * f + c2[z] * (1 - f)) * u; d[o + 3] = 255; } } }); g.re(V.b.x, V.b.y, V.b.w, V.b.h, null, 'line', 1.2); V.cv(range(P.G + 1, (i) => [(i * P.dx), clamp(P.E[i % P.G] * 1.2, -3, 3)]), 's4', 2); g.leg([['오른쪽으로 가던 전자', 's1'], ['왼쪽', 's2'], ['전기장', 's4']], V.b.x + V.b.w, V.b.y - 11, 'right');
      const t1 = max(45, P.t), U = g.plot(B, { x: [max(0, t1 - 90), t1], y: [-7, 0], xl: '시간 (1/ω_p)', yl: '전기장 에너지(로그)', yt: [[0, '1'], [-2, '10^{−2}'], [-4, '10^{−4}'], [-6, '10^{−6}']] }); U.cv(s.H, 's4', 2.4); if (s.g > 0.02) { const i = s.H.findIndex((q) => q[1] > -3.4); if (i > 0) { const [ta, wa] = s.H[i], q = (2 * s.g) / Math.LN10; U.cv([[ta - 14, wa - 14 * q], [ta + 9, wa + 9 * q]], 'ink', 1.5, [5, 4]); U.tx('이론의 기울기 2γ', ta + 1.5, wa - 0.7, 'ink', 11.5, 'left', 'middle', 400, true); } }
    },
    read(s, p) { const H = s.H, a = H.find((q) => q[1] > -4.2), b = H.find((q) => q[1] > -2.4), g = a && b && b[0] > a[0] + 1 ? ((b[1] - a[1]) * Math.LN10) / 2 / (b[0] - a[0]) : NaN; return [['성장률(차가운 빔 이론)', s.g > 0 ? fx(s.g, 3) + ' ω_p' : '안정', s.g > 0 ? null : 'warn'], ['시뮬레이션의 성장률', isFinite(g) ? fx(g, 3) + ' ω_p' : '–'], ['지난 시간', fx(s.P.t, 0) + ' /ω_p'], ['입자의 수', String(s.P.N)]]; } },
  q: [['전자들이 서로 밀어내는데 어떻게 뭉칠 수 있는가?', '한곳의 밀도가 조금 높아지면 그곳을 지나는 전자가 느려진다. 느려진 전자는 그 자리에 더 오래 머물러 밀도를 더 높인다. 반대로 흐르는 다른 빔이 같은 자리에서 같은 일을 하므로 서로를 키운다.'], ['빔의 속도가 넓게 퍼져 있으면 왜 안정해지는가?', '파동보다 조금 빠른 전자와 조금 느린 전자가 함께 있어, 파동이 에너지를 얻는 만큼 빼앗기기 때문이다. 속도 분포에 두 봉우리가 뚜렷이 나뉘어 있지 않으면 자라지 않는다.']],
  x: R`## 직관
양쪽에서 마주 오는 차들이 좁은 길에서 조금씩 속도를 줄이면 그 자리가 막히고, 막힘이 더 많은 차를 늦춘다. 두 전자 빔도 우연히 생긴 작은 밀도 차이를 스스로 키운다.
## 유체 모형의 선형 분석
밀도가 같은 두 빔이 속도 $\pm v_0$로 흐른다. 이온은 고정된 배경이다. 연속 방정식, 운동 방정식, 푸아송 방정식을 $e^{i(kx-\omega t)}$로 선형화하면
$$1=\frac{\omega_p^2}2\left[\frac1{(\omega-kv_0)^2}+\frac1{(\omega+kv_0)^2}\right]$$
이다. $\omega_p=\sqrt{ne^2/\varepsilon_0m}$은 전체 밀도의 플라스마 진동수다. 풀면
$$\omega^2=k^2v_0^2+\tfrac12\omega_p^2\pm\tfrac12\omega_p\sqrt{\omega_p^2+8k^2v_0^2}$$
이고, $kv_0<\omega_p$이면 한 근이 음수가 되어 $\omega=i\gamma$로 지수적으로 자란다. 가장 빠른 성장은
$$kv_0=\sqrt{\tfrac38}\,\omega_p,\qquad\gamma=\frac{\omega_p}{2\sqrt2}\approx0.354\,\omega_p$$
이다.
## 포화
전기장이 커지면 전자가 퍼텐셜의 골에 갇혀 돌기 시작한다. 위상공간에 소용돌이가 생기고 성장이 멈춘다. 여러 소용돌이는 합쳐져 더 큰 하나가 된다. 분포 함수는 [[phase-space|리우빌 정리]]에 따라 늘어나고 접힐 뿐 높이가 변하지 않는다(블라소프 방정식).
$$\partial_tf+v\,\partial_xf-\frac{eE}m\partial_vf=0$$
## 입자–격자법
입자 사이의 힘을 하나하나 더하면 $N^2$에 비례하는 계산이 필요하다. 대신
1. 입자의 전하를 격자에 나누어 준다.
2. 격자에서 푸아송 방정식을 푼다.
3. 격자의 전기장으로 입자를 민다.

를 되풀이하면 $N$에 비례하는 계산으로 줄어든다. 핵융합로, 우주 플라스마, 가속기 설계에 쓰는 표준 방법이다.
## 나타나는 곳
태양풍과 지구 자기권의 전자 구멍, 전자빔을 쓰는 마이크로파 발생기에서 관측된다.`,
  lim: '1차원 정전 모형이라 자기장과 옆 방향의 움직임이 없다. 실제 3차원에서는 옆으로 갈라지는 불안정성이 함께 나타난다. 입자 하나가 수많은 전자를 대신하므로 실제보다 잡음이 크다. 이론의 성장률은 속도 퍼짐이 없는 빔의 값이라, 퍼짐이 커지면 시뮬레이션이 더 작게 나온다.', next: ['phase-space', 'turbulence'],
  terms: [['플라스마 진동수', 'plasma frequency', '전자가 한꺼번에 밀려났다가 되돌아오며 진동하는 진동수.'], ['블라소프 방정식', 'Vlasov equation', '충돌이 없는 플라스마의 분포 함수가 따르는 방정식.'], ['입자–격자법', 'particle-in-cell method', '입자를 격자 위의 장과 번갈아 계산하는 플라스마 시뮬레이션 방법.'], ['미시 불안정성', 'microinstability', '속도 분포가 평형에서 벗어나 생기는 플라스마의 불안정성.']],
  how: '입자 24 000개, 격자 128칸, 시간 간격 $0.1/\\omega_p$로 계산한다. 푸아송 방정식은 푸리에 변환으로 푼다. 처음에 고른 파장의 아주 작은 흔들림(파장의 0.15%)을 준다. 상자 안의 파동 수가 2 이상이면 더 긴 파장도 들어갈 수 있어, 고른 파장이 안정해도 긴 파장이 자랄 수 있다.' },
];

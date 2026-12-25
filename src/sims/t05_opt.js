import { PI, TAU, DEG, sin, cos, tan, asin, sqrt, abs, hypot, min, max, clamp, range, lin, fx, sig, mod, exp, floor, fft2, log10, nm2rgb, css, atan2, round } from '../core/util.js';
const R = String.raw;
export const fresnel = (n1, n2, a) => { const s = (n1 / n2) * sin(a); if (s > 1) return { R: 1, b: NaN }; const b = asin(s), c1 = cos(a), c2 = cos(b), rs = (n1 * c1 - n2 * c2) / (n1 * c1 + n2 * c2), rp = (n2 * c1 - n1 * c2) / (n2 * c1 + n1 * c2); return { R: (rs * rs + rp * rp) / 2, Rs: rs * rs, Rp: rp * rp, b }; };
const sinc = (x) => (abs(x) < 1e-9 ? 1 : sin(x) / x);
export const slitI = (st, lam, d, b, N) => { const be = (PI * b * st) / lam, a = (PI * d * st) / lam, e = sinc(be) ** 2, g = abs(sin(a)) < 1e-9 ? 1 : (sin(N * a) / (N * sin(a))) ** 2; return [e * g, e]; };
const lag = (n, x) => { let a = 1, b = 1 - x; if (n === 0) return 1; for (let k = 1; k < n; k++) [a, b] = [b, ((2 * k + 1 - x) * b - k * a) / (k + 1)]; return b; };
export const wig = { coh: (x, p, q) => { const d = q.a, e = exp(2 * q.r); return exp(-e * (x - d) ** 2 - p * p / e) / PI; }, fock: (x, p, q) => { const z = x * x + p * p; return ((q.n % 2 ? -1 : 1) / PI) * exp(-z) * lag(q.n, 2 * z); }, cat: (x, p, q) => { const d = q.a, g = exp(-p * p); return (exp(-((x - d) ** 2)) * g + exp(-((x + d) ** 2)) * g + 2 * exp(-x * x) * g * cos(2 * d * p)) / (TAU * (1 + exp(-d * d))); }, th: (x, p, q) => { const s = 2 * q.n + 1; return exp(-(x * x + p * p) / s) / PI / s; } };
export default [
{ id: 'lens', t: '렌즈와 상', en: 'lenses and images', lv: 1, ib: [],
  s: '물체를 렌즈 쪽으로 옮기며 상이 어디에, 얼마나 크게, 어느 방향으로 생기는지 광선으로 추적한다.',
  sim: { pan: 'pan-y', still: true, ar: [0.78, 0.48], hint: '물체(파란 화살표)를 좌우로 끌 수 있다.', p: { k: ['렌즈', { v: '볼록 렌즈', c: '오목 렌즈' }, 'v'], f: ['초점 거리', 'cm', 5, 15, 0.5, 9], a: ['물체까지의 거리', 'cm', 3, 38, 0.5, 24], h: ['물체의 높이', 'cm', 2, 8, 0.5, 5] }, pre: [['초점 바깥', { k: 'v', f: 9, a: 24 }], ['초점의 2배', { k: 'v', f: 9, a: 18 }], ['돋보기', { k: 'v', f: 12, a: 7 }], ['오목 렌즈', { k: 'c', f: 10, a: 20 }]],
    init: () => ({}), drag(s, p, x, y, ph, g, api) { if (!s.V) return false; if (ph === 0 && s.V.ix(x) > 2) return false; api.set('a', clamp(round(-s.V.ix(x) * 2) / 2, 3, 38)); },
    draw(g, s, p) {
      const V = (s.V = g.view(g.R, [-40, 40], [-14, 14])), F = p.k === 'v' ? p.f : -p.f, a = p.a, h = p.h, b = abs(a - F) < 1e-6 ? Infinity : (a * F) / (a - F), m = -b / a, X = V.X, Y = V.Y, H = 13; g.ln(X(V.x0), Y(0), X(V.x1), Y(0), 'line', 1.3);
      const w = g.nar ? 7 : 10, L = lin(-H, H, 21).map((y) => { const u = 1 - (y / H) ** 2; return p.k === 'v' ? w * u : w * (0.35 + 0.65 * (1 - u)); }); g.pl([...lin(-H, H, 21).map((y, i) => [X(0) + L[i], Y(y)]), ...lin(H, -H, 21).map((y, i) => [X(0) - L[20 - i], Y(y)])], 's7', 1.5, { close: true, fill: 's7/16' });
      for (const q of [-1, 1]) { g.ci(X(q * p.f), Y(0), 3.5, 'ink'); g.tx('F', X(q * p.f), Y(0) + 14, 'ink', 12, 'center', 'middle', 600); g.ci(X(2 * q * p.f), Y(0), 2.5, 'sub'); if (2 * p.f < 38) g.tx('2F', X(2 * q * p.f), Y(0) + 14, 'sub', 11.5, 'center'); }
      const ray = (yl, c) => { if (abs(yl) > 26) return; const so = (yl - h) / a - yl / F; V.cl(() => { g.ln(X(-a), Y(h), X(0), Y(yl), c, 1.8); g.ln(X(0), Y(yl), X(60), Y(yl + so * 60), c, 1.8); if (b < 0) g.ln(X(0), Y(yl), X(-60), Y(yl - so * 60), c + '/60', 1.3, [4, 4]); }); }; ray(h, 's2'); ray(0, 's3'); if (abs(a - F) > 0.2) ray((-h * F) / (a - F), 's4');
      g.ar(X(-a), Y(0), X(-a), Y(h), 's1', 4, '물체'); if (isFinite(b) && abs(b) < 60) { g.al(b > 0 ? 1 : 0.6, () => g.ar(X(b), Y(0), X(b), Y(m * h), 's8', 4)); g.tx(b > 0 ? '실상' : '허상', X(b), Y(m * h) + (m > 0 ? -12 : 13), 'ink', 12, 'center', 'middle', 700, true); }
    },
    read(s, p) { const F = p.k === 'v' ? p.f : -p.f, b = (p.a * F) / (p.a - F), m = -b / p.a; return abs(p.a - F) < 1e-6 ? [['상의 위치', '생기지 않음(평행광선)'], ['배율', '–']] : [['상까지의 거리', fx(abs(b), 1) + ' cm'], ['배율', fx(abs(m), 2) + '배'], ['상의 종류', b > 0 ? '거꾸로 선 실상' : '바로 선 허상'], ['상의 크기', fx(abs(m) * p.h, 1) + ' cm']]; } },
  q: [['볼록 렌즈에서 물체를 초점 안쪽으로 넣으면 상은 어떻게 바뀌는가?', '거꾸로 선 실상이 사라지고, 물체와 같은 쪽에 바로 선 확대된 허상이 생긴다. 돋보기의 원리다.'], ['오목 렌즈로 물체보다 큰 상을 만들 수 있는가?', '실제 물체로는 만들 수 없다. 언제나 물체보다 작고 바로 선 허상이 생긴다.']],
  x: R`## 직관
빛은 유리로 들어갈 때와 나올 때 꺾인다. 볼록 렌즈는 가운데가 두꺼워 빛을 모으고, 오목 렌즈는 퍼뜨린다. 한 점에서 나온 빛이 다시 한 점에 모이면 그곳에 상이 생긴다.
## 작도 규칙
1. 광축에 나란한 빛은 굴절 후 초점을 지난다.
2. 렌즈의 중심을 지나는 빛은 그대로 직진한다.
3. 초점을 지나온 빛은 굴절 후 광축에 나란하게 나간다.
## 식으로 쓰면
물체까지의 거리 $a$, 상까지의 거리 $b$, 초점 거리 $f$ 사이에
$$\frac1a+\frac1b=\frac1f,\qquad \text{배율}=\left|\frac ba\right|$$
가 성립한다. 두 번째 광선이 만드는 닮은 삼각형과 첫 번째 광선이 만드는 닮은 삼각형을 비교하면 얻는다. $b$가 음수면 빛이 실제로 모이지 않는 허상이고, 오목 렌즈는 $f$를 음수로 쓴다.`,
  lim: '렌즈가 아주 얇고 빛이 광축 가까이 지난다고 가정했다. 실제로는 가장자리의 빛과 색이 다른 빛이 서로 다른 점에 모인다(구면 수차, 색수차). 빛의 파동성 때문에 한 점보다 작게 모을 수도 없다.', next: ['refraction', 'fraunhofer'],
  terms: [['초점', 'focal point', '광축에 나란한 빛이 렌즈를 지나 모이거나, 퍼져 나온 것처럼 보이는 점.'], ['실상', 'real image', '빛이 실제로 모여 생기는 상. 스크린에 비칠 수 있다.'], ['허상', 'virtual image', '빛이 모이지 않지만 그곳에서 나온 것처럼 보이는 상.']],
  how: '얇은 렌즈 근사에서 세 광선의 굴절 후 기울기를 정확히 계산한다.' },

{ id: 'refraction', t: '굴절과 전반사', en: 'refraction and total internal reflection', lv: 2, ib: ['C.3'],
  s: '경계면에서 빛이 나뉘는 비율까지 계산해, 입사각을 키울 때 굴절광이 사라지고 전반사로 넘어가는 과정을 본다.',
  sim: { ar: [0.95, 0.56], hint: '광원을 끌어 입사각을 바꿀 수 있다.', p: { a: ['입사각', '°', 0, 89, 0.5, 35], n1: ['위쪽 굴절률 n_1', '', 1, 2.5, 0.01, 1.5], n2: ['아래쪽 굴절률 n_2', '', 1, 2.5, 0.01, 1] }, pre: [['공기→물', { n1: 1, n2: 1.33 }], ['물→공기', { n1: 1.33, n2: 1 }], ['유리→공기', { n1: 1.5, n2: 1 }], ['다이아몬드→공기', { n1: 2.42, n2: 1 }]],
    init: () => ({ w: 0 }), step(s, p, dt) { s.w = (s.w + dt * 0.7) % 1; }, drag(s, p, x, y, ph, g, api) { const dx = x - g.W / 2, dy = g.H / 2 - y; if (dy < 5 || (ph === 0 && dx > 20)) return false; api.set('a', clamp(round((atan2(abs(min(dx, 0)), dy) / DEG) * 2) / 2, 0, 89)); },
    draw(g, s, p) {
      const X = g.W / 2, Y = g.H / 2, L = min(g.W * 0.5, g.H * 0.5) * 1.02, a = p.a * DEG, F = fresnel(p.n1, p.n2, a), sh = (n) => `s1/${round(4 + (n - 1) * 16)}`; g.re(0, 0, g.W, Y, sh(p.n1)); g.re(0, Y, g.W, Y, sh(p.n2)); g.ln(0, Y, g.W, Y, 'ink', 1.5); g.ln(X, 12, X, g.H - 12, 'sub', 1.2, [5, 5]);
      const beam = (x1, y1, x2, y2, I, c, n) => { if (I < 0.002) return; const l = hypot(x2 - x1, y2 - y1), ux = (x2 - x1) / l, uy = (y2 - y1) / l; g.al(0.22 + 0.78 * sqrt(I), () => { g.ar(x1, y1, x2, y2, c, 1.5 + 4 * I); const lam = 42 / n; for (let q = (s.w * lam) % lam; q < l * 0.93; q += lam) { const z = 13, cx = x1 + ux * q, cy = y1 + uy * q; g.ln(cx - uy * z, cy + ux * z, cx + uy * z, cy - ux * z, c + '/60', 1.3); } }); };
      const sx = X - L * sin(a), sy = Y - L * cos(a); beam(sx, sy, X, Y, 1, 's1', p.n1); beam(X, Y, X + L * sin(a), Y - L * cos(a), F.R, 's2', p.n1); if (!isNaN(F.b)) { beam(X, Y, X + L * sin(F.b), Y + L * cos(F.b), 1 - F.R, 's3', p.n2); g.arc(X, Y, 44, PI / 2 - F.b, PI / 2, 's3', 2); g.tx(`θ_2 ${fx(F.b / DEG, 1)}°`, X + 10, Y + 62, 'ink', 13, 'left', 'middle', 600, true); }
      g.arc(X, Y, 44, -PI / 2 - a, -PI / 2, 's1', 2); g.tx(`θ_1 ${fx(p.a, 1)}°`, X - 10, Y - 62, 'ink', 13, 'right', 'middle', 600, true); g.ci(sx, sy, 9, 's1', 'stage', 2); if (p.n1 > p.n2) { const c = asin(p.n2 / p.n1); g.ln(X, Y, X - L * sin(c), Y - L * cos(c), 's8', 1.4, [3, 5]); g.tx('임계각', X - L * 0.8 * sin(c) - 6, Y - L * 0.8 * cos(c), 'ink', 11.5, 'right', 'middle', 500, true); }
      g.tx(`n_1 = ${fx(p.n1, 2)}`, 12, 18, 'ink', 13); g.tx(`n_2 = ${fx(p.n2, 2)}`, 12, g.H - 16, 'ink', 13);
    },
    read(s, p) { const F = fresnel(p.n1, p.n2, p.a * DEG); return [['굴절각', isNaN(F.b) ? '전반사' : fx(F.b / DEG, 1) + '°', isNaN(F.b) ? 'warn' : ''], ['임계각', p.n1 > p.n2 ? fx(asin(p.n2 / p.n1) / DEG, 1) + '°' : '없음'], ['반사되는 비율', fx(F.R * 100, 1) + '%'], ['투과되는 비율', fx((1 - F.R) * 100, 1) + '%']]; } },
  q: [['굴절률이 작은 쪽에서 큰 쪽으로 들어갈 때도 전반사가 일어날 수 있는가?', '일어나지 않는다. $\\sin\\theta_2=\\frac{n_1}{n_2}\\sin\\theta_1$이 항상 1보다 작아 굴절각이 존재한다.'], ['임계각에 가까워질 때 반사되는 비율은 갑자기 100%가 되는가?', '연속적으로 커지지만 임계각 바로 앞에서 매우 가파르게 100%로 올라간다. 굴절광이 어두워지며 경계면을 따라 눕는다.']],
  x: R`## 직관
빛은 굴절률이 큰 곳에서 느리다. 비스듬히 들어가면 파면의 한쪽이 먼저 느려져 진행 방향이 꺾인다. 포장도로에서 모래밭으로 비스듬히 들어가는 수레와 같다.
## 원리
$$n=\frac cv,\qquad n_1\sin\theta_1=n_2\sin\theta_2$$
진동수는 변하지 않고 파장이 $\lambda/n$으로 바뀐다.
## 유도
경계면 위의 한 구간 $l$을 두 파면이 같은 시간 $t$에 훑는다. $l\sin\theta_1=v_1t$, $l\sin\theta_2=v_2t$이므로 $\dfrac{\sin\theta_1}{\sin\theta_2}=\dfrac{v_1}{v_2}=\dfrac{n_2}{n_1}$이다.
## 전반사
$n_1>n_2$이면 $\theta_2=90^\circ$가 되는 입사각이 있다. 이를 임계각이라 한다.
$$\sin\theta_c=\frac{n_2}{n_1}$$
이보다 크게 입사하면 빛이 모두 반사된다. 광섬유는 이 성질로 빛을 가둔다.`,
  lim: '반사율은 편광되지 않은 빛에 대한 프레넬 식으로 계산했다. 전반사가 일어나도 파동은 경계 너머로 파장 정도의 깊이까지 스며들어 지수적으로 감쇠한다(소멸파). 굴절률은 파장에 따라서도 달라진다.', next: ['polarization', 'tunneling'],
  terms: [['굴절률', 'refractive index', '진공에서의 빛의 속력과 매질에서의 속력의 비.'], ['임계각', 'critical angle', '굴절각이 90°가 되는 입사각. 이보다 크면 전반사가 일어난다.'], ['전반사', 'total internal reflection', '굴절률이 큰 쪽에서 작은 쪽으로 갈 때 빛이 모두 반사되는 현상.'], ['파면', 'wavefront', '위상이 같은 점을 이은 면. 진행 방향과 수직이다.']],
  how: '스넬 법칙과 프레넬 식을 그대로 계산한다. 파면의 간격은 $1/n$에 비례하게 그렸으나 실제 파장보다 크게 확대한 것이다.' },

{ id: 'double-slit', t: '간섭과 회절격자', en: 'interference and gratings', lv: 2, ib: ['C.3'],
  s: '슬릿마다 온 파동을 화살표로 더해, 밝은 무늬가 생기는 조건과 슬릿이 많을수록 무늬가 날카로워지는 이유를 본다.',
  sim: { pan: 'pan-y', still: true, ar: [1.12, 0.62], hint: '무늬 위를 누르거나 옆으로 끌어 살펴볼 지점을 고른다.', p: { N: ['슬릿의 수', '', 1, 10, 1, 2], l: ['파장', 'nm', 400, 700, 5, 600], d: ['슬릿 간격 d', 'μm', 10, 60, 1, 25], b: ['슬릿 폭 b', 'μm', 1, 10, 0.5, 5] }, pre: [['이중 슬릿', { N: 2, d: 25, b: 5 }], ['단일 슬릿', { N: 1, b: 10 }], ['회절격자', { N: 10, d: 25, b: 3 }]],
    init: () => ({ y: 1.2 }), drag(s, p, x, y, ph) { if (!s.V) return false; s.y = clamp(s.V.ix(x), -8, 8); },
    draw(g, s, p) {
      const [A, B, C] = g.rows(g.R, [0.14, 0.5, 0.36], 10), l = p.l * 1e-9, d = p.d * 1e-6, b = p.b * 1e-6, st = (y) => { const q = y / 100; return q / hypot(1, q); }, I = (y) => slitI(st(y), l, d, b, p.N), V = (s.V = g.plot(B, { x: [-8, 8], y: [0, 1.08], xl: '스크린 위의 위치 (cm), 거리 1 m', yl: '상대적 세기' })), rgb = nm2rgb(p.l); g.re(V.b.x, A.y, V.b.w, A.h, '#000'); const n = floor(V.b.w); for (let i = 0; i < n; i++) { const v = I(V.ix(V.b.x + i + 0.5))[0]; if (v > 0.002) g.re(V.b.x + i, A.y, 1.2, A.h, css(rgb, min(1, v ** 0.6))); }
      V.fn((y) => I(y)[1], 'sub', 1.4, [5, 4]); V.fn((y) => I(y)[0], 's1', 2); V.vl(s.y, 's2'); V.dot(s.y, I(s.y)[0], 's2', 5); const Xc = V.X(s.y); g.ln(Xc, A.y, Xc, A.y + A.h, '#fff', 1.4, [3, 3]);
      const [P, Q] = g.cols(C, [0.52, 0.48], 14), del = (TAU * d * st(s.y)) / l, am = sinc((PI * b * st(s.y)) / l), S = P.h * 0.42, D = p.N > 1 ? 1 / p.N : 1; g.tx('각 슬릿에서 온 파동의 화살표 합', P.x, P.y + 6, 'sub', 11.5); let x = 0, y = 0; const pts = [[0, 0]]; for (let i = 0; i < p.N; i++) { x += am * D * cos(i * del); y += am * D * sin(i * del); pts.push([x, y]); } const cx = P.x + P.w * 0.4, cy = P.y + P.h * 0.6, z = S * 1.5; for (let i = 1; i <= p.N; i++) g.ar(cx + pts[i - 1][0] * z, cy - pts[i - 1][1] * z, cx + pts[i][0] * z, cy - pts[i][1] * z, 's3', 2); g.ar(cx, cy, cx + x * z, cy - y * z, 's2', 3.5);
      const pd = (d * st(s.y)) / l; g.tx(p.N > 1 ? `경로차 d sinθ = ${fx(pd, 2)} λ` : `가장자리 경로차 b sinθ = ${fx((b * st(s.y)) / l, 2)} λ`, Q.x, Q.y + Q.h * 0.32, 'ink', 13.5, 'left', 'middle', 600); g.tx(p.N > 1 ? `이웃한 화살표의 각도 ${fx(mod(pd * 360 + 180, 360) - 180, 0)}°` : '한 슬릿 안의 파동끼리 간섭', Q.x, Q.y + Q.h * 0.55, 'ink', 12.5); g.tx(`세기 ${fx(I(s.y)[0] * 100, 0)}%`, Q.x, Q.y + Q.h * 0.78, 'ink', 12.5);
    },
    read: (s, p) => [['무늬 간격 λD/d', p.N > 1 ? fx((p.l / p.d) * 0.1, 2) + ' cm' : '–'], ['첫 회절 극소 각 λ/b', fx((p.l * 1e-3) / p.b / DEG, 2) + '°'], ['사라지는 차수 d/b', p.N > 1 ? fx(p.d / p.b, 2) : '–']] },
  q: [['슬릿을 2개에서 10개로 늘리면 밝은 무늬의 위치와 폭은 각각 어떻게 되는가?', '위치는 그대로이고 폭이 좁아진다. 경로차가 파장의 정수배에서 조금만 벗어나도 10개의 화살표가 원을 그려 서로 지우기 때문이다.'], ['d가 b의 정확히 5배이면 5번째 밝은 무늬는 보이는가?', '보이지 않는다. 그 방향이 단일 슬릿 회절의 극소와 겹쳐, 각 슬릿에서 오는 빛 자체가 없다.']],
  x: R`## 직관
두 슬릿에서 온 파동이 한 지점에서 마루와 마루로 만나면 밝고, 마루와 골로 만나면 어둡다. 무엇이 만날지는 두 길의 길이 차이가 정한다.
## 이중 슬릿
$$\text{밝음: } d\sin\theta=n\lambda,\qquad \text{어두움: } d\sin\theta=(n+\tfrac12)\lambda$$
작은 각도에서 $\sin\theta\approx y/D$이므로 무늬 간격은
$$s=\frac{\lambda D}{d}$$
이다.
## 단일 슬릿
폭 $b$인 슬릿을 반으로 나누어 짝지으면 $b\sin\theta=\lambda$일 때 모든 짝이 상쇄된다. 첫 극소의 각은 $\theta\approx\lambda/b$다. 이중 슬릿의 세기는 이 회절 무늬(점선)를 포락선으로 갖는다.
## 여러 슬릿
화살표 $N$개를 위상차 $\delta=\dfrac{2\pi d\sin\theta}{\lambda}$씩 돌려 더하면
$$I=I_0\left(\frac{\sin\beta}{\beta}\right)^2\left(\frac{\sin(N\delta/2)}{N\sin(\delta/2)}\right)^2,\qquad \beta=\frac{\pi b\sin\theta}{\lambda}$$
이다. 주 극대의 폭은 $1/N$에 비례해 좁아지므로 격자로 가까운 두 파장을 구별할 수 있다.`,
  lim: '스크린이 충분히 멀고(프라운호퍼 조건) 빛이 단색이며 결맞다고 가정했다. 스크린이 가까우면 프레넬 회절이 되고, 광원이 넓거나 여러 파장이 섞이면 무늬가 흐려진다.', next: ['fraunhofer', 'matter-wave'],
  terms: [['경로차', 'path difference', '두 파동이 한 지점까지 온 거리의 차이.'], ['회절', 'diffraction', '파동이 틈이나 장애물의 가장자리를 지나 퍼지는 현상.'], ['회절격자', 'diffraction grating', '같은 간격의 많은 슬릿으로 파장을 분리하는 장치.'], ['결맞음', 'coherence', '두 파동의 위상차가 시간에 대해 일정하게 유지되는 성질.']],
  how: '위 식을 화소마다 계산한다. 색은 파장에 가까운 화면 색이며, 어두운 무늬가 보이도록 밝기를 압축했다.' },

{ id: 'polarization', t: '편광과 존스 벡터', en: 'polarization', lv: 3, ib: [],
  s: '전기장 벡터의 끝이 그리는 도형을 따라가며, 파장판이 직선 편광을 원 편광으로 바꾸고 편광자가 성분만 통과시키는 과정을 계산한다.',
  sim: { ar: [1, 0.56], p: { a: ['입사 편광 방향', '°', 0, 180, 1, 45], d: ['파장판의 위상차', '°', 0, 360, 5, 55], t: ['파장판의 빠른 축', '°', 0, 180, 1, 0], f: ['검광자의 축', '°', 0, 180, 1, 60] }, pre: [['말뤼스 법칙', { d: 0, a: 0, f: 60 }], ['1/4 파장판', { a: 45, t: 0, d: 90 }], ['반파장판', { a: 30, t: 0, d: 180 }]],
    J(p) { const a = p.a * DEG, t = p.t * DEG, d = (p.d * DEG) / 2, u = cos(a - t), v = sin(a - t), U = [u * cos(d), -u * sin(d)], W = [v * cos(d), v * sin(d)], c = cos(t), s = sin(t); return [[c * U[0] - s * W[0], c * U[1] - s * W[1]], [s * U[0] + c * W[0], s * U[1] + c * W[1]]]; }, out(p, f) { const [x, y] = this.J(p), c = cos(f), s = sin(f); return [x[0] * c + y[0] * s, x[1] * c + y[1] * s]; }, init: () => ({ w: 0 }), step(s, p, dt) { s.w += dt * 3; },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.52, 0.48]), C = g.cols(A, [1, 1, 1], g.nar ? 8 : 20), J = this.J(p), f = p.f * DEG, o = this.out(p, f), In = [[cos(p.a * DEG), 0], [sin(p.a * DEG), 0]], Out = [[o[0] * cos(f), o[1] * cos(f)], [o[0] * sin(f), o[1] * sin(f)]], E = (q, w) => [q[0][0] * cos(w) + q[0][1] * sin(w), q[1][0] * cos(w) + q[1][1] * sin(w)]; const D = (r, q, n, ax, an, c) => { const cx = r.x + r.w / 2, cy = r.y + r.h * 0.56, S = min(r.w * 0.44, r.h * 0.4); g.tx(n, cx, r.y + 8, 'ink', 13, 'center', 'middle', 600); g.ci(cx, cy, S * 1.06, null, 'line', 1.2); if (ax != null) { g.ln(cx - S * 1.06 * cos(ax), cy + S * 1.06 * sin(ax), cx + S * 1.06 * cos(ax), cy - S * 1.06 * sin(ax), 'sub', 1.5, [4, 4]); g.tx(an, cx, r.y + r.h - 2, 'sub', 11.5, 'center'); } g.pl(lin(0, TAU, 70).map((w) => { const e = E(q, w); return [cx + e[0] * S, cy - e[1] * S]; }), c, 2.2); const e = E(q, s.w); g.ar(cx, cy, cx + e[0] * S, cy - e[1] * S, c, 3); };
      D(C[0], In, '입사광', null, '', 's1'); D(C[1], J, '파장판 뒤', p.t * DEG, '빠른 축', 's3'); D(C[2], Out, '검광자 뒤', f, '투과축', 's2'); const V = g.plot(B, { x: [0, 180], y: [0, 1.08], xt: [[0], [45], [90], [135], [180]], xl: '검광자의 축 (°)', yl: '투과한 세기 / 입사 세기' }); V.fn((x) => { const q = this.out(p, x * DEG); return q[0] ** 2 + q[1] ** 2; }, 's2', 2.5); V.vl(p.f, 'sub'); V.dot(p.f, o[0] ** 2 + o[1] ** 2, 's2', 6);
    },
    read(s, p) { const J = this.J(p), o = this.out(p, p.f * DEG), S3 = 2 * (J[0][0] * J[1][1] - J[0][1] * J[1][0]), S1 = J[0][0] ** 2 + J[0][1] ** 2 - J[1][0] ** 2 - J[1][1] ** 2; return [['투과한 세기', fx((o[0] ** 2 + o[1] ** 2) * 100, 1) + '%'], ['파장판 뒤의 편광', abs(S3) < 0.03 ? '직선 편광' : abs(S3) > 0.985 ? '원 편광' : '타원 편광'], ['스토크스 S_1, S_3', `${fx(S1, 2)}, ${fx(S3, 2)}`]]; } },
  q: [['서로 수직인 두 편광자 사이에 45° 편광자를 끼우면 빛은 통과하는가?', '통과한다. 각 단계에서 $\\cos^245^\\circ=1/2$이 투과되므로 첫 편광자를 지난 빛의 1/4이 남는다. 편광자는 거르기만 하는 것이 아니라 편광 방향을 바꾼다.'], ['원 편광이 된 빛은 검광자를 돌릴 때 세기가 어떻게 변하는가?', '변하지 않는다. 어느 방향으로 사영해도 진폭이 같으므로 항상 50%다. 그래서 원 편광과 비편광은 검광자 하나로 구별할 수 없다.']],
  x: R`## 직관
빛은 횡파여서 전기장이 진행 방향에 수직인 평면 안에서 진동한다. 그 평면에서 벡터의 끝이 직선, 원, 타원 중 무엇을 그리는지가 편광 상태다.
## 존스 벡터
$$\vec E=\mathrm{Re}\left[\begin{pmatrix}E_x\\E_y\end{pmatrix}e^{i(kz-\omega t)}\right]$$
두 복소 진폭의 비가 편광을 정한다. 직선 편광은 $(\cos\alpha,\sin\alpha)$, 원 편광은 $\frac{1}{\sqrt2}(1,\pm i)$다. 광학 소자는 2×2 행렬이다.
$$P(\phi)=\begin{pmatrix}\cos^2\phi&\sin\phi\cos\phi\\\sin\phi\cos\phi&\sin^2\phi\end{pmatrix},\quad W(\delta)=\begin{pmatrix}e^{-i\delta/2}&0\\0&e^{i\delta/2}\end{pmatrix}$$
## 말뤼스 법칙
직선 편광을 투과축에 사영하면 진폭이 $\cos\theta$배이므로 $I=I_0\cos^2\theta$다.
## 양자역학과의 관계
존스 벡터는 광자 하나의 편광 상태 벡터와 수학적으로 같다. $\cos^2\theta$는 광자가 통과할 확률이 되고, 편광자의 사영은 측정에 해당한다. 스핀 ½과 같은 2차원 복소 벡터 공간의 물리다.`,
  lim: '완전히 편광된 단색광만 존스 벡터로 쓸 수 있다. 부분 편광이나 비편광은 스토크스 벡터와 뮐러 행렬, 또는 밀도 행렬이 필요하다. IB 2025 실러버스에는 편광이 포함되지 않는다.', next: ['bell', 'wigner'],
  terms: [['편광자', 'polarizer', '특정 방향의 전기장 성분만 통과시키는 소자.'], ['파장판', 'wave plate', '두 축의 굴절률 차이로 성분 사이에 위상차를 만드는 소자.'], ['말뤼스 법칙', 'Malus’s law', '직선 편광이 편광자를 지난 세기가 $\\cos^2\\theta$에 비례한다는 법칙.'], ['스토크스 매개변수', 'Stokes parameters', '측정 가능한 세기로 편광 상태를 나타내는 네 값.']],
  how: '존스 행렬의 곱을 그대로 계산한다. 소자의 흡수와 반사 손실은 없다고 두었다.' },

{ id: 'fraunhofer', t: '회절과 푸리에 변환', en: 'Fraunhofer diffraction', lv: 3, ib: [],
  s: '구멍의 모양을 바꾸거나 직접 그려 보며, 멀리 생기는 회절 무늬가 구멍 모양의 푸리에 변환임을 확인한다.',
  sim: { still: true, ar: [1.12, 0.52], re: ['k', 'r'], hint: '구멍 그림을 문지르면 직접 뚫거나 막을 수 있다.', p: { k: ['구멍의 모양', { c: '원', s: '정사각형', d: '두 구멍', h: '육각형', g: '격자', t: '가운데가 막힌 원', x: '빈 판' }, 'c'], r: ['크기', '화소', 3, 24, 1, 8], w: ['문지르면', { 1: '뚫기', 0: '막기' }, '1'], l: ['어두운 무늬 강조(로그)', true] },
    init(p) { const n = 128, a = new Float64Array(n * n), c = 63.5, r = p.r, f = { c: (x, y) => hypot(x, y) <= r, s: (x, y) => max(abs(x), abs(y)) <= r, d: (x, y) => hypot(abs(x) - r * 1.3, y) <= r * 0.42, h: (x, y) => max(abs(y), abs(x) * 0.866 + abs(y) * 0.5) <= r, g: (x, y) => abs(x) <= 40 && abs(y) <= 40 && hypot(mod(x + r / 2, r) - r / 2, mod(y + r / 2, r) - r / 2) <= max(1, r * 0.2), t: (x, y) => hypot(x, y) <= r && hypot(x, y) >= r * 0.4 && abs(y) > r * 0.05, x: () => false }[p.k]; for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { let v = 0; for (const u of [-0.25, 0.25]) for (const w of [-0.25, 0.25]) v += f(i - c + u, j - c + w) ? 0.25 : 0; a[j * n + i] = v; } const s = { a, n, I: new Float32Array(n * n) }; this.go(s); return s; },
    go(s) { const n = s.n, re = Float64Array.from(s.a), im = new Float64Array(n * n); fft2(re, im, n); let m = 0; for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { const q = ((j + 64) % n) * n + ((i + 64) % n), v = re[q] ** 2 + im[q] ** 2; s.I[j * n + i] = v; m = max(m, v); } s.m = m || 1; },
    drag(s, p, x, y, ph, g) { const r = s.r; if (!r || ph === 2) return; const i = floor(((x - r.x) / r.w) * 64) + 32, j = 95 - floor(((y - r.y) / r.h) * 64); if (ph === 0 && (i < 32 || i > 95 || j < 32 || j > 95)) return false; for (let v = -1; v <= 1; v++) for (let u = -1; u <= 1; u++) { const q = (j + v) * 128 + i + u; if (i + u >= 0 && i + u < 128) s.a[q] = +p.w; } this.go(s); },
    draw(g, s, p) { const [A, B] = g.split(0.44), Z = min(A.w, A.h - 20, B.w, B.h - 20), z1 = min(A.w, A.h - 20), z2 = min(B.w, B.h - 20), n = 64, a = new Float32Array(n * n), b = new Float32Array(n * n); for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { a[j * n + i] = s.a[(j + 32) * 128 + i + 32]; const v = s.I[(j + 32) * 128 + i + 32] / s.m; b[j * n + i] = p.l ? max(0, 1 + log10(v + 1e-9) / 4.2) : v; } const r1 = (s.r = { x: A.x + (A.w - z1) / 2, y: A.y + 18, w: z1, h: z1 }), r2 = { x: B.x + (B.w - z2) / 2, y: B.y + 18, w: z2, h: z2 }; g.tx('구멍(확대)', r1.x, A.y + 6, 'sub', 12); g.tx('멀리 있는 스크린의 무늬', r2.x, B.y + 6, 'sub', 12); g.off = g.off || {}; g.field(a, n, n, r1, { map: 'seq', lo: 0, hi: 1, smooth: false }); g.re(r1.x, r1.y, r1.w, r1.h, null, 'line', 1); g.field(b, n, n, r2, { map: 'hot', lo: 0, hi: 1 }); g.re(r2.x, r2.y, r2.w, r2.h, null, 'line', 1); },
    read(s, p) { const o = s.a.reduce((x, y) => x + y, 0); return [['뚫린 넓이', fx(o, 0) + ' 화소²'], ['중심 세기 ∝ 넓이²', sig(s.I[64 * 128 + 64], 3)], ...(p.k === 'c' ? [['첫 어두운 고리(이론)', fx((1.22 * 128) / (2 * p.r), 1) + ' 화소']] : [])]; } },
  q: [['구멍의 크기를 절반으로 줄이면 무늬는 커지는가, 작아지는가?', '커진다. 구멍의 폭과 무늬의 폭은 반비례한다. 푸리에 변환에서 좁은 함수가 넓은 변환을 갖는 것과 같다.'], ['‘빈 판’에 아무 위치에 구멍 하나를 뚫고, 다른 위치에 같은 구멍을 뚫으면 무늬의 세기는 다른가?', '같다. 위치 이동은 변환의 위상만 바꾸고 크기를 바꾸지 않는다. 두 구멍이 함께 있을 때는 그 위상차가 간섭 무늬로 나타난다.']],
  x: R`## 직관
구멍의 모든 점이 작은 파원이 되어 동시에 진동한다. 먼 스크린의 각 방향은 이 파동들이 특정한 경로차로 더해진 결과다. 방향마다 다른 위상을 곱해 더하는 계산이 곧 푸리에 변환이다.
## 유도
구멍의 투과 함수를 $A(x,y)$라 하면 거리 $z$의 스크린에서 프레넬 적분은
$$E(X,Y)\propto\iint A(x,y)\,e^{\frac{ik}{2z}\left[(X-x)^2+(Y-y)^2\right]}dx\,dy$$
이다. $z\gg ka^2$이면 $x^2+y^2$항을 무시할 수 있고, 남는 것은
$$E\propto\iint A(x,y)\,e^{-i(k_xx+k_yy)}dx\,dy,\qquad k_x=\frac{kX}{z}$$
이다. 세기는 $|E|^2$이다.
## 예
- 폭 $b$의 슬릿: $\mathrm{sinc}^2$ 무늬, 첫 극소 $\sin\theta=\lambda/b$
- 지름 $D$의 원: 에어리 무늬, 첫 극소 $\sin\theta=1.22\,\lambda/D$. 망원경과 눈의 분해능 한계다(레일리 기준).
- 격자: 역격자에 놓인 점. 결정의 X선 회절도 같은 원리다.
## 되돌리기
렌즈는 초점면에 이 변환을 만들어 준다. 초점면에서 일부를 가리고 다시 변환하면 상에서 특정 무늬를 지울 수 있다(공간 필터링).`,
  lim: '스크린이 충분히 멀고 각도가 작으며 빛이 스칼라 파동이라고 가정했다. 구멍이 파장과 비슷하면 편광과 경계 조건을 포함한 맥스웰 방정식을 풀어야 한다. 세기만 기록하면 위상 정보를 잃어 구멍 모양을 유일하게 복원할 수 없다(위상 문제).', next: ['wigner', 'fdtd'],
  terms: [['프라운호퍼 회절', 'Fraunhofer diffraction', '스크린이 충분히 멀거나 렌즈의 초점면에 있을 때의 회절.'], ['에어리 원반', 'Airy disk', '원형 구멍의 회절에서 가운데 밝은 원.'], ['레일리 기준', 'Rayleigh criterion', '한 점의 중심이 다른 점의 첫 극소에 놓일 때 두 점을 겨우 구별한다는 기준.'], ['역격자', 'reciprocal lattice', '격자의 푸리에 변환에 해당하는 파수 공간의 격자.']],
  how: '128×128 배열의 이산 푸리에 변환을 계산해 가운데 64×64를 보인다. 배열이 유한하므로 가장자리 근처에는 주기적 반복의 영향이 조금 남는다.' },

{ id: 'wigner', t: '위그너 함수와 비고전적 빛', en: 'Wigner function and nonclassical light', lv: 4, ib: [],
  s: '빛의 한 모드를 위상공간의 준확률분포로 그려, 레이저 빛과 압축광, 광자수 상태, 고양이 상태의 차이를 비교한다.',
  sim: { ar: [1.14, 0.54], p: { k: ['상태', { coh: '결맞음·압축', fock: '광자수', cat: '고양이', th: '열' }, 'cat'], a: ['변위 x_0', '', 0, 3, 0.1, 2.2, { if: (p) => p.k === 'coh' || p.k === 'cat' }], r: ['압축 r', '', -1, 1, 0.05, 0, { if: (p) => p.k === 'coh' }], n: ['광자수', '', 0, 6, 1, 1, { if: (p) => p.k === 'fock' || p.k === 'th' }] }, pre: [['레이저', { k: 'coh', a: 2, r: 0 }], ['압축 진공', { k: 'coh', a: 0, r: 0.8 }], ['광자 한 개', { k: 'fock', n: 1 }], ['고양이', { k: 'cat', a: 2.2 }]],
    init: () => ({ th: 0, n: 84, F: new Float32Array(84 * 84) }), step(s, p, dt) { s.th += dt * 0.8; },
    draw(g, s, p) {
      const [A, B] = g.split(0.68), z = min(A.w - 40, A.h - 34), L = 5, n = s.n, c = cos(s.th), q = sin(s.th), W = wig[p.k], M = new Float64Array(n); let lo = 0; for (let j = 0; j < n; j++) { const P = -L + (2 * L * (j + 0.5)) / n; for (let i = 0; i < n; i++) { const x = -L + (2 * L * (i + 0.5)) / n, v = W(x * c - P * q, x * q + P * c, p); s.F[j * n + i] = v; M[i] += (v * 2 * L) / n; if (v < lo) lo = v; } } s.lo = lo; const r = { x: A.x + 36 + (A.w - 40 - z) / 2, y: A.y + 6, w: z, h: z }, V = g.view(r, [-L, L], [-L, L]); g.field(s.F, n, n, r, { map: 'div', lo: -1 / PI, hi: 1 / PI }); g.ln(V.X(-L), V.Y(0), V.X(L), V.Y(0), 'sub/60', 1); g.ln(V.X(0), V.Y(-L), V.X(0), V.Y(L), 'sub/60', 1); g.re(r.x, r.y, z, z, null, 'line', 1); g.ci(V.X(0), V.Y(0), 0.7071 * V.sx, null, 'sub', 1.2); g.tx('x', r.x + z + 6, V.Y(0), 'ink', 13); g.tx('p', V.X(0), r.y + z + 13, 'ink', 13, 'center'); g.tx('붉은색 양수, 푸른색 음수', r.x + 5, r.y + z - 11, 'ink', 11.5, 'left', 'middle', 400, true);
      const Q = g.plot(B, { x: [-L, L], y: [0, max(0.6, ...M) * 1.12], xl: '측정한 x (직교위상)', yl: '확률밀도 P(x) = ∫W dp' }), pt = Array.from(M, (v, i) => [-L + (2 * L * (i + 0.5)) / n, v]); Q.cl(() => g.pl([[Q.X(-L), Q.Y(0)], ...pt.map((a) => [Q.X(a[0]), Q.Y(a[1])]), [Q.X(L), Q.Y(0)]], null, 0, { fill: 's1/22', close: true })); Q.cv(pt, 's1', 2.4); Q.fn((x) => exp(-x * x) / sqrt(PI), 'sub', 1.3, [4, 4]); s.M = M;
    },
    read(s, p) { if (!s.M) return []; let m = 0, v = 0, t = 0; const n = s.n; s.M.forEach((w, i) => { const x = -5 + (10 * (i + 0.5)) / n; t += w; m += w * x; v += w * x * x; }); m /= t; v = v / t - m * m; const dx = sqrt(max(0, v)); return [['W의 최솟값 × π', fx(s.lo * PI, 2), s.lo < -0.003 ? 'warn' : ''], ['현재 Δx', fx(dx, 3)], ['진공 요동 1/√2', '0.707'], ['판정', s.lo < -0.003 ? '음의 영역이 있음' : p.k === 'coh' && abs(p.r) > 0.02 ? '양이지만 압축됨' : '고전적 분포로 표현 가능']]; } },
  q: [['광자 한 개 상태의 원점에서 W의 값은 양수인가, 음수인가?', '음수이며 $-1/\\pi$다. 확률분포라면 불가능한 값이므로 이 상태를 고전적인 진폭과 위상의 섞임으로 설명할 수 없다.'], ['고양이 상태의 가운데 줄무늬는 어느 순간 P(x)에 간섭 무늬로 나타나는가?', '두 봉우리가 p축 위에 놓이는 순간이다. 이때 x로 사영하면 줄무늬가 상쇄되지 않고 남는다. 통계적 혼합이었다면 줄무늬가 없다.']],
  x: R`## 직관
빛의 한 모드는 조화진동자다. 고전적으로는 위상공간의 점 하나지만 불확정성 때문에 점이 될 수 없다. 위그너 함수는 그 상태를 위상공간의 그림으로 나타내며, 양자 상태에서는 음수가 될 수 있다.
## 정의
$\hbar=1$, $\hat x=\frac{\hat a+\hat a^\dagger}{\sqrt2}$, $\hat p=\frac{\hat a-\hat a^\dagger}{i\sqrt2}$에서
$$W(x,p)=\frac1\pi\int\langle x-y|\hat\rho|x+y\rangle\,e^{2ipy}\,dy$$
한 방향으로 적분하면 그에 수직인 직교위상의 측정 확률이 된다. 호모다인 측정으로 여러 각도의 분포를 얻어 $W$를 재구성하는 방법이 양자 상태 단층촬영이다.
## 상태의 비교
- 결맞음 상태: 진공과 같은 원형 요동이 변위된 것. $\hat a|\alpha\rangle=\alpha|\alpha\rangle$
- 압축 상태: $\Delta x=\frac{e^{-r}}{\sqrt2}$, $\Delta p=\frac{e^{r}}{\sqrt2}$. 곱은 최솟값 $\frac12$로 유지된다.
- 광자수 상태: $W_n=\dfrac{(-1)^n}{\pi}e^{-(x^2+p^2)}L_n\!\left(2x^2+2p^2\right)$
- 고양이 상태: $|\alpha\rangle+|{-\alpha}\rangle$. 두 봉우리 사이의 줄무늬가 결맞음의 증거다.
자유 진화는 위상공간의 회전일 뿐이다. 순수 상태에서 $W\ge0$인 것은 가우스 상태뿐이다(허드슨 정리).
## 응용
한 직교위상의 요동을 진공보다 줄인 압축광은 중력파 간섭계의 산탄 잡음을 낮추는 데 쓰인다.`,
  lim: '한 모드만 있고 손실이 없는 경우다. 광자를 잃으면 $W$가 가우스 함수와 합성곱되어 줄무늬부터 사라지는데, 두 봉우리의 거리 제곱에 비례해 빨라진다. 이것이 거시적 중첩을 보기 어려운 이유다. $W\\ge0$이라고 해서 항상 고전적인 것은 아니며, 압축 상태가 그 예다.', next: ['bell'],
  terms: [['위그너 함수', 'Wigner function', '양자 상태를 위상공간에 나타낸 준확률분포. 음수가 될 수 있다.'], ['직교위상', 'quadrature', '전기장의 코사인·사인 성분에 해당하는 관측량 $x,p$.'], ['압축 상태', 'squeezed state', '한 직교위상의 요동을 진공 요동보다 줄이고 다른 쪽을 늘린 상태.'], ['결깨짐', 'decoherence', '환경과의 상호작용으로 중첩의 간섭 항이 사라지는 과정.']],
  how: '각 상태의 해석적 위그너 함수를 84×84 격자에서 계산하고 회전시킨다. $P(x)$는 격자에서 수치 적분한 값이며, 점선은 진공 상태다.' },
];

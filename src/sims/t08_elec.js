import { PI, TAU, DEG, sin, cos, sqrt, abs, hypot, min, max, clamp, range, lin, fx, sig, mod, exp, floor, log, log10, round, atan2, tanh, cosh } from '../core/util.js';
const R = String.raw;
const zig = (g, x1, y1, x2, y2, c = 'ink', lab) => { const L = hypot(x2 - x1, y2 - y1), ux = (x2 - x1) / L, uy = (y2 - y1) / L, m = 27, a = (L - 2 * m) / 2, P = [[x1, y1], [x1 + ux * a, y1 + uy * a]]; for (let i = 0; i < 7; i++) { const q = a + (2 * m * (i + 0.5)) / 7, z = i % 2 ? 8 : -8; P.push([x1 + ux * q - uy * z, y1 + uy * q + ux * z]); } P.push([x1 + ux * (a + 2 * m), y1 + uy * (a + 2 * m)], [x2, y2]); g.pl(P, 'stage', 7); g.pl(P, c, 2.4); if (lab) g.tx(lab, (x1 + x2) / 2 + uy * 24, (y1 + y2) / 2 - ux * 22, 'ink', 13, 'center', 'middle', 600, true); };
const batt = (g, x, y1, y2, lab, lx = -16) => { const m = (y1 + y2) / 2; g.ln(x, y1, x, m - 6, 'ink', 2.4); g.ln(x, m + 6, x, y2, 'ink', 2.4); g.ln(x - 17, m - 6, x + 17, m - 6, 'ink', 3); g.ln(x - 9, m + 6, x + 9, m + 6, 'ink', 5); g.tx('+', x + 15, m - 18, 's8', 15, 'center', 'middle', 700); if (lab) g.tx(lab, x + lx, m, 'ink', 13, lx < 0 ? 'right' : 'left', 'middle', 600); };
const flow = (g, P, ph, c = 's1') => { let L = 0; const S = P.slice(1).map((q, i) => { const l = hypot(q[0] - P[i][0], q[1] - P[i][1]); const o = [L, l]; L += l; return o; }), n = max(4, round(L / 30)); for (let k = 0; k < n; k++) { const d = mod(ph + (k * L) / n, L); for (let i = 0; i < S.length; i++) if (d >= S[i][0] && d <= S[i][0] + S[i][1]) { const u = (d - S[i][0]) / S[i][1]; g.ci(P[i][0] + (P[i + 1][0] - P[i][0]) * u, P[i][1] + (P[i + 1][1] - P[i][1]) * u, 3.4, c); break; } } };
const KE = 8.98755; // V·m/nC
export const pot = (Q, x, y) => Q.reduce((a, q) => a + (KE * q[2]) / max(0.03, hypot(x - q[0], y - q[1])), 0);
export const fld = (Q, x, y) => { let a = 0, b = 0; for (const q of Q) { const dx = x - q[0], dy = y - q[1], r = max(0.03, hypot(dx, dy)), k = (KE * q[2]) / r ** 3; a += k * dx; b += k * dy; } return [a, b]; };
const contour = (F, nx, ny, lv, put) => { for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) { const a = F[j * nx + i] - lv, b = F[j * nx + i + 1] - lv, c = F[(j + 1) * nx + i + 1] - lv, d = F[(j + 1) * nx + i] - lv, P = []; if (a * b < 0) P.push([i + a / (a - b), j]); if (b * c < 0) P.push([i + 1, j + b / (b - c)]); if (d * c < 0) P.push([i + d / (d - c), j + 1]); if (a * d < 0) P.push([i, j + a / (a - d)]); if (P.length >= 2) put(P[0], P[1]); if (P.length === 4) put(P[2], P[3]); } };
export const RK = 25.812807; // kΩ
export const qhe = (nu, w) => { let xy = 0, xx = 0; for (let n = 0; n < 60; n++) { const z = (nu - (n + 0.5)) / w; if (z > 40) { xy += 1; continue; } if (z < -40) break; xy += 1 / (1 + exp(-z)); xx += 0.5 / cosh(z / 2) ** 2; } const d = xx * xx + xy * xy || 1e-12; return [(xy / d) * RK, (xx / d) * RK]; };
export default [
{ id: 'ohm', t: '전압, 전류, 저항', en: 'voltage, current, resistance', lv: 1, ib: ['B.5'],
  s: '전지의 전압과 저항을 바꾸며 전하가 흐르는 빠르기를 비교하고, 직렬과 병렬 연결의 차이를 확인한다.',
  sim: { ar: [0.78, 0.48], p: { k: ['연결 방법', { o: '저항 하나', s: '직렬', p: '병렬' }, 's'], V: ['전지의 전압', 'V', 1.5, 12, 0.5, 6], a: ['저항 R_1', 'Ω', 1, 20, 1, 4], b: ['저항 R_2', 'Ω', 1, 20, 1, 8, { if: (p) => p.k !== 'o' }] },
    C(p) { const { V, a, b, k } = p; if (k === 'o') return { R: a, I: V / a, i1: V / a, v1: V }; if (k === 's') { const I = V / (a + b); return { R: a + b, I, i1: I, i2: I, v1: I * a, v2: I * b }; } return { R: (a * b) / (a + b), I: V / a + V / b, i1: V / a, i2: V / b, v1: V, v2: V }; }, init: () => ({ a: 0, b: 0 }), step(s, p, dt) { const c = this.C(p); s.a += c.i1 * 34 * dt; s.b += (c.i2 || 0) * 34 * dt; },
    draw(g, s, p) { const r = g.R, c = this.C(p), x0 = r.x + r.w * 0.16, x1 = r.x + r.w * 0.86, y0 = r.y + r.h * 0.2, y1 = r.y + r.h * 0.84, xm = (x0 + x1) / 2 + (p.k === 'p' ? 8 : 0), ym = (y0 + y1) / 2; g.pl([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], 'ink', 2.4); batt(g, x0, y0, y1, `${fx(p.V, 1)} V`, -20); const loop = (x) => [[x0, ym - 8], [x0, y0], [x, y0], [x, y1], [x0, y1], [x0, ym + 8]]; if (p.k === 'p') { g.ln(xm, y0, xm, y1, 'ink', 2.4); zig(g, xm, y0, xm, y1, 's2'); zig(g, x1, y0, x1, y1, 's7'); flow(g, loop(xm), s.a); flow(g, loop(x1), s.b, 's3'); g.tx(`R_1 ${p.a} Ω`, xm - 16, ym - 12, 'ink', 13, 'right', 'middle', 600, true); g.tx(`${fx(c.i1, 2)} A`, xm - 16, ym + 10, 'ink', 13, 'right', 'middle', 400, true); g.tx(`R_2 ${p.b} Ω`, x1 - 16, ym - 12, 'ink', 13, 'right', 'middle', 600, true); g.tx(`${fx(c.i2, 2)} A`, x1 - 16, ym + 10, 'ink', 13, 'right', 'middle', 400, true); } else { if (p.k === 'o') zig(g, x0 + 40, y0, x1 - 10, y0, 's2'); else { zig(g, x0 + 14, y0, xm, y0, 's2'); zig(g, xm, y0, x1 - 6, y0, 's7'); } flow(g, loop(x1), s.a); const a1 = p.k === 'o' ? (x0 + 30 + x1) / 2 : (x0 + 14 + xm) / 2; g.tx(`R_1 ${p.a} Ω`, a1, y0 - 24, 'ink', 13, 'center', 'middle', 600); g.tx(`${fx(c.v1, 2)} V`, a1, y0 + 24, 'ink', 13, 'center', 'middle', 400, true); if (p.k === 's') { const a2 = (xm + x1 - 6) / 2; g.tx(`R_2 ${p.b} Ω`, a2, y0 - 24, 'ink', 13, 'center', 'middle', 600); g.tx(`${fx(c.v2, 2)} V`, a2, y0 + 24, 'ink', 13, 'center', 'middle', 400, true); } } const ax = x0 + (xm - x0) * 0.55; g.ci(ax, y1, 15, 'stage', 'ink', 2.2); g.tx('A', ax, y1, 'ink', 14, 'center', 'middle', 700); g.tx(`${fx(c.I, 2)} A`, ax, y1 + 27, 'ink', 13.5, 'center', 'middle', 700); },
    read(s, p) { const c = this.C(p); return [['전체 저항', fx(c.R, 2) + ' Ω'], ['전체 전류', fx(c.I, 2) + ' A'], ['소비 전력', fx(p.V * c.I, 1) + ' W']]; } },
  q: [['저항을 병렬로 하나 더 연결하면 전체 전류는 늘어나는가, 줄어드는가?', '늘어난다. 전하가 지나갈 길이 하나 더 생겨 전체 저항이 가장 작은 저항보다도 작아진다.'], ['직렬 연결에서 저항이 큰 쪽과 작은 쪽 중 어디에 전압이 더 걸리는가?', '큰 쪽이다. 두 저항에 흐르는 전류가 같으므로 전압은 저항에 비례해 나뉜다.']],
  x: R`## 직관
전지는 전하를 밀어 올리는 펌프, 도선은 물길, 저항은 좁은 구간과 같다. 펌프가 셀수록, 구간이 넓을수록 많이 흐른다.
## 옴의 법칙
$$I=\frac{V}{R}$$
전류는 전압에 비례하고 저항에 반비례한다. 전류의 단위 A는 1초에 1 C의 전하가 지나가는 것을 뜻한다.
## 연결
- 직렬: 길이 하나이므로 전류가 같고 전압이 나뉜다. $R=R_1+R_2$
- 병렬: 양 끝이 같으므로 전압이 같고 전류가 나뉜다. $\dfrac1R=\dfrac1{R_1}+\dfrac1{R_2}$
가정의 전기 기구는 병렬로 연결되어 하나를 꺼도 다른 것은 그대로 작동한다.
## 전력
1초에 쓰는 전기 에너지는 $P=VI$이다.`,
  lim: '전지의 내부에는 저항이 없고, 저항값이 온도와 무관하다고 가정했다. 실제 전지는 전류가 커지면 단자의 전압이 떨어진다. 화면의 점은 양전하의 방향이며 실제로 움직이는 전자는 반대로 간다.', next: ['internal-resistance'],
  terms: [['전류', 'electric current', '단위 시간에 도선의 단면을 지나는 전하량. 단위는 A이다.'], ['전압', 'potential difference', '단위 전하가 두 지점 사이에서 주고받는 에너지. 단위는 V이다.'], ['저항', 'resistance', '전류의 흐름을 방해하는 정도. 단위는 Ω이다.']],
  how: '점의 속력은 전류에 비례하게 그렸다. 실제 전자의 평균 이동 속력은 초당 1 mm보다도 느린 경우가 많다.' },

{ id: 'internal-resistance', t: '내부저항과 단자전압', en: 'internal resistance', lv: 2, ib: ['B.5'],
  s: '전지의 전압–전류 직선과 외부 저항의 직선이 만나는 점으로 회로의 상태를 정하고, 전력이 최대가 되는 조건을 찾는다.',
  sim: { still: true, ar: [1.18, 0.6], p: { e: ['기전력 ε', 'V', 1, 12, 0.5, 6], r: ['내부저항 r', 'Ω', 0.2, 6, 0.1, 2], R: ['외부 저항 R', 'Ω', 0.1, 20, 0.1, 5] }, pre: [['최대 전력 R = r', { r: 2, R: 2 }], ['단락에 가까움', { r: 2, R: 0.1 }], ['가벼운 부하', { r: 2, R: 20 }]],
    init: () => ({}), draw(g, s, p) { const [A, B] = g.rows(g.R, [0.36, 0.64]), I = p.e / (p.R + p.r), V = I * p.R, x0 = A.x + A.w * 0.14, x1 = A.x + A.w * 0.86, y0 = A.y + 16, y1 = A.y + A.h - 14; g.pl([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], 'ink', 2.4); g.re(x0 - 34, y0 + 6, 68, y1 - y0 - 12, 'grid', 'sub', 1.4, 6); batt(g, x0, y0, y0 + (y1 - y0) * 0.56, '', 0); zig(g, x0, y0 + (y1 - y0) * 0.44, x0, y1, 's8'); g.tx(`ε ${fx(p.e, 1)} V`, x0 + 40, y0 + (y1 - y0) * 0.3, 'ink', 13, 'left', 'middle', 600); g.tx(`r ${fx(p.r, 1)} Ω, 손실 ${fx(I * p.r, 2)} V`, x0 + 40, y0 + (y1 - y0) * 0.72, 'ink', 13, 'left', 'middle', 600); zig(g, x1, y0, x1, y1, 's2'); g.tx(`R ${fx(p.R, 1)} Ω`, x1 - 18, y0 + (y1 - y0) * 0.36, 'ink', 13, 'right', 'middle', 600); g.tx(`${fx(V, 2)} V`, x1 - 18, y0 + (y1 - y0) * 0.62, 'ink', 13, 'right'); 
      const [P, Q] = g.nar ? g.rows(B, [1, 1], 8) : g.cols(B, [1, 1]), Is = p.e / p.r, W = g.plot(P, { x: [0, Is * 1.08], y: [0, p.e * 1.12], xl: '전류 (A)', yl: '전압 (V)' }); W.cv([[0, p.e], [Is, 0]], 's1', 2.5); W.cv([[0, 0], [Is * 1.08, Is * 1.08 * p.R]], 's2', 2); W.dot(I, V, 'ink', 6); g.leg([['전지 V = ε − Ir', 's1'], ['저항 V = IR', 's2']], W.b.x + W.b.w, W.b.y - 11, 'right'); const Z = g.plot(Q, { x: [0, 20], y: [0, (p.e ** 2 / 4 / p.r) * 1.15], xl: '외부 저항 R (Ω)', yl: '외부에 전달되는 전력 (W)' }); Z.fn((q) => (p.e ** 2 * q) / (q + p.r) ** 2, 's3', 2.5); Z.vl(p.r, 'sub', 'R = r'); Z.dot(p.R, V * I, 'ink', 6); },
    read(s, p) { const I = p.e / (p.R + p.r); return [['전류', fx(I, 2) + ' A'], ['단자전압', fx(I * p.R, 2) + ' V'], ['외부 전력', fx(I * I * p.R, 2) + ' W'], ['효율', fx((p.R / (p.R + p.r)) * 100, 0) + '%']]; } },
  q: [['전압–전류 그래프에서 전지 직선의 기울기와 세로축 절편은 무엇을 뜻하는가?', '기울기의 크기가 내부저항 $r$, 절편이 기전력 $\\varepsilon$이다. 외부 저항을 바꾸며 여러 점을 측정해 직선을 맞추면 두 값을 함께 구할 수 있다.'], ['외부 전력이 최대일 때 효율은 몇 %인가?', '50%다. 나머지 절반은 전지 내부에서 열로 바뀐다. 전력을 최대로 하는 조건과 효율을 높이는 조건은 다르다.']],
  x: R`## 직관
전지 안의 물질도 전류를 방해한다. 전류를 많이 꺼낼수록 전지 내부에서 잃는 전압이 커져 바깥에서 쓸 수 있는 전압이 줄어든다.
## 원리
$$\varepsilon=I(R+r)\;\Rightarrow\;V=\varepsilon-Ir$$
기전력 $\varepsilon$은 단위 전하가 전지에서 받은 전체 에너지이고, $V$는 외부 회로에 전달된 몫이다. 이 식은 에너지 보존(키르히호프 전압 법칙)이다.
## 최대 전력 전달
외부 전력은 $P=I^2R=\dfrac{\varepsilon^2R}{(R+r)^2}$이다. $\dfrac{dP}{dR}=\varepsilon^2\dfrac{r-R}{(R+r)^3}=0$에서 $R=r$이고, 최댓값은 $\dfrac{\varepsilon^2}{4r}$이다.
## 저항과 비저항
도선의 저항은 $R=\rho\dfrac{L}{A}$이다. 금속은 온도가 오르면 저항이 커지고(전구의 전류–전압 곡선이 휜다), 반도체는 대체로 작아진다.
## 측정할 때
무부하 전압과 한 번의 부하 전압으로도 $r$을 구할 수 있지만, 부하를 여러 단계로 바꾸어 직선을 맞추면 영점 오차와 우연 오차를 더 잘 구분할 수 있다.`,
  lim: '내부저항이 전류, 온도, 방전 정도와 무관한 상수라고 가정했다. 실제 전지의 내부저항은 전해질의 이온 이동과 전극 반응이 합쳐진 값이라 직선에서 벗어난다. 시간에 따라 변하는 전류에서는 축전기와 유도기의 효과도 필요하다.', next: ['rlc'],
  terms: [['기전력', 'electromotive force', '전원이 단위 전하에 주는 에너지. 전류가 0일 때의 단자전압과 같다.'], ['내부저항', 'internal resistance', '전원 내부에서 전압을 잃게 하는 저항.'], ['단자전압', 'terminal voltage', '전류가 흐를 때 전원의 두 단자 사이 전압.'], ['비저항', 'resistivity', '모양과 무관한 물질 고유의 저항 정도. 단위는 Ω·m이다.'], ['전위 분배기', 'potential divider', '직렬 저항의 비로 원하는 전압을 얻는 회로.']],
  how: '회로 방정식의 정확한 해를 그린다.' },

{ id: 'electric-field', t: '전기장과 등전위선', en: 'electric field and potential', lv: 2, ib: ['D.2'],
  s: '전하를 끌어 옮기며 전기력선과 등전위선이 항상 수직으로 만나는 것을 보고, 두 그림이 같은 정보를 담고 있음을 확인한다.',
  sim: { still: true, ar: [0.95, 0.64], re: ['k', 'q'], hint: '전하나 측정점(십자)을 끌어 옮긴다. 빈 곳을 누르면 측정점이 그곳으로 간다.', p: { k: ['배치', { d: '부호가 다른 두 전하', s: '부호가 같은 두 전하', o: '전하 하나', p: '평행판' }, 'd'], q: ['왼쪽 전하의 크기', 'nC', 1, 5, 1, 2], l: ['전기력선', true], e: ['등전위선', true] },
    init(p) { const Q = { d: [[-0.8, 0, p.q], [0.8, 0, -2]], s: [[-0.8, 0, p.q], [0.8, 0, 2]], o: [[0, 0, p.q]], p: [...range(13, (i) => [-0.7, -1.2 + i * 0.2, p.q / 6]), ...range(13, (i) => [0.7, -1.2 + i * 0.2, -p.q / 6])] }[p.k].map((q) => [...q]); return { Q, m: [0.2, 0.9] }; },
    drag(s, p, x, y, ph) { const V = s.V; if (!V) return false; if (ph === 0) { let b = 30, k = null; s.Q.forEach((q, i) => { const d = hypot(V.X(q[0]) - x, V.Y(q[1]) - y); if (d < b && p.k !== 'p') { b = d; k = i; } }); if (hypot(V.X(s.m[0]) - x, V.Y(s.m[1]) - y) < b) k = 'm'; if (k == null) return false; s.g = k; } const X = clamp(V.ix(x), V.x0 + 0.1, V.x1 - 0.1), Y = clamp(V.iy(y), V.y0 + 0.1, V.y1 - 0.1); if (s.g === 'm') s.m = [X, Y]; else { s.Q[s.g][0] = X; s.Q[s.g][1] = Y; } }, click(s, p, x, y) { if (s.V) s.m = [clamp(s.V.ix(x), -1.9, 1.9), clamp(s.V.iy(y), -1.5, 1.5)]; },
    draw(g, s, p) {
      const V = (s.V = g.view(g.R, [-2, 2], [-1.6, 1.6])), nx = 100, ny = round((nx * V.b.h) / V.b.w), F = new Float32Array(nx * ny), Q = s.Q, r = { x: V.b.x, y: V.b.y, w: V.b.w, h: V.b.h }; for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) F[j * nx + i] = pot(Q, V.x0 + ((V.x1 - V.x0) * (i + 0.5)) / nx, V.y0 + ((V.y1 - V.y0) * (j + 0.5)) / ny); g.al(0.5, () => g.field(F, nx, ny, r, { map: 'div', lo: -60, hi: 60 })); const px = (a) => [r.x + ((a[0] + 0.5) * r.w) / nx, r.y + r.h - ((a[1] + 0.5) * r.h) / ny]; if (p.e) { const c = g.c; for (const lv of [-80, -50, -35, -25, -18, -12, -7, -3, 0, 3, 7, 12, 18, 25, 35, 50, 80]) { c.beginPath(); contour(F, nx, ny, lv, (a, b) => { const A = px(a), B = px(b); c.moveTo(...A); c.lineTo(...B); }); c.strokeStyle = getComputedStyle(document.documentElement).getPropertyValue(lv === 0 ? '--ink' : '--sub'); c.lineWidth = lv === 0 ? 1.6 : 1; c.stroke(); } }
      if (p.l) { const line = (x, y, d) => { const P = [[V.X(x), V.Y(y)]]; for (let i = 0; i < 900; i++) { const e = fld(Q, x, y), m = hypot(...e) || 1, h = 0.018 * d; const xm = x + (h / 2) * (e[0] / m), ym = y + (h / 2) * (e[1] / m), f = fld(Q, xm, ym), k = hypot(...f) || 1; x += (h * f[0]) / k; y += (h * f[1]) / k; P.push([V.X(x), V.Y(y)]); if (abs(x) > 3.2 || abs(y) > 2.8) break; if (Q.some((q) => q[2] * d < 0 && hypot(x - q[0], y - q[1]) < 0.05)) break; } g.pl(P, 's2', 1.6); const m = floor(P.length * 0.42); if (P.length > 12) { const a = P[m - 2], b = P[m + 2], t = d > 0 ? [a, b] : [b, a]; const L = hypot(t[1][0] - t[0][0], t[1][1] - t[0][1]) || 1, ux = (t[1][0] - t[0][0]) / L, uy = (t[1][1] - t[0][1]) / L; g.pl([[b[0] + ux * 6, b[1] + uy * 6], [b[0] - ux * 5 - uy * 5, b[1] - uy * 5 + ux * 5], [b[0] - ux * 5 + uy * 5, b[1] - uy * 5 - ux * 5]], null, 0, { fill: 's2', close: true }); } }; if (p.k === 'p') for (let i = 0; i < 13; i++) line(-0.64, -1.2 + i * 0.2, 1); else { const any = Q.some((q) => q[2] > 0); for (const q of Q) if (q[2] > 0 || !any) { const n = round(6 * abs(q[2])); for (let i = 0; i < n; i++) { const a = (TAU * (i + 0.5)) / n; line(q[0] + 0.06 * cos(a), q[1] + 0.06 * sin(a), q[2] > 0 ? 1 : -1); } } } }
      for (const q of Q) { const z = p.k === 'p' ? 6 : 8 + 2.2 * abs(q[2]); g.ci(V.X(q[0]), V.Y(q[1]), z, q[2] > 0 ? 's8' : 's1', 'stage', 1.5); if (p.k !== 'p') g.tx(q[2] > 0 ? '+' : '−', V.X(q[0]), V.Y(q[1]), '#fff', 16, 'center', 'middle', 700); } const E = fld(Q, ...s.m), e = hypot(...E), X = V.X(s.m[0]), Y = V.Y(s.m[1]), k = min(64, 10 + 16 * log(1 + e / 4)); g.ar(X, Y, X + (E[0] / e) * k, Y - (E[1] / e) * k, 's3', 3.5, 'E'); g.ln(X - 8, Y, X + 8, Y, 'ink', 2); g.ln(X, Y - 8, X, Y + 8, 'ink', 2);
    },
    read(s, p) { const E = fld(s.Q, ...s.m); return [['측정점의 전기장', sig(hypot(...E), 3) + ' N/C'], ['측정점의 전위', fx(pot(s.Q, ...s.m), 1) + ' V'], ['+1 nC가 받는 힘', sig(hypot(...E), 3) + ' nN']]; } },
  q: [['크기가 같고 부호가 다른 두 전하에서, 전위가 0인 곳은 전기장도 0인가?', '아니다. 두 전하의 가운데에서 전위는 0이지만 전기장은 오히려 크다. 전기장은 전위의 값이 아니라 기울기로 정해진다.'], ['등전위선이 촘촘한 곳에서 전기장이 센 이유는 무엇인가?', '$E=-\\Delta V/\\Delta r$이므로 같은 전위차가 짧은 거리에 있을수록 기울기가 크기 때문이다. 등고선이 촘촘한 산비탈이 가파른 것과 같다.']],
  x: R`## 직관
전하는 주위 공간의 성질을 바꾸고, 다른 전하는 그 자리의 장에 반응한다. 전위는 높이, 전기장은 경사에 비유할 수 있다. 양전하는 전위가 낮은 쪽으로 밀린다.
## 원리
$$F=\frac{kq_1q_2}{r^2},\qquad E=\frac Fq=\frac{kQ}{r^2},\qquad V_e=\frac{kQ}{r},\qquad E=-\frac{\Delta V_e}{\Delta r}$$
$k=\dfrac{1}{4\pi\varepsilon_0}=8.99\times10^9$ N·m²/C²이다. 여러 전하의 장은 벡터로, 전위는 스칼라로 더한다.
## 등전위선과 전기력선이 수직인 이유
등전위선을 따라 전하를 옮기면 일이 0이다. $W=q\vec E\cdot\Delta\vec r=0$이 등전위선 위의 모든 이동에 대해 성립하려면 $\vec E$가 그 선에 수직이어야 한다.
## 평행판
판 사이의 장은 가장자리를 빼면 균일하고 $E=\dfrac Vd$이다. 밀리컨은 이런 장에서 기름방울의 무게와 전기력의 평형으로 전하가 $e=1.60\times10^{-19}$ C의 정수배임을 보였다.`,
  lim: '전하가 정지해 있고 진공 속에 있다고 가정했다. 화면은 3차원 점전하의 장을 한 평면에서 본 것이며, 평행판은 점전하 13개씩으로 흉내 내어 장이 완전히 균일하지 않다. 전하가 움직이면 자기장이, 가속하면 전자기파가 생긴다.', next: ['fdtd', 'lorentz-force'],
  terms: [['전기장', 'electric field', '단위 양전하가 받는 전기력. 단위는 N/C 또는 V/m이다.'], ['전위', 'electric potential', '무한원에서 단위 양전하를 옮겨 오는 데 드는 일. 단위는 V이다.'], ['전기력선', 'field lines', '접선이 전기장의 방향인 곡선. 촘촘할수록 장이 세다.'], ['중첩 원리', 'superposition principle', '여러 근원의 장이 단순히 더해진다는 원리.']],
  how: '쿨롱 법칙을 모든 격자점에서 직접 더하고, 전기력선은 중점법으로 적분한다. 전기력선의 수는 전하량에 비례한다.' },

{ id: 'rlc', t: 'RLC 회로의 공진', en: 'RLC resonance', lv: 3, ib: [],
  s: '교류 진동수를 바꾸며 축전기와 유도기의 전압이 서로 상쇄되는 공진점을 찾고, 회전하는 화살표로 위상차를 읽는다.',
  sim: { ar: [1.2, 0.6], p: { x: ['구동 진동수 f/f_0', '', 0.3, 3, 0.01, 0.8, { d: 2 }], R: ['저항', 'Ω', 5, 200, 5, 50], C: ['전기 용량', 'μF', 0.2, 5, 0.1, 1] }, pre: [['공진', { x: 1 }], ['날카로운 공진', { x: 1, R: 10 }], ['축전기 우세', { x: 0.5 }], ['유도기 우세', { x: 2 }]],
    k(p, x = p.x) { const L = 0.01, C = p.C * 1e-6, w0 = 1 / sqrt(L * C), w = x * w0, XL = w * L, XC = 1 / (w * C), Z = hypot(p.R, XL - XC); return { L, C, w0, w, XL, XC, Z, I: 1 / Z, ph: atan2(XL - XC, p.R), Q: sqrt(L / C) / p.R }; }, init: () => ({ a: 0 }), step(s, p, dt) { s.a += dt * 1.6; },
    draw(g, s, p) {
      const q = this.k(p), [A, B] = g.rows(g.R, [0.46, 0.54]), [P, W] = g.cols(A, [0.48, 0.52], 10), vr = q.I * p.R, vl = q.I * q.XL, vc = q.I * q.XC, M = max(1, vl, vc, vr) * 1.12, cx = P.x + P.w / 2, cy = P.y + P.h / 2 + 4, S = (min(P.w, P.h) * 0.46) / M, a = s.a, V = (r, t, c, l, w = 3, o = [0, 0]) => g.ar(cx + o[0], cy - o[1], cx + o[0] + r * S * cos(t), cy - o[1] - r * S * sin(t), c, w, l); g.ci(cx, cy, S, null, 'line', 1.2); V(vr, a, 's3', 'V_R'); V(vl, a + PI / 2, 's7', 'V_L'); V(vc, a - PI / 2, 's2', 'V_C'); V(1, a + q.ph, 'ink', '전원', 3.5);
      const T = g.plot(W, { x: [0, 2], y: [-1.15, 1.15], xl: '시간 / 주기', yl: '' }); T.fn((t) => sin(a + q.ph - TAU * (2 - t)), 'ink', 2.2); T.fn((t) => sin(a - TAU * (2 - t)) * vr, 's3', 2.2); g.leg([['전압', 'ink'], ['전류(×R)', 's3']], T.b.x + T.b.w, T.b.y - 11, 'right');
      const [D, E] = g.nar ? g.rows(B, [0.55, 0.45], 8) : g.cols(B, [1, 1]), U = g.plot(D, { x: [0.3, 3], y: [0, 1.1], xl: '구동 진동수 f/f_0', yl: '전류 / 공진 전류' }); U.fn((x) => { const k = this.k(p, x); return k.I * p.R; }, 's3', 2.6); U.vl(p.x, 'sub'); U.dot(p.x, vr, 's3', 6); const F = g.plot(E, { x: [0.3, 3], y: [-95, 95], yt: [[-90], [0], [90]], xl: '구동 진동수 f/f_0', yl: '전압이 전류보다 앞선 위상 (°)' }); F.fn((x) => this.k(p, x).ph / DEG, 's7', 2.4); F.dot(p.x, q.ph / DEG, 's7', 6);
    },
    read(s, p) { const q = this.k(p); return [['공진 진동수 f_0', sig(q.w0 / TAU, 4) + ' Hz'], ['임피던스 |Z|', fx(q.Z, 1) + ' Ω'], ['품질 인자 Q', fx(q.Q, 1)], ['축전기 전압 / 전원 전압', fx(q.I * q.XC, 2) + '배']]; } },
  q: [['공진에서 축전기의 전압이 전원 전압보다 클 수 있는가?', '있다. 축전기와 유도기의 전압은 크기가 같고 위상이 반대라 합이 0이지만, 각각은 전원의 $Q$배까지 커진다. 에너지가 두 소자 사이를 오가며 쌓인다.'], ['저항을 줄이면 공진 봉우리의 폭은 어떻게 되는가?', '좁아진다. 반치폭은 $\\Delta\\omega=R/L$이고 $Q=\\omega_0/\\Delta\\omega$다. 라디오가 한 방송만 골라내는 원리다.']],
  x: R`## 직관
축전기는 용수철, 유도기는 질량, 저항은 마찰에 해당한다. 전하가 변위, 전류가 속도다. 그네를 고유 진동수로 밀 때처럼 공진에서 전류가 가장 크다.
## 방정식
키르히호프 전압 법칙에서
$$L\ddot q+R\dot q+\frac qC=V_0\cos\omega t$$
이고, 이는 감쇠 강제 진동자 $m\ddot x+b\dot x+kx=F$와 같은 식이다.
## 복소 임피던스
$q\propto e^{i\omega t}$로 두면 미분이 $i\omega$의 곱으로 바뀐다.
$$Z=R+i\left(\omega L-\frac1{\omega C}\right),\qquad |Z|=\sqrt{R^2+\left(\omega L-\tfrac1{\omega C}\right)^2},\qquad \tan\phi=\frac{\omega L-1/\omega C}{R}$$
허수부가 0이 되는 $\omega_0=\dfrac{1}{\sqrt{LC}}$에서 $|Z|=R$로 최소가 된다.
## 품질 인자
$$Q=\frac{\omega_0L}{R}=\frac1R\sqrt{\frac LC}=2\pi\,\frac{\text{저장된 에너지}}{\text{한 주기에 잃는 에너지}}$$
공진 근처의 응답은 로런츠 곡선이며, 원자의 흡수선이나 입자 공명의 모양과 같은 수학이다.`,
  lim: '회로가 파장보다 훨씬 작아 전류가 모든 곳에서 동시에 변한다고 가정했다(집중 정수 근사). 진동수가 높아지면 도선이 안테나나 전송선처럼 작동하므로 맥스웰 방정식을 직접 풀어야 한다. 켜는 순간의 과도 현상은 보이지 않았다.', next: ['fdtd', 'quantum-hall'],
  terms: [['임피던스', 'impedance', '교류에서 전압과 전류의 복소 비. 크기와 위상차를 함께 나타낸다.'], ['위상자', 'phasor', '진동하는 양을 회전하는 화살표(복소수)로 나타낸 것.'], ['품질 인자', 'quality factor', '공진의 날카로움을 나타내는 차원 없는 수.'], ['리액턴스', 'reactance', '유도기와 축전기가 교류를 방해하는 정도. 에너지를 소모하지 않는다.']],
  how: '$L$은 10 mH로 고정하고 정상 상태의 해석해를 그린다. 회전 속도는 실제보다 훨씬 느리다.' },

{ id: 'quantum-hall', t: '양자 홀 효과', en: 'quantum Hall effect', lv: 4, ib: [],
  s: '자기장을 올릴 때 홀 저항이 직선 대신 계단으로 변하는 이유를 란다우 준위가 채워지는 모습과 함께 본다.',
  sim: { still: true, ar: [1.2, 0.58], p: { B: ['자기장', 'T', 1.5, 16, 0.05, 6.2], n: ['전자 밀도', '×10^{15} m^{−2}', 2, 5, 0.1, 3], w: ['전이의 폭(온도)', '', 0.02, 0.3, 0.01, 0.05] }, pre: [['ν = 1 평탄면', { B: 12.4, n: 3, w: 0.05 }], ['ν = 2 평탄면', { B: 6.2, n: 3, w: 0.05 }], ['고온', { w: 0.3 }]],
    nu: (p, B = p.B) => (p.n * 1e15 * 4.135667696e-15) / B, init: () => ({}), draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.62, 0.38]) : g.cols(g.R, [0.62, 0.38]), [P, Q] = g.rows(A, [0.64, 0.36], 8), X = [0.8, 16], V = g.plot(P, { x: X, y: [0, 33], yt: [[0], [RK / 4, '1/4'], [RK / 3, '1/3'], [RK / 2, '1/2'], [RK, '1']], xl: '', yl: '홀 저항 R_{xy} (h/e² 단위)' }), pt = lin(X[0], X[1], 500).map((b) => [b, qhe(this.nu(p, b), p.w)]); V.cv([[0, 0], [16, 16 / (p.n * 1e15 * 1.602176634e-19) / 1000]], 'sub', 1.4, [5, 4]); V.cv(pt.map((q) => [q[0], q[1][0]]), 's1', 2.8); const r = qhe(this.nu(p), p.w); V.vl(p.B, 'sub'); V.dot(p.B, r[0], 's1', 6); g.leg([['고전적 홀 효과', 'sub', 1], ['양자', 's1']], V.b.x + V.b.w, V.b.y - 11, 'right'); const W = g.plot(Q, { x: X, y: [0, max(...pt.map((q) => q[1][1])) * 1.1], xl: '자기장 (T)', yl: '세로 저항 R_{xx} (kΩ)' }); W.cv(pt.map((q) => [q[0], q[1][1]]), 's2', 2.4); W.vl(p.B, 'sub'); W.dot(p.B, r[1], 's2', 5);
      const hw = 1.7279 * p.B, nu = this.nu(p), Em = max(26, hw * 1.2), G = 0.09 * hw + 0.5, D = (E) => { let d = 0; for (let n = 0; n < 40; n++) d += exp(-(((E - hw * (n + 0.5)) / G) ** 2)); return d; }, n0 = floor(nu), fr = nu - n0; let lo = hw * n0, hi = hw * (n0 + 1); for (let i = 0; i < 40; i++) { const m = (lo + hi) / 2, z = (m - hw * (n0 + 0.5)) / G; let e = 0; for (let k = 0; k < 60; k++) { const t = -4 + ((z + 4) * (k + 0.5)) / 60; e += (exp(-t * t) * (z + 4)) / 60; } (e / sqrt(PI) < fr) ? (lo = m) : (hi = m); } const EF = (lo + hi) / 2, U = g.plot(B, { x: [0, 1.25], y: [0, Em], xt: [], xl: '상태 밀도', yl: '전자의 에너지 (meV)' }); const Ds = lin(0, Em, 260); U.cl(() => { g.pl([[U.X(0), U.Y(0)], ...Ds.filter((E) => E <= EF).map((E) => [U.X(D(E)), U.Y(E)]), [U.X(D(EF)), U.Y(EF)], [U.X(0), U.Y(EF)]], null, 0, { fill: 's3/45', close: true }); g.pl(Ds.map((E) => [U.X(D(E)), U.Y(E)]), 's3', 2); }); U.hl(EF, 's8', '페르미 준위', null);
    },
    read(s, p) { const n = this.nu(p), r = qhe(n, p.w); return [['채움 인자 ν', fx(n, 2)], ['R_{xy}', fx(r[0], 3) + ' kΩ'], ['h/(νe²), 가까운 정수', round(n) ? `${fx(RK / round(n), 3)} kΩ` : '–'], ['R_{xx}', sig(r[1], 2) + ' kΩ']]; } },
  q: [['평탄면에서 세로 저항이 0에 가까워지는데 홀 저항은 왜 유한한가?', '페르미 준위가 란다우 준위 사이의 틈에 있어 벌크에서는 산란이 없고, 전류는 가장자리의 한 방향 통로로만 흐른다. 되돌아 산란할 상대가 없으므로 전압 손실이 없지만, 양쪽 가장자리 사이에는 전위차가 있다.'], ['시료의 모양이나 불순물이 달라져도 평탄면의 값이 같은 이유는 무엇인가?', '홀 전도도가 위상 불변량인 정수에 $e^2/h$를 곱한 값이기 때문이다. 에너지 틈이 닫히지 않는 한 연속적으로 변할 수 없다.']],
  x: R`## 직관
자기장 속의 전자는 원운동을 한다. 양자역학에서는 그 원운동의 에너지가 띄엄띄엄한 란다우 준위가 되고, 각 준위에 들어갈 수 있는 전자 수가 자기장에 비례한다. 준위가 꽉 찬 상태에서는 작은 변화에 반응할 수 없어 저항값이 고정된다.
## 란다우 준위
란다우 게이지 $\vec A=(0,Bx,0)$에서 $\hat H=\dfrac{\hat p_x^2}{2m}+\dfrac{(\hat p_y+eBx)^2}{2m}$이고, $k_y$마다 중심이 $x_0=-k_y\ell^2$인 조화진동자가 된다.
$$E_n=\hbar\omega_c\left(n+\tfrac12\right),\qquad \omega_c=\frac{eB}{m^*},\qquad \ell=\sqrt{\frac{\hbar}{eB}}$$
단위 넓이당 축퇴도는 $\dfrac{eB}{h}$, 곧 자속 양자 $h/e$마다 상태 하나다. 채움 인자는 $\nu=\dfrac{n_eh}{eB}$이다.
## 양자화
$$R_{xy}=\frac{h}{\nu e^2}=\frac{25.812807\ \text{k}\Omega}{\nu},\qquad \nu=1,2,3,\dots$$
평탄면이 유한한 폭을 갖는 것은 불순물 때문이다. 무질서가 준위를 넓히고 가장자리 에너지의 상태를 국소화해, 페르미 준위가 그 안에서 움직이는 동안 전도도가 변하지 않는다.
## 위상적 의미
구보 공식에서 홀 전도도는 점유된 띠의 베리 곡률 적분이다.
$$\sigma_{xy}=\frac{e^2}{h}\sum_n\frac{1}{2\pi}\int_{BZ}\Omega_n(\vec k)\,d^2k=\frac{e^2}{h}\,C,\qquad C\in\mathbb Z$$
정수 $C$를 천 수라 한다. 벌크의 위상 불변량이 가장자리 상태의 수를 정하는 것이 벌크–가장자리 대응이다.`,
  lim: '화면의 계단은 평탄면 사이의 전이를 로지스틱 함수로 이은 현상론적 모형이며, 국소화를 직접 계산한 것이 아니다. 스핀 준위가 완전히 분리되었다고 두었다. $\\nu=1/3$ 같은 분수 평탄면은 전자 사이의 강한 상호 작용이 만드는 다른 상태로, 이 모형에는 없다.', next: ['ssh', 'geometric-phase'],
  terms: [['란다우 준위', 'Landau level', '균일한 자기장 속 전하의 양자화된 에너지 준위.'], ['채움 인자', 'filling factor', '전자 수와 자속 양자 수의 비. 채워진 란다우 준위의 수다.'], ['천 수', 'Chern number', '띠의 베리 곡률을 적분해 얻는 정수 위상 불변량.'], ['폰클리칭 상수', 'von Klitzing constant', '$h/e^2=25812.807\\ldots$ Ω. 저항 표준에 쓰인다.']],
  how: '전도도 $\\sigma_{xy}$와 $\\sigma_{xx}$의 현상론적 식을 저항 텐서로 역변환한다. 란다우 준위의 간격은 GaAs의 유효 질량 $0.067m_e$로 계산했다.' },
];

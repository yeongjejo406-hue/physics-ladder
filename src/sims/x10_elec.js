import { PI, TAU, DEG, sin, cos, tan, sqrt, abs, hypot, min, max, clamp, rk4, range, fx, sig, mod, exp, log, log10, floor, ceil, round, sign, atan2, RNG } from '../core/util.js';
const R = String.raw, G0 = 9.81, E0 = 1.602176634e-19;
export const bridge = (E, r1, r2, r3, r4, r5) => { const a = 1 / r1 + 1 / r2 + 1 / r5, d = 1 / r3 + 1 / r4 + 1 / r5, b = -1 / r5, e = E / r1, f = E / r3, D = a * d - b * b, B = (e * d - b * f) / D, C = (a * f - b * e) / D; return { B, C, i1: (E - B) / r1, i2: B / r2, i3: (E - C) / r3, i4: C / r4, i5: (B - C) / r5 }; };
// 밀리컨: 커닝엄 보정을 넣은 기름방울의 낙하
const OIL = 885, ETA = 1.81e-5, GAP = 6e-3; export const drop = (a) => { const Cc = 1 + (6.8e-8 / a) * 1.257, m = (4 / 3) * PI * a ** 3 * OIL, g = 6 * PI * ETA * a / Cc; return { w: m * G0, g, vt: (m * G0) / g }; };
// 조셉슨 접합 (RCSJ): β φ'' + φ' + sin φ = i + a sin Ωτ
export const jj = (b, i, a, W) => ([f, v], t) => [v, (i + a * sin(W * t) - sin(f) - v) / b];
export const jjV = (b, i, a, W, y, T0 = 60, T1 = 180) => { const h = min(0.05, b * 0.5), P = a > 0 ? TAU / W : 1, A = a > 0 ? ceil(T0 / P) * P : T0, B = a > 0 ? ceil(T1 / P) * P : T1, n0 = ceil(A / h), n1 = ceil(B / h), F = jj(b, i, a, W); let t = 0; for (let k = 0; k < n0; k++) { y = rk4(y, F, A / n0, t); t += A / n0; } const f0 = y[0]; for (let k = 0; k < n1; k++) { y = rk4(y, F, B / n1, t); t += B / n1; } return [(y[0] - f0) / B, [mod(y[0], TAU), y[1]]]; };
export class Lap { constructor(nx, ny) { Object.assign(this, { nx, ny, v: new Float64Array(nx * ny), f: new Uint8Array(nx * ny) }); } fix(i, j, v) { if (i < 0 || j < 0 || i >= this.nx || j >= this.ny) return; const p = j * this.nx + i; this.f[p] = v === null ? 0 : 1; if (v !== null) this.v[p] = v; } sweep(w = 1.86) { const { nx, ny, v, f } = this; let m = 0; for (let c = 0; c < 2; c++) for (let j = 0; j < ny; j++) for (let i = (j + c) % 2; i < nx; i += 2) { const p = j * nx + i; if (f[p]) continue; const l = i ? v[p - 1] : v[p + 1], r = i < nx - 1 ? v[p + 1] : v[p - 1], d = j ? v[p - nx] : v[p + nx], u = j < ny - 1 ? v[p + nx] : v[p - nx], q = (l + r + u + d) / 4 - v[p]; v[p] += w * q; m = max(m, abs(q)); } return m; } }
const ohm = (v) => `${v} Ω`;
const L0 = [
{ id: 'static', t: '마찰 전기와 정전기 유도', en: 'electrostatic induction', lv: 1, ib: ['D.2'],
  s: '대전된 막대를 검전기에 가까이 가져가 보고, 닿지 않았는데도 금속박이 벌어지는 이유와 검전기를 막대와 반대 전하로 대전시키는 방법을 찾는다.',
  sim: { ar: [0.92, 0.5], p: { q: ['막대', { n: '털가죽에 문지른 플라스틱 (−)', p: '비단에 문지른 유리 (+)' }, 'n'], g: ['손가락을 금속판에 대기', false] }, hint: '막대를 끌어 금속판에 가까이 가져가거나 닿게 한다.', acts: { '검전기 처음 상태로': (s) => { s.Q = 0; s.L = 0; s.P = 0; } },
    init: () => ({ x: -1.0, y: 1.16, Q: 0, L: 0, P: 0, a: 0, fl: 0, k: 0 }), step(s, p, dt) { const sg = p.q === 'n' ? -1 : 1, d = hypot(max(0, abs(s.x) - 0.62), s.y - 0.62), k = 1 / (1 + (d / 0.42) ** 2); s.k = k; s.touch = d < 0.1; if (p.g) s.Q += (-sg * k * 0.95 - s.Q) * min(1, dt * 6); else if (s.touch) s.Q += (sg * 0.75 - s.Q) * min(1, dt * 5); const L = p.g ? 0 : clamp(s.Q * 0.6 + sg * k * 0.75, -1.3, 1.3), P = s.Q - L; s.fl = s.fl * 0.9 + (L - s.L) * 0.1 / max(dt, 1e-3); s.L += (L - s.L) * min(1, dt * 7); s.P += (P - s.P) * min(1, dt * 7); },
    draw(g, s, p) {
      const V = g.view(g.R, [-2.05, 2.05], [-1.35, 1.35]), S = V.sx, X = V.X, Y = V.Y, sg = p.q === 'n' ? -1 : 1, an = min(1, abs(s.L)) * 52 * DEG; s.V = V; g.pl([[X(-0.46), Y(0.12)], [X(-0.62), Y(-1.12)], [X(0.62), Y(-1.12)], [X(0.46), Y(0.12)]], 'sub', 2, { close: true, fill: 's1/7' }); g.re(X(-0.13), Y(0.2), 0.26 * S, 0.16 * S, 'sub/60'); g.ln(X(0), Y(0.55), X(0), Y(-0.42), 's4', 6); g.re(X(-0.56), Y(0.62), 1.12 * S, 0.09 * S, 's4', 'ink', 1.4, 4); for (const q of [1, -1]) { const x = q * 0.62 * sin(an), y = -0.42 - 0.62 * cos(an); g.ln(X(0), Y(-0.42), X(x), Y(y), 's4', 5); }
      const signs = (n, c, f) => { for (let i = 0; i < n; i++) { const [x, y] = f(i, n); g.ci(x, y, 7.5, c > 0 ? 's8' : 's1', 'stage', 1); g.tx(c > 0 ? '+' : '−', x, y + 0.5, 'stage', 12, 'center', 'middle', 700); } }; signs(round(abs(s.P) * 7), s.P, (i, n) => [X(-0.48 + (0.96 * (i + 0.5)) / n), Y(0.735)]); signs(round(abs(s.L) * 4) * 2, s.L, (i, n) => { const q = i % 2 ? 1 : -1, f = (floor(i / 2) + 0.6) / (n / 2); return [X(q * 0.62 * sin(an) * f) + q * 9, Y(-0.42 - 0.62 * cos(an) * f)]; });
      const rx = X(s.x), ry = Y(s.y), w = 1.05 * S, h = 0.15 * S, dir = s.x > 0.0 ? 1 : -1; g.c.save(); g.c.translate(rx, ry); g.c.rotate(-0.12 * -dir); g.re(dir > 0 ? 0 : -w, -h / 2, w, h, sg < 0 ? 's1/35' : 's8/30', 'ink', 1.8, 7); for (let i = 0; i < 6; i++) { const x = dir * (0.12 + i * 0.13) * S; g.tx(sg < 0 ? '−' : '+', x, 0, 'ink', 16, 'center', 'middle', 700); } g.c.restore(); s.rod = [dir > 0 ? rx : rx - w, ry, w];
      if (p.g) { const x = X(0.5), y = Y(0.68); g.pl([[x + 70, y - 34], [x + 34, y - 12], [x, y], [x + 30, y + 6], [x + 72, y - 10]], 'ink', 1.6, { close: true, fill: 's4/40' }); g.tx('손가락', x + 74, y - 24, 'ink', 12); } if (abs(s.fl) > 0.05) { const e = s.fl > 0 ? 1 : -1; g.ar(X(-0.24), Y(0.08 - 0.2 * e), X(-0.24), Y(0.08 + 0.28 * e), 's3', 3); g.tx('전자', X(-0.29), Y(0.12), 'ink', 12, 'right', 'middle', 600, true); }
      g.tx('금속판', X(-0.6), Y(0.5), 'sub', 11.5, 'right'); g.tx('금속박', X(0), Y(-1.22), 'sub', 11.5, 'center');
    },
    drag(s, p, x, y, ph) { const V = s.V, r = s.rod; if (!r) return false; if (ph === 0) { if (x < r[0] - 14 || x > r[0] + r[2] + 14 || abs(y - r[1]) > 34) return false; s.o = [V.ix(x) - s.x, V.iy(y) - s.y]; } s.x = clamp(V.ix(x) - s.o[0], -1.6, 1.6); s.y = clamp(V.iy(y) - s.o[1], 0.66 + (abs(s.x) < 0.7 ? 0.04 : 0), 1.3); },
    read(s, p) { const n = (q) => (abs(q) < 0.06 ? '중성' : q > 0 ? '(+)로 대전' : '(−)로 대전'); return [['금속판', n(s.P)], ['금속박', n(s.L)], ['검전기 전체', n(s.Q)], ['금속박이 벌어진 정도', fx(min(1, abs(s.L)) * 52 * 2, 0) + '°']]; } },
  q: [['(−)로 대전된 막대를 닿지 않게 가까이 가져가면 금속박은 어떤 전하를 띠는가?', '(−)전하다. 막대에 밀려난 전자가 금속판에서 금속박으로 내려오기 때문이다. 두 금속박은 같은 전하를 띠어 서로 밀어내고 벌어진다. 전체 전하는 여전히 0이다.'], ['막대를 가까이 둔 채 손가락을 댔다가 떼고, 그다음 막대를 치우면 어떻게 되는가?', '검전기가 막대와 반대인 (+)전하로 대전된다. 손가락을 대는 동안 전자가 몸으로 빠져나갔고, 먼저 손을 떼었으므로 돌아오지 못한다. 순서를 바꾸어 막대를 먼저 치우면 대전되지 않는다.']],
  x: R`## 직관
겨울에 스웨터를 벗을 때 따닥 소리가 나고, 머리를 빗은 빗에 종이 조각이 달라붙는다. 문지르는 동안 한쪽의 전자가 다른 쪽으로 옮겨 갔기 때문이다.
## 전하
- 전자를 얻은 물체는 (−), 잃은 물체는 (+)로 대전된다.
- 같은 종류의 전하는 서로 밀고, 다른 종류는 서로 끈다.
- 전하는 새로 생기거나 없어지지 않고 옮겨 갈 뿐이다.

## 정전기 유도
금속 안에는 자유롭게 움직이는 전자가 있다. (−)로 대전된 막대를 가까이하면 전자가 먼 쪽으로 밀려나, 가까운 쪽은 (+), 먼 쪽은 (−)가 된다. 막대를 치우면 원래대로 돌아간다. 이 현상을 정전기 유도라 한다.
## 왜 끌리는가
종이처럼 전자가 움직이지 못하는 물질도 분자 안에서 전하가 조금 치우친다. 가까운 쪽에 반대 전하가 모이므로 끄는 힘이 미는 힘보다 크다. 그래서 대전된 물체는 중성인 물체도 끌어당긴다.
## 접지
손가락을 대면 검전기와 몸이 하나의 큰 도체가 되어 전자가 드나들 수 있다. 이를 이용하면 막대에 닿지 않고도 물체를 대전시킬 수 있다.
## 쓰임새
복사기는 빛을 받은 자리의 전하를 지워 토너가 붙는 곳을 정한다. 번개는 구름 아래쪽의 전하가 지면에 반대 전하를 유도하면서 일어난다.`,
  lim: '전하의 양과 금속박이 벌어지는 각도는 경향을 보여 주기 위한 값이며 비례 관계를 정확히 계산한 것은 아니다. 문지를 때 어느 쪽이 전자를 얻는지는 두 물질의 짝에 따라 다르고 표면의 상태나 습도의 영향도 받는다.', next: ['electric-field', 'millikan'],
  terms: [['대전', 'charging', '물체가 전자를 얻거나 잃어 전기를 띠는 것.'], ['정전기 유도', 'electrostatic induction', '대전체를 가까이할 때 도체 안의 전하가 치우치는 현상.'], ['검전기', 'electroscope', '금속박이 벌어지는 것으로 전하를 알아내는 도구.'], ['접지', 'grounding', '도체를 땅이나 몸처럼 큰 도체에 연결해 전하가 드나들게 하는 것.']],
  how: '금속판과 금속박의 전하는 막대까지의 거리에 따라 정한 간단한 식으로 계산한다. 화면의 + 또는 − 표시는 남거나 모자란 전자를 나타낸다. 실제로 움직이는 것은 전자뿐이다.' },

{ id: 'capacitor', t: '축전기의 충전과 방전', en: 'RC charging and discharging', lv: 2, ib: [],
  s: '저항을 거쳐 축전기를 충전하고 방전하며 전압과 전류가 변하는 모양을 비교하고, 시간 상수가 무엇을 뜻하는지 측정한다.',
  sim: { ar: [1.22, 0.54], p: { s: ['스위치', { c: '충전', d: '방전' }, 'c'], V: ['전원의 전압', 'V', 1, 12, 0.5, 6], R: ['저항', 'kΩ', 1, 50, 1, 10], C: ['전기 용량', 'µF', 20, 500, 10, 150] }, pre: [['느린 충전', { s: 'c', R: 30, C: 200 }], ['빠른 충전', { s: 'c', R: 3, C: 200 }]], acts: { '완전히 비우기': (s) => { s.v = 0; } },
    init: () => ({ v: 0, H: [], ph: 0 }), step(s, p, dt) { const T = p.R * p.C * 1e-3, t = p.s === 'c' ? p.V : 0; s.v = t + (s.v - t) * exp(-dt / T); s.i = (t - s.v) / p.R; s.ph += dt * clamp(s.i * 1.4, -3, 3); s.H.push([s.t + dt, s.v, s.i]); if (s.H.length > 1200) s.H.shift(); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.42, 0.58], 16) : g.cols(g.R, [0.42, 0.58], 28), W = min(A.w - 56, 300), H = min(A.h - 44, 190), x0 = A.x + (A.w - W) / 2, y0 = A.y + (A.h - H) / 2, x1 = x0 + W, y1 = y0 + H, xm = x0 + W * 0.42, i = s.i || 0, wire = (P) => g.pl(P, 'ink', 2.2), ch = p.s === 'c'; wire([[xm, y0], [x0 + W * 0.55, y0]]); wire([[x0 + W * 0.79, y0], [x1, y0], [x1, y0 + H * 0.42]]); wire([[x1, y0 + H * 0.58], [x1, y1], [x0, y1], [x0, y0 + H * 0.6]]); wire([[x0, y0 + H * 0.46], [x0, y0], [xm - 34, y0]]); wire([[xm, y1], [xm, y0 + 34]]);
      const zz = range(9, (k) => [x0 + W * 0.55 + (W * 0.24 * k) / 8, y0 + (k === 0 || k === 8 ? 0 : k % 2 ? -8 : 8)]); g.pl(zz, 's2', 2.6); g.tx(`${p.R} kΩ`, x0 + W * 0.67, y0 - 18, 'ink', 12, 'center', 'middle', 600); g.ln(x0 - 14, y0 + H * 0.46, x0 + 14, y0 + H * 0.46, 'ink', 3); g.ln(x0 - 8, y0 + H * 0.6, x0 + 8, y0 + H * 0.6, 'ink', 5); g.tx(`${fx(p.V, 1)} V`, x0 + 18, y0 + H * 0.53, 'ink', 12, 'left', 'middle', 600); g.ln(xm, y0, ch ? xm - 32 : xm, ch ? y0 - 1 : y0 + 32, 's7', 4); g.ci(xm, y0, 4, 's7'); g.ci(xm - 34, y0, 4, 'ink'); g.ci(xm, y0 + 34, 4, 'ink'); g.tx(ch ? '충전' : '방전', xm - 6, y0 - 16, 'ink', 12, 'center', 'middle', 600);
      const yc = y0 + H * 0.5, gp = H * 0.08; g.ln(x1 - 24, yc - gp, x1 + 24, yc - gp, 's8', 5); g.ln(x1 - 24, yc + gp, x1 + 24, yc + gp, 's1', 5); const n = round((s.v / 12) * 12); for (let k = 0; k < n; k++) { const x = x1 - 22 + (44 * (k + 0.5)) / max(n, 1); g.tx('+', x, yc - gp - 9, 's8', 12, 'center', 'middle', 700); g.tx('−', x, yc + gp + 9, 's1', 12, 'center', 'middle', 700); } g.tx(`${p.C} µF`, x1 - 30, yc, 'ink', 12, 'right', 'middle', 600);
      const L = ch ? [[x0, y1], [x0, y0], [x1, y0], [x1, yc - gp]] : [[xm, y1], [xm, y0], [x1, y0], [x1, yc - gp]], L2 = ch ? [[x1, yc + gp], [x1, y1], [x0, y1]] : [[x1, yc + gp], [x1, y1], [xm, y1]]; if (abs(i) > 0.004) for (const P of [L, L2]) { const d = []; let T = 0; for (let k = 1; k < P.length; k++) { const l = hypot(P[k][0] - P[k - 1][0], P[k][1] - P[k - 1][1]); d.push(l); T += l; } for (let u = mod(s.ph * 26, 26); u < T; u += 26) { let q = u, k = 0; while (k < d.length - 1 && q > d[k]) q -= d[k++]; const f = q / d[k]; g.ci(P[k][0] + (P[k + 1][0] - P[k][0]) * f, P[k][1] + (P[k + 1][1] - P[k][1]) * f, 3.2, 's4'); } }
      const [C, D] = g.rows(B, [1, 1], 18), t1 = max(12, s.t), U = g.plot(C, { x: [t1 - 12, t1], y: [0, 12.5], yl: '축전기의 전압 (V)', xt: [], pad: [20, 10, 8, 38] }); U.hl(p.V, 'sub', null, [3, 4]); U.hl(p.V * (ch ? 0.632 : 0.368), 's7', ch ? '63.2%' : '36.8%', [5, 4], 'left'); U.cv(s.H.map((h) => [h[0], h[1]]), 's8', 2.6); const im = max(0.4, p.V / p.R, ...s.H.map((h) => abs(h[2]))) * 1.12, Z = g.plot(D, { x: [t1 - 12, t1], y: [-im, im], xl: '시간 (s)', yl: '전류 (mA)' }); Z.cv(s.H.map((h) => [h[0], h[2]]), 's4', 2.6);
    },
    read(s, p) { return [['시간 상수 RC', fx(p.R * p.C * 1e-3, 2) + ' s'], ['축전기의 전압', fx(s.v, 2) + ' V'], ['저장된 전하', fx(p.C * s.v / 1000, 3) + ' mC'], ['저장된 에너지', fx(0.5 * p.C * s.v * s.v / 1000, 3) + ' mJ']]; } },
  q: [['충전을 시작한 직후 전류는 0인가, 최대인가?', '최대다. 아직 축전기에 전압이 없어 전원의 전압이 모두 저항에 걸리기 때문이다. 충전될수록 축전기의 전압이 커져 전류가 줄어든다.'], ['저항을 2배로 하면 최종적으로 저장되는 에너지도 달라지는가?', '달라지지 않는다. 저장되는 에너지 $\\tfrac12CV^2$은 저항과 관계없고, 걸리는 시간만 2배가 된다. 저항에서 열로 바뀌는 에너지도 항상 같은 $\\tfrac12CV^2$이다.']],
  x: R`## 직관
가는 관으로 두 물통을 이으면 처음에는 물이 세차게 흐르다가 수면의 차이가 줄수록 느려진다. 축전기의 전압이 수면의 높이, 전류가 물의 흐름, 저항이 관의 가늘기에 해당한다.
## 전기 용량
두 금속판에 $+Q$와 $-Q$가 모이면 전압이 전하에 비례해 생긴다.
$$Q=CV$$
$C$가 전기 용량이며 단위는 패럿(F)이다.
## 충전의 식
전원의 전압은 저항과 축전기에 나뉘어 걸린다.
$$V_0=IR+\frac QC,\qquad I=\frac{\Delta Q}{\Delta t}$$
정리하면 전압의 변화율이 남은 차이에 비례한다.
$$\frac{dV}{dt}=\frac{V_0-V}{RC}$$
이런 식의 해는 지수 함수다.
$$V(t)=V_0\left(1-e^{-t/RC}\right)$$
방전할 때는 $V(t)=V_0e^{-t/RC}$이다.
## 시간 상수
$\tau=RC$ 동안 남은 차이가 $1/e\approx36.8\%$로 줄어든다. $5\tau$가 지나면 1%보다 작아진다. [[decay|방사성 붕괴]]와 같은 모양이지만, 붕괴에서는 확률이, 여기서는 전류를 미는 전압이 줄어드는 것이 원인이다.
## 에너지
전하를 조금씩 옮길 때 필요한 일은 그때의 전압에 비례해 커지므로, 저장된 에너지는 전압–전하 그래프 아래의 삼각형 넓이다.
$$E=\tfrac12QV=\tfrac12CV^2$$
## 쓰임새
카메라의 플래시는 천천히 충전한 에너지를 순식간에 내보낸다. 터치 화면은 손가락이 닿은 곳의 전기 용량 변화를 감지한다. 신경 세포의 막도 축전기처럼 작동한다.`,
  lim: '도선과 전원의 저항, 축전기의 누설 전류를 무시했다. 실제 축전기는 오래 두면 저절로 방전된다. 아주 빠른 변화에서는 도선의 유도 계수 때문에 전류가 진동할 수 있다.', next: ['rlc', 'laplace'],
  terms: [['축전기', 'capacitor', '두 도체에 반대 부호의 전하를 모아 에너지를 저장하는 부품.'], ['전기 용량', 'capacitance', '전압 1 V마다 저장되는 전하의 양.'], ['시간 상수', 'time constant', '차이가 약 36.8%로 줄어드는 데 걸리는 시간. RC 회로에서는 저항과 전기 용량의 곱이다.']],
  how: '매 순간 정확한 지수 함수로 전압을 갱신한다. 노란 점은 전류의 방향으로 움직이며, 실제 전자는 반대 방향으로 움직인다. 전류는 충전할 때를 양(+)으로 표시한다.' },

{ id: 'kirchhoff', t: '키르히호프 법칙과 브리지 회로', en: 'Kirchhoff laws', lv: 2, ib: ['B.5'],
  s: '직렬과 병렬로 나눌 수 없는 회로의 전류를 두 가지 보존 법칙으로 구하고, 가운데 전류가 0이 되는 조건을 찾는다.',
  sim: { ar: [1.12, 0.54], p: { E: ['전원의 전압', 'V', 1, 12, 0.5, 6], a: ['R₁', 'Ω', 1, 20, 1, 4], b: ['R₂', 'Ω', 1, 20, 1, 8], c: ['R₃', 'Ω', 1, 20, 1, 6], d: ['R₄', 'Ω', 1, 20, 1, 3], e: ['R₅(가운데)', 'Ω', 1, 20, 1, 5] }, acts: { 'R₄로 평형 맞추기': (s, p, api) => { api.set('d', clamp(round((p.b * p.c) / p.a), 1, 20)); } }, pre: [['평형', { a: 4, b: 8, c: 6, d: 12, e: 5 }], ['대칭', { a: 5, b: 5, c: 5, d: 5, e: 5 }], ['한쪽으로 치우침', { a: 1, b: 20, c: 20, d: 1, e: 1 }]],
    init: () => ({ ph: [0, 0, 0, 0, 0, 0] }), step(s, p, dt) { const q = bridge(p.E, p.a, p.b, p.c, p.d, p.e); [q.i1, q.i2, q.i3, q.i4, q.i5, q.i1 + q.i3].forEach((i, k) => (s.ph[k] += dt * clamp(i * 1.6, -4, 4))); },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.62, 0.38], 14) : g.cols(g.R, [0.56, 0.44], 28), q = bridge(p.E, p.a, p.b, p.c, p.d, p.e), S = min((A.w - 90) / 2, (A.h - 40) / 2), cx = A.x + 62 + S + (A.w - 90 - 2 * S) / 2, cy = A.y + A.h / 2, T = [cx, cy - S], Bt = [cx, cy + S], L = [cx - S, cy], Rr = [cx + S, cy], xb = max(A.x + 26, cx - S - 46), v = (u) => `s8/${round(18 + 82 * (u / p.E))}`; const br = (a, b, r, i, k, side) => { const dx = b[0] - a[0], dy = b[1] - a[1], l = hypot(dx, dy), ux = dx / l, uy = dy / l, m = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2], h = 26; g.ln(...a, m[0] - ux * h, m[1] - uy * h, 'ink', 2.2); g.ln(m[0] + ux * h, m[1] + uy * h, ...b, 'ink', 2.2); g.pl(range(9, (n) => { const t = -h + (2 * h * n) / 8, o = n === 0 || n === 8 ? 0 : n % 2 ? 7 : -7; return [m[0] + ux * t - uy * o, m[1] + uy * t + ux * o]; }), 's2', 2.4); for (let u = mod(s.ph[k] * 24, 24); u < l; u += 24) if (abs(u - l / 2) > h && abs(i) > 1e-3) g.ci(a[0] + ux * u, a[1] + uy * u, 3, 's4'); const ox = -uy * 24 * side, oy = ux * 24 * side; g.tx(`${fx(abs(i), 2)} A`, m[0] + ox, m[1] + oy + (side ? 0 : -18), 'ink', 12.5, ox > 8 ? 'left' : ox < -8 ? 'right' : 'center', 'middle', 600); g.tx(r, m[0] + ox, m[1] + oy + (side ? 14 : 18), 'sub', 11, ox > 8 ? 'left' : ox < -8 ? 'right' : 'center'); if (abs(i) > 1e-3) { const d = i > 0 ? 1 : -1, z = l * 0.24; g.ar(a[0] + ux * (z - 7 * d), a[1] + uy * (z - 7 * d), a[0] + ux * (z + 7 * d), a[1] + uy * (z + 7 * d), 's4', 2.6); } };
      g.pl([[T[0], T[1]], [xb, T[1]], [xb, cy - 9]], 'ink', 2.2); g.pl([[xb, cy + 9], [xb, Bt[1]], Bt], 'ink', 2.2); g.ln(xb - 15, cy - 9, xb + 15, cy - 9, 'ink', 3); g.ln(xb - 8, cy + 9, xb + 8, cy + 9, 'ink', 5); g.tx(`${fx(p.E, 1)} V`, xb, cy + 26, 'ink', 12, 'center', 'middle', 600, true); br(T, L, `R₁ ${p.a} Ω`, q.i1, 0, 1); br(L, Bt, `R₂ ${p.b} Ω`, q.i2, 1, 1); br(T, Rr, `R₃ ${p.c} Ω`, q.i3, 2, -1); br(Rr, Bt, `R₄ ${p.d} Ω`, q.i4, 3, -1); br(L, Rr, `R₅ ${p.e} Ω`, q.i5, 4, 0); for (const [P, u, n] of [[T, p.E, 'A'], [L, q.B, 'B'], [Rr, q.C, 'D'], [Bt, 0, 'C']]) { g.ci(...P, 12, 'stage', 'ink', 1.6); g.ci(...P, 10.5, v(u)); g.tx(n, P[0], P[1], 'ink', 12, 'center', 'middle', 700); }
      const V = g.plot(B, { x: [0, 2], y: [0, p.E * 1.1], yl: '전위 (V)', xt: [[0, 'A'], [1, '가운데'], [2, 'C']] }); V.cv([[0, p.E], [1, q.B], [2, 0]], 's1', 2.6); V.cv([[0, p.E], [1, q.C], [2, 0]], 's3', 2.6); V.cv([[1, q.B], [1, q.C]], 's2', 3); V.dot(1, q.B, 's1', 5.5, `B ${fx(q.B, 2)}`, 'right'); V.dot(1, q.C, 's3', 5.5, `D ${fx(q.C, 2)}`); g.leg([['A–B–C', 's1'], ['A–D–C', 's3']], V.b.x + V.b.w, V.b.y + 8, 'right');
    },
    read(s, p) { const q = bridge(p.E, p.a, p.b, p.c, p.d, p.e), I = q.i1 + q.i3; return [['가운데 전류', abs(q.i5) < 5e-4 ? '0 (평형)' : `${fx(abs(q.i5), 3)} A, ${q.i5 > 0 ? 'B → D' : 'D → B'}`], ['전원의 전류', fx(I, 3) + ' A'], ['전체 저항', fx(p.E / I, 2) + ' Ω'], ['R₁/R₂와 R₃/R₄', `${fx(p.a / p.b, 2)}, ${fx(p.c / p.d, 2)}`]]; } },
  q: [['R₁/R₂와 R₃/R₄가 같을 때 R₅의 값을 바꾸면 전원에서 나오는 전류가 달라지는가?', '달라지지 않는다. B와 D의 전위가 같아 R₅에 전류가 흐르지 않으므로 R₅는 없는 것과 같다. 모르는 저항을 정밀하게 재는 데 이 조건을 쓴다.'], ['한 점으로 들어오는 전류의 합과 나가는 전류의 합이 다르면 어떤 일이 생기는가?', '그 점에 전하가 계속 쌓이거나 줄어 전위가 급격히 변한다. 전하가 보존되고 정상 상태라면 두 합은 같아야 한다.']],
  x: R`## 직관
전류는 물처럼 갈림길에서 나뉘지만 사라지지 않는다. 전위는 높이와 같아서, 어느 길로 걷든 출발한 곳으로 돌아오면 오르내린 높이의 합이 0이다.
## 두 법칙
- 전류 법칙(전하 보존): 한 점으로 들어오는 전류의 합은 나가는 전류의 합과 같다.
$$\sum I_{\text{들어옴}}=\sum I_{\text{나감}}$$
- 전압 법칙(에너지 보존): 닫힌 길을 한 바퀴 돌면 전위 변화의 합이 0이다.
$$\sum\Delta V=0$$
## 브리지 회로의 풀이
C의 전위를 0, A의 전위를 $\varepsilon$으로 두고 B와 D의 전위를 미지수로 놓는다. B와 D에 전류 법칙을 쓰면
$$\frac{\varepsilon-V_B}{R_1}=\frac{V_B}{R_2}+\frac{V_B-V_D}{R_5}$$
$$\frac{\varepsilon-V_D}{R_3}+\frac{V_B-V_D}{R_5}=\frac{V_D}{R_4}$$
이다. 미지수가 둘, 식이 둘이므로 풀린다. 회로가 아무리 복잡해도 점의 수만큼 식을 세우면 된다.
## 평형 조건
$V_B=V_D$가 되려면 두 길에서 전압이 같은 비율로 나뉘어야 한다.
$$\frac{R_1}{R_2}=\frac{R_3}{R_4}$$
R₁, R₂, R₃을 알고 있으면 가운데 전류가 0이 되는 순간 R₄를 알 수 있다. 전류의 크기를 정확히 잴 필요 없이 0인지만 확인하면 되므로 정밀하다.
## 직렬과 병렬
직렬 합성 $R=R_1+R_2$는 전압 법칙에서, 병렬 합성 $\frac1R=\frac1{R_1}+\frac1{R_2}$은 전류 법칙에서 나온다. 가운데에 저항이 있는 이 회로는 둘 중 어느 것도 아니다.`,
  lim: '저항이 온도에 따라 변하지 않고, 전원의 내부 저항이 없으며, 전류가 일정한 정상 상태다. 교류의 진동수가 매우 높아 회로의 크기가 파장과 비슷해지면 전압 법칙을 그대로 쓸 수 없다.', next: ['internal-resistance', 'laplace'],
  terms: [['키르히호프 전류 법칙', 'Kirchhoff current law', '한 점으로 들어오고 나가는 전류의 합이 같다는 법칙. 전하 보존이다.'], ['키르히호프 전압 법칙', 'Kirchhoff voltage law', '닫힌 길을 따라 전위 변화의 합이 0이라는 법칙. 에너지 보존이다.'], ['휘트스톤 브리지', 'Wheatstone bridge', '네 저항과 검류계로 모르는 저항을 정밀하게 재는 회로.']],
  how: '점의 색이 진할수록 전위가 높다. 노란 점은 전류의 방향과 세기에 따라 움직인다.' },

{ id: 'millikan', t: '밀리컨의 기름방울 실험', en: 'Millikan oil-drop experiment', lv: 2, ib: ['D.2'],
  s: '떨어지는 기름방울을 전기장으로 붙잡아 전하를 구하고, 여러 방울의 값을 모아 전하에 가장 작은 단위가 있는지 확인한다.',
  sim: { ar: [1.12, 0.54], p: { V: ['두 판의 전압', 'V', 0, 1000, 1, 0] }, acts: { '이 전압으로 기록': (s, p) => self().rec(s, p), '새 기름방울': (s) => self().fresh(s), '자동으로 20개 측정': (s) => { for (let i = 0; i < 20; i++) { self().fresh(s); const D = drop(s.a); self().rec(s, { V: (D.w * GAP) / (s.n * E0) }); } } },
    fresh(s) { const r = s.r; s.a = (0.45 + 0.55 * r.u()) * 1e-6; s.n = 1 + floor(6 * r.u() ** 1.35); s.y = 0.12; s.v = 0; }, rec(s, p) { if (p.V < 5) { s.msg = '전압을 먼저 걸어야 한다'; return; } const D = drop(s.a), e = 1 + 0.018 * s.r.n(), v = D.vt - (s.n * E0 * p.V) / GAP / D.g, q = ((D.w * e - D.g * v * (1 + 0.012 * s.r.n())) * GAP) / p.V; s.M.push(q); s.msg = `기록한 값 ${fx(q / 1e-19, 2)}×10⁻¹⁹ C`; if (s.M.length > 140) s.M.shift(); }, init() { const s = { r: new RNG(floor(Math.random() * 1e6) + 3), M: [], msg: '' }; this.fresh(s); return s; },
    step(s, p, dt) { const D = drop(s.a), v = D.vt - (s.n * E0 * p.V) / GAP / D.g; s.v = v; s.y += (v * dt * 3) / 1.2e-3; if (s.y > 1.05) s.y = -0.05; if (s.y < -0.05) s.y = 1.05; },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.54, 0.46], 16) : g.cols(g.R, [0.46, 0.54], 28), x0 = A.x + 6, w = A.w - 12, y0 = A.y + 22, h = A.h - 46, f = clamp(p.V / 1000, 0, 1); g.re(x0, y0 - 9, w, 9, 's8', null); g.re(x0, y0 + h, w, 9, 's1', null); g.tx('+', x0 + 10, y0 - 16, 's8', 15, 'left', 'middle', 700); g.tx('−', x0 + 10, y0 + h + 18, 's1', 15, 'left', 'middle', 700); g.tx(`${p.V} V, 간격 6 mm`, x0 + w - 4, y0 + h + 19, 'ink', 12, 'right'); g.re(x0, y0, w, h, 'grid/50'); if (p.V > 0) for (let i = 0; i < 7; i++) { const x = x0 + ((i + 0.5) / 7) * w; g.al(0.18 + 0.5 * f, () => g.ar(x, y0 + 8, x, y0 + h - 8, 'sub', 1.2)); } for (let i = 1; i < 6; i++) { g.ln(x0 + w - 16, y0 + (h * i) / 6, x0 + w, y0 + (h * i) / 6, 'sub', 1.2); g.tx(fx((i * 1.2) / 6, 1), x0 + w - 20, y0 + (h * i) / 6, 'sub', 10.5, 'right'); } g.tx('mm', x0 + w - 20, y0 + 10, 'sub', 10.5, 'right');
      const X = x0 + w * 0.42, Y = y0 + s.y * h, r = 6 + (s.a / 1e-6) * 9, D = drop(s.a), Fe = (s.n * E0 * p.V) / GAP / D.w; g.clip({ x: x0, y: y0, w, h }, () => { g.ci(X, Y, r, 's4', 'ink', 1.4); g.ar(X + r + 8, Y, X + r + 8, Y + 34, 's2', 3); g.tx('무게', X + r + 15, Y + 22, 'ink', 11.5); if (Fe > 0.02) { g.ar(X - r - 8, Y, X - r - 8, Y - 34 * min(3, Fe), 's7', 3); g.tx('전기력', X - r - 15, Y - 18, 'ink', 11.5, 'right'); } });
      const V = g.plot(B, { x: [0, 12], y: [0, max(4, ...(() => { const H = new Array(60).fill(0); for (const q of s.M) { const i = floor(q / 1e-19 / 0.2); if (i >= 0 && i < 60) H[i]++; } return H; })()) * 1.2], xl: '전하 (×10⁻¹⁹ C)', yl: '기름방울의 수' }); const H = new Array(60).fill(0); for (const q of s.M) { const i = floor(q / 1e-19 / 0.2); if (i >= 0 && i < 60) H[i]++; } if (s.M.length > 7) for (let n = 1; n < 8; n++) V.vl(n * 1.602, 's8', n === 1 ? 'e' : `${n}e`, [3, 4]); H.forEach((c, i) => { if (c) g.re(V.X(i * 0.2) + 0.6, V.Y(0), V.X(0.2) - V.X(0) - 1.2, V.Y(c) - V.Y(0), 's1/75'); }); g.tx(s.msg || (s.M.length ? '' : '기록한 값이 여기에 쌓인다'), V.b.x + V.b.w, V.b.y - 11, 'ink', 12, 'right', 'middle', 500);
    },
    read(s, p) { const D = drop(s.a), M = s.M.map((q) => q / 1e-19); let b = 0, e0 = 0; if (M.length > 7) for (let e = 1.2; e < 2.1; e += 0.002) { let c = 0; for (const m of M) c += cos((TAU * m) / e); if (c > b) { b = c; e0 = e; } } return [['방울의 속도(아래가 +)', fx(s.v * 1000, 4) + ' mm/s'], ['전기장이 없을 때의 속도', fx(D.vt * 1000, 4) + ' mm/s'], ['기록한 방울', s.M.length + '개'], ['가장 잘 맞는 기본 단위', e0 && b / M.length > 0.5 ? fx(e0, 2) + '×10^{−19} C' : '더 측정해야 함']]; } },
  q: [['방울을 멈추게 하는 전압이 방울마다 크게 다른 이유는 무엇인가?', '방울의 무게와 띠고 있는 전자의 수가 다르기 때문이다. 무게는 전기장이 없을 때 떨어지는 속도로 따로 구할 수 있으므로 전하만 남는다.'], ['측정한 전하가 1.6, 3.2, 4.8, 8.0(×10⁻¹⁹ C)이었다. 여기서 무엇을 결론지을 수 있는가?', '모두 1.6의 정수배이므로 전하가 이 크기의 단위로 주고받아진다고 볼 수 있다. 다만 단위가 0.8일 가능성은 이 값들만으로는 배제할 수 없다. 많은 방울을 재어도 1.6보다 작은 값이나 중간 값이 나오지 않는다는 사실이 근거가 된다.']],
  x: R`## 직관
동전의 액면을 모르는 채 주머니마다 든 금액만 알 수 있다고 하자. 금액이 언제나 같은 수의 배수라면 그 수가 동전 하나의 값이다. 밀리컨은 기름방울마다 전하를 재어 같은 방법으로 전자의 전하를 찾았다.
## 멈추게 하기
판 사이의 전기장은 $E=V/d$이다. 방울이 멈추면 전기력과 무게가 같다.
$$q\frac Vd=mg\quad\Rightarrow\quad q=\frac{mgd}V$$
## 무게를 구하는 방법
방울이 너무 작아 직접 잴 수 없으므로 전기장을 끄고 떨어지는 종단속도 $v_t$를 잰다. 반지름 $r$인 공이 받는 스토크스 저항과 무게가 같다는 조건에서
$$6\pi\eta rv_t=\tfrac43\pi r^3\rho g¦\;\Rightarrow\;r=\sqrt{\frac{9\eta v_t}{2\rho g}}$$
이다. 반지름을 알면 질량을 계산할 수 있다.
## 멈추지 않아도 된다
전압이 정확하지 않아 속도 $v$로 움직이고 있으면, 저항력이 속도에 비례하므로 다음과 같다.
$$q=\frac{mgd}{V}\left(1-\frac v{v_t}\right)$$
## 결과
밀리컨은 1909년부터 이 실험을 하여 $e\approx1.59\times10^{-19}$ C을 얻었다. 오늘날의 값 $1.602\times10^{-19}$ C보다 조금 작은 것은 공기의 점성도를 잘못된 값으로 썼기 때문이다. 톰슨이 잰 $e/m$과 합치면 전자의 질량도 알 수 있다.
## 전하의 양자화
자유로운 입자의 전하는 모두 $e$의 정수배다. 쿼크는 $\pm\frac13e$, $\pm\frac23e$의 전하를 갖지만 혼자 떨어져 나오지 않는다.`,
  lim: '방울이 매우 작으면 공기 분자의 평균 자유 경로와 비슷해져 스토크스 법칙이 어긋난다. 이 시뮬레이션은 그 보정(커닝엄 보정)을 넣었다. 부력은 무게의 약 0.1%라 무시했다.', next: ['quarks', 'terminal-velocity'],
  terms: [['기본 전하', 'elementary charge', '양성자 하나의 전하와 같은 크기. 1.602×10⁻¹⁹ C이다.'], ['전하의 양자화', 'quantization of charge', '전하가 기본 전하의 정수배로만 나타나는 성질.'], ['종단속도', 'terminal velocity', '저항력과 무게가 같아져 일정해진 속도.']],
  how: '방울의 반지름(0.45~1.0 µm)과 전자의 수(1~6개)는 무작위로 정하고, 기록할 때마다 약 2%의 측정 오차를 넣는다. 이 값들은 시뮬레이션이 만든 것이며 실제 측정값이 아니다. 시간은 3배 빠르게 흐른다.' },
];
const self = () => L0.find((c) => c.id === 'millikan').sim;
export default L0;

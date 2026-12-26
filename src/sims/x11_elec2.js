import { PI, TAU, DEG, sin, cos, sqrt, abs, hypot, min, max, clamp, rk4, range, fx, sig, mod, exp, log10, floor, ceil, round, atan2 } from '../core/util.js';
import { Lap, jj, jjV } from './x10_elec.js';
const R = String.raw, NX = 97, NY = 73;
// 가우스 곡면: 0~1 → 경계의 점
const EDGE = { c: (t) => [cos(TAU * t), sin(TAU * t)], s: (t) => { const u = mod(t * 4 + 0.5, 4), k = floor(u), f = 2 * (u - k) - 1; return [[1, f], [-f, 1], [-1, -f], [f, -1]][k]; }, b: (t) => { const r = 1 + 0.22 * cos(3 * TAU * t + 0.6) + 0.1 * sin(5 * TAU * t); return [r * cos(TAU * t), r * sin(TAU * t)]; } };
export const field2 = (Q, x, y) => { let a = 0, b = 0; for (const [X, Y, q] of Q) { const d = max(1e-6, (x - X) ** 2 + (y - Y) ** 2); a += (q * (x - X)) / (TAU * d); b += (q * (y - Y)) / (TAU * d); } return [a, b]; };
export function gaussFlux(Q, c, r, k, n = 1440) { const f = EDGE[k], P = range(n + 1, (i) => { const [x, y] = f(i / n); return [c[0] + r * x, c[1] + r * y]; }); let s = 0, inside = 0; const E = []; for (let i = 0; i < n; i++) { const a = P[i], b = P[i + 1], [ex, ey] = field2(Q, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2), fl = ex * (b[1] - a[1]) - ey * (b[0] - a[0]); s += fl; E.push(fl / (hypot(b[0] - a[0], b[1] - a[1]) || 1)); } for (const [x, y, q] of Q) { let w = 0; for (let i = 0; i < n; i++) { const a = P[i], b = P[i + 1]; if (a[1] > y !== b[1] > y && x < ((b[0] - a[0]) * (y - a[1])) / (b[1] - a[1]) + a[0]) w = !w; } if (w) inside += q; } return { s, inside, E, P }; }
export const setup = (k) => { const L = new Lap(NX, NY), box = (i0, i1, j0, j1, v) => { for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) L.fix(i, j, v); }; if (k === 'p') { box(18, 78, 50, 52, 1); box(18, 78, 20, 22, -1); } else if (k === 's') { box(0, 96, 2, 4, -1); for (let j = 34; j < 73; j++) { const w = floor((j - 34) / 14); box(48 - w, 48 + w, j, j, 1); } } else if (k === 'c') { box(3, 5, 4, 68, 1); box(91, 93, 4, 68, -1); for (let i = 36; i <= 60; i++) { L.fix(i, 24, 0); L.fix(i, 48, 0); } for (let j = 24; j <= 48; j++) { L.fix(36, j, 0); L.fix(60, j, 0); } } else if (k === 'q') for (const [x, y, v] of [[28, 18, 1], [68, 54, 1], [68, 18, -1], [28, 54, -1]]) for (let j = -8; j <= 8; j++) for (let i = -8; i <= 8; i++) if (i * i + j * j < 70) L.fix(x + i, y + j, v); return L; };
export default [
{ id: 'gauss', t: '가우스 법칙', en: 'Gauss law', lv: 3, ib: [],
  s: '전하를 둘러싼 닫힌 곡면을 옮기고 모양을 바꾸어도, 곡면을 뚫고 나가는 전기장의 총량은 안에 있는 전하로만 정해지는지 확인한다.',
  sim: { still: true, ar: [1.12, 0.54], p: { k: ['곡면의 모양', { c: '원', s: '정사각형', b: '울퉁불퉁한 곡선' }, 'c'], r: ['곡면의 크기', '', 0.3, 1.5, 0.05, 0.75] }, hint: '전하나 곡면을 끌어 옮긴다.', acts: { '전하 다시 놓기': (s) => { s.Q = [[-0.85, 0.25, 2], [0.75, 0.55, -1], [0.35, -0.75, 1]]; s.c = [-0.7, 0.1]; } },
    init: () => ({ Q: [[-0.85, 0.25, 2], [0.75, 0.55, -1], [0.35, -0.75, 1]], c: [-0.7, 0.1] }),
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.66, 0.34], 14) : g.cols(g.R, [0.62, 0.38], 26), V = g.view(A, [-1.9, 1.9], [-1.4, 1.4]), G = gaussFlux(s.Q, s.c, p.r, p.k), st = g.nar ? 24 : 30; s.V = V; s.G = G; g.clip(A, () => { for (let x = A.x + st / 2; x < A.x + A.w; x += st) for (let y = A.y + st / 2; y < A.y + A.h; y += st) { const [a, b] = field2(s.Q, V.ix(x), V.iy(y)), m = hypot(a, b) || 1, L = st * 0.42; g.al(clamp(0.18 + m * 0.9, 0.18, 0.85), () => g.ar(x - (a / m) * L, y + (b / m) * L, x + (a / m) * L, y - (b / m) * L, 'sub', 1.3)); }
        g.pl(G.P.map((q) => [V.X(q[0]), V.Y(q[1])]), 's4', 2.8, { fill: 's4/12', close: true }); const n = G.E.length, W = 90; for (let i = 0; i < W; i++) { const j = floor((i * n) / W), a = G.P[j], b = G.P[j + 1], d = hypot(b[0] - a[0], b[1] - a[1]) || 1, nx = (b[1] - a[1]) / d, ny = -(b[0] - a[0]) / d, e = clamp(G.E[j] * 0.62, -0.42, 0.42); g.ln(V.X(a[0]), V.Y(a[1]), V.X(a[0] + nx * abs(e) * Math.sign(e)), V.Y(a[1] + ny * abs(e) * Math.sign(e)), e > 0 ? 's1' : 's8', 2.4); } for (const [x, y, q] of s.Q) { g.ci(V.X(x), V.Y(y), 11 + 2 * abs(q), q > 0 ? 's8' : 's1', 'stage', 2); g.tx((q > 0 ? '+' : '−') + abs(q), V.X(x), V.Y(y), 'stage', 13, 'center', 'middle', 700); } }); g.leg([['나가는 쪽', 's1'], ['들어오는 쪽', 's8']], A.x, A.y + 8);
      const m = max(1, ...G.E.map(abs)) * 1.1, mm = min(m, 3), U = g.plot(B, { x: [0, 100], y: [-mm, mm], xl: '곡면을 따라 간 위치 (%)', yl: '곡면에 수직인 전기장' }), E = (x) => G.E[min(G.E.length - 1, floor((x / 100) * G.E.length))]; U.area((x) => max(0, E(x)), 's1/45'); U.area((x) => min(0, E(x)), 's8/45'); U.fn(E, 'ink', 1.6);
    },
    drag(s, p, x, y, ph) { const V = s.V; if (!V) return false; const X = V.ix(x), Y = V.iy(y); if (ph === 0) { s.g = s.Q.findIndex((q) => hypot(V.X(q[0]) - x, V.Y(q[1]) - y) < 24); if (s.g < 0) { if (hypot(X - s.c[0], Y - s.c[1]) > p.r * 1.3) return false; s.o = [X - s.c[0], Y - s.c[1]]; } } if (s.g >= 0) { s.Q[s.g][0] = clamp(X, -1.75, 1.75); s.Q[s.g][1] = clamp(Y, -1.25, 1.25); } else s.c = [clamp(X - s.o[0], -1.8, 1.8), clamp(Y - s.o[1], -1.3, 1.3)]; },
    read(s, p) { const G = s.G || gaussFlux(s.Q, s.c, p.r, p.k); return [['곡면을 지나는 총량(수치 적분)', fx(G.s, 3)], ['안에 있는 전하의 합 ÷ ε₀', fx(G.inside, 0)], ['안에 있는 전하의 수', String(s.Q.filter((q) => gaussFlux([q], s.c, p.r, p.k, 360).inside).length) + '개']]; } },
  q: [['전하를 곡면 안에서 가장자리 쪽으로 옮기면 총량은 변하는가?', '변하지 않는다. 가까운 쪽의 전기장은 세지고 먼 쪽은 약해지지만 합은 같다. 전하가 곡면을 넘어가는 순간에만 바뀐다.'], ['곡면 안에 전하가 없으면 곡면 위의 전기장도 0인가?', '0이 아닐 수 있다. 바깥 전하의 전기장이 한쪽으로 들어와 다른 쪽으로 나가므로 합만 0이다. 총량이 0이라는 사실과 전기장이 0이라는 것은 다르다.']],
  x: R`## 직관
물이 솟는 샘을 그물로 둘러싸면, 그물의 크기나 모양과 관계없이 그물을 빠져나가는 물의 양은 샘에서 솟는 양과 같다. 그물 밖의 샘에서 온 물은 들어온 만큼 나간다. 전하는 전기장의 샘이다.
## 전기 선속
곡면의 작은 조각 $d\mathbf A$(크기는 넓이, 방향은 바깥쪽 수직)를 지나는 전기장의 양을 더한다.
$$\Phi_E=\oint\mathbf E\cdot d\mathbf A=\frac{Q_{\text{안}}}{\varepsilon_0}$$
## 왜 성립하는가
점전하 하나를 중심으로 한 구면에서는
$$\Phi_E=\frac{1}{4\pi\varepsilon_0}\frac q{r^2}\cdot4\pi r^2=\frac q{\varepsilon_0}$$
로 $r$이 사라진다. 전기장이 정확히 거리의 제곱에 반비례하고 구의 넓이가 거리의 제곱에 비례하기 때문이다. 임의의 곡면에서는 조각마다 $\mathbf E\cdot d\mathbf A=\dfrac{q}{4\pi\varepsilon_0}d\Omega$이고, 입체각의 합이 안에서는 $4\pi$, 밖에서는 $0$이다. 여러 전하는 중첩의 원리로 더한다.
## 미분 형태
부피를 0으로 줄이면 발산 정리에 의해
$$\nabla\cdot\mathbf E=\frac\rho{\varepsilon_0}$$
가 된다. 맥스웰 방정식의 첫째 식이다.
## 대칭이 있을 때
전기장의 크기가 곡면에서 일정하면 적분이 곱셈이 된다.
- 균일하게 대전된 구의 바깥: $E=\dfrac{Q}{4\pi\varepsilon_0r^2}$
- 긴 직선 전하: $E=\dfrac{\lambda}{2\pi\varepsilon_0r}$
- 넓은 평면 전하: $E=\dfrac{\sigma}{2\varepsilon_0}$

## 도체
정전기 상태의 도체 안에서는 $\mathbf E=0$이므로, 도체 속에 그린 어떤 곡면도 안의 전하 합이 0이다. 남는 전하는 모두 표면에 있다.`,
  lim: '화면은 종이에 수직인 긴 직선 전하들의 단면으로, 전기장이 거리에 반비례한다. 이때의 총량은 길이 1 m마다의 값이다. 대칭이 없으면 법칙은 여전히 옳지만 이것만으로 전기장을 구할 수는 없다.', next: ['laplace', 'fdtd'],
  terms: [['전기 선속', 'electric flux', '곡면을 수직으로 지나는 전기장을 넓이에 대해 더한 양.'], ['가우스 법칙', 'Gauss law', '닫힌 곡면을 지나는 전기 선속이 안의 전하를 ε₀로 나눈 값이라는 법칙.'], ['발산 정리', 'divergence theorem', '닫힌 곡면의 선속이 안쪽 부피에서 발산을 적분한 것과 같다는 정리.'], ['입체각', 'solid angle', '한 점에서 본 넓이의 크기. 전체 방향은 4π다.']],
  how: '곡면을 1440조각으로 나누어 전기장의 수직 성분을 더한다. ε₀와 전하의 단위를 1로 두었다. 전하가 곡면에 거의 닿으면 수치 적분의 오차가 커진다.' },

{ id: 'laplace', t: '라플라스 방정식과 경계 조건', en: 'Laplace equation', lv: 3, ib: [],
  s: '전극을 직접 그리고 그 사이의 전위를 풀어, 뾰족한 곳에 전기장이 모이고 금속 상자 안은 차폐되는 이유를 확인한다.',
  sim: { ar: [0.86, 0.56], re: ['k'], p: { k: ['전극의 배치', { s: '뾰족한 침', p: '평행판', c: '차폐 상자', q: '사중극', e: '빈 화면' }, 's'], b: ['그리기 도구', { p: '(+) 전극', z: '0 V 전극', n: '(−) 전극', x: '지우개' }, 'z'] }, hint: '화면을 문질러 전극을 그린다.', init: (p) => ({ L: setup(p.k), F: new Float32Array(NX * NY), n: 0, res: 1 }),
    step(s) { if (s.res < 2e-6) return; for (let i = 0; i < 10; i++) s.res = s.L.sweep(); s.n += 10; },
    E(L, i, j) { const { v, nx, ny } = L, p = j * nx + i, a = i < nx - 1 ? v[p + 1] : v[p - 1], b = i ? v[p - 1] : v[p + 1], c = j < ny - 1 ? v[p + nx] : v[p - nx], d = j ? v[p - nx] : v[p + nx]; return [(b - a) / 2, (d - c) / 2]; },
    draw(g, s, p) {
      const L = s.L, A = g.R, k = min(A.w / NX, A.h / NY), r = { x: A.x + (A.w - k * NX) / 2, y: A.y + (A.h - k * NY) / 2, w: k * NX, h: k * NY }, v = L.v, X = (i) => r.x + (i + 0.5) * k, Y = (j) => r.y + r.h - (j + 0.5) * k; s.r = r; s.kk = k; for (let i = 0; i < v.length; i++) s.F[i] = v[i]; g.field(s.F, NX, NY, r, { map: 'div', lo: -1.05, hi: 1.05 }); const c = g.c; g.ln(-9, -9, -8, -8, 'ink', 1);
      let mE = 0, mi = 0, mj = 0; g.al(0.55, () => { c.beginPath(); for (let j = 0; j < NY - 1; j++) for (let i = 0; i < NX - 1; i++) { const q = j * NX + i, a = v[q], b = v[q + 1], d = v[q + NX + 1], e = v[q + NX], lo = min(a, b, d, e), hi = max(a, b, d, e); if (hi - lo > 0.6) continue; for (let m = ceil(lo * 10 - 1e-9); m <= hi * 10; m++) { const t = m / 10, P = []; if (a > t !== b > t) P.push([i + (t - a) / (b - a), j]); if (b > t !== d > t) P.push([i + 1, j + (t - b) / (d - b)]); if (e > t !== d > t) P.push([i + (t - e) / (d - e), j + 1]); if (a > t !== e > t) P.push([i, j + (t - a) / (e - a)]); if (P.length >= 2) { c.moveTo(X(P[0][0]), Y(P[0][1])); c.lineTo(X(P[1][0]), Y(P[1][1])); } } } c.stroke(); }); for (let j = 0; j < NY; j++) for (let i = 0; i < NX; i++) if (L.f[j * NX + i]) { const t = v[j * NX + i]; g.re(X(i - 0.5), Y(j + 0.5), k + 0.6, k + 0.6, t > 0.3 ? 's8' : t < -0.3 ? 's1' : 'sub'); }
      const st = 7; for (let j = 4; j < NY; j += st) for (let i = 4; i < NX; i += st) { const q = j * NX + i; if (L.f[q]) continue; const [a, b] = this.E(L, i, j), m = hypot(a, b); if (m < 2e-4) continue; const l = clamp(4 + 26 * sqrt(m), 5, st * k * 0.9); g.ar(X(i) - ((a / m) * l) / 2, Y(j) + ((b / m) * l) / 2, X(i) + ((a / m) * l) / 2, Y(j) - ((b / m) * l) / 2, 's4', 1.8); } for (let j = 1; j < NY - 1; j++) for (let i = 1; i < NX - 1; i++) { if (L.f[j * NX + i]) continue; const [a, b] = this.E(L, i, j), m = hypot(a, b); if (m > mE) { mE = m; mi = i; mj = j; } } s.mE = mE; if (mE > 0) g.ci(X(mi), Y(mj), 9, null, 's4', 2.4); g.re(r.x, r.y, r.w, r.h, null, 'line', 1.2);
    },
    drag(s, p, x, y, ph) { const r = s.r; if (!r || (ph === 0 && (x < r.x || x > r.x + r.w || y < r.y || y > r.y + r.h))) return false; const i = floor((x - r.x) / s.kk), j = NY - 1 - floor((y - r.y) / s.kk), v = { p: 1, z: 0, n: -1, x: null }[p.b], a = s.pt && ph ? s.pt : [i, j], n = max(1, abs(i - a[0]), abs(j - a[1])), w = v === null ? 2 : 1; for (let t = 0; t <= n; t++) { const I = round(a[0] + ((i - a[0]) * t) / n), J = round(a[1] + ((j - a[1]) * t) / n); for (let q = -w; q <= w; q++) for (let u = -w; u <= w; u++) s.L.fix(I + u, J + q, v); } s.pt = [i, j]; s.res = 1; },
    read(s, p) { return [['가장 센 전기장(원 표시)', fx((s.mE || 0) * 1000, 0) + ' (임의 단위)'], ['되풀이한 횟수', String(s.n)], ['남은 오차', s.res < 2e-6 ? '충분히 작음' : sig(s.res, 1)]]; } },
  q: [['피뢰침은 왜 뾰족하게 만드는가?', '뾰족한 끝에서는 등전위선이 빽빽해져 전기장이 세지기 때문이다. 공기가 그곳에서 먼저 이온화되어 번개가 지나갈 길을 만든다.'], ['접지한 금속 상자 안에 전극이 없으면 안쪽의 전위는 얼마인가?', '어디서나 0이다. 상자의 벽이 모두 0이고, 라플라스 방정식의 해는 경계보다 크거나 작은 값을 안쪽에서 가질 수 없기 때문이다. 바깥의 전기장이 아무리 세도 안은 차폐된다.']],
  x: R`## 직관
철사 틀에 비누막을 씌우면 막은 틀의 모양에 맞추어 가장 매끄러운 곡면이 된다. 전하가 없는 공간의 전위도 똑같이, 전극에서 정해진 값을 가장 매끄럽게 잇는 모양이 된다.
## 방정식
$\mathbf E=-\nabla V$와 가우스 법칙 $\nabla\cdot\mathbf E=\rho/\varepsilon_0$을 합치면 푸아송 방정식이 되고, 전하가 없는 곳에서는 라플라스 방정식이 된다.
$$\nabla^2V=\frac{\partial^2V}{\partial x^2}+\frac{\partial^2V}{\partial y^2}=0$$
## 평균값 성질
격자에서 이차 미분을 차이로 바꾸면
$$V_{i,j}=\tfrac14\left(V_{i+1,j}+V_{i-1,j}+V_{i,j+1}+V_{i,j-1}\right)$$
이다. 각 점의 값이 이웃의 평균이라는 뜻이다. 화면은 이 평균을 계속 되풀이해 해를 찾는다. 평균은 가장 큰 값보다 클 수 없으므로 최댓값과 최솟값은 항상 경계에 있다.
## 유일성
같은 경계 조건을 만족하는 해가 둘이라면 그 차이도 라플라스 방정식을 따르고 경계에서 0이므로 안쪽에서도 0이다. 해는 하나뿐이다. 그래서 어떤 방법으로든 조건에 맞는 해를 찾으면 그것이 답이다(영상 전하법의 근거).
## 뾰족한 끝
2차원에서 안쪽 각이 $\beta$인 도체 모서리 근처의 전기장은 $E\sim r^{\pi/(2\pi-\beta)-1}$이다. 칼날처럼 $\beta\to0$이면 $r^{-1/2}$로 발산한다.
## 같은 방정식
정상 상태의 온도, 비회전 흐름의 속도 퍼텐셜, 진공의 중력 퍼텐셜, [[dla|확산 제한 성장]]의 확률이 모두 이 방정식을 따른다.`,
  lim: '종이에 수직으로 긴 전극의 2차원 단면이다. 화면의 가장자리는 전기장이 빠져나가지 않는 경계로 두었으므로 실제의 무한한 공간과 다르다. 침 끝의 전기장은 격자의 크기 때문에 실제보다 작게 나온다.', next: ['dla', 'fdtd'],
  terms: [['라플라스 방정식', 'Laplace equation', '전하가 없는 공간의 전위처럼, 각 점의 값이 주위의 평균인 함수가 따르는 방정식.'], ['경계 조건', 'boundary condition', '영역의 가장자리에서 정해진 값이나 기울기. 해를 하나로 정한다.'], ['등전위선', 'equipotential line', '전위가 같은 점을 이은 선. 전기장과 항상 수직이다.'], ['정전기 차폐', 'electrostatic shielding', '도체로 둘러싸인 공간에 바깥의 전기장이 들어오지 못하는 현상.']],
  how: '97×73 격자에서 연속 과완화법(SOR)으로 되풀이해 푼다. 등전위선의 간격은 0.1이며 (+) 전극은 +1, (−) 전극은 −1이다. 노란 화살표는 전기장의 방향이고 길이는 세기의 제곱근에 비례한다.' },

{ id: 'josephson', t: '조셉슨 접합과 샤피로 계단', en: 'Josephson junction', lv: 4, ib: [],
  s: '두 초전도체 사이의 위상 차이를 기울어진 빨래판 위의 입자로 바꾸어 보고, 전압이 정확한 계단으로 고정되는 이유를 찾는다.',
  sim: { ar: [1.3, 0.58], p: { i: ['직류 전류 I/I_c', '', 0, 2.5, 0.01, 0.8], a: ['교류의 진폭 I_{ac}/I_c', '', 0, 3, 0.05, 0], w: ['교류의 진동수 Ω', '', 0.2, 2, 0.05, 0.7, { if: (p) => p.a > 0 }], b: ['감쇠의 세기 β_c', '', -1, 1.5, 0.1, -0.5, { fmt: (v) => sig(10 ** v, 2) }] }, pre: [['전압 없는 전류', { i: 0.8, a: 0, b: -0.5 }], ['저항 상태', { i: 1.3, a: 0, b: -0.5 }], ['샤피로 계단', { i: 1.1, a: 1.5, w: 0.7, b: -0.5 }], ['이력 현상', { i: 0.7, a: 0, b: 1.2 }]],
    init: (p) => ({ y: [Math.asin(min(1, p.i * 0.9)), 0], T: 0, S: null, f0: 0, T0: 0 }), clr(s) { s.S = { up: [], dn: [], k: 0, y: [0, 0] }; }, on(s, p, k) { if (k !== 'i') this.clr(s); s.f0 = s.y[0]; s.T0 = s.T; s.wd = 0; },
    step(s, p, dt) { const b = 10 ** p.b, F = jj(b, p.i, p.a, p.w), D = dt * 5, n = max(4, ceil(D / min(0.03, b * 0.3))); for (let i = 0; i < n; i++) { s.y = rk4(s.y, F, D / n, s.T); s.T += D / n; } let dT = s.T - s.T0; if (!s.wd && dT > 14) { s.wd = 1; s.f0 = s.y[0]; s.T0 = s.T; dT = 0; } if (s.wd || !s.vm) s.vm = dT > 6 ? max(0, (s.y[0] - s.f0) / dT) : 0; if (!s.S) this.clr(s); const Q = s.S, M = 126; for (let q = 0; q < 2 && Q.k < 2 * M; q++) { const up = Q.k < M, i = (up ? Q.k : 2 * M - 1 - Q.k) * 0.02, [V, y] = jjV(b, i, p.a, p.w, Q.y, 40, b > 1 ? 160 : 110); Q.y = y; (up ? Q.up : Q.dn).push([i, max(0, V)]); Q.k++; } },
    draw(g, s, p) {
      const [A, B] = g.nar ? g.rows(g.R, [0.44, 0.56], 16) : g.cols(g.R, [0.46, 0.54], 28), f = s.y[0], c = f, V = g.view({ x: A.x, y: A.y + 18, w: A.w, h: A.h - 22 }, [c - 2.3 * TAU, c + 2.3 * TAU], [-p.i * 9 - 3.2, p.i * 9 + 3.2], false), U = (x) => -cos(x) - p.i * (x - c); g.tx('위상 차이 φ의 퍼텐셜(기울어진 빨래판)', A.x, A.y + 6, 'sub', 11.5); g.clip(A, () => { V.fn(U, 's1', 2.8); g.ci(V.X(f), V.Y(U(f)) - 8, 8, 's2', 'stage', 2); const v = s.y[1]; if (abs(v) > 0.02) g.ar(V.X(f) + 10, V.Y(U(f)) - 20, V.X(f) + 10 + clamp(v * 22, -60, 60), V.Y(U(f)) - 20, 's2', 3); });
      const W = g.plot(B, { x: [0, 2.5], y: [0, 2.5], xl: '직류 전류 I/I_c', yl: '평균 전압 V/(I_cR)' }); if (p.a > 0) for (let n = 1; n * p.w < 2.45; n++) W.hl(n * p.w, 'sub/70', n < 4 ? `${n}·hf/2e` : null, [3, 4], 'left'); if (s.S) { W.cv(s.S.up, 's1', 2.6); if (10 ** p.b > 1) W.cv(s.S.dn, 's3', 2.2, [6, 4]); } W.fn((i) => i, 'sub/60', 1.2, [2, 4]); W.dot(p.i, clamp(s.vm || 0, 0, 2.5), 's2', 6); g.leg([['전류를 올릴 때', 's1'], ...(10 ** p.b > 1 ? [['내릴 때', 's3', true]] : [])], W.b.x + W.b.w, W.b.y - 11, 'right');
    },
    read(s, p) { const n = p.a > 0 ? s.vm / p.w : NaN; return [['평균 전압', fx(s.vm || 0, 3) + ' I_cR'], ['상태', (s.vm || 0) < 0.01 ? '전압 없음(초전류)' : '전압이 생김'], ...(p.a > 0 ? [['계단의 번호 V/(hf/2e)', fx(n, 3)]] : [['진동수와 전압의 비', '483.6 MHz/µV']]), ['계산한 곡선', s.S ? `${fx((s.S.k / 252) * 100, 0)}%` : '0%']]; } },
  q: [['전압을 걸지 않았는데도 얇은 절연막을 사이에 두고 전류가 흐를 수 있는가?', '초전도체 사이에서는 가능하다. 쿠퍼쌍이 터널링하며, 전류는 두 초전도체의 위상 차이로 정해진다. 최대값 $I_c$까지는 전압이 생기지 않는다.'], ['교류를 함께 걸면 전압이 왜 계단처럼 고정되는가?', '교류의 한 주기마다 위상이 정확히 $2\\pi$의 정수배씩 미끄러지는 상태가 안정하기 때문이다. 전압은 $n\\frac{hf}{2e}$로 진동수와 기본 상수만으로 정해져 전압의 표준으로 쓰인다.']],
  x: R`## 직관
초전도체 안의 모든 쿠퍼쌍은 하나의 파동함수를 이루며 하나의 위상을 갖는다. 두 초전도체를 얇은 절연막으로 약하게 이으면, 두 위상의 차이가 전류를 흐르게 하는 하나의 변수가 된다.
## 조셉슨 관계
약하게 이어진 두 파동함수의 슈뢰딩거 방정식에서 다음을 얻는다.
$$I=I_c\sin\varphi$$
$$\frac{d\varphi}{dt}=\frac{2eV}\hbar$$
첫째 식은 전압 없이도 전류가 흐른다는 것, 둘째 식은 일정한 전압을 걸면 전류가 진동수 $2eV/h$로 진동한다는 것을 뜻한다. 1 µV가 483.6 MHz에 해당한다.
## 빨래판 모형
접합의 저항 $R$과 전기 용량 $C$를 함께 넣고 시간을 $\hbar/2eI_cR$로 나누면
$$\beta_c\ddot\varphi+\dot\varphi+\sin\varphi=\frac{I}{I_c}+\frac{I_{ac}}{I_c}\sin\Omega\tau$$
이다. 이는 퍼텐셜 $U=-\cos\varphi-\frac I{I_c}\varphi$ 위를 마찰을 받으며 움직이는 입자의 식이다. 전류는 기울기, 전압은 입자의 속도에 해당한다.
- $I<I_c$: 입자가 골에 머문다. 전압이 없다.
- $I>I_c$: 골이 사라져 미끄러진다. $\beta_c\ll1$이면 $V=R\sqrt{I^2-I_c^2}$이다.
- $\beta_c>1$: 관성 때문에 한 번 미끄러지면 $I_c$ 아래에서도 멈추지 않아 이력 현상이 생긴다.

## 샤피로 계단
교류와 미끄러짐이 박자를 맞추면(위상 고정)
$$V_n=n\frac{hf}{2e}$$
에서 전류가 변해도 전압이 변하지 않는다. $\beta_c\ll1$에서 계단의 폭은 베셀 함수 모양으로 교류의 세기에 따라 커졌다 작아진다.
## 쓰임새
- 전압의 표준: 수천 개의 접합을 직렬로 이어 10 V를 만든다.
- SQUID: 접합 두 개로 고리를 만들어 $h/2e$보다 훨씬 작은 자기 선속을 측정한다.
- 초전도 큐비트: 접합은 비선형 유도기 역할을 해 두 준위만 골라 쓸 수 있게 한다.`,
  lim: '위상을 고전적인 변수로 다루었다. 접합이 매우 작고 차가우면 위상 자체가 양자화되어 골 사이를 터널링한다. 이 거시적 양자 터널링을 보인 실험이 초전도 큐비트의 바탕이 되었다. 열 잡음도 넣지 않았으므로 실제 곡선의 모서리는 더 둥글다.', next: ['ginzburg-landau', 'bloch'],
  terms: [['조셉슨 접합', 'Josephson junction', '두 초전도체를 얇은 절연막이나 좁은 통로로 약하게 이은 구조.'], ['임계 전류', 'critical current', '전압 없이 흐를 수 있는 최대 전류.'], ['샤피로 계단', 'Shapiro steps', '교류를 걸었을 때 전압이 hf/2e의 정수배로 고정되는 현상.'], ['위상 고정', 'phase locking', '진동자가 외부 진동의 정수비에 맞추어 움직이는 상태.']],
  how: '운동 방정식을 4차 룽게–쿠타법으로 적분한다. 곡선은 전류를 0에서 2.5까지 올렸다가 내리며 각 전류에서 오래 평균한 값으로, 매개변수를 바꾸면 처음부터 다시 그린다. 주황색 점은 지금 상태의 평균 전압이다.' },
];

import { PI, TAU, DEG, sin, cos, tan, atan, asin, sqrt, abs, hypot, min, max, clamp, range, lin, fx, sig, mod, exp, floor, round, log, log10, rk4, RNG, cam, random, sum, atan2, sign } from '../core/util.js';
const R = String.raw;
const EL = ['', '수소 H', '헬륨 He', '리튬 Li', '베릴륨 Be', '붕소 B', '탄소 C', '질소 N', '산소 O', '플루오린 F', '네온 Ne', '나트륨 Na', '마그네슘 Mg', '알루미늄 Al', '규소 Si', '인 P', '황 S', '염소 Cl', '아르곤 Ar', '칼륨 K', '칼슘 Ca'];
const ST = [, [1, 2], [3, 4], [6, 7], [9], [10, 11], [12, 13], [14, 15], [16, 17, 18], [19], [20, 21, 22], [23], [24, 25, 26], [27], [28, 29, 30], [31], [32, 33, 34, 36], [35, 37], [36, 38, 40], [39, 41], [40, 42, 43, 44, 46]];
export const ruth = (Z, E, b) => { const k = 1.43996 * 2 * Z; return { D: k / E, th: 2 * atan(k / (2 * E * max(b, 1e-9))), rm: (k / (2 * E)) * (1 + sqrt(1 + ((2 * E * b) / k) ** 2)), k }; };
export const alphaPath = (Z, E, b) => { const k = 1.43996 * 2 * Z, m = 3727.379, v = sqrt((2 * E) / m), far = 6000; let y = [-far, b, v, 0]; const P = []; for (let i = 0; i < 4000; i++) { const r = hypot(y[0], y[1]); if (r < 235) P.push([y[0], y[1]]); if (r > far && y[0] * y[2] + y[1] * y[3] > 0) break; const h = (r > 235 ? 0.03 * r : min(0.9, 0.02 * r)) / v; y = rk4(y, (q) => { const c = k / m / hypot(q[0], q[1]) ** 3; return [q[2], q[3], c * q[0], c * q[1]]; }, h); } return { P, th: atan2(y[3], y[2]) }; };
export const semf = (Z, A) => { const N = A - Z, v = 15.75 * A, s = -17.8 * A ** (2 / 3), c = (-0.711 * Z * (Z - 1)) / A ** (1 / 3), a = (-23.7 * (N - Z) ** 2) / A, p = A % 2 ? 0 : (Z % 2 ? -1 : 1) * (11.18 / sqrt(A)); return { B: v + s + c + a + p, v, s, c, a, p }; };
export const bestZ = (A) => { let b = -1e9, z = 1; for (let Z = max(1, floor(A * 0.35)); Z <= A * 0.56 + 1; Z++) { const q = semf(Z, A).B; if (q > b) { b = q; z = Z; } } return z; };
export const REAC = { pp: ['p + p', 1, 1, 0.50364, 1, 1], dt: ['D + T', 1, 1, 1.2078, 2, 3], aa: ['⁴He + ⁴He', 2, 2, 2.0013, 4, 4], cp: ['¹²C + p', 6, 1, 0.9298, 12, 1] };
export const gam = (r, T) => { const [, z1, z2, mu, a1, a2] = REAC[r], kT = 0.0861733 * T, EG = (PI * z1 * z2 * 0.0072973526) ** 2 * 2 * mu * 931494.1, E0 = ((EG * kT * kT) / 4) ** (1 / 3); return { kT, EG, E0, dE: 4 * sqrt((E0 * kT) / 3), tau: (3 * E0) / kT, n: (3 * E0) / kT / 3 - 2 / 3, Ec: (1439.96 * z1 * z2) / (1.2 * (cbrt(a1) + cbrt(a2))) }; };
const cbrt = Math.cbrt;
const STAR = [['태양', 5772, 1, 1, 1], ['시리우스 A', 9900, 25, -1, 1], ['시리우스 B', 25000, 0.056, 1, 1], ['베가', 9600, 40, 1, -1], ['베텔게우스', 3600, 1.1e5, 0, 1], ['리겔', 12100, 1.2e5, 1, 1], ['알데바란', 3900, 440, 1, -0.6], ['아르크투루스', 4290, 170, 1, 1], ['프로키온 A', 6530, 6.9, 1, -1], ['프록시마', 2990, 0.0016, -1, 1], ['바너드별', 3200, 0.0035, -1, -1], ['에리다누스자리 40 B', 16500, 0.013, 1, 1]];
export const msL = (M) => (M < 0.43 ? 0.23 * M ** 2.3 : M < 2 ? M ** 4 : 1.4 * M ** 3.5), msR = (M) => (M < 1 ? M ** 0.8 : M ** 0.57);
export const osc = (a, x, d) => { const t12 = 33.4 * DEG, t23 = 49 * DEG, t13 = 8.6 * DEG, s12 = sin(t12), c12 = cos(t12), s23 = sin(t23), c23 = cos(t23), s13 = sin(t13), c13 = cos(t13), C = cos(d), S = sin(d), U = [[[c12 * c13, 0], [s12 * c13, 0], [s13 * C, -s13 * S]], [[-s12 * c23 - c12 * s23 * s13 * C, -c12 * s23 * s13 * S], [c12 * c23 - s12 * s23 * s13 * C, -s12 * s23 * s13 * S], [s23 * c13, 0]], [[s12 * s23 - c12 * c23 * s13 * C, -c12 * c23 * s13 * S], [-c12 * s23 - s12 * c23 * s13 * C, -s12 * c23 * s13 * S], [c23 * c13, 0]]], ph = [0, 7.4e-5, 2.5e-3].map((m) => -2.534 * m * x); return [0, 1, 2].map((b) => { let r = 0, i = 0; for (let k = 0; k < 3; k++) { const [p, q] = U[a][k], [u, v] = U[b][k], A = p * u + q * v, B = p * v - q * u, c = cos(ph[k]), s = sin(ph[k]); r += A * c - B * s; i += A * s + B * c; } return r * r + i * i; }); };
export class Reactor { constructor(c) { this.g = new RNG(31); this.n = []; this.c = c; this.born = 0; this.lost = 0; this.H = []; this.t = 0; this.fl = []; for (let i = 0; i < 60; i++) this.add(this.g.u() * 1.6, this.g.u(), false); } add(x, y, f) { const a = this.g.u() * TAU; this.n.push({ x, y, a, f, l: 0.05 + 0.09 * this.g.u() }); } fuel(x) { return abs(mod(x, 0.4) - 0.1) < 0.045; } rod(x, y) { return abs(mod(x, 0.4) - 0.3) < 0.026 && y > 1 - this.c; } step(dt) { const g = this.g, out = []; if (g.u() < dt * 3) this.add(g.u() * 1.6, g.u(), true); const m = this.n.length; for (let i = 0; i < m; i++) { const q = this.n[i], v = q.f ? 0.95 : 0.42; q.x += v * cos(q.a) * dt; q.y += v * sin(q.a) * dt; q.l -= v * dt; if (q.x < 0 || q.x > 1.6 || q.y < 0 || q.y > 1) { if (g.u() < 0.72) { q.x = clamp(q.x, 0.001, 1.599); q.y = clamp(q.y, 0.001, 0.999); q.a = g.u() * TAU; } else { this.lost++; continue; } } if (this.rod(q.x, q.y) && g.u() < (q.f ? 9 : 60) * dt) { this.lost++; continue; } if (!q.f && this.fuel(q.x)) { if (g.u() < 5.2 * dt) { this.lost++; const k = g.u() < 0.43 ? 3 : 2; this.born += k; for (let j = 0; j < k; j++) this.add(q.x, q.y, true); this.fl.push([q.x, q.y, this.t]); continue; } if (g.u() < 1.5 * dt) { this.lost++; continue; } } if (!q.f && g.u() < 0.31 * dt) { this.lost++; continue; } if (q.l <= 0) { q.a = g.u() * TAU; q.l = 0.04 + 0.08 * g.u(); if (q.f && g.u() < 0.35) q.f = false; } out.push(q); } this.n = out.concat(this.n.slice(m)); this.t += dt; this.fl = this.fl.filter((f) => this.t - f[2] < 0.25); const w = exp(-dt / 2.2); this.born *= w; this.lost *= w; } get k() { return this.lost > 1 ? this.born / this.lost : 0; } }
export default [
{ id: 'atom-builder', t: '원자의 구조', en: 'structure of the atom', lv: 1, ib: ['E.1', 'E.3'],
  s: '양성자, 중성자, 전자의 수를 하나씩 바꾸며 원소의 종류, 질량, 전하가 각각 무엇으로 정해지는지 찾는다.',
  sim: { ar: [0.94, 0.54], p: { p: ['양성자', '개', 1, 20, 1, 6], n: ['중성자', '개', 0, 26, 1, 6], e: ['전자', '개', 0, 20, 1, 6] }, pre: [['탄소-14', { p: 6, n: 8, e: 6 }], ['나트륨 이온 Na⁺', { p: 11, n: 12, e: 10 }], ['중수소', { p: 1, n: 1, e: 1 }]],
    init: () => ({}), step() {}, draw(g, s, p) { const r = g.R, cx = r.x + r.w / 2, cy = r.y + r.h / 2, S = min(r.w, r.h) / 2 - 8, A = p.p + p.n, z = min(9.5, (S * 0.3) / sqrt(A)), sh = [2, 8, 8, 2]; let e = p.e; sh.forEach((c, k) => { const rr = S * (0.46 + 0.18 * k), m = min(e, c); e -= m; if (m > 0 || k === 0) g.ci(cx, cy, rr, null, 'line', 1.3); for (let i = 0; i < m; i++) { const a = (TAU * i) / m + s.t * (0.9 - k * 0.17) + k; g.ci(cx + rr * cos(a), cy + rr * sin(a), 6.5, 's1', 'stage', 1.5); g.tx('−', cx + rr * cos(a), cy + rr * sin(a), '#fff', 11, 'center', 'middle', 700); } }); const L = []; let a = 0, b = 0; for (let i = 0; i < A; i++) { const want = (i + 1) * (p.p / A); if (a < want && a < p.p) { L.push(1); a++; } else if (b < p.n) { L.push(0); b++; } else { L.push(1); a++; } } for (let i = A - 1; i >= 0; i--) { const q = z * 1.1 * sqrt(i + (A > 1 ? 0.35 : 0)), t = i * 2.39996 + 0.4; g.ci(cx + q * cos(t), cy + q * sin(t), z, L[i] ? 's8' : 'sub', 'stage', 1.2); if (z > 6 && L[i]) g.tx('+', cx + q * cos(t), cy + q * sin(t), '#fff', z * 1.5, 'center', 'middle', 700); } g.leg([['양성자', 's8'], ['중성자', 'sub'], ['전자', 's1']], r.x, r.y + 6); const el = EL[p.p].split(' ')[1]; g.tx(`^{${A}}_{${p.p}}`, r.x + r.w - 34, r.y + r.h - 18, 'ink', 19, 'right', 'middle', 600); g.tx(el, r.x + r.w - 32, r.y + r.h - 18, 'ink', 24, 'left', 'middle', 700); },
    read(s, p) { const A = p.p + p.n, q = p.p - p.e, ok = ST[p.p].includes(A); return [['원소', EL[p.p]], ['질량수', String(A)], ['전체 전하', q === 0 ? '0 (중성 원자)' : `${abs(q)}${q > 0 ? '+' : '−'} (이온)`], ['원자핵', ok ? '안정한 동위원소' : A === 40 && p.p === 19 ? '방사성(수명이 매우 김)' : A === 48 && p.p === 20 ? '사실상 안정' : '불안정하거나 존재하지 않음', ok || (A === 40 && p.p === 19) || (A === 48 && p.p === 20) ? '' : 'warn']]; } },
  q: [['중성자의 수를 바꾸면 원소의 종류가 바뀌는가?', '바뀌지 않는다. 원소는 양성자의 수로만 정해진다. 중성자의 수가 다르면 질량이 다른 동위원소가 된다.'], ['가벼운 원소에서 안정한 핵은 양성자와 중성자의 비가 대략 얼마인가?', '약 1:1이다. 칼슘보다 무거워지면 양성자끼리의 전기적 반발을 줄이기 위해 중성자가 더 많아야 안정하다.']],
  x: R`## 직관
원자는 가운데의 아주 작고 무거운 원자핵과 그 둘레의 가벼운 전자로 이루어진다. 원자를 운동장만큼 키워도 원자핵은 모래알 정도다.
## 구성
- 양성자: 전하 +1, 원소의 종류를 정한다. 그 수가 원자 번호다.
- 중성자: 전하 0, 질량은 양성자와 거의 같다.
- 전자: 전하 −1, 질량은 양성자의 약 1/1836이다.
$$\text{질량수}=\text{양성자 수}+\text{중성자 수}$$
## 이온
전자를 잃으면 양이온, 얻으면 음이온이 된다. 화학 반응에서 바뀌는 것은 전자뿐이고 원자핵은 그대로다.
## 동위원소
양성자 수가 같고 중성자 수가 다른 원자다. 화학적 성질은 거의 같지만 질량과 원자핵의 안정성이 다르다. 탄소-12는 안정하고 탄소-14는 방사성이어서 유물의 나이를 재는 데 쓴다.`,
  lim: '전자가 정해진 껍질 위를 돈다는 그림은 전자의 수를 세기 위한 단순화이며 실제 모습이 아니다. 원자핵의 크기도 실제보다 수만 배 크게 그렸다. 원자핵이 작고 단단하다는 사실을 어떻게 알아냈는지는 다음 단계에서 다룬다.', next: ['rutherford', 'decay'],
  terms: [['원자 번호', 'atomic number', '원자핵의 양성자 수. 원소의 종류를 정한다.'], ['질량수', 'nucleon number', '양성자와 중성자의 수를 더한 값.'], ['동위원소', 'isotope', '양성자 수는 같고 중성자 수가 다른 원자.'], ['이온', 'ion', '전자를 잃거나 얻어 전하를 띤 원자.']],
  how: '전자를 2, 8, 8, 2개씩 채운다(원자 번호 20까지). 안정한 동위원소 목록은 자연에 존재하는 안정 핵종을 따랐다.' },

{ id: 'rutherford', t: '러더퍼드 산란', en: 'Rutherford scattering', lv: 2, ib: ['E.1'],
  s: '알파 입자를 금박에 쏘았을 때의 궤적을 두 원자 모형으로 비교해, 큰 각도의 산란이 왜 작은 원자핵의 증거인지 확인한다.',
  sim: { ar: [0.98, 0.58], re: true, p: { m: ['원자 모형', { r: '러더퍼드(작은 핵)', t: '톰슨(퍼진 양전하)' }, 'r'], b: ['충돌 변수 b', 'fm', 0, 120, 1, 12], E: ['알파 입자의 에너지', 'MeV', 2, 30, 0.5, 5], Z: ['표적', { 13: '알루미늄', 29: '구리', 79: '금' }, '79'] }, pre: [['정면에 가까움', { m: 'r', b: 1 }], ['멀리 지나감', { m: 'r', b: 90 }], ['고에너지', { m: 'r', E: 30, b: 2 }]], AN: { 13: 27, 29: 63.5, 79: 197 },
    init(p) { const Z = +p.Z, th = p.m === 't'; const L = (b) => (th ? { P: lin(-170, 230, 60).map((x) => [x, b]) } : alphaPath(Z, p.E, b)); return { F: [-105, -80, -58, -40, -26, -15, -7, 7, 15, 26, 40, 58, 80, 105].map(L), M: L(max(p.b, 0.01)), i: 0 }; }, step(s, p, dt, api) { s.i += dt * 95; if (s.i >= s.M.P.length) { s.i = 0; } },
    draw(g, s, p) { const V = g.view(g.R, [-150, 150], [-130, 130]), Z = +p.Z, Rn = 1.2 * cbrt(this.AN[p.Z]); if (p.m === 't') { g.re(0, 0, g.W, g.H, 's8/12'); const r = new RNG(3); for (let i = 0; i < 26; i++) g.ci(r.u() * g.W, r.u() * g.H, 3.5, 's1/70'); g.tx('원자 전체(반지름 약 13만 fm)의 극히 일부를 본 모습', g.W / 2, 16, 'ink', 12, 'center', 'middle', 400, true); } s.F.forEach((f) => V.cv(f.P, 'sub/60', 1.2)); if (p.m === 'r') { g.ci(V.X(0), V.Y(0), max(3, Rn * V.sx), 's8'); const q = ruth(Z, p.E, p.b); g.ln(V.X(-150), V.Y(0), V.X(0), V.Y(0), 'line', 1.2, [4, 4]); if (p.b * V.sx > 9) { g.ln(V.X(-120), V.Y(0), V.X(-120), V.Y(p.b), 'ink', 1.5); g.tx('b', V.X(-120) - 9, V.Y(p.b / 2), 'ink', 13, 'right', 'middle', 700); } g.ci(V.X(0), V.Y(0), q.D * V.sx, null, 's4', 1.2); g.tx('정면 충돌의 최근접 거리', V.X(0), V.Y(-q.D) + 13, 'ink', 11, 'center', 'middle', 400, true); } V.cv(s.M.P, 's2/45', 2); const k = floor(s.i); V.cv(s.M.P.slice(0, k + 1), 's2', 3); const z = s.M.P[min(k, s.M.P.length - 1)]; g.ci(V.X(z[0]), V.Y(z[1]), 6, 's2', 'stage', 2); },
    read(s, p) { const q = ruth(+p.Z, p.E, p.b), Rn = 1.2 * cbrt(this.AN[p.Z]); if (p.m === 't') return [['산란각', '0.03° 미만'], ['큰 각도의 산란', '설명할 수 없음', 'warn']]; return [['산란각 θ', fx(q.th / DEG, 1) + '°'], ['이 궤도의 최근접 거리', fx(q.rm, 1) + ' fm'], ['핵 반지름 R_0A^{1/3}', fx(Rn, 1) + ' fm'], ['점전하 근사', q.rm < Rn + 3 ? '핵력의 영향으로 벗어남' : '유효', q.rm < Rn + 3 ? 'warn' : '']]; } },
  q: [['에너지를 30 MeV로 높이고 b를 0에 가깝게 하면 왜 이 공식이 틀리기 시작하는가?', '알파 입자가 핵의 표면까지 접근해 강한 핵력이 작용하기 때문이다. 실제 실험에서 큰 각도의 산란 수가 공식보다 줄어드는 에너지로 핵의 크기를 추정한다.'], ['대부분의 알파 입자가 거의 휘지 않는다는 사실은 무엇을 뜻하는가?', '원자의 대부분이 빈 공간이라는 뜻이다. 화면의 범위(약 300 fm)는 원자 지름의 약 천분의 일이므로, 핵 근처를 지나는 입자는 극히 드물다.']],
  x: R`## 직관
톰슨 모형처럼 양전하가 원자 전체에 퍼져 있다면 어디에서도 전기장이 약해 빠른 알파 입자가 거의 휘지 않는다. 실험에서는 약 8000개 중 하나가 90° 이상 튕겨 나왔다. 전하가 아주 작은 곳에 모여 있어야만 가능하다.
## 최근접 거리
정면 충돌에서 운동 에너지가 모두 전기 위치 에너지로 바뀌는 거리다.
$$E_k=\frac{k(2e)(Ze)}{D}\;\Rightarrow\;D=\frac{2kZe^2}{E_k}$$
5 MeV와 금에서 약 45 fm이므로 핵은 이보다 작다. 핵의 반지름은 $R=R_0A^{1/3}$, $R_0=1.20$ fm이다. 부피가 핵자 수에 비례하므로 핵의 밀도는 모두 거의 같다.
## 산란각의 유도
각운동량 보존 $mvb=mr^2\dot\phi$를 써서 운동량 변화 $2mv\sin\frac\theta2$를 쿨롱 힘의 적분과 같게 놓으면
$$b=\frac D2\cot\frac\theta2,\qquad \frac{d\sigma}{d\Omega}=\left(\frac{D}{4}\right)^2\frac{1}{\sin^4(\theta/2)}$$
이다. 가이거와 마스든의 측정이 이 각도 의존성을 확인했다.`,
  lim: '핵이 움직이지 않는 점전하이고 전자의 가림을 무시했다. 이 고전적 결과가 양자역학의 계산과 정확히 일치하는 것은 쿨롱 힘의 특별한 성질이다. 원자핵 둘레를 도는 전자가 왜 빛을 내며 떨어지지 않는지는 설명하지 못한다.', next: ['bohr', 'binding-energy'],
  terms: [['최근접 거리', 'distance of closest approach', '입자가 핵에 가장 가까이 다가간 거리.'], ['충돌 변수', 'impact parameter', '휘지 않았다면 중심에서 떨어졌을 거리.'], ['산란 단면적', 'cross-section', '특정한 산란이 일어날 확률을 넓이로 나타낸 값.'], ['펨토미터', 'femtometre', '$10^{-15}$ m. 원자핵의 크기를 나타내는 단위.']],
  how: '쿨롱 힘을 받는 알파 입자의 운동방정식을 4차 룽게–쿠타법으로 적분한다. 표적 핵의 되튐은 무시했다.' },

{ id: 'decay', t: '방사성 붕괴와 반감기', en: 'radioactive decay', lv: 2, ib: ['E.3'],
  s: '언제 붕괴할지 알 수 없는 핵 400개가 모이면 예측 가능한 곡선이 되는 것을 보고, 딸핵이 다시 붕괴하는 경우까지 확인한다.',
  sim: { ar: [1.12, 0.56], re: ['T', 'U', 'c'], p: { T: ['반감기', 's', 1, 8, 0.5, 3], c: ['딸핵도 붕괴함', false], U: ['딸핵의 반감기', 's', 0.5, 12, 0.5, 4, { if: (p) => p.c }], g: ['로그 눈금', false] },
    init: () => ({ a: new Uint8Array(400), H: [[0, 400, 0, 0]], g: new RNG(floor(random() * 1e6)), fl: [] }), step(s, p, dt, api) { const l = Math.LN2 / p.T, u = p.c ? Math.LN2 / p.U : 0, q1 = 1 - exp(-l * dt), q2 = 1 - exp(-u * dt); let c = [0, 0, 0]; for (let i = 0; i < 400; i++) { if (s.a[i] === 0) { if (s.g.u() < q1) { s.a[i] = 1; s.fl.push([i, s.t]); } } else if (s.a[i] === 1 && u && s.g.u() < q2) { s.a[i] = 2; s.fl.push([i, s.t]); } c[s.a[i]]++; } s.H.push([s.t + dt, ...c]); s.fl = s.fl.filter((f) => s.t - f[1] < 0.35); if (s.t > max(p.T, p.c ? p.U : 0) * 5.5) api.stop(); },
    draw(g, s, p) { const [A, B] = g.nar ? g.rows(g.R, [0.47, 0.53]) : g.cols(g.R, [0.44, 0.56]), z = min(A.w, A.h), x0 = A.x + (A.w - z) / 2, k = z / 20; for (let i = 0; i < 400; i++) { const x = x0 + (i % 20) * k + k / 2, y = A.y + floor(i / 20) * k + k / 2; g.ci(x, y, k * 0.36, s.a[i] === 0 ? 's2' : s.a[i] === 1 ? 's1' : 'sub/60'); } for (const [i, t] of s.fl) { const x = x0 + (i % 20) * k + k / 2, y = A.y + floor(i / 20) * k + k / 2, u = (s.t - t) / 0.35; g.ci(x, y, k * (0.4 + u), null, `s4/${round(100 * (1 - u))}`, 2); } const T = max(p.T, p.c ? p.U : 0) * 5.5, l = Math.LN2 / p.T, u = p.c ? Math.LN2 / p.U : 0, f = (v) => (p.g ? log10(max(v, 0.5)) : v), V = g.plot(B, { x: [0, T], y: p.g ? [0, 2.75] : [0, 430], yt: p.g ? [[0, '1'], [1, '10'], [2, '100'], [log10(400), '400']] : null, xl: '시간 (s)', yl: '원자핵의 수' }); for (let i = 1; i * p.T < T; i++) V.vl(i * p.T, 'line', i < 4 ? `${i}T` : '', [3, 4], false); const n1 = (t) => 400 * exp(-l * t), n2 = (t) => (!u ? 400 - n1(t) : abs(l - u) < 1e-6 ? 400 * l * t * exp(-l * t) : ((400 * l) / (u - l)) * (exp(-l * t) - exp(-u * t))); V.fn((t) => f(n1(t)), 's2/60', 1.6, [5, 4]); V.fn((t) => f(n2(t)), 's1/60', 1.6, [5, 4]); V.cv(s.H.map((q) => [q[0], f(q[1])]), 's2', 2.6); V.cv(s.H.map((q) => [q[0], f(q[2])]), 's1', 2.6); if (p.c) V.cv(s.H.map((q) => [q[0], f(q[3])]), 'sub', 2.2); g.leg([['처음 핵', 's2'], ['딸핵', 's1'], ...(p.c ? [['최종 핵', 'sub']] : [])], V.b.x + V.b.w, V.b.y + 7, 'right'); },
    read(s, p) { const h = s.H[s.H.length - 1], l = Math.LN2 / p.T, n = 400 * exp(-l * s.t); return [['남은 처음 핵', h[1] + ' 개'], ['이론값', `${fx(n, 0)} ± ${fx(sqrt(n * (1 - n / 400)), 0)} 개`], ['붕괴 상수 λ', fx(l, 3) + ' s^{−1}'], ['방사능 λN', fx(l * h[1], 1) + ' Bq']]; } },
  q: [['반감기가 두 번 지나면 모두 붕괴하는가?', '아니다. 남은 것의 절반이 다시 붕괴하므로 1/4이 남는다. 핵은 나이를 먹지 않아, 오래 버틴 핵도 다음 1초에 붕괴할 확률이 똑같다.'], ['남은 핵이 적어질수록 실제 곡선이 이론값에서 상대적으로 더 벗어나는 이유는 무엇인가?', '무작위 요동의 크기가 대략 $\\sqrt N$이어서 상대적 크기 $1/\\sqrt N$이 커지기 때문이다. 방사능 측정에서 계수 시간을 늘리는 이유다.']],
  x: R`## 직관
주사위 400개를 던져 1이 나온 것을 빼는 일을 되풀이하는 것과 같다. 어느 주사위가 빠질지는 모르지만, 매번 남은 것의 약 1/6이 빠진다는 것은 안다.
## 원리
$$\frac{\Delta N}{\Delta t}=-\lambda N\;\Rightarrow\;N=N_0e^{-\lambda t},\qquad T_{1/2}=\frac{\ln2}{\lambda},\qquad A=\lambda N$$
로그 눈금에서는 기울기가 $-\lambda$에 비례하는 직선이 된다. 붕괴는 무작위적이고, 온도나 압력 같은 외부 조건에 영향을 받지 않는다는 뜻에서 자발적이다.
## 붕괴의 종류
- α: $^4_2$He 핵을 방출. 투과력이 가장 약하고 이온화 능력이 가장 크다.
- β⁻: $n\to p+e^-+\bar\nu_e$, β⁺: $p\to n+e^++\nu_e$
- γ: 들뜬 핵이 광자를 방출. 투과력이 가장 크다.
α선과 γ선의 에너지가 띄엄띄엄한 것은 핵에도 에너지 준위가 있다는 증거다. β선의 에너지가 연속적인 것은 보이지 않는 중성미자가 에너지를 나누어 갖기 때문이다.
## 결합 에너지
핵의 질량은 구성 입자의 질량 합보다 작다. 그 차이가 $E=\Delta mc^2$로 결합 에너지에 해당한다. 핵자당 결합 에너지는 철 근처에서 최대이며, 그보다 무거운 핵은 분열로, 가벼운 핵은 융합으로 에너지를 낸다.`,
  lim: '핵이 서로 독립적이고 검출 효율이 완벽하다고 가정했다. 실제 측정에서는 배경 방사선을 빼야 한다. 핵마다 반감기가 왜 다른지는 결합 에너지와 터널링으로 설명한다. 전자 포획처럼 화학 상태의 영향을 아주 조금 받는 예외도 있다.', next: ['fission', 'binding-energy', 'gamow'],
  terms: [['반감기', 'half-life', '남은 핵의 수가 절반이 되는 데 걸리는 시간.'], ['붕괴 상수', 'decay constant', '핵 하나가 단위 시간에 붕괴할 확률.'], ['방사능', 'activity', '1초에 붕괴하는 핵의 수. 단위는 Bq이다.'], ['질량 결손', 'mass defect', '핵자들의 질량 합과 핵의 질량의 차이.'], ['강한 핵력', 'strong nuclear force', '핵자를 묶는 짧은 거리의 인력.']],
  how: '핵마다 매 화면에서 확률 $1-e^{-\\lambda\\Delta t}$로 붕괴 여부를 난수로 정한다. 점선은 정확한 해(베이트먼 방정식)다.' },

{ id: 'fission', t: '핵분열과 연쇄 반응의 제어', en: 'fission reactor', lv: 2, ib: ['E.4'],
  s: '제어봉을 넣고 빼며 중성자 수가 일정하게 유지되는 임계 상태를 찾고, 감속재와 제어봉의 서로 다른 역할을 구분한다.',
  sim: { ar: [1.14, 0.6], p: { c: ['제어봉을 넣은 깊이', '%', 0, 100, 1, 58] }, pre: [['모두 넣기', { c: 100 }], ['조금 빼기', { c: 45 }]],
    init: (p) => ({ r: new Reactor(p.c / 100), H: [], sc: 0 }), step(s, p, dt, api) { const r = s.r; r.c += (p.c / 100 - r.c) * min(1, dt * 3); for (let i = 0; i < 2; i++) r.step(dt / 2 * 1.3); s.H.push([s.t, r.n.length]); if (s.H.length > 1400) s.H.shift(); if (r.n.length > 620) { s.sc = 4; api.set('c', 100); } s.sc = max(0, s.sc - dt); },
    draw(g, s, p) {
      const [A, B] = g.rows(g.R, [0.62, 0.38]), r = s.r, k = min(A.w / 1.6, A.h - 14), x0 = A.x + (A.w - 1.6 * k) / 2, y0 = A.y + 12, X = (x) => x0 + x * k, Y = (y) => y0 + (1 - y) * k; g.re(x0, y0, 1.6 * k, k, 's1/14', 'ink', 2); for (let i = 0; i < 4; i++) { g.re(X(i * 0.4 + 0.055), Y(1), 0.09 * k, k, 's4/60', 's4', 1.2); g.re(X(i * 0.4 + 0.28), y0 - 10, 0.04 * k, r.c * k + 10, 'ink'); } for (const [x, y, t] of r.fl) { const u = (r.t - t) / 0.25; g.ci(X(x), Y(y), 5 + 13 * u, `s2/${round(80 * (1 - u))}`); } for (const q of r.n) g.ci(X(q.x), Y(q.y), 2.5, q.f ? 's8' : 's3'); if (s.sc > 0) g.tx('긴급 정지: 제어봉 자동 삽입', X(0.8), Y(0.5), 'ink', 15, 'center', 'middle', 700, true);
      const T = max(12, s.t), V = g.plot(B, { x: [T - 12, T], y: [0, 640], xl: '시간 (s)', yl: '중성자 수' }); V.cv(s.H, 's2', 2.5); g.leg([['빠른 중성자', 's8'], ['느린 중성자', 's3'], ['연료봉', 's4'], ['제어봉', 'ink']], V.b.x + V.b.w, V.b.y - 11, 'right');
    },
    read(s, p) { const k = s.r.k; return [['중성자 수', String(s.r.n.length)], ['증배 계수 k(측정)', s.t > 1.5 ? fx(k, 2) : '측정 중'], ['상태', s.t < 1.5 ? '–' : k < 0.97 ? '미임계(감소)' : k > 1.03 ? '초임계(증가)' : '임계(유지)', s.t > 1.5 && k > 1.03 ? 'warn' : '']]; } },
  q: [['출력을 2배로 올려 유지하려면 제어봉을 뺀 상태로 그대로 두면 되는가?', '안 된다. k > 1이면 계속 늘어난다. 원하는 출력에 도달할 때까지만 k를 1보다 조금 크게 했다가 다시 1로 되돌려야 한다.'], ['감속재를 없애면 연쇄 반응은 더 잘 일어나는가?', '우라늄-235를 쓰는 열중성자로에서는 오히려 멈춘다. 느린 중성자가 핵분열을 일으킬 확률이 훨씬 크기 때문이다.']],
  x: R`## 직관
중성자 하나가 핵을 쪼개면 중성자가 두세 개 나온다. 그중 평균 하나만 다음 분열을 일으키면 불이 일정하게 탄다. 나머지는 흡수되거나 새어 나가야 한다.
## 원리
$$^{235}_{92}\text{U}+{}^1_0n\to{}^{141}_{56}\text{Ba}+{}^{92}_{36}\text{Kr}+3\,{}^1_0n$$
한 번에 약 200 MeV가 나온다. 생성물의 핵자당 결합 에너지가 더 크기 때문이며, 대부분은 두 조각의 운동 에너지가 된다. 같은 질량의 화석 연료보다 에너지 밀도가 백만 배 정도 크다.
## 증배 계수
한 세대의 중성자가 다음 세대에 몇 배가 되는지를 $k$라 한다. $k<1$이면 꺼지고, $k=1$이면 유지되며, $k>1$이면 늘어난다.
## 원자로의 구성
- 감속재(물, 흑연): 가벼운 핵과의 충돌로 중성자를 느리게 해 분열 확률을 높인다.
- 제어봉(붕소, 카드뮴): 중성자를 흡수해 $k$를 조절한다.
- 냉각재와 열 교환기: 열을 꺼내 증기를 만든다.
- 차폐: 방사선이 밖으로 나가지 않게 한다.
## 폐기물
분열 생성물은 중성자가 지나치게 많아 β 붕괴를 되풀이한다. 반감기가 긴 핵종이 섞여 있어 사용 후 핵연료는 먼저 물속에서 식히고 오랫동안 격리해야 한다.`,
  lim: '확률을 임의로 정한 2차원 개념 모형이므로 수치를 실제 원자로와 비교할 수 없다. 실제 원자로가 안정하게 제어되는 데에는 중성자의 약 0.65%가 평균 10초 남짓 늦게 나온다는 사실(지발 중성자)과 온도 되먹임이 결정적인데, 이 모형에는 없다.', next: ['binding-energy', 'gamow'],
  terms: [['연쇄 반응', 'chain reaction', '한 분열에서 나온 중성자가 다음 분열을 일으키며 이어지는 반응.'], ['감속재', 'moderator', '빠른 중성자를 느리게 만드는 물질.'], ['제어봉', 'control rod', '중성자를 흡수해 반응의 세기를 조절하는 막대.'], ['임계', 'criticality', '중성자 수가 세대마다 일정하게 유지되는 상태.']],
  how: '중성자마다 충돌, 감속, 흡수, 분열, 누설을 난수로 정한다. 분열당 평균 2.43개의 중성자가 나온다. $k$는 최근 약 2초 동안 생긴 수와 사라진 수의 비로 계산한다.' },

{ id: 'hr-diagram', t: 'H–R도와 별의 일생', en: 'Hertzsprung–Russell diagram', lv: 2, ib: ['E.5'],
  s: '별의 표면 온도와 광도에서 반지름을 계산하고, 질량이 별의 위치와 수명과 최후를 어떻게 정하는지 확인한다.',
  sim: { tap: true, still: true, ar: [1.1, 0.68], hint: '별을 누르면 그 별의 값이 표시된다.', p: { M: ['주계열성의 질량', 'M☉', -1, 1.6, 0.01, 0, { fmt: (v) => sig(10 ** v, 2) }], n: ['별 이름 표시', true] }, pre: [['적색 왜성', { M: -0.7 }], ['태양', { M: 0 }], ['무거운 별', { M: 1.2 }]],
    init: () => ({ i: -1 }), on(s, p, k) { if (k === 'M') s.i = -1; }, drag(s, p, x, y, ph) { if (ph || !s.V) return false; let b = 34, k = -1; STAR.forEach((q, i) => { const d = hypot(s.V.X(-log10(q[1])) - x, s.V.Y(log10(q[2])) - y); if (d < b) { b = d; k = i; } }); if (k < 0) return false; s.i = k; }, cur(s, p) { if (s.i >= 0) { const q = STAR[s.i]; return { n: q[0], T: q[1], L: q[2] }; } const M = 10 ** p.M, L = msL(M), r = msR(M); return { n: '주계열성', L, T: 5772 * (L / r / r) ** 0.25, M }; },
    draw(g, s, p) { const V = (s.V = g.plot(g.R, { x: [-log10(42000), -log10(2300)], y: [-4.6, 6.4], xt: [40000, 20000, 10000, 6000, 4000, 3000].map((t) => [-log10(t), String(t)]), yt: [[-4, '10^{−4}'], [-2, '10^{−2}'], [0, '1'], [2, '10²'], [4, '10⁴'], [6, '10⁶']], xl: '표면 온도 (K), 왼쪽이 뜨거움', yl: '광도 / 태양 광도' })); for (const r of [-3, -2, -1, 0, 1, 2, 3]) { const f = (x) => 2 * r + 4 * (-x - log10(5772)); V.fn(f, 'sub/70', 1, [3, 5]); const X = r >= 1 ? -((5.9 - 2 * r) / 4 + log10(5772)) : V.x0 + 0.03, Y = r >= 1 ? 5.9 : f(X); if (Y > -4.4 && X >= V.x0) V.tx(r === 0 ? '1 R☉' : `${10 ** r} R☉`, X, Y, 'sub', 10.5, 'left', 'middle', 400, true); } const ms = lin(-1.05, 1.62, 60).map((m) => { const M = 10 ** m, L = msL(M), r = msR(M); return [-log10(5772 * (L / r / r) ** 0.25), log10(L)]; }); V.cv(ms, 's4/45', 13); V.tx('주계열', -log10(8800), 0.55, 'ink', 13, 'right', 'middle', 600, true); V.tx('거성', -log10(5000), 2.75, 'ink', 13, 'center', 'middle', 600); V.tx('초거성', -log10(5600), 5.0, 'ink', 13, 'center', 'middle', 600); V.tx('백색왜성', -log10(13500), -2.75, 'ink', 13, 'center', 'middle', 600); STAR.forEach((q, i) => { const X = -log10(q[1]), Y = log10(q[2]), z = clamp(4 + 1.5 * log10(sqrt(q[2]) * (5772 / q[1]) ** 2 * 10), 3, 11), c = q[1] > 9000 ? 's1' : q[1] > 6000 ? 's3' : q[1] > 4500 ? 's4' : 's8'; V.dot(X, Y, c, z); if (p.n) g.tx(q[0], V.X(X) + q[3] * (z + 4), V.Y(Y) + q[4] * (q[3] ? 6 : z + 8), 'ink', 11, q[3] > 0 ? 'left' : q[3] < 0 ? 'right' : 'center', 'middle', s.i === i ? 700 : 400, true); }); const c = this.cur(s, p); g.ci(V.X(-log10(c.T)), V.Y(log10(c.L)), 13, null, 's2', 3); },
    read(s, p) { const c = this.cur(s, p), r = sqrt(c.L) * (5772 / c.T) ** 2, M = c.M; return [['선택', c.n], ['표면 온도', fx(c.T, 0) + ' K'], ['광도', sig(c.L, 2) + ' L☉'], ['반지름(계산값)', sig(r, 2) + ' R☉'], ...(M ? [['주계열 수명(어림)', (() => { const t = (100 * M) / c.L; return t > 1e4 ? sig(t / 1e4, 2) + '조 년' : t < 1 ? fx(t * 1e4, 0) + '만 년' : fx(t, t < 10 ? 1 : 0) + '억 년'; })()], ['예상되는 최후', M < 0.45 ? '헬륨 백색왜성' : M < 8 ? '적색거성 → 백색왜성' : M < 22 ? '초신성 → 중성자별' : '블랙홀 가능성이 큼']] : [])]; } },
  q: [['베텔게우스는 태양보다 표면이 차가운데 왜 훨씬 밝은가?', '반지름이 태양의 수백 배여서 표면적이 수십만 배이기 때문이다. $L=4\\pi R^2\\sigma T^4$에서 $R$의 효과가 $T$의 효과를 압도한다.'], ['무거운 별은 연료가 더 많은데 왜 수명이 짧은가?', '광도가 질량의 약 3.5제곱으로 커져 연료를 훨씬 빨리 쓰기 때문이다. 수명은 대략 $M/L\\propto M^{-2.5}$이다.']],
  x: R`## 직관
별은 안으로 당기는 중력과 밖으로 미는 압력(기체 압력과 복사압)이 맞선 상태로 오래 머문다. 그 에너지는 중심의 핵융합에서 나온다. 무거운 별일수록 더 큰 압력이 필요하므로 중심이 뜨겁고 훨씬 밝다.
## 반지름 구하기
$$L=4\pi R^2\sigma T^4\;\Rightarrow\;\frac{R}{R_\odot}=\sqrt{\frac{L}{L_\odot}}\left(\frac{T_\odot}{T}\right)^2$$
$T$는 스펙트럼에서 빈의 법칙으로, $L$은 겉보기 밝기와 거리에서 얻는다. 거리는 가까운 별이라면 연주 시차로 잰다.
$$d(\text{pc})=\frac{1}{p(\text{각초})}$$
## 핵융합의 조건
양성자끼리의 전기적 반발을 이기고 가까워져야 하므로 높은 온도가 필요하고, 충돌이 자주 일어나도록 밀도도 높아야 한다. 태양에서는 양성자 네 개가 헬륨-4 하나로 바뀌며 약 26.7 MeV를 낸다.
## 일생
중심의 수소를 다 쓰면 중심이 수축하며 뜨거워지고 바깥층이 팽창해 적색거성이 된다. 태양 정도의 별은 바깥층을 잃고 백색왜성이 되며, 약 8배보다 무거우면 철까지 융합한 뒤 중심이 무너져 초신성으로 폭발하고 중성자별이나 블랙홀을 남긴다.`,
  lim: '질량–광도, 질량–반지름 관계는 어림식이며 별의 나이와 화학 조성에 따라 폭이 있다. 별의 최후를 나누는 질량 경계는 질량 손실과 쌍성 효과 때문에 확정된 값이 아니다. 개별 별의 온도와 광도도 문헌마다 다르다.', next: ['gamow', 'friedmann'],
  terms: [['주계열성', 'main sequence star', '중심에서 수소를 헬륨으로 융합하는 별.'], ['연주 시차', 'stellar parallax', '지구의 공전 때문에 가까운 별의 위치가 달라 보이는 각도.'], ['파섹', 'parsec', '연주 시차가 1각초인 거리. 약 3.26광년이다.'], ['백색왜성', 'white dwarf', '핵융합이 끝나고 전자의 축퇴압으로 버티는 지구 크기의 별.'], ['복사압', 'radiation pressure', '광자가 운동량을 전달해 미는 압력.']],
  how: '별의 자료는 문헌의 대푯값을 반올림한 것이고, 반지름은 표시된 온도와 광도에서 계산했다.' },

{ id: 'gamow', t: '별의 핵융합과 가모브 봉우리', en: 'Gamow peak', lv: 3, ib: [],
  s: '태양 중심의 온도가 고전적으로는 핵융합에 턱없이 낮은데도 반응이 일어나는 이유를, 두 확률의 곱에서 찾는다.',
  sim: { still: true, ar: [0.98, 0.56], p: { r: ['반응', { pp: 'p + p', dt: 'D + T', aa: '헬륨 + 헬륨', cp: '탄소 + p' }, 'pp'], T: ['온도', '백만 K', 5, 200, 0.5, 15.5, { d: 1 }] }, pre: [['태양 중심', { r: 'pp', T: 15.5 }], ['무거운 별(CNO)', { r: 'cp', T: 25 }], ['핵융합로', { r: 'dt', T: 150 }], ['헬륨 연소', { r: 'aa', T: 150 }]],
    init: () => ({}), draw(g, s, p) { const q = gam(p.r, p.T), X = max(q.E0 * 2.6, q.kT * 6), f = (E) => exp(-E / q.kT), t = (E) => exp(-sqrt(q.EG / max(E, 1e-6))), pk = f(q.E0) * t(q.E0), tm = t(X), V = g.plot(g.R, { x: [0, X], y: [0, 1.14], xl: '충돌 에너지 (keV)', yl: '각 곡선의 최댓값에 대한 비' }); V.area((E) => (f(E) * t(E)) / pk, 's2/28', 0, X); V.fn(f, 's1', 2.2); V.fn((E) => t(E) / tm, 's3', 2.2); V.fn((E) => (f(E) * t(E)) / pk, 's2', 3); V.vl(q.E0, 's2', `E_0 = ${fx(q.E0, 1)} keV`); g.leg([['그 에너지를 가질 확률', 's1'], ['터널링 확률', 's3'], ['둘의 곱', 's2']], V.b.x + V.b.w, V.b.y + 24, 'right', true); },
    read(s, p) { const q = gam(p.r, p.T); return [['열에너지 k_BT', fx(q.kT, 2) + ' keV'], ['전기적 장벽', fx(q.Ec / 1000, 2) + ' MeV'], ['장벽을 넘을 고전적 확률', `10^{−${fx(q.Ec / q.kT / Math.LN10, 0)}}`], ['반응률 ∝ T^n의 n', fx(q.n, 1)]]; } },
  q: [['두 곡선 각각은 봉우리가 없는데 곱에는 왜 봉우리가 생기는가?', '하나는 급히 줄고 하나는 급히 늘기 때문이다. 낮은 에너지에서는 터널링이, 높은 에너지에서는 그런 입자가 거의 없다는 점이 반응을 막는다.'], ['탄소와 양성자의 반응에서 온도 지수 n이 훨씬 큰 것은 별에 어떤 결과를 주는가?', '중심의 아주 좁은 영역에서만 반응이 일어나고, 온도가 조금만 높아도 급격히 우세해진다. 그래서 태양보다 약 1.3배 이상 무거운 별에서는 CNO 순환이 주된 에너지원이다.']],
  x: R`## 직관
양성자 둘이 핵력이 닿는 거리까지 가려면 약 0.5 MeV의 전기적 언덕을 넘어야 한다. 태양 중심의 평균 열에너지는 1 keV 남짓으로 수백 분의 일이다. 언덕을 넘는 것이 아니라 터널링으로 통과한다.
## 두 인자
맥스웰–볼츠만 분포에서 에너지 $E$인 쌍의 비율은 $e^{-E/k_BT}$에 비례한다. 쿨롱 장벽에 WKB 근사를 적용하면 투과 확률은
$$P\approx\exp\left(-\sqrt{\frac{E_G}{E}}\right),\qquad E_G=2m_rc^2(\pi\alpha Z_1Z_2)^2$$
이다. $E_G$를 가모브 에너지라 하며 두 양성자에서 약 493 keV다.
## 봉우리의 위치
지수의 합 $\dfrac{E}{k_BT}+\sqrt{\dfrac{E_G}{E}}$를 $E$로 미분해 0으로 두면
$$E_0=\left(\frac{E_G(k_BT)^2}{4}\right)^{1/3}$$
이고, 태양 중심에서 약 6 keV다. 반응은 이 근처의 좁은 구간(폭 $\Delta=4\sqrt{E_0k_BT/3}$)에서만 일어난다.
## 온도 민감도
$\tau=3E_0/k_BT$로 두면 반응률은 $\tau^2e^{-\tau}$에 비례하고, 이를 $T^n$으로 근사하면 $n=\dfrac{\tau-2}{3}$이다. 양성자–양성자 연쇄에서 약 4, CNO 순환에서는 십수 이상이다.
## 별이 오래 사는 이유
첫 단계 $p+p\to d+e^++\nu_e$는 양성자가 중성자로 바뀌는 약한 상호작용이 필요해, 터널링 이후에도 확률이 극히 낮다. 태양이 100억 년 동안 타는 까닭이다.`,
  lim: '핵반응 자체의 확률(천체물리학적 S인자)이 에너지에 대해 천천히 변한다고 보았다. 공명이 있으면 봉우리의 모양이 크게 달라지며, 실제로 헬륨 셋이 탄소가 되는 반응은 탄소-12의 공명 준위가 지배한다. 전자가 전하를 가리는 효과도 무시했다.', next: ['higgs'],
  terms: [['가모브 봉우리', 'Gamow peak', '열분포와 터널링 확률의 곱이 최대가 되는 에너지 구간.'], ['쿨롱 장벽', 'Coulomb barrier', '핵끼리의 전기적 반발이 만드는 퍼텐셜 언덕.'], ['환산 질량', 'reduced mass', '두 물체 문제를 한 물체 문제로 바꿀 때 쓰는 질량 $m_1m_2/(m_1+m_2)$.'], ['CNO 순환', 'CNO cycle', '탄소·질소·산소를 촉매로 수소를 헬륨으로 바꾸는 반응.']],
  how: '세 곡선을 각각의 최댓값으로 나누어 함께 그린다. 터널링 곡선은 화면 오른쪽 끝의 값을 1로 잡았다. 장벽의 높이는 반지름 $1.2A^{1/3}$ fm인 두 핵이 맞닿은 거리에서 계산했다.' },

{ id: 'binding-energy', t: '결합 에너지와 핵도표', en: 'binding energy and nuclide chart', lv: 3, ib: ['E.3', 'E.4'],
  s: '원자핵을 액체 방울로 본 식의 다섯 항이 어떻게 안정한 핵의 골짜기를 만드는지, 분열과 융합에서 왜 에너지가 나오는지 계산한다.',
  sim: { still: true, ar: [1.2, 0.56], hint: '핵도표를 끌어 원자핵을 고를 수 있다.', p: { Z: ['양성자 수 Z', '', 1, 110, 1, 92], N: ['중성자 수 N', '', 1, 160, 1, 143] }, pre: [['철-56', { Z: 26, N: 30 }], ['우라늄-235', { Z: 92, N: 143 }], ['칼슘-40', { Z: 20, N: 20 }]],
    init: () => { const F = new Float32Array(160 * 110); for (let z = 1; z <= 110; z++) for (let n = 1; n <= 160; n++) { const A = z + n, b = A > 3 ? semf(z, A).B / A : 0; F[(z - 1) * 160 + n - 1] = b > 0 && abs(n - z - 0.006 * A ** (5 / 3) * 0) < 200 ? b : 0; } return { F, C: range(250, (i) => { const A = i + 6, Z = bestZ(A); return [A, semf(Z, A).B / A, Z]; }) }; }, drag(s, p, x, y, ph, g, api) { const V = s.V; if (!V || (ph === 0 && !V.in(x, y, 4))) return false; api.set('N', clamp(round(V.ix(x)), 1, 160)); api.set('Z', clamp(round(V.iy(y)), 1, 110)); },
    draw(g, s, p) { const [A, B] = g.split(0.56), V = (s.V = g.plot(A, { x: [0, 160], y: [0, 110], xl: '중성자 수 N', yl: '양성자 수 Z' })); g.field(s.F, 160, 110, { x: V.X(0.5), y: V.Y(110.5), w: 160 * V.sx, h: 110 * V.sy }, { map: 'seq', lo: 5.6, hi: 8.9, smooth: false }); V.cv([[0, 0], [110, 110]], 'sub', 1.2, [4, 4]); V.tx('N = Z', 88, 95, 'ink', 11.5, 'right', 'middle', 500, true); V.cv(s.C.map((q) => [q[0] - q[2], q[2]]), 's4', 2.4); V.dot(p.N, p.Z, 's2', 7); const a = p.Z + p.N, W = g.plot(B, { x: [0, 256], y: [0, 9.6], xl: '핵자 수 A', yl: '핵자당 결합 에너지 (MeV)' }); W.cv(s.C.map((q) => [q[0], q[1]]), 's1', 2.4); for (const [n, x, y, dx, dy] of [['²H', 2, 1.112, 9, 0], ['⁴He', 4, 7.074, 10, 13], ['¹²C', 12, 7.68, 2, -11], ['⁵⁶Fe', 56, 8.79, 0, 13], ['²³⁵U', 235, 7.59, 0, 13]]) { W.dot(x, y, 'ink', 3.5); g.tx(n, W.X(x) + dx, W.Y(y) + dy, 'ink', 11, dx > 3 ? 'left' : 'center', 'middle', 500); } const b = max(0, semf(p.Z, a).B / a); W.dot(a, b, 's2', 7); },
    read(s, p) { const A = p.Z + p.N, q = semf(p.Z, A), h = floor(A / 2), z = floor(p.Z / 2), Q = A > 20 ? semf(z, h).B + semf(p.Z - z, A - h).B - q.B : null; return [['핵자당 결합 에너지', q.B > 0 && A > 3 ? fx(q.B / A, 2) + ' MeV' : '속박되지 않음', q.B > 0 ? '' : 'warn'], [`A = ${A}에서 가장 안정한 Z`, String(bestZ(A))], ['부피 / 표면', `+${fx(q.v, 0)} / ${fx(q.s, 0)} MeV`], ['전기 / 비대칭', `${fx(q.c, 0)} / ${fx(q.a, 0)} MeV`], ...(Q != null ? [['반으로 쪼갤 때 나오는 에너지', fx(Q, 0) + ' MeV']] : [])]; } },
  q: [['우라늄 근처와 철 근처의 핵을 각각 반으로 쪼개면 에너지가 나오는가?', '우라늄은 약 200 MeV를 내지만 철은 에너지를 넣어야 한다. 철보다 가벼운 핵은 합칠 때 에너지를 낸다. 결합 에너지 곡선의 봉우리 쪽으로 가는 변화에서 에너지가 나온다.'], ['무거운 핵에서 안정한 골짜기가 N = Z 선에서 벗어나는 이유는 무엇인가?', '전기적 반발은 모든 양성자 쌍에 작용해 $Z^2$으로 커지지만 핵력은 이웃끼리만 작용한다. 양성자를 줄이고 중성자를 늘리는 것이 유리해진다.']],
  x: R`## 직관
핵자는 가까운 이웃만 끌어당긴다. 그래서 핵은 물방울을 닮았다. 부피에 비례해 결합하고, 표면의 핵자는 이웃이 적어 손해를 본다. 여기에 양성자끼리의 반발과 양자역학적 효과가 더해진다.
## 반경험적 질량 공식
$$B=a_VA-a_SA^{2/3}-a_C\frac{Z(Z-1)}{A^{1/3}}¦{}-a_A\frac{(N-Z)^2}{A}\pm\frac{\delta}{\sqrt A}$$
- 부피 항: 핵력이 포화되어 핵자마다 거의 같은 에너지로 결합한다.
- 표면 항: 표면의 핵자는 이웃이 적다.
- 전기 항: 균일하게 대전된 구의 에너지 $\frac35\frac{kZ(Z-1)e^2}{R}$, $R=R_0A^{1/3}$
- 비대칭 항: 파울리 원리 때문에 양성자와 중성자 수가 다르면 한쪽이 더 높은 준위를 채워야 한다.
- 짝 항: 같은 종류의 핵자는 둘씩 짝지을 때 안정하다.
## 골짜기의 유도
$A$를 고정하고 $\partial B/\partial Z=0$을 풀면
$$Z\approx\frac{A}{2}\,\frac{1}{1+\frac{a_C}{4a_A}A^{2/3}}$$
이다. 가벼운 핵에서는 $A/2$, 무거운 핵에서는 더 작다. 이 선에서 벗어난 핵은 β 붕괴로 돌아온다.
## 분열
구를 길쭉하게 만들면 표면 에너지는 늘고 전기 에너지는 준다. $Z^2/A\gtrsim50$이면 장벽 없이 저절로 쪼개지며, 우라늄(약 36)은 수 MeV의 장벽이 남아 있어 중성자 하나가 방아쇠가 된다.`,
  lim: '평균적인 경향만 나타낸다. 핵자 수가 2, 8, 20, 28, 50, 82, 126(마법수)일 때 특히 안정한 것은 껍질 모형으로 설명한다. 헬륨-4처럼 가벼운 핵에서는 크게 틀린다. 화면의 이름이 붙은 작은 점이 측정값이다.', next: ['gamow', 'higgs'],
  terms: [['결합 에너지', 'binding energy', '핵을 낱낱의 핵자로 떼어 내는 데 필요한 에너지.'], ['안정 골짜기', 'valley of stability', '핵도표에서 안정한 핵종이 모인 띠.'], ['마법수', 'magic number', '껍질이 꽉 차 핵이 특히 안정해지는 핵자 수.'], ['포화', 'saturation', '핵력이 짧은 거리에서만 작용해 핵자당 결합이 일정해지는 성질.']],
  how: '계수 15.75, 17.8, 0.711, 23.7, 11.18 MeV를 사용한 반경험식의 값이다. 곡선은 각 $A$에서 가장 안정한 $Z$를 고른 것이다.' },

{ id: 'higgs', t: '대칭 깨짐과 힉스 메커니즘', en: 'Higgs mechanism', lv: 4, ib: [],
  s: '퍼텐셜의 모양을 그릇에서 모자 모양으로 바꾸어 공이 어느 한 방향을 고르게 하고, 두 방향의 진동에서 무거운 입자와 질량 없는 입자를 찾는다.',
  sim: { pan: 'pan-y', ar: [1.14, 0.56], re: ['m'], hint: '퍼텐셜 그림을 옆으로 끌면 보는 방향이 바뀐다.', p: { m: ['매개변수 μ²', '', -1, 1, 0.05, 1, { d: 2 }], d: ['감쇠', true] }, pre: [['대칭인 진공', { m: -0.6 }], ['깨진 대칭', { m: 1 }]], acts: { '반지름 방향으로 밀기': (s, p, api) => { const r = hypot(s.y[0], s.y[1]) || 1; s.y[2] += (0.75 * s.y[0]) / r; s.y[3] += (0.75 * s.y[1]) / r; api.play(); }, '원둘레 방향으로 밀기': (s, p, api) => { const r = hypot(s.y[0], s.y[1]) || 1; s.y[2] -= (0.6 * s.y[1]) / r; s.y[3] += (0.6 * s.y[0]) / r; api.play(); } },
    L: 0.6, init() { const a = random() * TAU; return { y: [0.03 * cos(a), 0.03 * sin(a), 0, 0], yaw: 0.6, pit: 0.52, H: [] }; }, drag(s, p, x, y, ph) { if (ph === 0) s.o = [x, y]; else if (s.o) { s.yaw += (x - s.o[0]) * 0.008; s.pit = clamp(s.pit + (y - s.o[1]) * 0.005, 0.12, 1.35); s.o = [x, y]; } },
    step(s, p, dt) { const n = 8, h = (dt * 2) / n, g = p.d ? 0.22 : 0; for (let i = 0; i < n; i++) s.y = rk4(s.y, ([a, b, u, v]) => { const k = p.m - this.L * (a * a + b * b); return [u, v, k * a - g * u, k * b - g * v]; }, h); s.H.push([s.t, hypot(s.y[0], s.y[1]), atan2(s.y[1], s.y[0])]); if (s.H.length > 900) s.H.shift(); },
    draw(g, s, p) { const [A, B] = g.split(0.62), C = cam(s.yaw, s.pit), l = this.L, U = (r) => (-p.m * r * r) / 2 + (l * r ** 4) / 4, V = g.view(A, [-2.15, 2.15], [-1.25, 1.55]), z = 0.85, Q = (r, a) => { const q = C(r * cos(a), r * sin(a), clamp(U(r) * z, -2, 1.5)); return [V.X(q[0]), V.Y(q[1]), q[2]]; }, F = [], nr = 11, na = 30, rm = 1.95; for (let i = 0; i < nr; i++) for (let j = 0; j < na; j++) { const r0 = (rm * i) / nr, r1 = (rm * (i + 1)) / nr, a0 = (TAU * j) / na, a1 = (TAU * (j + 1)) / na, P = [Q(r0, a0), Q(r1, a0), Q(r1, a1), Q(r0, a1)], rr = (r0 + r1) / 2; F.push([P, (P[0][2] + P[1][2] + P[2][2] + P[3][2]) / 4, clamp((U(rr) + 0.45) / 1.4, 0, 1), U(rr)]); } F.sort((a, b) => b[1] - a[1]).forEach(([P, , t]) => g.pl(P, 'stage/70', 0.8, { fill: `s7/${round(18 + 60 * t)}`, close: true })); const v = p.m > 0 ? sqrt(p.m / l) : 0; if (v > 0) g.pl(lin(0, TAU, 70).map((a) => Q(v, a)), 's4', 2.4); const r = hypot(s.y[0], s.y[1]), a = atan2(s.y[1], s.y[0]), q = Q(r, a); g.pl(s.H.slice(-160).map((h) => Q(h[1], h[2])), 's2', 2); g.ci(q[0], q[1] - 7, 9, 's2', 'stage', 2);
      const T = max(14, s.t), W = g.plot(B, { x: [T - 14, T], y: [0, 2.1], xl: '시간', yl: '장의 크기 |φ|' }); W.hl(v, 's4', p.m > 0 ? '진공 기댓값 v' : ''); W.cv(s.H.map((h) => [h[0], h[1]]), 's2', 2.4); },
    read(s, p) { const v = p.m > 0 ? sqrt(p.m / this.L) : 0; return [['진공 기댓값 v', fx(v, 2)], ['반지름 방향 모드의 질량', fx(p.m > 0 ? sqrt(2 * p.m) : sqrt(-p.m), 2)], ['원둘레 방향 모드의 질량', fx(p.m > 0 ? 0 : sqrt(-p.m), 2)], ['고른 방향', p.m > 0 && hypot(s.y[0], s.y[1]) > v * 0.5 ? fx(mod(atan2(s.y[1], s.y[0]) / DEG, 360), 0) + '°' : '없음']]; } },
  q: [['‘처음부터’를 여러 번 누르면 공이 멈추는 방향은 매번 같은가?', '다르다. 퍼텐셜은 회전 대칭이므로 어느 방향도 특별하지 않다. 그러나 공은 반드시 한 방향을 고르고, 고른 뒤의 상태는 회전 대칭이 아니다.'], ['원둘레 방향으로 밀었을 때 되돌아오는 진동이 생기는가?', '생기지 않는다. 골짜기를 따라서는 퍼텐셜이 평평해 복원력이 없다. 진동수 0, 곧 질량이 없는 모드이며 골드스톤 보손에 해당한다.']],
  x: R`## 직관
포도주병 바닥의 꼭대기에 놓인 구슬은 대칭적이지만 불안정하다. 굴러 내려가면 원형 골짜기의 어느 한 곳에 멈춘다. 골짜기를 가로지르는 진동에는 힘이 필요하지만 골짜기를 따라가는 데에는 필요 없다.
## 전역 대칭의 깨짐
복소 스칼라장 $\phi$의 라그랑지언이
$$\mathcal L=|\partial_\mu\phi|^2-V,\qquad V=-\mu^2|\phi|^2+\lambda|\phi|^4$$
이면 $\mu^2>0$에서 $|\phi|=v/\sqrt2$, $v=\sqrt{\mu^2/\lambda}$인 원이 진공이다. $\phi=\frac{1}{\sqrt2}(v+h)e^{i\pi/v}$로 전개하면
$$m_h=\sqrt2\,\mu,\qquad m_\pi=0$$
이다. 깨진 연속 대칭마다 질량 없는 모드가 하나씩 생긴다(골드스톤 정리).
## 게이지 대칭인 경우
미분을 공변 미분 $D_\mu=\partial_\mu+ieA_\mu$로 바꾸면 운동항에서
$$|D_\mu\phi|^2\supset\tfrac12e^2v^2A_\mu A^\mu$$
가 나와 게이지 보손이 질량 $m_A=ev$를 얻는다. $\pi$는 게이지 변환으로 없앨 수 있고, 그 자유도는 질량을 가진 벡터장의 세로 편광이 된다.
## 표준모형
$SU(2)_L\times U(1)_Y$가 $U(1)_\text{em}$으로 깨지며 $W^\pm$, $Z$가 질량을 얻고 광자는 질량이 없다. $v\approx246$ GeV이고 $m_W=\frac12gv$, 페르미온은 $m_f=y_fv/\sqrt2$다. 2012년에 발견된 약 125 GeV의 입자가 $h$에 해당한다.`,
  lim: '장의 한 점에서의 고전적 움직임만 그렸다. 실제로는 시공간의 모든 점에 장이 있고, 입자는 그 양자화된 들뜸이다. 화면의 좌표는 라그랑지언의 $\\phi$와 $\\sqrt2$배 차이가 난다. $\\mu^2$의 값이 왜 그 크기인지(위계 문제), 중성미자의 질량이 어디서 오는지는 표준모형이 답하지 못한다.', next: ['neutrino'],
  terms: [['진공 기댓값', 'vacuum expectation value', '가장 낮은 에너지 상태에서 장이 갖는 평균값.'], ['골드스톤 보손', 'Goldstone boson', '연속 대칭이 자발적으로 깨질 때 나타나는 질량 없는 입자.'], ['게이지 보손', 'gauge boson', '국소 대칭에 따라 힘을 매개하는 입자. 광자, W, Z, 글루온이 있다.'], ['유카와 결합', 'Yukawa coupling', '페르미온과 힉스장의 결합 세기. 페르미온의 질량을 정한다.']],
  how: '$V=-\\frac12\\mu^2\\rho^2+\\frac14\\lambda\\rho^4$, $\\lambda=0.6$에서 공의 운동방정식을 4차 룽게–쿠타법으로 적분한다. 감쇠는 보기 쉽게 넣은 것이다.' },

{ id: 'neutrino', t: '중성미자 진동', en: 'neutrino oscillation', lv: 4, ib: [],
  s: '한 종류로 태어난 중성미자가 날아가며 다른 종류로 바뀌는 확률을 계산하고, 진동이 왜 질량이 있다는 증거인지 확인한다.',
  sim: { ar: [1.0, 0.54], re: ['a'], p: { a: ['처음 맛깔', { 1: '뮤온 ν_μ', 0: '전자 ν_e' }, '1'], r: ['표시 범위', { s: '짧은 거리(가속기)', l: '긴 거리(원자로)' }, 's'], d: ['CP 위상 δ', '°', 0, 360, 5, 0] }, pre: [['장기선 가속기 실험', { a: '1', r: 's' }], ['원자로 실험', { a: '0', r: 'l' }]],
    init: () => ({ x: 0 }), step(s, p, dt) { s.x = mod(s.x + dt / 14, 1); }, draw(g, s, p) { const [A, B] = g.rows(g.R, [0.3, 0.7]), X1 = p.r === 's' ? 2400 : 36000, x = s.x * X1, P = osc(+p.a, x, p.d * DEG), N = ['ν_e', 'ν_μ', 'ν_τ'], K = ['s1', 's2', 's3'], cx = A.x + 20 + (A.w - 40) * s.x, cy = A.y + A.h * 0.62; g.ln(A.x + 20, cy, A.x + A.w - 20, cy, 'line', 1.4, [4, 5]); let a = -PI / 2; const R0 = min(A.h * 0.32, 32); P.forEach((q, i) => { const c = g.c; c.beginPath(); c.moveTo(cx, cy); c.arc(cx, cy, R0, a, a + TAU * q); c.closePath(); c.fillStyle = getComputedStyle(document.documentElement).getPropertyValue('--' + K[i]); c.fill(); a += TAU * q; }); g.ci(cx, cy, R0, null, 'stage', 2); g.tx('발생', A.x + 20, cy + R0 * 0.9, 'sub', 11.5, 'center'); g.leg(N.map((n, i) => [`${['전자', '뮤온', '타우'][i]} ${Math.round(P[i] * 100)}%`, K[i]]), A.x, A.y + 6); const V = g.plot(B, { x: [0, X1], y: [0, 1.04], xl: '거리 / 에너지  L/E (km/GeV)', yl: '각 맛깔로 발견될 확률' }), n = 420; [0, 1, 2].forEach((k) => V.cv(range(n + 1, (i) => [(X1 * i) / n, osc(+p.a, (X1 * i) / n, p.d * DEG)[k]]), K[k], 2.4)); V.vl(x, 'sub'); P.forEach((q, i) => V.dot(x, q, K[i], 5)); },
    read(s, p) { const X1 = p.r === 's' ? 2400 : 36000, P = osc(+p.a, s.x * X1, p.d * DEG); return [['L/E', fx(s.x * X1, 0) + ' km/GeV'], ['확률의 합', fx(P[0] + P[1] + P[2], 3)], ['1 GeV일 때의 거리', fx(s.x * X1, 0) + ' km']]; } },
  q: [['세 중성미자의 질량이 모두 같다면 진동이 일어나는가?', '일어나지 않는다. 위상차가 $\\Delta m^2$에 비례하므로 0이 된다. 진동의 관측은 적어도 두 종류의 질량이 0이 아니고 서로 다르다는 증거다.'], ['진동 실험으로 중성미자 질량의 절댓값을 알 수 있는가?', '알 수 없다. 질량 제곱의 차이만 측정된다. 절댓값은 삼중수소의 β 붕괴 스펙트럼이나 우주론적 관측으로 제한한다.']],
  x: R`## 직관
중성미자는 전자, 뮤온, 타우 중 하나의 이름으로 태어나고 검출된다. 그러나 날아가는 동안 일정한 속도로 위상이 변하는 것은 질량이 정해진 다른 세 상태다. 맛깔은 그 세 파동의 섞임이므로, 파동의 박자가 어긋나면 섞인 비율이 변한다. 조금 다른 음 두 개를 함께 울릴 때의 맥놀이와 같다.
## 유도
맛깔 상태와 질량 상태는 유니터리 행렬(PMNS)로 연결된다.
$$|\nu_\alpha\rangle=\sum_iU^*_{\alpha i}|\nu_i\rangle$$
$E\gg m$에서 $p_i\approx E-\dfrac{m_i^2}{2E}$이므로 거리 $L$ 뒤의 위상은 $e^{-im_i^2L/2E}$이다($\hbar=c=1$). 따라서
$$P(\nu_\alpha\to\nu_\beta)=\left|\sum_iU^*_{\alpha i}U_{\beta i}\,e^{-im_i^2L/2E}\right|^2$$
이다. 두 종류만 있다면
$$P=\sin^22\theta\,\sin^2\!\left(1.27\,\frac{\Delta m^2[\text{eV}^2]\,L[\text{km}]}{E[\text{GeV}]}\right)$$
로 줄어든다.
## 두 개의 진동
$|\Delta m^2_{31}|\approx2.5\times10^{-3}$ eV²는 짧은 주기를, $\Delta m^2_{21}\approx7.4\times10^{-5}$ eV²는 약 30배 긴 주기를 만든다. 긴 거리 화면에서 느린 진동 위에 빠른 물결이 겹쳐 보이는 이유다.
## CP 위상
$\delta\ne0,\pi$이면 $P(\nu_\mu\to\nu_e)$와 반중성미자의 확률이 달라진다. 우주에 물질이 반물질보다 많은 까닭과 관련이 있을 수 있어 여러 실험이 측정하고 있다.`,
  lim: '진공에서의 진동이다. 지구나 태양 내부에서는 전자에 의한 산란이 전자 중성미자의 유효 질량을 바꾸어 확률이 크게 달라진다(MSW 효과). 질량 순서는 정상 순서로 두었으나 아직 확정되지 않았다. 파동 묶음의 분리를 엄밀하게 다루지 않은 평면파 유도다.', next: [],
  terms: [['맛깔', 'flavour', '약한 상호작용으로 구별되는 렙톤이나 쿼크의 종류.'], ['PMNS 행렬', 'PMNS matrix', '중성미자의 맛깔 상태와 질량 상태를 잇는 섞임 행렬.'], ['질량 제곱 차이', 'mass-squared difference', '진동의 주기를 정하는 값 $m_i^2-m_j^2$.'], ['CP 대칭 깨짐', 'CP violation', '입자와 거울상 반입자의 반응률이 다른 현상.']],
  how: '섞임각 33.4°, 49.0°, 8.6°와 정상 질량 순서를 가정하고 세 상태의 식을 그대로 계산한다. 값은 최근 전역 분석의 중심값에 가까운 반올림 값이다.' },
];

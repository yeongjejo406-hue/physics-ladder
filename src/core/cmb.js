// 우주배경복사 온도 요동의 어림 계산: 단단히 묶인 광자–바리온 유체 + 유한한 두께의 마지막 산란면 + 적분 작스–볼페 효과
import { PI, sin, cos, sqrt, exp, log, abs, min, max, floor, range, asinh, sinh } from './util.js';
const T0 = 2.7255, H100 = 100 / 299792.458, WG = 2.4728e-5, FN = 0.2271 * 3.046, WR = WG * (1 + FN), RNU = FN / (1 + FN);
export const LS = [2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 75, 90, 110, 130, 150, 170, 185, 200, 215, 230, 245, 260, 280, 300, 325, 350, 375, 400, 425, 450, 475, 500, 520, 540, 560, 580, 605, 630, 660, 690, 720, 750, 780, 805, 830, 860, 890, 920, 960, 1000, 1040, 1080, 1120, 1160, 1200, 1250, 1300, 1350, 1400];
let BES = null; const DX = 0.25, XM = 2300;
// 구면 베셀 함수와 도함수의 표
export function bessel() {
  if (BES) return BES; const n = floor(XM / DX) + 2, J = LS.map(() => new Float32Array(n)), D = LS.map(() => new Float32Array(n)), E = LS.map(() => new Float32Array(n)), lm = LS.at(-1), idx = new Int32Array(lm + 2).fill(-1); LS.forEach((l, i) => { idx[l] = i; });
  for (let q = 1; q < n; q++) { const x = q * DX, put = (l, a, b) => { const i = idx[l]; if (i >= 0) { J[i][q] = a; const d = (D[i][q] = b - ((l + 1) / x) * a); E[i][q] = (a + 3 * ((-2 / x) * d - (1 - (l * (l + 1)) / (x * x)) * a)) / 4; } };
    const j0 = sin(x) / x, j1 = j0 / x - cos(x) / x; if (x > lm + 1) { let a = j0, b = j1; for (let l = 1; l <= lm; l++) { put(l, b, a); const c = ((2 * l + 1) / x) * b - a; a = b; b = c; } } else { const L = floor(x + 14 + 9 * Math.cbrt(x)), A = new Float64Array(L + 2); A[L + 1] = 0; A[L] = 1e-250; for (let l = L; l >= 1; l--) { A[l - 1] = ((2 * l + 1) / x) * A[l] - A[l + 1]; if (abs(A[l - 1]) > 1e200) { for (let m = l - 1; m <= L; m++) A[m] *= 1e-200; } } const s = abs(j0) > abs(j1) ? j0 / A[0] : j1 / A[1]; for (let l = 1; l <= min(L, lm); l++) put(l, A[l] * s, A[l - 1] * s); } }
  return (BES = { J, D, E });
}
// 배경 우주와 재결합
export function background(p) {
  const wm = p.wb + p.wc, h2 = p.h * p.h, wk = p.Ok * h2, wl = h2 - wm - WR - wk, cH = (a) => H100 * sqrt(max(1e-12, WR / a / a + wm / a + wk + wl * a * a)); // 공형 허블율 (1/Mpc)
  const eta = (a0, a1, n = 400) => { const u0 = log(a0), u1 = log(a1), h = (u1 - u0) / n; let s = 0; for (let i = 0; i <= n; i++) { const a = exp(u0 + i * h); s += (i === 0 || i === n ? 1 : i % 2 ? 4 : 2) / cH(a); } return (s * h) / 3; }, e0 = (a) => (2 / (H100 * wm)) * (sqrt(wm * a + WR) - sqrt(WR)); // 물질과 복사만 있을 때
  const nH0 = 0.755 * 11.224 * p.wb, sT = 6.6524587e-29, Mpc = 3.0856776e22, c = 299792458, k = 1.380649e-23, h = 6.62607015e-34, me = 9.1093837e-31, eI = 13.605693 * 1.602176634e-19;
  const saha = (T) => ((2 * PI * me * k * T) / (h * h)) ** 1.5 * exp(-eI / (k * T)), rhs = (z, x) => { const T = T0 * (1 + z), n = nH0 * (1 + z) ** 3, H = (cH(1 / (1 + z)) * (1 + z) * c) / Mpc, t = T / 1e4, al = (1.14 * 4.309e-19 * t ** -0.6166) / (1 + 0.6703 * t ** 0.53), be = al * ((2 * PI * me * k * T) / (h * h)) ** 1.5 * exp(-eI / 4 / (k * T)), K = 121.567e-9 ** 3 / (8 * PI * H), C = (1 + K * 8.2246 * n * (1 - x)) / (1 + K * (8.2246 + be) * n * (1 - x)); return (C / (H * (1 + z))) * (al * n * x * x - al * saha(T) * (1 - x)); };
  const Z = [], X = []; let x = 1; for (let z = 1800; z >= 200; z -= 2) { const S = saha(T0 * (1 + z)) / (nH0 * (1 + z) ** 3), xs = (2 * S) / (S + sqrt(S * S + 4 * S)); if (xs > 0.985) x = xs; else { let zz = z + 2; for (let i = 0; i < 8; i++) { const d = -0.25, k1 = rhs(zz, x), k2 = rhs(zz + d / 2, x + (d / 2) * k1), k3 = rhs(zz + d / 2, x + (d / 2) * k2), k4 = rhs(zz + d, x + d * k3); x += (d / 6) * (k1 + 2 * k2 + 2 * k3 + k4); zz += d; } } Z.push(z); X.push(x); }
  // 광학적 깊이, 가시 함수, 확산 거리
  const dt = Z.map((z, i) => X[i] * nH0 * (1 + z) ** 2 * sT * Mpc), et = Z.map((z) => e0(1 / (1 + z))), n = Z.length, tau = new Float64Array(n); for (let i = n - 2; i >= 0; i--) tau[i] = tau[i + 1] + ((dt[i] + dt[i + 1]) / 2) * (et[i + 1] - et[i]);
  const g = Z.map((z, i) => dt[i] * exp(-tau[i])), Rb = (a) => (3 * p.wb * a) / (4 * WG), dD = (a, d) => { const R = Rb(a); return (R * R / (1 + R) + 16 / 15) / (6 * (1 + R) * d); }; let kd = 0; for (let i = 0; i < 400; i++) { const a0 = (1 / 1801) * (i / 400), a1 = (1 / 1801) * ((i + 1) / 400), a = (a0 + a1) / 2; kd += dD(a, nH0 * 1.08 / a / a * sT * Mpc) * (e0(a1) - e0(a0)); } const KD = new Float64Array(n); KD[0] = kd; for (let i = 1; i < n; i++) KD[i] = KD[i - 1] + ((dD(1 / (1 + Z[i]), dt[i]) + dD(1 / (1 + Z[i - 1]), dt[i - 1])) / 2) * (et[i] - et[i - 1]);
  let m = 0; for (let i = 0; i < n; i++) if (g[i] > g[m]) m = i; const zs = Z[m], as = 1 / (1 + zs), es = et[m]; let rs = 0; for (let i = 0; i < 400; i++) { const a0 = (as * i) / 400, a1 = (as * (i + 1)) / 400; rs += (e0(a1) - e0(a0)) / sqrt(3 * (1 + Rb((a0 + a1) / 2))); }
  const chi = eta(as, 1, 800), ch = chi * H100 * sqrt(abs(wk)), DA = abs(wk) < 1e-7 ? chi : wk > 0 ? (chi * sinh(ch)) / ch : (chi * sin(ch)) / ch; let age = 0; for (let i = 0; i < 2000; i++) { const a = (i + 0.5) / 2000; age += 1 / 2000 / cH(a); }
  return { p, wm, wl, wk, cH, e0, Rb, Z, et, g, KD, tau, dt, n0: nH0 * sT * Mpc, zs, as, es, rs, chi, DA, lA: (PI * DA) / rs, age: (age * 3.2616) / 1000, eta0: es + chi };
}
// 한 파수의 요동을 처음부터 a = 1/40까지 적분한다. 재결합 전(z > 1500)에는 단단히 묶인 근사(1차), 그 뒤에는 톰슨 산란을 넣은 볼츠만 계층을 쓴다
const LG = 8, LN = 6, NV = 7 + (LG - 1) + 2 + (LN - 1), OG = 5, ON = 7 + LG - 1; // u: φ δc θc δb θb δγ θγ F2..F8 | δν θν F2..F6
export function mode(b, k, out) {
  const { p, cH, Rb } = b, wb = p.wb, wc = p.wc, G = 1.5 * H100 * H100, N = NV, y = new Float64Array(N), aOf = (e) => { const q = (H100 * b.wm * e) / 2 + sqrt(WR); return (q * q - WR) / b.wm; }, k2 = k * k, nz = b.Z.length;
  const td = (a) => { const z = 1 / a - 1; if (z >= 1800) return (b.n0 * 1.08) / a / a; const u = (1800 - z) / 2, i = u | 0; if (i >= nz - 1) return 0; return b.dt[i] + (b.dt[i + 1] - b.dt[i]) * (u - i); };
  let e = min(0.05 / k, 1), tight = true, ps = 0, dph = 0; const psi0 = 10 / (15 + 4 * RNU), dg = -2 * psi0, th = 0.5 * k2 * e * psi0; y[0] = psi0 * (1 + 0.4 * RNU); y[1] = y[3] = 0.75 * dg; y[2] = y[4] = y[6] = y[ON + 1] = th; y[OG] = y[ON] = dg; y[ON + 2] = (2 / 15) * (k * e) ** 2 * psi0;
  const f = (e1, u, r) => {
    const a = aOf(e1), H = cH(a), gm = G / a, gr = (G / a / a) * WG, gn = gr * FN, t1 = td(a), R = Rb(a), tc = tight ? 1 / t1 : 0; if (tight) { u[7] = (32 / 45) * u[6] * tc; u[4] = u[6] - ((H * u[6] + (k2 * u[5]) / 4) * tc * R) / (1 + R); }
    ps = u[0] - (2 / k2) * (gr * u[7] + gn * u[ON + 2]); dph = k < 1.5 * H ? -H * ps - (k2 * u[0] + gm * (wc * u[1] + wb * u[3]) + gr * u[5] + gn * u[ON]) / (3 * H) : -H * ps + (1 / k2) * (gm * (wc * u[2] + wb * u[4]) + (4 / 3) * (gr * u[6] + gn * u[ON + 1]));
    r[0] = dph; r[1] = -u[2] + 3 * dph; r[2] = -H * u[2] + k2 * ps; r[3] = -u[4] + 3 * dph; r[5] = (-4 / 3) * u[6] + 4 * dph;
    if (tight) { r[6] = (-H * R * u[6] + (k2 * u[5]) / 4 - k2 * tc * u[6] * (16 / 45 + (R * R) / (3 * (1 + R)))) / (1 + R) + k2 * ps; r[4] = 0; for (let i = 7; i < ON; i++) r[i] = 0; }
    else { r[6] = k2 * (u[5] / 4 - u[7] / 2) + k2 * ps + t1 * (u[4] - u[6]); r[4] = -H * u[4] + k2 * ps + (t1 / R) * (u[6] - u[4]); hier(u, r, OG, LG, k, e1, t1); }
    r[ON] = (-4 / 3) * u[ON + 1] + 4 * dph; r[ON + 1] = k2 * (u[ON] / 4 - u[ON + 2] / 2) + k2 * ps; hier(u, r, ON, LN, k, e1, 0);
  };
  const [K1, K2, K3, K4, t] = [0, 1, 2, 3, 4].map(() => new Float64Array(N)), stepTo = (e1) => { while (e < e1 - 1e-9) { const a = aOf(e), h = min(e1 - e, 0.55 / k, 0.12 * e, tight ? 1e9 : 2.1 / (td(a) * (1 + 1 / Rb(a)) + 1e-9)); f(e, y, K1); for (let i = 0; i < N; i++) t[i] = y[i] + (h / 2) * K1[i]; f(e + h / 2, t, K2); for (let i = 0; i < N; i++) t[i] = y[i] + (h / 2) * K2[i]; f(e + h / 2, t, K3); for (let i = 0; i < N; i++) t[i] = y[i] + h * K3[i]; f(e + h, t, K4); for (let i = 0; i < N; i++) y[i] += (h / 6) * (K1[i] + 2 * K2[i] + 2 * K3[i] + K4[i]); e += h; } f(e, y, K1); };
  stepTo(b.e0(1 / 1501)); tight = false; const S0 = [], S1 = [], S2 = [], I = []; let last = null, i = 0, j = 0; const ns = out.src.length, ni = k < out.kI ? out.isw.length : 0;
  while (i < ns || j < ni) { const es = i < ns ? out.src[i].e : 1e9, ei = j < ni ? out.isw[j].e : 1e9; if (es <= ei) { stepTo(es); S0.push(y[5] / 4 + ps); S1.push(y[4] / k); S2.push(0.625 * y[7]); i++; } else { stepTo(ei); const v = y[0] + ps; if (last != null) I.push((v - last) * out.isw[j].v); last = v; j++; } }
  if (ni) I.push(last); return { S0, S1, S2, I };
}
function hier(u, r, o, L, k, e, t) { // o: δ의 자리. θ는 o+1, F2..F_L은 o+2..o+L
  r[o + 2] = (8 / 15) * u[o + 1] - (3 / 5) * k * u[o + 3] - 0.75 * t * u[o + 2]; for (let l = 3; l < L; l++) r[o + l] = (k / (2 * l + 1)) * (l * u[o + l - 1] - (l + 1) * u[o + l + 1]) - t * u[o + l]; r[o + L] = k * u[o + L - 1] - ((L + 1) / e + t) * u[o + L];
}
// 여러 프레임에 나누어 계산할 수 있는 제너레이터. 결과: { l, D(µK²) }
export function* spectrum(p) {
  const b = background(p), out = { src: [], isw: [], kI: 0.05 }; // 가시 함수의 표본
  const n = b.Z.length; let gm = 0; for (let i = 0; i < n; i++) gm = max(gm, b.g[i]); let i0 = 0, i1 = n - 1; while (b.g[i0] < 0.004 * gm) i0++; while (b.g[i1] < 0.012 * gm) i1--; const NS = 26, E0 = b.et[i0], E1 = b.et[i1], at = (A, e) => { let i = 0; while (i < n - 2 && b.et[i + 1] < e) i++; const f = (e - b.et[i]) / (b.et[i + 1] - b.et[i]); return A[i] + (A[i + 1] - A[i]) * f; }; let sw = 0; for (let i = 0; i < NS; i++) { const e = E0 + ((E1 - E0) * (i + 0.5)) / NS; const w = at(b.g, e); sw += w; out.src.push({ e, w, kd: at(b.KD, e) }); } for (const s of out.src) s.w /= sw;
  const e60 = b.e0(1 / 40), NI = 34; { let q = 0; for (let i = 0; i <= NI; i++) { const e = E0 + (e60 - E0) * (i / NI) ** 1.6; out.isw.push({ e, v: i ? exp(-at(b.tau, (e + q) / 2)) : 1 }); q = e; } }
  // 늦은 적분 작스–볼페 효과: 퍼텐셜은 성장 인자/a에 비례
  const gr = []; { let I = 0, a = 1e-4; const M = 600; for (let i = 0; i <= M; i++) { const a1 = 1e-4 + ((1 - 1e-4) * i) / M; if (i) { const q = (a + a1) / 2; I += (a1 - a) / b.cH(q) ** 3; } a = a1; gr.push([a1, (b.cH(a1) / (a1 * a1)) * I]); } } const gA = (a) => { const i = min(599, max(0, floor(((a - 1e-4) / (1 - 1e-4)) * 600))), f = ((a - 1e-4) / (1 - 1e-4)) * 600 - i; return gr[i][1] + (gr[i + 1][1] - gr[i][1]) * f; }, late = []; { let a = 1 / 41, e = 0; const g0 = gA(a), N = 24; let u = b.eta0 - e60; for (let i = 1; i <= N; i++) { const a1 = 1 / 41 + (1 - 1 / 41) * (i / N), m = (a + a1) / 2, de = (a1 - a) / (m * b.cH(m)); late.push({ x: u - de / 2, d: (gA(a1) - gA(a)) / g0 }); u -= de; a = a1; } }
  yield { b };
  // 원천의 파수 격자
  const kM = LS.at(-1) * 1.12 / b.DA, KN = 170, K = range(KN, (i) => 2e-5 * (kM / 2e-5) ** (i / (KN - 1))); { const j = K.findIndex((k) => k > 0.004), c = K[j], m = KN - j; for (let i = j; i < KN; i++) K[i] = c + ((kM - c) * (i - j)) / (m - 1); } const M = []; for (let i = 0; i < KN; i++) { M.push(mode(b, K[i], out)); if (i % 24 === 23) yield { b }; }
  const { J, D, E } = bessel(); yield { b };
  // 촘촘한 파수 격자
  const F = []; { let k = 2e-5; while (k < kM) { const dk = max(1.5e-6, min(k * 0.04, 0.62 / b.eta0)); F.push([k, dk]); k += dk; } } const nf = F.length, NSs = out.src.length, s0 = new Float32Array(nf * NSs), s1 = new Float32Array(nf * NSs), s2 = new Float32Array(nf * NSs), nI = out.isw.length, sI = new Float32Array(nf * nI), W = new Float64Array(nf); let j = 0; const rat = b.DA / b.chi;
  for (let q = 0; q < nf; q++) { const [k, dk] = F[q], km = k + dk / 2; while (j < KN - 2 && K[j + 1] < km) j++; const f = (km - K[j]) / (K[j + 1] - K[j]), A = M[j], B = M[j + 1]; for (let s = 0; s < NSs; s++) { const o = out.src[s], w = o.w; s0[q * NSs + s] = w * (A.S0[s] + (B.S0[s] - A.S0[s]) * f); s1[q * NSs + s] = w * (A.S1[s] + (B.S1[s] - A.S1[s]) * f); s2[q * NSs + s] = w * (A.S2[s] + (B.S2[s] - A.S2[s]) * f); } if (B.I.length) for (let s = 0; s < nI; s++) sI[q * nI + s] = A.I[s] + (B.I[s] - A.I[s]) * f; W[q] = (p.As * (km / 0.05) ** (p.ns - 1) * dk) / km; }
  const R = { b, l: [], D: [] }, X0 = out.src.map((s) => (b.eta0 - s.e) * rat), XI = out.isw.slice(1).map((s, i) => (b.eta0 - (s.e + out.isw[i].e) / 2) * rat), XL = late.map((s) => s.x * rat), n0 = 1 / DX;
  for (let li = 0; li < LS.length; li++) { const l = LS[li], Jl = J[li], Dl = D[li], El = E[li], kmin = max(0, l - 2.2 * Math.cbrt(l) * 2.2 - 6) / b.DA; let S = 0; for (let q = 0; q < nf; q++) { const km = F[q][0] + F[q][1] / 2; if (km < kmin * 0.9) continue; let v = 0; for (let s = 0; s < NSs; s++) { const x = km * X0[s] * n0, i = x | 0, f = x - i; if (i >= Jl.length - 1) continue; v += s0[q * NSs + s] * (Jl[i] + (Jl[i + 1] - Jl[i]) * f) + s1[q * NSs + s] * (Dl[i] + (Dl[i + 1] - Dl[i]) * f) + s2[q * NSs + s] * (El[i] + (El[i + 1] - El[i]) * f); } if (km < out.kI && l < 700) { for (let s = 0; s < nI - 1; s++) { const x = km * XI[s] * n0, i = x | 0, f = x - i; if (i < Jl.length - 1) v += sI[q * nI + s] * (Jl[i] + (Jl[i + 1] - Jl[i]) * f); } if (l < 80) { const e = sI[q * nI + nI - 1]; for (const s of XL.keys()) { const x = km * XL[s] * n0, i = x | 0, f = x - i; if (i < Jl.length - 1) v += e * late[s].d * (Jl[i] + (Jl[i + 1] - Jl[i]) * f); } } } S += W[q] * v * v; } R.l.push(l); R.D.push(2 * l * (l + 1) * S * (T0 * 1e6) ** 2 * (l > 15 ? exp(-2 * p.tr) : 1 - (1 - exp(-2 * p.tr)) * (l / 15))); if (li % 4 === 3) yield R; }
  R.done = true; return R;
}

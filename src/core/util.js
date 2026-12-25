// 수학·수치 해석 공통 함수
export const { PI, sin, cos, tan, asin, acos, atan, atan2, sinh, cosh, tanh, asinh, sqrt, abs, exp, log, log10, log2, min, max, floor, ceil, round, hypot, pow, sign, random } = Math;
export const TAU = 2 * PI, DEG = PI / 180;
export const clamp = (x, a, b) => (x < a ? a : x > b ? b : x);
export const lerp = (a, b, t) => a + (b - a) * t;
export const mod = (a, n) => ((a % n) + n) % n;
export const range = (n, f = (i) => i) => Array.from({ length: n }, (_, i) => f(i));
export const lin = (a, b, n) => range(n, (i) => a + ((b - a) * i) / (n - 1));
export const sum = (a) => a.reduce((x, y) => x + y, 0);

// 4차 룽게-쿠타 (새 배열 반환)
export function rk4(y, f, h, t = 0) {
  const n = y.length, k1 = f(y, t), a = new Array(n);
  for (let i = 0; i < n; i++) a[i] = y[i] + (h / 2) * k1[i];
  const k2 = f(a, t + h / 2), b = new Array(n);
  for (let i = 0; i < n; i++) b[i] = y[i] + (h / 2) * k2[i];
  const k3 = f(b, t + h / 2), c = new Array(n);
  for (let i = 0; i < n; i++) c[i] = y[i] + h * k3[i];
  const k4 = f(c, t + h), r = new Array(n);
  for (let i = 0; i < n; i++) r[i] = y[i] + (h / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
  return r;
}
// 구간 이분법
export function bisect(f, a, b, n = 60) {
  let fa = f(a);
  for (let i = 0; i < n; i++) { const m = (a + b) / 2, fm = f(m); if (fa * fm <= 0) b = m; else { a = m; fa = fm; } }
  return (a + b) / 2;
}
// 재현 가능한 난수
export class RNG {
  constructor(seed = 1) { this.s = seed >>> 0; }
  u() { let t = (this.s += 0x6d2b79f5); t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }
  n() { return sqrt(-2 * log(1 - this.u())) * cos(TAU * this.u()); }
  i(n) { return floor(this.u() * n); }
}
// 복소 FFT (제자리, 길이 2의 거듭제곱). inv=true 이면 1/N 포함
const TW = {};
export function fft(re, im, inv = false, off = 0, n = re.length, st = 1) {
  if (!TW[n]) { const c = new Float64Array(n / 2), s = new Float64Array(n / 2); for (let i = 0; i < n / 2; i++) { c[i] = cos((TAU * i) / n); s[i] = sin((TAU * i) / n); } TW[n] = [c, s]; }
  const [wc, ws] = TW[n];
  for (let i = 1, j = 0; i < n; i++) { let b = n >> 1; for (; j & b; b >>= 1) j ^= b; j ^= b; if (i < j) { const p = off + i * st, q = off + j * st; let t = re[p]; re[p] = re[q]; re[q] = t; t = im[p]; im[p] = im[q]; im[q] = t; } }
  for (let len = 2; len <= n; len <<= 1) {
    const h = len >> 1, k = n / len;
    for (let i = 0; i < n; i += len) for (let j = 0; j < h; j++) {
      const c = wc[j * k], s = inv ? ws[j * k] : -ws[j * k], p = off + (i + j) * st, q = off + (i + j + h) * st;
      const xr = re[q] * c - im[q] * s, xi = re[q] * s + im[q] * c;
      re[q] = re[p] - xr; im[q] = im[p] - xi; re[p] += xr; im[p] += xi;
    }
  }
  if (inv) for (let i = 0; i < n; i++) { re[off + i * st] /= n; im[off + i * st] /= n; }
}
export function fft2(re, im, n, inv = false) { for (let r = 0; r < n; r++) fft(re, im, inv, r * n, n, 1); for (let c = 0; c < n; c++) fft(re, im, inv, c, n, n); }

// 대칭 삼중대각 행렬의 고윳값·고유벡터 (QL 음적 이동)
export function eigTri(d, e, vec = true) {
  const n = d.length; d = Float64Array.from(d); const ee = new Float64Array(n); for (let i = 0; i < n - 1; i++) ee[i] = e[i];
  const z = vec ? range(n, (i) => { const r = new Float64Array(n); r[i] = 1; return r; }) : null;
  for (let l = 0; l < n; l++) for (let it = 0; it < 60; it++) {
    let m = l; for (; m < n - 1; m++) { const dd = abs(d[m]) + abs(d[m + 1]); if (abs(ee[m]) <= 1e-15 * dd || (dd === 0 && abs(ee[m]) < 1e-300)) break; }
    if (m === l) break;
    let g = (d[l + 1] - d[l]) / (2 * ee[l]), r = hypot(g, 1); g = d[m] - d[l] + ee[l] / (g + (g >= 0 ? abs(r) : -abs(r)));
    let s = 1, c = 1, p = 0, i;
    for (i = m - 1; i >= l; i--) {
      let f = s * ee[i]; const b = c * ee[i]; r = hypot(f, g); ee[i + 1] = r;
      if (r === 0) { d[i + 1] -= p; ee[m] = 0; break; }
      s = f / r; c = g / r; g = d[i + 1] - p; r = (d[i] - g) * s + 2 * c * b; p = s * r; d[i + 1] = g + p; g = c * r - b;
      if (z) for (let k = 0; k < n; k++) { f = z[k][i + 1]; z[k][i + 1] = s * z[k][i] + c * f; z[k][i] = c * z[k][i] - s * f; }
    }
    if (r === 0 && i >= l) continue;
    d[l] -= p; ee[l] = g; ee[m] = 0;
  }
  const o = range(n).sort((a, b) => d[a] - d[b]);
  return { val: o.map((i) => d[i]), vec: z ? o.map((i) => z.map((r) => r[i])) : null };
}

// 숫자 표기
export const fx = (x, d = 1) => { if (!isFinite(x)) return x > 0 ? '∞' : x < 0 ? '−∞' : '–'; let s = x.toFixed(d); if (/^-0(\.0*)?$/.test(s)) s = s.slice(1); return s.replace('-', '−'); };
export const sig = (x, n = 3) => {
  if (!isFinite(x)) return fx(x); if (x === 0) return '0';
  const e = floor(log10(abs(x)) + 1e-12);
  if (e >= 5 || e <= -4) { let m = x / 10 ** e; if (abs(+m.toFixed(n - 1)) >= 10) { m /= 10; return `${fx(m, n - 1)}×10^{${String(e + 1).replace('-', '−')}}`; } return `${fx(m, n - 1)}×10^{${String(e).replace('-', '−')}}`; }
  return fx(x, max(0, n - 1 - e));
};
// 3차원 정사영 카메라
export const cam = (yaw, pitch) => { const cy = cos(yaw), sy = sin(yaw), cp = cos(pitch), sp = sin(pitch); return (x, y, z) => { const X = cy * x + sy * y, Y = -sy * x + cy * y; return [X, cp * z + sp * Y, cp * Y - sp * z]; }; }; // [오른쪽, 위, 깊이]
// 가시광 파장(nm) → 근사 RGB
export function nm2rgb(w, gam = 0.8) {
  let r = 0, g = 0, b = 0;
  if (w >= 380 && w < 440) { r = -(w - 440) / 60; b = 1; } else if (w < 490 && w >= 440) { g = (w - 440) / 50; b = 1; } else if (w < 510 && w >= 490) { g = 1; b = -(w - 510) / 20; } else if (w < 580 && w >= 510) { r = (w - 510) / 70; g = 1; } else if (w < 645 && w >= 580) { r = 1; g = -(w - 645) / 65; } else if (w <= 780 && w >= 645) r = 1;
  let f = w < 380 || w > 780 ? 0 : w < 420 ? 0.3 + (0.7 * (w - 380)) / 40 : w > 700 ? 0.3 + (0.7 * (780 - w)) / 80 : 1;
  const q = (c) => round(255 * pow(max(0, c) * f, gam)); return [q(r), q(g), q(b)];
}
export const css = (a, al = 1) => `rgba(${a[0]},${a[1]},${a[2]},${al})`;

// 캔버스 그리기 도구: 색 이름, 화살표, 그래프, 2차원 장
import { min, max, floor, ceil, round, abs, log10, hypot, cos, sin, atan2, PI, TAU, clamp } from './util.js';
const FONT = `'Sadari',system-ui,'Apple SD Gothic Neo','Noto Sans KR',sans-serif`;
const KEYS = ['stage', 'ink', 'sub', 'line', 'grid', 's1', 's2', 's3', 's4', 's5', 's6', 's7', 's8', 'lv1', 'lv2', 'lv3', 'lv4'];
export const C = { rgb: {}, dark: false, lut: {} };
const hex = (h) => { h = h.trim().replace('#', ''); if (h.length === 3) h = [...h].map((x) => x + x).join(''); return [0, 2, 4].map((i) => parseInt(h.slice(i, i + 2), 16)); };
const mixLut = (stops) => { const L = new Uint8ClampedArray(256 * 3); for (let i = 0; i < 256; i++) { const u = (i / 255) * (stops.length - 1), k = min(stops.length - 2, floor(u)), f = u - k; for (let c = 0; c < 3; c++) L[i * 3 + c] = stops[k][c] + (stops[k + 1][c] - stops[k][c]) * f; } return L; };
export function readTheme() {
  const st = getComputedStyle(document.documentElement); for (const k of KEYS) C.rgb[k] = hex(st.getPropertyValue('--' + k));
  C.dark = document.documentElement.dataset.theme === 'dark'; const h = (a) => a.map(hex);
  C.lut = C.dark
    ? { seq: mixLut(h(['#000000', '#0b2b57', '#1757ac', '#338ced', '#9dc8f7', '#ffffff'])), div: mixLut(h(['#cfe5ff', '#4b9bf0', '#134a93', '#000000', '#97231f', '#f2635c', '#ffd9d4'])), hot: mixLut(h(['#000000', '#5a0f12', '#c93a1d', '#f5a11c', '#fff3c4'])) }
    : { seq: mixLut(h(['#ffffff', '#cce3fd', '#84b9f3', '#338ced', '#1757ac', '#0b2b57'])), div: mixLut(h(['#0b2b57', '#2370cd', '#9dc8f7', '#ffffff', '#f6b0aa', '#d63a35', '#6d1210'])), hot: mixLut(h(['#ffffff', '#fbd9a0', '#f39a3a', '#cc3f1f', '#5a0f12'])) };
}
export function col(c) { if (!c) return null; const [n, a] = c.split('/'); const v = C.rgb[n]; if (!v) return c; return a ? `rgba(${v[0]},${v[1]},${v[2]},${+a / 100})` : `rgb(${v[0]},${v[1]},${v[2]})`; }
export const nice = (span, n) => { const r = span / max(1, n), e = 10 ** floor(log10(r)), m = r / e; return (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * e; };
const tick = (v, st) => { const a = abs(v); if (a !== 0 && (a >= 1e5 || a < 1e-3)) { const e = floor(log10(a) + 1e-9), m = v / 10 ** e; return (abs(m - 1) < 1e-9 ? '' : m.toFixed(abs(m - round(m)) < 1e-6 ? 0 : 1).replace('-', '−') + '×') + `10^{${String(e).replace('-', '−')}}`; } return v.toFixed(max(0, -floor(log10(st) + 1e-9))).replace('-', '−'); };
const parts = (s) => { const o = []; let i = 0, b = ''; while (i < s.length) { const ch = s[i]; if ((ch === '_' || ch === '^') && i + 1 < s.length) { if (b) o.push([b, 0]); b = ''; let t; if (s[i + 1] === '{') { const j = s.indexOf('}', i); t = s.slice(i + 2, j); i = j + 1; } else { t = s[i + 1]; i += 2; } o.push([t, ch === '_' ? -1 : 1]); } else { b += ch; i++; } } if (b) o.push([b, 0]); return o; };

export class G {
  constructor(cv) { this.cv = cv; this.c = cv.getContext('2d'); this.off = {}; }
  size(W, H, d) { this.W = W; this.H = H; this.d = d; this.cv.width = round(W * d); this.cv.height = round(H * d); this.nar = W < 560; }
  clear(c = 'stage') { const x = this.c; x.setTransform(this.d, 0, 0, this.d, 0, 0); x.globalAlpha = 1; x.setLineDash([]); x.lineCap = 'round'; x.lineJoin = 'round'; x.fillStyle = col(c); x.fillRect(0, 0, this.W, this.H); }
  // 배치
  get R() { const p = this.nar ? 10 : 16; return { x: p, y: p, w: this.W - 2 * p, h: this.H - 2 * p }; }
  rows(r, f, gap = 14) { const t = f.reduce((a, b) => a + b, 0), H = r.h - gap * (f.length - 1); let y = r.y; return f.map((k) => { const h = (H * k) / t, o = { x: r.x, y, w: r.w, h }; y += h + gap; return o; }); }
  cols(r, f, gap = 18) { const t = f.reduce((a, b) => a + b, 0), W = r.w - gap * (f.length - 1); let x = r.x; return f.map((k) => { const w = (W * k) / t, o = { x, y: r.y, w, h: r.h }; x += w + gap; return o; }); }
  split(f = 0.55, gap) { return this.nar ? this.rows(this.R, [f, 1 - f], gap ?? 12) : this.cols(this.R, [f, 1 - f], gap ?? 22); }
  // 기본 도형
  ln(x1, y1, x2, y2, c = 'ink', w = 1.5, dash) { const x = this.c; x.strokeStyle = col(c); x.lineWidth = w; if (dash) x.setLineDash(dash); x.beginPath(); x.moveTo(x1, y1); x.lineTo(x2, y2); x.stroke(); if (dash) x.setLineDash([]); }
  pl(p, c = 'ink', w = 1.5, o = {}) { if (p.length < 2) return; const x = this.c; x.beginPath(); let up = true; for (const q of p) { if (!isFinite(q[0]) || !isFinite(q[1])) { up = true; continue; } if (up) { x.moveTo(q[0], q[1]); up = false; } else x.lineTo(q[0], q[1]); } if (o.close) x.closePath(); if (o.fill) { x.fillStyle = col(o.fill); x.fill(); } if (c) { if (o.dash) x.setLineDash(o.dash); x.strokeStyle = col(c); x.lineWidth = w; x.stroke(); x.setLineDash([]); } }
  ci(cx, cy, r, f, s, w = 1.5) { const x = this.c; x.beginPath(); x.arc(cx, cy, max(0, r), 0, TAU); if (f) { x.fillStyle = col(f); x.fill(); } if (s) { x.strokeStyle = col(s); x.lineWidth = w; x.stroke(); } }
  el(cx, cy, rx, ry, rot, f, s, w = 1.5) { const x = this.c; x.beginPath(); x.ellipse(cx, cy, max(0, rx), max(0, ry), rot, 0, TAU); if (f) { x.fillStyle = col(f); x.fill(); } if (s) { x.strokeStyle = col(s); x.lineWidth = w; x.stroke(); } }
  arc(cx, cy, r, a, b, c = 'ink', w = 1.5, dash) { const x = this.c; x.beginPath(); x.arc(cx, cy, max(0, r), min(a, b), max(a, b)); x.strokeStyle = col(c); x.lineWidth = w; if (dash) x.setLineDash(dash); x.stroke(); x.setLineDash([]); }
  re(a, b, w, h, f, s, lw = 1.5, rad = 0) { const x = this.c; if (h < 0) { b += h; h = -h; } if (w < 0) { a += w; w = -w; } x.beginPath(); if (rad) x.roundRect(a, b, w, h, min(rad, w / 2, h / 2)); else x.rect(a, b, w, h); if (f) { x.fillStyle = col(f); x.fill(); } if (s) { x.strokeStyle = col(s); x.lineWidth = lw; x.stroke(); } }
  ar(x1, y1, x2, y2, c = 'ink', w = 2, label, lc) { const L = hypot(x2 - x1, y2 - y1); if (!(L > 1.5)) return; const a = atan2(y2 - y1, x2 - x1), h = min(4 + w * 2.6, L * 0.6), x = this.c; x.strokeStyle = x.fillStyle = col(c); x.lineWidth = w; x.beginPath(); x.moveTo(x1, y1); x.lineTo(x2 - h * 0.7 * cos(a), y2 - h * 0.7 * sin(a)); x.stroke(); x.beginPath(); x.moveTo(x2, y2); x.lineTo(x2 - h * cos(a - 0.42), y2 - h * sin(a - 0.42)); x.lineTo(x2 - h * cos(a + 0.42), y2 - h * sin(a + 0.42)); x.closePath(); x.fill(); if (label) { const lx = x2 + 11 * cos(a), ly = y2 + 11 * sin(a); this.tx(label, lx, ly, lc || 'ink', 12, abs(cos(a)) < 0.4 ? 'center' : cos(a) > 0 ? 'left' : 'right', 'middle', 600); } }
  // 글자: _{} ^{} 첨자 지원
  tx(s, X, Y, c = 'ink', size = 12, al = 'left', base = 'middle', wt = 400, bg) {
    const x = this.c; s = String(s); const f = (z) => `${wt} ${z}px ${FONT}`; const P = /[_^]/.test(s) ? parts(s) : [[s, 0]]; const z2 = max(8.5, size * 0.72);
    let W = 0; const ws = P.map(([t, k]) => { x.font = f(k ? z2 : size); const w = x.measureText(t).width; W += w; return w; });
    let px = al === 'center' ? X - W / 2 : al === 'right' ? X - W : X; px = clamp(px, 2, max(2, this.W - W - 2));
    if (bg) { x.fillStyle = col(bg === true ? 'stage/82' : bg); const h = size + 6; x.fillRect(px - 3, base === 'middle' ? Y - h / 2 : base === 'top' ? Y - 2 : Y - size - 1, W + 6, h); }
    x.textAlign = 'left'; x.textBaseline = base === 'middle' ? 'middle' : base === 'top' ? 'top' : 'alphabetic'; x.fillStyle = col(c);
    P.forEach(([t, k], i) => { x.font = f(k ? z2 : size); x.fillText(t, px, Y + (k === 1 ? -size * 0.36 : k === -1 ? size * 0.24 : 0)); px += ws[i]; }); return W;
  }
  clip(r, fn) { const x = this.c; x.save(); x.beginPath(); x.rect(r.x, r.y, r.w, r.h); x.clip(); fn(); x.restore(); }
  al(a, fn) { const x = this.c, o = x.globalAlpha; x.globalAlpha = a; fn(); x.globalAlpha = o; }
  // 범례: [[이름, 색, 점선?], ...]
  leg(items, X, Y, al = 'left', vert = false) { const x = this.c; x.font = `400 12px ${FONT}`; const w = items.map((i) => 22 + x.measureText(i[0].replace(/[_^{}]/g, '')).width + 12); let px = al === 'right' ? X - (vert ? max(...w) : w.reduce((a, b) => a + b, 0)) + 12 : X, py = Y; if (al === 'right' && !vert && this.lab && abs(py - this.lab[1]) < 9 && px < this.lab[0] + 10) py += 21; items.forEach((it, i) => { this.ln(px, py, px + 15, py, it[1], 3, it[2] ? [4, 4] : null); this.tx(it[0], px + 20, py, 'ink', 12, 'left', 'middle', 400, true); if (vert) py += 17; else px += w[i]; }); }
  // 2차원 배열을 색으로
  field(a, nx, ny, r, o = {}) {
    const k = nx + 'x' + ny; let f = this.off[k]; if (!f) { const cv = document.createElement('canvas'); cv.width = nx; cv.height = ny; const cx = cv.getContext('2d'); f = this.off[k] = { cv, cx, im: cx.createImageData(nx, ny) }; }
    const d = f.im.data, L = C.lut[o.map || 'seq'], lo = o.lo ?? 0, hi = o.hi ?? 1, s = 255 / (hi - lo), fl = o.flip !== false;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const v = a[(fl ? ny - 1 - j : j) * nx + i], q = (j * nx + i) * 4; let t = ((v - lo) * s) | 0; t = t < 0 ? 0 : t > 255 ? 255 : t; t *= 3; d[q] = L[t]; d[q + 1] = L[t + 1]; d[q + 2] = L[t + 2]; d[q + 3] = 255; }
    if (o.paint) o.paint(d, nx, ny); f.cx.putImageData(f.im, 0, 0); const x = this.c; x.imageSmoothingEnabled = o.smooth !== false; x.imageSmoothingQuality = 'high'; x.drawImage(f.cv, r.x, r.y, r.w, r.h);
  }
  // 그래프 틀과 좌표 변환
  plot(r, o) { return new V(this, r, o); }
  view(r, x, y, eq = true) { return new V(this, r, { x, y, eq, bare: true }); }
}

export class V {
  constructor(g, r, o) {
    this.g = g; this.o = o; let [x0, x1] = o.x, [y0, y1] = o.y; if (x0 === x1) x1 = x0 + 1; if (y0 === y1) y1 = y0 + 1;
    const p = o.bare ? [0, 0, 0, 0] : o.pad || [o.yl ? 20 : 8, 10, o.xl ? 33 : 19, o.noy ? 8 : 38]; const b = (this.b = { x: r.x + p[3], y: r.y + p[0], w: r.w - p[1] - p[3], h: r.h - p[0] - p[2] });
    if (o.eq) { const s = min(b.w / (x1 - x0), b.h / (y1 - y0)), cx = (x0 + x1) / 2, cy = (y0 + y1) / 2; x0 = cx - b.w / s / 2; x1 = cx + b.w / s / 2; if (o.base) y1 = y0 + b.h / s; else { y0 = cy - b.h / s / 2; y1 = cy + b.h / s / 2; } if (o.left) { x1 = x1 - x0 + o.x[0]; x0 = o.x[0]; } }
    Object.assign(this, { x0, x1, y0, y1, sx: b.w / (x1 - x0), sy: b.h / (y1 - y0) }); if (!o.bare) this.axes();
  }
  X = (v) => this.b.x + (v - this.x0) * this.sx; Y = (v) => this.b.y + this.b.h - (v - this.y0) * this.sy;
  ix = (p) => this.x0 + (p - this.b.x) / this.sx; iy = (p) => this.y0 + (this.b.y + this.b.h - p) / this.sy;
  in(px, py, m = 0) { const b = this.b; return px >= b.x - m && px <= b.x + b.w + m && py >= b.y - m && py <= b.y + b.h + m; }
  axes() {
    const { g, b, o } = this; const nx = o.nx || max(2, round(b.w / 70)), ny = o.ny || max(2, round(b.h / 38)); const stx = nice(this.x1 - this.x0, nx), sty = nice(this.y1 - this.y0, ny);
    const tx = o.xt || (() => { const a = []; for (let v = ceil(this.x0 / stx - 1e-9) * stx; v <= this.x1 + stx * 1e-6; v += stx) a.push([abs(v) < stx * 1e-9 ? 0 : v]); return a; })();
    const ty = o.yt || (() => { const a = []; for (let v = ceil(this.y0 / sty - 1e-9) * sty; v <= this.y1 + sty * 1e-6; v += sty) a.push([abs(v) < sty * 1e-9 ? 0 : v]); return a; })();
    for (const [v, l] of tx) { const X = this.X(v); g.ln(X, b.y, X, b.y + b.h, 'grid', 1); g.tx(l ?? tick(v, stx), X, b.y + b.h + 10, 'sub', 11, 'center'); }
    if (!o.noy) for (const [v, l] of ty) { const Y = this.Y(v); g.ln(b.x, Y, b.x + b.w, Y, 'grid', 1); g.tx(l ?? tick(v, sty), b.x - 6, Y, 'sub', 11, 'right'); }
    g.ln(b.x, b.y + b.h, b.x + b.w, b.y + b.h, 'line', 1.25); g.ln(b.x, b.y, b.x, b.y + b.h, 'line', 1.25);
    if (this.y0 < 0 && this.y1 > 0) g.ln(b.x, this.Y(0), b.x + b.w, this.Y(0), 'sub/60', 1); if (this.x0 < 0 && this.x1 > 0 && !o.xt) g.ln(this.X(0), b.y, this.X(0), b.y + b.h, 'sub/60', 1);
    if (o.xl) g.tx(o.xl, b.x + b.w, b.y + b.h + 25, 'sub', 11.5, 'right'); if (o.yl) { const lx = b.x - (o.noy ? 0 : 30); g.tx(o.yl, lx, b.y - 11, 'sub', 11.5, 'left'); g.c.font = `400 11.5px ${FONT}`; g.lab = [lx + g.c.measureText(o.yl.replace(/[_^{}]/g, '')).width, b.y - 11]; }
  }
  cl(fn) { this.g.clip({ x: this.b.x - 1, y: this.b.y - 1, w: this.b.w + 2, h: this.b.h + 2 }, fn); }
  cv(p, c = 's1', w = 2, dash, fill) { this.cl(() => this.g.pl(p.map((q) => [this.X(q[0]), this.Y(q[1])]), c, w, { dash, fill })); }
  fn(f, c = 's1', w = 2, dash, a = this.x0, b = this.x1) { const n = max(40, round((this.X(b) - this.X(a)) / 2)), p = []; for (let i = 0; i <= n; i++) { const x = a + ((b - a) * i) / n; p.push([x, f(x)]); } this.cv(p, c, w, dash); }
  area(f, c = 's1/25', a = this.x0, b = this.x1, base = 0) { const n = max(30, round((this.X(b) - this.X(a)) / 3)), p = [[this.X(a), this.Y(base)]]; for (let i = 0; i <= n; i++) { const x = a + ((b - a) * i) / n; p.push([this.X(x), this.Y(f(x))]); } p.push([this.X(b), this.Y(base)]); this.cl(() => this.g.pl(p, null, 0, { fill: c, close: true })); }
  dot(x, y, c = 's1', r = 5, label, al = 'left') { const X = this.X(x), Y = this.Y(y); this.g.ci(X, Y, r, c, 'stage', 2); if (label) this.g.tx(label, X + (al === 'left' ? r + 5 : al === 'right' ? -r - 5 : 0), Y - (al === 'center' ? r + 9 : 0), 'ink', 12, al, 'middle', 600, true); }
  vl(x, c = 'sub', label, dash = [4, 4], top = true) { const X = this.X(x); if (X < this.b.x - 1 || X > this.b.x + this.b.w + 1) return; this.g.ln(X, this.b.y, X, this.b.y + this.b.h, c, 1.25, dash); if (label) this.g.tx(label, X + 4, top ? this.b.y + 8 : this.b.y + this.b.h - 9, 'ink', 11.5, 'left', 'middle', 500, true); }
  hl(y, c = 'sub', label, dash = [4, 4], al = 'right') { const Y = this.Y(y); if (Y < this.b.y - 1 || Y > this.b.y + this.b.h + 1) return; this.g.ln(this.b.x, Y, this.b.x + this.b.w, Y, c, 1.25, dash); if (label) this.g.tx(label, al === 'right' ? this.b.x + this.b.w - 4 : this.b.x + 4, Y - 9, 'ink', 11.5, al, 'middle', 500, true); }
  tx(s, x, y, ...a) { this.g.tx(s, this.X(x), this.Y(y), ...a); }
}

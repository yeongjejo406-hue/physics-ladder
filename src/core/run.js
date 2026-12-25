// 시뮬레이션 실행기: 화면, 조작 도구, 시간 진행
import { G, readTheme } from './gfx.js';
import { mini } from './md.js';
import { clamp } from './util.js';
const el = (t, a = {}, ...k) => { const e = document.createElement(t); for (const [n, v] of Object.entries(a)) if (v != null && v !== false) n === 'html' ? (e.innerHTML = v) : n.startsWith('on') ? e.addEventListener(n.slice(2), v) : e.setAttribute(n, v === true ? '' : v); e.append(...k.filter((x) => x != null)); return e; };
const dec = (st) => { const s = String(st); return s.includes('e-') ? +s.split('e-')[1] : (s.split('.')[1] || '').length; };
// 매개변수 정의: [이름, 단위, 최소, 최대, 간격, 기본값, {fmt}] | [이름, 참/거짓] | [이름, {키:이름}, 기본값]
export const kind = (d) => (typeof d[1] === 'boolean' ? 'bool' : typeof d[1] === 'object' ? 'sel' : 'num');
export const defaults = (sim) => Object.fromEntries(Object.entries(sim.p || {}).map(([k, d]) => [k, kind(d) === 'bool' ? d[1] : kind(d) === 'sel' ? d[2] : d[5]]));
export const show = (d, v) => { const o = d[6] || {}; const s = o.fmt ? o.fmt(v) : v.toFixed(o.d ?? dec(d[4])).replace('-', '−'); return `${s}${d[1] ? (d[1] === '°' || d[1] === '%' ? '' : ' ') + d[1] : ''}`; };

export function mountSim(root, con, q = {}) {
  const sim = con.sim, p = defaults(sim), ac = new AbortController(), sg = { signal: ac.signal };
  for (const [k, d] of Object.entries(sim.p || {})) if (k in q) { const t = kind(d); if (t === 'bool') p[k] = q[k] === '1'; else if (t === 'sel') { if (q[k] in d[1]) p[k] = q[k]; } else if (isFinite(+q[k])) p[k] = clamp(+q[k], d[2], d[3]); }
  const calm = matchMedia('(prefers-reduced-motion: reduce)').matches;
  let s = sim.init ? sim.init(p) : {}; s.t = 0; let playing = !sim.still && !calm, speed = 1, dirty = true, raf = 0, last = 0, vis = true, tr = 0, dead = false;
  const cv = el('canvas', { role: 'img', 'aria-label': `${con.t} 시뮬레이션 화면` }), g = new G(cv), rd = el('dl', { class: 'read' }), stage = el('div', { class: 'stage' }, cv), bar = el('div', { class: 'bar' }), ctl = el('div', { class: 'ctl' });
  root.append(stage, rd, bar, ctl);
  if (sim.hint) stage.after(el('p', { class: 'hint', html: mini(sim.hint) }));
  const ic = (d) => `<svg viewBox="0 0 24 24" aria-hidden="true">${d}</svg>`, PLAY = ic('<path d="M7 4.5v15l12-7.5z" fill="currentColor"/>'), PAUSE = ic('<path d="M6 4.5h4v15H6zM14 4.5h4v15h-4z" fill="currentColor"/>');
  let pb; const setPlay = (v) => { playing = v; if (pb) { pb.innerHTML = (v ? PAUSE : PLAY) + `<span>${v ? '정지' : '재생'}</span>`; pb.setAttribute('aria-pressed', v); } dirty = true; };
  const reset = (go) => { s = sim.init ? sim.init(p) : {}; s.t = 0; dirty = true; if (go && !sim.still) setPlay(true); };
  if (!sim.still) {
    pb = el('button', { class: 'btn pri', type: 'button', onclick: () => { if (!playing && s.done) reset(); setPlay(!playing); } });
    const sp = el('button', { class: 'btn', type: 'button', 'aria-label': '재생 배속', onclick: () => { const L = [1, 0.5, 0.25, 2]; speed = L[(L.indexOf(speed) + 1) % 4]; sp.textContent = `${speed}배속`; } }, '1배속');
    bar.append(pb, el('button', { class: 'btn', type: 'button', onclick: () => reset(true) }, '처음부터'), sp); setPlay(playing);
  }
  const api = { stop: () => { s.done = true; setPlay(false); }, play: () => setPlay(true), reset, touch: () => (dirty = true), set: (k, v) => { p[k] = v; sync(k); changed(k); } };
  for (const [n, f] of Object.entries(sim.acts || {})) bar.append(el('button', { class: 'btn', type: 'button', onclick: () => { f(s, p, api); dirty = true; upd(); } }, n));
  const changed = (k) => { if (sim.on) sim.on(s, p, k, api); if (sim.re === true || (sim.re && sim.re.includes(k))) reset(!sim.still && !calm); dirty = true; for (const [kk, d] of Object.entries(sim.p || {})) if (d[d.length - 1]?.if) ui[kk].box.hidden = !d[d.length - 1].if(p); };
  const ui = {}; const sync = (k) => ui[k]?.sync();
  if (sim.pre) { const w = el('div', { class: 'pre', role: 'group', 'aria-label': '설정 예시' }); for (const [n, v] of sim.pre) w.append(el('button', { class: 'chip', type: 'button', onclick: () => { for (const k in v) { p[k] = v[k]; sync(k); } for (const k in v) if (sim.on) sim.on(s, p, k, api); reset(!sim.still && !calm); changed(Object.keys(v)[0]); } }, n)); ctl.append(w); }
  for (const [k, d] of Object.entries(sim.p || {})) {
    const t = kind(d), id = `p-${k}`; let box, fn;
    if (t === 'num') {
      const out = el('output', { for: id }), i = el('input', { type: 'range', id, min: d[2], max: d[3], step: d[4] }); fn = () => { i.value = p[k]; out.innerHTML = mini(show(d, p[k])); i.style.setProperty('--f', `${((p[k] - d[2]) / (d[3] - d[2])) * 100}%`); i.setAttribute('aria-valuetext', out.textContent); };
      i.addEventListener('input', () => { p[k] = +i.value; fn(); changed(k); }); box = el('div', { class: 'rng' }, el('label', { for: id, html: mini(d[0]) }), out, i);
    } else if (t === 'bool') { const i = el('input', { type: 'checkbox', role: 'switch', id }); fn = () => (i.checked = p[k]); i.addEventListener('change', () => { p[k] = i.checked; changed(k); }); box = el('label', { class: 'tgl', for: id }, i, el('span', { class: 'sw' }), el('span', { html: mini(d[0]) })); }
    else { const R = []; box = el('fieldset', { class: 'seg' }, el('legend', { html: mini(d[0]) }), el('div', {}, ...Object.entries(d[1]).map(([v, n]) => { const i = el('input', { type: 'radio', name: id, value: v }); R.push(i); i.addEventListener('change', () => { p[k] = v; changed(k); }); return el('label', {}, i, el('span', { html: mini(n) })); }))); fn = () => R.forEach((i) => (i.checked = i.value === p[k])); }
    ui[k] = { box, sync: fn }; fn(); ctl.append(box); const o = d[d.length - 1]; if (o?.if) box.hidden = !o.if(p);
  }
  // 끌기와 누르기
  const pos = (e) => { const r = cv.getBoundingClientRect(); return [((e.clientX - r.left) * g.W) / r.width, ((e.clientY - r.top) * g.H) / r.height]; };
  // 물체를 잡았을 때만 화면 밀기를 막고, 빈 곳을 밀면 페이지가 넘어가게 한다
  if (sim.drag && sim.tap) { cv.style.cursor = 'crosshair'; cv.addEventListener('click', (e) => { const [x, y] = pos(e); sim.drag(s, p, x, y, 0, g, api); dirty = true; }, sg); }
  else if (sim.drag) {
    let on = false, own = false; cv.style.touchAction = sim.pan || 'auto'; if (sim.click) cv.addEventListener('click', (e) => { if (own) return; const [x, y] = pos(e); sim.click(s, p, x, y); dirty = true; }, sg); if (!sim.pan) cv.addEventListener('touchstart', (e) => { if (on && e.cancelable) e.preventDefault(); }, { passive: false, signal: ac.signal });
    cv.addEventListener('pointerdown', (e) => { const [x, y] = pos(e); own = on = sim.drag(s, p, x, y, 0, g, api) !== false; if (on) { cv.setPointerCapture(e.pointerId); if (e.pointerType === 'mouse') e.preventDefault(); } dirty = true; }, sg);
    cv.addEventListener('pointermove', (e) => { const [x, y] = pos(e); if (on) { sim.drag(s, p, x, y, 1, g, api); dirty = true; } }, sg);
    for (const n of ['pointerup', 'pointercancel']) cv.addEventListener(n, (e) => { if (!on) return; on = false; const [x, y] = pos(e); sim.drag(s, p, x, y, 2, g, api); dirty = true; }, sg);
  }
  const fit = () => { const W = Math.round(stage.clientWidth); if (!W) return; const a = sim.ar || [1, 0.62], H = Math.round(W * (W < 560 ? a[0] : a[1])); g.size(W, Math.min(H, Math.max(320, innerHeight * (innerWidth >= 1040 ? 0.6 : 0.74))), Math.min(devicePixelRatio || 1, 2)); cv.style.height = g.H + 'px'; dirty = true; };
  let rk = ''; const upd = () => { if (!sim.read) return; const L = sim.read(s, p) || []; const h = L.map(([a, b, c]) => `<div${c ? ` class="${c}"` : ''}><dt>${mini(a)}</dt><dd>${mini(b)}</dd></div>`).join(''); if (h !== rk) rd.innerHTML = rk = h; };
  const paint = () => { g.clear(); try { sim.draw(g, s, p, api); } catch (e) { console.error(con.id, e); if (!s.err) { s.err = 1; } } };
  const frame = (t) => { if (dead) return; raf = requestAnimationFrame(frame); const dt = Math.min(0.034, (t - last) / 1000 || 0.016); last = t; if (!vis) return; if (playing && !s.done) { sim.step(s, p, dt * speed, api); s.t += dt * speed; dirty = true; } if (dirty) { paint(); dirty = false; if (t - tr > 90 || !playing) { tr = t; upd(); } } };
  const ro = new ResizeObserver(fit); ro.observe(stage); const io = new IntersectionObserver((e) => (vis = e[e.length - 1].isIntersecting)); io.observe(stage);
  readTheme(); fit(); paint(); upd(); raf = requestAnimationFrame(frame);
  return { p, api, theme() { readTheme(); if (sim.theme) sim.theme(s, p); dirty = true; }, link: () => Object.entries(p).filter(([k, v]) => v !== defaults(sim)[k]).map(([k, v]) => `${k}=${v === true ? 1 : v === false ? 0 : v}`).join('&'), state: () => s, tick(n = 60, dt = 1 / 60) { for (let i = 0; i < n && !s.done; i++) { if (!sim.still) { sim.step(s, p, dt, api); s.t += dt; } } paint(); upd(); }, destroy() { dead = true; cancelAnimationFrame(raf); ro.disconnect(); io.disconnect(); ac.abort(); if (sim.end) sim.end(s); } };
}
// 소리 (사용자가 누를 때만)
let AC; export const audio = () => { AC ||= new (window.AudioContext || window.webkitAudioContext)(); AC.resume(); return AC; };
export function playWave(fn, dur, vol = 0.18) { const a = audio(), n = Math.floor(a.sampleRate * dur), b = a.createBuffer(1, n, a.sampleRate), d = b.getChannelData(0); let m = 0; for (let i = 0; i < n; i++) { d[i] = fn(i / a.sampleRate); m = Math.max(m, Math.abs(d[i])); } const k = Math.floor(a.sampleRate * 0.02); for (let i = 0; i < n; i++) d[i] = (d[i] / (m || 1)) * vol * Math.min(1, i / k, (n - i) / k); const src = a.createBufferSource(); src.buffer = b; src.connect(a.destination); src.start(); return src; }

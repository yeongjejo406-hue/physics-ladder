import { LV, TR } from './data/tracks.js';
import { IB } from './data/ib.js';
import { CON, BY } from './data/all.js';
import { md, inl, mini } from './core/md.js';
import { mountSim } from './core/run.js';

const $ = (s, r = document) => r.querySelector(s), $$ = (s, r = document) => [...r.querySelectorAll(s)], main = $('#main');
const store = { get(k, d) { try { return JSON.parse(localStorage.getItem('pl-' + k)) ?? d; } catch { return d; } }, set(k, v) { try { localStorage.setItem('pl-' + k, JSON.stringify(v)); } catch {} } };
const done = new Set(store.get('done', [])); let level = store.get('level', 0), run = null, ibRun = null;
const T = Object.fromEntries(TR.map((t) => [t.id, t]));
const toast = (m, act) => { const t = $('#toast'); t.innerHTML = ''; t.append(m); if (act) { const b = document.createElement('button'); b.className = 'btn'; b.textContent = act[0]; b.onclick = act[1]; t.append(b); } t.classList.add('on'); clearTimeout(toast.h); toast.h = setTimeout(() => t.classList.remove('on'), act ? 12000 : 2600); };
const chip = (c) => `<span class="lv l${c.lv}">${LV[c.lv].n}</span>`;

/* 테마 */
const ICON = { light: '<svg viewBox="0 0 24 24"><circle cx="12" cy="12" r="4.5" fill="currentColor"/><path d="M12 2v3M12 19v3M2 12h3M19 12h3M5 5l2 2M17 17l2 2M5 19l2-2M17 7l2-2" stroke="currentColor" stroke-width="2" stroke-linecap="round"/></svg>', dark: '<svg viewBox="0 0 24 24"><path d="M20 14.5A8.5 8.5 0 0 1 9.5 4a8.5 8.5 0 1 0 10.5 10.5z" fill="currentColor"/></svg>' };
function theme(v, save) { document.documentElement.dataset.theme = v; $('meta[name=theme-color]').content = v === 'dark' ? '#191b1e' : '#eef1f4'; const b = $('#b-theme'); b.innerHTML = ICON[v]; b.setAttribute('aria-label', v === 'dark' ? '라이트 모드로 바꾸기' : '다크 모드로 바꾸기'); if (save) try { localStorage.setItem('pl-theme', v); } catch {} run?.theme(); }
$('#b-theme').onclick = () => theme(document.documentElement.dataset.theme === 'dark' ? 'light' : 'dark', true); theme(document.documentElement.dataset.theme);

/* 첫 화면 */
const hero = () => {
  const y = [212, 91, 48, 29, 18], b = [0, 190, 138, 86, 34], n = [0, 1, 2, 3, 4].map((l) => CON.filter((c) => c.lv === l).length);
  return `<section class="hero"><div class="ht"><h1>같은 현상을<br>네 번 다시 배운다</h1><p>중학교에서 배운 모형이 어디서 깨지는지 확인하고, 다음 단계가 무엇을 고쳤는지 직접 조작한다. 시뮬레이션 ${CON.length}개, IB Physics 24개 소단원 연결.</p></div>
  <div class="lad" role="group" aria-label="단계 고르기"><svg viewBox="0 0 150 224" preserveAspectRatio="none" aria-hidden="true"><path class="g" d="M6 ${y[0]}H96"/>${[1, 2, 3, 4].map((l) => `<path class="r r${l}" d="M6 ${y[l]}H96L150 ${b[l]}"/><path class="d r${l}" d="M${14 + l * 16} ${y[l]}V${y[0]}"/>`).join('')}</svg><div class="bs">${[4, 3, 2, 1].map((l) => `<button type="button" class="lb l${l}" data-lv="${l}" aria-pressed="${level === l}"><b>${LV[l].n}</b><span>${LV[l].d}</span><i>${n[l]}</i></button>`).join('')}</div></div>
  <p class="cap">왼쪽 선은 수소 원자의 에너지 준위 n = 3, 4, 5, 6의 실제 간격이다. 단계 색은 각 준위에서 n = 2로 떨어질 때 나오는 빛의 색을 따랐다.</p></section>`;
};
const tabs = (a) => `<nav class="tabs" aria-label="보기 방식">${[['', '분야별'], ['ib', 'IB 단원'], ['terms', '용어'], ['about', '안내']].map(([k, n]) => `<a href="#/${k}"${a === k ? ' aria-current="page"' : ''}>${n}</a>`).join('')}</nav>`;
function map() {
  return `<section class="map" data-lv="${level}"><div class="mh"><span></span>${[1, 2, 3, 4].map((l) => `<span class="l${l}">${LV[l].n}</span>`).join('')}</div>${TR.map((t) => `<div class="tr" id="t-${t.id}"><h2>${t.t}<small>${t.en}</small></h2>${[1, 2, 3, 4].map((l) => `<ul class="c l${l}">${CON.filter((c) => c.tr === t.id && c.lv === l).map((c) => `<li><a href="#/c/${c.id}"${done.has(c.id) ? ' class="ok"' : ''}><span>${c.t}</span>${done.has(c.id) ? '<em>설명 가능</em>' : ''}</a></li>`).join('')}</ul>`).join('')}</div>`).join('')}</section>`;
}
function home() {
  document.title = '물리 사다리'; main.className = 'home'; main.innerHTML = hero() + tabs('') + `<div class="prog"><p><b>${done.size}</b> / ${CON.length}개를 보지 않고 설명할 수 있다고 표시함</p><span><button class="btn" id="rnd" type="button">무작위로 열기</button> <button class="btn" id="inst" type="button" hidden>앱으로 설치</button></span></div><nav class="jump" aria-label="분야로 이동">${TR.map((t) => `<button type="button" data-t="${t.id}">${t.t}</button>`).join('')}</nav>` + map(); instBtn(); jump();
  $('#rnd').onclick = () => { const A = CON.filter((c) => (!level || c.lv === level) && !done.has(c.id)), L = A.length ? A : CON; nav('#/c/' + L[Math.floor(Math.random() * L.length)].id); };
  $$('.lb').forEach((b) => (b.onclick = () => { const l = +b.dataset.lv; level = level === l ? 0 : l; store.set('level', level); $$('.lb').forEach((x) => x.setAttribute('aria-pressed', +x.dataset.lv === level)); $('.map').dataset.lv = level; }));
}

// 분야 이동 줄: 누르면 그 분야로 가고, 밀어 내리면 지금 보는 분야를 표시한다
function jump() {
  const J = $('.jump'), B = $$('.jump button'), mark = (id) => B.forEach((b) => { const on = b.dataset.t === id; b.toggleAttribute('aria-current', on); if (on && J.scrollWidth > J.clientWidth) J.scrollTo({ left: b.offsetLeft - 16 }); });
  B.forEach((b) => (b.onclick = () => { $('#t-' + b.dataset.t).scrollIntoView({ block: 'start' }); mark(b.dataset.t); }));
  if ('IntersectionObserver' in window) { const io = new IntersectionObserver((E) => { for (const e of E) if (e.isIntersecting) mark(e.target.id.slice(2)); }, { rootMargin: '-118px 0px -78% 0px' }); $$('.tr').forEach((t) => io.observe(t)); }
}

/* 개념 화면 */
const rail = (c) => `<nav class="rail" aria-label="${T[c.tr].t} 단계">${CON.filter((x) => x.tr === c.tr).map((x) => `<a class="l${x.lv}" href="#/c/${x.id}"${x === c ? ' aria-current="page"' : ''}><small>${LV[x.lv].n}</small>${x.t}</a>`).join('')}</nav>`;
function concept(id, q) {
  const c = BY[id]; if (!c) return miss(); document.title = `${c.t} – 물리 사다리`; main.className = `con l${c.lv}`;
  const up = (c.next || [CON.find((x) => x.tr === c.tr && x.lv === c.lv + 1)?.id]).map((i) => BY[i]).filter(Boolean), L = CON, k = L.indexOf(c), pv = L[k - 1], nx = L[k + 1];
  main.innerHTML = `${rail(c)}<header class="ch"><p>${chip(c)}<a href="#/f/${c.tr}">${T[c.tr].t}</a>${(c.ib || []).map((x) => `<a href="#/ib/${x}">IB ${x}</a>`).join('')}</p><h1>${c.t} <small>${c.en}</small></h1><p class="sm">${inl(c.s)}</p></header>
  <section class="lab" aria-label="시뮬레이션"></section>
  <article class="txt"><section class="pq"><h2>예측하고 확인하기</h2>${c.q.map(([a, b]) => `<details><summary>${inl(a)}</summary><p>${inl(b)}</p></details>`).join('')}</section>
  <section class="ex">${md(c.x)}</section>
  <section class="lim"><h2>이 모형이 깨지는 곳</h2><p>${inl(c.lim)}</p>${up.length ? `<div class="up">${up.map((u) => `<a class="l${u.lv}" href="#/c/${u.id}"><small>${LV[u.lv].n}</small><b>${u.t}</b><span>${inl(u.s)}</span></a>`).join('')}</div>` : ''}</section>
  <section class="tm"><h2>핵심 용어</h2><dl>${c.terms.map(([a, e, d]) => `<div><dt>${a} <small>(${e})</small></dt><dd>${inl(d)}</dd></div>`).join('')}</dl></section>
  <section class="hw"><h2>계산 방법</h2><p>${inl(c.how)}</p></section>
  <div class="end"><button class="btn pri" id="ok" type="button" aria-pressed="${done.has(id)}"></button><button class="btn" id="lk" type="button"${window.__SINGLE ? ' hidden' : ''}>이 설정 링크 복사</button></div>
  <nav class="pn">${pv ? `<a href="#/c/${pv.id}"><small>이전</small>${pv.t}</a>` : '<span></span>'}${nx ? `<a href="#/c/${nx.id}"><small>다음</small>${nx.t}</a>` : ''}</nav></article>`;
  run = mountSim($('.lab'), c, q); window.__run = run; const ok = $('#ok'), f = () => { const y = done.has(id); ok.textContent = y ? '설명할 수 있음으로 표시됨' : '보지 않고 설명할 수 있음'; ok.setAttribute('aria-pressed', y); }; f();
  ok.onclick = () => { done.has(id) ? done.delete(id) : done.add(id); store.set('done', [...done]); f(); };
  $('#lk').onclick = async () => { const u = `${location.origin}${location.pathname}#/c/${id}${run.link() ? '?' + run.link() : ''}`; try { await navigator.clipboard.writeText(u); toast('현재 설정이 담긴 링크를 복사함'); } catch { toast(u); } };
  const r = $('.rail [aria-current]'); if (r) r.parentNode.scrollLeft = r.offsetLeft - 16;
}

/* IB 단원 */
function ib(code) {
  const th = code ? IB.find((x) => code[0] === x.k) : null, tp = code && code.length > 1 ? th?.t.find((x) => x.c === code) : null; if (code && !tp) return miss();
  main.className = 'ib'; document.title = (tp ? `${tp.c} ${tp.n}` : 'IB 단원') + ' – 물리 사다리';
  if (!tp) { main.innerHTML = `${tabs('ib')}<header class="ch"><h1>IB Physics 단원별 보기</h1><p class="sm">2025년 첫 평가 실러버스의 5개 주제, 24개 소단원을 이 앱의 시뮬레이션에 연결했다. 소단원을 누르면 개념 요약과 관련 시뮬레이션이 나온다.</p></header>${IB.map((x) => `<section class="th"><h2>${x.k}. ${x.n} <small>${x.e}</small></h2><ul>${x.t.map((y) => `<li><a href="#/ib/${y.c}"><b>${y.c}</b><span>${y.n}<small>${y.e}</small></span>${y.hl ? '<em>HL 전용</em>' : ''}</a></li>`).join('')}</ul></section>`).join('')}`; return; }
  const sims = CON.filter((c) => (c.ib || []).includes(code)), all = IB.flatMap((x) => x.t), k = all.indexOf(tp);
  main.innerHTML = `${tabs('ib')}<nav class="rail" aria-label="${th.n}">${th.t.map((y) => `<a href="#/ib/${y.c}"${y === tp ? ' aria-current="page"' : ''}><small>${y.c}</small>${y.n}</a>`).join('')}</nav><header class="ch"><p><a href="#/ib">${th.k}. ${th.n}</a>${tp.hl ? '<span class="hl">HL 전용</span>' : '<span class="hl">SL·HL 공통</span>'}</p><h1>${tp.c} ${tp.n} <small>${tp.e}</small></h1></header>
  <section class="sl"><h2>시뮬레이션</h2><div class="up">${sims.map((u) => `<a class="l${u.lv}" href="#/c/${u.id}"><small>${LV[u.lv].n}</small><b>${u.t}</b><span>${inl(u.s)}</span></a>`).join('')}</div></section>
  <section class="it"><h2>개념 요약</h2><dl>${tp.i.map(([n, d, s, h]) => `<div><dt>${inl(n)}${h ? ` <em>${h}</em>` : ''}</dt><dd>${inl(d)}${s ? ` <a href="#/c/${s}">${BY[s].t} 시뮬레이션</a>` : ''}</dd></div>`).join('')}</dl></section>
  <nav class="pn">${all[k - 1] ? `<a href="#/ib/${all[k - 1].c}"><small>이전</small>${all[k - 1].c} ${all[k - 1].n}</a>` : '<span></span>'}${all[k + 1] ? `<a href="#/ib/${all[k + 1].c}"><small>다음</small>${all[k + 1].c} ${all[k + 1].n}</a>` : ''}</nav>`;
  const r = $('.rail [aria-current]'); if (r) r.parentNode.scrollLeft = r.offsetLeft - 16;
}

/* 용어 */
const TERMS = (() => { const M = new Map(); for (const c of CON) for (const [a, e, d] of c.terms) { if (!M.has(a)) M.set(a, { a, e, L: [] }); M.get(a).L.push({ d, c }); } for (const t of M.values()) t.L.sort((x, y) => x.c.lv - y.c.lv); return [...M.values()].sort((x, y) => x.a.localeCompare(y.a, 'ko')); })(); // 이름이 같은 용어는 한 항목으로 묶고 뜻풀이를 단계 순서로 늘어놓는다
function terms() {
  main.className = 'terms'; document.title = '용어 – 물리 사다리'; main.innerHTML = `${tabs('terms')}<header class="ch"><h1>용어 ${TERMS.length}개</h1><p class="sm">각 용어는 그 개념이 쓰이는 시뮬레이션으로 연결된다.</p><input id="tq" type="search" placeholder="용어 거르기" aria-label="용어 거르기"></header><dl class="tl"></dl>`;
  const f = () => { const q = $('#tq').value.trim().toLowerCase(); $('.tl').innerHTML = TERMS.filter((t) => !q || (t.a + t.e + t.L.map((x) => x.d).join(' ')).toLowerCase().includes(q)).map((t) => `<div><dt>${t.a} <small>(${t.e})</small></dt>${t.L.map(({ d, c }) => `<dd>${inl(d)} <a class="l${c.lv}" href="#/c/${c.id}">${c.t}</a></dd>`).join('')}</div>`).join('') || '<p>해당하는 용어가 없다. 다른 표현이나 영어로 찾아본다.</p>'; }; $('#tq').oninput = f; f();
}

/* 안내 */
function about() {
  main.className = 'about'; document.title = '안내 – 물리 사다리'; main.innerHTML = `${tabs('about')}<header class="ch"><h1>안내</h1></header><article class="txt">${md(ABOUT)}${window.__SINGLE ? '' : '<p><a href="licenses.txt">라이선스 전문</a></p>'}<div class="prog"><button class="btn" id="inst" type="button" hidden>앱으로 설치</button><button class="btn" id="wipe" type="button">표시 기록 지우기</button></div></article>`; instBtn();
  $('#wipe').onclick = () => { done.clear(); store.set('done', []); toast('‘설명할 수 있음’ 표시를 모두 지움'); };
}
const ABOUT = `## 구성 원칙
이 앱은 ${TR.length}개 분야의 대표 개념을 중학교, 고등학교, 대학교, 대학원 네 단계로 이어 놓은 것이다. 각 화면의 ‘이 모형이 깨지는 곳’이 다음 단계로 넘어가는 이유다.
물리 개념의 개수는 정해져 있지 않으므로 이 앱이 모든 개념을 담고 있지는 않다. 단계 구분은 통상적인 학습 순서를 참고해 정한 것이며, 국가 교육과정이나 IB의 공식 분류가 아니다.
## 권장 사용 순서
1. 요약만 읽고 ‘예측하고 확인하기’의 질문에 먼저 답을 정한다.
2. 시뮬레이션으로 확인한 뒤 답을 연다.
3. 설명을 읽고, 화면을 덮은 채 유도와 한계를 말로 설명해 본다.
4. 설명할 수 있으면 표시한다. 표시는 이 기기에만 저장된다.
## 수치의 성격
화면의 값은 측정값이라고 밝힌 것(우주배경복사 봉우리, 입자의 질량과 수명 등)을 빼면 모두 모형으로 계산한 것이다. 각 화면의 ‘계산 방법’에 수치 해법과 단순화한 내용을 적었다. 일부 대학원 단계 화면은 개념을 보이기 위한 현상론적 모형이며, 그 사실을 해당 화면에 밝혔다.
## 오프라인과 설치
한 번 열면 인터넷 없이도 동작한다. 안드로이드와 PC의 크롬에서는 ‘앱으로 설치’ 단추나 브라우저 메뉴의 ‘앱 설치’를, 아이폰 사파리에서는 공유 메뉴의 ‘홈 화면에 추가’를 쓴다.
## 사용한 공개 소프트웨어
수식 표시에 KaTeX(MIT 라이선스)를, 글꼴에 IBM Plex Sans KR(SIL Open Font License 1.1)에서 쓰는 글자만 남긴 수정본을 사용했다.`;
const miss = () => { main.className = ''; main.innerHTML = `<header class="ch"><h1>없는 화면이다</h1><p class="sm">주소가 바뀌었을 수 있다. <a href="#/">분야별 보기</a>에서 다시 찾는다.</p></header>`; };

/* 검색 */
const IDX = [...CON.map((c) => ({ h: `#/c/${c.id}`, t: c.t, s: `${LV[c.lv].n}, ${T[c.tr].t}`, k: [c.t, c.en, T[c.tr].t, ...(c.ib || [])].join(' ').toLowerCase(), w: 0 })), ...IB.flatMap((x) => x.t.flatMap((y) => [{ h: `#/ib/${y.c}`, t: `${y.c} ${y.n}`, s: 'IB 소단원', k: `${y.c} ${y.n} ${y.e}`.toLowerCase(), w: 1 }, ...y.i.map(([n]) => ({ h: `#/ib/${y.c}`, t: n.replace(/\$[^$]*\$/g, ''), s: `IB ${y.c}`, k: n.toLowerCase(), w: 3 }))])), ...TERMS.map((t) => ({ h: `#/c/${t.L[0].c.id}`, t: t.a, s: `용어, ${t.L[0].c.t}${t.L.length > 1 ? ` 외 ${t.L.length - 1}개` : ''}`, k: `${t.a} ${t.e}`.toLowerCase(), w: 2 }))];
const dlg = $('#find'), search = () => { const q = $('#q').value.trim().toLowerCase(); const r = q ? IDX.filter((x) => q.split(/\s+/).every((w) => x.k.includes(w))).sort((a, b) => a.k.startsWith(q) - b.k.startsWith(q) ? (b.k.startsWith(q) - a.k.startsWith(q)) : a.w - b.w).slice(0, 40) : []; $('#hits').innerHTML = q ? r.map((x) => `<a href="${x.h}"><b>${x.t}</b><small>${x.s}</small></a>`).join('') || '<p>결과가 없다. 영어 이름이나 더 짧은 낱말로 찾아본다.</p>' : '<p>예: 관성모멘트, resonance, C.4</p>'; };
$('#b-find').onclick = () => { dlg.showModal(); $('#q').value = ''; search(); $('#q').focus(); }; $('#q').oninput = search; $('#hits').onclick = (e) => e.target.closest('a') && dlg.close(); dlg.onclick = (e) => e.target === dlg && dlg.close();
$('#q').addEventListener('keydown', (e) => { if (e.key === 'Enter') { e.preventDefault(); const a = $('#hits a'); if (a) { nav(a.getAttribute('href')); dlg.close(); } } });
addEventListener('keydown', (e) => { if (e.key === '/' && !/INPUT|TEXTAREA/.test(document.activeElement.tagName)) { e.preventDefault(); $('#b-find').click(); } });

/* 설치와 갱신 */
let ask = null; const instBtn = () => { const b = $('#inst'); if (b) { b.hidden = !ask; b.onclick = async () => { ask.prompt(); await ask.userChoice; ask = null; b.hidden = true; }; } };
addEventListener('beforeinstallprompt', (e) => { e.preventDefault(); ask = e; instBtn(); });
if ('serviceWorker' in navigator && isSecureContext && !window.__SINGLE) navigator.serviceWorker.register('sw.js').then((r) => r.addEventListener('updatefound', () => { const w = r.installing; w?.addEventListener('statechange', () => { if (w.state === 'installed' && navigator.serviceWorker.controller) toast('새 버전이 준비됨', ['새로 고침', () => { w.postMessage('skip'); navigator.serviceWorker.addEventListener('controllerchange', () => location.reload()); }]); }); })).catch(() => {});

/* 화면 전환 */
let homeY = 0, atHome = false;
function route(h = location.hash) {
  if (atHome) homeY = scrollY; run?.destroy(); run = null; const [path, qs] = h.replace(/^#\/?/, '').split('?'), [a, b] = path.split('/'); const q = Object.fromEntries(new URLSearchParams(qs || ''));
  if (!a || a === 'f') home(); else if (a === 'c') concept(b, q); else if (a === 'ib') ib(b); else if (a === 'terms') terms(); else if (a === 'about') about(); else miss(); atHome = !a || a === 'f'; scrollTo(0, !a ? homeY : 0); if (a === 'f') $('#t-' + b)?.scrollIntoView({ block: 'start' });
}
// 주소가 바뀌지 않는 미리보기 창에서도 화면이 넘어가도록 링크를 직접 처리한다
const nav = (h) => { const before = location.hash; try { location.hash = h; } catch {} if (location.hash === before) route(h); };
document.addEventListener('click', (e) => { const a = e.target.closest?.('a[href^="#/"]'); if (!a || e.defaultPrevented || e.button || e.ctrlKey || e.metaKey || e.shiftKey) return; e.preventDefault(); if (a.classList.contains('logo')) { homeY = 0; if (atHome) scrollTo(0, 0); atHome = false; } nav(a.getAttribute('href')); });
addEventListener('hashchange', () => route()); route();

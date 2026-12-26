// 간단한 본문 표기 → HTML (수식은 KaTeX)
import katex from 'katex';
const esc = (s) => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
const K = (t, d) => katex.renderToString(t, { displayMode: d, throwOnError: false, strict: false, output: 'htmlAndMathml' });
// 좁은 화면에서 줄이 바뀌도록 식을 최상위의 \\quad, \\Rightarrow, ¦에서 나눈다
export function pieces(t) {
  const out = []; let d = 0, cur = ''; const push = () => { if (cur.trim()) out.push(cur.trim()); cur = ''; };
  for (let i = 0; i < t.length;) {
    const r = t.slice(i); let m;
    if ((m = /^\\(begin|left)(?![a-zA-Z])/.exec(r))) d++; else if ((m = /^\\(end|right)(?![a-zA-Z])/.exec(r))) d--; else m = /^\\[{}\\|]/.exec(r);
    if (m) { cur += m[0]; i += m[0].length; continue; }
    if (t[i] === '{') d++; else if (t[i] === '}') d--;
    else if (d === 0) {
      if ((m = /^([,;]?)\\q?quad(?![a-zA-Z])\s*/.exec(r))) { cur += m[1]; push(); i += m[0].length; continue; }
      if ((m = /^(?:\\;)?\\Rightarrow(?![a-zA-Z])(?:\\;)?\s*/.exec(r))) { push(); cur = '\\Rightarrow\\; '; i += m[0].length; continue; }
      if (t[i] === '¦') { push(); i++; continue; }
    }
    cur += t[i++];
  }
  push(); return out;
}
export const inl = (s) => s.split(/(\$[^$]+\$)/).map((t) => (t[0] === '$' && t.length > 2 ? K(t.slice(1, -1), false) : esc(t).replace(/\*\*(.+?)\*\*/g, '<strong>$1</strong>').replace(/\[\[([\w-]+)\|([^\]]+)\]\]/g, '<a href="#/c/$1">$2</a>'))).join('');
export function md(s) {
  const out = []; let para = [], list = null; const fp = () => { if (para.length) out.push(`<p>${inl(para.join(' '))}</p>`); para = []; }, fl = () => { if (list) out.push(`<${list.t}>${list.i.map((x) => `<li>${inl(x)}</li>`).join('')}</${list.t}>`); list = null; };
  const L = s.trim().split('\n'); for (let i = 0; i < L.length; i++) {
    const l = L[i].trim();
    if (l.startsWith('$$')) { fp(); fl(); let b = l.slice(2); while (!b.endsWith('$$') && i < L.length - 1) b += '\n' + L[++i].trim(); out.push(`<div class="eq">${pieces(b.replace(/\$\$$/, '')).map((x) => K(x, true)).join('')}</div>`); }
    else if (l.startsWith('## ')) { fp(); fl(); out.push(`<h3>${inl(l.slice(3))}</h3>`); }
    else if (/^- /.test(l)) { fp(); if (!list || list.t !== 'ul') { fl(); list = { t: 'ul', i: [] }; } list.i.push(l.slice(2)); }
    else if (/^\d+\. /.test(l)) { fp(); if (!list || list.t !== 'ol') { fl(); list = { t: 'ol', i: [] }; } list.i.push(l.replace(/^\d+\. /, '')); }
    else if (l.startsWith('|')) { fp(); fl(); const T = [l]; while (L[i + 1]?.trim().startsWith('|')) T.push(L[++i].trim()); const c = T.filter((r) => !/^\|[\s:|-]+\|$/.test(r)).map((r) => r.slice(1, -1).split('|').map((q) => inl(q.trim()))); out.push(`<div class="tb"><table><thead><tr>${c[0].map((h) => `<th scope="col">${h}</th>`).join('')}</tr></thead><tbody>${c.slice(1).map((r) => `<tr>${r.map((q) => `<td>${q}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`); }
    else if (!l) { fp(); fl(); } else { fl(); para.push(l); }
  } fp(); fl(); return out.join('');
}
export const mini = (s) => esc(String(s)).replace(/\^\{([^}]*)\}/g, '<sup>$1</sup>').replace(/_\{([^}]*)\}/g, '<sub>$1</sub>').replace(/_(\S)/g, '<sub>$1</sub>').replace(/\^(\S)/g, '<sup>$1</sup>');

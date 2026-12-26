// 예전 주소에 저장된 판을 지우고 새 주소로 넘긴다
addEventListener('install', () => skipWaiting());
addEventListener('activate', (e) => e.waitUntil((async () => { for (const k of await caches.keys()) if (k.startsWith('pl-')) await caches.delete(k); await registration.unregister(); for (const c of await clients.matchAll({ type: 'window' })) c.navigate(c.url).catch(() => {}); })()));

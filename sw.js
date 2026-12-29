const C='ms-v3',A=['./','index.html','offline.js','manifest.json','icon.png'];
self.addEventListener('install',e=>e.waitUntil(caches.open(C).then(c=>c.addAll(A)).then(()=>self.skipWaiting())));
self.addEventListener('fetch',e=>{const p=new URL(e.request.url).pathname;if(e.request.method!='GET'||/^\/(api|files)\//.test(p))return;e.respondWith(fetch(e.request).catch(()=>caches.match(e.request,{ignoreSearch:true})))});

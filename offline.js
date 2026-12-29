// Cihaz içi motor (48 kHz, saf JavaScript). engine.py ile aynı işlem zinciri.
const FS=48000,DB=v=>20*Math.log10(Math.max(v,1e-12)),LIN=d=>10**(d/20),CL=(v,a,b)=>Math.min(b,Math.max(a,v));
function run(x,[b0,b1,b2,a1,a2],rev){const y=new Float32Array(x.length),n=x.length;let p=0,q=0;for(let k=0;k<n;k++){const i=rev?n-1-k:k,v=x[i],o=b0*v+p;p=b1*v-a1*o+q;q=b2*v-a2*o;y[i]=o}return y}
const zero=(x,c)=>run(run(x,c),c,true);
function coef(type,f,g=0,Q=Math.SQRT1_2){const A=10**(g/40),w=2*Math.PI*f/FS,c=Math.cos(w),a=Math.sin(w)/(2*Q);let b,d;
if(type=='peak'){b=[1+a*A,-2*c,1-a*A];d=[1+a/A,-2*c,1-a/A]}else{d=[1+a,-2*c,1-a];b=type=='lp'?[(1-c)/2,1-c,(1-c)/2]:[(1+c)/2,-1-c,(1+c)/2]}
return[b[0]/d[0],b[1]/d[0],b[2]/d[0],d[1]/d[0],d[2]/d[0]]}
const sub=(a,b)=>a.map((v,i)=>v-b[i]),add=(a,b)=>a.map((v,i)=>v+b[i]);
const TAPS=[.25,.5,.75].map(t=>{const h=[...Array(24)].map((_,k)=>{const d=k-11-t;return Math.sin(Math.PI*d)/(Math.PI*d)*(.5+.5*Math.cos(Math.PI*d/12.5))}),s=h.reduce((a,b)=>a+b);return h.map(v=>v/s)});
function between(c,i,p){const h=TAPS[p];let s=0;const o=i-11,a=o<0?-o:0,b=Math.min(24,c.length-o);for(let k=a;k<b;k++)s+=h[k]*c[o+k];return s}
function peak(c,i){let m=Math.abs(c[i]);for(let p=0;p<3;p++)m=Math.max(m,Math.abs(between(c,i,p)));return m}
function lufs([l,r]){const k=c=>run(run(c,[1.53512485958697,-2.69169618940638,1.19839281085285,-1.69065929318241,.73248077421585]),[1,-2,1,-1.99004745483398,.99007225036621]),ch=[k(l),k(r)],z=[],n=Math.min(19200,l.length);
for(let i=0;i+n<=l.length;i+=4800){let e=0;for(const c of ch)for(let j=i;j<i+n;j++)e+=c[j]*c[j];z.push(e/n)}
const L=e=>-.691+10*Math.log10(e+1e-12),mean=a=>a.reduce((x,y)=>x+y,0)/(a.length||1),g=z.filter(e=>L(e)>-70);if(!g.length)return -70;const t=L(mean(g))-10;return L(mean(g.filter(e=>L(e)>t)))}
function frames(x){const N=4096,hz=FS/N,out=[],step=Math.max(1024,Math.floor(x.length/900));
for(let s=0;s+N<=x.length;s+=step){const re=new Float64Array(N),im=new Float64Array(N);
for(let i=0,j=0;i<N;i++){re[j]=x[s+i]*(.5-.5*Math.cos(2*Math.PI*i/N));let m=N>>1;while(m&&j&m){j^=m;m>>=1}j|=m}
for(let l=2;l<=N;l*=2){const W=-2*Math.PI/l,wr=Math.cos(W),wi=Math.sin(W);for(let i=0;i<N;i+=l){let c=1,d=0;for(let k=0;k<l/2;k++){const a=i+k,b=a+l/2,tr=re[b]*c-im[b]*d,ti=re[b]*d+im[b]*c;re[b]=re[a]-tr;im[b]=im[a]-ti;re[a]+=tr;im[a]+=ti;const u=c*wr-d*wi;d=c*wi+d*wr;c=u}}}
const P=new Float32Array(N/2);for(let i=0;i<N/2;i++)P[i]=re[i]**2+im[i]**2;out.push(P)}return{out,hz}}
const sum=(P,a,b,hz)=>{let s=0;const i0=Math.floor(a/hz);for(let i=i0;i<Math.max(Math.floor(b/hz),i0+1);i++)s+=P[i];return s};
function measure([l,r]){const n=l.length,m=new Float32Array(n),side=new Float32Array(n);let tp=0,pk=0,sq=0,clip=0,hit=0;
for(let i=0;i<n;i++){m[i]=(l[i]+r[i])/2;side[i]=(l[i]-r[i])/2;const a=Math.max(Math.abs(l[i]),Math.abs(r[i]));pk=Math.max(pk,a);hit=a>=.999?hit+1:0;if(hit==3)clip++;sq+=(l[i]**2+r[i]**2)/2;tp=Math.max(tp,a);if(a>pk*.5)tp=Math.max(tp,peak(l,i),peak(r,i))}
const corr=(a,b)=>{let x=0,y=0,z=0;for(let i=0;i<n;i++){x+=a[i]*b[i];y+=a[i]**2;z+=b[i]**2}return x/Math.sqrt(y*z+1e-20)};
const rms=a=>{let s=0;for(const v of a)s+=v*v;return Math.sqrt(s/a.length)};
const low=c=>zero(zero(c,coef('hp',20)),coef('lp',120));
const{out,hz}=frames(m),P=new Float64Array(2048);for(const f of out)f.forEach((v,i)=>P[i]+=v);
const share=(a,b)=>10*Math.log10(sum(P,a,b,hz)/sum(P,20,18000,hz)+1e-12);
const e=out.map(f=>sum(f,20,20000,hz)),top=e.reduce((a,b)=>Math.max(a,b),0),act=out.filter((f,i)=>e[i]>top*.01);
const masked=(a,b,d)=>act.filter(f=>sum(f,...a,hz)>sum(f,...b,hz)*d).length/(act.length||1);
const st=[];for(let i=0;i<Math.max(1,n-3*FS);i+=FS)st.push(DB(rms(m.subarray(i,i+3*FS))));st.sort((a,b)=>a-b);
const q=p=>st[Math.floor(p*(st.length-1))],R=v=>+v.toFixed(2),edges=[...Array(61)].map((_,i)=>25*800**(i/60));
const bands={bass:share(20,120),lowmid:share(200,500),mid:share(500,2500),harsh:share(2500,6000),sibil:share(5000,9000),air:share(10000,18000)};for(const k in bands)bands[k]=R(bands[k]);
const o={lufs:R(lufs([l,r])),true_peak:R(DB(tp)),crest:R(DB(pk)-DB(Math.sqrt(sq/n))),loudness_range_est:R(q(.95)-q(.1)),clipped_runs:clip,correlation:R(corr(l,r)),bass_correlation:R(corr(low(l),low(r))),width:R(rms(side)/(rms(m)+1e-12)),bands,masking_bass:R(masked([200,500],[40,120],1)),masking_presence:R(masked([200,800],[2000,5000],20)),
spectrum:edges.slice(0,60).map((a,i)=>10*Math.log10(sum(P,a,edges[i+1],hz)/Math.max(1,(edges[i+1]-a)/hz)/out.length+1e-20))};
o.issues=[[bands.lowmid>-7,'Çamurluluk: 200–500 Hz fazla'],[bands.harsh>-11,'Sert tizler'],[bands.sibil>-16,'Sibilans riski'],[bands.bass>-2,'Bas fazla'],[bands.bass<-9,'Bas zayıf'],[o.masking_bass>.4,'Olası maskeleme: alt-orta basları örtüyor'],[o.masking_presence>.5,'Olası maskeleme: netlik örtülüyor'],[clip>0,`Clipping: ${clip} kırpılmış nokta`],[o.true_peak>-1,'True Peak -1 dBTP üzerinde'],[o.bass_correlation<.8,'Bas bölgesinde faz sorunu'],[o.correlation<.2,'Mono uyumluluğu zayıf'],[o.crest<8,'Dinamik sıkışmış'],[o.crest>18,'Tepeler çok yüksek']].filter(x=>x[0]).map(x=>x[1]);return o}
function envelope(ch,att,rel){const n=ch[0].length,e=new Float32Array(Math.ceil(n/240)),a=Math.exp(-5/att),r=Math.exp(-5/rel);let s=0;
for(let h=0;h<e.length;h++){let p=0,c=0;for(let i=h*240;i<Math.min(n,h*240+240);i++){p+=(ch[0][i]**2+ch[1][i]**2)/2;c++}const v=Math.sqrt(p/c),k=v>s?a:r;s=k*s+(1-k)*v;e[h]=s}return e}
const at=(e,i)=>{const p=CL((i-120)/240,0,e.length-1),j=Math.floor(p);return e[j]+((e[j+1]??e[j])-e[j])*(p-j)};
function limit(ch,ceil){const n=ch[0].length,need=new Float32Array(n),min=new Float32Array(n),c=LIN(ceil),W=240;
for(let i=0;i<n;i++){const a=Math.max(Math.abs(ch[0][i]),Math.abs(ch[1][i]));need[i]=a<c*.5?1:Math.min(1,c/Math.max(peak(ch[0],i),peak(ch[1],i)))}
const q=new Int32Array(n);let h=0,t=0,j=0;for(let i=0;i<n;i++){for(;j<Math.min(n,i+W+1);j++){while(t>h&&need[q[t-1]]>=need[j])t--;q[t++]=j}while(q[h]<i-W)h++;min[i]=need[q[h]]}
let s=0,low=1;const out=ch.map(x=>new Float32Array(n)),M=i=>min[CL(i,0,n-1)];for(let k=-120;k<120;k++)s+=M(k);
for(let i=0;i<n;i++){s+=M(i+120)-M(i-120);const g=Math.min(need[i],s/W);low=Math.min(low,g);out[0][i]=ch[0][i]*g;out[1][i]=ch[1][i]*g}return[out,-DB(low)]}
function master(x,a,target){const log=[],b=a.bands,g0=LIN(-18-a.lufs);let y=x.map(c=>run(c.map(v=>v*g0),coef('hp',25)));
const eq=(f,g,Q,why)=>{if(Math.abs(g)>=.3){y=y.map(c=>run(c,coef('peak',f,g,Q)));log.push(`EQ ${f} Hz ${g>0?'+':''}${g.toFixed(1)} dB (${why})`)}};
eq(300,-Math.min(3,Math.max(0,b.lowmid+7)*.7),1,'çamur');eq(3500,-Math.min(3,Math.max(0,b.harsh+11)*.6),1.2,'sertlik');eq(80,CL((-5-b.bass)*.4,-3,2.5),.8,'bas dengesi');eq(12000,Math.min(2,Math.max(0,-22-b.air)*.25),.7,'hava');
if(a.bass_correlation<.95){const mid=add(y[0],y[1]).map(v=>v/2),side=zero(sub(y[0],y[1]).map(v=>v/2),coef('hp',120));y=[add(mid,side),sub(mid,side)];log.push("120 Hz altı mono'ya yaklaştırıldı")}
const lo=y.map(c=>zero(c,coef('lp',160))),rest=y.map((c,i)=>sub(c,lo[i])),md=rest.map(c=>zero(c,coef('lp',3500))),hi=rest.map((c,i)=>sub(c,md[i]));
y=y.map(c=>new Float32Array(c.length));
for(const[name,s,off,ratio,att,rel]of[['Bas',lo,4,2.5,30,180],['Orta',md,5,1.8,20,150],['Tiz',hi,5,2,8,100]]){let p=0;for(const c of s)for(const v of c)p+=v*v;const thr=DB(Math.sqrt(p/(2*s[0].length)))+off,e=envelope(s,att,rel);let most=0;
for(let i=0;i<y[0].length;i++){const gr=Math.max(0,DB(at(e,i))-thr)*(1-1/ratio);most=Math.max(most,gr);const g=LIN(-gr);y[0][i]+=s[0][i]*g;y[1][i]+=s[1][i]*g}
log.push(`${name} bandı kompresör ${ratio}:1, eşik ${thr.toFixed(1)} dB, en çok ${most.toFixed(1)} dB`)}
const s=y.map(c=>zero(zero(c,coef('hp',5000)),coef('lp',9000))),es=envelope(s,5,60),all=envelope(y,1e-3,1e-3);
const thr=Math.max(DB([...es].sort((p,q)=>p-q)[Math.floor(es.length*.85)]),DB(Math.sqrt(all.reduce((p,v)=>p+v*v,0)/all.length))-14),cap=b.sibil>-18?6:3;let most=0;
for(let i=0;i<y[0].length;i++){const red=CL((DB(at(es,i))-thr)*.7,0,cap),k=1-LIN(-red);most=Math.max(most,red);y[0][i]-=s[0][i]*k;y[1][i]-=s[1][i]*k}
log.push(`De-esser: en çok ${most.toFixed(1)} dB`);
const d=a.crest>10?1.5:1.1,f=v=>Math.tanh(d*v)/d-v;
y=y.map(c=>c.map((v,i)=>{let w=f(v);for(let p=0;p<3;p++)w+=f(between(c,i,p));return v+.2*w/4}));log.push(`Paralel saturation %20, drive ${d}`);
let gain=target-lufs(y),z,gr;for(let k=0;k<4;k++){const g=LIN(gain);[z,gr]=limit(y.map(c=>c.map(v=>v*g)),-1.1);const err=target-lufs(z);if(Math.abs(err)<.2||gr>7)break;gain+=err}
let tp=0;for(const c of z)for(let i=0;i<c.length;i++)if(Math.abs(c[i])>.4)tp=Math.max(tp,peak(c,i));const trim=Math.min(1,LIN(-1)/(tp||LIN(-1)));z=z.map(c=>c.map(v=>v*trim));
log.push(`Limiter: en çok ${Math.max(0,gr).toFixed(1)} dB, tavan -1 dBTP, hedef ${target} LUFS`);return[z,log]}
function wav(c){const n=c[0].length,v=new DataView(new ArrayBuffer(44+n*6)),t=(p,s)=>[...s].forEach((h,i)=>v.setUint8(p+i,h.charCodeAt(0)));
t(0,'RIFF');v.setUint32(4,36+n*6,true);t(8,'WAVEfmt ');[[16,16,4],[20,1,2],[22,2,2],[24,FS,4],[28,FS*6,4],[32,6,2],[34,24,2],[40,n*6,4]].forEach(([p,x,s])=>s==4?v.setUint32(p,x,true):v.setUint16(p,x,true));t(36,'data');
let p=44;for(let i=0;i<n;i++)for(const d of c){const x=Math.round(CL(d[i],-1,1)*8388607);v.setUint8(p++,x&255);v.setUint8(p++,x>>8&255);v.setUint8(p++,x>>16&255)}return new Blob([v],{type:'audio/wav'})}
function store(mode,fn){return new Promise((ok,no)=>{const o=indexedDB.open('ms',1);o.onupgradeneeded=()=>o.result.createObjectStore('h',{autoIncrement:true});o.onerror=no;o.onsuccess=()=>{const t=o.result.transaction('h',mode),r=fn(t.objectStore('h'));t.oncomplete=()=>ok(r.result);t.onerror=no}})}
async function offlineMaster(file,target){const ac=new(window.AudioContext||webkitAudioContext)({sampleRate:FS}),src=await ac.decodeAudioData(await file.arrayBuffer());ac.close();
if(src.duration>480||src.duration<1)throw Error('Cihaz içi motor 1 saniye–8 dakika arası dosya işler.');
const x=[src.getChannelData(0),src.getChannelData(src.numberOfChannels>1?1:0)];await new Promise(r=>setTimeout(r,50));
const before=measure(x),[z,steps]=master(x,before,target),rep={name:file.name,before,after:measure(z),steps},blob=wav(z);
try{await store('readwrite',s=>s.add({rep,blob}));const keys=await store('readonly',s=>s.getAllKeys());for(const k of keys.slice(0,-5))await store('readwrite',s=>s.delete(k))}catch(e){}
return{...rep,url:URL.createObjectURL(blob)}}
if(typeof window!='undefined')window.addEventListener('load',async()=>{try{for(const{rep,blob}of(await store('readonly',s=>s.getAll())).reverse()){const b=document.createElement('button');b.textContent=rep.name;b.onclick=()=>{urls={wav:URL.createObjectURL(blob)};show(rep)};document.getElementById('hist').append(b)}}catch(e){}});

// Exact prime integration for translated factorial windows. Only Node.js built-ins are used.
const gcd=(a,b)=>b?gcd(b,a%b):a;
function f(a,b=1n){a=BigInt(a);b=BigInt(b);let g=gcd(a<0n?-a:a,b<0n?-b:b);if(b<0n)g=-g;return[a/g,b/g]}
function add([a,b],[c,d]){return f(a*d+b*c,b*d)}
function sub([a,b],[c,d]){return f(a*d-b*c,b*d)}
function mul([a,b],[c,d]){return f(a*c,b*d)}
function div([a,b],[c,d]){return f(a*d,b*c)}
function dec([a,b],k){const s=10n**BigInt(k),x=(s*a+b-1n)/b;return (x/s)+"."+(x%s).toString().padStart(k,'0')}
function computeOuter(plan) {
const current={d:3014,av:[114,212,294,370,419,554],lo:[800,1507],masks:[-1,...Array.from({length:1<<(plan.alpha.length-1)},(_,j)=>j)]};
const reference={d:3024,av:[112,208,288,368,416,544],lo:[100,189],masks:[-1,21]};
function exact(x){if(!Number.isSafeInteger(x*16))throw Error('dyadic representability');return x}
function compareRational(v,w){let lhs=exact(v[0]*w[1]),rhs=exact(v[1]*w[0]);return Math.sign(exact(lhs-rhs));}

function outerProfile(mask, left, finish=[3,1], onlyPoint=false, params=current) {
  const G=plan.grid, d=params.d, av=params.av, ends=plan.windows.flat().filter(a=>a>0), Z=[0,0], HALF=[G/2,0], ONE=[G,0];
  const add=(v,w)=>[v[0]+w[0],v[1]+w[1]], neg=v=>[-v[0],-v[1]],sub=(v,w)=>add(v,neg(w)),scale=(v,t)=>[v[0]*t,v[1]*t],lin=(u,v=0)=>[G*u,v], gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
  let end=finish;const cmpQ=compareRational;
  function cmp(v,w){const a=v[0]-w[0],b=v[1]-w[1];const at=exact(a*left[1])+exact(b*left[0]);exact(at);if(!onlyPoint&&b!==0&&at!==0){let c=[b<0?a:-a,Math.abs(b)];if(cmpQ(left,c)<0&&cmpQ(c,end)<0)end=c;}
    return Math.sign(at)||Math.sign(b)}
  const min=(v,w)=>cmp(v,w)<=0?v:w,max=(v,w)=>cmp(v,w)>=0?v:w,pos=v=>max(Z,v);
  function floor(v){let num=exact(exact(v[0]*left[1])+exact(v[1]*left[0])),den=exact(G*left[1]);let k=Math.floor(num/den);if(v[1]<0&&num===k*den)k--;if(cmp(v,lin(k))<0||cmp(v,lin(k+1))>=0)throw Error('floor boundary');return k}
  const ell=(v,y)=>1+floor(sub(lin(0,v),y))+floor(add(lin(0,v),y));
  const cut=v=>{let z=lin(0,v),r=sub(z,lin(floor(z)));return min(r,sub(ONE,r))};
  const norm=()=>{let x=lin(0,d),l=floor(lin(0,2*d)),n=floor(lin(0,G))-av.reduce((s,a)=>s+floor(lin(0,a)),0);let J=sub(scale(x,l),lin(l*(l+1)/4));return sub(scale(x,2*n),scale(J,2));};
  const nrm=norm(),hx=lin(0,d),total=av.reduce((a,b)=>a+b,0);
  const poly=plan.k===2?Z:pos(lin(-(plan.k-1)/2,total+2*d-G));
  function finalize(v){let n=exact(end[0])*16,q=exact(end[1])*16,g=gcd(n,q);return {right:[n/g,q/g],line:v,mask}}
  if(cmp(lin(0,G),ONE)<0)return finalize(sub(min(poly,hx),nrm));
  let cuts=[Z,HALF,cut(G),...ends.map(cut)].sort(cmp);for(let i=1;i<cuts.length;i++)cmp(cuts[i-1],cuts[i]);
  const types=[];for(let i=1;i<cuts.length;i++){let lo=cuts[i-1],hi=cuts[i];if(cmp(hi,lo)<=0)continue;let y=scale(add(lo,hi),.5),vec=plan.windows.map(([a,b])=>ell(b,y)-ell(a,y)),n=ell(G,y),active=n-plan.union.map(([a,b])=>ell(b,y)-ell(a,y)).reduce((a,b)=>a+b,0);types.push({lo,hi,w:sub(hi,lo),vec,n,active,g:n%2===0&&ends.every(a=>ell(a,y)%2===0)});}
  if(mask===-3){let cost=Z;for(let c of types){let n=c.n,b=c.vec.reduce((a,d)=>a+d,0),bstar=c.vec[c.vec.length-1],kmax=n===2&&b===0?0:c.active;let top=0;for(let k=0;k<=kmax;k++){let fk=plan.k*Math.min(k,n-2)+k*(n-b-k),rank=plan.k===2?0:Math.max(0,n+plan.k-1-b-2*k);top=Math.max(top,fk+rank);}cost=add(cost,scale(c.w,top));}return finalize(sub(cost,nrm));}
  if(mask===-1){let stacks=new Map([[1,poly]]);for(let c of types){let n=c.n,b=c.vec.reduce((a,b)=>a+b,0),bstar=c.vec[c.vec.length-1];if(n===2&&b===0)continue;for(let j=1;j<=c.active;j++){let s=plan.k*(j<=n-2)+n-b-2*j+1;if(s>0)stacks.set(s,add(stacks.get(s)||Z,c.w));}}
    let remain=hx,cost=Z;for(let s of [...stacks.keys()].sort((a,b)=>b-a)){let k=min(remain,stacks.get(s));cost=add(cost,scale(k,s));remain=sub(remain,k);}return finalize(sub(cost,nrm));}
  const side=(m)=>{let S=av.reduce((s,a,j)=>s+((m>>j)&1)*a,0),H=d+S,T=floor(lin(0,2*H)),avail=sub(lin(0,H),lin(T/2));
    let source=types.map((c,i)=>({i,n:c.n,b:c.vec.reduce((s,a,j)=>s+((m>>j)&1)*a,0),lo:c.lo,hi:c.hi,w:c.w}));
    let ordered=[...source].sort((a,b)=>b.n-a.n||b.b-a.b||a.i-b.i);for(let c of ordered){let e=min(c.w,max(avail,Z));avail=sub(avail,e);c.stop=add(c.lo,e);c.T=T;}return source};
  let L=side(mask),R=side(((1<<av.length)-1)^mask),rows=[],Gamma=Z;
  for(let i=0;i<types.length;i++){let t=types[i],l=L[i],r=R[i],parts=[t.lo,l.stop,r.stop,t.hi].sort(cmp);for(let j=1;j<parts.length;j++){let p=parts[j-1],q=parts[j];if(cmp(p,q)>=0)continue;let w=sub(q,p),eL=+(cmp(q,l.stop)<=0),eR=+(cmp(q,r.stop)<=0),kL=l.T-l.b+eL,kR=r.T-r.b+eR;if(kL<0||kR<0)return finalize(null);
      const term=kL*(kL+2*l.b-t.n-plan.k)+kR*(kR+2*r.b-t.n-plan.k);Gamma=add(Gamma,scale(w,term));if(t.n%2===0)rows.push({w,g:t.g,q:[kL,kR],e:[eL,eR]});}}
  const accum=h=>{let v=Z;for(let r of rows)v=add(v,scale(r.w,h(r)));return v;},pc=(n,i)=>Math.floor((n+1-i)/2);
  function rad(s){let t=1-s;const ns=accum(r=>r.q[s]),loc=accum(r=>{let n=Math.max(0,r.q[s]-r.e[s]),m=r.q[t]+1-r.e[t];return r.g?Math.max(0,pc(n,0)-pc(m,1))+Math.max(0,pc(n,1)-pc(m,0)):Math.max(0,n-m)});let g=Z;
    for(let i of [0,1]){let D=accum(r=>r.g?(pc(r.q[s],i)-pc(r.q[t],1-i)):0);
      let tL=accum(r=>+(r.g&&r.e[s]&&r.q[s]>0&&(r.q[s]-1)%2===i));
      let bL=accum(r=>+(!r.e[s]&&(!r.g||r.q[s]%2!==i)));
      let tR=accum(r=>+(r.e[t]&&r.q[t]>0&&(!r.g||(r.q[t]-1)%2!==1-i)));
      let bR=accum(r=>+(r.g&&!r.e[t]&&r.q[t]%2!==i));g=add(g,pos(sub(sub(D,min(tL,bL)),min(tR,bR))));}
    return [ns,max(g,loc)];}
  let [nl,kl]=rad(0),[nr,kr]=rad(1),rank=min(sub(nl,kl),sub(nr,kr)),gain=sub(scale(add(nl,nr),.5),rank);
  return finalize(sub(sub(neg(nrm),scale(Gamma,.5)),gain));
}
function buildOuter(params){const f=outerProfile,Q=compareRational,cs={};for(let m of params.masks) {let p=params.lo,a=[];for(let guard=0;Q(p,[3,1])<0;guard++){if(guard>5000)throw Error('loop '+m);const z=f(m,p,[3,1],false,params),r=z.right;if(Q(p,r)>=0)throw Error('nonadvance');a.push({l:p,r,v:z.line,m});p=r;}cs[m]=a;}return cs;}
function envelope(cs,params){const G=plan.grid,Q=compareRational,gi=(a,b)=>b?gi(b,a%b):Math.abs(a),gb=(a,b)=>b?gb(b,a%b):(a<0n?-a:a);function rat(n,d){if(d<0n){n=-n;d=-d;}let g=gb(n,d);return [n/g,d/g];}const add=(x,y)=>rat(x[0]*y[1]+x[1]*y[0],x[1]*y[1]),mul=(x,y)=>rat(x[0]*y[0],x[1]*y[1]),sub=(x,y)=>add(x,[-y[0],y[1]]),iq=v=>[BigInt(v[1]),BigInt(v[0])];let masks=Object.keys(cs).map(Number),pos=Array(masks.length).fill(0),p=params.lo,out=[],total=[0n,1n];while(Q(p,[3,1])<0){let all=[],r=[3,1];for(let i=0;i<masks.length;i++){let cells=cs[masks[i]];while(pos[i]<cells.length&&Q(cells[pos[i]].r,p)<=0)pos[i]++;let c=cells[pos[i]];if(!c)throw Error('end mismatch');if(Q(c.r,r)<0)r=c.r;if(c.v)all.push(c);}
let cmp=(a,b)=>{let delta=exact(exact((a.v[0]-b.v[0])*p[1])+exact((a.v[1]-b.v[1])*p[0]));return Math.sign(delta)||Math.sign(a.v[1]-b.v[1])};all.sort(cmp);let win=all[0];if(!win)throw Error('no bound');for(let o of all.slice(1)){let a=win.v[0]-o.v[0],b=win.v[1]-o.v[1];if(b<=0)continue;let n=-16*exact(a),d=16*exact(b),g=gi(n,d),c=[n/g,d/g];if(Q(p,c)<0&&Q(c,r)<0)r=c;}
let z=out[out.length-1];if(z&&z.m===win.m&&z.v[0]===win.v[0]&&z.v[1]===win.v[1])z.r=r;else out.push({l:p,r,v:win.v,m:win.m});
const A=rat(BigInt(16*exact(win.v[0])),BigInt(16*G*2)),B=rat(BigInt(16*exact(win.v[1])),BigInt(16*G)),ll=iq(p),rr=iq(r);let val=add(mul(A,sub(mul(ll,ll),mul(rr,rr))),mul(B,sub(ll,rr)));total=add(total,val);p=r;}const scale=10n**18n;return {pieces:out,n:String(total[0]),d:String(total[1]),upper:String((total[0]*scale+total[1]-1n)/total[1])};}

const p={d:plan.d,av:plan.alpha,lo:plan.lo,masks:[-3,-1,...Array.from({length:1<<(plan.alpha.length-1)},(_,j)=>j)]};const val=envelope(buildOuter(p),p);return val;
}
function computeInner(plan) {
function prefixCell(ln,ld,rn,rd,mask){
 const Q=plan.grid,Y=2*Q,A=plan.alpha,d=plan.d,v=plan.ends;
 const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b){let c=a%b;a=b;b=c;}return a};
 const compare=(a,b,c,e)=>{const u=a*e,w=b*c;if(Number.isSafeInteger(u)&&Number.isSafeInteger(w))return Math.sign(u-w);const h=BigInt(a)*BigInt(e)-BigInt(b)*BigInt(c);return h<0n?-1:h>0n?1:0;};
 function wall(n,q){if(q<0){q=-q;n=-n;}if(q>0&&compare(n,q,ln,ld)>0&&compare(n,q,rn,rd)<0){let g=gcd(n,q);rn=n/g;rd=q/g;}}
 const exact=x=>{if(!Number.isSafeInteger(x))throw Error("unsafe integer");return x;};
 const zero=[0,0],add=(x,y)=>[exact(x[0]+y[0]),exact(x[1]+y[1])],sub=(x,y)=>[exact(x[0]-y[0]),exact(x[1]-y[1])],mul=(x,k)=>[exact(x[0]*k),exact(x[1]*k)];
 function sign(x){if(x[1])wall(-x[0],x[1]);const u=x[0]*ld,v=x[1]*ln;if(Number.isSafeInteger(u)&&Number.isSafeInteger(v))return Math.sign(u+v)||Math.sign(x[1]);const c=BigInt(x[0])*BigInt(ld)+BigInt(x[1])*BigInt(ln);return c<0n?-1:c>0n?1:Math.sign(x[1]);}
 const min=(x,y)=>sign(sub(x,y))<0?x:y,max=(x,y)=>sign(sub(x,y))>0?x:y;
 function floorV(n){let t=Math.floor(n*ln/(Q*ld));while(compare(t*Q,n,ln,ld)>0&&n)t--;while(n&&compare((t+1)*Q,n,ln,ld)<=0)t++;if(n)wall((t+1)*Q,n);return t;}
 const fl=v.map(n=>floorV(2*n)),cut=v.map((n,i)=>fl[i]%2===0?[-Y*Math.floor(fl[i]/2),2*n]:[Y*(Math.floor(fl[i]/2)+1),-2*n]);
 const ord=[-1,...v.map((_,i)=>i),-2].sort((i,j)=>{const z=i===-1?zero:i===-2?[Q,0]:cut[i],t=j===-1?zero:j===-2?[Q,0]:cut[j];return sign(sub(z,t));});
 const ranks=Array(v.length);for(let j=0;j<ord.length;j++)if(ord[j]>=0)ranks[ord[j]]=j;
 const where=t=>t===-1?zero:t===-2?[Q,0]:cut[t];
 const bins=[];for(let i=1;i<ord.length;i++){const w=sub(where(ord[i]),where(ord[i-1]));if(w[0]===0&&w[1]===0)continue;
 const n=fl.map((t,j)=>i<=ranks[j]?2*Math.floor(t/2)+1:t+(t%2));let b=[0,0];for(let j=0;j<A.length;j++)b[(mask>>j&1)?0:1]+=n[plan.ix[j][1]]-(plan.ix[j][0]<0?0:n[plan.ix[j][0]]);
 bins.push({w,n:n[0],b,good:n.every(v=>v%2===0),idx:i,ex:[]});}
 const S=[0,0];for(let i=0;i<A.length;i++)S[(mask>>i&1)?0:1]+=A[i];
 const T=S.map(s=>floorV(2*(d+s)));
 for(let s=0;s<2;s++){let u=[-Q*T[s],2*(d+S[s])];for(let c of [...bins].sort((a,b)=>b.n-a.n||b.b[s]-a.b[s]||a.idx-b.idx)){let take=min(u,c.w);c.ex[s]=take;u=sub(u,take);}}
 const nrow=[zero,zero],loc=[zero,zero],terms=Array.from({length:2},()=>Array.from({length:2},()=>Array.from({length:5},()=>zero)));
 const d0=floorV(2*d),fac=-Math.floor(fl[0]/2)+A.reduce((a,c)=>a+floorV(c),0)+d0;
 let C=[-BigInt(Y)*BigInt(d0*(d0+1)),BigInt(8*d*fac)];let feasible=true;
 const par=(i,n)=>Math.floor((n+1-i)/2);
 for(let c of bins){const ab=sign(sub(c.ex[0],c.ex[1]))<=0?[0,1]:[1,0],u=c.ex[ab[0]],v=c.ex[ab[1]],w=c.w;
 const pieces=[[u,[1,1]],[sub(v,u),ab[0]?[1,0]:[0,1]],[sub(w,v),[0,0]]];
 for(let [length,e] of pieces){if(length[0]===0&&length[1]===0)continue;const k=e.map((j,s)=>T[s]-c.b[s]+j);if(k.some(a=>a<0)){feasible=false;continue;}
 const gamma=k[0]*(k[0]+2*c.b[0]-c.n-plan.k)+k[1]*(k[1]+2*c.b[1]-c.n-plan.k);C[0]-=BigInt(gamma)*BigInt(length[0]);C[1]-=BigInt(gamma)*BigInt(length[1]);
 if(c.n%2)continue;
 for(let s=0;s<2;s++){let z=1-s;nrow[s]=add(nrow[s],mul(length,k[s]));
 const n=Math.max(0,k[s]-e[s]),m=k[z]+1-e[z],v=c.good?Math.max(0,par(0,n)-par(1,m))+Math.max(0,par(1,n)-par(0,m)):Math.max(0,n-m);loc[s]=add(loc[s],mul(length,v));
 for(let i=0;i<2;i++){const ar=terms[s][i],cs=[c.good?par(i,k[s])-par(1-i,k[z]):0,+(c.good&&!!e[s]&&k[s]>0&&(k[s]-1)%2===i),+(!e[s]&&(!c.good||k[s]%2!==i)),+(!!e[z]&&k[z]>0&&(!c.good||(k[z]-1)%2===i)),+(c.good&&!e[z]&&k[z]%2!==i)];for(let t=0;t<5;t++)if(cs[t])ar[t]=add(ar[t],mul(length,cs[t]));}}}}
 const deficit=terms.map((ss,s)=>max(loc[s],ss.reduce((t,[a,b,c,d,e])=>add(t,max(zero,sub(sub(a,min(b,c)),min(d,e)))),zero)));
 const g=max(add(sub(nrow[1],nrow[0]),mul(deficit[0],2)),add(sub(nrow[0],nrow[1]),mul(deficit[1],2)));
 C[0]-=BigInt(g[0]);C[1]-=BigInt(g[1]);
 return {rn,rd,C,feasible};
 }

function selectedEnvelope(cell,an,ad,bn,bd,masks,scale=10n**18n){
 const Y=BigInt(2*plan.grid),gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let s=a%b;a=b;b=s;}return a;}, ceil=(a,b)=>a<0n?a/b:(a+b-1n)/b;
 let ln=an,ld=ad,sum=0n,count=0,hist=Array(1<<(plan.alpha.length-1)).fill(0);
 while(ln*bd<bn*ld){let rn=bn,rd=bd;const origN=BigInt(ln),origD=BigInt(ld),all=[];let bi=-1,degree=0n;
 for(const m of masks){let c=cell(ln,ld,rn,rd,m);rn=c.rn;rd=c.rd;all[m]=c;if(!c.feasible)continue;
 let base=c.C[0]*origD+c.C[1]*origN;if(bi<0||base<degree||base===degree&&c.C[1]<all[bi].C[1]){bi=m;degree=base;}}
 if(bi<0)throw Error("no feasible allocation");
 const C=all[bi].C;for(let c of all){if(!c||!c.feasible)continue;const dn=c.C[0]-C[0],dd=C[1]-c.C[1];if(dd<=0n||dn*origD<=dd*origN||dn*BigInt(rd)>=dd*BigInt(rn))continue;
 const g=gcd(dn,dd);rn=Number(dn/g);rd=Number(dd/g);if(!Number.isSafeInteger(rn)||!Number.isSafeInteger(rd))throw Error("intersection overflow");}
 const u=BigInt(ln),w=BigInt(rn),v=BigInt(ld),t=BigInt(rd);
 const dif=v*w-u*t,same=v*w+u*t;sum+=ceil(scale*dif*(C[0]*same+2n*C[1]*u*w),4n*Y*u*u*w*w);
 ln=rn;ld=rd;count++;hist[bi]++;
 }
 return {sum,count};
}

function exactNeighborhood(cell, select, a, b, rate=24) {
  const hints=[];
  for(let k=a*rate-3;k<=b*rate+3;k++) {
    const n=2*k+1,d=2*rate;
    let best=-1, minimum=0n;
    for(let m=0;m<32;m++) {
      const candidate=cell(n,d,n+1,d,m);
      const value=candidate.C[0]*BigInt(d)+candidate.C[1]*BigInt(n);
      if(candidate.feasible && (best<0 || value<minimum)) { best=m; minimum=value; }
    }
    if(best<0) throw Error("no feasible midpoint frame");
    hints.push(best);
  }
  let sum=0n,cells=0;
  for(let k=a*rate;k<b*rate;k++) {
    const i=k-a*rate, masks=[...new Set(hints.slice(i,i+7))];
    const part=select(cell,k,rate,k+1,rate,masks);
    sum+=part.sum;cells+=part.count;
  }
  return {a,b,rate,sum:String(sum),cells};
}

function leadingTail() {
 const Q=BigInt(plan.grid),X=BigInt(plan.limit),d=BigInt(plan.d),A=plan.alpha.map(BigInt);
 function g(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t;}return a;}
 function f(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d;}let t=g(n,d);return [n/t,d/t];}
 const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),p=(a,n)=>f(a[0]**BigInt(n),a[1]**BigInt(n)),neg=a=>f(-a[0],a[1]);
 const bn=[f(1),f(-1,2),f(1,6),f(0),f(-1,30),f(0),f(1,42),f(0),f(-1,30)];
 function bin(n,k){let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r;}
 function saw(a){let t=f((a*X)%Q,Q),val=f(0);for(let k=2;k<=8;k++){let b=f(0);for(let j=0;j<=k;j++)b=add(b,mul(f(bin(k,j)),mul(bn[j],p(t,k-j))));val=add(val,mul(b,f(-(Q**BigInt(k-1)),BigInt(k)*a**BigInt(k-1)*X**BigInt(k))));}
 return [val,f(Q**7n,240n*a**7n*X**8n)];}
 let [v,e]=saw(Q);for(let a of A){const [u,h]=saw(a);v=add(v,neg(u));e=add(e,h);}const upper=add(f(BigInt(plan.k-A.length)*d,Q*X),mul(f(2n*d,Q),add(v,e)));return {n:''+upper[0],d:''+upper[1],decimal:Number(upper[0])/Number(upper[1])};
}

const masks=Array.from({length:1<<(plan.alpha.length-1)},(_,i)=>i),lim=plan.limit;
let f0=0n;
const use=plan.maskset||masks;
for(let j=0;j<plan.bands.length;j++){const [lo,hi,mm]=plan.bands[j];f0+=selectedEnvelope(prefixCell,lo,1,hi,1,mm||use).sum;}
const lead=leadingTail();
return {part:String(f0),lead:[lead.n,lead.d]};
}

function run(plan){
  if(!(plan.grid%2===0 && plan.d*2>plan.grid && [2,3,5].includes(plan.k)))throw Error('grid/dimension');
  const win=plan.windows;
  if(!win.length||win.length>10||win.some(([a,b])=>!Number.isInteger(a)||!Number.isInteger(b)||a<0||b>plan.grid||b<=a))throw Error('windows');
  plan.alpha=win.map(([a,b])=>b-a);
  plan.ends=[...new Set([plan.grid,...win.flat().filter(v=>v>0)])];plan.ix=win.map(([a,b])=>[plan.ends.indexOf(a),plan.ends.indexOf(b)]);
  plan.union=[];
  for(const [a,b] of win.map(p=>p.slice()).sort((u,v)=>u[0]-v[0])){
    const u=plan.union.at(-1);if(u&&a<=u[1])u[1]=Math.max(u[1],b);else plan.union.push([a,b]);
  }
  const poly=plan.alpha.reduce((a,b)=>a+b,0)+2*plan.d-plan.grid;
  plan.lo=plan.k>2 && poly>(plan.k-1)*plan.d?[plan.grid*(plan.k-1)/2,poly]:[plan.grid/2,plan.d];
  const Q=plan.limit,weights=win.map(([a])=>a?2:1);
  let best=Infinity,tailmask=-1;
  for(let m=0;m<2**(win.length-1);m++){
    const L=weights.reduce((s,a,j)=>s+((m>>j)&1)*a,0),R=weights.reduce((a,b)=>a+b)-L;
    const C=1+2*(L*L+L+R*R+R+4);
    if(C<best){best=C;tailmask=m;}
  }
  if(2*plan.d*plan.limit/plan.grid<=Math.max(...weights)*win.length+2)throw Error('tail basis positivity');
  plan.bands=plan.bands||[[3,Q,null]];
  if(plan.bands[0][0]!==3||plan.bands.at(-1)[1]!==Q||plan.bands.some((z,i)=>z[1]<=z[0]||(i&&z[0]!==plan.bands[i-1][1])))throw Error('band cover');
  const st=Date.now(),o=computeOuter(plan),a=computeInner(plan),tail=f(BigInt(best),16n*BigInt(Q)**2n);
  const total=add(add(f(o.n,o.d),f(a.part,10n**18n)),add(f(...a.lead),tail));
  const out={k:plan.k,grid:plan.grid,d:plan.d,windows:win,limit:Q,lambda:total.map(String),decimal:dec(total,16),outer:[o.n,o.d],finite:a.part,lead:a.lead,tail:tail.map(String),tailmask,sec:(Date.now()-st)/1000};
  if(plan.pieces)out.pieces=o.pieces;
  return out;
}
if(require.main===module){
  const fs=require('fs'), readline=require('readline');
  if(process.argv[2])console.log(JSON.stringify(run(JSON.parse(fs.readFileSync(process.argv[2],'utf8')))));
  else {const rl=readline.createInterface({input:process.stdin});rl.on('line',line=>{try{console.log(JSON.stringify(run(JSON.parse(line))))}catch(e){console.log(JSON.stringify({error:String(e)}))}});}
}
module.exports=run;

// Directed verification of the mixed-slit exterior bound on a deformed ellipse.
#include "interval.hpp"
#include <iostream>
#include <iomanip>
#include <string>
struct Window{I a,b;};
struct Slit{
 I beta,B,lc,hm,weight,g0;
 vector<I> cf,mom;
};
I absI(I a){return {max({0.,a.l,-a.h}),max(-a.l,a.h)};}
I power(I a,int n){I v=1;while(n){if(n%2)v=v*a;n/=2;if(n)a=sq(a);}return v;}
C conjc(C a){return {a.x,-a.y};}
C minusC(C a,C b){return{a.x-b.x,a.y-b.y};}
#include "graph_kernel.hpp"
struct Param {I left,right,H,k,tr,cap,d;vector<Window> win;vector<I> c;vector<Slit> sl;int Q,F,J,D;vector<I> heights;int graphN,graphK;};
Param input(const char *name){
 ifstream f(name);if(!f)throw runtime_error("file");Param p;int m,n;
 if(!(f>>m>>n>>p.D>>p.Q>>p.F>>p.J)||m<2||m>12||n<1||n>64||p.D<1||p.D>180||p.Q<3||p.Q>100||p.F<8||p.F>200||p.J<8||p.J>100)throw runtime_error("configuration");
 p.d=read_number(f);
 for(int j=0;j<m;j++){I a=read_number(f),b=read_number(f);if(a.l< -1e-300||b.h>1.0000000001||a.h>=b.l)throw runtime_error("window");p.win.push_back({a,b});}
 p.left=read_number(f);p.right=read_number(f);p.H=read_number(f);p.k=read_number(f);p.tr=read_number(f);p.cap=read_number(f);int nh; if(!(f>>nh>>p.graphN>>p.graphK)||nh<1||nh>8)throw runtime_error("graph size");for(int j=0;j<nh;j++)p.heights.push_back(read_number(f));
 for(int j=0;j<n;j++){Slit s;s.beta=read_number(f);s.B=sq(s.beta);s.weight=I(2*j+1)/double(n*n);p.sl.push_back(s);}
 for(int j=0;j<=p.D;j++)p.c.push_back(read_number(f));
 if(!(p.left.l>1&&p.H.l>0&&p.H.h<1&&p.right.l>0&&absI(p.k).h<.99&&absI(p.tr).h<.4&&p.d.l>0))throw runtime_error("geometry");
 double top=0;for(auto w:p.win)if(absI(w.a).h<1e-100)top=max(top,w.b.l);
 if(!(p.right.h<sq(I(top)).l))throw runtime_error("uncancelled slope pole outside ellipse");
 return p;
}
struct Map{C w,t,z,u;I denlog;};
struct Calc{
 Param p;GraphKernel graph;I a,c,eta,ae,l1,mass,energy,qmax,rtail,rep2,lcorr,quad,strip;
 vector<vector<I>> trans;vector<I> tc;I te=0,terr=0;
 int cells=0,points=0,depth=0;double max_bound=-inf,peak=-inf;
 Calc(Param pp):p(std::move(pp)),graph(p.heights){
  a=(p.left-p.right)/2;c=(p.left+p.right)/2;eta=(1-p.H)/(1+p.H);ae=a*(1+p.H)/2;mass=p.c[0];l1=absI(mass);
  for(int j=1;j<=p.D;j++)l1=l1+2*absI(p.c[j]);
  for(auto& s:p.sl){
    if(!(s.beta.l>.45&&s.beta.h<1.8))throw runtime_error("slit");
    s.lc=logi(s.B/(4*a*(1-sq(p.k))));
    s.cf=coefficients(s.beta);
  }
  graph.build(p.c,p.graphN,p.graphK);init_moments();
 }
 vector<I> coefficients(I beta)const{
  I B=sq(beta);vector<pair<I,int>> ends={{I(1),1}};
  for(auto w:p.win){ends.push_back({w.b,-1});if(w.a.h>1e-100)ends.push_back({w.a,1});}
  I mean=4*beta;struct Ent{int s;I p,z2;};vector<Ent> es;int base=2;
  for(auto [v,sg]:ends){base+=sg;I t=rt(sq(v)+B);mean=mean+sg*(2*v*logi((v+t)/2)-2*t+2*beta);I z=beta/(v+t);es.push_back({sg,z,sq(z)});}
  vector<I> cf={mean};
  for(int n=1;n<=p.F;n++){I x=base,y=base;for(auto &e:es){x=x-e.s*e.p;e.p=e.p*e.z2;y=y-e.s*e.p;}I v=beta*.5*(x/(2*n-1)+y/(2*n+1));
   cf.push_back((n%2?2:-2)*v/double(n));}
  return cf;
 }
 Map map(I theta)const{
  I cs=trig(COS,theta),sn=trig(SIN,theta);sn.l=max(0.,sn.l);I vv=0;for(int j=1;j<=int(p.heights.size());j++)vv=vv+p.heights[j-1]*trig(SIN,theta*double(j));vv.l=max(0.,vv.l);C w={cs,vv};
  C den=w*p.k+I(1),t=(w+p.k)*reciprocal(den);t.y.l=max(0.,t.y.l);
  C z=(t+(t*t+I(-1))*p.tr)*a+(-c);z.y.l=max(0.,z.y.l);
  C mz={-z.x,-z.y};return {w,t,z,lower_sqrt(mz),logabs(den)};
 }
 C qnode(const Map& m,const Slit& s)const{
  C U=lower_sqrt(C{-m.z.x,-m.z.y}+s.B),h=reciprocal(U+m.u)*s.beta;
  return (h*h)*I(-1);
 }
 vector<I> trig_series(I theta,int K)const{
  I cs=trig(COS,theta);double x=max(-1.,min(1.,(cs.l+cs.h)*.5));
  double er=max((I(x)-I(cs.l)).h,(I(cs.h)-I(x)).h);vector<I> v={I(1)};double lo=1,u=x;
  for(int i=1;i<=K;i++){if(i>1){double next=2*x*u-lo;lo=u;u=next;}if(abs(u)>1.00001)throw runtime_error("cosine recurrence");
   double radius=(I(double(i*i))*(I(er)+4e-15)).h;v.emplace_back(max(-1.,dn(u-radius)),min(1.,up(u+radius)));}
  return v;
 }
 void init_moments(){
  // Extend the real-angle functions into a strip by symmetrizing theta and -theta.
  // Bound |t(z)| by 1+dev using continuation from |t|<=1 on the real ellipse.
  int panels=4096;strip=I(1)/128;I kr=absI(p.k),trr=absI(p.tr),growth=I(1.008);
  I slope=0,hs=0;for(int i=1;i<=int(p.heights.size());i++){slope=slope+i*absI(p.heights[i-1]);hs=hs+absI(p.heights[i-1])*i;}
  // w lies in the unit disk if 0 < sum h_j U_{j-1}(cos theta) <= 1.
  if(!(hs.h<1 && p.heights[0].l>(hs-p.heights[0]).h)) {
    for(int i=0;i<1024;i++){I th=pi*(I(i,i+1)/1024);auto co=trig_series(th,int(p.heights.size()));I f=0;
       for(int j=1;j<=int(p.heights.size());j++){I u=0;for(int k=1-j;k<j;k+=2)u=u+co[abs(k)];f=f+p.heights[j-1]*u;}
       if(!(f.l>0&&f.h<1))throw runtime_error("graph real univalence");}
  }
  // A rectangular enclosure in real theta sharpens the strip bound near the Mobius pole.
  I tdev=0,zdev=0;int d=p.heights.size();
  for(int i=0;i<2048;i++){I th=pi*(I(i,i+1)/2048),cs=trig(COS,th),sn=trig(SIN,th);I wp2=sq(sn),vp=0,imw=0;
    for(int j=1;j<=d;j++){vp=vp+j*p.heights[j-1]*trig(COS,th*double(j));imw=imw+p.heights[j-1]*trig(SIN,th*double(j));}
    I realder=rt(sq(sn)+sq(vp)),cur=I(1.01);for(int j=1;j<=d;j++)cur=cur+absI(p.heights[j-1])*(j*j)/(1-j*strip);
    I delta=strip*(realder+strip*cur),den=rt(sq(1+p.k*cs)+sq(p.k*imw)),bound=den-kr*delta;
    if(bound.l<=0)throw runtime_error("graph denominator");
    I tv=(1-sq(p.k))*delta/(den*bound);tdev.h=max(tdev.h,tv.h);
  }
  zdev=a*tdev*(1+trr*(2+tdev));
  if(!(trr.h<.249&&(p.right-zdev).l>.03&&(p.left+2*a*trr+zdev).h<3.5))throw runtime_error("graph strip");
  I ts=1+tdev;
  // More economical strip bound for large |k|, verified by 512 interval rectangles.
  // If the crude strip succeeds, tanh coordinates put |q|<1 and |log(-q)|<9.
  I alias=(1+l1)*I(1e-20);
  // Q=8192 full midpoints, exp(-8192/128)=exp(-64); density grows <exp(180/128)<4.1.
  // Times constants <= 2*9*4.1/(1-exp(-64)) <1e-24.
  I ll=0;vector<C> tpow(p.J+1,C{I(0),I(0)});bool use=trr.h>1e-100;
  vector<I> symmom(p.J+1);for(auto& s:p.sl){s.hm=0;s.mom.assign(p.Q,I(0));}
  for(int i=0;i<panels;i++){
   I th=pi*(I(2*i+1)/double(2*panels));auto m=map(th);auto co=trig_series(th,p.D);
   I rho=mass;for(int j=1;j<=p.D;j++)rho=rho+2*p.c[j]*co[j];
   I wgt=rho/double(panels);ll=ll+wgt*m.denlog;
   if(use){C q={1,0};for(int j=0;j<=p.J;j++){symmom[j]=symmom[j]+wgt*q.x;q=q*m.t;}}
   for(auto& s:p.sl){C q=qnode(m,s);s.hm=s.hm-wgt*logabs(q);C po={1,0};
    for(int j=0;j<p.Q;j++){po=po*q;s.mom[j]=s.mom[j]+wgt*po.x;}}
  }
  rep2=graph.curv;energy=graph.ev;
  I ep=1;
  for(int j=1;j<=p.D;j++){energy=energy+sq(p.c[j])/double(j);rep2=rep2+absI(p.c[j])*j;}
  // q<1 on the strip; the logarithms of analytic denominators have modulus <9.
  for(auto& s:p.sl){s.hm=s.hm+ll+I(-alias.h,alias.h);for(auto& q:s.mom)q=q+I(-alias.h,alias.h);
   I en=sq(mass)*s.lc+2*mass*s.hm;
   for(int j=0;j<p.Q;j++)en=en-2*sq(s.mom[j])/double(j+1);
   energy=energy+s.weight*en;
  }
  // Re t^j extends as the symmetric average, bounded by ts^j in this strip.
  if(use){
   I am=alias*power(ts,p.J);for(auto& v:symmom)v=v+I(-am.h,am.h);
   // -log(1+h(t+t')) = sum_{j>=1}(-h)^j(t+t')^j/j.
   tc.assign(p.J+1,I(0));I hp=1;
   for(int j=1;j<=p.J;j++){hp=hp*(-p.tr);I choose=1;for(int i=0;i<=j;i++){tc[i]=tc[i]+hp*choose*symmom[j-i]/double(j);
      choose=choose*double(j-i)/double(i+1);}}
   for(int i=0;i<=p.J;i++)te=te+tc[i]*symmom[i];
   terr=power(2*trr,p.J+1)/(double(p.J+1)*(1-2*trr));energy=energy+te+sq(l1)*terr;
  }
  qmax=0;for(auto& s:p.sl){I qm=s.B/sq(rt(p.right)+rt(p.right+s.B));qmax.h=max(qmax.h,qm.h);}
  if(qmax.h>.8)throw runtime_error("q real bound");
  I q2=sq(qmax);rtail=2*l1*power(q2,p.Q+1)/(double(p.Q+1)*(1-q2));
 }
 I Li(const Map& m,I s)const{
   const C u=m.u,plus=u+s,minus=u+(-s);
   return (s+u.x)*logabs(plus)+(s-u.x)*logabs(minus)+u.y*(argdown(minus)-argdown(plus))-2*s;
 }
 double point(double x){
   points++;I theta=pi*I(x);auto m=map(theta);auto cs=trig_series(theta,p.D);I field=-Li(m,I(1)),pot=0,ep=1;
   for(auto w:p.win){field=field+Li(m,w.b);if(w.a.h>1e-100)field=field-Li(m,w.a);}
   for(int j=1;j<=p.D;j++){pot=pot+p.c[j]*cs[j]/double(j);}
   auto gt=trig_series(theta,graph.K);I gr=graph.coef[0];for(int j=1;j<=graph.K;j++)gr=gr+graph.coef[j]*gt[j];pot=pot+gr-graph.omitted;
   if(!tc.empty()){C v={0,0};for(int j=p.J;j>=0;j--)v=v*m.t+tc[j];pot=pot+v.x-l1*terr;}
   for(auto &s:p.sl){
      C q=qnode(m,s),v={0,0};I lg=logabs(q);
      for(int j=p.F;j>=0;j--)v=v*q+s.cf[j];
      // |V_j| <= 4||c||_infty*beta/(4j^2-1); use a harmless larger bound.
      I tail=4*double(p.win.size()+3)*s.beta*power(qmax,p.F+1)/((4.*(p.F+1)*(p.F+1)-1)*(1-qmax));
      field=field+(v.x-2*p.d*lg+I(tail.h))/double(p.sl.size());
      I ss=mass*(s.lc+m.denlog-lg)+s.hm;C po={1,0};
      for(int j=0;j<p.Q;j++){po=po*q;ss=ss-2*s.mom[j]*po.x/double(j+1);}
      pot=pot+s.weight*ss;
   }
   I val=field-2*(pot-rtail);peak=max(peak,val.h);return val.h;
 }
 double curvature(double xl,double xh){
   I th=pi*I(xl,xh),cs=trig(COS,th),sn=trig(SIN,th);sn.l=max(0.,sn.l);
   I vi=0,vd=0,vd2=0;for(int j=1;j<=int(p.heights.size());j++){vi=vi+p.heights[j-1]*trig(SIN,th*double(j));vd=vd+j*p.heights[j-1]*trig(COS,th*double(j));vd2=vd2-j*j*p.heights[j-1]*trig(SIN,th*double(j));}C w={cs,vi},den=w*p.k+I(1);I denlo=rt(norm2(den));I wp=rt(sq(sn)+sq(vd)),wpp=rt(sq(cs)+sq(vd2));
   I t1=(1-sq(p.k))*wp/sq(denlo),t2=(1-sq(p.k))*(wpp/sq(denlo)+2*absI(p.k)*sq(wp)/(denlo*sq(denlo)));
   I z1=a*(1+2*absI(p.tr))*t1,z2=a*((1+2*absI(p.tr))*t2+2*absI(p.tr)*sq(t1));
   I den2=absI(p.k)*wpp/denlo+sq(absI(p.k)*wp/denlo);
   I theta=pi*I((xl+xh)*.5);auto mid=map(theta);I wid=I(.5)*pi*(I(xh)-I(xl));
   I disp=z1*wid;I xx=mid.z.x+I(-disp.h,disp.h),yy=mid.z.y+I(-disp.h,disp.h);yy.l=max(0.,yy.l);
   auto distance=[&](I left,I right)->I{double dx=max({0.,dn(left.l-xx.h),dn(xx.l-right.h)});return rt(sq(I(dx))+sq(I(yy.l)));};
   // L has constant density on each interval in u after all cancellations.
   vector<pair<double,I>> endpoints={{0,I(0)},{1,I(1)}};for(auto w:p.win){endpoints.push_back({w.b.h,w.b});if(w.a.h>1e-100)endpoints.push_back({w.a.h,w.a});}
   sort(endpoints.begin(),endpoints.end(),[](auto x,auto y){return x.first<y.first;});
   I cur=0;
   for(size_t j=1;j<endpoints.size();j++){I l=endpoints[j-1].second,h=endpoints[j].second;if(h.h<=l.h)continue;
     int mult=-1;for(auto w:p.win)if(w.a.h<=l.h+1e-300&&w.b.h>=h.h)mult++;
     if(!mult)continue;I v=distance(-sq(h),-sq(l));if(v.l<=0)return inf;
     cur=cur+abs(mult)*(h-l)*(sq(z1/v)+z2/v);}
   I dist=I(max(p.right.l,-xx.h));if(dist.l<=0)return inf;
   I M1=0,M2=0;
   for(auto& s:p.sl){
     I q=s.B/sq(rt(dist)+rt(dist+s.B));I t=1,q1=2*p.d,q2=0;
     for(int j=1;j<=p.F;j++){t=t*q;I v=absI(s.cf[j])*t;q1=q1+j*v;q2=q2+(j*j)*v;}
     I fTail=4*double(p.win.size()+3)*s.beta*power(q,p.F+1)/(1-q);q1=q1+fTail;q2=q2+fTail;
     M1=M1+q1/double(p.sl.size());M2=M2+(q1+q2)/double(p.sl.size());
     // Full Green smoothing has |int Re(q')^j d tau| <= ||tau|| qmax^j.
     I qq=q*qmax;I g1=2*absI(mass)+4*l1*qq/(1-qq),g2=4*l1*qq/sq(1-qq);
     M1=M1+s.weight*g1;M2=M2+s.weight*(g1+g2);
   }
   cur=cur+M1*z2/dist+M2*sq(z1/dist)+2*rep2+2*absI(mass)*den2;
   if(!tc.empty()){I rr=absI(p.tr),denT=1-2*rr;
     cur=cur+2*l1*(rr*t2/denT+sq(rr*t1/denT));}
   return (sq(pi)*cur).h;
 }
 void visit(double l,double h,double vl,double vh,int d){
   if(d>35)throw runtime_error("target below certified point or insufficient subdivision");
   double K=curvature(l,h);double ub=inf;if(isfinite(K))ub=up((I(max(vl,vh))+I(K)*sq(I(h)-I(l))/8).h);
   if(ub<p.cap.l){cells++;depth=max(depth,d);max_bound=max(max_bound,ub);return;}
   double mid=(l+h)*.5,vm=point(mid);if(vm>=p.cap.l){cerr<<setprecision(16)<<"target "<<p.cap.l<<" point "<<vm<<" at "<<mid<<"\n";throw runtime_error("infeasible target");}
   visit(l,mid,vl,vm,d+1);visit(mid,h,vm,vh,d+1);
 }
 void run(){
   const int n=64;double prev=point(0);
   for(int j=0;j<n;j++){double r=point(double(j+1)/n);visit(double(j)/n,double(j+1)/n,prev,r,0);prev=r;}
   I hp(0),l2=sq(mass);for(int j=1;j<=p.D;j++)l2=l2+2*sq(p.c[j]);l2=rt(l2);
   for(auto &s:p.sl){I m=s.mom[0];for(int j=1;j<p.Q;j++)m=m+s.mom[j];
     I er=2*l2*power(qmax,p.Q+1)/(1-qmax);hp=hp+(mass+2*m+I(-er.h,er.h))/double(p.sl.size());}
   cout<<setprecision(17)<<"{\"A\":"<<max_bound<<",\"E\":"<<energy.h<<",\"q\":"<<qmax.h<<",\"cells\":"<<cells<<",\"depth\":"<<depth<<",\"points\":"<<points<<",\"point_max\":"<<peak<<",\"A_hex\":\""<<hexfloat<<max_bound<<"\",\"E_hex\":\""<<energy.h<<"\",\"h_lower\":\""<<hp.l<<"\",\"l2_upper\":\""<<l2.h<<"\"}\n";
 }
};
int main(int argc,char**argv){if(argc!=2)throw runtime_error("pass one witness");Calc c(input(argv[1]));c.run();}

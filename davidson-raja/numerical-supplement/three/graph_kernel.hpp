// Trapezoidal enclosure of the regular part of a trigonometric graph's self kernel.
struct GraphKernel {
 vector<I> h,coef;I l1,mass,ev,curv,alias,omitted,lower;int n,K;
 // Dlog(z) uses a small table of rigorously enclosed logarithms.
 vector<I> lt;
 GraphKernel(vector<I> heights):h(heights){for(int i=0;i<=128;i++)lt.push_back(logi(I(1+i/128.)));}
 double logval(double v,bool upper){
    int k=0;double x=frexp(v,&k)*2;k-=1;
    int i=int(lround((x-1)*128));double a=1+i/128.;
    // Sterbenz subtraction is exact, all operands dyadic; |u|<1/256.
    double u=(x-a)/a;
    double y=u*(1+u*(-.5+u*(1./3+u*(-.25+u*(.2-u/6)))));
    // |Taylor remainder| < (1/256)^7/(7(1-1/256)); evaluation and division error < 1e-17.
    I z=lt[i]+I(y-2e-16,y+2e-16)+k*lt[128];
    return upper?z.h:z.l;
 }
 I fastlog(I v){if(v.l<=0)throw runtime_error("log grid failed");return {logval(v.l,false),logval(v.h,true)};}
 vector<I> trigs(I theta,int M)const{
    double x0=(theta.l+theta.h)*.5;I cs=trig(COS,I(x0));double x=(cs.l+cs.h)*.5,dp=max((I(x)-I(cs.l)).h,(I(cs.h)-I(x)).h);
    double er=max((I(x0)-I(theta.l)).h,(I(theta.h)-I(x0)).h);
    x=max(-1.,min(1.,x));double a=1,b=x;vector<I> out={1};
    for(int i=1;i<=M;i++){if(i>1){double zz=2*x*b-a;a=b;b=zz;}double rad=(I(i*i)*(I(dp)+4e-15)+i*I(er)).h;
       out.emplace_back(max(-1.,dn(b-rad)),min(1.,up(b+rad)));}
    return out;
 }
 void build(const vector<I>& c,int nodes,int modes){
    n=nodes;K=modes;if(n<1024||n>16384||K<=32||K>=n/2)throw runtime_error("graph quadrature orders");
    mass=c[0];l1=absI(mass);for(size_t j=1;j<c.size();j++)l1=l1+2*absI(c[j]);
    const int d=h.size(),base=nodes>=5000?768:256;vector<vector<I>> ct(base),ut(base);vector<I> st(base);
    for(int j=0;j<base;j++){
       I x=pi*(I(j,j+1)/base);auto tr=trigs(x,d);ct[j]=tr;st[j]=sq(trig(SIN,x));
       ut[j].resize(d+1);for(int k=1;k<=d;k++){I z=0;for(int t=1-k;t<k;t+=2)z=z+tr[abs(t)];ut[j][k]=z;}
    }
    double lb=inf;for(int a=0;a<base;a++)for(int b=0;b<base;b++){
       I v=0;for(int j=1;j<=d;j++)v=v+h[j-1]*ct[a][j]*ut[b][j];
       lb=min(lb,rt(st[a]+sq(v)).l);
    }
    lower=I(lb);I s=I(1)/(nodes>=5000?80:64);
    // A and B can move by at most s. Both factors sin(A) +/- iV remain in disks
    // of radius less than half their real-axis modulus.
    I change=1.016,g1=.5,g2=.25;
    for(int j=1;j<=d;j++){
       // exp((2j-1)/64) <= 1/(1-(2j-1)/64).
       change=change+absI(h[j-1])*j*(2*j-1)/(1-(2*j-1)*s);
       g1=g1+absI(h[j-1])*j*(2*j-1)/2;g2=g2+absI(h[j-1])*j*(2*j-1)*(2*j-1)/4;
    }
    // With one quadrature variable complex, both half-angles move by at most s/2.
    // A disk excluding zero admits a logarithm differing in argument by at most pi/2.
    cerr<<"strip real lower "<<lb<<" change "<<change.h<<" guard "<<(s*change/2).h<<"\n";
    I curI=1.02;for(int j=1;j<=d;j++)curI=curI+absI(h[j-1])*j*((2*j-1)*(2*j-1))/(1-(2*j-1)*s/2);
    vector<vector<I>> sine(base,vector<I>(d+1)),du(base,vector<I>(d+1));
    for(int j=0;j<base;j++){I x=pi*(I(j,j+1)/base);for(int k=1;k<=d;k++)sine[j][k]=trig(SIN,x*k);
        for(int k=1;k<=d;k++){I q=0;for(int t=1-k;t<k;t+=2)q=q-abs(t)*sine[j][abs(t)];du[j][k]=q;}}
    double stripLower=inf;
    for(int aa=0;aa<base;aa++)for(int bb=0;bb<base;bb++){
       I v=0,da=0,db=0;for(int j=1;j<=d;j++){v=v+h[j-1]*ct[aa][j]*ut[bb][j];
           da=da-j*h[j-1]*sine[aa][j]*ut[bb][j];db=db+h[j-1]*ct[aa][j]*du[bb][j];}
       I first=rt(sq(ct[aa][1])+sq(absI(da)+absI(db)))/2;
       I local=rt(st[aa]+sq(v))-s*first-sq(s)*curI/8;
       stripLower=min(stripLower,local.l);}
    cerr<<"complex separation "<<stripLower<<"\n";
    if(!(stripLower>.004 && d<=8 && change.h<20))throw runtime_error("graph analytic strip");
    // |S|<10 in both strip variables. The trial density strip norm <= exp(D/64)||rho||_1.
    if(c.size()>129)throw runtime_error("graph density degree");I B=10*I(8)*(1+l1);
    // exp(-1/64) <= 1/(1+1/64).
    I t=1/(1+s),one=1;
    I err=2*B*(power(t,n)+power(t,n-K))/(1-power(t,n));
    omitted=2*B*power(t,K+1)/(1-t);
    curv=l1*(g2/lower+sq(g1/lower));alias=err;
    // Precomputed intervals for cos(jA), U_{j-1}(cos B), and sin^2(A).
    int period=2*n;vector<vector<I>> C(period,vector<I>(d)),U(period,vector<I>(d));
    vector<I> sn(period),cosn(n),dens(n),potential(n/2+1);
    for(int k=0;k<period;k++){
       I x=pi*(I(k)/n);auto tr=trigs(x,d);sn[k]=sq(trig(SIN,x));
       for(int j=1;j<=d;j++){C[k][j-1]=tr[j]*h[j-1];I u=0;for(int m=1-j;m<j;m+=2)u=u+tr[abs(m)];U[k][j-1]=u;}
       if(k%2==0)cosn[k/2]=tr[1];
    }
    for(int k=0;k<n;k++){I r=mass;for(size_t j=1;j<c.size();j++)r=r+2*c[j]*cosn[(k*j)%n];dens[k]=r/n;}
    for(int j=0;j<=n/2;j++){
       I su=0;
       for(int k=0;k<n;k++){
          int e=(j+k)%period,di=(j-k+period)%period;I v=0;
          for(int t0=0;t0<d;t0++)v=v+C[e][t0]*U[di][t0];
          su=su-dens[k]*fastlog(sn[e]+sq(v))*.5;
       }
       potential[j]=su;
    }
    // Fourier coefficients of the even potential: U = u0 + sum_{j>=1} u_j cos(j theta).
    coef.resize(K+1);for(int j=0;j<=K;j++){
       I t0=potential[0]+(j%2?-potential[n/2]:potential[n/2]);
       for(int k=1;k<n/2;k++)t0=t0+2*potential[k]*cosn[(k*j)%n];
       coef[j]=t0*(j?2.:1.)/n+I(-2*err.h,2*err.h);
    }
    ev=c[0]*coef[0];for(size_t j=1;j<c.size();j++)ev=ev+c[j]*coef[j];
    I cf2=0,tt=1-t;for(int j=1;j<=K;j++)cf2=cf2+(j*j)*absI(coef[j]);
    I first=K+1;cf2=cf2+2*B*power(t,K+1)*(sq(first)/tt+2*first*t/sq(tt)+t*(1+t)/(tt*sq(tt)));
    curv=I(min(curv.h,cf2.h));
    int shortK=min(K,440);for(int j=shortK+1;j<=K;j++)omitted=omitted+absI(coef[j]);K=shortK;coef.resize(K+1);
    cerr<<"graph separation "<<lb<<" truncated field tail "<<omitted.h<<" curvature "<<curv.h<<"\n";
 }
};

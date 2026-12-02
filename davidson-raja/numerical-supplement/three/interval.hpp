// Verify a cubic exterior-power certificate with outward binary64 operations
// and MPFR for elementary functions. Compile without fast-math or contraction.
// c++ -O3 -std=c++17 -ffp-contract=off verify.cpp -lmpfr -lgmp -o verify
#if __has_include(<mpfr.h>)
#include <mpfr.h>
#else
#include "mpfr_abi.hpp"
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <vector>
using namespace std;

struct I { double l,h; I(double x=0):l(x),h(x){} I(double lo,double hi):l(lo),h(hi){} };
static constexpr double inf=numeric_limits<double>::infinity();
double dn(double x){return nextafter(x,-inf);}
double up(double x){return nextafter(x,inf);}
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a){return {-a.h,-a.l};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
    array<double,4> p{a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};
    return {dn(*min_element(p.begin(),p.end())),up(*max_element(p.begin(),p.end()))};
}
I operator/(I a,I b){
    if(b.l<=0 && b.h>=0) throw runtime_error("interval division by zero");
    return a*I(dn(1/b.h),up(1/b.l));
}
I sq(I a){
    double hi=max(abs(a.l),abs(a.h)),lo=max({0.,a.l,-a.h});
    return {max(0.,dn(lo*lo)),up(hi*hi)};
}
I rt(I a){
    if(a.l<0){if(a.h<0)throw runtime_error("negative radicand");a.l=0;} // Every caller takes the square root of an independently nonnegative expression.
    return {max(0.,dn(sqrt(a.l))),up(sqrt(a.h))};
}
struct MP {
    mpfr_t x,y,v;
    MP(){mpfr_init2(x,128);mpfr_init2(y,128);mpfr_init2(v,128);}
    ~MP(){mpfr_clear(x);mpfr_clear(y);mpfr_clear(v);}
};
MP mp;
auto const pi = [](){
    mpfr_const_pi(mp.v,MPFR_RNDD); double lo=mpfr_get_d(mp.v,MPFR_RNDD);
    mpfr_const_pi(mp.v,MPFR_RNDU); return I(lo,mpfr_get_d(mp.v,MPFR_RNDU));}();
enum Fn { LOG,COS,SIN };
double eval(Fn fn,double x,mpfr_rnd_t mode){
    mpfr_set_d(mp.x,x,MPFR_RNDN);
    if(fn==LOG) mpfr_log(mp.v,mp.x,mode);
    if(fn==COS) mpfr_cos(mp.v,mp.x,mode);
    if(fn==SIN) mpfr_sin(mp.v,mp.x,mode);
    return mpfr_get_d(mp.v,mode);
}
I logi(I a){
    if(a.l<=0) throw runtime_error("nonpositive log");
    return {eval(LOG,a.l,MPFR_RNDD),eval(LOG,a.h,MPFR_RNDU)};
}
I trig(Fn fn,I a){
    double mid=(a.l+a.h)*.5;
    I r = I(max((I(mid)-I(a.l)).h,(I(a.h)-I(mid)).h));
    return {max(-1.,(I(eval(fn,mid,MPFR_RNDD))-r).l),
            min(1.,(I(eval(fn,mid,MPFR_RNDU))+r).h)};
}
double angle(double y,double x,mpfr_rnd_t mode){
    mpfr_set_d(mp.x,x,MPFR_RNDN); mpfr_set_d(mp.y,y,MPFR_RNDN);
    mpfr_atan2(mp.v,mp.y,mp.x,mode); return mpfr_get_d(mp.v,mode);
}
// The cell and the argument use the closed lower half-plane.
// All angles are limits from this side, including at the negative real axis.
struct C { I x,y; };
C operator+(C a,C b){return {a.x+b.x,a.y+b.y};}
C operator+(C a,I x){return {a.x+x,a.y};}
C operator*(C a,I t){return {a.x*t,a.y*t};}
C operator*(C a,C b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
I norm2(C a){return sq(a.x)+sq(a.y);}
I logabs(C a){return logi(norm2(a))*.5;}
I argdown(C a){
    I v={max(-a.y.h,0.),max(-a.y.l,0.)};
    if(v.l==0 && a.x.l<=0 && a.x.h>=0) return {-pi.h,0};
    double lo=inf,hi=-inf;
    for(double x:{a.x.l,a.x.h})for(double y:{v.l,v.h}){
        lo=min(lo,angle(y,x,MPFR_RNDD));hi=max(hi,angle(y,x,MPFR_RNDU));}
    return {-hi,-lo};
}
C lower_sqrt(C z){
    I re=rt((rt(norm2(z))+z.x)*.5);
    I im=z.y/(re*2); im.h=min(0.,im.h);
    return {re,im};
}
C reciprocal(C z){I d=norm2(z); return {z.x/d,-z.y/d};}
I re_u_log(C u,C a){return u.x*logabs(a)-u.y*argdown(a);}
I read_number(istream& in){
    long long n,d;
    if(!(in>>n>>d)||d<=0||abs(n)>9007199254740991LL||d>9007199254740991LL)
        throw runtime_error("invalid rational input");
    return I(double(n))/I(double(d));
}

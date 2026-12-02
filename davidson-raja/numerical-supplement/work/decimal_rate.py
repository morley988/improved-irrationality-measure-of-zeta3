"""Standard-library directed verification of two- and three-prefix decay.

Usage: python decimal_rate.py S1 S2 DELTA [S3]. All arguments are rationals.
Elementary expressions and determinant-rate derivation are in analytic notes.
"""
from decimal import Decimal as Dec, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction
from dataclasses import dataclass
import json, sys

PREC=62
DOWN=Context(prec=PREC,rounding=ROUND_FLOOR)
UP=Context(prec=PREC,rounding=ROUND_CEILING)
NEAR=Context(prec=PREC,rounding=ROUND_HALF_EVEN)
D0=Dec(0); D1=Dec(1)
@dataclass(frozen=True)
class Iv:
    lo:Dec
    hi:Dec
    def __add__(a,b):
        b=iv(b)
        return Iv(DOWN.add(a.lo,b.lo),UP.add(a.hi,b.hi))
    __radd__=__add__
    def __neg__(a):
        return Iv(a.hi.copy_negate(),a.lo.copy_negate())
    def __sub__(a,b):return a+(-iv(b))
    def __rsub__(a,b):return iv(b)+(-a)
    def __mul__(a,b):
        b=iv(b)
        return Iv(min(DOWN.multiply(x,y) for x in (a.lo,a.hi) for y in (b.lo,b.hi)),
                  max(UP.multiply(x,y) for x in (a.lo,a.hi) for y in (b.lo,b.hi)))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=iv(b)
        if b.lo<=0<=b.hi:raise ArithmeticError('division by interval containing zero')
        return a*Iv(DOWN.divide(D1,b.hi),UP.divide(D1,b.lo))
    def __rtruediv__(a,b):return iv(b)/a
    def root(a):
        assert a.lo>=0
        outl=NEAR.next_minus(NEAR.sqrt(a.lo))
        outr=NEAR.next_plus(NEAR.sqrt(a.hi))
        return Iv(max(D0,outl),outr)
    def log(a):
        assert a.lo>0
        return Iv(NEAR.next_minus(NEAR.ln(a.lo)),NEAR.next_plus(NEAR.ln(a.hi)))
def iv(z):
    if isinstance(z,Iv):return z
    z=Fraction(z)
    return Iv(DOWN.divide(Dec(z.numerator),Dec(z.denominator)),UP.divide(Dec(z.numerator),Dec(z.denominator)))
def endpoint(snum,dnum):
    s=list(map(iv,snum));delta=iv(dnum)
    k=len(s); as_=[iv(1)]+s; signs=[-1]+[1]*k; lin=3-k
    def mass(b):
        r=[(v*v+b*b).root() for v in as_]
        return (lin*b + sum(c*(rr-x) for c,rr,x in zip(signs,r,as_)))/2
    lo,hi=Fraction(0),Fraction(1)
    while mass(iv(hi)).lo<=delta.hi:hi*=2
    for _ in range(145):
        mid=(lo+hi)/2
        current=mass(iv(mid))
        if current.hi<delta.lo:lo=mid
        elif current.lo>delta.hi:hi=mid
        else:break
    assert mass(iv(lo)).hi<delta.lo and mass(iv(hi)).lo>delta.hi
    b=Iv(iv(lo).lo,iv(hi).hi)
    r=[(v*v+b*b).root() for v in as_]
    g=[delta,delta]+[0]*(k-2)
    A=sum(2*(x+l)*(4*(x+l)).log()-2*x*(x+rr).log() for x,rr,l in zip(s,r[1:],g))-4*delta*b.log()+2*((1+r[0])/2).log()
    def log_integral(x):
        def primitive(z):
            return (z*z/2-x*z)*z.log()-z*z/4+x*z
        return primitive(x+delta)-primitive(x)
    def int_diff(s0,rr):
        return (b*rr+s0*s0*((b+rr)/s0).log())/2-b*s0
    def e(s0,rr):
        return 2*(rr-s0)-2*s0*((rr+s0)/(2*s0)).log()
    def pair(i,j):
        a,c=as_[i],as_[j];ra,rc=r[i],r[j]
        if i==j:J=b*b
        else:
            J=ra*rc-a*c+(a*a+c*c)*((ra+rc)/(a+c)).log()-2*a*c*((a*rc+c*ra)/(2*a*c)).log()
        return (J-a*e(c,rc)-c*e(a,ra))/2
    J=(lin*lin*b*b/2+2*lin*sum(c*int_diff(x,rr) for c,x,rr in zip(signs,as_,r))
        +sum(signs[i]*signs[j]*pair(i,j) for i in range(k+1) for j in range(k+1)))/4
    C=delta*A-delta*delta*iv(16).log()-2*sum(log_integral(x) for x in s[:2])+2*delta*delta*b.log()-2*J
    return {'B_lower':str(b.lo),'B_upper':str(b.hi),'Can_lower':str(C.lo),'Can_upper':str(C.hi),'decimal_digits':PREC}
if __name__=='__main__':
    s1,s2,d,*extras=map(Fraction,sys.argv[1:])
    assert len(extras)<=1
    print(json.dumps(endpoint([s1,s2]+extras,d),indent=2))

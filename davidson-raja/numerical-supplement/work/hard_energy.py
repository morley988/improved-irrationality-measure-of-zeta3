"""An upper certificate for physical energy using a signed equilibrium on [0,beta^2]."""
from decimal_rate import iv,Iv,Dec
from fractions import Fraction as F
import sys,json,argparse
def certify(k,windows,d,M=4096,trial_beta=None):
    thermal=1 if k==2 else 2
    # Endpoint coefficients of c(u) = thermal + 1_(0,1) - sum 1_(l,r).
    coeff={F(1):1}
    for a,b in windows:
        if a:coeff[a]=coeff.get(a,0)+1
        coeff[b]=coeff.get(b,0)-1
    cuts=sorted({0,*coeff});vals=[thermal+sum(v for s,v in coeff.items() if s>=r) for r in cuts[1:]]+[thermal]
    signs=[(x>0)-(x<0) for x in vals if x]
    assert signs==sorted(signs) and 0<d<1 and all(0<=a<b<=1 for a,b in windows)
    ls=[iv(s) for s in sorted(coeff) if coeff[s]]
    co=[coeff[s] for s in sorted(coeff) if coeff[s]]
    def eval_mass(beta):
        return thermal*beta+sum(c*(s+beta-(s*s+beta*beta).root()) for s,c in zip(ls,co))
    target=2*iv(d);lo,hi=F(0),F(4)
    for _ in range(105):
        mid=(lo+hi)/2;q=eval_mass(iv(mid))
        if q.lo>target.hi:hi=mid
        elif q.hi<target.lo:lo=mid
        else:break
    br=hi+F(1,10**16) if trial_beta is None else F(trial_beta);beta=iv(br);B=beta*beta
    margin=eval_mass(beta)-target
    rs=[(s*s+B).root() for s in ls];der=iv(thermal)+sum(c*(1-beta/r) for c,r in zip(co,rs))
    assert (trial_beta is not None or margin.lo>0) and der.lo>0
    mean=2*thermal*beta+sum(c*(2*s*((s+r)/2).log()-2*r+2*beta) for c,s,r in zip(co,ls,rs))
    # I_n(s) = beta/2 [(1-z_s^(2n-1))/(2n-1)+(1-z_s^(2n+1))/(2n+1)].
    z=[beta/(r+s) for s,r in zip(ls,rs)]
    z2=[x*x for x in z];p=list(z);base=thermal+sum(co);ss=iv(0)
    for j in range(1,M+1):
        p2=[a*b for a,b in zip(p,z2)]
        vn=beta/2*((base-sum(c*t for c,t in zip(co,p)))/(2*j-1)+(base-sum(c*t for c,t in zip(co,p2)))/(2*j+1))
        ss+=vn*vn/(2*j);p=p2
    tail=B*max(map(abs,vals))**2*iv(F(1,16*M*M)/(1-F(1,4*(M+1)**2))**2)
    d0=iv(d);sc=-2*d0+3*d0*d0-2*d0*d0*(2*d0).log()+2*d0*sum(iv(b-a)*(1-iv(b-a).log()) for a,b in windows)
    eng=d0*d0*(B/4).log()-d0*mean+ss+Iv(Dec(0),tail.hi)
    D=-sc-eng
    return dict(order=k,windows=[[str(a),str(b)] for a,b in windows],delta=str(d),terms=M,beta=str(br),endpoint_slack=str(margin.lo),endpoint_derivative=str(der.lo),scalar=[str(sc.lo),str(sc.hi)],energy_upper=str(eng.hi),rate_lower=str(D.lo),tail_upper=str(tail.hi))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('k',type=int);p.add_argument('grid',type=int);p.add_argument('d',type=int);p.add_argument('ends',nargs='+',type=int);p.add_argument('--terms',type=int,default=4096)
    q=p.parse_args();print(json.dumps(certify(q.k,[(F(0),F(a,q.grid)) for a in q.ends],F(q.d,q.grid),q.terms),indent=2))

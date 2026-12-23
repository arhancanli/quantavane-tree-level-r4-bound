# Control of signs and normalisation (floating point): the tree-level type II amplitude A=Prod Gamma(1-s)/Gamma(1+s)/(stu), first massive level at
# M=1, 8 pi G=1, satisfies the sum rules (S1) and (S2) with g0=2 zeta(3).  Residue at s=n: R_n(u)=[(1+u)_(n-1)/(n-1)!]^2/n^2.
import sys
from mpmath import mp,mpf,gamma,zeta,rgamma,factorial
mp.dps=30
def R(n,u):    # residue of A at s=n from the gamma functions, A = R/(n-s)+...
    t=-n-u; return -(mpf(-1)**n/factorial(n-1))*gamma(1-t)*gamma(1-u)*rgamma(1+n)*rgamma(1+t)*rgamma(1+u)/(n*t*u)
def Rs(n,u):   # closed form
    p=mpf(1)
    for i in range(1,n): p*=(u+i)/mpf(i)
    return p*p/mpf(n)**2
for n in (1,2,5): assert abs(R(n,mpf('-0.3'))-Rs(n,mpf('-0.3')))<1e-20
def sums(u,T=4000):
    a=b=mpf(0); p=mpf(1)
    for n in range(1,T):
        if n>1: p*=(u+n-1)/mpf(n-1)
        r=p*p/mpf(n)**2; a+=r*(2*n+u); b+=r*(2*n+u)/(n*(n+u))-(mpf(1)/n**3)*2*u*u/(n*n-u*u)
    return a+rgamma(1+u)**2*mpf(T-0.5)**(2*u)/(-u),b      # the sum in (S1) converges slowly: tail 2 n^(2u-1)/Gamma(1+u)^2 added
ok=True
for u in (mpf('-0.4'),mpf('-0.8')):
    a,b=sums(u); ok=ok and abs(a+1/u)<1e-5 and abs(b-2*zeta(3))<1e-7
    print('u =',mp.nstr(u,3),' (S1): %.6f, expected 1/(-u) = %.6f   (S2): %.8f, expected 2 zeta(3) = %.8f'%(a,-1/u,b,2*zeta(3)))
print('RESULT control:','ALL AGREE' if ok else 'FAIL'); sys.exit(0 if ok else 1)

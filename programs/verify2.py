# Second program. Exact integer/rational arithmetic only (no ball arithmetic) for the finite-b regions.
# A2: every even J<J2: exact polynomial (built from the three-term recurrence), positivity by the Vincent-Collins-Akritas
#     root count (Descartes' rule after Moebius maps) on [0,1] or on [0,x_B].
# usage: verify2.py fun.json A Ja Jb B|all
import sys,json,time
from flint import fmpq,fmpq_poly,fmpz_poly,fmpz
d=json.load(open(sys.argv[1])); q=lambda s:(fmpq(*map(int,s.split('/'))) if '/' in s else fmpq(int(s)))
F=[q(s) for s in d['F']]; k=[q(s) for s in d['kap']]
def mom_f(j): return sum((c/(2*(i+j+2)) for i,c in enumerate(F)),fmpq(0))
def mom_k(j): return sum((c/(2*(i+j+1)) for i,c in enumerate(k)),fmpq(0))
ksum=sum((abs(c)/(2*(i+1)) for i,c in enumerate(k)),fmpq(0))      # >= int |k| dp
# minorant of 1/(1+t): V=(1-W)/(1+t) with W=(T_40(1-2t)+1)/(T_40(3)+1)... W(-1)=1, 0<=W<=2/(T_40(3)+1) on [0,1] => V<=1/(1+t)
a,b=fmpq_poly([1]),fmpq_poly([1,-2])
for _ in range(39): a,b=b,fmpq_poly([2,-4])*b-a
W=(b+1)/(b(fmpq(-1))+1); V,r=divmod(1-W,fmpq_poly([1,1])); assert r==0
werr=2/(b(fmpq(-1))+1)
def var(p):
    s=0;l=0
    for i in range(len(p)):
        c=p[i]
        if c!=0:
            g=1 if c>0 else -1
            if l and g!=l: s+=1
            l=g
    return s
def rev(p,n): return fmpz_poly([p[n-i] for i in range(n+1)])
def noroot(p,cnt,depth=0):
    # p in Z[y], deg n; True if no root in (0,1); also p(0),p(1) must be >0
    n=p.degree(); cnt[0]+=1
    if not (p[0]>0 and p(fmpz(1))>0): return False
    v=var(rev(p,n)(fmpz_poly([1,1])))
    if v==0: return True
    if depth>45: return False
    h=fmpz_poly([p[i]*fmpz(2)**(n-i) for i in range(n+1)])   # 2^n p(y/2)
    return noroot(h,cnt,depth+1) and noroot(h(fmpz_poly([1,1])),cnt,depth+1)
Ptab={}
def P(J):
    # P_n(1-2t): (n+7)P_{n+1}=2(n+7/2)(1-2t)P_n - n P_{n-1}
    st=P.__dict__.setdefault('st',[0,fmpq_poly([0]),fmpq_poly([1])])
    while st[0]<J:
        n=st[0]; st[1],st[2]=st[2],(fmpq_poly([2*n+7,-2*(2*n+7)])*st[2]-n*st[1])/(n+7); st[0]+=1
    return st[2]
def G(J):
    p=P(J); a=fmpq_poly([2,-1])*p; o=[fmpq(0)]*(max(J+2,len(V)+2)+4)
    for j in range(len(a)): o[j]+=a[j]*mom_f(j)
    Q,r=divmod(a+fmpq_poly([1,-2]),fmpq_poly([1,-1])); assert r==0
    for j in range(len(Q)): o[j+2]-=Q[j]*mom_k(j)
    # + x^2 int k/(1+t): k=k+ - k-, |1/(1+t)-V|<=werr
    for j in range(len(V)): o[j+2]+=V[j]*mom_k(j)
    o[0]-=werr*ksum
    return fmpq_poly(o)
Ja,Jb=int(sys.argv[3]),int(sys.argv[4]); t0=time.time(); tot=0
_f={};mf=mom_f;mk=mom_k
def mom_f(j,_c={}):
    if j not in _c:_c[j]=mf(j)
    return _c[j]
def mom_k(j,_c={}):
    if j not in _c:_c[j]=mk(j)
    return _c[j]
for J in range(Ja,Jb,2):
    g=G(J)
    if sys.argv[5]!='all': xB=min(fmpq(1),(fmpq(int(sys.argv[5]),2*J+7))**2); g=g(fmpq_poly([0,xB]))
    z=g.numer(); c=[0]
    if not noroot(z,c): print('FAIL',J,flush=True); sys.exit(1)
    tot+=c[0]
print('RESULT2 even J in [%d,%d) b<=%s: positive on the closed interval (exact), nodes %d, %.0fs'%(Ja,Jb,sys.argv[5],tot,time.time()-t0),flush=True)

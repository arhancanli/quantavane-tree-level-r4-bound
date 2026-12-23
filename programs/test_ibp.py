# Numerical test of the analytic steps for region 3: the iterated integration by parts, the envelope of Lemma 1, Lemma 2. Samples only, not a proof.
import mpmath as mp, sys, io, contextlib
sys.argv=['x','fun32_final.json','A','0','0','all']
with contextlib.redirect_stdout(io.StringIO()): import verify2 as v
from flint import fmpq,fmpq_poly
mp.mp.dps=260; mpq=lambda c: mp.mpf(int(c.p))/int(c.q)
F=[mpq(c) for c in v.F]; kap=[mpq(c) for c in v.k]
def poly(cs,z): return mp.polyval(list(reversed(cs)),z)
der=lambda c:[i*c[i] for i in range(1,len(c))]
def add(*L):
    n=max(map(len,L)); return [sum((a[i] if i<len(a) else 0) for a in L) for i in range(n)]
sh=lambda c,k,s:[mp.mpf(0)]*k+[s*a for a in c]
def Lq(q,x): d=der(q);dd=der(d); return add(sh(dd,1,1),sh(dd,2,-x),sh(d,0,-2),sh(d,1,4*x),sh(q,0,6*x))
def run(J,x,n):
    x=mp.mpf(x);p=[mpq(c) for c in v.P(J)]; Px=[c*x**i for i,c in enumerate(p)]   # P as polynomial in z
    integ=lambda q:sum(a*c/(i+j+1) for i,a in enumerate(q) for j,c in enumerate(Px))
    q=add(sh(F,1,1),sh(F,2,-x/2)); be=x*J*(J+7); s=0; lhs=integ(q); P1=poly(Px,1); D1=poly(der(Px),1); R1=R2=0
    for i in range(n):
        r=(1-x)*poly(der(q),1)+(6*x-3)*poly(q,1); w=(-1)**i/be**(i+1)
        s+=w*(3*q[0]+r*P1-poly(q,1)*(1-x)*D1); R1+=w*r; R2-=w*poly(q,1); q=Lq(q,x)
    rem=(-1)**n/be**n*integ(q); N=J+mp.mpf(7)/2; b2=4*N*N*x*(1-x); A1=abs(poly(p,mp.mpf(1)/2))*N**3.5
    osc=R1*P1+R2*(1-x)*D1; env=A1*b2**(-mp.mpf(7)/4)*mp.sqrt((R1-1.75*(1-2*x)*R2)**2/(1-35/(4*b2))+R2**2*b2/4)
    # Lemma 2
    I=mp.quad(lambda z:abs(poly(Px,z)),mp.linspace(0,1,9),maxdegree=5) if J<60 else 0; CI=12+mp.mpf(4)/3*A1*mp.mpf(12)**-0.75/mp.sqrt(1-mp.mpf(35)/48)
    return float(abs(lhs-s-rem)/abs(lhs)), float(abs(osc)/env), float(I/(CI*min(1/(1-x),4)/(4*N*N*x))) if I else None
mxr=0; mxi=0; mxl=0
for J in (40,202,230):
    for i in range(1,30):
        a=run(J,i/30.,3); mxr=max(mxr,a[1]); mxi=max(mxi,a[0]); mxl=max(mxl,a[2] or 0)
        if i in (3,15,27): print(J,'x=%.3f'%(i/30.),'IBP residual %.1e  osc/envelope %.3f  Lemma2 ratio %s'%a)
ok=mxi<1e-60 and mxr<=1 and mxl<=1
print('RESULT test of the formulas: %s. Integration by parts: relative error <= %.0e; oscillating part/envelope <= %.4f; Lemma 2: ratio <= %.4f (the last two must be <= 1)'%('ALL AGREE' if ok else 'FAIL',mxi,mxr,mxl)); sys.exit(0 if ok else 1)

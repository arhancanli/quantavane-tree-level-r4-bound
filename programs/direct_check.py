# Direct evaluation of G_J(x). It shares no code with the other programs and reads only the functional. Floating point and samples: a test, not a proof.
# (a) Gauss-Legendre quadrature in z=p^2, P_J by a difference recurrence, double precision; (b) exact moments of the polynomials, in balls of 400 bits and more.
# usage: direct_check.py functional.json
import json,sys,time,math
import numpy as np
import mpmath as mp
from fractions import Fraction as Fr
from flint import arb,fmpq,ctx
d=json.load(open(sys.argv[1])); Fc=[Fr(s) for s in d['F']]; Kc=[Fr(s) for s in d['kap']]; T0=time.time()
def horner(c,z):                    # exact at a floating-point node, then rounded
    z=Fr(float(z)); v=Fr(0)
    for a in reversed(c): v=v*z+a
    return float(v)
_gl={}
def nodes(n):
    if n not in _gl:
        y,w=np.polynomial.legendre.leggauss(n); z=(y+1)/2
        _gl.clear(); _gl[n]=(z,w/2,np.array([horner(Fc,a) for a in z]),np.array([horner(Kc,a) for a in z]))
    return _gl[n]
def legP(J,t):                      # P_J(1-2t) in ten dimensions; (n+7)(P_{n+1}-P_n) = n(P_n-P_{n-1}) - 2(2n+7) t P_n
    P=np.ones_like(t); D=np.zeros_like(t)
    for n in range(J):
        D=(n*D-2*(2*n+7)*t*P)/(n+7); P=P+D
    return P
def G(J,xs,n=None):
    xs=np.asarray(xs,float); n=n or J//2+48; z,w,f,k=nodes(n); out=[]
    for i in range(0,len(xs),400):
        x=xs[i:i+400]; t=x[:,None]*z[None,:]; P=legP(J,t)
        out.append((z*f*(2-t)*P/2)@w-x**2*((k/2*((2-t)*P-2*t*t/(1+t))/(1-t))@w))
    return np.concatenate(out)
def Gexact(J,x,prec=None):          # x rational
    ctx.prec=prec or 400+int(6*J*min(1,math.sqrt(x)*1.3+0.02)); fq=lambda r:arb(fmpq(r.numerator,r.denominator)); X=fq(Fr(x))
    MF=[sum((fq(a)/(2*(i+l+2)) for i,a in enumerate(Fc)),arb(0)) for l in range(J+2)]
    MK=[sum((fq(a)/(2*(i+l+1)) for i,a in enumerate(Kc)),arb(0)) for l in range(J+2)]
    p=[arb(1)]
    for l in range(J): p.append(-p[-1]*X*((J-l)*(J+7+l))/((l+4)*(l+1)))
    s=sum((p[l]*(2*MF[l]-X*MF[l+1]) for l in range(J+1)),arb(0))
    q=[2*p[0]-1]+[2*p[l]-p[l-1]*X for l in range(1,J+1)]+[-p[J]*X]; c=arb(0); S=[]      # (2-t)P-1=(1-t)S(t), C=S+(1+2t)/(1+t)
    for l in range(J+2): c=c*X+q[l]; S.append(c)
    assert abs(S[-1])<arb(10)**-20
    mp.mp.dps=40; cs=[mp.mpf(a.numerator)/a.denominator for a in reversed(Kc)]; y=mp.mpf(Fr(x).numerator)/Fr(x).denominator
    v=mp.quad(lambda z:mp.polyval(cs,z)/(2*(1+y*z)),[0,.25,.5,.75,1])
    return s-X*X*(sum((S[l]*MK[l] for l in range(J+1)),arb(0))+2*MK[0]-arb(mp.nstr(v,32)))
minima=lambda g:np.where((g[1:-1]<=g[:-2])&(g[1:-1]<=g[2:]))[0]+1
tot=neg=0; low=(9e9,); seen=[]
# 1. all x in [0,1], spins up to 600; every local minimum on the grid is refined
for J in list(range(0,62,2))+[70,80,100,120,150,180,198,200,202,204,250,300,350,352,400,450,500,502,600]:
    th=np.linspace(0,math.pi,max(200,int(10*(J+3.5)))+1); g=G(J,np.sin(th/2)**2); i=minima(g); tot+=len(g); neg+=int((g<=0).sum())
    if len(i):
        y=np.sin((th[i-1][:,None]+(th[i+1]-th[i-1])[:,None]*np.linspace(0,1,13)[None,:]).ravel()/2)**2; h=G(J,y); tot+=len(h); neg+=int((h<=0).sum()); seen+=[(J,float(v)) for v in y[6::13][::max(1,len(i)//4)]]
        low=min(low,(h.min(),J,float(y[h.argmin()])))
    if J<=10: low=min(low,(g.min(),J,float(np.sin(th[g.argmin()]/2)**2)))
    if J==0: print('J = 0, x = 1: G = %.3e'%g[-1])
print('spins up to 600, all x: points %d, not positive %d, %.0fs'%(tot,neg,time.time()-T0),flush=True)
# 2. quadrature against exact moments at some of these minima
md=0
for J,x in seen+[(J,1.0) for J in range(0,62,4)]:
    x=Fr(round(x*2**40),2**40); e=Gexact(J,x); neg+=not e>0; md=max(md,abs(float(e)-G(J,[float(x)])[0]))
print('exact moments: %d points, largest difference to the quadrature %.1e, %.0fs'%(len(seen)+16,md,time.time()-T0),flush=True)
# 3. J>=502, 4<=b<=200: 170 nodes resolve these b
bs=np.arange(4,200.01,0.25); worst=(9e9,)
for J in (502,560,620,700,780,860,940,1020,1120,1240,1360,1500,1700,1900,2100,2240,2400,2600,2800,3000,3300,3600,4000,4500,5000,6000,7000,8000,10000):
    x=(bs/(2*J+7))**2; h=G(J,x,170)*bs**4; tot+=len(h); neg+=int((h<=0).sum()); i=minima(h); i=i[np.argsort(h[i])][:3]
    y=(bs[i][:,None]+np.linspace(-.25,.25,41)[None,:]).ravel(); h=G(J,(y/(2*J+7))**2,170)*y**4; tot+=len(h); neg+=int((h<=0).sum()); worst=min(worst,(h.min(),J,float(y[h.argmin()])))
for J in range(2200,2280,2):
    y=np.linspace(58.53,58.63,101); h=G(J,(y/(2*J+7))**2,170)*y**4; tot+=len(h); neg+=int((h<=0).sum()); worst=min(worst,(h.min(),J,float(y[h.argmin()])))
J,b=worst[1:]; x=Fr(round((b/(2*J+7))**2*2**60),2**60); e=Gexact(J,x,1400); neg+=not e>0
print('502<=J<=10000, 4<=b<=200: smallest b^4 G = %.6f at J = %d, b = %.3f; with exact moments %s'%(worst[0],J,b,(e*arb(b)**4).str(6,radius=False)),flush=True)
# 4. the seam b=200 and x close to 1
for J in (202,204,350,352,500,502,1000,3000):
    b=np.linspace(195,205,101); g=np.concatenate([G(J,(b/(2*J+7))**2),G(J,1-np.logspace(-9,-.7,100))]); tot+=len(g); neg+=int((g<=0).sum())
print('RESULT direct evaluation: %d points, %s, %.0fs'%(tot,'no value <= 0' if neg==0 else 'FAIL: %d values <= 0'%neg,time.time()-T0)); sys.exit(0 if neg==0 else 1)

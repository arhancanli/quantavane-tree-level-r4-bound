# First program (ball arithmetic, python-flint), regions 1 and 2.
# usage: check.py functional.json A Ja Jb B|all   (even J, Ja<=J<Jb, b<=B)   |   check.py functional.json B J0 B   (all even J>=J0, b<=B)
# f(p)=p^3 F(z), k(p)=p kap(z), z=p^2, F,kap rational polynomials. G_J(x)=int f(2-t)P_J dp - x^2 int k C0imp dp, t=xz.
import json,sys,time
from flint import fmpq,fmpz,fmpq_poly,arb,arb_poly,arb_series,ctx
ctx.prec=700
def load(fn):
    d=json.load(open(fn)); Q=fmpq_poly
    return Q([fmpq(*map(int,s.split('/'))) if '/' in s else fmpq(int(s)) for s in d['F']]),Q([fmpq(*map(int,s.split('/'))) if '/' in s else fmpq(int(s)) for s in d['kap']])
class Fn:
    def __init__(s,fn):
        s.F,s.kap=load(fn); s.Fj={};s.Kj={}
        assert s.kap(fmpq(1))==0
        s.kt,rem=divmod(s.kap,fmpq_poly([1,-1])); assert rem==0
        s.num=sum((s.F[i]*fmpq(1,2*(i+1)) for i in range(len(s.F))),fmpq(0))      # int f/p^2 = int p F(p^2) dp
        s.nor=sum((s.kap[i]*fmpq(1,2*(i+1)) for i in range(len(s.kap))),fmpq(0))  # int k dp
        s.k2=sum((s.kap[i]*s.kap[j]*fmpq(1,2*(i+j)+3) for i in range(len(s.kap)) for j in range(len(s.kap))),fmpq(0))
        s.kabs=arb(s.k2).sqrt()  # >= int |k| dp (Cauchy-Schwarz)
        s.supkt=arb(0)
        for i in range(200):
            v=ub(abs(pball(s.kt,fmpq(i,200),fmpq(i+1,200))))
            if not v<s.supkt: s.supkt=v
    def Fm(s,j):
        if j not in s.Fj: s.Fj[j]=sum((s.F[i]*fmpq(1,2*(i+j+2)) for i in range(len(s.F))),fmpq(0)) # int f p^{2j}
        return s.Fj[j]
    def Km(s,j):
        if j not in s.Kj: s.Kj[j]=sum((s.kap[i]*fmpq(1,2*(i+j+1)) for i in range(len(s.kap))),fmpq(0)) # int k p^{2j}
        return s.Kj[j]
def pball(P,a,b):
    # enclosure of the exact polynomial P on [a,b] by the Taylor expansion at the midpoint
    c=(fmpq(a)+fmpq(b))/2; h=arb((fmpq(b)-fmpq(a))/2); q=P(fmpq_poly([c,1])); s=arb(0); hh=h
    for k in range(1,len(q)): s+=abs(arb(q[k]))*hh; hh*=h
    return arb(q[0])+arb(0,1)*ub(s)
def ball(a,b): a=arb(a);b=arb(b); return arb((a+b).mid()/2, ((b-a)/2).upper()*(1+arb(2)**-40)+arb(2)**-600)
def ub(a): return arb(a.upper())
def lb(a): return arb(a.lower())
def sup(g,a,b,n):
    m=arb(0); a=fmpq(a);b=fmpq(b)
    for i in range(n):
        v=ub(abs(g(ball(a+(b-a)*i/n,a+(b-a)*(i+1)/n))))
        if not v<m: m=v
    return m
def cheb_U(m):
    # U(t), degree m-1, with (1+t)U(t)=1-T_m(2t-1)/T_m(-3); |1/(1+t)-U| <= 1/T_m(3) on [0,1]
    y=fmpq_poly([-1,2]);a=fmpq_poly([1]);b=y
    for _ in range(m-1): a,b=b,2*y*b-a
    c=b(fmpq(-1)); q,r=divmod(fmpq_poly([1])-b/c,fmpq_poly([1,1])); assert r==0
    return q,abs(1/c)
UU,UE=cheb_U(60)
def GJ(fn,J):
    # exact rational polynomial Ghat_J with G_J(x) >= Ghat_J(x) - x^2*UE*int|k|
    P=[fmpq(1)]
    for j in range(J): P.append(P[-1]*fmpq(-(J-j)*(J+7+j),(j+1)*(j+4)))
    g=[fmpq(0)]*(max(J+4,64))
    for j in range(J+1): g[j]+=2*P[j]*fn.Fm(j); g[j+1]-=P[j]*fn.Fm(j+1)
    q=[fmpq(0)]*(J+2)
    for j in range(J+1): q[j]+=2*P[j]; q[j+1]-=P[j]
    q[0]+=1; q[1]-=2
    s=fmpq(0)
    for j in range(J+2):
        s+=q[j]
        if j<J+1: g[j+2]-=s*fn.Km(j)
    assert s==0
    for j in range(len(UU)): g[j+2]+=UU[j]*fn.Km(j)
    return fmpq_poly(g)
def split_pos(c,r,rem,depth=0):
    # c: low-degree Taylor coefficients (list of arb) at centre, |d|<=r ; is c(d)-rem>0 ?  returns (ok, leaves)
    s=c[0]-rem; rj=r
    for j in range(1,len(c)):
        t=c[j]*rj
        s-= abs(t) if (j%2 or not t>0) else 0
        rj*=r
    if s>0: return True,1
    if depth>12: return False,1
    p=arb_poly(c);h=r/2; n=0
    for sg in (-1,1):
        q=p(arb_poly([sg*h,1])); ok,m=split_pos([q[i] for i in range(len(c))],h,rem,depth+1); n+=m
        if not ok: return False,n
    return True,n
def one_J(fn,J,Bmax,wid=1.2,D=18):
    G=arb_poly(GJ(fn,J)); N=J+3.5; extra=arb(UE)*fn.kabs; tot=0
    import math
    thmax=math.pi if Bmax is None else 2*math.asin(min(1,Bmax/(2*N)+1e-6))
    n=max(4,int(thmax*N/wid)+1); xs=[fmpq(int(round(math.sin(thmax*i/n/2)**2*2**60)),2**60) for i in range(n+1)]
    xs[0]=fmpq(0)
    if Bmax is None: xs[-1]=fmpq(1)
    else: assert xs[-1]*(2*J+7)**2>=fmpq(int(Bmax))**2 or xs[-1]==1
    for i in range(n):
        c=(xs[i]+xs[i+1])/2; r=arb((xs[i+1]-xs[i])/2); q=G(arb_poly([arb(c),1])); L=len(q)
        rem=extra; rj=r**(D+1)
        for j in range(D+1,L): rem+=abs(q[j])*rj; rj*=r
        ok,m=split_pos([q[j] for j in range(min(D+1,L))],r,ub(rem)); tot+=m
        if not ok: return False,(i,n,float(c),float(2*N*float(c)**.5)),tot
    return True,None,tot
def regionA(fn,J0,J1,Bmax):
    t0=time.time();tot=0
    for J in range(J0,J1,2):
        ok,w,m=one_J(fn,J,Bmax); tot+=m
        if not ok: print('FAIL J',J,w,flush=True); return False
        if (J-J0)%50==0: print('J',J,'leaves so far',tot,'%.0fs'%(time.time()-t0),flush=True)
    print('RESULT region J in [%d,%d) b<=%s: positive, leaves %d, %.0fs'%(J0,J1,Bmax,tot,time.time()-t0),flush=True); return True
def regionB(fn,J0,B,M=160,wid=1.2,D=18,I=8,b_from=0,b_to=None):
    # all even J>=J0, 2N sqrt x<=B.  variables beta=x*JJ, eps=1/JJ, JJ=J(J+7); x=beta*eps
    t0=time.time(); JJ0=J0*(J0+7); e0=fmpq(1,JJ0); Bq=fmpq(int(B)); bmax=Bq*Bq/4   # beta<=N^2 x=b^2/4
    L=int(B*2.2)+60; assert L<J0; xm=arb(bmax*e0)
    poly=[[arb(0)]*(L+I+8) for _ in range(M+2*I+8)]  # poly[m][a]: eps^m beta^a
    e=[arb(1)]+[arb(0)]*M; pref=arb(1); S=0; err=arb(0)
    K=[arb(fn.Km(j)) for j in range(L+I+4)]; Fm=[arb(fn.Fm(j)) for j in range(L+3)]
    AF=sum((abs(arb(fn.F[i])) for i in range(len(fn.F))),arb(0))  # |int f p^2j|<=AF
    bm=arb(bmax); bl=arb(1)
    for l in range(L+1):
        # p_l = pref_l beta^l e_l(eps)
        for m in range(M+1):
            v=pref*e[m]
            poly[m][l]+=2*v*Fm[l]; poly[m+1][l+1]-=v*Fm[l+1]
            for i in range(I+1): poly[m+i+2][l+i+2]-=v*(2 if i==0 else 1)*K[l+i]
        # truncation of e_l beyond eps^M
        s=arb(S)*arb(e0)
        if s<arb(M)/2:
            tail=arb(0); term=s**(M+1)/arb.fac_ui(M+1)
            for m in range(M+1,M+80): tail+=term; term=term*s/(m+1)
            tail+=term*2          # ratio <1/2 beyond
        else: tail=s.exp()        # sum_{m>M} s^m/m! <= e^s
        err+=abs(pref)*bl*tail*(2*AF+xm*AF+xm*xm*(2+arb(I))*fn.kabs)
        # next
        c=l*(l+7); S+=c
        e=[e[0]]+[e[m]-c*e[m-1] for m in range(1,M+1)]
        pref=-pref/((4+l)*(l+1)); bl=bl*bm
    tl=abs(pref)*bl; rat=bm/((4+L+1)*(L+2)); assert rat<0.5
    err+=2*tl*(3*AF+xm*xm*(2+arb(I))*fn.kabs)
    for i in range(I+1): poly[4+2*i][4+2*i]+=2*K[2+2*i]
    err+=xm*xm*(xm**(I+1)/(1-xm)+2*xm**(2*I+4)/(1-xm*xm))*fn.kabs
    err=ub(err); P=[arb_poly(q) for q in poly]; print('b<=%s J>=%d x<=%.2e truncation error %.2e'%(B,J0,float(xm),float(err)),flush=True)
    n=int(float(B)/(2*wid*0.5))+1; tot=0; worst=0; E0=arb(e0)
    def coeffs(tab,ep): # Horner in eps for each Taylor coefficient
        out=[]
        for j in range(D+1):
            v=arb(0)
            for m in range(len(tab)-1,-1,-1): v=v*ep+tab[m][j]
            out.append(v)
        return out
    for i in range(n):
        blo,bhi=Bq*i/n,Bq*(i+1)/n
        if float(bhi)<=b_from or (b_to and float(blo)>=b_to): continue
        lo,hi=blo*blo/4,bhi*bhi/4; r=arb((hi-lo)/2); tab=[];rem=err; em=arb(1)
        for q in P:
            s=q(arb_poly([arb((lo+hi)/2),1])); tab.append([s[j] for j in range(D+1)]); rj=r**(D+1)
            for j in range(D+1,len(s)): rem+=em*abs(s[j])*rj; rj*=r
            em*=E0
        rem=ub(rem); todo=[(fmpq(0),e0,0)]
        while todo:
            a,b,d=todo.pop(); ok,m=split_pos2(coeffs(tab,ball(a,b)),r,rem); tot+=m
            if not ok:
                if d>15: print('FAIL b in',float(blo),float(bhi),'eps',float(a),float(b),flush=True); return False
                h=(a+b)/2; todo+= [(a,h,d+1),(h,b,d+1)]
            worst=max(worst,d)
    print('RESULT region J>=%d b<=%s: positive, patches %d leaves %d maxdepth %d %.0fs'%(J0,B,n,tot,worst,time.time()-t0),flush=True); return True
def split_pos2(c,r,rem): return split_pos(c,r,rem,depth=4)
if __name__=='__main__':
    ctx.prec=900; fn=Fn(sys.argv[1]); print('bound int f/p^2 / int k =',float(fn.num/fn.nor),'sup|kap~| %.2f int|k|<=%.3f'%(float(fn.supkt),float(fn.kabs)),flush=True)
    if sys.argv[2]=='A': good=regionA(fn,int(sys.argv[3]),int(sys.argv[4]),None if sys.argv[5]=='all' else int(sys.argv[5]))
    if sys.argv[2]=='B': good=regionB(fn,int(sys.argv[3]),int(sys.argv[4]))
    sys.exit(0 if good else 1)

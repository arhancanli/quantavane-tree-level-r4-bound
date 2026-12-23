# First program, region 3: b=2N sqrt(x) >= B, J>=J1, all x in (0,1].  usage: tail.py functional.json J1 B n
from check import *
from flint import arb
ctx.prec=200
def bipoly_L(q):
    # q: dict (i,j)->coef of z^i x^j ; Lq= z(1-xz)q'' -2(1-2xz)q' +6xq
    o={}
    def add(k,v):
        if v!=0: o[k]=o.get(k,fmpq(0))+v
    for (i,j),v in q.items():
        if i>=1: add((i-1,j),v*(i*(i-1)-2*i))
        add((i,j+1),v*(-i*(i-1)+4*i+6))
    return {k:v for k,v in o.items() if v!=0}
def byx(q):
    # list over j of exact polynomials in z, q=sum_j x^j p_j(z)
    m=max(j for _,j in q)+1; n=max(i for i,_ in q)+1; o=[]
    for j in range(m): o.append(fmpq_poly([q.get((i,j),fmpq(0)) for i in range(n)]))
    return o
NZ=200
def ztab(ps): # enclosures of p_j on NZ subintervals of [0,1]
    return [[pball(p,fmpq(i,NZ),fmpq(i+1,NZ)) for p in ps] for i in range(NZ)]
def hx(v,X):
    s=arb(0)
    for c in reversed(v): s=s*X+c
    return s
def supz(tab,X):
    m=arb(0)
    for v in tab:
        w=ub(abs(hx(v,X))); m=w if not w<m else m
    return m
def main(fname,J1,B,n):
    t0=time.time(); fn=Fn(fname); N1=arb(2*J1+7)/2; F=fn.F; B=arb(B)
    q0={}
    for i in range(len(F)):
        q0[(i+1,0)]=F[i]; q0[(i+2,1)]=-F[i]/2
    q0={k:v for k,v in q0.items() if v!=0}; qs=[q0]
    for _ in range(n): qs.append(bipoly_L(qs[-1]))
    # amplitude: |P_J(0)| <= A1 N^{-7/2} for J>=J1 (R_J decreasing)
    rho=arb(1)
    for i in range(J1//2): rho=rho*arb(fmpq(2*i+1,2*(i+4)))
    A1=ub(rho*N1**arb(3.5))
    w0=arb(12); CI=ub(w0+A1/(1-35/(4*w0)).sqrt()*arb(4)/3*w0**arb(-0.75)); 
    assert A1*w0**arb(-1.75)/(1-35/(4*w0)).sqrt()<1.0001
    # K(x)
    I0=1500; Kj=[fn.Km(2+2*i) for i in range(I0+1)]; Kerr=ub(fn.supkt/(8*I0)); Kj=[arb(k) for k in Kj]
    print('A1 %.3f CI %.3f'%(float(A1),float(CI)),'q_n(0):',[float(q.get((0,0),0)) for q in qs],flush=True)
    px=[byx(q) for q in qs]; tabn=ztab(px[n]); one=fmpq(1)
    q1x=[[arb(p(one)) for p in ps] for ps in px]; d1x=[[arb(p.derivative()(one)) for p in ps] for ps in px]
    q0x=[[arb(p(fmpq(0))) for p in ps] for ps in px]
    ktab=[[pball(p,fmpq(i,NZ),fmpq(i+1,NZ)) for p in (fn.kap,fn.kap.derivative(),fn.kap.derivative().derivative())] for i in range(NZ)]
    k0=arb(fn.kap[0]); dk1=-arb(fn.kt(fmpq(1)))  # kap'(1)
    ok=True; worst=None; xs=[fmpq(i,200) for i in range(201)]; stats=[]
    for ix in range(200):
        xa,xb=xs[ix],xs[ix+1]; X=ball(xa,xb); half= xb<=fmpq(8,10)
        # K on box: use fine sub-balls
        KL=None
        for s in range(24):
            y=ball(xa+(xb-xa)*s/24,xa+(xb-xa)*(s+1)/24); xx=y*y; c=arb(0)
            pw=arb(1)
            for k in Kj:
                c+=k*pw; pw*=xx
                if ub(pw)<arb(10)**-25: break
            c=lb(c-Kerr); KL=c if KL is None or c<KL else KL
        if not KL>0: print('K not positive at',float(xa),float(KL)); return False
        bmin=B; t=2*N1*arb(xa).sqrt(); bmin=t if lb(t)>B else bmin
        cx=1/(1-arb(xb)) if half else None
        if half and not cx<4: cx=arb(4)
        cI=cx if half else (arb(4))
        Sn=supz(tabn,X)
        ri=[]; qi=[]
        for i in range(n):
            v=hx(q1x[i],X); d=hx(d1x[i],X); qi.append(v); ri.append((1-X)*d+(6*X-3)*v)
        if half:
            # sup over z of L^ q_k, q_k=kap/2*(1+1/(1-xz)), via Taylor arithmetic
            m=arb(0)
            for i in range(NZ):
                zc=ball(fmpq(i,NZ),fmpq(i+1,NZ)); k_,k1,k2=ktab[i]; u=1/(1-X*zc)
                g=(1+u)/2; g1=X*u*u/2; g2=X*X*u*u*u
                v=ub(abs(zc*(1-X*zc)*(k2*g+2*k1*g1+k_*g2)-2*(1-2*X*zc)*(k1*g+k_*g1)+6*X*k_*g)); m=v if not v<m else m
            Sk=m; qk1=abs(dk1*(1+1/(1-X))/2)
        # y=1/b in (0,1/bmin]; subdivide
        ny=24; ymax=1/bmin; prev=arb(0)
        for iy in range(ny):
            ya=ymax*(arb(iy)/ny)**2; yb=ymax*(arb(iy+1)/ny)**2
            Y=arb((ya+yb).mid()/2,((yb-ya)/2).upper()*1.000001+arb(2)**-150); Yu=ub(yb); y2=Y*Y
            den=1-49*X*y2; g=4*y2/den   # 1/beta
            non=arb(0); R1=arb(0); R2=arb(0)  # nonosc*b^4 ; R1/g , R2/g
            gp=[arb(1)]
            for i in range(n): gp.append(gp[-1]*g)
            for i in range(n):
                sg=(-1)**i; q00=hx(q0x[i],X)
                if i>=1: non+=sg*3*q00*16/den**2*gp[i-1]
                else: assert not any(a==0 for (a,j) in q0)
                R1+=sg*gp[i]*ri[i]; R2+=-sg*gp[i]*qi[i]
            Iy=CI*cI   # I <= Iy*y^2
            gu=ub(4*Yu*Yu/(1-49*arb(xb)*Yu*Yu))
            rem=Sn*Iy*ub((4/(1-49*arb(xb)*Yu*Yu)))**n*Yu**(2*n-2)
            A=non-rem
            if half:
                c2=1-X; fac=1-35*Yu*Yu/(4*(1-arb(xb)))
                if not fac>0: A=arb(-1); break
                osc=4/lb(den)*A1*(1-arb(xb))**arb(-1.75)*(Yu*Yu*ub(abs(R1-arb(1.75)*(1-2*X)*R2))**2/fac+ub(R2*R2/4*c2)).sqrt()*Yu.sqrt()
                A=A-osc
                C=ub(4/den*(3*k0+arb(0,1)*ub((1-X)*qk1*A1*(Yu*Yu/(1-arb(xb)))**arb(1.75)/fac.sqrt()+Sk*Iy*Yu*Yu)))
            else:
                C=Iy*fn.supkt
                # osc f-term crude: |P|<=1, |(1-x)Pdot|<=max over b' of min(b'/2, env)
                bp=arb(4); env=ub(bp**arb(-3.5)*A1*(arb(1.75)**2/(1-35/(4*bp*bp))+bp*bp/4).sqrt()); env=env if env>2 else arb(2)
                C=C+4/lb(den)*(ub(abs(R1))+ub(abs(R2))*env)/arb(xa)**2
            Xm=lb((arb(xa)/Yu)**2) # x^2 b^2 lower bound
            C=ub(C); A=lb(A)
            good= (A>0) and ((C<0) or (C*C<8*A*KL) ) or ((4*KL*Xm>C) and (A-C*Xm+2*KL*Xm*Xm>0))
            stats.append((float(A),float(xa),float(1/Yu),float(C)))
            if not good:
                print('dbg non',non.str(5),'osc',osc.str(5) if half else None,'R1',R1.str(5),'R2',R2.str(5),'Y',Y.str(5),'fac',fac.str(5) if half else None,'den',den.str(5))
                print('FAIL x',float(xa),'b>=',float(1/Yu),'A %.3g C %.3g K %.3g Xm %.3g non %.3g rem %.3g'%tuple(map(float,(A,C,KL,Xm,non.mid(),rem)))); ok=False; break
        if not ok: break
    if ok: print('RESULT tail J>=%d b>=%s n=%d: positive. min A %.3g at x=%.3f b=%.1f'%((J1,B.str(4),n)+min(stats)[:3]),'%.0fs'%(time.time()-t0),flush=True)
    return ok
if __name__=='__main__': sys.exit(0 if main(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])) else 1)

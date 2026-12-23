# Second program, part 2: regions J>=J0,b<=B (exact integers, tensor Bernstein) and b>=B (mpmath interval arithmetic).
# usage: verify3.py fun.json B J0 B [first patch, last patch+1; patches of width 2 in b]   |   verify3.py fun.json T J1 B n
import sys,json,time
from math import comb,lcm
from fractions import Fraction as Fr
from flint import fmpq,fmpq_poly,fmpz
d=json.load(open(sys.argv[1])); q=lambda s:(fmpq(*map(int,s.split('/'))) if '/' in s else fmpq(int(s)))
F=[q(s) for s in d['F']]; kc=[q(s) for s in d['kap']]
mf=lambda j:sum((c/(2*(i+j+2)) for i,c in enumerate(F)),fmpq(0)); mk=lambda j:sum((c/(2*(i+j+1)) for i,c in enumerate(kc)),fmpq(0))
Fabs=sum((abs(c)/(2*(i+2)) for i,c in enumerate(F)),fmpq(0)); kabs=sum((abs(c)/(2*(i+1)) for i,c in enumerate(kc)),fmpq(0))
SC=420; ONE=1<<SC
def fl(x): x=fmpq(x); return int((x.p*fmpz(ONE))//x.q)      # floor(x*2^SC), error in [0,1)
def up(x): return fl(x)+1
def regB(J0,B,M=None,part=None):
    t0=time.time(); JJ=J0*(J0+7); bm=fmpq(B*B,4); L=int(1.45*B)+40; M=M or int(0.8*B); I=16; assert L<J0
    # G = sum_l (-1)^l beta^l prod_{i<l}(1-eps c_i)/((4)_l l!) [2F_l - x F_{l+1} - x^2 sum_i d_i x^i K_{l+i}] + 2 sum_i x^{4+2i}K_{2+2i}, x=beta eps
    rows=[{} for _ in range(M+2*I+6)]
    def add(m,a,v): rows[m][a]=rows[m].get(a,fmpq(0))+v
    e=[fmpz(1)]; den=fmpz(1); err=fmpq(0); x0=bm/JJ; S=0; fm=[mf(j) for j in range(L+2)]; km=[mk(j) for j in range(L+I+2)]; bl=fmpq(1)
    for l in range(L+1):
        sg=fmpq((-1)**l)/den
        for m in range(min(l,M)+1):
            v=sg*e[m]
            add(m,l,2*v*fm[l]); add(m+1,l+1,-v*fm[l+1])
            add(m+2,l+2,-2*v*km[l])
            for i in range(1,I+1): add(m+2+i,l+2+i,-v*km[l+i])
        if l>M:
            # omitted e_m, M<m<=l: |e_m| eps^m <= C(l,m)(S/(l JJ))^m (Maclaurin) ; sum them exactly
            r=fmpq(S)/(l*JJ); s=fmpq(0)
            if l>M:
                EO=1<<1600; ue=lambda y: int((fmpq(y).p*fmpz(EO))//fmpq(y).q)+1; rr=fmpq(ue(r)+1,EO); pw=fmpq(ue(rr**(M+1))+1,EO)
                for m in range(M+1,l+1): s+=comb(l,m)*pw; pw=fmpq(ue(pw*rr)+1,EO)
            err+=bl/den*fmpq(ue(s)+1,EO)*(3*Fabs+x0*x0*(2+I)*kabs)
        c=l*(l+7); S+=c; ne=[e[0]]
        for m in range(1,min(l+1,M)+1): ne.append((e[m] if m<len(e) else 0)-c*e[m-1])
        e=ne; den*=(4+l)*(l+1); bl=fmpq(up(bl*bm/1)+1,ONE) if False else bl*bm
    rt=bm/((L+5)*(L+2)); assert rt<fmpq(1,2); err+=2*bl/den*(3*Fabs+x0*x0*(2+I)*kabs)
    for i in range(I+1): add(4+2*i,4+2*i,2*mk(2+2*i))
    err+=x0*x0*(x0**(I+1)/(1-x0)+2*x0**(2*I+4)/(1-x0*x0))*kabs
    if err>fmpq(1,10**13):
        print('M=%d truncation error %.1e, enlarge M'%(M,float(err)),flush=True)
        return regB(J0,B,M+50,part) if M<400 else False
    while not rows[-1]: rows.pop()
    assert all(rows)                                         # an empty inner row would shift the powers of eps
    H=[fmpq_poly([r.get(a,fmpq(0)) for a in range(max(r)+1)]) for r in rows]
    print('exact expansion built, %d eps-powers, truncation error %.2e, %.0fs'%(len(H),float(err),time.time()-t0),flush=True)
    # consistency with the exact G_J (independent of the expansion): done in crosscheck()
    D=16;T=5;LD=1
    for a in range(D+1): LD=lcm(LD,comb(D,a))
    LT=1
    for a in range(T+1): LT=lcm(LT,comb(T,a))
    CD=[[comb(i,a)*(LD//comb(D,a)) if a<=i else 0 for a in range(D+1)] for i in range(D+1)]
    CT=[[comb(i,a)*(LT//comb(T,a)) if a<=i else 0 for a in range(T+1)] for i in range(T+1)]
    np_=B//2; cells=0; mind=10**9; p0,p1=part or (0,np_)
    for ip in range(p0,p1):
        if ip%20==0: print("patch",ip,"of",np_,"cells",cells,"%.0fs"%(time.time()-t0),flush=True)
        b0,b1=fmpq(B*ip,np_),fmpq(B*(ip+1),np_); lo,hi=b0*b0/4,b1*b1/4; tab=[];rem=err; em=fmpq(1); e0=fmpq(1,JJ)
        for h in H:
            s=h(fmpq_poly([(lo+hi)/2,(hi-lo)/2]))*em            # y in [-1,1], eps=e0*w, w in [0,1]
            tab.append([fl(s[a]) for a in range(D+1)]); rem+=fmpq(sum(up(abs(s[a])) for a in range(D+1,len(s))),ONE); em*=e0
            rem=fmpq(up(rem),ONE)
        R=up(rem)+(D+1)*len(H)+5
        lump=0
        while len(tab)>T+1:                                  # negligible high eps-powers go to the remainder
            z=sum(abs(v)+1 for v in tab[-1])
            if (lump+z)*10**13>ONE: break
            lump+=z; tab.pop()
        R+=lump
        # cells in w: w=wa+dw*t. recentre in w exactly by integers: dw=2^-k
        st=[(0,0)]                                               # (k, index)
        while st:
            k,ix=st.pop(); n=len(tab); sh=k
            # coefficients of t^c: sum_m tab[m] C(m,c) ix^(m-c) / 2^(k m)
            g=[]; rr=R
            for c in range(n):
                row=[0]*(D+1)
                for m in range(c,n):
                    f=comb(m,c)*ix**(m-c)
                    if f==0: continue
                    for a in range(D+1): row[a]+=(tab[m][a]*f)>>(k*m)
                if c<=T: g.append(row)
                else: rr+=sum(abs(v) for v in row)+(D+1)
                if c>T and all(abs(v)<=n for v in row) : pass
            rr+=n*(D+1)*(T+2)+n*n*(D+1)      # floor errors of all products above, also for c>T
            # split in y as needed
            ys=[(g,rr,0)]; good=True
            while ys:
                gg,re,dy=ys.pop(); cells+=1
                # y=-1+2s, s in [0,1]
                B2=[]
                for row in gg:
                    o=[0]*(D+1)
                    for a in range(D+1):
                        for z in range(a+1): o[z]+=row[a]*comb(a,z)*2**z*(-1)**(a-z)
                    B2.append([sum(CD[i][a]*o[a] for a in range(i+1)) for i in range(D+1)])
                mn=min(sum(CT[j][c]*B2[c][i] for c in range(j+1)) for j in range(T+1) for i in range(D+1))
                if mn>re*LD*LT: continue
                if dy>=9: good=False; break
                for sgn in (-1,1):                               # y=(sgn+y')/2
                    nn=[]
                    for row in gg:
                        o=[0]*(D+1)
                        for a in range(D+1):
                            for z in range(a+1): o[z]+=(row[a]*comb(a,z)*sgn**(a-z))>>a
                        nn.append(o)
                    ys.append((nn,re+(D+1)*(D+2)*(T+1),dy+1))
            if not good:
                if k>=15: print('FAIL b',float(b0),float(b1),'eps/e0',ix/2**k); return False
                st+=[(k+1,2*ix),(k+1,2*ix+1)]
    print('RESULT2 J>=%d %g<=b<=%g: positive (exact integers), patches %d to %d of %d, cells %d, %.0fs'%(J0,B*p0/np_,B*p1/np_,p0,p1-1,np_,cells,time.time()-t0),flush=True); return H
def crosscheck(H,Js,B):
    # compare H at eps=1/JJ with the exact polynomial of verify2.G
    sys.argv=[sys.argv[0],sys.argv[1],'A','0','0','all']; import verify2 as v
    for J in Js:
        g=v.G(J); JJ=J*(J+7)
        for b in (7,31,B-3):
            be=fmpq(b*b,4); x=be/JJ; s=fmpq(0); em=fmpq(1)
            for h in H: s+=h(be)*em; em/=JJ
            print('cross J=%d b~%d  expansion-exact = %.1e  (value %.3e)'%(J,b,float(s-g(x)),float(s)))
def tail(J1,B,n):
    from mpmath import iv,mpf,mp
    iv.dps=30; mp.dps=30; t0=time.time(); toi=lambda c:iv.mpf(int(fmpq(c).p))/int(fmpq(c).q)
    # q0 as {power of x: poly in z}; Lq = (z(1-xz)q')' -3((1-2xz)q)' with d/dz, 1-xz from t=xz
    Z=fmpq_poly([0,1]); q0={0:Z*fmpq_poly(F),1:-Z*Z*fmpq_poly(F)/2}
    def Lop(q):
        o={}
        for j,p in q.items():
            dp=p.derivative()
            o[j]=o.get(j,fmpq_poly([0]))+(Z*dp-3*p).derivative(); o[j+1]=o.get(j+1,fmpq_poly([0]))+(-Z*Z*dp+6*Z*p).derivative()
        return o
    Q=[q0]
    for _ in range(n): Q.append(Lop(Q[-1]))
    def bern(p,a,b):
        r=p(fmpq_poly([a,b-a])); N=len(r)-1; m=fmpq(0)
        for i in range(N+1):
            s=abs(sum((r[c]*fmpq(comb(i,c),comb(N,c)) for c in range(i+1)),fmpq(0))); m=s if s>m else m
        return m
    one=fmpq(1)
    kap=fmpq_poly(kc); kt,rr=divmod(kap,fmpq_poly([1,-1])); assert rr==0
    parts=16; supkt=max((bern(kt,fmpq(i,parts),fmpq(i+1,parts)) for i in range(parts)),key=lambda v:float(v)); supkt=toi(supkt)*iv.mpf('1.000001')
    qn=[{j:toi(bern(p,fmpq(i,parts),fmpq(i+1,parts))) for j,p in Q[n].items()} for i in range(parts)]
    kn=[[toi(bern(p,fmpq(i,64),fmpq(i+1,64))) for p in (kap,kap.derivative(),kap.derivative().derivative())] for i in range(64)]
    v1=[{j:toi(p(one)) for j,p in q.items()} for q in Q]; d1=[{j:toi(p.derivative()(one)) for j,p in q.items()} for q in Q]; v0=[{j:toi(p(fmpq(0))) for j,p in q.items()} for q in Q]
    ev=lambda dct,X:sum((c*X**j for j,c in dct.items()),iv.mpf(0))
    N1=iv.mpf(2*J1+7)/2; A1=iv.mpf(1)
    for i in range(J1//2): A1=A1*(2*i+1)/(2*i+8)
    A1=A1*iv.exp(iv.log(N1)*iv.mpf('3.5'))
    pw=lambda a,e:iv.exp(iv.log(a)*iv.mpf(e))
    CI=iv.mpf(14)+A1/iv.sqrt(1-iv.mpf(35)/56)*4/3*pw(iv.mpf(14),'-0.75')
    Kj=[toi(mk(2+2*i)) for i in range(900)]; Ke=supkt/7200; k0=toi(kap[0]); kk1=abs(toi(kt(one)))
    hi=lambda v:iv.mpf(v.b) ; lo_=lambda v:iv.mpf(v.a)
    nx=160; bad=0; mnA=None
    for ix in range(nx):
        xa,xb=iv.mpf(ix)/nx,iv.mpf(ix+1)/nx; X=iv.mpf([xa.a,xb.b]); half=5*(ix+1)<=4*nx
        KL=None
        for s in range(20):
            y=iv.mpf([(xa+(xb-xa)*s/20).a,(xa+(xb-xa)*(s+1)/20).b]); yy=y*y; p=iv.mpf(1); c=iv.mpf(0)
            for kj in Kj:
                c+=kj*p; p=p*yy
                if p.b<1e-22: break
            c=lo_(c-Ke-iv.mpf('1e-15')); KL=c if KL is None or c.a<KL.a else KL
        if KL.a<=0: print('K<=0 at',ix); return False
        Bm=iv.mpf(B); t=2*N1*iv.sqrt(xa); Bm=lo_(t) if t.a>B else Bm
        cI=iv.mpf(4)
        if xb.b<0.75: cI=1/(1-xb)
        Sn=max(float(sum((c*hi(xb)**j for j,c in dd.items()),iv.mpf(0)).b) for dd in qn)*1.0000001; Sn=iv.mpf(Sn)
        vq=[ev(v1[i],X) for i in range(n)]; rq=[(1-X)*ev(d1[i],X)+(6*X-3)*vq[i] for i in range(n)]; z0=[ev(v0[i],X) for i in range(n)]
        if half:
            Sk=0.
            for i in range(64):
                zc=iv.mpf([i,i+1])/64; a0,a1,a2=kn[i]; u=1/(1-xb*zc); u=hi(u)
                Sk=max(Sk,float((zc*(1-xa*zc)*(a2*(1+u)/2+a1*xb*u*u+a0*xb*xb*u**3)+2*(a1*(1+u)/2+a0*xb*u*u/2)+6*xb*a0*(1+u)/2).b))   # |1-2xz|<=1
            Sk=iv.mpf(Sk)*iv.mpf('1.0000001'); qk1=kk1*(1+1/(1-xb))/2
        ny=30
        for iy in range(ny):
            Yl,Yh=(iv.mpf(iy)/ny)**2/Bm,(iv.mpf(iy+1)/ny)**2/Bm; Y=iv.mpf([Yl.a,Yh.b]); U=hi(Yh); dn=1-49*X*Y*Y; g=4*Y*Y/dn; g4=4/dn
            non=iv.mpf(0);R1=iv.mpf(0);R2=iv.mpf(0);gp=iv.mpf(1)
            for i in range(n):
                sg=(-1)**i
                if i>=1: non+=sg*3*z0[i]*g4*g4*gq
                gq=gp; R1+=sg*gp*rq[i]; R2-=sg*gp*vq[i]; gp=gp*g
            A=non-Sn*CI*cI*hi(g4)**n*U**(2*n-2)
            if half:
                fac=1-35*U*U/(4*(1-xb)); 
                if fac.a<=0: bad=1; break
                w=hi(abs(R1-iv.mpf(7)/4*(1-2*X)*R2)); w2=hi(abs(R2))
                A=A-hi(g4)*A1*pw(1-xb,'-1.75')*iv.sqrt(U*U*w*w/fac+w2*w2*(1-xa)/4)*iv.sqrt(U)
                C=g4*(3*k0+iv.mpf([-1,1])*hi((1-xa)*qk1*A1*pw(U*U/(1-xb),'1.75')/iv.sqrt(fac)+Sk*CI*cI*U*U))
            else:
                e4=pw(iv.mpf(4),'-3.5')*A1*iv.sqrt(iv.mpf(49)/16/(1-iv.mpf(35)/64)+4); e4=iv.mpf(max(2.,float(e4.b)*1.0000001))
                C=supkt*CI*cI+g4*(hi(abs(R1))+hi(abs(R2))*e4)/(xa*xa)
            Xm=lo_((xa/U)**2); C=hi(C); A=lo_(A)
            ok=(A.a>0 and (C.b<0 or (C*C-8*A*KL).b<0)) or ((4*KL*Xm-C).a>0 and (A-C*Xm+2*KL*Xm*Xm).a>0)
            if not ok: print('FAIL x',float(xa.a),'b>=',float((1/U).a),'A',float(A.a),'C',float(C.b),'K',float(KL.a),'non',float(non.a)); return False
        if bad: print('fac<=0'); return False
    print('RESULT2 tail J>=%d b>=%d n=%d: positive (mpmath intervals), %.0fs'%(J1,B,n,time.time()-t0),flush=True); return True
if __name__=='__main__':
    if sys.argv[2]=='B':
        J0,B=int(sys.argv[3]),int(sys.argv[4]); part=(int(sys.argv[5]),int(sys.argv[6])) if len(sys.argv)>6 else None; H=regB(J0,B,None,part)
        if H and (part is None or part[0]==0): crosscheck(H,(J0,J0+300),B)
        sys.exit(0 if H else 1)
    else: tail(int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]))

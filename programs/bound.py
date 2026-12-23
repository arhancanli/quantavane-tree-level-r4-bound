# The constant of the theorem, in exact rational arithmetic, and the change of basis between the two printed forms of the functional.
import json,sys
from fractions import Fraction as Fr
from math import comb
d=json.load(open('fun32_final.json')); F,k,jF,jk=[[Fr(s) for s in d[n]] for n in ('F','kap','jacobi_F','jacobi_kap')]
def mul(a,b):
    o=[Fr(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): o[i+j]+=x*y
    return o
def add(a,b): n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
def jacobi(n,a,b):          # P_n^{(a,b)}(2z-1) = sum_m C(n+a,n-m) C(n+b,m) (z-1)^m z^(n-m)
    s=[Fr(0)]
    for m in range(n+1):
        t=[Fr(comb(n+a,n-m)*comb(n+b,m))]
        for _ in range(m): t=mul(t,[Fr(-1),Fr(1)])
        s=add(s,[Fr(0)]*(n-m)+t)
    return s
A=[Fr(0)]; B=[Fr(0)]
for n,c in enumerate(jF): A=add(A,[c*v for v in jacobi(n,0,1)])
for n,c in enumerate(jk): B=add(B,[c*v for v in jacobi(n,2,1)])
B=mul(B,[Fr(1),Fr(-1)])
same=A==F and B==k
num=sum(c/(2*(i+1)) for i,c in enumerate(F)); nor=sum(c/(2*(i+1)) for i,c in enumerate(k)); b=num/nor
ok=same and sum(k)==0 and nor>0 and b==Fr(346547449091951,116396269322912) and b<Fr(2978,1000)
print('int f/p^2 dp =',float(num),' int k dp =',float(nor),' kap(1) =',sum(k),' F(0) =',float(F[0]),' kap(0) =',float(k[0]),' two forms of the functional equal:',same)
print('RESULT bound:','OK' if ok else 'FAIL',b.numerator,'/',b.denominator,'= %.8f < 2.978'%float(b)); sys.exit(0 if ok else 1)

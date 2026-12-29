"""Finite regressions only. Uses just the Python standard library."""
from fractions import Fraction as F
from random import Random
from math import sqrt
if not __debug__: raise SystemExit("Run with assertions enabled")
rng=Random(423)
extra=Random(5129)
wrong_order=0
def mul(A,x): return [sum(a*b for a,b in zip(row,x)) for row in A]
def star(A): return [[z.conjugate() for z in col] for col in zip(*A)]
def norm(x): return sqrt(sum(abs(z)**2 for z in x))
def close(x,y): assert norm([u-v for u,v in zip(x,y)])<1.e-10
for n in range(1,10):
    for trial in range(30):
        T=[[complex(rng.randint(-6,6),rng.randint(-6,6) if trial%2 else 0) for j in range(n)] for i in range(n)]
        den=max(1,max(sum(map(abs,row)) for row in T+star(T)))
        T=[[z*.95/den for z in row] for row in T]
        a=[1.0]*n
        b=[1.0]*n
        for _ in range(15):
            a,b=([1+v for v in mul([[abs(z) for z in row] for row in A],x)] for A,x in [(T,b),(star(T),a)])
        U=[[0j]*n for _ in range(n*n+2*n)]
        V=[[0j]*n for _ in U]
        for i in range(n):
            for j in range(n):
                z=T[i][j]
                U[i*n+j][j]=(z/abs(z) if z else 1)*sqrt(abs(z)*a[i]/b[j])
                V[i*n+j][i]=sqrt(abs(z)*b[j]/a[i])
        for off,A in enumerate([U,V]):
            for i,col in enumerate(star(A)):
                A[n*n+off*n+i][i]=sqrt(1-norm(col)**2)
        for j in range(n):
            x=[int(i==j) for i in range(n)]
            close(mul(star(U),mul(U,x)),x)
            close(mul(star(V),mul(V,x)),x)
            close(mul(star(V),mul(U,x)),mul(T,x))
        x=[complex(rng.random(),rng.random()) for _ in range(n)]
        y=mul(T,x)
        R=lambda v:mul(star(T),mul(T,v))
        u,v=mul(U,x),mul(V,y)
        assert norm([(a+b)/2 for a,b in zip(u,v)])+1e-10>=norm(y)
        diff=lambda a,b:norm([p-q for p,q in zip(a,b)])
        assert diff(u,v)+1e-10>=diff(x,R(x))
        # Pair bilinearly. Over C the dual acts by the transpose.
        conj=lambda w:[e.conjugate() for e in w]
        D=lambda w:[a-b for a,b in zip(mul(U,w),mul(V,mul(T,w)))]
        pairing=lambda w,h:sum(z*b for z,b in zip(w,h))
        g=[complex(extra.uniform(-1,1),extra.uniform(-1,1)) for _ in x]
        g=[z/norm(g) for z in g]
        h,z=g,x
        value=energy=0
        dx=D(x)
        assert abs(norm(dx)**2 - (norm(x)**2-norm(y)**2))<1e-10
        for k in range(1,8):
            z=R(z)
            dh=conj(D(conj(h)))
            hn=conj(R(conj(h)))
            energy+=norm(dh)**2
            value+=pairing(dx,dh)
            target=pairing(x,g)-pairing(z,g)
            assert abs(value-target)<1e-10
            assert energy+norm(hn)**2<=1+1e-10
            assert abs(target)<=norm(dx)*sqrt(k*energy)+1e-10
            if k==1 and abs(target-pairing(dx,D(g)))>1e-7:
                wrong_order+=1  # Omitting conjugation can break the identity.
            h=hn
            assert diff(x,z)<=k*diff(x,R(x))+1e-10
for n in range(2,42):
    H=[[F(1,i-j) if i!=j else F(0) for j in range(n)] for i in range(n)]
    assert sum(sum(map(abs,row)) for row in H)/n==2*sum(F(1,k) for k in range(1,n))-F(2*(n-1),n)
    for i,row in enumerate(H):
        assert sum(z*(1 if j<=i else -1) for j,z in enumerate(row))==sum(map(abs,row))
assert wrong_order > 50
print("1890 numerical dual telescopes passed. Incorrect complex pairing detected in", wrong_order, "cases.")
print('270 real/complex matrix tests passed, including 1890 telescoping checks (floating point).')
print('40 discrete Hilbert matrices passed the exact row-sign and average checks.')

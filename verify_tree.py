"""Finite curvature tests on weighted filtrations and tree blocks.

Use python3.12 -IB verify_tree.py. No dependencies or network. Projection
identities, path counts, scale choices and sharpness controls are exact.
The deterministic subtree estimates use floats on small inputs only.
"""
from fractions import Fraction as F
from itertools import product
from math import fsum, isclose
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def matrices():
    # Coordinates are atom values before conjugation by sqrt(weight).
    def multiply(a, b):
        return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)]
                for row in a]

    tests = 0
    for weights in [[1,1,1,1,1,1,1], [1,3,7,5,11,2,13], [50,1,1,2,1,1,3]]:
        def conditional(part):
            return [[F(w*int(b==a), sum(u for u,c in zip(weights,part) if a==c))
                     for w,b in zip(weights,part)] for a in part]
        e = [conditional(p) for p in ["0000000","0011222","0122334","0123456"]]
        diff = [[[x-y for x,y in zip(u,v)] for u,v in zip(a,b)] for a,b in zip(e[1:],e)]
        for i,p in enumerate(diff):
            for x,row in enumerate(p):
                for y,a in enumerate(row):
                    assert abs(a) <= e[i][x][y]+e[i+1][x][y]
                    assert weights[x]*a == weights[y]*p[y][x]
            for j,q in enumerate(diff):
                assert multiply(p,q) == (p if i==j else [[0]*7 for _ in range(7)])
                tests += 1
        # A purely scalar estimate cannot substitute for the regular norm.
        assert any(sum(abs(v) for v in row)>1 for row in diff[0])
    return tests


def haar():
    # Columns at a fixed depth are disjoint. Multiply the normalized Haar
    # columns by sqrt(their support size) to avoid square roots.
    count = 0
    for d in range(1,8):
        leaves = list(product((-1,1), repeat=d))
        columns = []
        for m in range(d):
            level = []
            for v in product((-1,1), repeat=m):
                z = [a[m] if a[:m]==v else 0 for a in leaves]
                assert sum(z)==0 and sum(x*x for x in z)==2**(d-m)
                assert all(sum(x*y for x,y in zip(z,w))==0 for w in columns)
                columns.append(z)
                level.append(z)
                count += 1
            assert all(sum(abs(x) for x in row)==1 for row in zip(*level))
        # Orthogonality gives scalar norm one, but taking absolute values
        # makes each level reach the same constant output on this input.
        assert all(sum(abs(x) for x in row)==d for row in zip(*columns))
        for a in leaves:
            assert sum(a[i]*a[i] for i in range(d))==d
    return count


def groups():
    count = 0
    for b in range(2,10):
        for d in (b**e for e in range(8)):
            for n in range(1,513):
                m=L=1
                while m<n:
                    m*=b
                while L*b<=min(n,d):
                    L*=b
                assert n<=m<b*n
                assert L<=min(n,d)<L*b
                k=n//L
                assert n <= 2*k*L and k*L<=n
                count += 1
    return count


def tree_tests():
    rng = Random(295)
    def strings(k):
        return product((-1,1), repeat=k)

    def evaluate(x,v,a,p):
        return fsum(z*x[v+a[:i]] for i,z in enumerate(a))*len(a)**(1/p-1)

    def ray(x,v,h,p):
        answer=0
        for a in strings(h):
            values=[a[i]*x[v+a[:i]] for i in range(h)]
            cumulative=[0.0]
            for z in values:
                cumulative.append(z+cumulative[-1])
            answer=max(answer,max(cumulative)-min(cumulative))
        return answer*h**(1/p-1)

    tests = 0
    for d in (2,4,8):
        for p in (1.25, 1.6, 2):
            for m in (1,2,4,8):
                if m>d:
                    continue
                h=d//m
                for _ in range(4):
                    x={v:rng.randint(-6,6) for i in range(d) for v in strings(i)}
                    y=dict.fromkeys(x,0.)
                    subtree={}
                    u_pow=0
                    for i in reversed(range(m)):
                        for v in strings(i*h):
                            mass=ray(x,v,h,p)**p
                            u_pow+=mass
                            choices=[(subtree.get(v+a,0),a) for a in strings(h)]
                            chosen,a=max(choices)
                            subtree[v]=mass+sum(t for t,_ in choices)
                            for amount,branch in choices:
                                if branch!=a:
                                    assert 2*amount<=subtree[v]+1e-10
                            z=evaluate(x,v,a,p)
                            for j,u in enumerate(a):
                                y[v+a[:j]]=h**(-1/p)*u*z
                            assert isclose(evaluate(y,v,a,p),z,abs_tol=1e-10)
                    assert isclose(subtree[()],u_pow,rel_tol=1e-10)
                    assert fsum(abs(z)**p for z in y.values())<=u_pow+1e-8
                    residual=ray({v:x[v]-y[v] for v in x},(),d,p)
                    C=2*(2+1/(1-2**(-1/p)))
                    assert residual<=C*m**(1/p-1)*u_pow**(1/p)+1e-9
                    tests+=1
    return tests


if __name__=="__main__":
    print(matrices(), "exact weighted martingale projection products.")
    print(haar(), "exact Haar columns on trees of heights 1 through 7.")
    print(groups(), "exact block and repetition count tests.")
    print(tree_tests(), "numerical subtree decompositions passed.")

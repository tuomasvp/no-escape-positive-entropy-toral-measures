"""Exact local checks, Python 3. No empirical fitting or simulations."""
from fractions import Fraction as F
from itertools import product
from math import gcd
if not __debug__: raise RuntimeError("Enable assertions")
total=0
for n,extra,f,t,d in product([1,2,7,23,41,97,200],[0,1,29],[0,F(1,2),F(999,1000)],
                             [F(1,29),F(1,4),F(6,7)],[F(1,81),F(1,10),F(6,25)]):
    j=n+f
    s=F(j+extra)
    a=F(n,3)
    h=-(1-d)*a
    for beta in [1,2]:
        b=(n+d*a)//(beta*t)
        r=(2*s if beta==1 else s/2)-t*b
        Q=(-s+2*a+r,-a-r,s-a)
        assert sum(Q)==0
        x,y=[-j+2*a+Q[i]-Q[0] for i in [1,2]]
        active=y if beta==1 else x
        assert h-1-beta*t<=active<=h
        if beta==1: assert x<=y
        assert max(-j+2*a,-a)<=-a
        assert h+(1-2*d)*a<=-d*F(n,3)
        total+=1
    # Time-grid alignment and shifted primal on the dual ray.
    a=F(n,2)
    k=1+int(s*3/(2*t))
    sk=k*2*t/3
    bn=(n+d*a)//t
    r=2*sk-t*bn
    assert r-sk/2==t*(k-bn)
    shifted=(-sk+a/2+r,a/2-r,sk-a)
    assert sum(shifted)==0
    coeff=-j+a/2+shifted[2]-shifted[0]
    assert -(1-d)*a-1-t<=coeff<=-(1-d)*a
    assert -j+a/2<=-a
    total+=1
    # Dual shear at entry 1,3
    a=F(n,2)
    b=(n+a/4)//t
    r=2*s-t*b
    Q=(-s+a/2+r,a/2-r,s-a)
    assert sum(Q)==0
    x=-a/2+Q[1]-Q[0]
    y=-j+a+Q[2]-Q[0]
    assert x<=-n and -a/4-1-t<=y<=-a/4
    assert max(-a/2,-j+a)<=-a/2
    assert -a/4+a/8==-F(n,16)
    total+=1
print("Exact primal and dual rescaling cases",total)
total=0
for n in range(1,13):
    for f in product([0,1],repeat=n):
        for a,b in [(1,9),(1,3),(7,10),(19,20)]:
            excess=extra=0
            for bit in f:
                excess=max(0,excess+b*bit-a)
                extra+=int(excess>0 and bit==0)
            assert a*extra<=(b-a)*sum(f)
            total+=1
print("Binary maximal inequality checks",total)

total=0
for D in range(2,27):
    for vec in product(range(D),repeat=3):
        if gcd(D,*vec)!=1: continue
        x,y,z=vec
        u=next((x+a*y+b*z)%D for a,b in product(range(D),repeat=2)
               if gcd(x+a*y+b*z,D)==1)
        inv=pow(u,-1,D)
        y=(y-y*inv*u)%D
        z=(z-z*inv*u)%D
        y=(y+inv*u)%D
        u,y=y,-u
        y=(y-y*u)%D
        assert (u,y,z)==(1,0,0)
        total+=1
print("Primitive residue classes reduced by integral elementary operations",total)
total=0
for scale,k in product([3,5,16], range(1,9)):
    for v in product([-1,1],repeat=k):
        p=F(0)
        for i in range(1,k+1):
            p=p/scale+v[k-i]
            assert p==sum(F(v[k-i+a],scale**a) for a in range(i))
            assert abs(p)<=F(scale,scale-1)
            total+=1
print("Backward-path joining identities",total)
print("Passed. No asymptotic or entropy conclusion is certified by these finite checks.")

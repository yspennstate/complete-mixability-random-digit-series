"""Exact finite checks for the two laws in 'Changing the digit probabilities'.

Run with Python 3.10 or later. All arithmetic is rational. The proof handles
infinite series and all orders. These checks cover only the indicated ranges.
"""
from fractions import Fraction as F
from math import isqrt
from collections import Counter

def t(b,k):
    m=isqrt(k)
    return F(1,(2*b+1)*(m if m*m==k else b**k))

def block(b,n,p):
    # A term is (probability, histogram of the n entries before permutation).
    dist=[(1-n*p, {1:n}),
          (n*p*(1-b*p), {b+1:1,0:b,1:n-b-1}),
          (n*b*p*p, {b:1,0:b-1,1:n-b})]
    assert sum(q for q,_ in dist)==1
    weights=Counter()
    for q,h in dist:
        assert q>=0 and min(h.values())>=0 and sum(h.values())==n
        assert sum(k*v for k,v in h.items())==n
        for u,count in h.items():
            weights[u]+=q*F(count,n)
    expectation={0:(1-p)*b*p,1:(1-p)*(1-b*p),b:p*b*p,b+1:p*(1-b*p)}
    assert weights==expectation

def sizes(b,n):
    q,r=divmod(n,b+1)
    if q==0:
        return []
    return [b+1]*(q-1)+[b+1+r]

def changes(b,eps,last):
    # Finite perturbation with its exact mean correction. The infinite
    # perturbation is its limit. The same cylinder bounds hold uniformly.
    delta=eps/8
    differences={m*m:delta*b*t(b,m*m)/(m*m) for m in range(2,last+1)}
    differences[1]=-sum(diff*F(1,b**(2*k-2)) for k,diff in differences.items())
    assert sum(diff*F(1,b**(2*k)) for k,diff in differences.items())==0
    low,high=F(1),F(1)
    rad=F(0)
    for k,diff in sorted(differences.items()):
        s=b*t(b,k)
        assert 0<s+diff<1
        r0,r1=(s+diff)/s,(1-s-diff)/(1-s)
        low*=min(r0,r1)
        high*=max(r0,r1)
        rad+=abs(diff)/s
        assert 1-eps<=low<=1<=high<=1+eps and rad<2*delta
    return differences

def barrier(b,n,eps):
    # Find an exact finite violation of the isolation inequality for
    # the infinite law. None of the neighbours can see the first pair.
    Q=b*b
    H=1
    while Q**(H+1)<=b*n+1 or 2*b*n>=Q**H*(Q-1):
        H+=1
    for m in range(2,60):
        k=m*m
        if 2*m-1<=H:
            continue
        around=[l for l in range(k-H,k+H+1) if l!=k]
        assert all(l>1 and isqrt(l)**2!=l for l in around)
        bound=b*n*n*sum((b+1)*t(b,l) for l in around)
        cost=n*eps*b*t(b,k)/(8*k)
        if cost>bound:
            return H,m
    raise AssertionError((b,n))

def main():
    total=Counter()
    controls=0
    for b in range(2,23):
        for n in range(b+1,2*b+2):
            for k in (1,2,3,4,9,15,16,25,64):
                block(b,n,t(b,k))
                total['pair marginals']+=1
        for n in range(1,10*b+40):
            a=sizes(b,n)
            assert bool(a)==(n>=b+1)
            if a:
                assert sum(a)==n and min(a)>=b+1 and max(a)<=2*b+1
            total['orders by concatenation']+=1
        for eps in (F(1,2),F(1,100),F(1,10**8)):
            for last in (2,3,5,10,15):
                changes(b,eps,last)
                total['mean and density bounds']+=1
            for n in [*range(1,51),100,10**3,10**6,10**10]:
                barrier(b,n,eps)
                total['isolated pair obstructions']+=1
        try:
            block(b,b,t(b,1))
        except AssertionError:
            controls+=1
        else:
            raise AssertionError('Negative control accepted')
    assert controls==21
    for name,n in total.items():
        print(name,n)
    print('rejected controls',controls)
    print('PASS')
if __name__=='__main__':
    main()

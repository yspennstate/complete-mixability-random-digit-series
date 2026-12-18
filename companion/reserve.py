"""Independent check of the two-column construction with a reserved group."""
from fractions import Fraction as Q
from math import comb
from collections import Counter
from itertools import permutations, combinations
from json import dumps

def test(b,m):
    n=b*(m-1)-1
    assert n%m==1 and n>(b-1)*(m-1)>=n-m
    a=[0]
    while True:
        t=(1+b*a[-1])%m
        if t in a:break
        a.append(t)
    # Include the transition back into the cycle.
    returns=set()
    for x,y in zip(a,a[1:]+[t]):
        if x!=1:assert b*((-x)%m)+x<=n
        if y!=1:continue
        P=b*((-x)%m)
        assert P in (0,b*m//2)
        if P:assert m>=6 and x*2==m and P>=b
        assert P+x<=n and (n-P-1)%m==0
        q=(n-P-1)//m
        J=n-max(P,b)
        R=Q(J-1,m)
        assert q+1<=b and J-1>=b
        if not P:assert q>=Q(b,m)
        # Conditional on the next label, average the current second letter.
        assert Q(b,m)+(m-2)*Q(b*(m-1),m*(m-2))==b
        assert Q(b,m)<=b-1 and Q(b*(m-1),m*(m-2))<=b
        assert J*R/b>=Q(J,m)>R
        assert (1+b)%m==m-1 and (1+b*(m-1))%m==3
        assert b+3<=n
        returns.add(P>0)
    return len(returns),int(True in returns)

def small():
    # Full conditional law of the reserved pair for (b,m,n)=(3,5,11).
    # Average marginals over uniform placements without listing row orders.
    m=5;b=3
    totals=Counter()
    agrees=[];pair=Counter()
    for B in range(5):
        for A in range(5):
            if A==B:continue
            other=set(range(5))-{A,B}
            k=[2+(i==A) for i in range(5)]
            g=[3*(i!=A)-(i==B) for i in range(5)]
            for U in combinations(range(5),3):
                for V in combinations(sorted(other|{B}),3):
                    pr=Q(1,4*10)*(Q(1,5) if B in V else Q(2,5))
                    totals[A,B]+=pr
                    for i in U:
                        for j in V:pair[B,i,j]+=pr/9
                    x=[p-(i in U) for i,p in enumerate(k)]
                    y=[p-(i in V) for i,p in enumerate(g)]
                    assert sum(x)==sum(y)==8
                    agrees.append((pr/5,Q(sum(r*s for r,s in zip(x,y)),8),
                                   sum(min(r,s) for r,s in zip(x,y))))
    assert len(pair)==125 and set(pair.values())=={Q(1,25)}
    assert len(totals)==20 and set(totals.values())=={Q(1,4)}
    low=sum(p*x for p,x,y in agrees);high=sum(p*y for p,x,y in agrees)
    target=Q(8,5)
    assert low<target<=high
    z=(target-low)/(high-low)
    assert low*(1-z)+high*z==target
    return dict(cases=len(agrees),conditional_words=len(pair),independent=str(low),
                maximal=str(high),target=str(target),probability=str(z))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    hits=[test(b,m) for b in range(2,1201) for m in range(4,b+3) if (b+2)%m==0]
    print(dumps(dict(pairs=len(hits),incoming=sum(i[1] for i in hits),example=small()),indent=2))

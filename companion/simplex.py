"""Exact checks for uniform simplexes. Standard library, no random inputs."""
import json
from fractions import Fraction as F
from itertools import permutations,product

def orbit(b,m,n):
    t=0;out=[]
    while t not in out:
        out.append(t)
        t=(n+b*t)%m
    out.append(t)
    return out

def scalar(b,m,n):
    # The same exact criterion as for the projection with p=1/m.
    # Only used on the two-digit grid.
    l,r=divmod(n,m)
    if r==0:return True
    h=m-r
    return n>=b*h and n*(m-1)>=b*r and (m-1)*n>=(b+1)*h*r

def bracket(b,m,n):
    t=n%m
    if not t:return True
    return n>=max(m,b+1,b*(m-t))

def table(b,m,n):
    # Sum over a common uniform permutation of the labels, and
    # uniform placement of a pair of labels into a fixed row.
    s=F(n,m)
    l=n//m+1
    t=n%m
    A=[l]*t+[l-1]*(m-t)
    B=[int((b+1)*s)-b*k for k in A]
    assert sum(A)==sum(B)==n and min(A+B)>=0
    # High-match table. Complete using disjoint surplus and deficit lists.
    H=[[0]*m for i in range(m)]
    a=[];bcol=[]
    for i,(x,y) in enumerate(zip(A,B)):
        H[i][i]=min(x,y)
        a.extend([i]*(x-y))
        bcol.extend([i]*(y-x))
    assert len(a)==len(bcol)
    for i,j in zip(a,bcol):H[i][j]+=1
    # Independent placement table has entries A[i]*B[j]/n.
    assert [sum(row) for row in H]==A and [sum(row) for row in zip(*H)]==B
    high=sum(H[i][i] for i in range(m))
    low=sum(F(x*y,n) for x,y in zip(A,B))
    assert low<s<=high
    c=(s-low)/(high-low)
    assert 0<c<=1
    V=[[c*H[i][j]+(1-c)*F(A[i]*B[j],n) for j in range(m)] for i in range(m)]
    ids=range(m)
    # Count using integer numerators at a common denominator to save time.
    den=n*c.denominator
    U=[[int(x*den) for x in row] for row in V]
    assert all(F(U[i][j],den)==V[i][j] for i,j in product(ids,repeat=2))
    C=[[0]*m for i in ids]
    total=0
    for w in permutations(ids):
        total+=1
        for i,j in product(ids,repeat=2):
            C[w[i]][w[j]]+=U[i][j]
    assert all(u*m*m==total*n*den for row in C for u in row)
    return total

def propagate(b,m,n,ts):
    # Construct one canonical realization for the individual residue edges.
    # Look at the sets of independent choices to which each row is exposed.
    last=0;prev=set();weight=[0]*m;a=0
    labels=list(range(m))
    for t in ts[1:]:
        g=(m-last)%m
        L=set(i for i in range(n) if i not in prev)
        assert len(L)>=b*g
        L=set(sorted(L)[:b*g])
        R=set([i for i in range(n) if i not in L][:t])
        assert L.isdisjoint(prev) and L.isdisjoint(R) and len(R)==t
        ordinary=n-len(L)-len(R)
        assert ordinary>=0 and ordinary%m==0
        A=labels[:t]
        B=labels[last:]*b if last else []
        C=labels*(ordinary//m)
        assert len(A+B+C)==n
        now=[m*int(i<t)-t for i in labels]
        for i in labels:
            count=int(i<t)+(b*int(i>=last) if last else 0)+ordinary//m
            assert m*count-n==now[i]-b*weight[i]
        weight=now
        prev=R;last=t;a+=1
    return a

def main():
    sizes=stages=common=pair_cases=prime=perms=tables=earlier=proved=hits=unsettled=0
    for b in range(2,21):
        for m in range(2,22):
            for t in range(m):
                ts=orbit(b,m,t)
                H=max((m-r)%m for r in ts)
                border=0
                for n in range(t if t else m, b*m+m+1, m):
                    if n<2:continue
                    sizes+=1
                    assert orbit(b,m,n)==ts
                    req=n>(b-1)*H
                    suff=n>=(b-1)*H+m
                    if n>=b*(m-1)+1:assert suff
                    if req and not suff:border+=1
                    if suff:
                        stages+=propagate(b,m,n,ts)
                        proved+=1
                    if b*n%m==0:
                        assert req==suff
                        prime+=1
                    if (b+1)*n%m==0:
                        pair_cases+=1
                        x=scalar(b,m,n)
                        assert x==bracket(b,m,n)
                        if (b+1)%m==0:
                            earlier+=1
                            assert x==(t==0 or n>=b*(m-t) and n!=b)
                        if suff:assert x
                        if x:assert req
                        if x and t and m<=6 and n<=50:
                            perms+=table(b,m,n);tables+=1
                        if x and t and (b+1)%m:common+=1
                    if req and not suff and (b+1)*n%m and n>=max(m,b+1):unsettled+=1
                assert border<=1
                hits+=int(border>0)
    print(json.dumps(dict(orders=sizes,disjoint_orders=proved,checked_transitions=stages,
        first_grid=prime,pair_grid=pair_cases,earlier_special_case=earlier,
        nonzero_new_pair_residues=common,pair_tables=tables,
        simultaneous_label_permutations=perms,border_residues=hits,unclassified_by_these_tests=unsettled),indent=2))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Need assertions')
    main()

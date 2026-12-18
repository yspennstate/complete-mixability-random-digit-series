"""Exact tests of the denominator-(b+1) criterion. No numerical tolerances.
Run in ordinary Python 3.10 or later with assertions enabled.
"""
import json
from fractions import Fraction as F
from itertools import combinations
from math import comb

def predicate(b,n,a):
    q=b+1
    d=(-a)%q
    if not d:return True
    l=(a+d)//q
    return 0<=l-d<=n-b and a*(q*n-a)>=n*d*(q-d)*q

def feasible(b,n,a):
    # Units are rational, with the common input denominator q=b+1.
    # Tail support alone gives the list of possible first two column sizes.
    # Compute possible overlaps by finding extreme representations of
    # (a/q,a/q) as a convex combination in the plane.
    q=b+1
    states=[]
    for i in range(n+1):
        for j in range(n+1):
            rem=b*b*a-(b-1)*(b*i+j)*q
            if 0<rem<q*n:states.append((q*i-a,q*j-a,max(0,i+j-n),min(i,j)))
    low=high=False
    for h,p in enumerate(states):
        x,y,L,U=p
        if not (x or y):
            low|=L*n*q*q<=a*a
            high|=U*n*q*q>=a*a
        for k in range(h):
            u,v,R,S=states[k]
            f=x*v-y*u
            if f==0 and x*u+y*v<0:
                i,j=abs(u)+abs(v),abs(x)+abs(y)
                low|=(i*L+j*R)*n*q*q<=(i+j)*a*a
                high|=(i*U+j*S)*n*q*q>=(i+j)*a*a
            for t in range(k):
                g,z,H,J=states[t]
                i=u*z-v*g
                j=g*y-z*x
                if min(i,j,f)>0 or max(i,j,f)<0:
                    I,Y,V=abs(i),abs(j),abs(f)
                    low|=(I*L+Y*R+V*H)*n*q*q<=(I+Y+V)*a*a
                    high|=(I*U+Y*S+V*J)*n*q*q>=(I+Y+V)*a*a
        if low and high:return True
    return False

def enumerate_words(b,n,a):
    p=F(a,(b+1)*n)
    d=(-a)%(b+1);l=(a+d)//(b+1);r=l-d;delta=F(d,b+1)
    z=n*p*p
    base=z-b*delta*(1-delta)/n
    edge=n*p-d*(1-delta)
    lam=(z-base)/(edge-base)
    assert 0<=lam<=1
    count=0
    table=[[F(0)]*4 for _ in range(n)]
    for i,j,f in ((l,r,1-delta),(l-1,b+r,delta)):
        assert b*i+j==a
        unif=f*(1-lam)/(comb(n,i)*comb(n,j))
        nested=f*lam/(comb(n,max(i,j))*comb(max(i,j),min(i,j)))
        sets=[set(t) for t in combinations(range(n),j)]
        for s in combinations(range(n),i):
            A=set(s)
            for B in sets:
                w=unif+nested*int(A<=B or B<=A)
                count+=1
                for k,T in enumerate(table):T[int(k in A)*2+int(k in B)]+=w
    assert all(t==[(1-p)**2,p*(1-p),p*(1-p),p**2] for t in table)
    return count

def main():
    totals=[];labelled=rowchecks=blocks=0;gap=[]
    for b in range(2,16):
        good=bad=extra=variety=0
        for n in range(2,2*b+3):
            for a in range(1,(b+1)*n):
                actual=feasible(b,n,a)
                predicted=predicate(b,n,a)
                assert actual==predicted==predicate(b,n,(b+1)*n-a),(b,n,a,actual,predicted)
                good+=actual;bad+=not actual
                d=(-a)%(b+1)
                if not d:continue
                r=(a+d)//(b+1)-d
                if 0<=r<=n-b and not actual:
                    extra+=1
                    if n>b and min(a,n*(b+1)-a)>=b+1 and len(gap)<8:gap.append([b,n,a])
                if actual:
                    variety+=1
                    if n<=8:
                        blocks+=enumerate_words(b,n,a)
                        labelled+=1;rowchecks+=n
        totals.append([b,good,bad,extra,variety])
        assert good>=variety
    print(json.dumps(dict(programs=sum(g+h for b,g,h,e,v in totals),
         feasible=sum(t[1] for t in totals),support_misses=sum(t[3] for t in totals),
         noninteger_successes=sum(t[4] for t in totals),
         early_examples_b_n_a=gap,labelled_laws=labelled,labelled_rows=rowchecks,
         labelled_arrays=blocks,columns=['base','feasible','infeasible','support_misses','noninteger_successes'],
         by_base=totals),indent=2))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    main()

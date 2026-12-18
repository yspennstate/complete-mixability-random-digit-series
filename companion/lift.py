"""Check the printed small-alphabet classification certificates with integers only.

Run with python3 lift.py. No optimizer or third-party library is required.
A data line consists of a positive weight and all rows of an array.
"""
from collections import Counter
from itertools import permutations, product
from math import factorial
from pathlib import Path
import json

def specifications():
    result=[]
    for m,b0 in ((3,4),(4,5),(5,2),(5,3),(5,6)):
        for t in range(1,m):
            if (b0+1)*t%m==0:continue
            seq=[0]
            while True:
                s=(t+b0*seq[-1])%m
                if not s:break
                assert s not in seq
                seq.append(s)
            H=max(-a%m for a in seq)
            b=b0
            n=t+(((b-1)*H-t)//m+1)*m
            while n<m or n<=b:
                assert (b,m,n)==(2,5,4)
                b+=m
                n+=m*H
            assert (b-1)*H<n<=(b-1)*H+m and n%m==t
            result.append((m,b,t,n,H,seq+[0]))
    return result

def parse():
    cases={}
    for raw in Path(__file__).with_name('arrays.txt').read_text(encoding='ascii').splitlines():
        if not raw or raw.startswith('#'):continue
        first,*data=raw.split()
        if first=='case':
            key=tuple(map(int,data))
            assert len(key)==4 and key not in cases
            cases[key]=[]
        else:
            assert int(first)>0
            cases[key].append((int(first),data))
    return cases

def check(data,m,b,t,n,H,seq,inc):
    L=len(seq)-1
    rows=m*H if inc else n
    S=sum(a for a,_ in data)
    assert S>0
    hist=Counter()
    goal=[]
    for j in range(L):
        u,v=seq[j:j+2]
        assert (n+b*u-v)%m==0
        ref=[(n+b*u-v)//m+(i<v)-b*(i<u) for i in range(m)]
        step=[H+u-m*(i<u) for i in range(m)]
        assert min(ref)>=0 and min(step)>=0
        assert sum(ref)==n and sum(step)==m*H
        for k in (0,1,2,13):
            B=b+k*m
            N=n+k*m*H
            assert (N+B*u)%m==v
            assert [x+k*y for x,y in zip(ref,step)]==[(N+B*u-v)//m+(i<v)-B*(i<u) for i in range(m)]
        goal.append(step if inc else ref)
    for wt,arr in data:
        assert len(arr)==rows and all(len(word)==L and word.isascii() and word.isdigit() for word in arr)
        for j in range(L):
            col=[word[j] for word in arr]
            assert [col.count(str(i)) for i in range(m)]==goal[j]
        for word in arr:
            hist[tuple(map(int,word))]+=wt
    # Use every relabelling. Every row is uniform after a common random
    # permutation of rows, so checking its word amounts to this histogram.
    full=Counter()
    for perm in permutations(range(m)):
        for w,count in hist.items():
            full[tuple(perm[x] for x in w)]+=count
    assert len(full)==m**L
    assert all(full[w]*m**L==factorial(m)*rows*S for w in product(range(m),repeat=L))
    return (len(data),rows*len(data),m**L)

def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    cases=parse()
    totals=[0,0,0]
    details=[]
    for m,b,t,n,H,seq in specifications():
        runs=[]
        for inc in (0,1):
            cert=cases.pop((m,b,t,inc))
            result=check(cert,m,b,t,n,H,seq,inc)
            totals=[x+y for x,y in zip(totals,result)]
            runs.append(result[0])
        details.append(dict(m=m,b=b,t=t,n=n,H=H,period=len(seq)-1,arrays=runs))
    assert not cases and len(details)==16
    print(json.dumps(dict(status='pass',seeds=len(details),systems=2*len(details),arrays=totals[0],
                          rows=totals[1],word_checks=totals[2],seeds_checked=details),indent=2))

if __name__=='__main__':main()

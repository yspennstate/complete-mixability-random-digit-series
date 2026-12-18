"""Cross-check every case distinction in the small-alphabet theorem."""
from collections import Counter
import json, sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import lift

def first(a,m,t):
    return a+(t-a)%m
def run(limit=1600):
    seeds=lift.specifications()
    seen=Counter()
    for m in range(2,6):
        for b in range(2,limit+1):
            for t in range(1,m):
                # Form prefix expectations directly, enough for a full orbit.
                seq=[(t*(b**j-1)//(b-1))%m for j in range(1,2*m+1)]
                H=max((-u)%m for u in seq)
                raw=(b-1)*H+1
                n=first(max(raw,b+1,m),m,t)
                assert n%m==t and n-m<max(raw,b+1,m)
                if b*t%m==0:
                    assert n>=(b-1)*H+m
                    reason='one residue'
                elif (b+1)*t%m==0:
                    assert n>=b*(m-t) and n>b and n>=m
                    reason='two columns'
                elif n>=(b-1)*H+m:
                    reason='general bound'
                elif m==4 and b%4==2:
                    assert t==1 and n==3*b-1
                    reason='reserved rows'
                else:
                    ok=[r for r in seeds if r[0]==m and r[2]==t and r[1]<=b and (b-r[1])%m==0]
                    assert len(ok)==1,(m,b,t,n)
                    _,base,_,n0,h,orbit=ok[0]
                    k=(b-base)//m
                    assert n==n0+k*m*H and h==H and seq[:len(orbit)-1]==orbit[1:]
                    reason='arrays'
                seen[reason]+=1
    return dict(largest_base=limit,residues=sum(seen.values()),by_proof=dict(sorted(seen.items())))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    print(json.dumps(run(),indent=2))

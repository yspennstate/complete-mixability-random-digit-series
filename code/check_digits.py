import random
from fractions import Fraction as F
def column_coupling(b,p,n,cols,rng):
    # Dependent rounding followed by a final coin and a correction
    targets=[p]*n; Dprev=0; K=[]; rows=[[] for _ in range(n)]
    for j in range(cols):
        x=targets[:]
        while True:
            fr=[i for i in range(n) if 1e-12<x[i]<1-1e-12]
            if len(fr)<=1: break
            a,c=fr[0],fr[1]
            up=min(1-x[a],x[c]); dn=min(x[a],1-x[c])  # move a up/c down, or a down/c up
            if rng.random()< dn/(up+dn): x[a]+=up; x[c]-=up
            else: x[a]-=dn; x[c]+=dn
        coin=None; bits=[]
        for i in range(n):
            if 1e-12<x[i]<1-1e-12: coin=i; bits.append(1 if rng.random()<x[i] else 0)
            else: bits.append(int(round(x[i])))
        t=sum(targets); D=sum(bits)-t
        Z=[0 if i==coin else D/(n-1) for i in range(n)]
        if coin is None: Z=[0]*n
        targets=[p-b*z for z in Z]
        assert all(-1e-9<=q<=1+1e-9 for q in targets), ('infeasible',j,targets)
        for i in range(n): rows[i].append(bits[i])
        K.append(sum(bits))
    s=sum((b-1)*F(1,b**(j+1))*K[j] for j in range(cols))
    return rows, float(s), float(n*F(p).limit_denominator(1000)*(1-F(1,b**cols)))
rng=random.Random(7); fails=0
for (b,p,n) in [(3,0.5,5),(3,0.5,4),(5,0.5,7),(4,0.3,15),(3,0.25,13)]:
    T=12000; first=[0]*4; pair=[0]*4; err=0
    for _ in range(T):
        rows,s,target=column_coupling(b,p,n,12,rng)
        err=max(err,abs(s-target))
        r=rows[0]; pair[2*r[0]+r[1]]+=1
    exp=[(1-p)**2,(1-p)*p,p*(1-p),p*p]
    dev=max(abs(pair[k]/T-exp[k]) for k in range(4))
    ok= err<= (b-1)*b**-12*1.0001 and dev<4*(0.25/T)**0.5
    fails+= not ok
    print(f"b={b} p={p} n={n}: max|sum-truncated mean|={err:.2e} (bound b^-12*(b-1)~{(b-1)*b**-12:.1e}) row-pair dev={dev:.4f} cells={[round(q/T,4) for q in pair]} exp={[round(e,4) for e in exp]} {'OK' if ok else 'FAIL'}")
# control: n below the criterion must hit an infeasible target (b=5,p=.5,n=5: n=b odd -> criterion fails)
try:
    column_coupling(5,0.5,5,12,random.Random(1)); print("control n=b=5: no infeasibility seen (FAIL of control)"); fails+=1
except AssertionError: print("control n=b=5: infeasible target as expected (control OK)")
# Simplex arithmetic: counts, constant block totals, max/min match conditions
def check_simplex(m,b,n):
    k,r=divmod(n,m)
    if r==0: return True
    h=m-r
    if n<b*h or n==b: return False
    a=[k+1]*r+[k]*h; c=[F(n*(b+1),m)-b*x for x in a]
    assert all(x.denominator==1 and x>=0 for x in c) and sum(c)==n
    assert len({b*a[i]+c[i] for i in range(m)})==1
    M=sum(min(a[i],c[i]) for i in range(m)); assert M==n-F((b+1)*r*h,m) and M>=F(n,m)
    assert all(a[i]+c[i]-n<=n//m for i in range(m))
    return True
bad=0
for m in range(2,7):
    for b in range(2,40):
        if (b+1)%m: continue
        for n in range(1,4*b+10):
            k,r=divmod(n,m); h=m-r
            claim = r==0 or (n>=b*h and n!=b)
            # necessity test from the first column: some count >= k+1 forces (b-1)(k+1)<=b n/m
            if r and (b-1)*(k+1)*m> b*n and claim: bad+=1
            if claim: check_simplex(m,b,n)
print("Simplex arithmetic over m<=6, b<40:", "OK" if bad==0 else f"{bad} BAD")
print("sierpinski m=3 b=2:",[n for n in range(1,12) if (n%3==0 or (n>=2*(3-n%3) and n!=2))])
print("m=3 b=5 residues:",{r:min(n for n in range(1,40) if n%3==r and n>=5*(3-r) and n!=5) for r in (1,2)})
print("FAILS",fails+bad)
if fails or bad: raise SystemExit(1)

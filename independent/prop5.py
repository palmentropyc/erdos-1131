# Referee's own check of Proposition 5 (written from PROOF.md + JSON data only). Exact: Fractions only.
import json,sys,random
from fractions import Fraction as F
if not __debug__: sys.exit("run without -O: the checks are assert statements")
n=int(sys.argv[1]); C=json.load(open(sys.argv[2])); assert C["n"]==n
U=F(C["U"]); B=C["bits"]; r=[F(s) for s in C["r"]]   # r_2..r_h
h=(n+1)//2; assert len(r)==h-1 and r[-1]==1 and all(a<b for a,b in zip(r,r[1:])) and all(a<0 for a in r[:-1])
d=n-2
# N: x_k<=r_k, x_{n+1-k}>=-r_k (k=2..h). index i=k-2 in 0..d-1
Nhi=[F(1)]*d; Nlo=[F(-1)]*d
for k in range(2,h+1):
    Nhi[k-2]=min(Nhi[k-2],r[k-2]); Nlo[n+1-k-2]=max(Nlo[n+1-k-2],-r[k-2])
# Legendre monomial coeffs
P=[[F(1)],[F(0),F(1)]]
for m in range(1,n-1):
    a=[F(0)]+[F(2*m+1,m+1)*c for c in P[m]]
    for i,c in enumerate(P[m-1]): a[i]-=F(m,m+1)*c
    P.append(a)
def ev(p,t):
    s=F(0)
    for c in reversed(p): s=s*t+c
    return s
def taylor(p,m):
    p=list(p); N=len(p)
    for i in range(N-1):
        for j in range(N-2,i-1,-1): p[j]+=m*p[j+1]
    return p
def rnd_up(x,b=60): return F(-((-x.numerator*2**b)//x.denominator),2**b)
def ub(p,lo,hi,tol):
    """rigorous upper bound of max p on [lo,hi], adaptive Taylor form; exact rationals rounded up"""
    best=max(ev(p,lo),ev(p,hi)); out=best; st=[(lo,hi)]
    if lo==hi: return best
    cnt=0
    while st:
        a,b=st.pop(); m=(a+b)/2; rho=(b-a)/2; q=taylor(p,m); cnt+=1
        best=max(best,q[0])
        # |u|<=rho : q0+q1u+q2u^2+R
        R=sum(abs(c)*rho**j for j,c in enumerate(q) if j>=3)
        cand=[q[0]+q[1]*rho+q[2]*rho**2,q[0]-q[1]*rho+q[2]*rho**2]
        if q[2]<0 and abs(q[1])<=2*(-q[2])*rho: cand.append(q[0]-q[1]**2/(4*q[2]))
        v=max(cand)+R
        if v<=best+tol: out=max(out,v)
        else: st+=[(a,m),(m,b)]
        assert cnt<20000
    return rnd_up(out)
stats={}; worst=None
def leaf(node,lo,hi):
    global worst
    lo=list(lo);hi=list(hi)
    for i in range(1,d): lo[i]=max(lo[i],lo[i-1])
    for i in range(d-2,-1,-1): hi[i]=min(hi[i],hi[i+1])
    empty=any(a>b for a,b in zip(lo,hi))
    if isinstance(node,str):
        stats[node]=stats.get(node,0)+1
        if empty: return
        # must be inside N whatever the label is
        assert all(b<=c for b,c in zip(hi,Nhi)) and all(a>=c for a,c in zip(lo,Nlo)),("leaf not in N",node,lo,hi)
        return
    stats["Z"]=stats.get("Z",0)+1
    if empty: stats["Zempty"]=stats.get("Zempty",0)+1; return
    Z=node["Z"]; assert len(Z)==n and all(len(Z[i])==n-i for i in range(n)) and all(type(v) is int for row in Z for v in row)
    z=[[F(Z[min(i,j)][abs(i-j)],2**B) for j in range(n)] for i in range(n)]
    tau=sum(z[i][i]*F(2,2*i+1) for i in range(n))
    H=[F(0)]*(2*n-1)
    for j in range(n):
        f=[F(0)]*n
        for i in range(n):
            for e,c in enumerate(P[i]): f[e]+=z[i][j]*c
        for a in range(n):
            for b in range(n): H[a+b]+=F(2,2*j+1)*f[a]*f[b]
    tot=ev(H,F(-1))+ev(H,F(1)); base=tot
    ms=[ub(H,a,b,F(1,10**9)) for a,b in zip(lo,hi)]
    tot+=sum(ms); bound=tau*tau/tot
    assert bound>U,("kernel fails",float(bound),float(U))
    mg=float(bound-U); worst=mg if worst is None else min(worst,mg)
def walk(node,lo,hi):
    if isinstance(node,dict) and "k" in node:
        assert set(node)=={"k","m","L","R"}
        k=node["k"]; m=F(node["m"]); assert type(k) is int and 0<=k<d
        h2=list(hi); h2[k]=min(h2[k],m); walk(node["L"],lo,h2)
        l2=list(lo); l2[k]=max(l2[k],m); walk(node["R"],l2,hi)
    else: leaf(node,lo,hi)
walk(C["tree"],[F(-1)]*d,[F(1)]*d)
print("n",n,"OK Prop5. leaves",stats,"min(bound-U)",worst,"U",float(U))

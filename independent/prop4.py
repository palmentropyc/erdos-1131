# Referee's own rigorous check of Proposition 4. Own integer interval arithmetic (outward rounding at 2^-PREC). No mpmath iv.
import json,sys
from fractions import Fraction as F
import mpmath as mp          # only to get a non-rigorous starting point
if not __debug__: sys.exit("run without -O: the checks are assert statements")
PREC=400; ONE=1<<PREC
def fdiv(a,b): return a//b
def cdiv(a,b): return -((-a)//b)
class I:
    __slots__=("a","b")
    def __init__(s,a,b): s.a=a; s.b=b; assert a<=b
    def __add__(s,o): o=c(o); return I(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return I(-s.b,-s.a)
    def __sub__(s,o): o=c(o); return I(s.a-o.b,s.b-o.a)
    def __rsub__(s,o): return c(o)-s
    def __mul__(s,o):
        o=c(o); p=(s.a*o.a,s.a*o.b,s.b*o.a,s.b*o.b); return I(min(p)>>PREC,-((-max(p))>>PREC))
    __rmul__=__mul__
    def inv(s):
        assert s.a>0 or s.b<0; return I(fdiv(ONE*ONE,s.b),cdiv(ONE*ONE,s.a))
    def __truediv__(s,o): return s*c(o).inv()
    def __rtruediv__(s,o): return c(o)*s.inv()
    def mag(s): return max(abs(s.a),abs(s.b))
def c(x):
    if isinstance(x,I): return x
    x=F(x); return I(fdiv(x.numerator*ONE,x.denominator),cdiv(x.numerator*ONE,x.denominator))
class D:   # interval value + interval gradient (forward AD)
    __slots__=("v","g")
    def __init__(s,v,g): s.v=v; s.g=g
    def __add__(s,o):
        if not isinstance(o,D): return D(s.v+o,s.g)
        return D(s.v+o.v,[x+y for x,y in zip(s.g,o.g)])
    __radd__=__add__
    def __neg__(s): return D(-s.v,[-x for x in s.g])
    def __sub__(s,o): return s+(-o)
    def __rsub__(s,o): return (-s)+o
    def __mul__(s,o):
        if not isinstance(o,D): return D(s.v*o,[x*o for x in s.g])
        return D(s.v*o.v,[x*o.v+y*s.v for x,y in zip(s.g,o.g)])
    __rmul__=__mul__
    def inv(s): w=s.v.inv() if isinstance(s.v,I) else 1/s.v; return D(w,[-(x*w*w) for x in s.g])
def inv(x): return x.inv() if isinstance(x,(I,D)) else 1/x
def funds(x,one):
    n=len(x); L=[]
    for k in range(n):
        p=[one]; den=one
        for i in range(n):
            if i!=k:
                q=[one*0]+p
                for e,cc in enumerate(p): q[e]=q[e]-cc*x[i]
                p=q; den=den*(x[k]-x[i])
        w=inv(den); L.append([cc*w for cc in p])
    return L
def ev(p,t):
    s=p[-1]
    for cc in reversed(p[:-1]): s=s*t+cc
    return s
def der(p): return [cc*e for e,cc in enumerate(p)][1:]
def ip(p,q):
    s=None
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            if (i+j)%2==0:
                t=a*b*F(2,i+j+1); s=t if s is None else s+t
    return s
def gradk(x,L,k):     # dI/dx_k = -2 sum_j l_j'(x_k) <l_j,l_k>   (Lemma 3(ii), re-derived)
    s=None
    for j in range(len(x)):
        t=ev(der(L[j]),x[k])*ip(L[j],L[k]); s=t if s is None else s+t
    return s*(-2)
n=int(sys.argv[1]); C=json.load(open(sys.argv[2])); U=F(C["U"]); r=[F(t) for t in C["r"]]; h=(n+1)//2; m=(n-2)//2
# non-rigorous approximation by mp Newton starting from file hints
mp.mp.dps=110
def full(a):  # a = negative interior nodes x_2..x_{m+1}
    mid=[a[0]*0] if n%2 else []
    return a,mid
def sysx(a,one):
    A=[one*(-1)]+list(a); mid=[one*0] if n%2 else []
    return A+mid+[-t for t in reversed(a)]+[one]
class M(mp.mpf): pass
def gmp(a):
    x=sysx(a,mp.mpf(1)); conv=lambda q: mp.mpf(q.numerator)/q.denominator
    L=funds(x,mp.mpf(1)); out=[]
    for k in range(1,m+1):
        s=mp.mpf(0)
        for j in range(n):
            ipj=mp.mpf(0)
            for i1,u in enumerate(L[j]):
                for i2,v in enumerate(L[k]):
                    if (i1+i2)%2==0: ipj+=u*v*2/(i1+i2+1)
            s+=ev(der(L[j]),x[k])*ipj
        out.append(-2*s)
    return out
a=[mp.mpf(t) for t in C["x"][1:m+1]]
for it in range(9):
    g=gmp(a); J=mp.matrix(m,m); e=mp.mpf(10)**-40
    for j in range(m):
        b=list(a); b[j]+=e; b2=list(a); b2[j]-=e; g1=gmp(b); g2=gmp(b2)
        for i in range(m): J[i,j]=(g1[i]-g2[i])/(2*e)
    dlt=mp.lu_solve(J,-mp.matrix(g)); a=[u+v for u,v in zip(a,dlt)]
def toF(x,b=330): return F(int(mp.nint(x*mp.mpf(2)**b)),2**b)
c0=[toF(t) for t in a]; Y=[[toF(v,200) for v in row] for row in (J**-1).tolist()]
# Krawczyk with own arithmetic: radius 2^-240 -> about 1e-72
def G(vals,jac):
    one=c(1)
    if jac:
        zero=[c(0)]*m
        A=[D(v,[c(1) if i==j else c(0) for j in range(m)]) for i,v in enumerate(vals)]; oneD=D(one,zero); x=sysx(A,oneD)
        L=funds(x,oneD); return [gradk(x,L,k) for k in range(1,m+1)]
    x=sysx(vals,one); L=funds(x,one); return [gradk(x,L,k) for k in range(1,m+1)]
rho=F(1,2**60); X=[I(c(t).a-c(rho).b,c(t).b+c(rho).b) for t in c0]
def kraw(X):
    X=[I(min(u.a,c(t).a),max(u.b,c(t).b)) for u,t in zip(X,c0)]   # hull with the centre, so the mean-value form is valid
    g=G([c(t) for t in c0],False); dg=G(X,True); K=[]
    for i in range(m):
        s=c(c0[i])
        for j in range(m): s=s-c(Y[i][j])*g[j]
        for l in range(m):
            e=c(1 if i==l else 0)
            for j in range(m): e=e-c(Y[i][j])*dg[j].g[l]
            s=s+e*(X[l]-c(c0[l]))
        K.append(s)
    return K
K=kraw(X); assert all(k.a>u.a and k.b<u.b for k,u in zip(K,X)),"Krawczyk"
for _ in range(4): X=[I(max(k.a,u.a),min(k.b,u.b)) for k,u in zip(kraw(X),X)]
wid=max(u.b-u.a for u in X)/ONE
xs=sysx(X,c(1)); L=funds(xs,c(1)); Istar=None
for k in range(n):
    t=ip(L[k],L[k]); Istar=t if Istar is None else Istar+t
assert Istar.b<c(U).a,"U"
# H*(t)=sum_{j,l} l_j(t) l_l(t) <l_j,l_l>
H=[c(0)]*(2*n-1)
for j in range(n):
    for l in range(n):
        w=ip(L[j],L[l])
        for e1,u in enumerate(L[j]):
            for e2,v in enumerate(L[l]): H[e1+e2]=H[e1+e2]+u*v*w
def divlin(p,x):  # exact quotient by (t-x) (remainder zero in exact arithmetic)
    q=[None]*(len(p)-1); s=p[-1]
    for i in range(len(p)-2,-1,-1): q[i]=s; s=s*x+p[i]
    assert s.a<=0<=s.b and s.mag()<ONE>>60; return q
def taylor(p,mid):
    p=list(p); N=len(p)
    for i in range(N-1):
        for j in range(N-2,i-1,-1): p[j]=p[j]+p[j+1]*mid
    return p
def positive(p,lo,hi):
    st=[(lo,hi)]; low=None; cnt=0
    while st:
        a,b=st.pop(); mid=(a+b)/2; rh=(b-a)/2; q=taylor(p,c(mid)); cnt+=1
        R=c(0)
        for e,cc in enumerate(q):
            if e: R=R+I(0,cc.mag())*c(rh**e)
        v=q[0].a-R.b
        if v>0: low=v if low is None else min(low,v)
        else:
            assert q[0].b>0,"NEGATIVE"; assert cnt<5000; st+=[(a,mid),(mid,b)]
    return low/ONE,cnt
res=[]
for k in range(2,h+1):
    xk=xs[k-1]; Hk=ev(H,xk); Dk=[-u for u in H]; Dk[0]=Dk[0]+Hk
    q=divlin(divlin(Dk,xk),xk)
    if k==h and n%2==0: xm=xs[n-k]; q=divlin(divlin(q,xm),xm)
    lowq,cnt=positive(q,F(-1),r[k-2]); inside=xk.b<c(r[k-2]).a
    assert inside,"x*_k<r_k"
    res.append((k,round(lowq,6),cnt))
dd=lambda v: mp.nstr(mp.mpf(v)/mp.mpf(ONE),22)
print("n",n,"OK Prop4 rigorous. width %.1e"%wid,"nodes",[dd(-u.b) for u in reversed(X)],"I* in",dd(Istar.a),dd(Istar.b),"U-I*=%.2e"%(float(U)-Istar.b/ONE),"(k, lower bound of quotient, pieces)",res,"max -H''(x_k) sign via q ok")

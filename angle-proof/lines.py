"""Evaluate a strip from the roots and the boundary functions."""
from sharpfields import *
from labels_verified import quote

def strip(data):
    b=Obj(**data)
    b.n=sum(b.k)
    b.L=getattr(b,'L',b.n)
    b.controls=1+b.floors.count(None)+b.k[::len(b.k)-1].count(0)
    b.z=list(map(atom,b.z))
    b.z[-1]=atom(b.n*R.pi())
    b.v=[(x/b.n).trig()[1] for x in b.z]
    b.v[0],b.v[-1]=atom(1),atom(-1)
    b.roots=[]
    for x in b.z:
        p,q=((b.n*R.pi()/2-x)/(2*b.L)).trig()
        b.roots.append(p/q)
    if b.L==b.n:b.roots[0],b.roots[-1]=atom(1),atom(-1)
    b.X=[]
    b.G=[]
    for n,r in enumerate(b.roots):
        D,H=analytic(b,r)
        b.X.append(b.z[n]+D)
        b.G.append(H)
    D,H=analytic(b,atom(C(0,-1)))
    b.constant=D.imag().exp()*reference().mean
    b.free=[i for i,x in enumerate(b.floors) if x is None]
    b.means=[0]
    sign=1
    for i,z in enumerate(b.charges):
        sign*=(-1)**b.k[i]
        b.means.append(b.means[-1]+z*sign)
    b.parts=poles(b)
    if getattr(b,'central',False):
        b.G=[v+at_root(b,i) for i,v in enumerate(b.G)]
    else:
        b.G=[v+parts(b,lambda j:1/(b.v[i]-b.v[j]),i) for i,v in enumerate(b.G)]
    return b

def poles(b):
    out=[]
    b.reg=[]
    for i,r in enumerate(b.v):
        if i in getattr(b,'central',()):
            b.reg.append(atom(0))
            out.append([])
            continue
        L=[(r-v,k) for j,(v,k) in enumerate(zip(b.v,b.k)) if i!=j]
        c=1/(prod(t**k for t,k in L)*2**b.n)
        a=sum(k/t for t,k in L)
        b.reg.append(c*(1 if b.k[i]==0 else -a if b.k[i]==1 else (a*a+sum(k/(t*t) for t,k in L))/2))
        out.append([] if b.k[i]==0 else [c] if b.k[i]==1 else [-c*a,c])
    return out

def center_sum(b,ratio,i):
    v=b.means[b.central[0]]
    total=atom(0)
    for j,ww in enumerate(b.parts):
        if i==j or not ww:continue
        x=ratio(j)
        total+=sum(c*x**(k+1) for k,c in enumerate(ww))*(b.means[j]-v)
    return total

def at_root(b,i):
    a=center_sum(b,lambda j:1/(b.v[i]-b.v[j]),i)
    return a+b.reg[i]*(b.means[b.central[0]]-b.means[i])

def at_side(b,ratio,i):
    reg=atom(0)
    if b.k[i]==0:
        reg=prod(ratio(j)**k for j,k in enumerate(b.k) if k)/2**b.n
        return center_sum(b,ratio,i)+reg*(b.means[b.central[0]]-b.means[i])
    c=b.parts[i][0]
    for j,k in enumerate(b.k):
        if j==i or not k:continue
        x=ratio(j)
        for r in range(k):
            reg-=c*x
            c*=x*(b.v[i]-b.v[j])
    return center_sum(b,ratio,i)+reg*(b.means[b.central[0]]-b.means[i])

def parts(b,ratio,i):
    total=atom(0)
    for j,ww in enumerate(b.parts):
        if i==j or not ww or b.means[i]==b.means[j]:continue
        x=ratio(j)
        total+=sum(c*x**(k+1) for k,c in enumerate(ww))*(b.means[j]-b.means[i])
    return total

def analytic(b,r):
    A,V=project(b,r)
    Z=sum((t*v for t,v in zip(A,b.cD)),atom(0))
    H=sum((t*v for t,v in zip(A,b.cG)),atom(0))*(1+r**2)
    return Z,H

def project(b,r):
    value=atom(1)
    diff=atom(0)
    A=[]
    V=[]
    if b.L!=b.n:
        A=[atom(1),r]
        V=[atom(0),atom(1)]
    for p in b.poles:
        if b.L!=b.n:
            x=1/(r-p)
            A.append(x)
            V.append(-x*x)
            continue
        d=1/(1-p*r)
        h=(1-p*p).sqrt()*d
        v=(r-p)*d
        term=value*h
        A.append(term)
        V.append(diff*h+term*p*d)
        diff=diff*v+value*h**2
        value=value*v
    z=1+r**2
    tail=[]
    for p in b.aux:
        a=p/(z+p)
        y=-2*r*a*a/p
        A.append(a)
        V.append(y)
        tail.append((r*a,a+r*y))
    return A+[x for x,_ in tail],V+[y for _,y in tail]

def rational(b,r):
    A,V=project(b,r)
    Z=sum((t*v for t,v in zip(A,b.cD)),atom(0))
    Y=sum(t*v for t,v in zip(V,b.cD))*(C(0,-1)/(2*b.L))*(1+r**2)
    H=sum((t*v for t,v in zip(A,b.cG)),atom(0))*(1+r**2)
    return Z,Y,H

@cache
def panels(j):
    return table(j)

def use(price,r):
    z=min(price,key=lambda a:float(abs(r.center()-a[0])/a[1]))
    x=(r-z[0])/z[1]
    if not x.bound()<1:
        raise ArithmeticError("price interval")
    return x,z[2:]

def apply(field,x):
    p=atom(0)
    for c in reversed(field.p.coeffs()):p=p*x+c
    return p.expand(field.e)

def prices(tag,t):
    if not tag:
        c=atom(reference().mean)
        return c,atom(0),c
    x,data=use(panels(abs(tag)),t)
    F,B,Q=[apply(v,x) for v in data[3:6]]
    return F,B if tag>0 else -B,Q

def trace(b,e,lo,hi,tail=False):
    # y parameter on the real axis of the trial strip's end
    step=(hi-lo)/2 if lo!=0 else hi
    y=atom(lo) if tail else (lo+hi)/2+variable()*step if lo!=0 else variable()*hi
    def power(L):
        if not tail:return (-y/L).exp()
        return atom(0).expand((-lo/L).exp())
    q=power(b.n)
    a=power(b.L)
    phase=R.pi()*b.n/(2*b.L)
    r=(2*e*a*phase.sin()-1j*(1-a*a))/(1+2*a*phase.cos()+a*a)
    def reduce(t):return t.remove_x() if lo==0 else t
    z,Y,H=rational(b,r)
    if hasattr(b,'base'):
        import anchor
        a0,b0,c0=anchor.extend(b.base,e,q,power(55),r,reduce)
        z+=1j*a0
        Y+=b0
        H+=c0
    d=z.imag()
    h=1+Y.imag()
    dx=Y.real()
    shift=1-q
    E=1-power(1)*(-d).exp()
    A=atom(1)
    K=atom(1)
    i=0 if e==1 else len(b.z)-1
    closed=b.k[i]==1
    if not closed:K=atom(0)
    denom=[shift**2+2*q*(1-e*v) for v in b.v]
    for j,k in enumerate(b.k):
        if i!=j:
            A*=denom[j]**k
            K+=k*(shift**2 if closed else 1)/denom[j]
    K*=(1+q)/b.n
    G=H+(at_side if getattr(b,'central',False) else parts)(b,lambda j:2*e*q/denom[j],i)
    F,B,Q=quote(b.tags[0 if e==1 else 1],d,y,tail,prices)
    w=reduce(shift)
    a=d.exp()/A
    if closed:
        T0=reduce(reduce(F))*a/(w*w)
        B0=reduce(reduce(B))*a/(w*w)
    else:
        T0=F*a
        B0=B*a
    U0=reduce(Q)*a*h/(w*K)
    S=dx/h
    side=e*((B0+G.real())*h+(T0+G.imag())*dx)
    ip=reduce(G.imag())*K/w if closed else G.imag()*K*shift
    return Obj(**locals())

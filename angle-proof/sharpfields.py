"""Sharp middle lines. Units give log|P| ~ depth."""
from types import SimpleNamespace as Obj
from functools import cache
import cell
import bounds as bd
from bounds import *
from math import factorial

@cache
def reference():
    saved=(bd.X,bd.Y,ctx.prec)
    a,h,d=cell.isolate()
    pi=R.pi()
    X=[ZERO]+[pi*(a+(i-1)*d+(9<=i<=19)*h+(i>=20)*(55-27*d)) for i in range(1,28)]
    gaps=[t-s for s,t in zip(X,X[1:]+[55*pi])]
    m=[1]+[2]*27
    lam=cell.pressures([t/55 for t in X])
    lam[8]=lam[19]=ZERO
    lam[0]=lam[-1]
    assert all(R('.004')<v<R('.25') for i,v in enumerate(lam) if i not in (8,19))
    jump=[v-lam[i-1] for i,v in enumerate(lam)]
    mean=sum(t*v for t,v in zip(gaps,lam))/55
    precision(*saved)
    return Obj(**locals())

@cache
def local(j):
    b=reference()
    U=[t-b.X[j] for t in b.X]
    scale=C(0,55*R.pi()/2+sum(x*m for x,m in zip(U,b.m))/55).exp()
    w=[(C(0,-2)*x/55).exp() for x in U]
    d=[PC([1,C(0),-v]) for v in w]
    numer=PC([])
    denom=PC([1])
    for i,p in enumerate(d):
        numer=numer*p**b.m[i]+2*b.jump[i]*denom*p**(b.m[i]-1)
        denom=denom*p**b.m[i]
    v=PC([c/(i-55) if i!=55 else C(0) for i,c in enumerate(numer.coeffs())])
    h=PC([1,-1])**b.m[j]
    g=(v-PC([v(1)]).left_shift(55))//h
    return Obj(**locals())

def line(j,R0,width,guess):
    f=local(j)
    r=R0+variable()*width
    x=atom(guess)
    for i in range(9):
        a,J,*_=characteristic(f,r,x)
        d=(a*J).real()
        z=(a.imag()/d).exact()
        x=(x+z).exact()
        if i>2 and z.norm()<R("1e-30"):break
    a,J,*_=characteristic(f,r,x)
    d=(a*J).real()
    m=d.inv()
    err=2*(m*a.imag()).bound()
    y=x.expand(err)
    a,J,w,v=characteristic(f,r,y)
    if not (a.real().ball()>0 and (1-m*(a*J).real()).bound()<R(".49")):
        raise ArithmeticError("cut contraction")
    data=[t.p[0]+C(UNIT*t.e,UNIT*t.e) for t in v]
    assert all(z.real>0 for z in data)
    phase=sum(k*(R.pi()/2+u/55+z.arg()) for k,u,z in zip(f.b.m,f.U,data))
    phase-=(1-r.p[0])*widen(y.p[0],y.e)
    assert abs(phase-(55-2*j)*R.pi())<R('.1')
    return values(f,r,y,a.real(),J,w,v)

def characteristic(f,r,x):
    q=1-r
    z=1j*(q*x)/55
    w=r*z.exp()
    if abs(q.p[0])>q.radius():
        div=(1-w)/q
    else:
        d=atom(1)
        for i in range(29,0,-1):d=1+z*d/(i+1)
        mag=z.bound()
        d=d.expand(mag**30*mag.exp()/factorial(31))
        div=1-1j*r*x*d/55
    v=[1-t*w**2 for t in f.w]
    v[f.j]=div*(1+w)
    a=-f.scale*(-1j*q*x).exp()*prod(z**k for z,k in zip(v,f.b.m))
    J=q+2*w**2*sum((1 if i==f.j else q)*f.w[i]*k/t
                     for i,(k,t) in enumerate(zip(f.b.m,v)))/55
    return a,J,w,v

def polynomial(p,z):
    h=atom(0)
    for c in reversed(p.coeffs()): h=h*z+c
    return h

def values(f,r,x,a,J,w,v):
    b=f.b
    p=J.imag()/J.real()
    t=(J.real()**2+J.imag()**2)/J.real()
    U=atom(b.mean)-sum(v[i].log().imag()*b.jump[i] for i in range(28))
    prod1=prod(z**k for i,(z,k) in enumerate(zip(v,b.m)) if i!=f.j)*(1+w)**2
    G=polynomial(f.g,w)/prod1
    H=sum(r**i for i in range(55))
    F=a*(U-G.imag())/H**2
    B=a*(-p*U-G.real())/H**2
    Q=U*a*t/(H*(1+r**55))
    return Obj(**locals())


def guess(j,r):
    b=reference()
    q=1-r
    x=0.
    if q==0:return x
    # Nominal abscissa only. Membership in the right branch is checked in line().
    import math, cmath
    X=[float(t-b.X[j]) for t in b.X]
    for i in range(14):
        h=[r**2*cmath.exp(2j*(x-t)/55) for t in X]
        phase=sum(k*(math.pi/2+(t-x)/55+cmath.phase(1-w)) for t,k,w in zip(X,b.m,h))
        der=sum(k*((1+w)/(1-w)).real for k,w in zip(b.m,h))/55
        change=(phase-(55-2*j)*math.pi)/der
        x+=max(-1.,min(1.,change))
        if abs(change)<1.e-13:break
    return x/float(q)

def table(j,order=34,need=R('1e-16')):
    saved=bd.X,bd.Y,ctx.prec
    precision(order,1,205)
    out=[]
    center=ONE
    h=R(1)/100
    while True:
        if h<R('1e-7'):raise ArithmeticError('table width')
        try:
            a=line(j,center,h,guess(j,float(center)))
            aa=[a.x,a.a,a.p,a.F,a.B,a.Q,a.t,a.U]
            ok=all(x.e<need*(1000 if i<2 else 1) for i,x in enumerate(aa))
        except ArithmeticError: ok=False
        if not ok:
            h=h/2
            continue
        out.append((center,h,*aa))
        if center==0:break
        center=(center-h*R('.85')).mid()
        if center<0:center=ZERO
        h=(h*R('1.28')).mid()
    precision(*saved)
    return out

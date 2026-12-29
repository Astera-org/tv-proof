"""Uniformize the interval containing the sharp witness."""
from lines import *
from flint import arb_mat

@cache
def anchor():
    left,right=19,10
    a=reference()
    saved=bd.X,bd.Y,ctx.prec
    precision(1,1,355)
    ids=list(range(left,28))+list(range(right+1))
    k=[1]+[a.m[j] for j in ids[1:-1]]+[1]
    n=sum(k)
    # Match all slit tips up to a common scaling.
    targets=[tip(a,i) for i in ids[:-1]]
    z,c=shape(k,targets)
    precision(*saved)
    chartdata=dict(k=k,z=z,cD=[],cG=[],poles=[],aux=[],tags=(left,right),
        charges=[1 if i in (8,19) else 0 for i in ids[:-1]],floors=[])
    b=strip(chartdata)
    b.ref=a
    b.idx=ids
    b.mult=c.exp()
    b.c=c
    b.phys=[ZERO]
    for i,j in enumerate(ids[:-1]):
        b.phys.append(b.phys[-1]+a.gaps[j])
    return b

def tip(a,j):
    lo=ZERO
    hi=a.gaps[j]
    for i in range(275):
        w=(lo+hi).mid()/2
        t=(a.X[j]+w)/55
        d=sum(m*(t-x/55).cot() for m,x in zip(a.m,a.X))
        if d>0:lo=w
        elif d<0:hi=w
        else:raise ArithmeticError('tip')
    w=lo.union(hi)
    return sum(m*abs(2*((a.X[j]+w-x)/55).sin()).log() for m,x in zip(a.m,a.X))

def shape(k,h):
    n,m=sum(k),len(h)
    pi=R.pi()
    # Initialize sites at equally spaced angles with half weight on the witness.
    v=[ONE]+[(pi*(sum(k[:i])+R(k[i])/2)/n).cos() for i in range(1,m)]+[-ONE]
    root=v[1:-1]+[ZERO]+[(a+b)/2 for a,b in zip(v,v[1:])]
    for it in range(34):
        value,J=system(root,k,h)
        d=J.solve(value)
        for i in range(19):
            x=[(z-d[j,0]/(2**i)).mid() for j,z in enumerate(root)]
            v=[ONE]+x[:m-1]+[-ONE]
            if all(a>c>b for a,c,b in zip(v,x[m:],v[1:])):break
        else:raise ArithmeticError("shape step")
        root=x
        if cell.norm(d)<R('1e-68'):break
    value,J=system(root,k,h)
    rad=R('1e-52')
    trial=[x+UNIT*rad for x in root]
    W=J.inv()
    I=arb_mat([[int(i==j) for j in range(2*m)] for i in range(2*m)])
    assert cell.norm(W*value)<rad/2
    assert cell.norm(I-W*system(trial,k,h)[1])<R('.1')
    return [ZERO]+[n*q.acos() for q in trial[:m-1]]+[pi*n],trial[m-1]

def system(x,k,h):
    m=len(h)
    v=[ONE]+x[:m-1]+[-ONE]
    rows=[]
    vals=[]
    for i,t in enumerate(x[m:]):
        assert v[i]>t>v[i+1]
        p=[1/(t-y) for y in v]
        d=sum(u*w for u,w in zip(k,p))
        b=[u*w*w for u,w in zip(k,p)]
        vals.extend([[x[m-1]+sum(u*abs(2*(t-y)).log() for u,y in zip(k,v))-h[i]],[d]])
        rows.append([-u*w for u,w in zip(k[1:-1],p[1:-1])]+[1]+[d*int(l==i) for l in range(m)])
        rows.append(b[1:-1]+[0]+[-sum(b)*int(l==i) for l in range(m)])
    return arb_mat(vals),arb_mat(rows)

def adjust_roots(b,c):
    # c is the exact reference chart. Add Z_* and H_* after the rational perturbation.
    b.base=c
    b.constant*=c.mult
    for i,j in enumerate(c.idx):
        h=b.z[i]-c.z[i]
        if i==0 or i==len(c.idx)-1:
            dz=atom(0)
            G=-c.mult*c.ref.jump[j]/2
        else:
            v=physical(c,i,b.z[i],h)
            dz=v*h
            f=local(j)
            w=(dz*C(0,1)/55).exp()
            P=(1+w)**c.k[i]*prod((1-z*w**2)**k for l,(z,k) in
                               enumerate(zip(f.w,c.ref.m)) if l!=j)
            G=(polynomial(f.g,w)/P).real()*c.mult
        b.X[i]+=c.phys[i]+dz-b.z[i]
        b.G[i]+=G-parts(c,lambda l:1/(b.v[i]-c.v[l]),i)

def physical(c,i,x,h):
    j=c.idx[i]
    k=c.k[i]
    a=c.ref
    n=c.n
    v=(x/n).trig()[1]
    zero=-2*((x+c.z[i])/(2*n)).trig()[0]*sinc(h/(2*n))/n
    target=c.mult*zero**k*prod((2*(v-t))**r for l,(t,r) in enumerate(zip(c.v,c.k)) if l!=i)
    def gap(t):
        u=h*t/55
        s,co=u.trig()
        sc=sinc(u)
        P=(2*t*sc/55)**k
        d=k*co/(t*sc)
        for l,w in enumerate(a.X):
            if l==j:continue
            y=((a.X[j]-w)/55)
            t1=s*y.cos()+co*y.sin()
            t2=co*y.cos()-s*y.sin()
            P*= (2*t1)**a.m[l]
            d+=a.m[l]*h*t2/(55*t1)
        return P,d*P
    p,_=gap(atom(1))
    sign=1 if target.center()*p.center()>0 else -1
    z=sign*target
    y=z.center()/p.center()
    return solve_scalar(lambda v:gap(v),z,atom(y if k==1 else y.sqrt()))

def solve_scalar(fun,t,x,positive=True):
    for _ in range(9):
        p,d=fun(x)
        step=((t-p)/d).exact()
        x=(x+step).exact()
        if step.norm()<R("1e-28"):break
    F,J=fun(x)
    c=J.inv()
    z=x.expand(2*(c*(t-F)).bound())
    if not ((1-c*fun(z)[1]).bound()<R(".49") and (not positive or z.ball()>0)):raise ArithmeticError('slope')
    return z

def sinc(u):
    m=12
    a=u*u
    y=atom(1)
    for k in reversed(range(1,m)):y=1-a*y/((2*k)*(2*k+1))
    r=u.bound()
    return y.expand(r**(2*m)*r.exp()/factorial(2*m+1))

def extend(c,e,q,E55,r,reduce):
    i=0 if e==1 else len(c.z)-1
    A,K=atom(1),atom(1)
    v=1-q
    for j,(x,k) in enumerate(zip(c.v,c.k)):
        if j!=i:
            den=v*v+2*q*(1-e*x)
            A*=den**k
            K+=v*v*k/den
    K*=(1+q)/c.n
    data=panels(c.idx[i])
    def eval_at(z):
        d=z*v
        R0=E55*(-d/55).exp()
        w,f=use(data,R0)
        beta=apply(f[1],w)*d.exp()
        ratio=reduce(1-R0)/reduce(v)
        slope=apply(f[6],w)
        return beta*ratio**2,beta*ratio*slope
    z=solve_scalar(eval_at,c.mult*A,atom(c.c if q.center()<R('.85') else 0),False)
    d=z*v
    t=E55*(-d/55).exp()
    w,f=use(data,t)
    p,F,B,T0,U=[apply(f[i],w) for i in (2,3,4,6,7)]
    speed=K*reduce(1-t)/reduce(v)/T0
    normA=d.exp()/A*(reduce(1-t**55)/reduce(v))**2
    price=c.mult*U
    G=-(p*price+B*normA)+1j*(price-F*normA)
    def pole(j):return 2*e*q/(v*v+2*q*(1-e*c.v[j]))
    H=G-parts(c,pole,i)
    if not (speed.ball()>0 and (reduce(1-t)/reduce(v)).ball()>0):raise ArithmeticError("inverse branch")
    return d,speed*p+1j*(speed-1),H

def critical_data():
    import json,lzma
    with lzma.open('jet.json.xz') as src:data=json.load(src)
    precision(20,1,199)
    c=anchor()
    scale=R('.048')
    z=variable()*scale
    columns=list(zip(*data['jet']))
    offset,fee,*params=[T(P([ZERO]+[R(t)*scale**(j+1) for j,t in enumerate(col)])) for col in columns]
    fee=T(fee.p.right_shift(2).left_shift(2))
    assert fee.remove_x(2).ball()>0
    half=len(params)//2
    p=Obj(L=c.n,n=c.n,poles=list(map(R,data['poles'])),aux=list(map(R,data['aux'])),
          cD=params[:half],cG=params[half:])
    assert len(params)==2*(len(p.poles)+2*len(p.aux))
    assert all(abs(t)<1 for t in p.poles) and all(t>0 for t in p.aux)
    def perturb(i,h):
        D,r=(R.pi()/4-(c.z[i]+h)/(2*c.n)).trig()
        return analytic(p,D/r)[0]
    x=[c.z[0]]
    margin=z*z*R('0.000000015')
    for i in range(1,len(c.z)-1):
        t=offset-margin*(i-9)-(R.pi()*z if c.idx[i]==0 else 0)
        if i==len(c.z)-2:t=perturb(i+1,atom(0))+margin
        jac=physical(c,i,c.z[i],atom(0)).ball()
        w=t-perturb(i,atom(0))
        lead=widen(w.p[1],w.e)/jac
        h=variable()*lead
        for _ in range(6):
            dz=physical(c,i,c.z[i]+h,h)*h
            change=(t-dz-perturb(i,h))/jac
            h=T((h+change).exact().p.right_shift(2).left_shift(2))+variable()*lead
            if change.norm()<scale**2*R('1e-12'):break
        x.append(c.z[i]+h)
    x.append(c.z[-1])
    assert all((v-u).ball()>0 for u,v in zip(x,x[1:]))
    floors=[]
    for j in c.idx[:-1]:
        floors.append(None if j in (19,8) else c.ref.gaps[j]+R.pi()*z*((j==0)-(j==27)))
    b=strip(dict(k=c.k,z=x,tags=c.tags,central=range(1,len(c.z)-2),charges=[(1-fee)*v for v in c.charges],
                 floors=floors,**vars(p)))
    adjust_roots(b,c)
    for i,L in enumerate(b.floors):
        if L is not None:
            err=(L-b.X[i+1]+b.X[i]).remove_x(2)/scale**2
            assert err.ball()>0,(i,err,err.ball(),err.p)
    return b

def lift(b,degree,order):
    precision(degree,order,188)
    def tr(x):
        return T(pack(P([v]) for v in x.p.coeffs()),x.e) if type(x) is T else x
    for k in ('z','v','roots','X','G','means','cD','cG','floors','reg'):
        setattr(b,k,list(map(tr,getattr(b,k))))
    b.parts=[list(map(tr,L)) for L in b.parts]
    b.constant=tr(b.constant)
    return b

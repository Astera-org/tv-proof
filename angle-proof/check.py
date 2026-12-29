"""Tests for a block specified by two end prices and a signed word."""
from lines import *

def verify(b):
    trial=[prepare(b,e) for e in (1,-1)]
    corr,M=calibrate(b,trial)
    lamb=pressures(b,trial[0],corr)
    if getattr(b,'loose',False):
        verify_prices(b,lamb)
    else: verify_fixed(b,lamb)
    for t in trial:
        rows=[estimates(b,p,corr) for p in t]
        compare(rows,M.drop(2) if hasattr(b,'base') else M)

def verify_prices(b,lamb):
    # Test each possible position of the witness relative to a paid step.
    w=b.w
    low,hi=b.central[0],b.central[-1]
    change=lamb[w]-lamb[w-1]
    for i,(p,L) in enumerate(zip(lamb,b.floors)):
        if L is None:continue
        if i<low or i>=hi: assert p.ball()>0,(i,p)
        elif i!=w and hi>low+1:
            j=i-low-int(i>w)
            before,after=(p,p+change) if i<w else (p-change,p)
            if b.range[1]>j:assert before.ball()>0,(i,before)
            if b.range[0]<j+1:assert after.ball()>0,(i,after)

def verify_fixed(b,lamb):
    for i,(p,L) in enumerate(zip(lamb,b.floors)):
        if L is not None:
            assert p.ball()>0,(i,p)
            diff=L-b.X[i+1]+b.X[i]
            if hasattr(b,'base'):diff=diff.drop(2)
            assert diff.ball()>0,(i,diff,L)

def prepare(b,e):
    # Integrate down each side, starting with a bound on the infinite tail.
    pieces=[]
    end=42*max(b.L,55)
    def push(p):
        p.I=list(antiderivatives(p))
        p.D=[I if not pieces else I+prev for I,prev in zip(p.I,
            [v.trace(-ONE) for v in pieces[-1].D] if pieces else p.I)]
        pieces.append(p)
    tail=trace(b,e,R(end),R(end),True)
    push(tail)
    def split(l,r):
        a=R(l)
        c=R(r)
        try:
            p=trace(b,e,a,c)
            if any(v.e>R(getattr(b,'tol','1e-13')) for v in (p.side,p.ip,p.T0,p.U0)):
                raise ArithmeticError("wide interval")
            push(p)
            return
        except ArithmeticError:
            if r-l<max(1.e-7,l*.005):raise
        h=(l+r)/2
        split(h,r);split(l,h)
    cuts=[0.]+[.0001*1.366**i for i in range(120) if .0001*1.366**i<end]+[float(end)]
    for i in reversed(range(len(cuts)-1)):
        split(cuts[i],cuts[i+1])
    # Use exact zero values at the bottom to bound the short primitives.
    base=[atom(0)]*len(tail.I)
    for p in reversed(pieces):
        if p.lo>=2:break
        y0=ZERO if p.lo==0 else -ONE
        p.short=[v-v.trace(y0)+w for v,w in zip(p.I,base)]
        base=[v.trace(ONE) for v in p.short]
    return pieces

def antiderivatives(p):
    # One column per linear constraint after the trial.
    a=p.r*0+1
    I=[p.ip]
    D=[p.side]
    for j in range(p.b.controls):
        H=a*(1+p.r**2)
        I.append(p.reduce(H.imag())*p.K/p.w if p.closed else H.imag()*p.K*p.shift)
        D.append(p.e*(H.real()*p.h+H.imag()*p.dx))
        a*=p.r
    p.Ip,p.Dp=I,D
    for v in I+D:
        if p.tail:
            yield atom(0).expand(v.bound()*max(110,p.b.L))
        else:
            yield -p.step*v.integral(ONE)

def atbottom(t):
    p=t[-1]
    return [v.trace(ZERO) for v in p.D]

def combine(row,c):
    return row[0]+sum(u*v for u,v in zip(row[1:],c))

def equations(b,left):
    top=atbottom(left)[:1+b.controls]
    L=[b.constant-top[0],*(-x for x in top[1:])]
    for i,k in enumerate(b.k[:-1]):
        r=b.roots[i]
        G=[b.G[i],*(r**j*(1+r*r) for j in range(b.controls))]
        L=[a-R.pi()*k*g for a,g in zip(L,G)]
        yield L

def pressures(b,t,corr):
    return [combine(row,corr) for row in equations(b,t)]

def calibrate(b,t):
    row=list(equations(b,t[0]))
    mat=[row[i] for i in b.free]
    for i in (0,-1):
        if b.k[i]==0:
            r=b.roots[i]
            mat.append([b.G[i],*(r**j*(1+r*r) for j in range(b.controls))])
    a,d=[atbottom(v)[1+b.controls:] for v in t]
    mat.append([u-v for u,v in zip(a,d)])
    # Use as many columns as equations
    m=len(mat)
    A=[v[1:m+1] for v in mat]
    det=determinant(A)
    c=[determinant([row[:i]+[-v[0]]+row[i+1:] for v,row in zip(mat,A)])/det
       for i in range(m)]
    return c,combine(a,c)

def determinant(M):
    if len(M)==1:return M[0][0]
    return sum((-1)**i*v*determinant([q[:i]+q[i+1:] for q in M[1:]])
               for i,v in enumerate(M[0]))

def estimates(b,p,c):
    H=combine([p.G]+[(1+p.r**2)*p.r**j for j in range(b.controls)],c)
    forward=p.lo<2
    I=p.short if forward else p.D
    rem=combine(I[1+b.controls:],c)
    if not p.closed and forward:T0=-combine(I[:1+b.controls],c)
    else:T0=b.constant-combine(p.D[:1+b.controls],c)
    U=T0+H.imag()
    g=p.T0-T0
    gt=p.U0-p.T0-H.imag()
    d=combine(p.Dp,c)/p.h
    if hasattr(b,'base'):
        g,gt,d,rem=[t.drop() for t in (g,gt,d,rem)]
    v=1-p.power(2)
    ratio=p.reduce(v)/p.w
    z0=p.h/p.K
    uz=(z0/ratio if p.closed else z0*ratio).ball()
    kz=1/(uz*(1+p.S.ball().abs_upper()**2))
    def scale(t):return t if p.closed else p.reduce(t)/p.reduce(v)
    width=lambda y:min(R(b.n)/2,1+max(ZERO,y-4*b.n)/8)
    L0,L1=width(p.lo),width(p.hi)
    area=1/L0 if L0==L1 else R('1.15')/L0
    assert p.h.ball()>0 and uz>0 and kz>0,(p.lo,p.h.ball(),uz,kz)
    if p.lo==0:
        mass=p.h.bound()*p.hi
        factor=(2/p.hi*(p.hi/2).exp() if p.closed else 1)/uz
        if p.closed:rem=rem.remove_x()
    else:
        mass=p.h.bound()*(max(b.L,110) if p.tail else p.hi-p.lo)
        factor=1/(uz*((1-(-p.lo/2).exp()) if p.closed else 1))
    if not p.closed and not p.tail:mass*=1-(-p.hi/2).exp()
    def widths(t):
        if p.tail or not hasattr(t,'ranges'):return [t.bound()]
        a=t.ranges(4)
        return [max(u.upper() for u in a[8:])] if p.lo==0 else a
    samples=[(i,area*i+j,k+area*factor*u) for i,j,k,u in
             zip(*map(widths,(scale(g),scale(gt),scale(d),rem)))]
    return Obj(uz=uz,kz=kz,closed=p.closed,wide=L1>1,Umin=scale(U).ball().lower(),z=p.lo,forward=forward,
               samples=samples,mass=(mass*L1/len(samples)).upper(),factor=(factor*area).upper())

def compare(rows,D):
    l=min(r.uz.lower() for r in rows)
    h=min(r.kz.lower() for r in rows)
    m=min(r.Umin for r in rows)
    assert min(l,h,m,D.ball().lower())>0,(l,h,m,D)
    a=b=m
    for j,r in enumerate(rows):
        a=min(a,r.Umin) if j else r.Umin
        r.floor=a
    for j,r in enumerate(reversed(rows)):
        b=min(b,r.Umin) if j else r.Umin
        if r.closed:r.floor=2*m if r.wide else r.floor+b
    small=[]
    total=ZERO
    for forward in [True,False]:
        cost=ZERO
        for r in (reversed(rows) if forward else rows):
            if r.forward!=forward:continue
            m=r.floor
            z=r.uz
            k=(z.upper()/l).sqrt()
            a=1/(h*z.lower()).sqrt()
            for g,s,t in (r.samples if forward else reversed(r.samples)):
                L=(t+cost*r.factor)*k+s*a
                w=(5*r.mass*r.factor*k*L/m).upper()
                if not w<ONE/4:raise ArithmeticError(("cost",r.z,w))
                L=(L/(1-2*w)).upper()
                small.append(((9*L*k+6*g)*5/(4*m)).upper())
                cost=(cost+5*r.mass*L*L/m).upper()
        total+=cost
    ratio=(total/D.ball()).upper()
    assert max(small)<1 and ratio<1,(max(small),ratio)

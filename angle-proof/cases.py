"""All strip specifications. The labels determine both prices and charges."""
from check import *
import fast

def specification(key):
    kind,*args=key
    if kind=='W':return witness(*args)
    if kind=='P':return peak(*args)
    return extension(*key)

def peak(a,b,l,r):
    i,L,F,u,x=arm(a,b,l,r,1)
    j,R0,G,v,y=arm(b,a,r,l,-1)
    k=[L]+[2]*(i+j)+[R0]
    q=[ZERO]*(i+j+1)
    q[0]=u+x
    q[-1]=v+y
    q[i]=-1-x-y
    if l=="Z":q[1]=1
    if r=="Z":q[-2]=1
    return spec(k,q,(F,G))

def arm(a,b,l,r,d):
    if l=='Z':return a+1,1,tag(2,d),-1,0
    if l=='R':return 13,1,('R',d),0,0
    if l=='T':
        t=min(a,7)
        if r=='T' and min(a,b)==1:
            if a==b:t='B'
            elif b==1:t=7
            elif b==2:t=2
        if r!='T' and a==b==1:t=2
        if r!='T' and b<=2 and 2<=a<=3:t=a+1
        if a==1 and b==2 and r=='S':t='C'
        if t==5:t='A'
        return a-1-count(t),1,tag(t,d),0,0
    F,c=shared(a<=b,l,d)
    extra=2*ONE/(5*a)-ONE/(3*b) if 6*b>5*a else ZERO
    return a,0,F,c,extra

def shared(short,l,d):
    sign=int(short)-int(l=='S')
    transfer=('M',d*sign) if sign else ('S' if short else 'L',d)
    return transfer,ONE/2-R('.03945158')*sign

def witness(m,l,r):
    a,b=count(l),count(r)
    k=[int(l!=0)]+[2]*(a+min(1,m))+[1]+[2]*(b+max(0,m-1))+[int(r!=0)]
    q=[ZERO]*(len(k)-1)
    q[a]=amount(l)
    q[-1-b]=amount(r)
    v=spec(k,q,(tag(l,-1),tag(r,1)))
    if l!=None or r!=None:v.weights=q
    v.central=list(range(1+a,2+a+m))
    v.w=1+a+int(m>0)
    v.loose=True
    return v

def count(t):return 4 if t=='K' else int(t in (5,'A'))
def amount(t):return ZERO if t==None else ONE if t else ONE/2
def tag(t,d):
    return {5:10*d,'K':13*d,6:-19*d,None:('R',-d)}.get(t,(str(t),d))

def extension(kind,l):
    if kind=='R':return spec([1,1],[ZERO],(('R',1),('R',1)))
    if kind=='V':
        a=count(l)
        F=tag(l,-1)
        c=amount(l)
    else:
        assert kind=='X'
        a=int(l=='Z')
        F,c=(tag(2,1),1) if a else (tag(7,1),0) if l=='T' else shared(False,l,1)
    k=[int(kind=='X' and l in 'TZ' or kind=='V' and l!=0)]+[2]*(13+a)+[1]
    q=[ZERO]*(len(k)-1)
    q[a]=c
    if kind=="X" and l=="Z":q[0]=-1
    v=spec(k,q,(F,('R',1)))
    if c and l!="Z":v.weights=q
    return v

def spec(k,q,tags):
    weights=[int(a>0) for a in q] if max(q)>0 else [int(a<0) for a in q]
    if not any(weights):weights[0]=weights[-1]=1
    return Obj(k=k,q=q,tags=tags,central=[],loose=False,weights=weights)

def certify(key,data,limits):
    x,y,tol,L,poles,aux,columns=data
    precision(y,1,165)
    a=specification(key)
    b=geometry(a,L,poles,aux,columns,y)
    if limits:bracket(b,*limits)
    b.range=limits
    b.tol=tol
    try:
        fast.lift(b,x,y)
        verify(b)
    finally:fast.reset()

def geometry(a,L,poles,aux,cols,y):
    n=sum(a.k)
    m=len(a.q)
    N=2+len(poles)+2*len(aux)
    assert L>n and len(cols)==m+2*N-1
    assert len(cols[0])<=y and all(len(p)==len(cols[0]) for p in cols)
    t=[T(P(list(map(R,col)))) for col in cols]
    eta=t[m-1]
    assert positive(eta),('fee',eta)
    a.floors=[None if v>0 else atom(R.pi()*reference().d) for v in a.q]
    a.charges=[q-eta*h for q,h in zip(a.q,a.weights)]
    a.poles=list(map(R,poles))
    a.aux=list(map(R,aux))
    assert all(abs(v)>(n*R.pi()/(4*L)).tan() for v in a.poles) and all(v>0 for v in a.aux)
    a.L=L
    a.cD=[atom(0)]+t[m:m+N-1]
    a.cG=t[m+N-1:]
    a.z=[atom(0)]+t[:m-1]+[atom(n*R.pi())]
    ids=list(range(m+1))
    if a.loose:
        if len(a.central)>1:ids.remove(a.w)
        if len(a.central)==2:a.z[a.w]=a.z[a.w-1]
        assert positive(a.z[a.w]) and positive(a.z[-1]-a.z[a.w]),'outside'
    for i,j in zip(ids,ids[1:]):
        assert positive(a.z[j]-a.z[i]),('sites',i,j)
    b=strip(vars(a))
    for i,j in zip(ids,ids[1:]):
        if None not in b.floors[i:j]:
            v=b.floors[i]-b.X[j]+b.X[i]
            assert positive(v),('step',i,j,v)
    return b

def positive(v):
    return v.ball()>0 or all(v.p(R((i,-6))+UNIT/64)>v.e for i in range(-63,64,2))

def bracket(b,lo,hi):
    # Fractional coordinates count a full original step as one.
    originals=[i for i in b.central if i!=b.w]
    assert 0<=lo<hi<=len(originals)-1
    for sign,p in ((-1,lo),(1,hi)):
        j=min(int(p),len(originals)-2)
        u=R(p)-j
        l,r=originals[j:j+2]
        gap=b.X[b.w]-(1-u)*b.X[l]-u*b.X[r]
        assert sign*gap.p(sign)>gap.e,('endpoint',sign,p,gap.p(sign),gap.e)

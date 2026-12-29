"""Fixed-point implementation of the same bidisk norm."""
import dyadic as dy
from bounds import R,C,T,ZERO,ONE,widen

def ball(values,e=ZERO,x=1):
    if not values:return unit0.expand(e)
    z=max(v.mid().abs_upper() for v in values)
    if z==0:return unit0.expand(e+sum(v.rad() for v in values))
    m,k=z.man_exp()
    shift=int(k)+int(m).bit_length()
    rows=[]
    for v in values:
        m,k=v.mid().man_exp()
        s=100+int(k)-shift
        u=int(m)<<s if s>=0 else int(m)>>(-s)
        e+=v.rad()
        if s<0:e+=R((1,shift-100))
        h,l=divmod(abs(u),1<<50)
        rows.append((h,l) if u>=0 else (-h,-l))
    return D(dy.P(x,len(rows)//x,shift,rows),e)

class D:
    __slots__="v","e","n"
    def __init__(self,v,e=ZERO):
        self.v=v
        self.e=(e+R(v.loss())).upper()
        self.n=R(v.size())
    def center(self):return R(self.v.value(0,0))
    def bound(self):return self.e+self.n
    def radius(self):return self.bound()-abs(self.center())
    def ball(self):return widen(self.center(),self.radius())
    def expand(self,e):return D(self.v,self.e+e)
    def __add__(self,b):
        if type(b) is not D:b=atom(b)
        if type(b) is Z:return b+self
        return D(dy.add(self.v,b.v,1),self.e+b.e)
    __radd__=__add__
    def __sub__(self,b):
        if type(b) is not D:b=atom(b)
        if type(b) is Z:return -b+self
        return D(dy.add(self.v,b.v,-1),self.e+b.e)
    def __rsub__(self,b):return atom(b)-self
    def __neg__(self):return unit0-self
    def __mul__(self,b):
        if type(b) is not D:b=atom(b)
        if type(b) is Z:return b*self
        if self.n==0 or b.n==0:return D(unit0.v,self.bound()*b.bound())
        return D(dy.mul(self.v,b.v,False),self.e*b.bound()+self.n*b.e)
    __rmul__=__mul__
    def __pow__(self,n):
        if not n:return unit1
        if n==1:return self
        t=self**(n//2)
        return t*t if n%2==0 else t*t*self
    def __truediv__(self,b):return self*atom(b).inv()
    def __rtruediv__(self,b):return self.inv()*b
    def inv(self):
        l=abs(self.center())-self.radius()
        if not l>0:raise ArithmeticError('denominator')
        q=D(dy.guess(self.v,False))
        return q.expand((1-q*self).bound()/l)
    def exp(self):
        a=self.center()
        if self.radius()>8:
            if a+self.radius()<-25:return unit0.expand((a+self.radius()).exp())
            raise ArithmeticError("exponent")
        q=D(dy.guess(self.v,True))
        r=q-unit1-D(dy.mul(self.v,q.v,True))
        e=(r.bound()+self.e)*self.radius().exp()
        return q.expand(e)*a.exp()
    def linear(self,i,j,fee=1):
        return D(dy.linear(self.v,i,j),fee*self.e)
    def integral(self,x):
        assert x==1
        return self.linear(0,1,2)
    def trace(self,x):
        assert x in (-1,0,1)
        return self.linear(-1 if x==-1 else 1 if x==1 else 0,2)
    def ranges(self,d):return [R(t)+self.e for t in dy.ranges(self.v,d)]
    def remove_x(self,n=1):return self.linear(n,0)
    def real(self):return self
    def imag(self):return unit0

unit0=D(dy.P(1,1,0,[(0,0)]))
unit1=ball([ONE])
def atom(z):
    if type(z) in (D,Z):return z
    if type(z) in (complex,C):return Z(atom(z.real),atom(z.imag))
    if type(z) is not R:z=R(z)
    if z==1:return unit1
    if z==0:return unit0
    return ball([z])
def variable():return ball([ZERO,ONE],x=2)

class Z:
    __slots__="r","s"
    def __init__(self,r,s):self.r,self.s=r,s
    def __mul__(self,b):
        b=atom(b)
        if type(b) is D:return Z(self.r*b,self.s*b)
        return Z(self.r*b.r-self.s*b.s,self.r*b.s+self.s*b.r)
    __rmul__=__mul__
    def __pow__(self,j):
        p=unit1
        for _ in range(j):p=p*self
        return p
    def __add__(self,b):
        b=atom(b)
        if type(b) is D:return Z(self.r+b,self.s)
        return Z(self.r+b.r,self.s+b.s)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __neg__(self):return Z(-self.r,-self.s)
    def inv(self):return Z(self.r,-self.s)*(self.r**2+self.s**2).inv()
    def __truediv__(self,b):return self*atom(b).inv()
    def __rtruediv__(self,b):return self.inv()*b
    def real(self):return self.r
    def imag(self):return self.s

def lift(b,X,Y):
    import lines,check,labels_verified
    for mod in (lines,check,labels_verified):
        mod.atom=atom
        mod.variable=variable
    dy.shape(X,Y)
    def tr(a):
        if type(a) is T:
            p=list(a.p.coeffs())
            if len(p)>Y:raise ArithmeticError("order")
            return ball(p,a.e)
        return atom(a)
    for k in ('v','roots','X','G','means','cD','cG','floors','reg'):
        setattr(b,k,[tr(v) if v is not None else None for v in getattr(b,k)])
    b.parts=[list(map(tr,L)) for L in b.parts]
    b.constant=tr(b.constant)

def reset():
    import lines,check,labels_verified,bounds
    for mod in (lines,check,labels_verified):
        mod.atom=bounds.atom
        mod.variable=bounds.variable

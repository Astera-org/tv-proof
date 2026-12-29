"""Real Taylor polynomials on a bidisk, with an absolute coefficient-sum error."""
from flint import arb as R, arb_poly as P, arb_series, ctx
from flint import acb as C, acb_poly as PC, acb_series
from math import prod

def precision(x=1,y=1,bits=125):
    global X,Y,S
    X,Y,S=x,y,2*x-1
    ctx.cap,ctx.prec=S*y,bits

precision()
ONE=R(1)
ZERO=R(0)
UNIT=R(0,1)

def norm(p):
    return sum((abs(c) for c in p.coeffs()),ZERO).upper()

def pack(row):
    return sum((p.left_shift(j*S) for j,p in enumerate(row)),P([]))

def pieces(p):
    return (p.right_shift(j*S).truncate(S) for j in range((p.length()+S-1)//S))

def retain(p):
    if p.length()<=X:return p
    return pack(q.truncate(X) for j,q in enumerate(pieces(p)) if j<Y)

def cut(p):
    if p.length()<=X:return p,ZERO
    g=p.right_shift(Y*S)
    keep=[]
    for j,q in enumerate(pieces(p.truncate(Y*S))):
        keep.append(q.truncate(X))
        if q.length()>X:g=g.left_shift(X)+q.right_shift(X)
    return pack(keep),norm(g)

def widen(z,e):
    return z+UNIT*e

def poly(seq):
    return PC(seq) if len(seq) and type(seq[0]) in (complex,C) else P(seq)

def atom(z):
    return z if type(z) is T else T(poly([z]))

class T:
    __slots__='p','e','n'
    def __init__(self,p,e=ZERO):
        self.p,self.e,self.n=p,e,None
    def norm(self):
        if self.n is None:self.n=norm(self.p)
        return self.n
    def ball(self):
        return widen(self.p[0],self.radius())
    def bound(self):
        return self.norm()+self.e
    def radius(self):
        return norm(self.p.right_shift(1))+self.e
    def lower(self):
        a=abs(self.p[0])-self.radius()
        if not a>0:raise ArithmeticError('denominator')
        return a
    def __neg__(self):
        return T(-self.p,self.e)
    def __add__(self,b):
        if type(b) is T:return T(self.p+b.p,self.e+b.e)
        return T(self.p+poly([b]),self.e)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,b):
        if type(b) is not T:return T(self.p*poly([b]),self.e*abs(b))
        p=self.p*b.p
        q,e=cut(p)
        if b.e!=0:e+=b.e*self.bound()
        if self.e!=0:e+=self.e*b.norm()
        return T(q,e.upper())
    __rmul__=__mul__
    def inv(self):
        l=self.lower()
        h=self.series().inv()
        q=retain(type(self.p)(h.coeffs()))
        error=(norm(ONE-self.p*q)+self.e*norm(q))/l
        return T(q,error.upper())
    def __truediv__(self,b):
        if type(b) is T:return self*b.inv()
        return self*(ONE/b)
    def __rtruediv__(self,b):return self.inv()*b
    def __pow__(self,m):
        if m==0:return atom(1)
        if m==1:return self
        t=self**(m//2)
        return (t*t*self) if m%2 else t*t
    def series(self):
        return (acb_series if type(self.p) is PC else arb_series)(self.p,prec=S*Y if self.p.length()>X else (1 if self.p.length()<=1 else X))
    def exp(self):
        h=self.series().exp()
        q=retain(type(self.p)(h.coeffs()))
        defect=norm((q.derivative()-q*self.p.derivative()).integral())
        e=defect*norm(self.p.right_shift(1)).exp()+self.e*(self.p[0].real+self.radius()).exp()
        return T(q,e.upper())
    def log(self):
        l=self.lower()
        h=self.series().log()
        q=retain(type(self.p)(h.coeffs()))
        e=(norm((q.derivative()*self.p-self.p.derivative()).integral())+self.e)/l
        return T(q,e.upper())
    def exact(self):
        return T(type(self.p)([x.mid() for x in self.p.coeffs()]))
    def real(self):
        return T(P([x.real for x in self.p.coeffs()]),self.e)
    def imag(self):
        return T(P([x.imag for x in self.p.coeffs()]),self.e)
    def expand(self,e):
        return T(self.p,self.e+e)
    def trig(self):
        s,c=(retain(P(q.coeffs())) for q in self.series().sin_cos())
        d=self.p.derivative()
        e=norm((s.derivative()-d*c).integral())+norm((c.derivative()+d*s).integral())
        e=(e+self.e)*self.radius().exp()
        return T(s,e.upper()),T(c,e.upper())
    def center(self):
        return self.p[0]
    def drop(self,n=1):
        # A separate identity must show exact vanishing of the omitted powers.
        return T(self.p.right_shift(S*n),self.e)
    def remove_x(self,n=1):
        return T(pack(q.right_shift(n) for q in pieces(self.p)),self.e)
    def trace(self,x):
        return T(pack(poly([q(x)]) for q in pieces(self.p)),self.e)
    def integral(self,lo=-ONE):
        p=pack(q.integral()-q.integral()(lo) for q in pieces(self.p))
        q,e=cut(p)
        return T(q,2*self.e+e)

def variable():return T(P([0,1]))

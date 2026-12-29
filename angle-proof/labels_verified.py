"""Cut prices as coefficients of the elementary decaying terms."""
from bounds import *

TERMINAL={
'4':[-0.00428570984,0.0026166829,-0.0072055162,0.0243250441,-0.00870137119,-0.00100234467,0.00076554342,-0.006625026,0.0382445177,-0.0075157927,-0.026080419,-0.0494551528],
'3':[0.00191176629,-0.005725914271,-0.0105549819,0.0597816401,-0.0251432416,0.00048462656,-5.053435e-05,-0.01110840125,0.1057731614,-0.0440270743,-0.11940291213,-0.0527624337],
'2':[0.00379462462,-0.02653912369,0.0287210688,0.09094261713,-0.0566438072,0.0053824637,-0.0094701006,0.01336424749,0.1836558627,-0.1167579474,-0.20585460609,-0.1000334528],
'1':[-.01387549532,.0094595956,.1622206807,.0434641075,-.0814730342,.0124067211,-.0493698726,.2028044642,.15347657,-.3274010736,-.1839907895,-.11063537],
'7':[-0.00137309572,0.0012741689,0.00363080048,-0.0086609552,0.000970983,-0.00074703222,-0.00060129586,0.0037584616,-0.0222456603,-0.000476108,0.046031791,0.002613804],
'A':[-.00214009,.00420519,-.00475662,.00191289,.00533195,-.00846111,.00046218,-.00129389,.00107451,-.0139147,.03500386,-.00326944]}

def quote(tag,H,y,tail,base):
    # Compute e^{-s}(F,B,F') as functions of physical depth.
    u=H+y
    def ex(t):
        if t==0:return atom(1)
        if tail:return atom(0).expand((-u.ball()*t).exp())
        return (-u*t).exp()
    a=ex(1)
    v=1-a
    if type(tag) is int:
        f,b,q=base(tag,ex(ONE/55))
        return f*v*v,b*v*v,q*v*(1+a)
    kind,e=tag
    if kind in ('0','S','L','M'):
        c=base(0,0)[0]
        z=ex(ONE/2)
        ua=u*a if not tail else atom(0).expand((-u.ball()/2).exp())
        def term(h,k):
            rate=k-h
            if rate==0:return ua
            return (ex(1-rate)-a)/rate
        def wave(h):return term(h,1)-term(h,-1)
        def start(h):return sum(t*term(h,R(i)/2) for i,t in zip([-2,-1,0,1,2],[1,-2,2,-2,1]))
        f=c*(1-a*a-4*z*v+2*ua)
        q=c
        b=atom(0)
        high=[.09475774,-.11630127,.01909603,.01669588,.06901267,.04435771,-.05572312,-.00278659]
        mid=[.01037135,.03924429,-.00368576,-.064619955,.01845856,.0491282,-.00986359,-.01017942]
        move=[-.01526236,0,.05460156,-.010553901,0,-.0007206949,0,0]
        sh=(kind=='S')+R('.5')*(kind=='M')
        lo=(kind=='L')+R('.5')*(kind=='M')
        for t,h in [(sh/6,ONE/43),(lo*R('.106'),ONE/55)]:
            if t!=0:f+=t*start(h);q+=t*ex(h)
        q=q*(1-z)/(1+z)
        for i,d in enumerate([.5,1.5,4,9,18,32,58,110]):
            h=ONE/R(d)
            t=sh*high[i]+R(mid[i])*(kind=='M')
            if t!=0:
                f+=t*(wave(h)-wave(h+1))
                q+=t*ex(h)*v
            if kind=='M':b+=move[i]*ex(h)
        return f,e*b*v**3,q*v*(1+a)
    if kind in 'BC':
        left,right=(('1',e),-19*e) if kind=='B' else (('3',e),('1',e))
        return tuple((3*x+7*z)/10 for x,z in zip(quote(left,H,y,tail,base),
                                                  quote(right,H,y,tail,base)))
    if kind=='R':
        c=base(0,0)[0]
        return c*v*v,e*R('.15')/64*ex(ONE/64)*v*v,c*v*(1+a)
    coef=list(map(R,TERMINAL[kind]))
    f,b,q=base({'7':-19,'A':10}.get(kind,9),ex(ONE/55))
    f*=v*v
    for i,d in enumerate([1,2,5,13,34,88]):
        rate=ONE/d
        z=ex(rate)
        q+=z*coef[i]
        b+=z*coef[i+6]*R([1,.4,.12,.025,.004,.001][i])
        first=u*a if d==1 else (z-a)/(1-rate)
        if tail and d==1:first=atom(0).expand((-u.ball()/2).exp())
        f+=coef[i]*(first+(z*a*a-a)/(1+rate))
    return f,e*b*v*v,q*v*(1+a)

"""Confirm the two rational candidates by a diagonal row sum.
Uses a finite hyperbolic frequency cutoff, not real-space differencing.
Only integer operations on positive factors until the signed summation.
"""
from math import factorial, isqrt
from fractions import Fraction as Q

P = {3:(3,3,1), 6:(945,945,420,105,15,1)}
A=Q(24,25)
D=10**144
BASE=10**100
N=180
LAST=67
LEFT=5618072330542514479220371104611549532069145414403140422940985947705292202652616196116785425505757564

def need(ok):
    if not ok:
        raise ArithmeticError('invalid row bound')

def up(a,b):
    return -(-a//b)
def bounds(q):
    return q.numerator*D//q.denominator,up(q.numerator*D,q.denominator)

def machin():
    def arc(n):
        return sum(Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(110))
    p=16*arc(5)-4*arc(239)
    e=Q(20,221*5**221)
    need(p-e>Q('3.14') and p+e<4)
    return bounds(p-e)[0],bounds(p+e)[1]

PI=machin()
def exponential(x,y):
    # Input [x,y]/D encloses 2*pi*s. Compute exp(-2*pi*s).
    l=x//1024
    r=up(y,1024)
    need(0<=l<=r<=D and 2*D<factorial(105))
    a=b=D
    for j in range(104,0,-1):
        a=D+a*l//(D*j)
        b=D+up(b*r,D*j)
    a,b=D**2//(b+1),up(D**2,a)
    for j in range(10):
        a,b=a*a//D,up(b*b,D)
    return a,b

def pol(coeff,x,y):
    a=b=D*coeff[-1]
    for c in coeff[-2::-1]:
        a=D*c+a*x//D
        b=D*c+up(b*y,D)
    return a,b

def norm(p,s):
    # 3*pi/( (3a^2)^p 2^(p-1)(p-1)! s^(2p-1) )
    j=2*p-1
    c=Q(3,2**(p-1)*factorial(p-1))/(3*A*A)**p
    return (PI[0]*c.numerator*D**j//(c.denominator*(s+1)**j),
            up(PI[1]*c.numerator*D**j,c.denominator*s**j))

def line(z,v):
    sq=z*z/(3*A*A)+Q(v*v,12)
    s=isqrt(sq.numerator*D**2//sq.denominator)
    need(2*s>=D)
    x=2*PI[0]*s//D
    y=up(2*PI[1]*(s+1),D)
    l,r=exponential(x,y)
    # Work with nonnegative bounds for each p separately.
    f,g=norm(3,s),norm(6,s)
    a=b=0
    u=w=D
    for n in range(1,N//max(1,v)+1):
        u,w=u*l//D,up(w*r,D)
        if n%3==0:
            continue
        m=pol(P[3],n*x,n*y)
        j=pol(P[6],n*x,n*y)
        lower=2*(f[0]*m[0]*u//D**2)-up(g[1]*j[1]*w,D**2)
        upper=2*up(f[1]*m[1]*w,D**2)-(g[0]*j[0]*u//D**2)
        if (v*n)%2==1:
            lower,upper=-upper,-lower
        a+=lower
        b+=upper
    return a,b

def tail(p):
    c=sum(w*10**j*factorial(j) for j,w in enumerate(P[p]))
    return Q(24*2**(2*p-1)*c,2**(p-1)*factorial(p-1))*Q(N+2,5**(N+1))*Q(25,16)

def run():
    need(3*100**2<174**2 and Q(9,10)*Q(314,174)>Q('1.62'))
    need(sum(Q('1.62')**j/factorial(j) for j in range(13))>5)
    rho=A/2
    need((1+rho)**6/rho**2<64)
    need(sum((7*Q('.561807'))**j/factorial(j) for j in range(16))>50)
    need(LEFT>Q('.561807')*BASE)
    vert=Q(64*50,49*50**(LAST-1))
    eps=2*tail(3)+tail(6)
    print('frequency cutoff',N,'last layer',LAST,'scale digits',144)
    print('per-plane and layer tails in 1e-120',up(eps.numerator*10**120,eps.denominator),
          up(vert.numerator*10**120,vert.denominator))
    for index in (LEFT,LEFT+1):
        l=r=used=0
        for k in range(2,LAST+1):
            sign=int(k%2==0)-int(k%3==0)
            if sign==0:
                continue
            z=Q(index*k,BASE)
            used+=1
            for v in range(N+1):
                lo,hi=line(z,v)
                if sign<0:
                    lo,hi=-hi,-lo
                l+=lo*(2 if v else 1)
                r+=hi*(2 if v else 1)
        extra=bounds(used*eps+vert)[1]
        lo=(l-extra)*10**112//D
        hi=up((r+extra)*10**112,D)
        print('h = 0.'+str(index),'B in 1e-112',lo,hi)
        need(lo<=hi and (hi<0 if index==LEFT else lo>0))
if __name__=='__main__':
    run()

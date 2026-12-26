"""Triangular registries. Pure integer and Fraction arithmetic, Python >=3.9."""
from fractions import Fraction as Q
from math import comb, factorial as fac
from collections import Counter
from functools import lru_cache

def need(condition, label='certificate'):
    if not condition:
        raise ArithmeticError(label)

def out(lo,hi,digits=15):
    def fmt(n):
        s=str(abs(n)).zfill(1+digits)
        return ('-' if n<0 else '')+s[:-digits]+'.'+s[-digits:]
    step=10**digits
    return '['+fmt(lo*step//1)+', '+fmt(-((-hi*step)//1))+']'

# Intervals. Inputs to multiply must be exact scalars.
def scale(x,c):
    l,h=x
    return (l*c,h*c) if c>=0 else (h*c,l*c)

def add(*args):
    return sum(i for i,j in args),sum(j for i,j in args)

def sub(x,y):
    return add(x,scale(y,-1))

def pad(x,r):
    return x[0]-r,x[1]+r

A,B=Q('.96'),Q('.99')
L,U=Q('.561807'),Q('.561808')
H=Q('.56175')
t=Q(1,50)
R,M=28,8
precision=10**30
K=2*3**(M-1)

def shells():
    # Central disk. Apply (2-S-S^-1)^M to site translates BEFORE cutting.
    c=Counter()
    for i in range(-2*R,2*R+1):
        for j in range(-2*R,2*R+1):
            if i*i+i*j+j*j>R*R:
                continue
            for k in range(-M,M+1):
                x,y=3*i+k,3*j+k
                c[x*x+x*y+y*y]+=(-1 if k%2 else 1)*comb(2*M,M+k)
    need(sum(c.values())==0 and c[0]==K)
    return tuple((n,b) for n,b in sorted(c.items()) if b)
C=shells()

@lru_cache(None)
def tail(p):
    d=2*p+2*M
    e=Q(1,2)+M*Q('.58')
    b=R-Q(1,2)-e
    need(b>0 and Q('.58')**2>Q(1,3))
    return (A**(-2*p)*Q(fac(d-1),fac(2*p-1)*3**M*K)
           *Q(8,d-2)*(1+e/b)/b**(d-2))

@lru_cache(maxsize=6000)
def F(p,a,z):
    # Sum signed shells on a common integer scale.
    need(A<=a<=B and z>0)
    x=a.numerator**2*z.denominator**2
    y=9*z.numerator**2*a.denominator**2
    d=(9*a.denominator**2*z.denominator**2)**p*precision
    n=sum(b*d//((x*q+y)**p) for q,b in C)
    return pad((Q(n,K*precision),Q(n+len(C),K*precision)),tail(p))

def T(a,z):
    return scale(F(3,a,z),2)

def G(a,z):
    return sub(T(a,z),F(6,a,z))

def box(p,a,b,z,Z):
    # a <= side <= b, z <= height <= Z. Monotonicity in z/side.
    return (F(p,a,Z)[0]*(a/b)**(2*p), F(p,b,z)[1]*(b/a)**(2*p))

def Gbox(a,b,z,Z):
    return sub(scale(box(3,a,b,z,Z),2),box(6,a,b,z,Z))

def second(a,b):
    f,g,p,q=(box(k,a,b,2*L,2*U) for k in (3,4,6,7))
    # derivative of G(a,2l) w.r.t. side and l, respectively
    dz=q[0]-g[1]
    da=p[0]-f[1]-(2*U)**2*(q[1]-g[0])
    need(dz>0 and da>0)
    return 12*da/b,48*L*dz

def major(k):
    # sum (k+n)^2 t^n, n>=0
    return k*k/(1-t)+2*k*t/(1-t)**2+t*(1+t)/(1-t)**3

f3=Q('.0003')        # F3(3l)
f4=Q('.00027')       # F4(3l)
f44=Q('.0000015')    # F4(4l)
cut=Q('1.2')

def constants(parts=96):
    need(3*Q('1.74')**-2<1 and 4*Q('3.1')/(Q('1.74')*B)>7)
    need(sum((7*H)**j/fac(j) for j in range(16))>1/t)
    low={}
    def keep(key,w):
        low[key]=min(low.get(key,w),w)
    for i in range(parts):
        a,b=A+(B-A)*i/parts,A+(B-A)*(i+1)/parts
        def h(p,z):
            return box(p,a,b,z,z)
        def g(z):
            return Gbox(a,b,z,z)
        da,dl=second(a,b)
        keep('d_side G2',da)
        keep('d_min_height G2',dl)
        keep('G(1.2)',g(cut)[0])
        keep('-T(1.2)',-2*h(3,cut)[1])
        keep('G(3l)',Gbox(a,b,3*L,3*U)[0])
        keep('-G(1.2+L)',-g(cut+L)[1])
        keep('-F3(3L)',-h(3,3*L)[1])
        keep('-F4(3L)',-h(4,3*L)[1])
        need(h(4,3*L)[0]>0 and h(7,3*L)[1]>0)
        keep('-F7/F4(3L)',-h(7,3*L)[1]/h(4,3*L)[0])
        keep('F4(1.84)',h(4,Q('1.84'))[0])
        keep('-F4(4L)',-h(4,4*L)[1])
        keep('-T(4L)',-2*h(3,4*L)[1])
        keep('F4-F7(1.52)',h(4,Q('1.52'))[0]-h(7,Q('1.52'))[1])
        keep('-G(1)',-g(Q(1))[1])
        keep('-T(1.1857)',-2*h(3,Q('1.1857'))[1])
        # Adaptive refinement for the older height interval only.
        def old(x,y,depth):
            v=Gbox(x,y,Q('1.66'),Q('1.66'))[0]-Gbox(x,y,Q('2.28'),Q('2.28'))[1]
            v-=10*t*t*box(3,x,y,Q('2.28'),Q('2.28'))[1]
            if v>Q('.000415') or depth==0:
                return v
            m=(x+y)/2
            return min(old(x,m,depth-1),old(m,y,depth-1))
        keep('old box',old(a,b,5))
    goals={'d_side G2':Q('.08'),'d_min_height G2':Q('.4'),
           'G(1.2)':Q('.008'),'-T(1.2)':-Q('.055'),
           'G(3l)':Q('.000315'),'-G(1.2+L)':-Q('.00026'),
           '-F3(3L)':-f3,'-F4(3L)':-f4,'-F7/F4(3L)':-Q('.35'),
           'F4(1.84)':Q('.00004'),'-F4(4L)':-f44,'-T(4L)':-Q('.000005'),
           'F4-F7(1.52)':0,'old box':Q('.000415'),'-G(1)':Q('.17'),'-T(1.1857)':-Q('.06')}
    need(A==Q('.96') and B==Q('.99') and parts==96)
    print('closed side intervals',parts,'from',A,'to',B)
    for k,v in low.items():
        print(k,out(v,v),v>goals[k])
    need(all(v>goals[k] for k,v in low.items()),'inadequate side bounds')

def inequalities():
    print('G2 at diagonal corners',out(*G(A,2*L)),out(*G(B,2*U)))
    need(G(A,2*L)[0]>Q('.00033') and G(B,2*U)[1]<Q('.007'))
    # Checks for the two alternatives in the shared four-step argument.
    s=Q('.0025')
    for l in [L,U]:
        both=add(G(A,2*l),scale(G(A,3*l),-1),G(A,4*l+2*s),scale(T(A,5*l),-5))
        missing=add(G(A,2*l),scale(add(G(A,3*l),G(A,3*l+s)),-Q(1,2)),scale(T(A,5*l),-5))
        print('four-step at',l,'both',out(*both),'other',out(*missing))
        need(missing[0]>0 and (both[0]>0 if l==U else both[1]<0))
    need(t+5*t**3<Q('.1') and (4-2*t*t)/(1-t*t)**2<5)
    # Full all-equal sequence ABC-alt. Control its derivatives.
    da=12/A*(3*f3/(1-t)+U**2*f4*major(3))
    dl=12*U*f4*major(3)
    extra=5*12/A*(f3+25*U**2*f4)*t**2
    need(da+extra<Q('.025') and dl<Q('.02'))
    # Interior and boundary estimates on maximal runs.
    loss=12*U*f44*major(4)
    gain=36*L*Q('.65')*Q('.00004')
    edge=Q('.000005')*3*(2/(1-t)+t/(1-t)**2)
    need(2*cut-L<Q('1.84'))
    need(loss<Q('.00018') and gain>Q('.00052'))
    need(gain-loss>Q('.00034'))
    need(edge<Q('.000032') and Q('.000315')-Q('.00026')-edge>Q('.00002'))
    need(Q('.1')-(1/(1-t)**2-1)>Q('.05'))
    print('bound d_side incl extra, d_height',out(da+extra,da+extra),out(dl,dl))
    print('gain,loss,edge',out(gain,gain),out(loss,loss),out(edge,edge))

def abc(a,h):
    # Nonzero coefficients only for k=2,3,4 mod 6.
    need(h>=H and G(a,2*h)[0]>0)
    v=add(*(scale(G(a,k*h),1 if k%2==0 else -1) for k in (2,3,4,8,9,10)))
    return pad(v,T(a,4*h)[1]*t**10/(1-t))

def crossing():
    for h,sgn in [(H,-1),(Q('.5618'),-1),(L,-1),(U,1),(Q('.5619'),1),(Q('.8'),1)]:
        v=abc(A,h)
        print('ABC',h,out(*v,18))
        need(scale(v,sgn)[0]>0)
    n=10**15
    left,right=int(L*n),int(U*n)
    while right>left+1:
        m=(left+right)//2
        lo,hi=abc(A,Q(m,n))
        if hi<0:
            left=m
        elif lo>0:
            right=m
        else:
            raise ArithmeticError('ambiguous last digit')
    need(left==561807233054251 and right==left+1)
    for b,sgn in [(left,-1),(right,1)]:
        interval=abc(A,Q(b,n))
        print('endpoint',b,'/1e15',out(*interval,20))
        need(scale(interval,sgn)[0]>0)

def mean_examples():
    h=Q('.5618')
    N=100000
    need(h+Q(10,N)==Q('.5619') and N%3==1 and N%2==0)
    fee=T(A,2*h)[1]*(2-t)/(1-t)**2
    coarse=pad(abc(A,h),fee/N)
    print('exceptional gap',out(fee,fee),'bound',out(*coarse))
    need(coarse[1]<0)
    # Exact occurrence counts for the first ten separations.
    v=Q(0),Q(0)
    for k in (2,3,4,8,9,10):
        # 0 < G(kh+10) <= T(kh)*exp(-70) < T(kh)*2^-70
        large=(Q(0),T(A,k*h)[1]/2**70)
        p=Q(k,N)
        piece=add(scale(G(A,k*h),1-p),scale(large,p))
        v=add(v,scale(piece,1 if k%2==0 else -1))
    fine=pad(v,T(A,4*h)[1]*t**10/(1-t))
    need(fee<Q('.179676'))
    print('exact counts N=100000',out(*fine,18))
    need(coarse[0]<fine[0]<fine[1]<coarse[1])
    # Three heights 1/2, 1/2, b>=0.6857.
    need((1+Q('.6857'))/3==Q('.5619'))
    need(sum(Q(7,2)**j/fac(j) for j in range(16))>30)
    need(Q('1.6857')>3*U)
    upper=(-Q('.17')+2*Q('.06'))/3+2*f3*Q(30,29)
    print('three-step uniform upper',out(upper,upper))
    need(upper<-Q('.016'))

def small_words():
    # Finite combinatorial regression. Count k=2,3 across short periods.
    from itertools import product
    total=0
    for n in range(1,10):
        for w in product((-1,1),repeat=n):
            d=[w[i]==w[(i+1)%n] for i in range(n)]
            def c(i,k):
                return int(k%2==0)-int(sum(w[(i+j)%n] for j in range(k))%3==0)
            for i in range(n):
                need(c(i,2)==int(d[i]))
                need(c(i,3)==-int(d[i] and d[(i+1)%n]))
                if all(d[(i+k)%n] for k in range(3)):
                    need(c(i,4)==1)
            for k in range(2,15):
                v=sum(c(i,k) for i in range(n))
                need(abs(v)<=(k-1)*sum(d))
                need(6*v==sum(c(i,k) for i in range(6*n)))
            total+=1
    print('periodic word controls',total)
    for w,hs,sgn in [((1,-1,1),(H,),1),((1,),(H,Q('.5618')),-1)]:
        seq=6*len(w)*len(hs)
        v=Q(0),Q(0)
        for i in range(seq):
            z=Q(0)
            r=0
            for k in range(1,11):
                z+=hs[(i+k-1)%len(hs)]
                r+=w[(i+k-1)%len(w)]
                c=int(k%2==0)-int(r%3==0)
                if c:
                    v=add(v,scale(G(A,z),Q(c,seq)))
        v=pad(v,T(A,4*H)[1]*t**7/(1-t))
        print('control',w,hs,out(*v,18))
        need(scale(v,sgn)[0]>0)

if __name__=='__main__':
    need(3*Q('.58')**2>1 and len(C)==767 and tail(3)<Q('9.554e-18'))
    print('R,M,shells',R,M,len(C))
    for p in [3,4,6,7]:
        print('tail',p,out(0,tail(p),22))
    constants()
    inequalities()
    crossing()
    mean_examples()
    small_words()

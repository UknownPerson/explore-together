"""Bounds for the best isotropic scale at each fixed shape; standard library."""
from fractions import Fraction as Q
from math import factorial
from collections import Counter
from functools import lru_cache
# registry.py is our own companion. -I omits the script directory.
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from registry import A,F,T,need,out,add,scale,pad

def moments(H,R,words):
    # Horizontal spacing .96, height H/4000, cutoff R in physical units.
    h=Q(H,4000)
    rho=Q(1,4)
    need(h>2*rho and A>2*rho)
    span=2*R
    need(Q(3,4)*A**2*(span+1-Q(1,3))**2>R*R)
    limit=(4000*R)**2
    unit=10**22
    D=4000**6
    tables=[]
    for b in (0,1):
        c=Counter()
        for i in range(-span,span+1):
            for j in range(-span,span+1):
                x,y=3*i+b,3*j+b
                s=1280**2*(x*x+x*y+y*y)
                if s<=limit:
                    c[s]+=1
        tables.append(c)
    @lru_cache(None)
    def row(k,b):
        p=q=n=0
        for s,count in tables[b].items():
            x=s+(k*H)**2
            if 0<x<=limit:
                v=x**3
                p+=count*D**2*unit//(v*v)
                q+=count*D*unit//v
                n+=1
        return p,q,n
    def tail(p):
        return 3/(2*rho**3*(p-3)*(R-rho)**(p-3))
    need(all((w is None)==(words[0] is None) for w in words))
    rho=Q(1,4) if words[0] is None else Q('.39')
    need(2*rho<A and rho<h and (words[0] is None or 4*rho*rho<h*h+A*A/3))
    print('R',R,'rho',rho,'tail 12,6',out(0,tail(12)),out(0,tail(6)))
    last=None
    for word in words:
        period=1 if word is None else len(word)
        x=y=n=0
        for k in range(4000*R//H+1):
            for i in range(period):
                if word is None:
                    shift=int(k==1)
                else:
                    shift=int(sum(word[(i+j)%period] for j in range(k))%3!=0)
                a,b,m=row(k,shift)
                w=1 if k==0 else 2
                x+=w*a
                y+=w*b
                n+=w*m
        l,v,e=[Q(s,2*period*unit) for s in (x,y,n)]
        r,z=l+e+tail(12),v+e+tail(6)
        if word is None:
            print('M6 upper envelope',h,out(v,z))
            need(z<(Q(22) if H==2160 else Q(20)))
        else:
            lo,hi=-z**2/l,-v**2/r
            print('word',word,'fixed',out(l-2*z,r-2*v),'opt',out(lo,hi))
            need(l-2*z>Q('17.84') and lo>-7 and (last is None or last<lo))
            last=hi

def all_words():
    t=Q(1,40)
    h0=Q('.54')
    need(sum((7*h0)**j/factorial(j) for j in range(16))>40)
    loss=1/(1-t)**2-1
    # Single aspect used for the three explicit energy intervals.
    h=Q('.56175')
    low=3/(h*h+A*A/3)**6
    need(low>50 and F(6,A,2*h)[1]<T(A,2*h)[0])
    cost=Q(3,5)-(Q(50,49)**2-1)
    need(cost>Q('.55'))
    print('single shape M12 lower, normalized cost',out(low,low),out(cost,cost))
    # All shapes in the band; after a common preliminary rescaling to a=.96.
    tests=[]
    for n in range(54,97):
        h=Q(n,100)
        lower=3/A**12
        if n<96:
            r=Q(11,10)*(h+Q('.01'))
            lower+=3/(r*r+A*A/3)**6
        ratio=F(6,A,2*h)[1]/T(A,2*h)[0]
        need(T(A,2*h)[0]>0 and ratio>0)
        need(22*ratio/lower+loss<Q('.98'))
        tests.append((22*ratio/lower,n))
    top,n=max(tests)
    need(len(tests)==43 and n==71 and tests[-1][1]==96)
    print('cells closed/unbounded',len(tests)-1,1,'unbounded upper',out(tests[-1][0],tests[-1][0]))
    print('band worst upper, cell index',out(top,top),n)
    print('loss, normalized net',out(loss,loss),out(1-top-loss,1-top-loss))
    need(top<Q('.93') and loss<Q('.053') and 1-top-loss>Q('.02'))


def uneven():
    # At the optimum of alt, an isolated compressed two-step defect can win.
    N=1001
    h,H=5619,9600
    short=Q(h,10000)
    need(N%2==1 and Q(H,10000)==A and short>Q(1,2))
    R=52
    top=R*10000//h
    need(top+1<N and Q(3,4)*A*A*(2*R)**2>R**2)
    signs=[1]+[1 if j%2 else -1 for j in range(1,N)]
    need([j for j in range(N) if signs[j]==signs[(j+1)%N]]==[0])
    need(sum(signs)==1)
    # Exact shell and occurrence counts for the ALT reference only.
    D=10000**6
    precision=10**22
    total6=total12=err=0
    for k in range(top+1):
        shift=k%2
        shells=Counter()
        for m in range(-2*R,2*R+1):
            for n in range(-2*R,2*R+1):
                x,y=3*m+shift,3*n+shift
                shells[(x*x+x*y+y*y)*3200**2]+=1
        patterns=[(0,N)] if not k else [(0,N-k-1),(1,2),(2,k-1)]
        seen=Counter(sum((i+r)%N<2 for r in range(k)) for i in range(N))
        need(all(seen[j]==count for j,count in patterns) and sum(c for _,c in patterns)==N)
        for j,count in patterns:
            z=k*H-j*(H-h)
            w=count*(1 if k==0 else 2)
            if w==0:
                continue
            for r,c in shells.items():
                s=r+z*z
                if 0<s<=(R*10000)**2:
                    total6+=w*(c*precision*D//s**3)
                    total12+=w*(c*precision*D**2//s**6)
                    err+=w
    rho=Q('.39')
    need(4*rho*rho<short*short+A*A/3 and 2*rho<A and rho<short)
    def tail(p):
        return 3/(2*rho**3*(p-3)*(R-rho)**(p-3))
    a,b,e=[Q(x,2*N*precision) for x in (total6,total12,err)]
    c,d=a+e+tail(6),b+e+tail(12)
    print('uneven ALT M6,M12',out(a,c),out(b,d))
    y=a/d
    print('uneven ALT y',out(y,c/b))
    need(y>Q('1.10') and c/b<Q('1.11'))
    r=F(6,A,2*short)[0]/T(A,2*short)[1]
    need(F(6,A,2*short)[1]<T(A,2*short)[0] and r>Q('.995'))
    need(T(A,2*short)[0]>Q('.08'))
    cost=1-y*r+(Q(50,49)**2-1)
    need(cost<0)
    upper=cost*y*T(A,2*short)[0]/N
    print('uneven ratio lower, scaled energy delta upper',out(r,r),out(upper,upper))
    need(upper<-Q('.0000055'))
    exact_loss(N,signs,short,a,b,c,d)


def exact_loss(N,signs,h,x,y,X,Y):
    # Independent check of the defect via all 6N starts, keeping 12 separations.
    # u, v mean alt minus competitor moments. All energy deltas have opposite order.
    size=6*N
    ref=[0]
    pat=[0]
    high=[0]
    for i in range(size+12):
        ref.append((ref[-1]+(1 if i%2==0 else -1))%3)
        pat.append((pat[-1]+signs[i%N])%3)
        high.append(high[-1]+(5619 if i%N in (0,1) else 9600))
    need(ref[size]==pat[size]==0 and pat[N]==1)
    pieces=[]
    for k in range(2,13):
        bins=Counter()
        for i in range(size):
            c=int(ref[i]==ref[i+k])-int(pat[i]==pat[i+k])
            if c:
                bins[high[i+k]-high[i]]+=c
        target={} if k%2 else {11238+9600*(k-2):6*(k//2)}
        need(dict(bins)==target)
        for z,m in bins.items():
            pieces.append((Q(z,10000),Q(m,size)))
    print('moment counts per N',[(str(z),int(m*N)) for z,m in pieces])
    t=Q(1,50)
    def delta(p):
        v=add(*(scale(F(p,A,z),weight) for z,weight in pieces))
        rem=F(p,A,2*h)[1]*t**11*(12/(1-t)+t/(1-t)**2)/N
        return pad(v,rem)
    (u,U),(v,V)=delta(3),delta(6)
    lo,hi=x/Y,X/y
    need(0<u<=U<v<=V<y and lo*v>U)
    raw=(2*u-V,2*U-v)
    joint=(2*u*lo-V*hi**2,2*U*hi-v*lo**2)
    opt=(joint[0]-(V*hi-u)**2/(y-V),joint[1]-(v*lo-U)**2/(Y-v))
    need(raw[0]>0 and opt[1]<joint[1]<0 and opt[0]<=opt[1])
    print('u,v',out(u,U,19),out(v,V,19))
    print('fixed delta',out(*raw,19))
    print('common alt optimum delta',out(*joint,19))
    print('separately optimized delta',out(*opt,19))

if __name__=='__main__':
    moments(2160,14,[None])
    moments(2247,16,[None])
    moments(2247,54,[(1,-1),(1,-1,1),(1,)])
    all_words()

    uneven()

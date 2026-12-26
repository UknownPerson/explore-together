"""Finite checks around the threshold. Do not infer the theorem from this grid."""
from collections import Counter
from itertools import product
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from registry import A,B,L,U,T,G,add,pad,scale,need,out,t,cut

J=13
r=Q(561807233054252,10**15)
unit=Q(1,10**15)
far=Q(10**6)
heights=(r,U,cut-r,cut-r+unit,Q('.76'),far)
need(2*r<cut and min(heights)==r and r> L and r<U)
need(cut-r+r==cut and cut-r+r+unit>cut)

@lru_cache(None)
def value(a,z):
    if z>=far:
        need(t**60<Q(1,10**100) and z>=2*L+60*L)
        return Q(0),t**60
    return G(a,z)

def diff(a,w,h):
    n=len(h)
    same=tuple(i for i in range(n) if w[i]==w[(i+1)%n])
    # Count on the infinite unfolding, even when k > n.
    patches=Counter()
    for i in range(n):
        s=z=0
        for step in range(i,i+J):
            s+=w[step%n]
            z+=h[step%n]
            k=step-i+1
            patches[z]+=int(k%2==0)-int(s%3==0)
    terms=add(*(scale(value(a,z),Q(m,n)) for z,m in patches.items() if m))
    if not same:
        need(terms==(0,0))
        return (0,0),'alternate'
    v=pad(terms,t**(J-1)/(1-t))
    if v[0]>0:
        return v,'positive'
    if v[1]<0:
        return v,'negative'
    # Do not claim positivity from a straddling interval.
    need(all(h[i]+h[(i+1)%n]>=far for i in same))
    need(far>cut and Q('.1')-(1/(1-t)**2-1)>Q('.05'))
    return v,'long-defect lemma'

def run():
    allcases=Counter()
    for a in [A,Q('.975'),B]:
        need(G(a,2*L)[0]>0 and T(a,2*L)[1]<1)
        for n in (1,2,3):
            seen=Counter()
            for w in product((-1,1),repeat=n-1):
                for h in product(heights,repeat=n):
                    interval,kind=diff(a,(1,)+w,h)
                    need(kind!='negative')
                    seen[kind]+=1
            print('a',a,'p',n,'positive,alternate,analytic',seen['positive'],seen['alternate'],seen['long-defect lemma'])
            allcases.update(seen)
    need(allcases==Counter({'positive':2040,'alternate':108,'long-defect lemma':678}))
    print('total',sum(allcases.values()),'positive 2040, alternate 108, by lemma 678')
    for h,kind in [(r-unit,'negative'),(r,'positive')]:
        v,c=diff(A,(1,),(h,))
        need(c==kind)
        print('15-place endpoint',h,c,out(*v,21))
    for w,h in [((1,1,1),(r,cut-r,r+unit)),((1,1,-1),(r,r,far)),((1,1,-1),(far,r,r))]:
        v,c=diff(A,w,h)
        print('cut or extreme',w,tuple(str(z) for z in h),c,out(*v,21))

if __name__=='__main__':
    run()

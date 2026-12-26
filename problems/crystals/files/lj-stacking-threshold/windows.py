"""Discrete checks of the allocation proof. No energies used. Standard Python."""
from itertools import product

def check(x):
    if not x:
        raise ArithmeticError('count')

def runs(d):
    i=0
    while i<len(d):
        if d[i]!='S':
            i+=1
            continue
        j=i+1
        while j<len(d) and d[j]=='S':
            j+=1
        yield i,j
        i=j

def trial(d):
    # A defect may be short S, long L, or absent X. Reflection fixes the first sign.
    sign=[1]
    for c in d:
        sign.append(sign[-1]*(-1 if c=='X' else 1))
    n=len(sign)
    label=[0]
    for x in sign:
        label.append((label[-1]+x)%3)
    groups=list(runs(d))
    for k in range(2,n+1):
        pure=[0]*len(groups)
        cross=[0]*len(groups)
        left=[0]*len(groups)
        right=[0]*len(groups)
        charged=[0]*len(d)
        for i in range(n-k+1):
            e=i+k-1
            cost=int(k%2==0)-int(label[i]==label[i+k])
            # The k steps have indices [i,e]. Their two-step starts are [i,e).
            window=d[i:e]
            for g,(l,r) in enumerate(groups):
                hit=max(i,l)<min(e,r)
                check(hit==any(l<=j<r for j in range(i,e)))
                if hit and i<l:
                    check(l-k+2<=i<=l-1)
                    left[g]+=1
                if hit and e>r:
                    check(r-k+2<=i<=r-1)
                    right[g]+=1
            if 'S'*len(window)==window:
                which=next(g for g,(l,r) in enumerate(groups) if l<=i and e<=r)
                pure[which]+=1
                check(cost==int(k%2==0)-int(k%3==0))
            elif cost<0:
                if k==3:
                    check('X' not in window)
                    for j in range(i,e):
                        if d[j]=='S':
                            g=next(g for g,(l,r) in enumerate(groups) if l<=j<r)
                            cross[g]+=1 # half units
                        else:
                            charged[j]+=1
                elif 'L' in window:
                    charged[d.index('L',i,e)]+=1
                else:
                    check('S' in window)
                    for g,(l,r) in enumerate(groups):
                        if l<e and i<r:
                            cross[g]+=1
            elif k==2:
                check(cost==int(window[0]=='L'))
        check(max(charged,default=0)<=k-1)
        for g,(l,r) in enumerate(groups):
            m=r-l
            check(pure[g]==max(0,m-k+2))
            check(max(left[g],right[g])<=k-2)
            check(cross[g]<=2*(k-2))
            if k==3:
                check(m-pure[g]==1)
            if k>=3 and m>=2:
                for step in range(l,r+1):
                    check(1<=sum(i<=step<i+3 for i in range(l,r-1))<=3)
                    check(sum(i<=step<i+k for i in range(l,r-k+2))<=k)

def counterexample():
    w='+++-++++'
    # Units of 1/100. All heights 57, so 2*h=114<120.
    check(57*10000>561808 and 2*57<120)
    types=''.join('S' if a==b else 'X' for a,b in zip(w,w[1:]))
    check(list(runs(types))==[(0,2),(4,7)])
    trial(types)
    l,r=list(runs(types))[-1]
    wrong=[]
    complete=[]
    k=5
    for i in range(4):
        e=i+k-1
        signed=2*w[i:i+k].count('+')-k
        c=int(k%2==0)-int(signed%3==0)
        check(c==-1)
        if max(l,i)<=min(r,e):
            wrong.append(i)
        if max(l,i)<min(r,e):
            complete.append(i)
        print('counterexample',w,i,'coefficient',c,'shared two-step starts',
              list(range(max(l,i),min(r,e))))
    print('starts if one shared step',wrong,'if full defect',complete,'limit',k-2)
    check(wrong==[0,1,2,3] and complete==[1,2,3] and len(complete)==k-2)

def repeat():
    tests=0
    for n in range(1,7):
        for w in product((-1,1),repeat=n):
            f=[w[i]==w[(i+1)%n] for i in range(n)]
            prefix=[0]
            for i in range(14*n+9):
                prefix.append(prefix[-1]+w[i%n])
            for k in range(2,12*n+8):
                hits=[0]*n
                for start in range(n):
                    active=(k%2==0)!=((prefix[start+k]-prefix[start])%3==0)
                    seen=False
                    for j in range(start,start+k-1):
                        if f[j%n]:
                            hits[j%n]+=1
                            seen=True
                    check(not active or seen)
                check(hits==[(k-1)*int(x) for x in f])
                tests+=1
    check(tests==8460)
    print('physical multiplicity tests',tests)

if __name__=='__main__':
    counterexample()
    total=0
    for n in range(1,11):
        for w in product('SLX',repeat=n-1):
            trial(''.join(w))
            total+=1
    check(total==29524)
    print('finite step counts 1..10 under reflection, all defect classes',total)
    repeat()

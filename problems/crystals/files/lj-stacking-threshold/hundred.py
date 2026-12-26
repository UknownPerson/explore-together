"""Optional 100-place endpoint check, integer fixed-point, standard Python.
Candidate pair supplied by the team's independent reviewer. No root search.
The proof uses the same thermal-kernel decay as the main text.
"""
from fractions import Fraction as Q
from math import comb, factorial

BASE = 10**100
LEFT = 5618072330542514479220371104611549532069145414403140422940985947705292202652616196116785425505757564
R, M, LAST = 160, 60, 67
K = 2*3**(M-1)
D = 10**132
A = Q(24,25)

def require(ok):
    if not ok:
        raise ArithmeticError('failed endpoint check')

def spatial(p):
    d = 2*(p+M)
    e = Q(1,2)+M*Q('.58')
    b = R-Q(1,2)-e
    require(b>0 and 3*Q('.58')**2>1)
    return (A**(-2*p)*Q(factorial(d-1),factorial(2*p-1)*K*3**M)
            *Q(8,d-2)*(1+e/b)*b**(2-d))

def centers():
    # Interchanging i and j preserves every term. Sign reversal pairs
    # opposite translations only AFTER summing over the full center disk.
    c = {}
    total = 0
    shifts = [(u,3*u*u,(-1 if u%2 else 1)*comb(2*M,M+u)*(2 if u else 1))
              for u in range(M+1)]
    for i in range(-2*R,2*R+1):
        for j in range(-2*R,i+1):
            r = i*i+i*j+j*j
            if r>R*R:
                continue
            multiplicity = 1 if i==j else 2
            total += multiplicity
            b = 9*r
            t = 9*(i+j)
            for u,v,w in shifts:
                q = b+t*u+v
                c[q] = c.get(q,0)+multiplicity*w
    require(sum(c.values())==0 and c[0]==K and min(c)==0)
    require(sum(map(abs,c.values()))<=total*4**M)
    require(BASE*BASE % 625 == 0 and A*A/9==Q(64,625))
    return total,[(q*64*(BASE*BASE//625),w) for q,w in c.items() if w]

def display(x,y,n):
    return x*10**n//1, -((-y*10**n)//1)

def run():
    require(LEFT//10**85==561807233054251 and LEFT+1 < 561807233054252*10**85)
    require(LEFT*10**6>561807*BASE)
    require(sum((7*Q('.561807'))**i/factorial(i) for i in range(16))>50)
    # z>=1, rho=.48.  T(z) <= twice the aligned plane sum.
    rho = A/2
    require((1+rho)**6/rho**2 < 64)
    vertical = Q(64*50,49*50**(LAST-1))
    count,shells = centers()
    mass = sum(abs(w) for _,w in shells)
    noise = Q(9*mass,K*D)
    plane = 2*spatial(3)+spatial(6)
    print('radius, difference order, centers, shells',R,2*M,count,len(shells))
    print('upper bounds in 1e-120: spatial per plane, rounding per plane, vertical',
          *(display(0,q,120)[1] for q in (plane,noise,vertical)))
    reciprocal = D*BASE*BASE
    for n,sgn in [(LEFT,-1),(LEFT+1,1)]:
        result = 0
        used = 0
        for k in range(2,LAST+1):
            sign = int(k%2==0)-int(k%3==0)
            if not sign:
                continue
            s = (n*k)**2
            require(s>BASE*BASE)
            used += 1
            acc = 0
            for x,w in shells:
                v = reciprocal//(x+s)
                u = v**3//(D*D)
                acc += w*(2*u-u*u//D)
            result += sign*acc
        est = Q(result,K*D)
        error = used*(plane+noise)+vertical
        print('h = 0.'+str(n),'B in 1e-112',*display(est-error,est+error,112))
        require(sgn*est>error and error<Q(1,10**104))
if __name__=='__main__':
    run()

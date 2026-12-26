import mpmath as mp, lat
lat.set_precision(30, 1200)
f=mp.mpf; t=f(1)/50
G=lat.G; T=lat.T
def e1(a,u): return G(a,2*u)-G(a,3*u)+G(a,4*u+f('0.005'))-5*T(a,5*u)
def e2(a,u): return G(a,2*u)-(G(a,3*u)+G(a,3*u+f('0.0025')))/2-5*T(a,5*u)
def st1(a): return G(a,f('1.66'))-G(a,f('2.28'))-5*t*t*T(a,f('2.28'))
As=[f('0.96')+f('0.0005')*i for i in range(61)]
for name,fn in [('crit1 u=0.561808 (claim >2.5591e-7)',lambda a:e1(a,f('0.561808'))),
                ('crit2 u=0.561808 (claim >1.2727e-6)',lambda a:e2(a,f('0.561808'))),
                ('crit1 u=0.561807 at 0.96 (claim <0)',None),
                ('St1 increment (claim >0.000415)',st1)]:
    if fn is None:
        print(name, mp.nstr(e1(f('0.96'),f('0.561807')),10), ' crit2:', mp.nstr(e2(f('0.96'),f('0.561807')),10)); continue
    v=[fn(a) for a in As]
    i=min(range(len(v)),key=lambda j:v[j])
    mono=all(v[j]<v[j+1] for j in range(len(v)-1))
    print(name,'min',mp.nstr(v[i],12),'at a=',mp.nstr(As[i],5),'max',mp.nstr(max(v),8),'increasing in a:',mono)
# St1: the actual worst-case of the bounded quantity must also respect decay factor used; check 5t^2 T(2.28) >= sum_{k>=5, odd} (k-1)... crude: compare with direct sum of T(k*0.76)*(k-1) for odd k>=5
for a in (f('0.96'),f('0.99')):
    direct=sum((k-1)*T(a,k*f('0.76')) for k in range(5,40,2))/2
    print('a',a,'5t^2T(2.28)=',mp.nstr(5*t*t*T(a,f('2.28')),6),' sum_{odd k>=5}(k-1)T(0.76k)/2=',mp.nstr(direct,6))

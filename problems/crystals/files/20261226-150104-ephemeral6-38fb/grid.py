import numpy as np, search as s
F=s.F; G=s.G; T=lambda a,z:2*F(3,a,z)
L,U=0.561807,0.561808; l0=0.5618072330542514
As=np.linspace(0.96,0.99,61); ls=np.linspace(L,U,5)
def B(a,l,K=14): return sum(((k%2==0)-(k%3==0))*G(a,k*l) for k in range(2,K+1))
chk={}
def rec(name,vals,ok): chk[name]=(min(vals),max(vals),all(ok))
v=[(G(a,2*l)) for a in As for l in ls]; rec('0.00033<G(2l)<0.007',v,[0.00033<x<0.007 for x in v])
v=[G(a,1.2) for a in As]; rec('G(1.2)>0.008',v,[x>0.008 for x in v])
v=[T(a,1.2) for a in As]; rec('T(1.2)<0.055',v,[x<0.055 for x in v])
v=[G(a,3*l) for a in As for l in ls]; rec('G(3l)>0.000315',v,[x>0.000315 for x in v])
v=[G(a,1.2+L) for a in As]; rec('G(1.2+L)<0.00026',v,[x<0.00026 for x in v])
v=[F(3,a,3*L) for a in As]; rec('F3(3L)<0.0003',v,[x<0.0003 for x in v])
v=[F(4,a,3*L) for a in As]; rec('F4(3L)<0.00027',v,[x<0.00027 for x in v])
v=[F(7,a,3*L)/F(4,a,3*L) for a in As]; rec('F7/F4(3L)<0.35',v,[x<0.35 for x in v])
v=[F(4,a,1.84) for a in As]; rec('F4(1.84)>0.00004',v,[x>0.00004 for x in v])
v=[F(4,a,4*L) for a in As]; rec('F4(4L)<1.5e-6',v,[x<1.5e-6 for x in v])
v=[T(a,4*L) for a in As]; rec('T(4L)<5e-6',v,[x<5e-6 for x in v])
v=[G(a,1.0) for a in As]; rec('G(1)<-0.17',v,[x<-0.17 for x in v])
v=[T(a,1.1857) for a in As]; rec('T(1.1857)<0.06',v,[x<0.06 for x in v])
v=[F(4,a,1.52)-F(7,a,1.52) for a in As]; rec('F4>F7 at 1.52',v,[x>0 for x in v])
# derivatives by central differences
e=1e-6
v=[(G(a+e,2*l)-G(a-e,2*l))/(2*e) for a in As for l in ls]; rec('dG/da(2l)>0.08',v,[x>0.08 for x in v])
v=[(G(a,2*(l+e))-G(a,2*(l-e)))/(2*e) for a in As for l in ls]; rec('dG/dl(2l)>0.4',v,[x>0.4 for x in v])
v=[B(a,l0) for a in As]; rec('B(a,l0)>=0, a in [0.96,0.99]',v,[x>-1e-15 for x in v])
v=[B(a,l0) for a in As[1:]]; rec('B(a,l0)>0 for a>0.96',v,[x>0 for x in v])
for k,(lo,hi,ok) in chk.items(): print('%-32s min %.9g max %.9g %s'%(k,lo,hi,ok))

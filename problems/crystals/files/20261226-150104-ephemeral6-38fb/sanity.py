import numpy as np, mpmath as mp, lat
# brute-force real-space check of S_p and F_p
a=0.96; z=1.2
R=400
m=np.arange(-R,R+1)
M,N=np.meshgrid(m,m,indexing='ij')
X=a*(M+0.5*N); Y=a*(np.sqrt(3)/2)*N
w=np.array([a*0.5, a*np.sqrt(3)/6])
for p in (3,6):
    s0=((X**2+Y**2+z*z)**-p); s1=(((X+w[0])**2+(Y+w[1])**2+z*z)**-p)
    rad=np.sqrt(X**2+Y**2); mask=rad<R*a*0.8
    f_bf=(s0[mask].sum()-s1[mask].sum())
    print(p,'F brute',f_bf,' poisson',mp.nstr(lat.F(p,a,z),15))
# full sum S_3 with continuum tail correction
p=3; mask=rad<R*a*0.8; Rc=R*a*0.8
A=a*a*np.sqrt(3)/2
s=((X**2+Y**2+z*z)**-3)[mask].sum()+np.pi/(A*(p-1))*(Rc**2+z*z)**(1-p)
print('S3 brute+tail',s,' poisson',mp.nstr(lat.S(3,a,z,0),15))
# in-plane epstein check
mask2=(rad>0)&(rad<Rc)
print('inplane6', (rad[mask2]**-6).sum()+2*np.pi/(A*4*Rc**4), mp.nstr(lat.inplane(3,a),15))

import numpy as np, matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid as cum
from scipy.optimize import brentq
h=.674; M=.315; X=1-M; B=.0224/h**2
crit=2.775e11*h*h
def calcul(n,Z):
 z=np.linspace(0,Z,n+1); y=1+z
 E=np.sqrt(M*y**3+X)
 p=y**2.7/(1+(y/2.9)**5.6)/(y*E)
 C=cum(p,z,initial=0);p/=C[-1];C/=C[-1]
 W=-cum((p*y**3)[::-1],z[::-1],initial=0)[::-1]
 D=X/W[0]
 m=(M+D*C)*y**3; v=D*W; H=np.sqrt(m+v)
 tr=brentq(lambda t:np.interp(t,z,m-2*v),0,Z)
 assert abs(H[0]-1)<1e-10
 print(n,Z,W[0],D,D/B,D*crit/5e7,tr,np.max(abs(H/E-1)),z[np.argmax(abs(H/E-1))])
 return z,p,C,W,m,v,H/E
print(crit,X*crit,B,(2*X/M)**(1/3)-1)
for Z in [6,8,12,20,10]:
 for n in [10000,100000]:z,p,C,W,m,v,r=calcul(n,Z)
np.savetxt('histoire.csv',np.c_[z,p,C,W,m,v,r][::100],delimiter=',',header='z,p,C,W,m,X,H_sur_Href')
fig,ax=plt.subplots(1,2,figsize=(7,3.3))
for a in ax:a.grid(alpha=.22);a.set_xlabel('Redshift z')
ax[0].plot(z,v/X,color='#00766c',lw=2.5);ax[0].set_ylabel('X density / present value')
ax[1].plot(z,100*(r-1),color='#904129',lw=2.5);ax[1].set_ylabel('H relative difference (%)')
fig.tight_layout();fig.savefig('test.png',dpi=180)
for i in [0,5000,10000,20000,30000,50000,100000]:print(z[i],v[i]/X,r[i],m[i])
H0=67.4/3.085677581e19
Mpc=3.085677581e22; Ms=1.98847e30; yr=31557600
S=.015*(1+z)**2.7/(1+((1+z)/2.9)**5.6)
tot=cum(S/((1+z)*np.sqrt(M*(1+z)**3+X)*H0*yr),z,initial=0)[-1]
print('stellar mass, required ratio, volume per kg, threshold z',tot,X/W[0]*crit/tot,3*H0*Mpc**3*yr/(Ms*S[0]),(X*crit/5e7)**(1/3)-1)
assert np.allclose(m[::100]+v[::100],(r[::100]**2)*(M*(1+z[::100])**3+X))
print("maximum budget over target",tot*W[0]/(X*crit))
for zs in [2,3]:print("minimum if z <=",zs,X*crit/(1+zs)**3)
assert abs(X/W[0]*crit/tot-3.878915)<1e-5
assert np.min(r)>1-1e-10

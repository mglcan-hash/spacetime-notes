import numpy as np, audit_v2 as v
from scipy.integrate import solve_ivp,quad
from scipy.optimize import minimize_scalar,brentq
from supernova_v2 import table
import matplotlib.pyplot as plt
z,hel,mu,err=table('lcparam_DS17f.txt',usecols=(1,2,4,5)).T
W=np.linalg.inv(table('sys_DS17f.txt')[1:].reshape(40,40)+np.diag(err**2))
Binv=np.linalg.inv(v.C)
c=299792.458
from numpy.polynomial.legendre import leggauss
zz=np.array([.15,.26,.35,.47,.54,.69])
obs=np.array([.156,.273,.397,.556,.642,.868])
se=np.array([.0075,.008,.009,.011,.012,.017])
from functools import lru_cache
def source(z):
 y=1+z
 return v.sfr(z)/(y*np.sqrt(.3*y**3+.7))
S=solve_ivp(lambda t,y:[-source(t)],(10,0),[0],rtol=1e-12,atol=1e-14,dense_output=True).sol
@lru_cache(None)
def hist(shape,data):
 t=np.frombuffer(data,dtype=float).reshape(shape)
 return S(t.ravel())[0].reshape(t.shape)/S(0)[0]
nodes,weights=leggauss(40)
def E(t,m,b):
 X=m*(1+t)**3+1-m
 coeff=(1-m)*(hist(t.shape,t.tobytes()) if linked else 1)
 A=m*(1+t)**3
 for _ in range(25):
  y=coeff*X**b;dx=(X-A-y)/(1-b*y/X);X-=dx
  if np.max(abs(dx))<1e-12:break
 assert min(X.flat)>0 and np.max(abs(X-A-coeff*X**b))<1e-9
 return np.sqrt(X)
def dist(t,m,b):return t/2*(1/E(t[:,None]*(1+nodes)/2,m,b)@weights)
def scores(m,b):
 r=mu-5*np.log10((1+hel)*dist(z,m,b))
 r-=np.sum(W@r)/W.sum()
 D=dist(v.Z,m,b);H=1/E(v.Z,m,b)
 p=np.where(v.TYPE=='M',D,H);p[0]=(v.Z[0]*D[0]**2*H[0])**(1/3)
 res=v.Y-p*(p@Binv@v.Y)/(p@Binv@p)
 return np.array([r@W@r,res@Binv@res])
def fit(b):
 opt=minimize_scalar(lambda m:sum(scores(m,b)),bounds=(.05,.6),method='bounded',options={'xatol':1e-10})
 return opt.fun,opt.x
def profile(b):return fit(b)[0]
def report(b):
 loss,m=fit(b);A=dist(zz,m,b)*E(zz,m,b)
 q=-1+(3*m-(1-m)*linked*source(0)/S(0)[0])/(2*(1-b*(1-m)))
 print('linked b m q0 chi2 SN_BAO void',linked,b,m,q,loss,scores(m,b),sum(((obs-A)/se)**2))
 return m
t=np.linspace(0,2.4,301)
fig,ax=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
linked=False
m0=report(0);ref=E(t,m0,0)
for linked in [False,True]:
 res=minimize_scalar(profile,bounds=(-1,.49),method='bounded')
 m=report(res.x)
 ax[1].plot(t,100*(E(t,m,res.x)/ref-1),lw=2.5,label='Avec formation cumulée' if linked else 'Torsion seule')
 if linked:
  report(0);report(.06841989)
  for delta in [1,3.84]:
   for end in [-1,.49]:
    if profile(end)-res.fun>delta:print(delta,brentq(lambda b:profile(b)-res.fun-delta,res.x,end))
  A=S(t)[0]/S(0)[0];X=E(t,m,res.x)**2
  ax[0].plot(t,A,color='#a34421',lw=2.5,label='Formation cumulée')
  ax[0].plot(t,A*X**res.x,color='#00766b',lw=2.5,label='Terme effectif')
  np.savetxt('histoire.csv',np.c_[t,A,X**.5,A*X**res.x],delimiter=',',header='z,formation,E,terme_relatif')
  for j in [0,1,2.33]:
   F=quad(source,j,10)[0]/quad(source,0,10)[0]
   exact=brentq(lambda w:w-m*(1+j)**3-(1-m)*F*w**res.x,.01,100)
   assert abs(exact-E(np.array([float(j)]),m,res.x)[0]**2)<1e-8
ax[0].set(title='Deux effets se compensent',ylabel='Valeur relative à aujourd’hui')
ax[1].set(title='Expansion normalisée comparée à ΛCDM',ylabel='Écart en %')
for a in ax:a.legend(frameon=False);a.grid(alpha=.2);a.set_xlabel('Décalage vers le rouge z');a.spines[['top','right']].set_visible(False)
fig.savefig('Couplage.png',dpi=180)
import constraint
constraint.test(scores,E,S,source)
print('MF17 sensitivity, same fiducial clock')
def source(z):
 y=1+z
 return v.sfr(z,'MF17')/(y*np.sqrt(.3*y**3+.7))
S=solve_ivp(lambda t,y:[-source(t)],(10,0),[0],rtol=1e-12,atol=1e-14,dense_output=True).sol
hist.cache_clear()
report(res.x)
report(minimize_scalar(profile,bounds=(-1,.49),method='bounded').x)

import numpy as np
from scipy.integrate import solve_bvp,simpson
from scipy.constants import physical_constants as pc
import matplotlib.pyplot as plt
def mass(k):return pc[k+' mass energy equivalent in MeV'][0]
p,n=mass('proton'),mass('neutron')
nuc=np.array([mass(x) for x in ['deuteron','helion','alpha particle']])
free=np.array([p+n,2*p+n,2*p+2*n])
obs=free-nuc
def solve(B,I,R):
 def fun(x,Y):
  f,h=Y;s=np.sin(f)**2
  return np.vstack([h,(-2*x*h-B*np.sin(2*f)*(h*h-1-I*s/(B*x*x)))/(x*x+2*B*s)])
 x=np.geomspace(.0001,R,800)
 k=(np.sqrt(1+8*B)-1)/2
 f=2*np.arctan((np.sqrt(B)/x)**(k+.5))
 sol=solve_bvp(fun,lambda a,b:[a[0]-np.pi,b[0]],x,np.array([f,np.gradient(f,x)]),tol=1e-6,max_nodes=50000)
 assert sol.success
 x=np.geomspace(.0001,R,15001);f,h=sol.sol(x);s=np.sin(f)**2
 E2=simpson(x*x*h*h+2*B*s,x=x)
 E4=simpson(2*B*s*h*h+I*s*s/x**2,x=x)
 return (E2+E4)/(3*np.pi*B),E2/E4,x,f
fig,ax=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
E=[]
for B,I in enumerate([1,5.81,13.58,20.65],1):
 e,r,x,f=solve(B,I,150)
 e0=solve(B,I,75)[0]
 print('B energy virial change',B,e,r,e-e0)
 assert abs(e-e0)<1e-4 and abs(1-r)<1e-4
 E.append(e);ax[0].plot(x,f/np.pi,label=f'B = {B}')
raw=np.mean([p,n])*np.arange(2,5)*(1-np.array(E[1:])/E[0])
eta=obs[-1]/raw[-1]
pred=eta*raw
print('eta',eta,'obs',obs,'raw',raw,'pred',pred,'mass residual',obs-pred,'mass error %',100*(obs-pred)/nuc)
np.savetxt('liaisons.csv',np.c_[range(2,5),obs,raw,pred,nuc,free-pred],delimiter=',',header='B,liaison_mesuree,liaison_brute,liaison_corrigee,masse_mesuree,masse_corrigee_MeV')
ax[0].set(xlim=(0,7),xlabel='Rayon sans dimension',ylabel='Angle du champ / π',title='Profils de torsion calculés')
ax[0].legend(frameon=False)
for j,(vals,name,col) in enumerate([(obs,'Mesures','#153955'),(pred,'Correction','#008474'),(raw,'Modèle brut','#b65128')]):
 ax[1].bar(np.arange(3)+(j-1)*.25,vals,.24,label=name,color=col)
ax[1].set(yscale='log',xticks=range(3),xticklabels=['Deutéron','Hélium 3','Hélium 4*'],ylabel='Énergie de liaison (MeV, échelle log)',title='Ce que le modèle prédit')
ax[1].legend(frameon=False)
for a in ax:a.spines[['top','right']].set_visible(False)
fig.supxlabel('* Hélium 4 utilisé pour régler la correction. Les masses des nucléons sont fournies.',fontsize=9)
fig.savefig('Torsion.png',dpi=180)

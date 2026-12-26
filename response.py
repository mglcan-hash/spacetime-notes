"""Diagnostic for the MD14 linked fit, including a conserved dust-vacuum reconstruction."""
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
import matplotlib.pyplot as plt
m=.31210919565183404
b=.32255641055914386
h=.6893 # illustrative, not inferred from relative distances
def s(z):
 y=1+z
 return .015*y**1.7/(1+(y/2.9)**5.6)/np.sqrt(.3*y**3+.7)
I=quad(s,0,10)[0]
S=solve_ivp(lambda z,y:[-s(z)/I],(10,0),[0],rtol=1e-12,atol=1e-14,dense_output=True).sol
rho=I*3.085677581e19/70/31557600
gain=(1-m)*2.775e11*h*h/rho
H=100*h/3.085677581e19
coeff=H**2*(1-m)/(rho*1.98847e30)
print('mass, gain, source coefficient, response',rho,gain,coeff,coeff/(1-b*(1-m)))
def row(z):
 y=1+z;C=S(z)[0];Cp=-s(z)/I
 l=(y/2.9)**5.6
 Cpp=Cp*(1.7-5.6*l/(1+l)-.45*y**3/(.3*y**3+.7))/y
 Y=brentq(lambda Y:Y-m*y**3-(1-m)*C*Y**b,.1,1000,xtol=1e-14)
 A=(1-m)*Y**b;D=1-b*A*C/Y
 p=(3*m*y*y+A*Cp)/D
 pp=(6*m*y+A*(Cpp+2*b*Cp*p/Y+b*(b-1)*C*(p/Y)**2))/D
 return Y,C,Y-y*p/3,(y*pp-2*p)/3,coeff*Y**b/D
t=np.linspace(0,10,2001);T=np.array([row(x) for x in t])
for col in [2,3]:
 print('roots',col,[brentq(lambda z:row(z)[col],t[i],t[i+1]) for i in np.where(np.diff(np.sign(T[:,col]))!=0)[0]])
for j in [0,.5,1,2,2.33,4,10]:print(j,row(j))
for j in [.1,.5,1,2,4,9]:
 assert abs((row(j-.0001)[2]-row(j+.0001)[2])/.0002-row(j)[3])<1e-6
np.savetxt('reconstruction.csv',np.c_[t,T],delimiter=',',header='z,Y,C,X,minus_dXdz,dH2_per_kg_in_comoving_Mpc3')
fig,ax=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
for a,col,label in zip(ax,[2,3],['Densité du vide / densité critique actuelle','Transfert vers le vide   •   −dX/dz']):
 a.axvspan(2.33,5,color='#f2e7d8',label='Extrapolation')
 a.axhline(0,color='#304359',lw=.8)
 a.plot(t,T[:,col],color='#006e69',lw=2.5)
 a.set(xlim=(0,5),xlabel='Décalage vers le rouge z',title=label)
 a.spines[['top','right']].set_visible(False)
ax[0].legend(frameon=False)
fig.suptitle('Même expansion, interprétation matière–vide',weight='bold',size=15)
fig.savefig('Reconstruction.png',dpi=180)
# Reconstruct the constrained solution. U = comoving matter removed since z.
m,b=.31283058,.17879130
def dust(z):
 Y,C,X,*_=row(z)
 return (Y-X)/(1+z)**3
for z in [0,.5,1,2.33,10]:
 Y,C,X,F,K=row(z)
 print('constrained',z,X,F,dust(z), (dust(z)-dust(0))*2.775e11*h*h/rho/(1-C) if z else 0)
z=np.linspace(.005,2.33,650)
ratio=[(dust(j)-dust(0))*2.775e11*h*h/rho/(1-row(j)[1]) for j in z]
fig,ax=plt.subplots(figsize=(10,4.2),layout='constrained')
ax.plot(z,ratio,lw=3,color='#006e69')
ax.axhline(1,ls='--',color='#b74420')
ax.text(1.24,1.14,'Toute la masse stellaire formée',color='#b74420')
ax.set(xlabel='Début de la période (z)  •  fin de la période aujourd’hui',ylabel='Masse requise / masse formée',title='Transfert à sens unique   |   Bilan cumulé',xlim=(0,2.33),ylim=(0,4.6))
ax.spines[['top','right']].set_visible(False)
fig.savefig('Bilan.png',dpi=180)
np.savetxt('budget_v3.csv',np.c_[z,ratio],delimiter=',',header='z,required_over_formed')

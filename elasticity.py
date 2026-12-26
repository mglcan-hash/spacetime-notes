"""Python 3, numpy scipy matplotlib. Distances in radii, normalised sources."""
import numpy as np
from scipy.special import roots_legendre
import matplotlib.pyplot as plt
import csv
def forme(z):
    if z<.1: return 1+z*z/10+z**4/280+z**6/15120+z**8/1330560
    return 3*(z*np.cosh(z)-np.sinh(z))/z**3
def quad(R,L,n):
    # Pair separation vector density equals overlap volume divided by V squared.
    u,w=roots_legendre(n)
    t=u[:,None]+1
    d=np.sqrt(R**2+t*t+2*R*t*u)
    V=4*np.pi/3
    poids=2*np.pi*t*t*w[:,None]*w*np.pi*(4+t)*(2-t)**2/(12*V**2)
    return np.sum(poids*np.exp(-d/L)*(1+d/L)*(R+t*u)/d**3)*R**2
def pred(R,L):
    return forme(1/L)**2*(1+R/L)*np.exp(-R/L)
def zero(R,n):
    # Radial derivative plus two tangential strains.
    h=1/n
    return ((R-h)**-2-(R+h)**-2)/(2*h)-2/R**3
with open('resultats.csv','w') as f:
    c=csv.writer(f)
    c.writerow(['R/a','ell/a','ratio','n24','n160','abs_error160','trace_h_001','trace_h_0005'])
    for R in [2.1,3,5,10,20,50]:
        for L in [1,5,50]:
            p=pred(R,L); x=quad(R,L,160)
            c.writerow([R,L,p,quad(R,L,24),x,abs(p-x),zero(R,100),zero(R,200)])
            assert abs(p-x)<1e-8 and abs(zero(R,200))<.26*abs(zero(R,100))
fig,ax=plt.subplots(figsize=(7,3.35))
r=np.geomspace(2,100,500)
for l,color in zip([1,5,50],['#bc502c','#00786d','#193f71']):
    ax.semilogx(r,pred(r,l),label=f'ℓ/a = {l}',lw=2.3,color=color)
for y,s in [(1,'Newton'),(0,'Local elasticity')]:ax.axhline(y,ls='--',color='0.35',label=s)
ax.set(xlabel='Centre separation  R/a',ylabel='Attraction / Newtonian force',ylim=(-.05,1.08))
ax.legend(fontsize=8,loc='center left',bbox_to_anchor=(1,.5))
ax.grid(alpha=.15);fig.tight_layout();fig.savefig('force.png',dpi=215)

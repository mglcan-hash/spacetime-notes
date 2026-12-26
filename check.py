"""Cross-check the tabulated results without importing the production scripts."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from math import sqrt,exp
h0=.674e2/3.085677581e19*31557600
def rate(z):
 y=1+z
 return .015*y**1.7/(1+(y/2.9)**5.6)/sqrt(.315*y**3+.685)/h0
def mass(z):return quad(rate,0,z,epsrel=1e-12)[0]
def weighted(z):return quad(lambda u:rate(u)*(1+u)**3,z,10,epsrel=1e-12)[0]
A=weighted(0)
eff=.685*2.775e11*.674**2/A
def matter(z):return (.315+.685*mass(z)/A)*(1+z)**3
def vacuum(z):return .685*weighted(z)/A
zt=brentq(lambda z:matter(z)-2*vacuum(z),0,1)
grid=np.loadtxt('histoire.csv',delimiter=',')
err=max(abs(sqrt((matter(z)+vacuum(z))/(.315*(1+z)**3+.685))-r) for z,r in grid[:,[0,6]])
print('Adaptive quadrature: mass, efficiency, transition, max H ratio error',mass(10),eff,zt,err)
assert err<1e-8 and abs(zt-.61272575)<1e-7 and abs(eff-3.87891505)<1e-7
# Average the potential analytically over angles, then differentiate numerically.
def potential(r,L):
 def k(t):
  return (3/16)*t*(4+t)*(2-t)**2*L/(2*r)*(exp(-(r-t)/L)-exp(-(r+t)/L))
 return -quad(k,0,2,epsabs=1e-35,epsrel=1e-12)[0]
def ratio(r,L):
 h=.0005
 def d(k):return (potential(r+k,L)-potential(r-k,L))/(2*k)
 return r*r*(4*d(h)-d(2*h))/3
data=np.loadtxt('resultats.csv',delimiter=',',skiprows=1)
e=max(abs(ratio(r,L)/p-1) for r,L,p in data[:,:3])
print('Elasticity: max relative error, potential derivative',e)
assert e<1e-7

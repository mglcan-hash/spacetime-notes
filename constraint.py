import numpy as np
from scipy.optimize import minimize
def test(scores,E,S,source):
 def transfer(x,z):
  m,b=x;y=1+z
  C=S(z)[0]/S(0)[0];Cp=-np.array([source(t) for t in z])/S(0)[0]
  l=(y/2.9)**5.6
  Cpp=Cp*(1.7-5.6*l/(1+l)-.45*y**3/(.3*y**3+.7))/y
  Y=E(z,m,b)**2;A=(1-m)*Y**b;D=1-b*A*C/Y
  p=(3*m*y*y+A*Cp)/D
  pp=(6*m*y+A*(Cpp+2*b*Cp*p/Y+b*(b-1)*C*(p/Y)**2))/D
  return (y*pp-2*p)/3
 grid=np.linspace(0,2.33,401)
 for start in [[.3,.1],[.31,.32],[.27,0]]:
  r=minimize(lambda x:sum(scores(*x)),start,bounds=[(.05,.6),(-1,.49)],method='SLSQP',constraints={'type':'ineq','fun':lambda x:transfer(x,grid)-1e-6},options={'ftol':1e-10})
  z=np.linspace(0,2.33,30001);v=transfer(r.x,z)
  print('sign test',r.success,r.x,r.fun,v.min(),z[v.argmin()],scores(*r.x))

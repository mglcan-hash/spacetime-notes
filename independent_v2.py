"""Cross-check with a forward, integral formulation and a fixed-point iteration.
Run after audit_v2.py. Independent numerical method, same scientific assumptions.
"""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.linalg import solve_triangular
from audit_v2 import Z, TYPE, Y, C, OUT, fit

def check(mode):
    m,eta,amp,chi=fit(mode)
    z=np.linspace(0,10,50001)
    y=1+z
    E=np.sqrt(m*y**3+1-m)
    integ=lambda f:cumulative_simpson(f,x=z,initial=0)
    S=.015*y**2.7/(1+(y/2.9)**5.6)
    K=S/(y*(67.4*31557600/3.085677581e19)*2.775e11*.674**2)
    for iteration in range(60):
        k=K/E
        weight=integ(k*y**3)
        f=(1-m)/weight[-1] if mode=='all' else float(mode)
        trial=np.sqrt((m+f*integ(k))*y**3+1-m-f*weight)
        diff=max(abs(trial/E-1))
        E=trial
        if diff<1e-12:
            break
    assert diff<1e-11
    ix=np.rint(Z*5000).astype(int)
    assert np.allclose(z[ix],Z,atol=1e-10)
    r=1/E[ix]
    d=integ(1/E)[ix]
    p=np.select([TYPE=='V',TYPE=='H'],[(Z*d*d*r)**(1/3),r],default=d)
    whiten=lambda a:solve_triangular(np.linalg.cholesky(C),a,lower=True)
    a=np.linalg.lstsq(whiten(p)[:,None],whiten(Y),rcond=None)[0][0]
    q=np.linalg.norm(whiten(a*p-Y))**2
    print(mode,iteration+1,abs(eta-f),abs(amp-a),abs(chi-q))
    assert abs(eta-f)<1e-7 and abs(amp-a)<1e-7 and abs(chi-q)<1e-6

if __name__=='__main__':
    for mode in [0,1,'all']:
        check(mode)

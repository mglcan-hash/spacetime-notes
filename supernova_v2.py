"""Optional independent distance probe. Run next to audit_v2.py."""
from pathlib import Path
from urllib.request import urlopen
from io import BytesIO
import numpy as np
from scipy.optimize import minimize_scalar
import audit_v2 as v

PIN='7eb29dc87ba223b4ec8457cd3cccba1216c36fb7'
BASE='https://raw.githubusercontent.com/dscolnic/Pantheon/'+PIN+'/Binned_data/'
def table(name, **kwargs):
    # Read numerical text only. Local copies may be placed beside this script.
    if Path(name).is_file():
        source=Path(name).read_bytes()
    else:
        with urlopen(BASE+name,timeout=30) as f:
            source=f.read(200000)
    return np.loadtxt(BytesIO(source),**kwargs)

def main():
    v.OUT.mkdir(exist_ok=True)
    z,hel,mu,err=table('lcparam_DS17f.txt',usecols=(1,2,4,5)).T
    sys=table('sys_DS17f.txt')
    assert len(z)==sys[0]==40 and (z>0).all() and (err>0).all()
    cov=sys[1:].reshape(40,40)+np.diag(err**2)
    assert np.allclose(cov,cov.T)
    np.linalg.cholesky(cov)
    snw=np.linalg.inv(cov)
    bw=np.linalg.inv(v.C)
    def both(m,mode):
        _,sol=v.solve(m,mode)
        residual=mu-5*np.log10((1+hel)*sol.sol(z)[2])
        intercept=(snw@residual).sum()/snw.sum()
        sn=residual-intercept
        p=v.shape(m,mode)
        A=p@bw@v.Y/(p@bw@p)
        bao=A*p-v.Y
        return sn@snw@sn,bao@bw@bao,intercept,A
    rows=[]
    for mode in v.MODES:
        for mode_fit in ('SN','BAO','joint'):
            def objective(m):
                s,b,*_=both(m,mode)
                return {'SN':s,'BAO':b,'joint':s+b}[mode_fit]
            opt=minimize_scalar(objective,bounds=(.2,.42),method='bounded',options={'xatol':2e-8})
            assert opt.success and .20<opt.x<.42
            row=[mode,mode_fit,opt.x,opt.fun,*both(opt.x,mode)]
            print(*row)
            rows.append(row)
    v.save('supernova','mode fit m chi2 SNpart BAOpart intercept A',rows)
if __name__=='__main__':
    main()

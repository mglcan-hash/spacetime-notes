"""Reproduce the 13-observable BAO audit, diagnostic tests and figures.
Python 3.11+, NumPy, SciPy, matplotlib. Run in a writable directory.
No network calls. Outputs go to generated-v2/. See Research-v2.md.
"""
from functools import lru_cache
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path('generated-v2')
H0 = 67.4
H_YEAR = H0 / 3.085677581e19 * 31557600
RHO = 2.775e11 * (H0 / 100)**2  # solar masses per cubic Mpc
M0 = .315
B_REF = .0224 / .674**2  # reference projected primordial abundance
# CobayaSampler/bao_data @ bb0c1c9009dc76d1391300e169e8df38fd1096db
# desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_{mean,cov}.txt
# Keep the original order, including DH then DM at z=2.33.
Z = np.array([.295,.510,.510,.706,.706,.934,.934,1.321,1.321,1.484,1.484,2.33,2.33])
TYPE = np.array(list('VMHMHMHMHMHHM'))
Y = np.array([7.94167639,13.58758434,21.86294686,17.35069094,19.45534918,
              21.57563956,17.64149464,27.60085612,14.17602155,30.51190063,
              12.81699964,8.631545674846294,38.988973961958784])
C = np.diag([.00578998687,.0283473742,.18392804,.0323752442,.111469198,
             .0261732816,.0404183878,.105336516,.0504233092,.583020277,
             .268336193,.0102136194,.282685779])
for i, cov in zip(range(1,13,2),[-.0326062007,-.0237445646,-.0112938006,
                                  -.0290308418,-.195215562,-.0231395216]):
    C[i,i+1] = C[i+1,i] = cov
# Historical transcription, Table 1 of arXiv:2506.17926. Audit only.
OLD = np.array([[13.587,.169,21.863,.427,-.475],[17.347,.180,19.458,.332,-.423],
                [21.574,.153,17.641,.193,-.425],[27.605,.320,14.178,.217,-.437],
                [30.519,.758,12.816,.513,-.489],[38.988,.531,8.632,.101,-.431]])
GROUP = np.array([0,1,1,2,2,3,3,4,4,5,5,6,6])
MODES = (0,1,'all')

def save(name, header, rows):
    with (OUT / (name+'.csv')).open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(header.split())
        writer.writerows(rows)

def sfr(z, history='MD14', early=1.):
    y=1+z
    if history=='MD14':
        S=.015*y**2.7/(1+(y/2.9)**5.6)
    elif history=='MF17':
        S=.01*y**2.6/(1+(y/3.2)**6.2)
    else:
        raise ValueError(history)
    # Continuous boost from z=4 to 5. A stress test, not a measured history.
    return S*(1+(early-1)*min(1.,max(0.,z-4)))

@lru_cache(maxsize=256)
def solve(m, mode, cutoff=10, history='MD14', early=1., h=H0, tol=2e-10):
    def integrate(eta):
        def rhs(z, state):
            U,X,_=state
            y=1+z
            E=np.sqrt((m+U)*y**3+X)
            dU=eta*sfr(z,history,early)/(RHO*H_YEAR*(h/H0)**3*y*E)
            return dU,-y**3*dU,1/E
        sol=solve_ivp(rhs,(0,cutoff),(0.,1-m,0.),method='DOP853',
                      dense_output=True,rtol=tol,atol=tol/100,
                      max_step=.2 if early!=1 else np.inf)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol
    eta=brentq(lambda e: integrate(e).y[1,-1],0,18) if mode=='all' else float(mode)
    sol=integrate(eta)
    if mode=='all':
        assert abs(sol.y[1,-1])<1e-8
    return eta,sol

def shape(m,mode):
    eta,sol=solve(m,mode)
    u,x,d=sol.sol(Z)
    radial=((m+u)*(1+Z)**3+x)**(-.5)
    p=np.where(TYPE=='M',d,radial)
    p[0]=(Z[0]*d[0]**2*radial[0])**(1/3)
    return p

def fit(mode, stage='release', omit=-1, fixed=None):
    """Profile A analytically and minimize over present M when free."""
    y,c=Y.copy(),C.copy()
    order=np.r_[1:11,12,11]
    if stage=='old':
        y[order]=OLD[:,[0,2]].ravel()
    if stage in ('old','means'):
        for j,(_,a,_,b,f) in enumerate(OLD):
            ix=order[2*j:2*j+2]
            c[np.ix_(ix,ix)]=[[a*a,f*a*b],[f*a*b,b*b]]
    if stage=='diagonal':
        c=np.diag(c.diagonal())
    mask=(GROUP!=omit)&((GROUP!=0) if stage in ('old','means','pairs') else True)
    W=np.linalg.inv(c[np.ix_(mask,mask)])
    def evaluate(m):
        p=shape(m,mode)[mask]
        A=p@W@y[mask]/(p@W@p)
        r=A*p-y[mask]
        assert abs(p@W@r)<1e-6
        return float(r@W@r),A
    if fixed is None:
        opt=minimize_scalar(lambda m:evaluate(m)[0],bounds=(.20,.42),
                            method='bounded',options={'xatol':2e-8})
        assert opt.success and .2001<opt.x<.4199
        m=opt.x
    else:
        m=fixed
    chi,A=evaluate(m)
    return m,solve(m,mode)[0],A,chi

def budgets():
    scenarios=[('MD14',k,1.,H0) for k in (6,8,10,12,20)]
    scenarios += [('MF17',10,1.,H0),('MD14',10,1.,70.),('MD14',10,1.,73.)]
    scenarios += [('MD14',10,k,H0) for k in (2.,5.,10.)]
    rows=[]
    for hist,end,b,h in scenarios:
        eta,sol=solve(M0,'all',end,hist,b,h)
        _,cap=solve(M0,1,end,hist,b,h)
        rows.append([hist,end,b,h,eta,sol.y[0,-1],1-cap.y[1,-1]/(1-M0)])
    save('budget','history Z boost H0 eta_required U_required fraction_eta1',rows)
    def target(b):
        return solve(M0,1,10,'MD14',b)[1].y[1,-1]
    boost=brentq(target,1,60,xtol=1e-6)
    print('Required early boost for eta=1:',boost)
    for k in (0,.01,.05,.1,.2,1,'all'):
        eta,sol=solve(M0,k)
        print('eta, supplied fraction, converted mass:',eta,
              1-sol.y[1,-1]/(1-M0),sol.y[0,-1]*RHO)
    # Matter still to convert per present comoving volume.
    _,sol=solve(M0,'all')
    u,x,_=sol.sol([0,1,2,4,6,8,10])
    save('epoch','z U X cumulative_mass_fraction cumulative_X_fraction',
         zip([0,1,2,4,6,8,10],u,x,u/u[-1],1-x/(1-M0)))
    # A hypothetical separate impulse at z >= 10 leaves the late curve unchanged.
    missing=solve(M0,1)[1].y[1,-1]
    save('pulse','z extra_mass_per_Mpc3 share_projected_baryons',
         [(z,missing*RHO/(1+z)**3,missing/B_REF/(1+z)**3) for z in [10,12,15,20]])
    # No later than the cutoff: maximum integrated stellar contribution on reference clock.
    integrand=lambda z: sfr(z)*(1+z)**2/(H_YEAR*RHO*np.sqrt(M0*(1+z)**3+1-M0))
    print('Reference upper bound:',quad(integrand,0,10)[0]/(1-M0))
    print('Remnant-equivalent benchmark:',5e7/(sol.y[0,-1]*RHO))
    print('SMBH stock equivalent at z=2:',4.2e5*27/(RHO*(1-M0)))
    print('Power law IMF example, stellar mass share above 20:',
          (20**(-.35)-100**(-.35))/(.1**(-.35)-100**(-.35)))
    return rows

def invariants():
    np.linalg.cholesky(C)
    assert np.count_nonzero(C)==25 and TYPE[11]=='H'
    for mode in MODES:
        eta,sol=solve(M0,mode)
        z=np.linspace(0,10,20001)
        u,x,d=sol.sol(z)
        assert np.min(x)>-1e-8 and np.min(np.diff(u))>=-1e-10
        F=(M0+u)*(1+z)**3+x
        t=(1+z)**3
        assert np.max(abs(np.gradient(F,t)[1:-1]-(M0+u)[1:-1]))<1e-7
        assert np.max(abs(np.gradient(x,z)[1:-1]+(1+z[1:-1])**3*np.gradient(u,z)[1:-1]))<1e-6
        alt=solve(M0,mode,tol=2e-12)
        assert abs(alt[0]-eta)<1e-7
        assert np.max(abs(alt[1].sol(Z)-sol.sol(Z)))<1e-7
    for z in Z:
        expected=quad(lambda u:1/np.sqrt(M0*(1+u)**3+1-M0),0,z)[0]
        assert abs(solve(M0,0)[1].sol(z)[2]-expected)<1e-8
    print('Conservation, integration and normalization checks passed.')

def contrast(predictions):
    idx=TYPE=='H'
    t=(1+Z[idx])**3
    L=np.diff(np.diff(np.eye(6),axis=0)/np.diff(t)[:,None],axis=0)
    K=lambda d:L@(d[idx]**-2)
    jac=L*(-2*Y[idx]**-3)
    cov=jac@C[np.ix_(idx,idx)]@jac.T
    sigma=np.sqrt(cov.diagonal())
    assert max(abs(K(predictions[0])))<1e-12
    assert min(K(predictions[-1]))>0
    save('contrasts','z1 z2 z3 observed sigma standard capped formal',
         np.c_[Z[idx][:-2],Z[idx][1:-1],Z[idx][2:],K(Y),sigma,*map(K,predictions)])
    np.savetxt(OUT/'contrast_cov.csv',cov,delimiter=',')
    print('Convexity diagnostic, marginal pulls:', K(Y)/sigma)


def reservoirs():
    """Conditional gas and early-time budgets; no assertion of detection."""
    rows=[]
    for mode in MODES:
        eta,sol=solve(M0,mode)
        u=sol.y[0,-1]
        # Hold the projected baryon reference fixed; cold matter must then be
        # changed if M0 is also held fixed. This is bookkeeping, not a CMB fit.
        def column(z):
            back,x,_=sol.sol(z)
            F=(M0+back)*(1+z)**3+x
            return (B_REF-u+back)*(1+z)/np.sqrt(F)
        cols=[quad(column,0,end)[0] for end in (.5,1,2)]
        if mode==0:
            baseline=np.array(cols)
        rows.append([mode,(B_REF-u)*H0/70,u/B_REF,*(cols/baseline)])
    save('baryons','mode omega_b_h70 fraction_removed column05 column1 column2',rows)
    # Independent reference-clock mass integral. Only extrapolated to z=30.
    early=[]
    for start in [10,12,15,20]:
        fn=lambda z: sfr(z)/((1+z)*H_YEAR*np.sqrt(M0*(1+z)**3+1-M0))
        supply=quad(fn,start,30)[0]
        effect=quad(lambda z:fn(z)*(1+z)**3,start,30)[0]/RHO
        need=solve(M0,1)[1].y[1,-1]
        early.append([start,supply,effect/need,need/effect])
    save('early','zmin stellar_mass_to_z30 gap_coverage required_multiplier',early)

def simulated_comparisons():
    """Gaussian parametric experiment. Project out A and refit M on a grid."""
    rng=np.random.default_rng(20261226)
    grid=np.linspace(.20,.42,111)
    L=np.linalg.cholesky(C)
    unit=[]
    centers=[]
    for k in (0,'all'):
        m,eta,A,_=fit(k)
        centers.append(np.linalg.solve(L,A*shape(m,k)))
        vec=np.linalg.solve(L,np.stack([shape(m,k) for m in grid],axis=1))
        unit.append(vec/np.linalg.norm(vec,axis=0))
    def scores(d):
        return np.stack([np.sum(d*d,axis=1)-np.max(d@u,axis=1)**2 for u in unit],axis=1)
    actual=scores(np.linalg.solve(L,Y)[None,:])[0]
    assert np.max(abs(actual-np.array([fit(k)[3] for k in (0,'all')])))<.02
    observed=actual[1]-actual[0]
    rows=[]
    for mode,center in zip((0,'all'),centers):
        diffs=[]
        for i in range(20):
            a=scores(center+rng.normal(size=(1000,len(Y))))
            diffs.extend(a[:,1]-a[:,0])
        delta=np.array(diffs)
        rows.append([mode,observed,np.mean(delta<0),np.mean(delta>=observed),
                     *np.quantile(delta,[.025,.5,.975])])
    save('mocks','truth observed_grid_delta frac_full_wins frac_ge_obs q025 median q975',rows)

def main():
    OUT.mkdir(exist_ok=True)
    invariants()
    reservoirs()
    simulated_comparisons()
    budget=budgets()
    rows=[]
    for stage in ('old','means','pairs','release','diagonal'):
        for k in MODES:
            rows.append([stage,k,*fit(k,stage),fit(k,stage,fixed=M0)[-1]])
    assert np.allclose([r[-2] for r in rows[:3]],[10.06918,10.25049,11.30130],atol=2e-5)
    save('fits','input mode m eta A chi2 chi2_fixed_m',rows)
    pred=np.array([shape(m,k)*A for _,k,m,e,A,chi,c in rows[9:12]])
    save('distances','z type value sigma standard capped formal',
         zip(Z,TYPE,Y,np.sqrt(C.diagonal()),*pred))
    contrast(pred)
    # Remove entire tracer blocks, never individual correlated components.
    loo=[]
    for j in range(7):
        a,b=[fit(k,omit=j) for k in [0,'all']]
        loo.append([np.unique(Z)[j],a[0],b[0],a[-1],b[-1],b[-1]-a[-1]])
    save('omit','omitted_z m0 mall chi0 chiall difference',loo)
    contributions=[]
    for j in range(7):
        idx=GROUP==j
        r=pred[:,idx]-Y[idx]
        contributions.append([np.unique(Z)[j],*np.diag(r@np.linalg.solve(C[np.ix_(idx,idx)],r.T))])
    assert np.allclose(np.sum(contributions,axis=0)[1:],[r[-2] for r in rows[9:12]])
    save('contributions','z standard capped formal',contributions)
    profile=[fit(float(k)) for k in np.arange(0,3.76,.25)]
    save('profile','m eta A chi2',profile)
    assert all(solve(m,e)[1].y[1,-1]>=0 for m,e,A,chi in profile)
    figures(loo,budget,profile)

def figures(loo,budget,profile):
    teal,navy,rust='#00746D','#183653','#B34623'
    fig,ax=plt.subplots(1,2,figsize=(10,4.35),layout='constrained')
    names=['MD14','MF17','2× early','5× early','10× early']
    vals=[budget[i][4] for i in [2,5,8,9,10]]
    ax[0].barh(names,vals,color=teal,height=.54)
    ax[0].invert_yaxis()
    ax[0].axvline(1,color=rust,ls='--')
    for i,v in enumerate(vals):
        ax[0].text(v+.08,i,f'{v:.2f}',va='center',color=navy)
    ax[0].set_xlim(0,max(vals)*1.18)
    ax[0].set_xlabel('Required conversion per unit stellar mass')
    names=[str(a[0]) for a in loo]
    ax[1].barh(names,[a[-1] for a in loo],height=.52,color=[rust if a[-1]>0 else teal for a in loo])
    ax[1].invert_yaxis()
    ax[1].axvline(0,color=navy,lw=1)
    ax[1].set_xlabel('Δχ²  ·  full conversion minus reference')
    ax[1].set_ylabel('Redshift omitted')
    for a,title in zip(ax,['Stellar supply','Sensitivity to each BAO sample']):
        a.spines[['right','top','left']].set_visible(False)
        a.tick_params(axis='y',length=0)
        a.set_title(title,loc='left',weight='bold',color=navy,pad=14)
    fig.savefig(OUT/'diagnostic.png',dpi=180)
    plt.close(fig)

if __name__=='__main__':
    main()

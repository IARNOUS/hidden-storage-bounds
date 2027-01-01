"""Recheck the examples and try the bounds on additional fixed-seed looped graphs.
Run after experiment.py and plots.py. Additional tests are numerical diagnostics.
"""
import csv
from pathlib import Path
from experiment import *
from scipy.linalg import solve

def check_examples():
    delta=(2-np.sqrt(2))**2
    assert abs(np.sqrt(delta)+np.sqrt(delta/2)-1)<1.e-14
    assert abs(delta-.34315)<.5e-5 and abs(3*delta-1.02944)<.5e-5
    assert abs(1.5*delta-.51472)<.5e-5
    assert len(c)==9 and sum(c)==20 and len(R)-len(c)+1==6 and radius==6
    for law in range(3):
        d=np.loadtxt(f'run{law+1}.csv',delimiter=',',skiprows=1)
        assert np.nanmax(d[:,-2])<20+1.e-6 and np.nanmin(d[:,-1])>20-1.e-6
        assert np.allclose(d[-1,[7,5,6]],
            [[2.02653,21.81845,18.71211],[1.34392,14.41699,12.46146],
             [.67754,7.23891,6.31179]][law],rtol=0,atol=5.e-6)
        ind=np.flatnonzero(d[:,-1]<=d[:,-2]*1.05)[0]
        assert d[ind,0]==[94.,83.,57.5][law]
        if law==2:
            d60=d[d[:,0]==60][0]
            assert 19.98<=d60[-2]<=20<=d60[-1]<=20.73
    leaf=np.loadtxt('leaf.csv',delimiter=',',skiprows=1)
    assert max(leaf[:,3])<=.001 and abs(leaf[-1,2]-2.008)<.0005
    for j in range(1,6):
        for ext in ('svg','pdf'):
            assert Path('figures/fig%d.%s'%(j,ext)).stat().st_size>500
    print('Manuscript numerical examples checked.')

def trial(rng,n):
    # Begin with a spanning tree, then add at least one unused edge.
    ed={(int(rng.integers(i)),i) for i in range(1,n)}
    missing=[(i,j) for i in range(n) for j in range(i+1,n) if (i,j) not in ed]
    for i in rng.choice(len(missing),size=min(len(missing),n//2),replace=False):
        ed.add(missing[i])
    E=sorted(ed)
    c=rng.uniform(.3,3,n); R=rng.uniform(.25,3,len(E))
    # Nonlinear flow q = drop/R + alpha*(drop/R)^3. Each inverse
    # is Lipschitz with bound R. Some edges are purely linear.
    alpha=rng.uniform(.01,1.5,len(E)); alpha[::3]=0
    I=float(rng.uniform(.25,2))
    G=np.zeros((n,len(E))); A=np.zeros((n,n))
    for i,(u,v) in enumerate(E):
        G[u,i],G[v,i]=1,-1; A[u,v]=A[v,u]=R[i]
    bound=np.max(shortest_path(A,directed=False)[[0,n-1]])
    t=np.geomspace(.0001,8000,201)
    def L(y):
        v=(G.T@y)/R
        return G@(v+alpha*v**3)
    def run(ref,pump):
        keep=np.arange(n)!=ref
        def full(y):
            w=np.zeros(n);w[keep]=y
            return w
        forcing=I*(np.arange(n)==pump)
        def fun(time,y):
            v=forcing-L(full(y[:-1]))
            return np.r_[v[keep]/c[keep], I-v[ref]]
        ans=solve_ivp(fun,(0,t[-1]),np.zeros(n),t_eval=t,method='LSODA',
                      rtol=2.e-10,atol=1.e-12)
        assert ans.success
        p=np.array([full(y[:-1]) for y in ans.y.T])
        assert np.max(abs(ans.y[-1]-p@c))<1e-6
        imbalance=np.array([I+L(y)[ref] for y in p])
        assert np.max(abs((L(p[-1])-forcing)[keep]))<1.e-7
        return p,imbalance,ans.y[-1]
    p,r1,v1=run(0,n-1)
    u,r2,v2=run(n-1,0)
    M=np.maximum(p[:,-1],u[:,0])
    slack=M[:,None]-p-u
    assert slack.min()>-1e-7
    violation=np.max(slack-bound*(r1+r2)[:,None])
    assert violation<1.e-6
    # Effective and individual-shortfall refinements from the audit.
    Z=np.linalg.pinv((G/R)@G.T,hermitian=True)
    eff=np.max((np.diag(Z)[:,None]+np.diag(Z)[None,:]-2*Z)[[0,n-1]])
    assert eff<=bound+1e-10
    sh=np.where(p[:,-1]>=u[:,0],r2,r1)
    sl=np.where(p[:,-1]>=u[:,0],r1,r2)
    adjust=np.zeros_like(M)
    valid=(sh>1e-9)&(sl>=0)
    adjust[valid]=abs(p[valid,-1]-u[valid,0])*sl[valid]/sh[valid]
    v_eff=np.max(slack-eff*(r1+r2)[:,None])
    v_split=np.max(slack-(eff*(r1+r2)-adjust)[:,None])
    assert v_eff<1.e-6 and v_split<1.e-6
    err=max(abs(p[-1]+u[-1]-M[-1]))
    assert err<1.e-7
    # Ground the secant network at each terminal in turn to obtain commute costs.
    weights=(1+alpha*(G.T@p[-1]/R)**2)/R
    Lstar=(G*weights)@G.T
    h1=solve(Lstar[1:,1:],c[1:])[-1]
    h2=solve(Lstar[:-1,:-1],c[:-1])[0]
    herr=max(abs(v1[-1]/I-h1),abs(v2[-1]/I-h2))
    assert herr<1.e-6
    return [n,len(E),I,c.sum(),bound,err,herr,max(0.,-slack.min()),max(0.,violation),eff,max(0.,v_eff),max(0.,v_split)]

if __name__=='__main__':
    check_examples()
    rng=np.random.default_rng(11973)
    with open('additional_checks.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['nodes','edges','pump','total','B','final_complement_error','cost_error',
                    'max_positive_w_minus_M','max_positive_M_minus_Br_minus_w','effective_radius','effective_violation','split_effective_violation'])
        for n in range(4,16):
            for _ in range(2):w.writerow(trial(rng,n))
    print('24 additional networks passed the numerical checks.')


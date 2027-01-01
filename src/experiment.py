"""Two independently integrated boundary experiments. All parameters dimensionless."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.sparse.csgraph import shortest_path
from pathlib import Path
import csv

edge_data=[(0,1,1),(0,2,3),(0,3,2),(1,2,2),(2,3,1),
           (1,4,4),(2,5,1),(3,6,2),(4,5,2),(5,6,3),
           (4,7,1),(5,8,4),(6,8,1),(7,8,2)]
c=np.array([1,2,4,1,3,1,2,5,1.])
s,g=0,8
R=np.array([r for u,v,r in edge_data],float)
B=np.zeros((len(c),len(R)))
A=np.zeros((len(c),len(c)))
for i,(u,v,r) in enumerate(edge_data):
    B[u,i]=1.; B[v,i]=-1.; A[u,v]=A[v,u]=r
D=shortest_path(A,directed=False)
radius=max(D[s].max(),D[g].max())
factor=[1.,1.5,2.5]
names=['Linear','Quadratic blend','Cubic blend']
times=np.r_[0.,np.geomspace(.001,600,1200),np.arange(.25,220.25,.25)]
times=np.unique(np.r_[times,400,800])
def current(z,k):
    """Invert pressure drop z=R*h(q) for the three strictly increasing laws."""
    x=z/R
    if k==0: return x
    if k==1: return 4*x/(1+np.sqrt(1+8*abs(x)))
    if k==2: return (2/3)*np.sinh(np.arcsinh(18*x)/3)
    raise ValueError

def sim(fixed,driven,k,rtol):
    free=np.delete(np.arange(len(c)),fixed)
    b=(free==driven).astype(float)
    G=B[free]
    def ode(t,y):
        q=current(G.T@y[:-1],k)
        # Last variable integrates unit pump flow minus measured inlet flow.
        return np.r_[(b-G@q)/c[free],1+B[fixed]@q]
    sol=solve_ivp(ode,(0,times[-1]),np.zeros(len(c)),t_eval=times,method='Radau',
                  rtol=rtol,atol=rtol*.01)
    assert sol.success
    p=np.zeros((len(times),len(c)));p[:,free]=sol.y[:-1].T
    volume=sol.y[-1]
    incoming=-(current(p@B,k)@B[fixed])
    eq=root(lambda x:b-G@current(G.T@x,k),p[-1,free],tol=1.e-12)
    assert np.max(abs(eq.fun))<1.e-10
    qstar=np.zeros_like(c);qstar[free]=eq.x
    err=max(abs(volume-p@c))
    assert np.min(np.diff(p,axis=0))>-1.e-7 and err<1.e-6
    return p[:,driven],incoming,volume,qstar,err

def pair(k,tol,write=False):
    a,j,v,p,e=sim(s,g,k,tol)
    b,l,u,q,f=sim(g,s,k,tol)
    M=np.maximum(a,b); S=v+u; r=2-j-l
    Bmax=radius*factor[k]
    lo=np.divide(S,M,out=np.full_like(S,np.nan),where=M>0)
    gap=M-Bmax*r
    hi=np.divide(S,gap,out=np.full_like(S,np.nan),where=gap>0)
    total=S[-1]/M[-1]
    assert max(abs(p+q-p[g]))<1.e-9
    assert np.nanmax(lo)<c.sum()+1.e-6 and np.nanmin(hi)>c.sum()-1.e-6
    assert abs(total-c.sum())<1.e-6
    assert abs(p[g]-a[-1])<1.e-7 and abs(q[s]-b[-1])<1.e-7
    assert abs(v[-1]-p@c)<1.e-6 and abs(u[-1]-q@c)<1.e-6
    valid=(gap>0)&(r>=0)
    i=np.flatnonzero(valid & (hi<=lo*1.05))[0]
    # At roundoff zero the analytical interval degenerates. Retain only resolvable widths.
    hi[(hi-lo)<1.e-10]=np.nan
    if write:
        np.savetxt('run%d.csv'%(k+1),np.c_[times,a,b,j,l,v,u,M,r,lo,hi],delimiter=',',
           header='T,d1,d2,J1,J2,V1,V2,M,r,lower,upper',comments='')
    return [names[k],a[-1],v[-1],u[-1],total,v[-1]/S[-1],Bmax,times[i],lo[i],hi[i],max(e,f)],np.c_[a,b,v,u]

if __name__=='__main__':
    print('Max terminal distance',radius,'storage',c.sum())
    with open('summary.csv','w',newline='') as file:
        w=csv.writer(file)
        w.writerow(['law','Delta','V1','V2','C_est','fraction','B','first_sample_with_upper_under_1.05_lower','lower','upper','max_mass_error','tolerance_check'])
        for k in range(3):
            row,y=pair(k,1e-10,True)
            _,z=pair(k,1e-8)
            change=np.max(np.abs(y-z))
            assert change<1.e-5
            print(row,change)
            w.writerow(row+[change])
    print('Triangle', (2-np.sqrt(2))**2,1.5*(2-np.sqrt(2))**2,3*(2-np.sqrt(2))**2)


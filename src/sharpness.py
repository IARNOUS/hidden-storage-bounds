"""Reproduce the extremal family, error tests, and the finite-time comparisons."""
from fractions import Fraction as F
import csv, math
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import expm
from experiment import B,R,s,g,c,radius,factor

def leaf(K,t):
    # Stable scalar formula from two positive decay rates. I=1 and both resistances 1.
    f=(2+1/K+math.hypot(2,1/K))/2
    s=1/(K*f)
    a=-math.expm1(-s*t)
    b=-math.expm1(-f*t)
    x=((f-1)*a+(1-s)*b)/(f-s)
    z=(f*a-s*b)/(f-s)
    y=-math.expm1(-t)
    return x,y,z

def instance(K,theta,L=10):
    def residual(t):
        x,y,z=leaf(K,t)
        return 2*(2-x-y)-theta*y
    t=brentq(residual,0.,50*(1+K)*max(1,-math.log(theta)),xtol=1e-14,rtol=2e-15)
    x,y,z=leaf(K,t)
    assert 0<=z<=x+1e-11 and x<=y+1e-11
    assert abs(2*(2-x-y)/y-theta)<2e-11
    if 1e-3<=K<=1e3:
        p=np.eye(2)-expm(t*np.array([[-2,1],[1/K,-1/K]]))
        assert max(abs(p@np.ones(2)-[x,z]))<1e-9
    S=x+y+K*z
    ratio=(K+2)*y/S
    assert ratio>=1-1.e-10
    assert (1-theta)*ratio<=1+1.e-10
    scale=L*y/S
    return [theta,K,t,x,y,z,ratio,scale,t*scale,scale*(K+2),scale*S/y]

def match(theta,ratio,L=10):
    k=math.exp(brentq(lambda v:instance(math.exp(v),theta,L)[6]-ratio,-12,18))
    row=instance(k,theta,L)
    assert abs(row[-2]-ratio*L)<1e-8 and abs(row[-1]-L)<1e-9
    return row

def ramps():
    header=['theta','K','raw_stop','x','y','z','C_over_L','capacity_scale','scaled_stop','scaled_total','scaled_L']
    with open('family.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(header)
        for h in (.05,.1,.25,.5,.75,.9,.99,1.,1.05,1.25,1.5,2,3):
            for k in np.geomspace(.001,1e6,55):
                w.writerow(instance(k,h))
    with open('matched.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(header)
        for h,y in [(.5,1.1),(.5,1.5),(.5,1.9),(.5,1.99),(1.,3.),(1.,10.),(1.5,100.)]:
            row=match(h,y)
            print('Matched L=10: theta, K, scaled time, scaled total',*(round(v,7) for v in (h,row[1],row[-3],row[-2])))
            w.writerow(row)

def bounds():
    lap=(B/R)@B.T
    inv=np.linalg.pinv(lap,hermitian=True)
    D=inv.diagonal()[:,None]+inv.diagonal()[None,:]-2*inv
    B0=max(D[s].max(),D[g].max())
    print('radius',radius,'effective radius',B0,'port resistance',D[s,g])
    with open("comparison.csv","w",newline='') as f:
        w=csv.writer(f);w.writerow(['trial','bound','B','first_sample_5percent','L60','U60'])
        for i in range(3):
            data=np.loadtxt('run%d.csv'%(i+1),delimiter=',',skiprows=1)[1:]
            T,x,y,j1,j2,v1,v2,M,r,lo,u=data.T
            # g is the higher terminal when x>=y. Its source is I-J2, the other run’s shortfall.
            gap=abs(x-y)
            rH=np.where(x>=y,1-j2,1-j1)
            rL=np.where(x>=y,1-j1,1-j2)
            for what,base,extra in [('path',radius,False),('effective',B0,False),
                                    ('split path',radius,True),('split effective',B0,True)]:
                b=base*factor[i]
                adjust=np.zeros_like(T)
                if extra:
                    mask=(rH>1e-9)&(rL>=0)
                    adjust[mask]=gap[mask]*rL[mask]/rH[mask]
                low=M-b*r+adjust
                assert np.all(low*c.sum()<=v1+v2+1e-6)
                valid=(low>0)&(r>=0)
                ok=valid&(M<=1.05*low)
                idx=np.flatnonzero(ok)[0];j=np.flatnonzero(T==60)[0]
                u60=(v1[j]+v2[j])/low[j] if low[j]>0 else float('inf')
                row=[i+1,what,b,T[idx],lo[j],u60]
                print('Bounds',i+1,what,*[round(v,6) for v in row[2:]])
                w.writerow(row)

def inertia():
    # States x (middle), y (pump), q0 (middle to reservoir in deficit convention),
    # q1 (pump to middle). Unit forcing in the second row.
    A=[[F(z) for z in r] for r in [[0,0,-1,1],[0,0,0,-1],
             [1,0,F(-1,100),0],[-1,1,0,F(-1,100)]]]
    T=2
    assert max(sum(abs(z) for z in row) for row in A)<=3
    term=[F(0),F(2),F(0),F(0)]
    sums=[F(0)]*4
    for j in range(81):
        sums=[a+b for a,b in zip(sums,term)]
        term=[T*sum(a*b for a,b in zip(row,term))/(j+2) for row in A]
    tail=2*F(6**81,math.factorial(82))/(1-F(6,83))
    assert tail<F(1,10**55)
    x,y=sums[:2]
    assert F('0.70688')<x-tail and x+tail<F('0.70690')
    assert F('1.09363')<y-tail and y+tail<F('1.09366')
    assert 2*(x-tail)>y+tail
    print('Inertia',float(x),float(y),float(2*(x+y)/y),'tail',float(tail))

if __name__=='__main__':
    ramps();bounds();inertia()


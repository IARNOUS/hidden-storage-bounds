"""Checks for the note. The opening blocks use exact rational arithmetic.
Python 3 and NumPy are required. No downloads or user data are needed.
"""
from fractions import Fraction as F
T = F(1)
Q, theta = F(3), F(1,2)
s = (Q-(Q-1))/(Q-theta)
A = (Q+theta)/2
L = s/2
assert (s, A, L) == (F(2,5), F(7,4), F(1,5))

def upper(m):
    return (A-theta*m)/(1-theta)

def q(t):
    return Q-(Q-theta)*t

def volume(t):
    return t*(Q+q(t))/2

assert (upper(0),upper(L),upper(1)) == (F(7,2),F(33,10),F(5,2))
# Same flow from three reservoirs. The triangular excess has height 2.
L3=(3-1)**2/(2*(Q-theta))
assert L3==F(4,5) and upper(L3)==F(27,10)
assert upper(L3)<upper(L)
# At unit final flow the fraction left per identical tank is 1/4
# under gravity (2*sqrt(x)=1) or 1/2 under linear drainage (2*x=1).
assert 1-(F(1,2))**2==F(3,4)
assert 1-F(1,2)==F(1,2)
grid=[F(j,200) for j in range(201)]
# Figure 1. With s fixed, the line through (s,1) and (A,theta)
# has intercept s+(A-s)/(1-theta). Its slope is negative.
def intercept(s):
    return s+(A-s)/(1-theta)

assert (intercept(0),intercept(L3)) == (F(7,2), F(27,10))
assert intercept(0)-intercept(L3) == theta*L3/(1-theta)
for s0 in (F(0), L, L3):
    assert intercept(s0)==upper(s0)
    assert (intercept(s0)-A)/(intercept(s0)-s0)==theta
for t in grid:
    assert q(t)**2 == 9-5*volume(t)
    if q(t)<1:
        # Every earlier eligible line through (L3,1) has at least
        # the final line's intercept for this log-concave example.
        cap = L3+(volume(t)-L3)/(1-q(t))
        assert cap>=intercept(L3)
assert Q==3 and q(F(4,5))==1
print("Figure 1. Exact area, observed curve and both intercepts passed.")

# A specified split for each C between 2 and 5/2.
for j in range(101):
    a=1+F(j,200)
    for t in grid:
        h=2*(1-t)
        g=1-t/2
        x1=(1-t)**2
        x2=1-(t-t*t/4)/a
        assert h+g==q(t) and h*h==4*x1
        assert h>=x1>=0 and g>=x2>0
        assert 1-x1+a*(1-x2)==volume(t)
    assert a*x2==1+a-A
    # Right-hand derivative of the continuation at t = 1.
    assert (1+a-A)/(2*(1+a-A))==theta

# Empty one tank just after 24 s and give the rest of the flow to the other.
for sec in (F(24001,1000),F(25),F(27),F(30),F(40),F(55)):
    u=sec/60
    m=u/2
    C=upper(m)
    a=C-m
    assert C<upper(L)
    previous=Q
    for t in sorted(set(grid+[u])):
        h=max(0,1-t/u)
        g=q(t)-h
        x1=h*h
        x2=1-(volume(t)-m*(1-x1))/a
        assert g<previous and h>=x1>=0 and g>=x2>0
        assert h==(max(0,q(t)-q(u))/(Q-q(u)))
        previous=g
    assert x2==theta
    if sec==30: assert C==F(13,4)
    if sec==27: assert C==F(131,40)
print("One-minute examples passed (exact rational arithmetic).")

from math import exp, log
import numpy as np

# Exponential example from README and inverse-time example in Section 3.
assert abs((1.5-.5*(1-log(2)))/.5 - (2+log(2))) < 1e-14
L_inv=3*log(1.5)-1
m_inv=2*log(2)-1
def bound(t):
    rate=3/(1+t)
    return (3*log(1+t)-L_inv*rate)/(1-rate)

assert abs(bound(8)-9.77931293585074)<1e-11
assert abs(bound(15)-10.187313284195078)<1e-11
assert 8+m_inv>3*log(16)
assert 0.106 < 3/8-1+(3*log(8)-m_inv)/8 < 0.107
t=np.linspace(0.,15.,15001)
q=3/(1+t)
z=3*np.log1p(t)
h=np.maximum(1-t,0.)/(1+t)
g=q-h
u=np.minimum(t,1.)
v=2*np.log1p(u)-u
x=1-v/m_inv
y=1-(z-v)/8
assert min(x)>-1e-13 and min(y)>0
assert max(abs(m_inv*(1-x)+8*(1-y)-z))<1e-12
assert min(h-x)>-1e-12 and min(g-y)>-1e-12
assert np.all(np.diff(g)<0) and np.all(np.diff(h[:1001])<0)
print("Inverse-time example. Earlier and final upper limits",bound(8),bound(15))

# Integrate flows directly on a uniform time grid. The theorem is analytic.
def cumulative(flow,t):
    return np.r_[0.,np.cumsum((flow[1:]+flow[:-1])*np.diff(t)/2)]

def test_records():
    tested=0
    smallest=0.
    grid=np.linspace(0,1,16385)
    for n in (2,3,5):
        for Q in (n,n+.5,2*n):
            K=Q-n+1
            for theta in (.1,.5,.95):
                for T in (1.,2.5):
                    t=T*grid
                    decay=log(Q/theta)
                    for q in (Q+(theta-Q)*grid,                    # affine
                              Q*np.exp(-decay*grid),               # exponential
                              Q*np.exp(-decay*grid**2),            # flat at zero
                              Q*np.exp(-decay*np.maximum(.5*grid,1.5*grid-.5))):
                        z=cumulative(q,t)
                        A=z[-1]
                        assert A>T*(1-theta)/log(1/theta)
                        L=cumulative(np.maximum(q-K,0.),t)[-1]
                        U=(A-theta*L)/(1-theta)
                        assert U<A/(1-theta) and U>A
                        assert abs(A/(1-theta)-U-theta*L/(1-theta))<1e-9
                        prev=np.inf
                        # p below this cutoff makes g(T) = theta.
                        for fraction in (.85,.2,.02,.001):
                            p=fraction*log(K/theta)/decay
                            r=q/Q
                            g=np.minimum(q,K*r**p)
                            h=r**p*np.maximum(Q*r**(1-p)-K,0.)
                            assert max(abs(q-g-h))<1e-12
                            assert abs(g[-1]-theta)<1e-12
                            assert abs(h[0]/(n-1)-1)<1e-12 and h[-1]==0
                            assert np.all(np.diff(g)<0)
                            assert np.all(np.diff(h[h>0])<0)
                            v=cumulative(h,t)
                            m=v[-1]
                            assert L<m<prev
                            prev=m
                            # Near the upper limit for this split, then near A.
                            Up=(A-theta*m)/(1-theta)
                            for frac in (.001,.999):
                                C=A+frac*(Up-A)
                                assert A<C<Up<U
                                # h and m here are the aggregate residual flow and area.
                                # Dividing both by n-1 preserves the remaining fraction.
                                x=1-v/m
                                y=1-cumulative(g,t)/(C-m)
                                assert y[-1]>0
                                err=max(abs(m*(1-x)+(C-m)*(1-y)-z))
                                assert err<1.e-9
                                margin=min(min(h/(n-1)-x),min(g-y))
                                assert margin>=-1.e-8
                                smallest=min(smallest,margin)
                                tested+=1
    print("Power split checks",tested,"minimum sampled discharge minus fraction",smallest)

def test_pairs():
    # Test equality in the clock condition as well as both sides.
    count=0
    for T in (.5,1.,3.):
        t=np.linspace(0,T,16385)
        for theta in (.05,.5,.95):
            I=T*(1-theta)/log(1/theta)
            for A in (I,.9*I,1.1*I,2*I):
                upper=A/(1-theta)
                if A<I:
                    assert A<upper*(1-exp(-T/upper))
                    continue
                for frac in (.1,.75,.99):
                    C=A+frac*(upper-A)
                    m=min(T/5,C/5,(upper-C)*(1-theta)/(2*theta))
                    if A==I:
                        # Strict derivative bounds hold for small enough m.
                        while True:
                            w=theta**(t/T)
                            g=w-6*m*t*(T-t)/T**3
                            dg=w*log(theta)/T-6*m*(T-2*t)/T**3
                            if max(dg)<0 and min(dg+g/(C-m))>0:break
                            m*=.5
                            assert m>1.e-14
                    else:
                        m=min(m,(A-I)/2)
                        def area(B):return T*(B-theta)/log(B/theta)
                        lo,hi=1.,2.
                        while area(hi)<A-m:hi*=2
                        for _ in range(64):
                            mid=(lo+hi)/2
                            if area(mid)<A-m:lo=mid
                            else:hi=mid
                        g=hi**(1-t/T)*theta**(t/T)
                    v=cumulative(g,t)
                    y=1-v/(C-m)
                    assert abs(g[-1]-theta)<1e-12 and abs(m+v[-1]-A)<1e-7
                    assert min(g-y)>-1e-8 and min(y)>0
                    for n in (2,3,5):
                        a=m/(n-1)
                        assert 2*a<T
                        w=np.array([0.,.5,1.,1.5,2.,T/a])
                        h=np.maximum(1-w/2,0.)
                        x=h*h
                        assert np.all(h>=x) and x[0]==1 and x[-1]==0
                        assert abs(a*(n-1)+v[-1]-A)<1.e-7
                        count+=1
    print("Pair constructions checked",count,"including the boundary A = I.")

def test_nonbinding():
    """Equation (7) when theta >= 1. Cover both cases for h(T)."""
    tested = equal = dry = wet = 0
    t = np.linspace(0., 1., 8193)
    for n in (2, 3, 5, 10):
        for Q in (float(n), n+.5, 2.*n):
            K = Q-n+1.
            for theta in (1., 1.05, (Q+1.)/2, 1.+.8*(Q-1.)):
                decay = log(Q/theta)
                for q in (Q+(theta-Q)*t, Q*np.exp(-decay*t)):
                    q[0], q[-1] = Q, theta
                    z = cumulative(q,t)
                    A = z[-1]
                    # D is the total amount left at T. The theorem works
                    # for every positive D, without a largest value.
                    for ratio in (.01, 1., 1000., 100000.):
                        D = A*ratio
                        C = A+D
                        p = .5
                        while True:
                            g = np.minimum(q,K*(q/Q)**p)
                            v = cumulative(g,t)
                            G = v[-1]
                            if g[-1] > D/(D+G):break
                            p *= .5
                            assert p > 1.e-12
                        h = (q-g)/(n-1)
                        u = cumulative(h,t)
                        H = u[-1]
                        assert abs(h[0]-1) < 1.e-12
                        assert abs(g[0]-K) < 1.e-12
                        assert min(h) >= 0. and min(g) > 0.
                        assert np.all(np.diff(g)<0)
                        assert np.all(np.diff(h[h>0])<0)
                        if h[-1]>0.:
                            eps = min(.5*D/(n-1),.5*H*h[-1])
                            wet += 1
                        else:
                            eps = 0.
                            dry += 1
                        a = H+eps
                        b = G+D-(n-1)*eps
                        x = 1-u/a
                        y = 1-v/b
                        assert abs(a*(n-1)+b-C) < 1.e-12*C
                        assert np.max(abs(q-(n-1)*h-g)) < 1.e-12
                        assert np.max(abs(z-((n-1)*u+v))) < 1.e-10
                        assert min(x) >= -1.e-12 and min(y) > 0.
                        assert min(h-x) >= -1.e-8 and min(g-y) >= -1.e-8
                        assert (eps==0.) == (h[-1]==0.)
                        assert g[-1] > y[-1]
                        tested += 1
                        equal += theta == 1.
    assert wet>0 and dry>0 and equal>0
    print(f"Unbounded-range checks {tested}, including {equal} at theta = 1.")
    print(f"Other reservoirs empty in {dry} and still flowing in {wet}.")

def test_counts():
    # For a fixed curve, the ranges are nested from n=2 through floor(Q).
    tests=0
    t=np.linspace(0.,1.,4097)
    for Q in (3.,4.5,8.,15.1):
        for theta in (.01,.5,.99):
            for q in (Q+(theta-Q)*t, Q*np.exp(-log(Q/theta)*t)):
                A=cumulative(q,t)[-1]
                pair=A/(1-theta)
                prev=pair
                for n in range(2,int(Q)+1):
                    L=cumulative(np.maximum(q-(Q-n+1),0.),t)[-1]
                    U=(A-theta*L)/(1-theta)
                    assert prev>U>A
                    prev=U
                    tests+=1
    print(f"Nested upper limits checked {tests}.")


def check_profiles():
    """Check (6) against the individual release, including a corner and emptying."""
    t=np.linspace(0.,1.,2049)
    a=1.8
    examples=[
        np.exp(-.4*t),                                # affine in release
        np.exp(-.3*t-.5*t*t),                         # smooth
        np.exp(-np.maximum(.2*t,.9*t-.35)),           # corner at time 1/2
        1-t,                                          # reaches zero at endpoint
    ]
    for rate in examples:
        u=cumulative(rate,t)
        assert np.all(np.diff(u)>0)
        slopes=np.diff(rate)/np.diff(u)
        assert np.max(np.diff(slopes))<1.e-8
        # For any proposed volume the gap is concave, including
        # volumes where the endpoint test correctly rejects the fit.
        for vol in (u[-1],a,10.):
            gap=rate-(1-u/vol)
            assert abs(np.min(gap)-min(gap[0],gap[-1]))<1.e-10
    # An inverse-time decline has the opposite curvature.
    h=1/(1+t)
    assert np.min(np.diff(np.diff(h)/np.diff(cumulative(h,t))))>0
    print("Rate versus individual release. Four endpoint tests and the curvature control passed.")

from paired import check_curves
check_curves()
check_profiles()
test_records()
test_pairs()
test_nonbinding()
test_counts()

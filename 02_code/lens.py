"""Dimensionless weak-field point source lensing (Abe 2010; Toki et al. 2011)."""
import numpy as np

def point(u):
    u=np.asarray(u,float)
    return (u*u+2)/(u*np.sqrt(u*u+4)), 1/(u*u+2)

def ellis(u):
    # Positive image radius r: r^3-u*r^2-1=0. Negative radius s:
    # s^3+u*s^2-1=0. Monotonic equations solved by vectorised Newton.
    u=np.asarray(u,float)
    if np.any(u<=0): raise ValueError('Point-source magnification diverges at u=0')
    r=np.maximum(u,1.)+0.5/(1+u*u)
    s=1/np.sqrt(1+u)
    for _ in range(12):
        r -= (r-u-r**-2)/(1+2*r**-3)
        s -= (s+u-s**-2)/(1+2*s**-3)
    ap=r/u/(1+2*r**-3); am=s/u/(1+2*s**-3)
    mag=ap+am
    shift=((ap*r-am*s)/mag-u)/u  # multiply by vector u for shift
    return mag,shift

def checks():
    from scipy.optimize import minimize_scalar,brentq
    u=np.geomspace(.001,100,500)
    a,c=ellis(u)
    r=np.array([brentq(lambda x:x-z-1/x**2,1e-5,z+2) for z in u]); s=np.array([brentq(lambda x:x+z-1/x**2,1e-5,1.1) for z in u]); ap=r/u/(1+2/r**3); am=s/u/(1+2/s**3)
    np.testing.assert_allclose(a,ap+am,rtol=1e-10)
    np.testing.assert_allclose(c,((ap*r-am*s)/(ap+am)-u)/u,rtol=1e-7,atol=1e-10)
    assert np.all(point(u)[0]>1)
    assert abs(a[-1]-1)<1e-5
    opt=minimize_scalar(lambda x:float(ellis(x)[0]),bounds=(1,4),method='bounded')
    t=np.linspace(-20,20,50001)
    offsets=[]
    for b,ref in zip([.2,.5,1.,1.5],[-.03,-.08,-.16,-.20]):
        v=np.hypot(t,b); d=float(np.min(b*(ellis(v)[1]-point(v)[1])))
        assert abs(d-ref)<.005
        offsets.append(d)
    return {'toki_transverse_delta_thetaE':offsets,'u_at_minimum' :float(opt.x),'minimum_flux_ratio':float(opt.fun),'dimming_percent':float(100*(1-opt.fun))}
if __name__=='__main__': print(checks())

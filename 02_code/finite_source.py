"""Uniform finite-source disk integrals in lens-centred polar coordinates.
Dimensionless source angular radius rho; A and radial centroid-shift coefficient.
Refs: Tsukamoto & Gong, PRD 97 084051 (2018); Lee et al., MNRAS 407 1597 (2010);
Toki et al., ApJ 740 121 (2011). Uses our weak-field point-image equations.
"""
import numpy as np
from functools import lru_cache
from numpy.polynomial.legendre import leggauss
from lens import point,ellis
@lru_cache(None)
def nodes(n):
 x,w=leggauss(n);return (1+x)/2,w/2

def disk(u,rho,model,nang=96,nrad=40):
 """Return magnification A_disk and radial shift coefficient C_disk; shift vector = C_disk * vector u.
 Lens-centred quadrature removes the integrable 1/r singularity with Jacobian r.
 Outside disk transform angle by sin(phi)=(rho/u)*sin(alpha) to smooth limb.
 Inside disk integrate angle 0..pi and radius 0..positive intersection.
 """
 u0=np.asarray(u,dtype=float);v=u0.reshape(-1);rho=float(rho)
 if rho==0:return model(u0)
 assert rho>0 and np.all(v>=0)
 t,wt=nodes(nang);z,wz=nodes(nrad)
 A=np.empty_like(v);C=np.empty_like(v)
 for start in range(0,len(v),256):
  sl=slice(start,start+256);x=v[sl,None];inside=x<rho
  alpha=np.pi/2*t[None,:]
  xx=np.maximum(x,rho)
  ph_out=np.arcsin(np.clip(rho/xx*np.sin(alpha),0,1))
  dph_out=np.pi/2*(rho/xx)*np.cos(alpha)/np.maximum(np.cos(ph_out),1e-300)
  phi=np.where(inside,np.pi*t[None,:],ph_out);dphi=np.where(inside,np.pi,dph_out)
  cos=np.cos(phi);sin=np.sin(phi)
  root=np.sqrt(np.maximum(rho*rho-x*x*sin*sin,0))
  root=np.where(inside,root,rho*np.cos(alpha))
  maxr=x*cos+root
  # Stable positive intersection for backwards rays of inside-disk geometry.
  numer=np.maximum(rho*rho-x*x,0)
  stable=np.divide(numer,root-x*cos,out=np.zeros_like(maxr),where=(root-x*cos)>0)
  maxr=np.where(inside & (cos<0),stable,maxr)
  # Outside: lower radius computed by stable division of product of quadratic roots.
  minr=np.where(inside,0.,np.divide(np.maximum(x*x-rho*rho,0),maxr,out=np.zeros_like(maxr),where=maxr>0))
  dr=maxr-minr
  r=np.maximum(minr[:,:,None]+dr[:,:,None]*z[None,None,:],1e-300)
  mag,c=model(r)
  weights=2*(wt[None,:,None]*dphi[:,:,None])*(wz[None,None,:]*dr[:,:,None])*r
  wg=mag*weights
  norm=wg.sum(axis=(1,2))
  A[sl]=norm/(np.pi*rho*rho)
  diff=(r*cos[:,:,None]*(1+c)-x[:,:,None])
  delta=(wg*diff).sum(axis=(1,2))/norm
  C[sl]=np.divide(delta,x[:,0],out=np.zeros_like(delta),where=x[:,0]>0)
 return A.reshape(u0.shape),C.reshape(u0.shape)
def check():
 rows=[]
 for rho in [.01,.1,.5,1.,2.,4.]:
  u=np.r_[0.,rho*np.array([.01,.1,.5,.95,.99,.999,1,1.001,1.01,1.05,1.5,2,5,10]),20.]
  for name,m in [('point',point),('ellis',ellis)]:
   a,c=disk(u,rho,m);ah,ch=disk(u,rho,m,192,80)
   er=np.max(abs(a-ah)/ah);es=np.max(abs((c-ch)*u))
   assert er<3e-5,(rho,name,er);assert es<3e-5,(rho,name,es)
   if name=='point':
    np.testing.assert_allclose(a[0],np.sqrt(rho*rho+4)/rho,rtol=5e-8);assert np.all(a>1)
   assert c[0]==0 and np.all(np.isfinite(a)) and np.all(np.isfinite(c))
   rows.append(dict(rho=rho,model=name,max_relative_A_error=float(er),max_abs_centroid_error_thetaE=float(es)))
 for m in [point,ellis]:
  u=np.array([.15,.5,1.5,3.,10.]);a,c=disk(u,1e-4,m);ap,cp=m(u)
  np.testing.assert_allclose(a,ap,rtol=1e-6);np.testing.assert_allclose(u*c,u*cp,atol=1e-6)
 return rows
if __name__=='__main__':
 import json
 print(json.dumps(check(),indent=2))

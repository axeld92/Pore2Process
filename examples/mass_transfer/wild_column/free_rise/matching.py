"""Match water-side velocities to a divergence-free periodic bulk around moving bubbles.

For r=b(n,t)+h the volume element is r² dh dOmega. F=r*w and Q=r²*dh/dt
obey dQ/dh + div_S F = -2*r*b_t. The matching correction is a surface
gradient whose angular divergence closes this identity. No oxygen data enter.
"""
import argparse
import math
from pathlib import Path
import numpy as np
from . import run,charts
from .. import run as base

def project_faces(u):
    # Normal faces are at i*dx, tangential coordinates at (j+.5)*dx.
    n=u.shape[0]
    faces=np.stack([.5*(u[...,j]+np.roll(u[...,j],1,axis=j)) for j in range(3)],axis=-1)
    div=sum(np.roll(faces[...,j],-1,axis=j)-faces[...,j] for j in range(3))
    k=2*np.pi*np.fft.fftfreq(n);kz=k[:n//2+1]
    sym=-4*(np.sin(k[:,None,None]/2)**2+np.sin(k[None,:,None]/2)**2+np.sin(kz[None,None,:]/2)**2)
    sym[0,0,0]=1
    p=np.fft.irfftn(np.fft.rfftn(div)/sym,s=(n,n,n),axes=(0,1,2))
    for j in range(3):faces[...,j]-=p-np.roll(p,1,axis=j)
    return faces

def sample_faces(f,x,L):
    n=f.shape[0];q=x*n/L
    out=np.zeros((len(x),3))
    for j in range(3):
        ix=np.floor(q-.5).astype(int);ix[:,j]=np.floor(q[:,j]+.5).astype(int)-1
        for o in np.ndindex(tuple(3 if i==j else 2 for i in range(3))):
            ind=ix+o;dis=abs(q-(ind+.5));z=abs(q[:,j]-ind[:,j])
            wt=np.maximum(1-dis,0);wt[:,j]=np.where(z<=.5,.75-z*z,.5*np.maximum(1.5-z,0)**2)
            out[:,j]+=np.prod(wt,axis=1)*f[tuple((ind%n).T)+(j,)]
    return out

def operators(ns,et,ep,degree):
    eps=1e-4;Y=charts.harmonics(ns,degree)
    dY=[(charts.harmonics(ns*np.cos(eps)+e*np.sin(eps),degree)-
          charts.harmonics(ns*np.cos(eps)-e*np.sin(eps),degree))/(2*eps) for e in (et,ep)]
    weight=(1-ns[:,0]**2)**.25
    inv=np.linalg.pinv(weight[:,None]*Y)*weight[None,:]
    L=np.array([l*(l+1) for m in range(degree+1) for l in range(m,degree+1) for _ in range(2 if m else 1)])
    return Y,dY,inv,L

def build(name,H=.22,variant='matched',nt=32,nph=64):
    c=run.case(name);root=run.OUT/name;n=c.get('cells',2**c['lev']);L=c['width'];nb=len(c['centres'])
    chart=charts.build(name,variant,nt=nt,nphi=nph)
    bpath=chart/'charts.bin'
    marker=chart/'matching.json'
    spec=dict(chart=base.sha(bpath),source=base.sha(Path(__file__)),H=H)
    import json
    if marker.exists() and json.loads(marker.read_text())['inputs']==spec:return chart
    with bpath.open('rb') as f:
        nf,nb,nt,nph,n=np.fromfile(f,'<i4',5);L,dt,_,_=np.fromfile(f,'<f8',4)
        cent=np.fromfile(f,'<f8',nf*nb*3).reshape(nf,nb,3)
        m=np.fromfile(f,'<f4').astype(float).reshape(nf,nb,nt*nph,6)
    ns,et,ep=charts.angles(nt,nph);Y,dY,pinv,ell=operators(ns,et,ep,9)
    b=m[:,:,:,0];bt=np.gradient(b,dt,axis=0,edge_order=2)
    dh=np.loadtxt(root/'history.dat',skiprows=1,ndmin=2);speed=[]
    for j in range(nb):
        hh=dh[dh[:,2]==j];vel=np.gradient(hh[:,4:7],hh[:,0],axis=0,edge_order=2)
        speed.append(vel[[abs(hh[:,0]-k*dt).argmin() for k in range(nf)]])
    # Output per direction: b_t, div(F0), div(FH), E', grad(psi)[3], FH[3].
    extra=np.empty((nf,nb,nt*nph,10),dtype='<f4');monopoles=[];residuals=[];face_errors=[];overlaps=[]
    for i in range(nf):
        a=np.memmap(root/f'frame_{i:04d}.f32',mode='r',dtype='<f4',shape=(n,n,n,4))
        face=project_faces(a[...,1:].astype(float))
        face_errors.append(float(np.max(abs(sum(np.roll(face[...,j],-1,axis=j)-face[...,j] for j in range(3))))))
        face.astype('<f4').tofile(chart/f'face_{i:04d}.f32')
        for j in range(nb):
            rad=b[i,j];r=rad+H;w=m[i,j,:,3:];grb=[der@(pinv@rad) for der in dY]
            pos=cent[i,j]+r[:,None]*ns
            if nb>1:
                k=1-j;dd=pos-cent[i,k];dd-=L*np.rint(dd/L)
                ds=np.linalg.norm(dd,axis=1);other=charts.harmonics(dd/ds[:,None],9)@(pinv@b[i,k])
                overlaps.append(float(np.mean(ds-other<H)))
            v=sample_faces(face,pos,L)-speed[j][i];wo=charts.project(v,ns)
            F0=rad[:,None]*w;FH=r[:,None]*wo
            def divergence(F):
                # Trace of the tangential derivative of a tangent vector.
                coeff=pinv@F
                return sum(np.sum((dd@coeff)*e,axis=1) for dd,e in zip(dY,(et,ep),strict=True))
            div0=divergence(F0);divH=divergence(FH)
            target=r*r*(np.sum(v*ns,axis=1)-bt[i,j])-r*sum(g*np.sum(e*wo,axis=1) for g,e in zip(grb,(et,ep),strict=True))
            integ=-H*((2*rad+H)*bt[i,j]+.5*(div0+divH))
            delta=target-integ;coef=pinv@delta;monopoles.append(float(coef[0]));coef[0]=0.
            ev=Y@coef;psi=coef/np.maximum(1,ell);grad=sum((dd@psi)[:,None]*e for dd,e in zip(dY,(et,ep),strict=True))
            residuals.append(float(np.sqrt(np.mean(((target-integ-ev)/(r*r))**2))))
            extra[i,j]=np.column_stack((bt[i,j],div0,divH,ev,grad,FH))
    with (chart/'shell.bin').open('wb') as f:
        np.array([H],dtype='<f8').tofile(f);extra.tofile(f)
    base.write(marker,dict(inputs=spec,max_face_divergence=max(face_errors),max_monopole=max(abs(x) for x in monopoles),
                           max_outer_velocity_rms=max(residuals),max_overlap_fraction=max(overlaps,default=0)))
    return chart

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('names',nargs='+');p.add_argument('--width',type=float,default=.22);p.add_argument('--variant',default='matched')
    a=p.parse_args()
    for name in a.names:print(build(name,a.width,a.variant),flush=True)

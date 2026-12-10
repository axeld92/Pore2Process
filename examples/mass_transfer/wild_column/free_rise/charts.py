"""Smooth body-fitted coordinates from VOF volumes and pure-water velocities."""
from pathlib import Path
import json
import math
import numpy as np
from . import run
from .. import run as base

def harmonics(x,degree):
    """Real spherical harmonics; x[:,0] is the polar axis."""
    z=x[:,0]; t=x[:,1]+1j*x[:,2]; out=[]
    for m in range(degree+1):
        v=np.ones(len(z),dtype=complex)
        for j in range(1,m+1): v*=-(2*j-1)*t
        prev=np.zeros_like(v)
        for l in range(m,degree+1):
            norm=math.sqrt((2*l+1)*math.factorial(l-m)/math.factorial(l+m)*(2 if m else 1))
            out.append(v.real*norm)
            if m:out.append(v.imag*norm)
            u=((2*l+1)*z*v-(l+m)*prev)/(l-m+1)
            prev,v=v,u
    return np.stack(out,axis=1)

def fibonacci(n):
    x=1-2*(np.arange(n)+.5)/n;a=np.arange(n)*math.pi*(3-math.sqrt(5))
    r=np.sqrt(1-x*x)
    return np.stack([x,r*np.cos(a),r*np.sin(a)],axis=1)

def interpolate(a,pos,L):
    n=a.shape[0];q=pos/L*n-.5; ix=np.floor(q).astype(int); t=q-ix;value=0.
    for i in range(2):
        for j in range(2):
            for k in range(2):
                o=[i,j,k];w=np.prod(np.where(o,t,1-t),axis=1)
                value=value+w*a[tuple(((ix+o)%n).T)]
    return value

def radial(field,cen,ds,r,L):
    # Select the first outward crossing. Neighbouring bubbles can lie on the same ray.
    dx=L/field.shape[0]; m=round(1.7*r/dx*4)+1
    rr=np.linspace(.38*r,1.9*r,m)
    ps=cen+ds[:,None,:]*rr[None,:,None]
    f=interpolate(field,ps.reshape(-1,3),L).reshape(len(ds),m)
    if f[:,0].max()>.5 or not np.all(np.any(f>.5,axis=1)):
        raise ValueError("A gas pocket cannot be represented by a single radial surface")
    jj=np.argmax(f>.5,axis=1);i=np.arange(len(ds));den=f[i,jj]-f[i,jj-1]
    return rr[jj-1]+(rr[jj]-rr[jj-1])*(.5-f[i,jj-1])/den

def extrapolate(field,pos,L,factor):
    # Fit an affine velocity to pure water cell centres. The support strictly
    # excludes interface and gas cells, including when a second bubble is nearby.
    n=field.shape[0]; grid=pos*n/L-.5
    offsets=np.stack(np.meshgrid(*[np.arange(-3,4)]*3,indexing='ij'),axis=-1).reshape(1,-1,3)
    nodes=np.rint(grid).astype(int)[:,None,:]+offsets
    d=nodes-grid[:,None,:]; d2=np.einsum('nki,nki->nk',d,d)
    v=field[tuple((nodes%n).transpose(2,0,1))]
    w=np.exp(-d2/(2*factor**2))*(d2<(2.8*factor)**2)*(v[:,:,0]>.999)
    A=np.concatenate((np.ones((*d.shape[:2],1)),d),axis=2)
    M=np.einsum('nki,nkj->nij',w[:,:,None]*A,A)
    if np.min(np.linalg.eigvalsh(M)[:,0])<1e-6:raise ValueError("Insufficient one-sided water support")
    F=np.einsum('nki,nkj->nij',w[:,:,None]*A,v[:,:,1:])
    return np.linalg.solve(M,F)[:,0,:]

def angles(nt=26,np_=48):
    th=(np.arange(nt)+.5)*math.pi/nt;ph=np.arange(np_)*2*math.pi/np_
    t,p=np.meshgrid(th,ph,indexing='ij');st,ct,sp,cp=np.sin(t),np.cos(t),np.sin(p),np.cos(p)
    n=np.stack((ct,st*cp,st*sp),axis=-1).reshape(-1,3)
    et=np.stack((-st,ct*cp,ct*sp),axis=-1).reshape(-1,3)
    ep=np.stack((0*p,-sp,cp),axis=-1).reshape(-1,3)
    return n,et,ep

def project(v,n):return v-n*np.einsum('ij,ij->i',n,v)[:,None]

def build(name,variant='main',deg=4,fit=1.,nt=26,nphi=48):
    c=run.case(name);root=run.OUT/name; folder=root/('chart_'+variant);folder.mkdir(exist_ok=True,parents=True)
    n=c.get('cells',2**c['lev']);L=c['width'];h=np.loadtxt(root/'history.dat',skiprows=1,ndmin=2)
    dt=c['frame'];times=np.arange(round(c['end']/dt)+1)*dt;nb=len(c['centres'])
    identity=dict(carrier=base.sha(run.HERE/'carrier.c'),charts=base.sha(Path(__file__)),config=base.sha(root/'case.in'),degree=deg,
                  support=fit,nt=nt,nphi=nphi,variant=variant)
    if (folder/'summary.json').exists() and json.loads((folder/'summary.json').read_text())['inputs']==identity:return folder
    if not(root/'completed.json').exists():raise RuntimeError("Flow run incomplete: "+name)
    eye=np.eye(3);ds=fibonacci(510);B=harmonics(ds,deg);Bpinv=np.linalg.pinv(B)
    dirs,et,ep=angles(nt,nphi);qB=harmonics(dirs,deg);dB=[];step=.0001
    for basis in [et,ep]:
        xp=dirs*np.cos(step)+basis*np.sin(step);xm=dirs*np.cos(step)-basis*np.sin(step)
        dB.append((harmonics(xp,deg)-harmonics(xm,deg))/(2*step))
    coef=[];centres=[];areas=[];rms=[];maxmiss=[];vols=[];vus=[];links=[]
    for k in range(nb):
        hh=h[h[:,2]==k]; cc=hh[:,4:7];vel=np.gradient(cc,hh[:,0],axis=0,edge_order=2)
        ids=[np.abs(hh[:,0]-t).argmin() for t in times]
        if np.max(np.abs(hh[ids,0]-times))>1e-6:raise ValueError("Missing shape record")
        centres.append(cc[ids]);vus.append(vel[ids]);vols.append(hh[ids,3]);areas.append(hh[ids,11])
    centres=np.array(centres);vus=np.array(vus);vols=np.array(vols)
    shapes=np.zeros((len(times),nb,B.shape[1]));velcoef=np.zeros((*shapes.shape,3))
    for ti,t in enumerate(times):
        a=np.memmap(root/f'frame_{ti:04d}.f32',dtype='<f4',mode='r',shape=(n,n,n,4))
        for k in range(nb):
            cen=centres[k,ti];rr=radial(a[:,:,:,0],cen,ds,c['centres'][k][3],L)
            shape=Bpinv@rr;sr=B@shape
            shape*= (vols[k,ti]/(4*math.pi/3*np.mean(sr**3)))**(1/3);sr=B@shape
            rms.append(float(np.sqrt(np.mean((rr-sr)**2))/(L/n)));maxmiss.append(float(np.max(abs(rr-sr))/(L/n)))
            pos=cen+sr[:,None]*ds
            vs=extrapolate(a,pos,L,fit)-vus[k,ti]
            shapes[ti,k]=shape;velcoef[ti,k]=Bpinv@vs
        del a
    Rt=np.gradient(shapes,dt,axis=0,edge_order=2)
    stats=[];allframes=[]
    for ti,t in enumerate(times):
        blocks=[]
        for k in range(nb):
            s=shapes[ti,k];b=qB@s;bt=qB@Rt[ti,k];v=qB@velcoef[ti,k];w=project(v,dirs)
            grad=np.stack([m@s for m in dB]);factor=np.sqrt(1+np.sum(grad**2,axis=0)/b**2)
            # div_S(b P v)=grad_S(b).(P v)+ b[sum e_i.(d_i v)-2 n.v].
            div=np.zeros(len(b))
            for bb,dd,gr in zip([et,ep],dB,grad,strict=True):
                div+=gr*np.einsum('ij,ij->i',w,bb)+b*np.einsum('ij,ij->i',dd@velcoef[ti,k],bb)
            div-=2*b*np.einsum('ij,ij->i',dirs,v)
            K=-2*bt/b-div/b**2
            blocks.append(np.column_stack((b,factor,K,w)))
            integ=2*math.pi**2*np.mean(b*b*factor*np.sqrt(1-dirs[:,0]**2))
            stats.append((ti,k,integ,areas[k][ti]))
        allframes.append(blocks)
    with (folder/'charts.bin').open('wb') as f:
        np.array([len(times),nb,nt,nphi,n],dtype='<i4').tofile(f)
        np.array([L,dt,c['props'][0],base.conditions()[1]['D_m2_s']],dtype='<f8').tofile(f)
        centres.transpose(1,0,2).astype('<f8').tofile(f)
        np.asarray(allframes,dtype='<f4').tofile(f)
    area=np.array(stats)
    summary=dict(inputs=identity,shape_rms_cells=max(rms),max_point_misfit_cells=max(maxmiss),
                 max_area_relative_error=float(max(abs(area[:,2]/area[:,3]-1))),
                 mean_area_ratio_last=float(np.mean((area[:,2]/area[:,3])[area[:,0]>=.75*(len(times)-1)])),
                 field_shapes=[len(times),nb,nt,nphi,n])
    base.write(folder/'summary.json',summary)
    return folder

if __name__=='__main__':
    import argparse
    a=argparse.ArgumentParser();a.add_argument('names',nargs='+');a.add_argument('--variant',default='main');a.add_argument('--degree',type=int,default=4);a.add_argument('--support',type=float,default=1.)
    o=a.parse_args()
    for name in o.names:print(build(name,o.variant,o.degree,o.support),flush=True)

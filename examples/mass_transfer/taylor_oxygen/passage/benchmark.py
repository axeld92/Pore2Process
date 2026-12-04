"""Manufactured 3D rotating liquid around a saturated sphere with known absorption."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import sha,write_json
from .grid import Box
from .carrier import H,U0


def sphere(folder,m=24,levels=28):
    box=Box(m)
    radius=.30
    g=(radius/np.linalg.norm(box.nodes,axis=1))**3
    shell=np.linspace(0.,1.,levels+1)**2.25
    ge=g[box.edges].mean(1)
    lam=np.cbrt(ge[:,None]+shell*(1.-ge[:,None]))
    points=.5*(lam[:,1:,None]+lam[:,:-1,None])*box.edge_mid[:,None,:]
    r=np.linalg.norm(points,axis=2)
    # Solid-body rotation near the interface tapers to rest before reaching any wall.
    omega=np.array([1.4,-.8,2.])
    velocity=np.cross(omega,points)*np.clip((.47-r)/.10,0.,1.)[:,:,None]
    area=.5*np.diff(lam**2,axis=1)
    q=np.einsum('eki,ei->ek',velocity,box.side_vector)*area
    weights=area*np.linalg.norm(box.side_vector,axis=1)[:,None]/box.width[:,None]
    faces=(q,weights,np.zeros(box.nc))
    folder.mkdir(parents=True,exist_ok=False)
    from .grid import write_interval
    projection=write_interval(folder/'flow0.bin',box,g,g,.25,shell,faces,faces)
    np.stack([g[box.corners],g[box.corners]]).astype('<f8').tofile(folder/'gas.bin')
    np.savetxt(folder/'regions.txt',[[-radius,radius,-.12,.12]]*2)
    (folder/'grid.txt').write_text(f'{m} {levels} 2 0 .25\n'+' '.join(map(str,shell))+'\n0 .25\n')
    eps=1-box.base@g[box.corners].mean(1)/4
    # Isotropic oxygen remains radially symmetric under any rotation about the centre.
    t=np.array([.0001,.0002]); d=2e-9; R=radius*H
    mass=4*np.pi*R**2*(2*np.sqrt(d*t/np.pi)+d*t/R)/(4*H**3)
    exact=-eps*np.log1p(-mass/eps)/t
    early=eps*np.log((1-mass[0]/eps)/(1-mass[1]/eps))/(t[1]-t[0])
    write_json(folder/'geometry.json',dict(n=0,m=m,nr=levels,start_star=0.,end_star=.25,
        passage_s=.25*H/U0,liquid_fraction=eps,exact_cumulative_kLa_s_inv=exact.tolist(),
        exact_early_kLa_s_inv=early,chart_area_relative_error=box.area(g)/(4*np.pi*radius**2)-1,
        projection=projection,prepared_sha256={p.name:sha(p) for p in sorted(folder.iterdir())}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path); p.add_argument('--m',type=int,default=24)
    a=p.parse_args(); sphere(a.folder,a.m)

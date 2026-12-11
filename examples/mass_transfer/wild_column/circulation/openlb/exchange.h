// SPDX-License-Identifier: GPL-2.0-or-later
// Conservative projection between the liquid cells and an exchange grid of fixed physical spacing.
#pragma once
namespace column {
struct Stencil{std::array<int,8> idx{};std::array<double,8> w{};};
struct Node{olb::CellID id; V x;int k;Stencil s;};
struct Bin{double vol=0.,gas=0.;V u{0.},previous{0.},acc{0.},curl{0.},force{0.};};
struct Exchange{
 int nx,nz;double h,radius,height,dv,dx,dt;std::vector<Node> nodes;std::vector<Bin> bins;
 std::vector<double> levelMass,levelForce;
 Exchange(double rad,double depth,double spacing,double vol,double ds,double step,int levels):
   nx(int(std::ceil(2*rad/spacing))+4),nz(int(std::ceil(depth/spacing))+4),h(spacing),radius(rad),height(depth),dv(vol),dx(ds),dt(step),bins(nx*nx*nz),levelMass(levels),levelForce(levels){}
 int idx(int i,int j,int k)const{return (i*nx+j)*nz+k;}
 Stencil weights(V x,bool liquidOnly)const{
  Stencil s;double X[3]={x[0]/h+.5*(nx-1),x[1]/h+.5*(nx-1),x[2]/h+1.5};int i[3];double f[3];
  for(int l=0;l<3;l++){int dim=l==2?nz:nx;X[l]=std::clamp(X[l],.000001,dim-1.000001);i[l]=int(std::floor(X[l]));f[l]=X[l]-i[l];}
  double sum=0.;int a=0;
  for(int ii=0;ii<2;ii++)for(int jj=0;jj<2;jj++)for(int kk=0;kk<2;kk++,a++){
   int n=idx(i[0]+ii,i[1]+jj,i[2]+kk);s.idx[a]=n;
   s.w[a]=(ii?f[0]:1-f[0])*(jj?f[1]:1-f[1])*(kk?f[2]:1-f[2])*(liquidOnly?(bins[n].vol>1e-18):1.);sum+=s.w[a];
  }
  if(!(sum>1e-10))throw std::runtime_error("No liquid within exchange stencil");
  for(auto& w:s.w)w/=sum;
  return s;
 }
 void add(olb::CellID id,V x,int k){
  nodes.push_back({id,x,k,weights(x,false)});auto& n=nodes.back();
  for(int a=0;a<8;a++)bins[n.s.idx[a]].vol+=dv*n.s.w[a];
  levelMass[k]+=dv;
 }
 template<class B>void gather(B& block,double delta){
  for(auto& n:bins){n.previous=n.u;n.u=V(0.);n.force=V(0.);n.gas=0.;}
  for(const auto& n:nodes){auto c=block.get(n.id);double u[3];c.computeU(u);V v{u[0],u[1],u[2]};v*=dv*dx/dt;
   for(int a=0;a<8;a++)bins[n.s.idx[a]].u+=n.s.w[a]*v;}
  for(auto& n:bins)if(n.vol>1e-18)n.u*=1/n.vol;
  for(int i=1;i<nx-1;i++)for(int j=1;j<nx-1;j++)for(int k=1;k<nz-1;k++){
   auto& b=bins[idx(i,j,k)];if(b.vol<1e-18)continue;V grad[3]{};int ii=idx(i,j,k);
   for(int l=0;l<3;l++){
    int stride=l==0?nx*nz:l==1?nz:1;auto &m=bins[ii-stride],&p=bins[ii+stride];
    int a=m.vol>1e-18,z=p.vol>1e-18;grad[l]=(a+z)?((z?p.u:b.u)-(a?m.u:b.u))/(h*(a+z)):V(0.);
   }
   b.acc=(b.u-b.previous)/delta+b.u[0]*grad[0]+b.u[1]*grad[1]+b.u[2]*grad[2];
   b.curl=V{grad[1][2]-grad[2][1],grad[2][0]-grad[0][2],grad[0][1]-grad[1][0]};
  }
 }
 V interp(const Stencil& s,V Bin::*field)const{V v(0.);for(int a=0;a<8;a++)v+=s.w[a]*(bins[s.idx[a]].*field);return v;}
 void deposit(const Stencil& s,double volume,V f){
  for(int a=0;a<8;a++){auto& b=bins[s.idx[a]];b.gas+=s.w[a]*volume;b.force+=s.w[a]*f;}
 }
 template<class B>double scatter(B& block,bool coupled){
  for(auto& n:bins)if(n.vol>1e-18)n.force*=1/n.vol;
  std::fill(levelForce.begin(),levelForce.end(),0.);
  // In a closed incompressible liquid the section-mean axial body force is a pressure gradient.
  // Subtract it after conservatively depositing the original full force.
  std::vector<V> local(nodes.size(),V(0.));double integral=0.;
  for(size_t i=0;i<nodes.size();i++){auto& n=nodes[i];auto f=interp(n.s,&Bin::force);local[i]=f;levelForce[n.k]+=dv*f[2];integral+=dv*f[2];}
  double scale=dt*dt/dx;
  for(size_t i=0;i<nodes.size();i++){auto& n=nodes[i];V a=local[i];a[2]-=levelForce[n.k]/levelMass[n.k];block.get(n.id).template setField<olb::descriptors::FORCE>(coupled?scale*a:V(0.));}
  return integral;
 }
};
}

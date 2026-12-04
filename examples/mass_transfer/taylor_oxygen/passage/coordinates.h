// SPDX-License-Identifier: GPL-2.0-or-later
// Conservative chart fluxes mapped back to the physical Cartesian velocity.
#pragma once
#include <olb.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <vector>

namespace passage {
using V = olb::Vector<double,3>;
using Path = std::filesystem::path;
constexpr std::array<double,3> half{2.,.5,.5};

template<class T>
void readBinary(const Path& path, std::vector<T>& data) {
  std::ifstream in(path, std::ios::binary);
  in.read(reinterpret_cast<char*>(data.data()), data.size()*sizeof(T));
  if (!in || in.peek()!=std::ifstream::traits_type::eof()) throw std::runtime_error("Incomplete or extra data in "+path.string());
}

inline V boundaries(V p) {
  if (p[0]>=2.) p[0]-=4.;
  if (p[0]<-2.) p[0]+=4.;
  for (int d=1;d<3;++d) {
    if (p[d]>.5) p[d]=1.-p[d];
    if (p[d]<-.5) p[d]=-1.-p[d];
  }
  return p;
}

struct Chart {
  int axis,j,k,cell,face;
  double a,b,lambda,g,ga,gb,gt,s,distance;
  V outer;
};
struct Velocity { V u; double ds; };

struct Field {
  Path dir;
  int m,nr,nt,nc,index=-1;
  std::array<int,3> count;
  std::array<int,6> offset;
  std::array<int,8193> radialIndex;
  double start,end,origin=0.,interval=1.;
  std::vector<double> times,edge,coeff;
  std::vector<float> flux;
  std::vector<std::array<double,2>> tips,body;
  int nativeN=0;
  std::vector<float> pocket0,pocket1;
  std::vector<unsigned char> nearPocket;
  explicit Field(const Path& folder):dir(folder) {
    std::ifstream in(dir/"grid.txt");
    in>>m>>nr>>nt>>start>>end;
    if (!in || m<2 || nr<2 || nt<2) throw std::runtime_error("Invalid native transport grid");
    count={4*m,m,m};
    nc=0;
    for (int f=0;f<6;++f) {
      int d=f/2; offset[f]=nc; nc+=count[(d+1)%3]*count[(d+2)%3];
    }
    edge.resize(nr+1); times.resize(nt);
    for (double& v:edge) in>>v;
    for (double& v:times) in>>v;
    if (!in) throw std::runtime_error("Incomplete transport timeline");
    for (int i=0;i<=8192;++i) radialIndex[i]=std::clamp(int(std::upper_bound(edge.begin(),edge.end(),i/8192.)-edge.begin())-1,0,nr-1);
    coeff.resize(size_t(nt)*nc*4); readBinary(dir/"gas.bin",coeff);
    for (size_t i=0;i<coeff.size();i+=4) {
      double* c=coeff.data()+i;
      c[3]+=c[0]-c[1]-c[2]; c[1]-=c[0]; c[2]-=c[0];
    }
    flux.resize(size_t(nc)*nr*6);
    std::ifstream limits(dir/"regions.txt");
    tips.resize(nt); body.resize(nt);
    for (int t=0;t<nt;++t) limits>>tips[t][0]>>tips[t][1]>>body[t][0]>>body[t][1];
    if (!limits) throw std::runtime_error("Missing the time-dependent gas and slug extents");
  }
  void select(int i) {
    if (index==i) return;
    index=i; origin=times[i]; interval=times[i+1]-times[i];
    readBinary(dir/("flow"+std::to_string(i)+".bin"),flux);
    if (nativeN) {
      readBinary(dir/("pocket"+std::to_string(i)+".bin"),pocket0);
      readBinary(dir/("pocket"+std::to_string(i+1)+".bin"),pocket1);
      std::fill(nearPocket.begin(),nearPocket.end(),0);
      for(int x=0;x<4*nativeN;++x) for(int y=0;y<nativeN;++y) for(int z=0;z<nativeN;++z) {
        auto id=pocketIndex(x,y,z);
        if(std::min(pocket0[id],pocket1[id])>0.) continue;
        for(int a=-2;a<=1;++a) for(int b=-2;b<=1;++b) for(int c=-2;c<=1;++c)
          nearPocket[pocketIndex(x+a,y+b,z+c)]=1;
      }
    }
  }
  size_t pocketIndex(int x,int y,int z) const {
    return (size_t((x+4*nativeN)%(4*nativeN))*nativeN+std::clamp(y,0,nativeN-1))*nativeN+std::clamp(z,0,nativeN-1);
  }
  void enablePockets() {
    auto bytes=std::filesystem::file_size(dir/"pocket0.bin");
    nativeN=std::lround(std::cbrt(double(bytes)/(4*sizeof(float))));
    size_t size=size_t(4)*nativeN*nativeN*nativeN;
    if (!nativeN || size*sizeof(float)!=bytes) throw std::runtime_error("Invalid native pocket field");
    pocket0.resize(size); pocket1.resize(size); nearPocket.resize(size);
  }
  double pocketDistance(const V& p,double f) const {
    double gx=(p[0]+2.)*nativeN,gy=std::clamp((p[1]+.5)*nativeN-.5,0.,nativeN-1.),
           gz=std::clamp((p[2]+.5)*nativeN-.5,0.,nativeN-1.);
    int x=std::floor(gx),y=std::min(int(gy),nativeN-2),z=std::min(int(gz),nativeN-2);
    if (!nearPocket[pocketIndex(x,y,z)]) return 1.;
    double a=gx-x,b=gy-y,c=gz-z,phi=0.;
    V gradient{0.,0.,0.};
    for(int i=0;i<2;++i) for(int j=0;j<2;++j) for(int k=0;k<2;++k) {
      auto id=pocketIndex(x+i,y+j,z+k);
      double v=pocket0[id]+f*(pocket1[id]-pocket0[id]);
      double wi=i?a:1.-a,wj=j?b:1.-b,wk=k?c:1.-c;
      phi+=wi*wj*wk*v;
      gradient[0]+=(2*i-1)*wj*wk*v; gradient[1]+=(2*j-1)*wi*wk*v; gradient[2]+=(2*k-1)*wi*wj*v;
    }
    return phi/(nativeN*std::max(1e-12,std::sqrt(gradient*gradient)));
  }
  int indexAt(double t) const {
    return std::clamp(int(std::upper_bound(times.begin(),times.end(),t)-times.begin())-1,0,nt-2);
  }
  Chart chart(const V& p,double f,bool distance=true) const {
    const V scaled{p[0]*.5,p[1]*2.,p[2]*2.};
    int d=std::abs(scaled[1])>std::abs(scaled[0]) ? 1:0;
    if (std::abs(scaled[2])>std::abs(scaled[d])) d=2;
    const int j=(d+1)%3,k=(d+2)%3,face=2*d+(p[d]>=0.);
    double l=std::max(1e-10,std::abs(scaled[d]));
    const V e=p/l;
    const double a0=std::clamp((e[j]+half[j])*m,0.,double(count[j]));
    const double b0=std::clamp((e[k]+half[k])*m,0.,double(count[k]));
    const int ia=std::min(int(a0),count[j]-1),ib=std::min(int(b0),count[k]-1);
    const double a=a0-ia,b=b0-ib;
    const int cell=offset[face]+ia*count[k]+ib;
    const double* c=&coeff[4*(size_t(index)*nc+cell)];
    const double* next=c+4*nc;
    double v[4];
    for (int n=0;n<4;++n) v[n]=c[n]+f*(next[n]-c[n]);
    const double g=v[0]+a*v[1]+b*(v[2]+a*v[3]),ga=v[1]+b*v[3],gb=v[2]+a*v[3];
    double gt=((next[0]-c[0])+a*(next[1]-c[1])+b*((next[2]-c[2])+a*(next[3]-c[3])))/interval;
    const double level=l*l*l-g,s=level/(1.-g);
    double dn=0.;
    if (distance) {
      const double nj=-ga*m/l,nk=-gb*m/l,nd=(3*l*l-(e[j]*nj+e[k]*nk))/half[d];
      dn=level/std::sqrt(nd*nd+nj*nj+nk*nk);
    }
    return {d,j,k,cell,face,a,b,l,g,ga,gb,gt,s,dn,e};
  }
  Velocity velocity(const Chart& p) const {
    const double s=std::clamp(p.s,0.,1.);
    int level=radialIndex[std::min(8192,int(s*8192))];
    while (level+1<nr && s>=edge[level+1]) ++level;
    const float* q=&flux[(size_t(p.cell)*nr+level)*6];
    const double z=(s-edge[level])/(edge[level+1]-edge[level]);
    const double* c=&coeff[4*(size_t(index)*nc+p.cell)];
    const double* next=c+4*nc;
    const double mixed=(next[3]-c[3])/interval;
    // Zero-face-flux corrections enforce the bilinear (pointwise) geometric conservation law.
    const double qa=q[0]+p.a*(q[1]-q[0])+.5*(p.a*p.a-p.a)*((next[1]-c[1])/interval+mixed*p.b);
    const double qb=q[2]+p.b*(q[3]-q[2])+.5*(p.b*p.b-p.b)*((next[2]-c[2])/interval+.5*mixed);
    const double da=qa/(1.-p.g), db=qb/(1.-p.g);
    const double ds=(q[4]+z*(q[5]-q[4]))/(1.-p.g);
    const double dl=((1.-s)*(p.gt+p.ga*da+p.gb*db)+(1.-p.g)*ds)/(3.*p.lambda*p.lambda);
    V u=p.outer*dl;
    u[p.j]+=p.lambda*da/m; u[p.k]+=p.lambda*db/m;
    return {u,ds};
  }
  V atShell(const Chart& candidate,double s) const {
    return candidate.outer*std::cbrt(candidate.g+(1.-candidate.g)*s);
  }
  bool inSlug(const V& x,double f) const {
    const auto& a=tips[index]; const auto& b=tips[index+1];
    return x[0]<a[0]+f*(b[0]-a[0]) || x[0]>a[1]+f*(b[1]-a[1]);
  }
  int source(const V& x,double f) const {
    const auto& a=body[index]; const auto& b=body[index+1];
    if (x[0]<a[0]+f*(b[0]-a[0])) return 3;
    if (x[0]>a[1]+f*(b[1]-a[1])) return 2;
    const double y=std::abs(x[1]),z=std::abs(x[2]);
    return std::min(y,z)<.414213562373095*std::max(y,z) ? 0:1;
  }
};
}

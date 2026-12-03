// SPDX-License-Identifier: GPL-2.0-or-later
// A one-way embedded, cell-centred patch. Both lattices evolve in the
// interior using the exact stock dynamics used by the parent carrier.
#include "carrier.h"
#include <array>
#include <filesystem>
#include <set>
#include <vector>

namespace zoom {
using namespace olb;
using namespace olb::descriptors;
using State = std::array<double,43>; // phi, pressure, velocity, f_neq, g_neq
using Pops = std::array<double,38>;
using Pos = std::array<int,3>;
using Bounds = std::array<int,6>;

struct Input {
  int n, r, start;
  double width;
  Bounds parent, patch;
  std::vector<int> frames;
  std::set<int> output;
  Input() {
    std::ifstream in("patch.in");
    in>>n>>r>>width>>start;
    for (int& v:parent) in>>v;
    for (int& v:patch) in>>v;
    int count,step;
    in>>count;
    for (int k=0;k<count;++k) {in>>step; frames.push_back(step);}
    in>>count;
    for (int k=0;k<count;++k) {in>>step; output.insert(step);}
    if (!in || frames.size()<2 || frames.front()!=start || output.empty())
      throw std::runtime_error("Invalid patch schedule");
  }
};

struct Source {
  const Input& in;
  std::filesystem::path dir;
  Pos shape;
  std::vector<State> data;
  Source(const Input& input,const std::filesystem::path& parentDir):in(input),dir(parentDir) {
    for (int d=0;d<3;++d) shape[d]=in.parent[2*d+1]-in.parent[2*d]+1;
    data.resize(size_t(shape[0])*shape[1]*shape[2]);
  }
  void read(int step) {
    std::ifstream file(dir/("parent_"+std::to_string(step)+".bin"),std::ios::binary);
    file.read(reinterpret_cast<char*>(data.data()),data.size()*sizeof(State));
    if (!file || file.peek()!=std::ifstream::traits_type::eof()) throw std::runtime_error("Bad parent volume");
  }
  State sample(Pos pos) const {
    Pos base;
    std::array<double,3> w;
    for (int d=0;d<3;++d) {
      const double coordinate=in.patch[2*d]-in.parent[2*d]-.5+(pos[d]+.5)/in.r;
      base[d]=std::floor(coordinate); w[d]=coordinate-base[d];
      if (base[d]<0 || base[d]+1>=shape[d]) throw std::runtime_error("Unbracketed patch boundary");
    }
    State result{};
    for (int dx=0;dx<2;++dx) for (int dy=0;dy<2;++dy) for (int dz=0;dz<2;++dz) {
      const auto& src=data[((base[0]+dx)*shape[1]+base[1]+dy)*shape[2]+base[2]+dz];
      const double weight=(dx?w[0]:1-w[0])*(dy?w[1]:1-w[1])*(dz?w[2]:1-w[2]);
      for (int k=0;k<43;++k) result[k]+=weight*src[k];
    }
    return result;
  }
};

struct Patch {
  const Input& in;
  const double tau, tauPhi, accel, sigma;
  Pos size;
  Patch(const Input& cfg):in(cfg),tau(.5+3*carrier::Config::nu),tauPhi(.8),
    accel(28.454*carrier::Config::nu*(.36/cfg.n)/(cfg.n*cfg.n*std::pow(cfg.r,3))),
    sigma(carrier::Config::nu*(.36/cfg.n)/(cfg.r*carrier::Config::capillary)) {
    for (int d=0;d<3;++d) size[d]=in.r*(in.patch[2*d+1]-in.patch[2*d]+1);
  }
  template<class C,class G>
  Pops population(C& c,G& g,State s,bool initial) const {
    const double widthRatio=4.*in.r/in.width;
    double phaseSlope=1.;
    if (widthRatio!=1.) {
      const double old=s[0];
      if (old<=0. || old>=1.) { s[0]=std::clamp(old,0.,1.); phaseSlope=0.; }
      else {
        s[0]=.5*(1.+std::tanh(widthRatio*std::atanh(2.*old-1.)));
        phaseSlope=widthRatio*s[0]*(1.-s[0])/(old*(1.-old));
      }
    }
    c.template setField<RHO>(.2+.8*s[0]); // MP equilibrium uses the local physical density.
    const double velocityScale=1./in.r, stressScale=velocityScale*velocityScale;
    Vector<double,3> u{s[2]*velocityScale,s[3]*velocityScale,s[4]*velocityScale};
    double pressure=s[1]*stressScale;
    if (initial) {
      g.template setField<OLD_PHIU>(s[0]*u);
      g.template setField<VELOCITY>(u);
    }
    Pops q;
    c.getDynamics()->computeEquilibrium(c,pressure,u.data(),q.data());
    g.getDynamics()->computeEquilibrium(g,s[0],u.data(),q.data()+19);
    // Under diffusive scaling the viscous stress scales as 1/r² and the
    // forced odd momentum as 1/r³. The phase flux scales as 1/r and the
    // leading even phase departure as 1/r². r=1 recovers both populations.
    for (int k=0;k<19;++k) {
      int opp=descriptors::opposite<carrier::Flow>(k);
      double hydroEven=.5*(s[5+k]+s[5+opp]), hydroOdd=.5*(s[5+k]-s[5+opp]);
      double phaseEven=.5*(s[24+k]+s[24+opp]), phaseOdd=.5*(s[24+k]-s[24+opp]);
      q[k]+=stressScale*(hydroEven+velocityScale*hydroOdd);
      q[19+k]+=phaseSlope*(stressScale*phaseEven+velocityScale*phaseOdd);
    }
    return q;
  }
  template<class NS,class AC>
  void observe(int step,NS& ns,AC& phase) const {
    const int mid=(in.n/2+1-in.patch[4])*in.r;
    if (mid<4 || mid+3>=size[2]) throw std::runtime_error("Mid-plane outside refined patch");
    std::ofstream out("slice_"+std::to_string(step)+".bin",std::ios::binary);
    double pmin=1.,pmax=0.,umax=0.;
    for (int x=0;x<size[0];++x) for (int y=0;y<size[1];++y) for (int z=mid-2;z<mid+2;++z) {
      auto cell=phase.get(x,y,z);
      const double phi=cell.computeRho();
      const auto u=cell.template getField<VELOCITY>();
      if (!std::isfinite(phi) || !std::isfinite(norm(u))) throw std::runtime_error("Nonfinite patch velocity or phase");
      pmin=std::min(pmin,phi); pmax=std::max(pmax,phi); umax=std::max(umax,norm(u));
      const std::array<double,4> row{phi,u[0],u[1],u[2]};
      out.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    if (!out || pmin<-.15 || pmax>1.15 || umax>.15) throw std::runtime_error("Invalid refined patch state");
    std::ofstream stats("observations.txt",std::ios::app);
    stats<<std::setprecision(17)<<step<<' '<<pmin<<' '<<pmax<<' '<<umax<<'\n';
  }
  void run(const std::filesystem::path& parentDir) const {
    using namespace carrier;
    IndicatorCuboid3D<double> box({double(size[0]-1),double(size[1]-1),double(size[2]-1)}, {0.,0.,0.});
    Mesh<double,3> mesh(box,1.,1);
    mesh.setOverlap(2);
    Model::ParametersD params;
    Model model(params,mesh);
    auto& geometry=model.getGeometry();
    geometry.rename(0,1);
    if (geometry.getStatistics().getNvoxel(1)!=size_t(size[0])*size[1]*size[2])
      throw std::runtime_error("Unexpected native patch dimensions");
    auto& ns=model.getLattice(names::NavierStokes{}); auto& phase=model.getLattice(names::Component1{});
    ns.setUnitConverter<UnitConverter<double,Flow>>(1.,1.,double(in.n*in.r),.36/(in.n*in.r),Config::nu,1.);
    phase.setUnitConverter(ns.getUnitConverter());
    dynamics::set<Hydro>(ns,geometry,1);
    dynamics::set<Interface>(phase,geometry,1);
    auto bulk=geometry.getMaterialIndicator(1);
    auto& coupling=model.setCouplingOperator("PhaseFlow",LiangPostProcessor{},
                                      names::NavierStokes{},ns,names::Component1{},phase);
    coupling.restrictTo(bulk);
    coupling.setParameter<LiangPostProcessor::RHOS>({Config::gasDensity,1.});
    coupling.setParameter<LiangPostProcessor::TAUS>({tau,tau});
    coupling.setParameter<LiangPostProcessor::W>(in.width);
    coupling.setParameter<LiangPostProcessor::SIGMA>(sigma);
    coupling.setParameter<LiangPostProcessor::SWITCH>(1.);
    ns.setParameter<OMEGA>(1./tau);
    ns.setParameter<collision::TRT::MAGIC>((3*Config::nu)*(1.6-.5));
    phase.setParameter<OMEGA>(1./tauPhi);
    phase.setParameter<INTERFACE_WIDTH>(in.width);
    phase.setParameter<EPSILON>(1.5*in.width);
    AnalyticalConst3D<double,double> one(1.), relaxation(tau);
    ns.defineField<SCALAR>(bulk,one);
    ns.defineField<TAU_EFF>(bulk,relaxation);
    fields::set<EXTERNAL_FORCE>(ns,bulk,Vector<double,3>{accel,0.,0.});
    phase.addPostProcessor<stage::PreCoupling>(bulk,meta::id<RhoStatistics>());
    auto& comm=phase.getCommunicator(stage::PreCoupling());
    comm.requestOverlap(1); comm.requestField<STATISTIC>(); comm.exchangeRequests();
    ns.initialize(); phase.initialize(); ns.setStatisticsOff(); phase.setStatisticsOff();
    auto couple=[&](){comm.communicate();phase.executePostProcessors(stage::PreCoupling());comm.communicate();coupling.apply();};
    auto& nb=ns.getBlock(0); auto& pb=phase.getBlock(0);
    Source src(in,parentDir); src.read(in.start);
    std::vector<Pos> shell;
    for (int x=0;x<size[0];++x) for (int y=0;y<size[1];++y) for (int z=0;z<size[2];++z) {
      const Pos p{x,y,z};
      auto c=nb.get(x,y,z); auto g=pb.get(x,y,z);
      const auto q=population(c,g,src.sample(p),true);
      for (int k=0;k<19;++k) {c[k]=q[k]; g[k]=q[19+k];}
      if (std::min({x,y,z,size[0]-1-x,size[1]-1-y,size[2]-1-z})<2) shell.push_back(p);
    }
    couple();
    std::vector<Pops> left(shell.size()),right(shell.size());
    auto cache=[&](std::vector<Pops>& target) {
      #pragma omp parallel for schedule(static)
      for (size_t i=0;i<shell.size();++i) {
        const auto p=shell[i]; auto c=nb.get(p[0],p[1],p[2]); auto g=pb.get(p[0],p[1],p[2]);
        // Computing the equilibrium temporarily sets RHO. Restore the live
        // field, which belongs to the current fine time, before any collision.
        const double rho=c.template getField<RHO>();
        target[i]=population(c,g,src.sample(p),false);
        c.template setField<RHO>(rho);
      }
    };
    cache(left);
    for (size_t j=1;j<in.frames.size();++j) {
      src.read(in.frames[j]); cache(right);
      const int substeps=in.r*in.r;
      const int first=substeps*in.frames[j-1], last=substeps*in.frames[j];
      for (int step=first+1;step<=last;++step) {
        ns.collideAndStream(); phase.collideAndStream();
        const double t=double(step-first)/(last-first);
        #pragma omp parallel for schedule(static)
        for (size_t i=0;i<shell.size();++i) {
          const auto p=shell[i]; auto c=nb.get(p[0],p[1],p[2]); auto g=pb.get(p[0],p[1],p[2]);
          for (int k=0;k<19;++k) {
            c[k]=left[i][k]+t*(right[i][k]-left[i][k]);
            g[k]=left[i][19+k]+t*(right[i][19+k]-left[i][19+k]);
          }
        }
        couple();
        if (in.output.contains(step)) observe(step,nb,pb);
      }
      left.swap(right);
    }
  }
};
}

int main(int argc,char** argv) {
  olb::initialize(&argc,&argv);
  try {
    if (argc!=2) throw std::runtime_error("Expected the native parent directory");
    zoom::Input in; zoom::Patch(in).run(argv[1]);
  } catch (const std::exception& e) {std::cerr<<e.what()<<std::endl; return 1;}
}

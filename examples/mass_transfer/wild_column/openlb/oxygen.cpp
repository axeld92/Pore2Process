// SPDX-License-Identifier: GPL-2.0-or-later
// OpenLB stochastic characteristics for steady dissolved oxygen outside a sphere.
#include <olb.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

namespace wild {
using namespace olb::descriptors;
using Descriptor=PARTICLE_DESCRIPTOR<3,GENERAL_TMP<3>>;
using Particle=olb::particles::Particle<double,Descriptor>;
using System=olb::particles::ParticleSystem<double,Descriptor>;
using V=olb::Vector<double,3>;

struct Field {
  int nr, nm;
  double far, radialScale;
  std::vector<double> r,m,e,h;
  explicit Field(const char* path) {
    std::ifstream f(path,std::ios::binary);
    std::int32_t dims[2]{};
    f.read(reinterpret_cast<char*>(dims),sizeof(dims)); nr=dims[0];nm=dims[1];
    if (!f || nr<3 || nm<3 || nr>10000 || nm>10000) throw std::runtime_error("Bad velocity dimensions");
    auto read=[&](std::vector<double>& v,std::size_t n) {
      v.resize(n); f.read(reinterpret_cast<char*>(v.data()),n*sizeof(double));
    };
    read(r,nr);read(m,nm);read(e,size_t(nr)*nm);read(h,size_t(nr)*nm);
    if (!f || f.peek()!=std::ifstream::traits_type::eof() || r.front()!=1. ||
        m.front()!=-1. || m.back()!=1. || !std::is_sorted(r.begin(),r.end()))
      throw std::runtime_error("Malformed or incomplete velocity file");
    far=r.back();radialScale=(nr-1)/std::log1p((far-1.)/.1);
  }
  std::array<double,2> velocity(double g,double mu) const {
    g=std::clamp(g,0.,far-1.); mu=std::clamp(mu,-1.,1.);
    int i=std::clamp(int(radialScale*std::log1p(10.*g)),0,nr-2);
    double idx=(mu+1.)*.5*(nm-1);
    int j=std::clamp(int(idx),0,nm-2);
    double a=(g-(r[i]-1.))/(r[i+1]-r[i]), b=idx-j;
    int k=j*nr+i;
    auto val=[&](const std::vector<double>& v) {
      return (1-b)*((1-a)*v[k]+a*v[k+1])+b*((1-a)*v[k+nr]+a*v[k+nr+1]);
    };
    return {val(e),val(h)};
  }
};

struct Replica {
  std::mt19937_64 rng;
  std::normal_distribution<double> normal;
  std::uniform_real_distribution<double> uniform;
  std::uint64_t steps=0;
  int escaped=0,completed=0,maxSteps=0;
};

bool touched(double a,double b,double variance,Replica& s) {
  if (b<=0.) return true;
  if (a*b>34.*variance) return false;
  return s.uniform(s.rng)<std::exp(-a*b/variance);
}
V position(double r,double mu) {
  // Rotational invariance allows rotation back to this meridian after each step.
  return V{r*std::sqrt(std::max(0.,1.-mu*mu)),0.,r*mu};
}
struct Dynamics final:olb::particles::dynamics::ParticleDynamics<double,Descriptor> {
  const Field& field;
  std::vector<Replica>& reps;
  const int per;
  const double kap,dt0;
  Dynamics(const Field& f,std::vector<Replica>& p,int n,double k,double dt):
    field(f),reps(p),per(n),kap(k),dt0(dt) {}
  void process(Particle& particle,double) override {
    auto& s=reps[particle.getId()/per];
    V x=particle.getField<GENERAL,POSITION>();
    double r=std::sqrt(x*x),mu=x[2]/r;
    for (int iter=1;iter<=2000000;++iter) {
      double gap=r-1., dt=std::min(.20,dt0*(1.+20.*gap));
      double variance=kap*dt, sigma=std::sqrt(2.*variance);
      auto a=field.velocity(gap,mu);
      // Midpoint step along -u. E is u_r/(r-1), H is -u_theta/sin(theta).
      double gm=gap*(1.-.5*dt*a[0]);
      double mm=std::clamp(mu-.5*dt*(1.-mu*mu)*a[1]/r,-1.,1.);
      auto mid=field.velocity(gm,mm);
      double ga=gap-dt*gm*mid[0];
      double ma=std::clamp(mu-dt*(1.-mm*mm)*mid[1]/(1.+gm),-1.,1.);
      if (!(ga>0.)) return; // incomplete replica is rejected by the caller
      double ra=1.+ga;
      double radial=ra+sigma*s.normal(s.rng),polar=sigma*s.normal(s.rng),az=sigma*s.normal(s.rng);
      r=std::sqrt(radial*radial+polar*polar+az*az);
      mu=std::clamp((radial*ma-polar*std::sqrt(std::max(0.,1.-ma*ma)))/r,-1.,1.);
      bool gas=touched(ga,r-1.,variance,s);
      bool far=!gas && (ra>=field.far || touched(field.far-ra,field.far-r,variance,s));
      if (gas || far) {
        s.escaped+=far; ++s.completed; s.steps+=iter;s.maxSteps=std::max(s.maxSteps,iter);
        particle.setField<GENERAL,POSITION>(position(r,mu));
        return;
      }
    }
  }
};

void run(const char* file,double kap,double gap,double dt,int replicas,int per,unsigned seed,const char* output) {
  Field field(file);
  if (!(kap>0. && gap>0. && 1.+gap<field.far && dt>0.) || replicas<2 || per<2)
    throw std::invalid_argument("Invalid transport parameters");
  std::vector<Replica> reps(replicas);
  System particles(size_t(per)*replicas);
  for (int i=0;i<replicas;++i) {
    auto& s=reps[i];std::seed_seq seeds{seed,unsigned(i)};s.rng.seed(seeds);
    for (int j=0;j<per;++j) {
      const double mu=2.*(j+s.uniform(s.rng))/per-1.;
      auto p=particles.get(size_t(i)*per+j);
      p.setField<GENERAL,POSITION>(position(1.+gap,mu));
    }
  }
  particles.defineDynamics<Dynamics>(field,reps,per,kap,dt);
  #pragma omp parallel for schedule(static)
  for (int i=0;i<replicas;++i) particles.process(size_t(i)*per,size_t(i+1)*per,1.);
  std::ofstream out(output);
  out<<"replica paths escaped total_steps max_steps\n";
  for (int i=0;i<replicas;++i) {
    const auto& s=reps[i];
    if (s.completed!=per) throw std::runtime_error("Unfinished trajectories; no estimate available");
    out<<i<<" "<<per<<" "<<s.escaped<<" "<<s.steps<<" "<<s.maxSteps<<"\n";
  }
  if (!out) throw std::runtime_error("Failed to write OpenLB trajectory counts");
}
}
int main(int argc,char** argv) {
  olb::initialize(&argc,&argv);
  try {
    if (argc!=9) throw std::invalid_argument("Expected velocity.bin kappa gap dt replicas paths_per_rep seed output");
    wild::run(argv[1],std::stod(argv[2]),std::stod(argv[3]),std::stod(argv[4]),std::stoi(argv[5]),
              std::stoi(argv[6]),std::stoul(argv[7]),argv[8]);
  } catch (const std::exception& e) {std::cerr<<e.what()<<"\n";return 1;}
}

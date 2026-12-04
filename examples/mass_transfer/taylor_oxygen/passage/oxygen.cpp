// SPDX-License-Identifier: GPL-2.0-or-later
// Three-dimensional stochastic characteristics of the liquid advection-diffusion equation.
#include "coordinates.h"
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <omp.h>

namespace passage {
using namespace olb::descriptors;
using Descriptor=PARTICLE_DESCRIPTOR<3,GENERAL_TMP<3>>;
using Particle=olb::particles::Particle<double,Descriptor>;
using System=olb::particles::ParticleSystem<double,Descriptor>;
constexpr double Dstar=2.e-9/(400.e-6*.5), timeUnit=400.e-6/.5;
constexpr std::array<double,11> bins{0.,.3,.8,1.7,3.5,7.,14.,30.,64.,128.,2000.}; // µm
constexpr int nb=bins.size()-1;

struct Random {
  using result_type=uint64_t;
  uint64_t state=0;
  static constexpr uint64_t min() { return 0; }
  static constexpr uint64_t max() { return UINT64_MAX; }
  uint64_t operator()() {
    uint64_t z=(state+=0x9e3779b97f4a7c15ULL);
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
  }
  double uniform() { return (double((*this)()>>11)+.5)*0x1p-53; }
};
struct Sample {
  Random rng;
  std::normal_distribution<double> normal;
  double weight=0.,hit=-1.;
  V initial{};
  int source=-1;
  bool slug=false;
};
inline bool touches(double oldDistance,double newDistance,double diffusivityTime,Random& rng) {
  if (newDistance<=0.) return true;
  if (diffusivityTime==0. || oldDistance*newDistance>32.*diffusivityTime) return false;
  return rng.uniform()<std::exp(-oldDistance*newDistance/diffusivityTime);
}

struct Dynamics final:olb::particles::dynamics::ParticleDynamics<double,Descriptor> {
  Field& field;
  std::vector<Sample>& samples;
  double diffusivity;
  double first=0.;
  int steps=0;
  Dynamics(Field& f,std::vector<Sample>& p,double d):field(f),samples(p),diffusivity(d) {}
  // Advance s with its normal flux near the material surface. This keeps a zero-diffusivity
  // trajectory on its liquid side even on a curved, translating and deforming interface.
  static double shell(double s,double ds,double h) {
    return s*std::exp(std::clamp(h*ds/s,-6.,6.));
  }
  void process(Particle& particle,double h) override {
    auto& tracer=samples[particle.getId()];
    if (tracer.hit>=0. || tracer.weight==0.) return;
    V x=particle.getField<GENERAL,POSITION>();
    const double variance=diffusivity*std::abs(h),sigma=std::sqrt(2.*variance);
    for (int i=0;i<steps;++i) {
      const double t=first+i*h, f=(t-field.origin)/field.interval, df=h/field.interval;
      const Chart old=field.chart(x,f,false);
      const Velocity va=field.velocity(old);
      V xm=boundaries(x+.5*h*va.u);
      Chart mid=field.chart(xm,f+.5*df,false);
      if (old.s>0. && old.s<.25) {
        xm=field.atShell(mid,shell(old.s,va.ds,.5*h));
        mid=field.chart(xm,f+.5*df,false);
      }
      const Velocity vm=field.velocity(mid);
      V adv=boundaries(x+h*vm.u);
      Chart aa=field.chart(adv,f+df);
      if (old.s>0. && old.s<.25 && mid.s>0.) {
        adv=field.atShell(aa,old.s*std::exp(std::clamp(h*vm.ds/mid.s,-6.,6.)));
        aa=field.chart(adv,f+df);
      }
      if (!(aa.distance>0.)) throw std::runtime_error("Deterministic path crossed the gas surface");
      const double pocketBefore=field.nativeN ? field.pocketDistance(adv,f+df):1.;
      if (pocketBefore<=0.) { tracer.hit=t+h; tracer.source=4; break; }
      if (diffusivity==0.) { x=adv; continue; }
      for (int d=0;d<3;++d) adv[d]+=sigma*tracer.normal(tracer.rng);
      x=boundaries(adv);
      const double d1=field.chart(x,f+df).distance;
      if (touches(aa.distance,d1,variance,tracer.rng)) {
        tracer.hit=t+h;
        tracer.source=field.source(x,f+df);
        break;
      }
      if (field.nativeN && touches(pocketBefore,field.pocketDistance(x,f+df),variance,tracer.rng)) {
        tracer.hit=t+h; tracer.source=4; break;
      }
    }
    particle.setField<GENERAL,POSITION>(x);
  }
};

void initialise(System& particles,std::vector<Sample>& samples,Field& field,double t,
                int tile,int reps,uint64_t seed) {
  const double f=(t-field.origin)/field.interval;
  for (int rep=0;rep<reps;++rep) for (int face=0;face<6;++face) {
    int d=face/2,j=(d+1)%3,k=(d+2)%3;
    for (int a=0;a<tile;++a) for (int b=0;b<tile;++b) {
      size_t group=((size_t(rep)*6+face)*tile+a)*tile+b;
      Random ray{seed+group};
      ray.state=ray();
      V e; e[d]=half[d]*(face%2 ? 1.:-1.);
      e[j]=half[j]*(2*(a+ray.uniform())/tile-1.);
      e[k]=half[k]*(2*(b+ray.uniform())/tile-1.);
      const double gas=std::cbrt(field.chart(e,f,false).g),length=std::sqrt(e*e)*400.;
      for (int bin=0;bin<nb;++bin) {
        size_t index=group*nb+bin;
        const double lo=std::min(1.,gas+bins[bin]/length),hi=std::min(1.,gas+bins[bin+1]/length);
        auto& p=samples[index];
        p.rng.state=ray(); // independent streams for radial strata and replicas
        double volume=(hi-lo)*(hi*hi+lo*hi+lo*lo);
        p.weight=volume/(6.*tile*tile);
        p.initial=e*std::cbrt(lo*lo*lo+volume*p.rng.uniform());
        if (field.nativeN && field.pocketDistance(p.initial,f)<=0.) p.weight=0.;
        p.slug=field.inSlug(p.initial,f);
        auto particle=particles.get(index);
        particle.setField<GENERAL,POSITION>(p.initial);
      }
    }
  }
}

void run(const Path& dir,std::string mode,int tile,int reps,double stepUs,uint64_t seed,
         double requestedEnd,const Path& output) {
  Field field(dir);
  const bool pockets=mode=="backward-pockets" || mode=="pocket-advection";
  if (pockets) field.enablePockets();
  bool backward=mode=="backward" || pockets;
  if (!backward && mode!="forward" && mode!="nodiff") throw std::invalid_argument("Invalid trajectory direction");
  double end=requestedEnd==0. ? field.end:requestedEnd;
  if (end>field.end+1e-12 || end<=field.start || reps<1 || tile<1 || stepUs<=0.) throw std::invalid_argument("Invalid passage interval or sampling request");
  const double begin=backward ? end:field.start;
  field.select(field.indexAt(begin));
  const size_t count=size_t(tile)*tile*6*reps*nb;
  System particles(count);
  std::vector<Sample> samples(count);
  initialise(particles,samples,field,begin,tile,reps,seed);
  particles.defineDynamics<Dynamics>(field,samples,(mode=="nodiff" || mode=="pocket-advection") ? 0.:Dstar);
  auto& dynamics=static_cast<Dynamics&>(*particles.getDynamics());
  std::vector<double> stops{field.start,end};
  for (double t:field.times) if (t>field.start && t<end) stops.push_back(t);
  for (int i=1;i<9;++i) stops.push_back(field.start+(end-field.start)*i/8.);
  for (double t:{field.start+.125,field.start+.25}) if (t<end) stops.push_back(t);
  std::sort(stops.begin(),stops.end());
  stops.erase(std::unique(stops.begin(),stops.end(),[](double a,double b){return std::abs(a-b)<1e-11;}),stops.end());
  if (backward) std::reverse(stops.begin(),stops.end());
  for (size_t i=1;i<stops.size();++i) {
    double a=stops[i-1],b=stops[i];
    field.select(field.indexAt(.5*(a+b)));
    dynamics.first=a;
    dynamics.steps=std::max(1,int(std::ceil(std::abs(b-a)*timeUnit/(stepUs*1e-6)-1e-10)));
    double h=(b-a)/dynamics.steps;
    #pragma omp parallel for schedule(static)
    for (size_t block=0;block<(count+511)/512;++block)
      particles.process(block*512,std::min(count,(block+1)*512),h);
  }
  std::ofstream out(output,std::ios::binary);
  for (const auto& p:samples) {
    std::array<double,7> row{p.weight,p.initial[0],p.initial[1],p.initial[2],p.hit,double(p.source),double(p.slug)};
    out.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
  }
  if (!out) throw std::runtime_error("Incomplete native oxygen output");
  if (mode=="nodiff") {
    std::ofstream positions(output.parent_path()/"endpoints.bin",std::ios::binary);
    for (size_t i=0;i<count;++i) {
      auto p=particles.get(i);
      V x=p.getField<GENERAL,POSITION>();
      std::array<double,3> row{x[0],x[1],x[2]};
      positions.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    if (!positions) throw std::runtime_error("Incomplete uniform tracer output");
  }
}

void controls(int samples,double stepUs,uint64_t seed) {
  // Uniform initial deficit in a 1 µm film, absorbing gas and reflecting outer wall.
  int first=0,last=0; double sum=0.,sum2=0.;
  #pragma omp parallel for reduction(+:first,last,sum,sum2)
  for (int i=0;i<samples;++i) {
    Random rng{seed+uint64_t(i)}; rng.state=rng();
    std::normal_distribution<double> normal;
    const int n=std::ceil(100./stepUs); const double dt=1e-4/n,dd=2e-9*dt;
    double y=rng.uniform()*1e-6;
    for (int j=1;j<=2*n;++j) {
      double yn=y+std::sqrt(2*dd)*normal(rng);
      if (yn>1e-6) yn=2e-6-yn;
      if (touches(y,yn,dd,rng)) {first+=j<=n; ++last; break;}
      y=yn;
    }
    // Fourier mode in a translating periodic duct with reflecting transverse walls.
    const double T=.4,dr=.035,vel=.27,sd=std::sqrt(2*dr*T);
    V x{.42-vel*T+sd*normal(rng),-.30+sd*normal(rng),-.38+sd*normal(rng)};
    x=boundaries(x);
    double val=std::cos(M_PI*x[0]/2)*std::cos(M_PI*(x[1]+.5))*std::cos(2*M_PI*(x[2]+.5));
    sum+=val;sum2+=val*val;
  }
  std::cout<<std::setprecision(14)<<"CHECK "<<samples<<" "<<double(first)/samples<<" "<<double(last)/samples
           <<" "<<sum/samples<<" "<<std::sqrt((sum2/samples-std::pow(sum/samples,2))/samples)<<"\n";
}
}

int main(int argc,char** argv) {
  olb::initialize(&argc,&argv);
  try {
    if (argc==5 && std::string(argv[1])=="controls")
      passage::controls(std::stoi(argv[2]),std::stod(argv[3]),std::stoull(argv[4]));
    else if (argc==9)
      passage::run(argv[1],argv[2],std::stoi(argv[3]),std::stoi(argv[4]),std::stod(argv[5]),std::stoull(argv[6]),std::stod(argv[7]),argv[8]);
    else throw std::invalid_argument("Expected grid, direction, tile, replicas, step_us, seed, end_star and binary output");
  } catch (const std::exception& e) {std::cerr<<e.what()<<"\n";return 1;}
}

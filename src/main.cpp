#include "qkd/cellular.hpp"
#include "qkd/metrics.hpp"
#include <algorithm>
#include <cstdint>
#include <exception>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
// A small executable constructor: repeat arbitrary comma-separated primitive sequence.
int main(int argc,char** argv){
 try{
  int n=1280,T=2,var=113,sac=20,bic=20,buc=20,reps=10;double rate=.125;
  std::uint64_t seed=0x13198A2E03707344ULL;
  std::string sequence="lambda,theta,pi,theta", distances="";
  for(int i=1;i<argc;++i){std::string a=argv[i];
   if(i+1>=argc)throw std::runtime_error("Missing value for "+a);
   std::string v=argv[++i];
   if(a=="--n")n=std::stoi(v);else if(a=="--T")T=std::stoi(v);
   else if(a=="--variant")var=std::stoi(v);else if(a=="--rate")rate=std::stod(v);
   else if(a=="--seed")seed=std::stoull(v);else if(a=="--sequence")sequence=v;
   else if(a=="--distance-exponents")distances=v;
   else if(a=="--sac")sac=std::stoi(v);else if(a=="--bic")bic=std::stoi(v);
   else if(a=="--buc")buc=std::stoi(v);else if(a=="--reps")reps=std::stoi(v);
   else throw std::runtime_error("Unknown option "+a);
  }
  if(T<1||T>100)throw std::runtime_error("T must be 1..100");
  qkd::Cellular c({n,rate,var,seed});
  std::vector<qkd::Primitive> round;
  std::size_t i=0;
  while(i<sequence.size()){
   auto j=sequence.find(',',i);if(j==std::string::npos)j=sequence.size();
   auto op=sequence.substr(i,j-i);
   if(op=="lambda")round.push_back(qkd::Primitive::Lambda);
   else if(op=="pi")round.push_back(qkd::Primitive::Pi);
   else if(op=="theta")round.push_back(qkd::Primitive::Theta);
   else throw std::runtime_error("Bad primitive "+op+"; use lambda,pi,theta");
   i=j+1;
  }
  if(round.empty())throw std::runtime_error("Empty sequence");
  std::vector<qkd::Primitive> steps;
  for(int t=0;t<T;++t)steps.insert(steps.end(),round.begin(),round.end());
  std::vector<int> exps;
  if(!distances.empty()){
   std::size_t p=0;while(p<distances.size()){
    auto j=distances.find(',',p);if(j==std::string::npos)j=distances.size();
    exps.push_back(std::stoi(distances.substr(p,j-p)));p=j+1;
   }
  }
  // Adapter exposes any fixed recipe as a Processor for all shared diagnostic tests.
  class Recipe:public qkd::Processor {
   const qkd::Cellular& ca_;const std::vector<qkd::Primitive>& ops_;const std::vector<int>& exps_;
  public:
   Recipe(const qkd::Cellular& c,const std::vector<qkd::Primitive>& o,const std::vector<int>& e):ca_(c),ops_(o),exps_(e){}
   int input_bits()const override{return ca_.input_bits();}
   int output_bits()const override{return ca_.output_bits();}
   std::string name()const override{return "CA-custom-recipe";}
   qkd::Bits process(const qkd::Bits& input)const override{return ca_.process_recipe(input,ops_,exps_);}
  } recipe(c,steps,exps);
  int theta=std::count(steps.begin(),steps.end(),qkd::Primitive::Theta);
  std::cout<<"T="<<T<<" round="<<sequence<<" Theta_total="<<theta
           <<" sequential_ops="<<(steps.size()+1)<<" (including Gamma)\n";
  auto r=qkd::evaluate(recipe,{sac,bic,buc,reps,0xA5A5A5A512345678ULL});
  std::cout<<"SAC_like_percent="<<r.sac_percent<<", BIC_shift_rho="<<r.bic_mean_abs_rho
           <<", BUC_chi2_df="<<r.buc_chi2_per_df<<", median_ms="<<r.median_ms<<"\n";
 }catch(const std::exception& e){std::cerr<<"error: "<<e.what()<<'\n';return 1;}
}

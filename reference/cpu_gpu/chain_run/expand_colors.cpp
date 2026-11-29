// Enlarge the coloring batch of an existing fixture using fresh, deterministic
// representatives. The source fixture supplies the matched per-color M4 timing.
#define T20_STANDALONE
#include "six_chain.hpp"
#include <filesystem>
namespace fs=std::filesystem;
int main(int argc,char**argv){
  if(argc!=4)return 2;
  init_model();int draws=stoi(argv[3]);string line;
  while(getline(cin,line)){
    istringstream in(line);string key;in>>key;vector<Mask> pred;
    for(Mask x;in>>x;)pred.push_back(x);
    fs::path src=fs::path(argv[1])/key,dst=fs::path(argv[2])/key;
    if(!fs::exists(src/"meta"))continue;
    string kind;int small,all,narrow;double old,now,prep;
    ifstream meta(src/"meta");
    meta>>kind>>small>>all>>narrow>>old>>now>>prep;
    Parent p(pred);ChainPlan plan(p,6,5,p.ideals.size()>320?12000000:SIZE_MAX);
    if(plan.budget_exceeded)throw runtime_error("plan exceeded budget");
    SixChain fast(plan);mt19937_64 rng(74643019);
    for(size_t i=p.colors.size();i>1;--i)swap(p.colors[i-1],p.colors[rng()%i]);
    int k=min(draws,(int)p.colors.size());fs::create_directories(dst);
    for(auto &file:fs::directory_iterator(src)){
      auto n=file.path().filename().string();
      if(n.empty()||n[0]=='.'||n=="colors.bin"||n=="expected.bin"||n=="meta")continue;
      // Source and expanded fixture share the compatible compiled graph.
      fs::create_hard_link(file.path(),dst/file.path().filename());
    }
    // Different C++ standard libraries may enumerate unordered stage groups
    // in different orders. Only the reference answer crosses that boundary.
    ofstream c(dst/"colors.bin",ios::binary),e(dst/"expected.bin",ios::binary);
    for(int j=0;j<k;++j){
      auto color=p.colors[j];unsigned v[3]={color.A,color.B,color.D};
      c.write((char*)v,sizeof(v));Count a=fast.evaluate(color);
      uint64_t w[2]={uint64_t(a),uint64_t(a>>64)};e.write((char*)w,sizeof(w));
    }
    ofstream f(dst/"meta");f.precision(12);
    f<<kind<<" "<<k<<" "<<all<<" "<<narrow<<" "<<old*k/small<<" "<<now*k/small<<" "<<prep<<"\n";
  }
}

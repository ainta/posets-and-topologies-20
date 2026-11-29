#include "summed_stream.hpp"
#include "six_chain.hpp"
std::string s128(Count x){std::string s;do{s+=char('0'+x%10);x/=10;}while(x);reverse(s.begin(),s.end());return s;}
int main(int argc,char**argv){init_model();string line;int mode=argc>1?stoi(argv[1]):0;
while(getline(cin,line)){istringstream in(line);string name;int h,lim;in>>name>>h>>lim;vector<Mask> pr;for(Mask x;in>>x;)pr.push_back(x);
auto st=chrono::steady_clock::now();Parent p(pr,false);SummedStream plan(p,h,lim);double prep=chrono::duration<double>(chrono::steady_clock::now()-st).count();st=chrono::steady_clock::now();Count z=plan.evaluate();double fast=chrono::duration<double>(chrono::steady_clock::now()-st).count();cout<<name<<" "<<p.ideals.size()<<" "<<prep<<" "<<fast<<" "<<s128(z)<<flush;
if(mode){Count expected=0;double slow=0;uint64_t c=0;if(mode==1){Parent q(pr);ChainPlan orig(q,h,lim,12000000);SixChain old(orig);st=chrono::steady_clock::now();for(auto col:q.colors)expected+=old.evaluate(col)*col.weight;slow=chrono::duration<double>(chrono::steady_clock::now()-st).count();c=q.colors.size();}else if(mode==2){ChainPlan orig(p,h,lim,12000000);if(orig.budget_exceeded){cout<<" skipped\n";continue;}st=chrono::steady_clock::now();expected=sum_chain(orig);slow=chrono::duration<double>(chrono::steady_clock::now()-st).count();}else{st=chrono::steady_clock::now();expected=plan.evaluate(false);slow=chrono::duration<double>(chrono::steady_clock::now()-st).count();}cout<<" "<<c<<" "<<slow<<" "<<(expected==z?"PASS":"FAIL")<<flush;if(expected!=z)return 1;}cout<<"\n"<<flush;
}}

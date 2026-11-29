#include "summed_chain.hpp"
#include "six_chain.hpp"
#include <sys/resource.h>
std::string s128(Count x){std::string s;do{s+=char('0'+x%10);x/=10;}while(x);reverse(s.begin(),s.end());return s;}
int main(int argc,char**argv){init_model();string line;int mode=argc>1?stoi(argv[1]):0;
while(getline(cin,line)){istringstream in(line);string name;int h,lim;in>>name>>h>>lim;vector<Mask> pr;for(Mask x;in>>x;)pr.push_back(x);
auto st=chrono::steady_clock::now();Parent p(pr,false);ChainPlan plan(p,h,lim,12000000);double prep=chrono::duration<double>(chrono::steady_clock::now()-st).count();if(plan.budget_exceeded){cout<<name<<" skipped\n"<<flush;continue;}uint64_t visits=0;st=chrono::steady_clock::now();Count z=sum_chain(plan,&visits);double fast=chrono::duration<double>(chrono::steady_clock::now()-st).count();cout<<name<<" "<<p.ideals.size()<<" "<<prep<<" "<<fast<<" "<<visits<<" "<<s128(z)<<flush;
if(mode){Parent q(pr);ChainPlan orig(q,h,lim,12000000);SixChain old(orig);st=chrono::steady_clock::now();Count expected=0;for(auto c:q.colors)expected+=old.evaluate(c)*c.weight;double slow=chrono::duration<double>(chrono::steady_clock::now()-st).count();cout<<" "<<q.colors.size()<<" "<<slow<<" "<<(expected==z?"PASS":"FAIL")<<flush;if(expected!=z)return 1;}cout<<"\n"<<flush;
}}

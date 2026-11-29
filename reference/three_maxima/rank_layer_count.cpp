// Exact labeled poset counts by largest longest-chain rank layer.
// g++ -O3 -march=native -std=c++17 rank_layer_count.cpp -o rank_layer_count
// Usage: ./rank_layer_count n min_largest_layer [max_largest_layer]
// n<=20, n-min_largest_layer<=15. Practical only for small parents.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <boost/multiprecision/cpp_int.hpp>
using namespace std;
using U=uint32_t; using I=__int128_t; using Big=boost::multiprecision::uint256_t;
uint64_t C[21][21],fac[21];
I pw(I a,int k){I z=1;while(k){if(k&1)z*=a;k>>=1;if(k)a*=a;}return z;}
Big big(I x){assert(x>=0);__uint128_t t=x;return (Big(uint64_t(t>>64))<<64)+uint64_t(t);}
struct Counter{
 int n,w,m; array<U,20> pred{},layers{}; array<int,20> sizes{};
 vector<uint32_t>d,common; vector<uint8_t> isideal;
 Big total=0,weighted_parents=0; uint64_t reps=0; int first_size=0; vector<U> ideals;
 Counter(int n_,int w_):n(n_),w(w_),m(n-w),d(1u<<m),common(1u<<m),isideal(1u<<m){ideals.reserve(1u<<m);}
 I restore(int h){
  U full=(1u<<m)-1; ideals.clear();ideals.push_back(0);array<U,20> succ{};
  for(int i=0;i<m;++i){U b=1u<<i,p=pred[i]^b;for(U x=p;x;x&=x-1)succ[__builtin_ctz(x)]|=b;
   size_t sz=ideals.size();for(size_t z=0;z<sz;++z)if(!(p&~ideals[z]))ideals.push_back(ideals[z]|b);}
  for(U x:ideals)d[x]=1;
  for(int i=0;i<m;++i){U b=1u<<i;for(U x:ideals)if((x&b)&&!(x&succ[i]))d[x]+=d[x^b];}
  common[0]=full;for(auto it=ideals.rbegin();it!=ideals.rend();++it){U u=full^*it;if(u){int i=__builtin_ctz(u);common[u]=common[u&(u-1)]&(pred[i]^(1u<<i));}}
  I sum=0;U lower=0;
  for(int j=0;j<=h;++j){
   bool valid=true;for(int i=0;i<h;++i)if(sizes[i]>w||(i<j&&sizes[i]==w)){valid=false;break;}
   if(valid){U prev=j?layers[j-1]:0,next=j<h?layers[j]:0;int s=j<h?sizes[j]:0,shift=__builtin_popcount(lower);U upper=full^lower;
    vector<uint32_t> f(1u<<s,0);
    for(U J:ideals)if((J&lower)==lower){U u=full^J;U b=lower&common[u];uint32_t ways=d[b]-(j?d[b&~prev]:0);f[(u&next)>>shift]+=ways;}
    for(int i=0;i<s;++i)for(U mask=0;mask<(1u<<s);++mask)if(mask&(1u<<i))f[mask]+=f[mask^(1u<<i)];
    I t=0;for(U mask=0;mask<(1u<<s);++mask){I a=pw(f[mask],w);if((s-__builtin_popcount(mask))&1)t-=a;else t+=a;}assert(t>=0);sum+=t;
   }if(j<h)lower|=layers[j];
  }return sum;
 }
 void emit(int h,uint64_t weight){++reps;weighted_parents+=weight;total+=big(restore(h))*weight;}
 // Add one rank layer of maximal elements. Sort their predecessor ideals;
 // multiply by the multinomial number of labeled realizations.
 void choose_layer(int t,int h,int s,const vector<U>& options,int k,int start,int run,uint64_t denom,uint64_t weight){
  if(k==s){denom*=fac[run];sizes[h]=s;layers[h]=((1u<<s)-1)<<t;uint64_t factor=C[m-t][s]*fac[s]/denom;generate(t+s,h+1,weight*factor);return;}
  for(int i=start;i<(int)options.size();++i){pred[t+k]=options[i]|(1u<<(t+k));if(k&&i==start)choose_layer(t,h,s,options,k+1,i,run+1,denom,weight);else choose_layer(t,h,s,options,k+1,i,1,denom*fac[run],weight);}
 }
 void generate(int t,int h,uint64_t weight){
  if(t==m){emit(h,weight);return;}vector<U> options;
  if(t==0)options.push_back(0);else{U full=(1u<<t)-1,last=layers[h-1];for(U a=1;a<=full;++a){if(!(a&last))continue;bool ok=true;for(U b=a;b;b&=b-1){int i=__builtin_ctz(b);if(pred[i]&~a){ok=false;break;}}if(ok)options.push_back(a);}}
  for(int s=1;s<=min(w,m-t);++s)if(t||!first_size||s==first_size)choose_layer(t,h,s,options,0,0,0,1,weight);
 }
 Big run(){generate(0,0,1);return total*C[n][w];}
};
int main(int argc,char**argv){if(argc<3){cerr<<"usage: n min_w [max_w] [first_parent_layer_size]\n";return 1;}int n=atoi(argv[1]),lo=atoi(argv[2]),hi=argc>3?atoi(argv[3]):n;if(n<1||n>20||lo<1||hi>n||lo>hi||n-lo>15)return 2;
 fac[0]=1;for(int i=1;i<=20;++i)fac[i]=fac[i-1]*i;for(int i=0;i<=20;++i){C[i][0]=C[i][i]=1;for(int j=1;j<i;++j)C[i][j]=C[i-1][j-1]+C[i-1][j];}
 Big total=0;for(int w=hi;w>=lo;--w){auto t=chrono::steady_clock::now();Counter c(n,w);if(argc>4)c.first_size=atoi(argv[4]);Big a=c.run();total+=a;cerr<<"n="<<n<<" w="<<w<<" parent_reps="<<c.reps<<" labeled_parents="<<c.weighted_parents<<" seconds="<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<"\n";cout<<w<<","<<a<<"\n"<<flush;}cout<<"total,"<<total<<"\n";
}

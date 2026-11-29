// Count F(n) by largest rank layer w, where F(n) counts posets colored by
// nonempty subsets of {1,2,3}, antitone along order. Exact CPU implementation.
// Build: g++ -O3 -march=native -std=c++17 three_maxima_layer.cpp -o three_maxima_layer
// Run: ./three_maxima_layer n min_w [max_w] [first_parent_layer_size]
// Benchmark: ./three_maxima_layer bench m w samples seed
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <functional>
#include <immintrin.h>
#include <random>
#include <string>
#include <vector>
#include <boost/multiprecision/cpp_int.hpp>
using namespace std;
using U=uint32_t; using I=__int128_t; using Big=boost::multiprecision::uint256_t;
uint64_t C[21][21],fac[21];
inline int pc(U x){return __builtin_popcount(x);}
inline I pw(I a,int k){I z=1;while(k){if(k&1)z*=a;k>>=1;if(k)a*=a;}return z;}
Big big(I x){assert(x>=0);__uint128_t t=x;return (Big(uint64_t(t>>64))<<64)+uint64_t(t);}
// All permutations of the three colors, represented as a group of six.
struct Pattern {U I[3],bad,eq;uint64_t mult;};
array<array<vector<Pattern>,8>,14> pattern_cache;
array<array<bool,8>,14> pattern_ready{};
array<array<int,8>,6> perm_color;
void init_color_perms(){array<int,3>a{0,1,2};int j=0;do{for(int S=0;S<8;++S){int T=0;for(int i=0;i<3;++i)if(S>>i&1)T|=1<<a[i];perm_color[j][S]=T;}++j;}while(next_permutation(a.begin(),a.end()));}
const vector<Pattern>& patterns(int t,int allow){auto&v=pattern_cache[t][allow];if(pattern_ready[t][allow])return v;pattern_ready[t][allow]=true;
 array<int,8> cnt{};vector<int>opts;for(int S=1;S<8;++S)if(!(S&~allow))opts.push_back(S);
 auto dfs=[&](auto&&self,int k,int start,U A,U B,U D)->void{
  if(k==t){uint64_t code=0,den=1;for(int S=1;S<8;++S){code|=uint64_t(cnt[S])<<(4*(S-1));den*=fac[cnt[S]];}U bad=0,eq=0;for(int j=0;j<6;++j){uint64_t x=0;for(int S=1;S<8;++S)x|=uint64_t(cnt[S])<<(4*(perm_color[j][S]-1));if(x<code)bad|=1u<<j;if(x==code)eq|=1u<<j;}v.push_back({{A,B,D},bad,eq,fac[t]/den});return;}
  for(int i=start;i<(int)opts.size();++i){int S=opts[i];U b=1u<<k;++cnt[S];self(self,k+1,i,A|((S&1)?b:0),B|((S&2)?b:0),D|((S&4)?b:0));--cnt[S];}
 };dfs(dfs,0,0,0,0,0);return v;}
struct Coloring{U A,B,D;uint64_t weight;};
inline U deposit(U x,U mask){
#ifdef __BMI2__
 return _pdep_u32(x,mask);
#else
 U y=0;for(U b=1;mask;mask&=mask-1,b<<=1)if(x&b)y|=mask&-mask;return y;
#endif
}
struct Counter{
 int n,w,m,first_size=0;array<U,20>pred{},layers{};array<int,20>sizes{};
 vector<U>ideals,down,up,dk,forced;vector<uint32_t>f;vector<Coloring> colors;
 Big total=0,weighted_parents=0;uint64_t reps=0,triples=0,ideal_sum=0;
 Counter(int n_,int w_):n(n_),w(w_),m(n-w),down(1u<<m),up(1u<<m),dk(1u<<m),forced(1u<<m),f(1u<<m){ideals.reserve(1u<<m);}
 // Generate colored parent representatives modulo independent twin permutations
 // and the global S3 action. Weight each representative by its orbit size.
 void make_colorings(){
  array<U,20> succ{},cl{},pr{};int nc=0;U used=0;
  for(int i=0;i<m;++i)for(U x=pred[i]^(1u<<i);x;x&=x-1)succ[__builtin_ctz(x)]|=1u<<i;
  for(int i=0;i<m;++i)if(!(used&(1u<<i))){U p=pred[i]^(1u<<i),s=succ[i],mask=1u<<i;for(int j=i+1;j<m;++j)if(!(used&(1u<<j))&&(pred[j]^(1u<<j))==p&&succ[j]==s)mask|=1u<<j;cl[nc]=mask;pr[nc]=p;++nc;used|=mask;}
  colors.clear();
  auto dfs=[&](auto&&self,int i,U A,U B,U D,U group,uint64_t weight)->void{
   if(i==nc){colors.push_back({A,B,D,weight});return;}
   U p=pr[i],mask=cl[i];int allow=(!(p&~A)?1:0)|(!(p&~B)?2:0)|(!(p&~D)?4:0);if(!allow)return;
   for(const auto &q:patterns(pc(mask),allow)){if(group&q.bad)continue;U g=group&q.eq;uint64_t mult=q.mult*pc(group)/pc(g);self(self,i+1,A|deposit(q.I[0],mask),B|deposit(q.I[1],mask),D|deposit(q.I[2],mask),g,weight*mult);}
  };dfs(dfs,0,0,0,0,63,1);
 }
 I restore(int h){
  U full=(1u<<m)-1;ideals.clear();ideals.push_back(0);
  for(int i=0;i<m;++i){U b=1u<<i,p=pred[i]^b;size_t sz=ideals.size();for(size_t z=0;z<sz;++z)if(!(p&~ideals[z]))ideals.push_back(ideals[z]|b);}
  ideal_sum+=ideals.size();make_colorings();I ans=0;U lower=0;
  for(int j=0;j<=h;++j){
   bool valid=true;for(int i=0;i<h;++i)if(sizes[i]>w||(i<j&&sizes[i]==w)){valid=false;break;}
   if(valid){
    U upper=full^lower,prev=j?layers[j-1]:0,next=j<h?layers[j]:0;
    // Admissible attachment mask z=D union (upper\U) is an ideal of K.
    // K restricts to Q on each side; y <_K x iff x in lower, y in upper,
    // and x is NOT below y in Q. This extra relation encodes transitivity.
    array<U,20>kp{},ks{};
    for(int i=0;i<m;++i){U b=1u<<i;if(b&lower){kp[i]=pred[i]&lower;for(U u=upper;u;u&=u-1){int y=__builtin_ctz(u);if(!(pred[y]&b))kp[i]|=1u<<y;}}else kp[i]=pred[i]&upper;}
    for(int i=0;i<m;++i)for(U x=kp[i];x;x&=x-1)ks[__builtin_ctz(x)]|=1u<<i;
    down[0]=up[0]=0;dk[0]=1;
    for(U x=1;x<=full;++x){int i=__builtin_ctz(x);U y=x&(x-1);down[x]=down[y]|kp[i];up[x]=up[y]|ks[i];U side=(x&lower)?x&lower:x;int k=31-__builtin_clz(side);dk[x]=dk[x^(1u<<k)]+dk[x&~kp[k]];}
    U uprev=up[prev];int s=pc(next),shift=pc(lower),N=1u<<s;
    for(int t=0;t<N;++t)forced[t]=down[U(t)<<shift];
    // The seven possible colors are nonempty subsets S of the 3 maxima.
    // For each old ideal triple, sum admissible attachment types for each S.
    for(auto coloring:colors){U A=coloring.A,B=coloring.B,D=coloring.D;++triples;
      U ds[8]={0,0,0,0,0,0,0,0},us[8]={0,0,0,0,0,0,0,0};
      // ds[S] = forced-in closure from excluded maxima; us[S] =
      // forced-out closure from included maxima. Coverage adds forced[t].
      ds[1]=down[upper&(B|D)];us[1]=up[lower&~A];
      ds[2]=down[upper&(A|D)];us[2]=up[lower&~B];
      ds[4]=down[upper&(A|B)];us[4]=up[lower&~D];
      ds[3]=down[upper&D];us[3]=us[1]|us[2];
      ds[5]=down[upper&B];us[5]=us[1]|us[4];
      ds[6]=down[upper&A];us[6]=us[2]|us[4];
      ds[7]=0;us[7]=us[1]|us[2]|us[4];
      I v=0;
      for(int t=0;t<N;++t){uint32_t z=0;U req=forced[t];
       for(int S=1;S<=7;++S){U in=ds[S]|req,out=us[S];if(in&out)continue;U rem=full^(in|out);z+=dk[rem];if(prev&&!(in&uprev))z-=dk[rem&~uprev];}
       I u=pw(z,w);if(pc(t)&1)v-=u;else v+=u;
      }
      assert(v>=0);ans+=v*coloring.weight;
    }
   }if(j<h)lower|=layers[j];
  }return ans;
 }
 void emit(int h,uint64_t weight){++reps;weighted_parents+=weight;total+=big(restore(h))*weight;}
 void choose_layer(int t,int h,int s,const vector<U>&options,int k,int start,int run,uint64_t denom,uint64_t weight){
  if(k==s){denom*=fac[run];sizes[h]=s;layers[h]=((1u<<s)-1)<<t;uint64_t factor=C[m-t][s]*fac[s]/denom;generate(t+s,h+1,weight*factor);return;}
  for(int i=start;i<(int)options.size();++i){pred[t+k]=options[i]|(1u<<(t+k));if(k&&i==start)choose_layer(t,h,s,options,k+1,i,run+1,denom,weight);else choose_layer(t,h,s,options,k+1,i,1,denom*fac[run],weight);}
 }
 void generate(int t,int h,uint64_t weight){
  if(t==m){emit(h,weight);return;}vector<U>options;
  if(t==0)options.push_back(0);else{U full=(1u<<t)-1,last=layers[h-1];for(U a=1;a<=full;++a){if(!(a&last))continue;bool ok=true;for(U b=a;b;b&=b-1){int i=__builtin_ctz(b);if(pred[i]&~a){ok=false;break;}}if(ok)options.push_back(a);}}
  for(int s=1;s<=min(w,m-t);++s)if(t||!first_size||s==first_size)choose_layer(t,h,s,options,0,0,0,1,weight);
 }
 Big run(){generate(0,0,1);return total*C[n][w];}
};
int main(int argc,char**argv){init_color_perms();
 fac[0]=1;for(int i=1;i<=20;++i)fac[i]=fac[i-1]*i;for(int i=0;i<=20;++i){C[i][0]=C[i][i]=1;for(int j=1;j<i;++j)C[i][j]=C[i-1][j-1]+C[i-1][j];}
 if(argc>=2&&string(argv[1])=="bench"){
  if(argc!=6)return 1;int m=atoi(argv[2]),w=atoi(argv[3]),N=atoi(argv[4]);mt19937 rng(atoi(argv[5]));Counter c(m+w,w);auto t=chrono::steady_clock::now();
  // Synthetic rank-layer posets. Layer sizes drawn 1..min(w,5); select
  // random edges from earlier vertices and force a predecessor in last layer.
  for(int z=0;z<N;++z){int k=0,h=0;while(k<m){int s=min(m-k,1+int(rng()%min(w,5)));U mask=((1u<<s)-1)<<k;c.sizes[h]=s;c.layers[h]=mask;for(int i=k;i<k+s;++i){U pre=0;for(int j=0;j<k;++j)if(rng()&1)pre|=c.pred[j];if(h&&!(pre&c.layers[h-1])){U last=c.layers[h-1];int v=__builtin_ctz(last)+rng()%pc(last);pre|=c.pred[v];}c.pred[i]=pre|(1u<<i);}k+=s;++h;}c.emit(h,1);}
  cout<<"parents="<<N<<" mean_ideals="<<double(c.ideal_sum)/N<<" triples="<<c.triples<<" seconds="<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<" checksum="<<c.total<<"\n";return 0;
 }
 if(argc<3)return 1;int n=atoi(argv[1]),lo=atoi(argv[2]),hi=argc>3?atoi(argv[3]):n;if(n<1||n>17||lo<1||hi>n||lo>hi||n-lo>13)return 2;
 Big total=0;for(int w=hi;w>=lo;--w){auto t=chrono::steady_clock::now();Counter c(n,w);if(argc>4)c.first_size=atoi(argv[4]);Big a=c.run();total+=a;cerr<<"n="<<n<<" w="<<w<<" reps="<<c.reps<<" labeled_parents="<<c.weighted_parents<<" triples="<<c.triples<<" seconds="<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<"\n";cout<<w<<","<<a<<"\n"<<flush;}cout<<"total,"<<total<<"\n";
}

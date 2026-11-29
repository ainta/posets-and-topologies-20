#define T20_STANDALONE
#include "../chain_run/model.hpp"
#include "../chain_run/pack.hpp"
#include "../chain_run/dispatch.hpp"
#include <sstream>
#include <iomanip>
using namespace std;
using Clock=std::chrono::steady_clock;
static double seconds(Clock::time_point start){return chrono::duration<double>(Clock::now()-start).count();}
using namespace split_rank;
static volatile uint64_t sink=0;
static array<int,5> unrank(int n,int k,uint64_t rank) {
    array<int,5> a{};int first=0;
    for(int pos=0;pos<k;pos++){
        int lo=first,hi=n,remaining=k-pos;
        uint64_t total=choose_count(n-first,remaining);
        auto offset=[&](int x){return total-choose_count(n-x,remaining);};
        while(lo+1<hi){int mid=(lo+hi)/2;if(offset(mid)<=rank)lo=mid;else hi=mid;}
        rank-=offset(lo);a[pos]=first=lo;
    }
    return a;
}
static double timed_moment(const vector<Mask>& types,const vector<uint32_t>& table,int d,int p,
                           uint32_t removed,Mask cover,mt19937_64&rng,int samples) {
    if(d<2){All all;auto before=Clock::now();sink+=uint64_t(run_moment(types,table,d,p,removed,cover,all));return seconds(before);}
    if(types.empty())return 0;
    auto before=Clock::now();
    Prefix h(types,table,p,removed!=0);std::vector<uint32_t> scratch(h.unions.size());
    const int n=types.size(),k=d-2;
    const uint64_t count=choose_count(n,k);
    const int measured=int(std::min<uint64_t>(count,samples));
    double sum=seconds(before);
    for(int segment=0;segment<measured;segment++){
        uint64_t lo=(count*segment)/measured,hi=(count*(segment+1))/measured;
        auto rank=std::uniform_int_distribution<uint64_t>(lo,hi-1)(rng);
        auto fixed=unrank(n,k,rank);
        before=Clock::now();
        sink+=uint64_t(h.pair_sum(fixed,k,d,0,cover,removed,scratch));
        sum+=seconds(before)*(hi-lo);
    }
    return sum;
}
static double forecast(const Packed&z,mt19937_64&rng,int samples){
    auto before=Clock::now();
    auto method=upper_method(z);
    if(method!=UpperMethod::moment){sink+=uint64_t(method==UpperMethod::subset?table_upper(z):small_upper(z));return seconds(before);}
    bool left=work_estimate(z,true)<=work_estimate(z,false);
    const auto&ch0=left?z.l:z.r;const auto&q=left?z.r:z.l;
    int d=left?z.a:z.b,p=left?z.b:z.a;
    vector<uint32_t> f(z.full+1),adj(z.full+1);vector<Mask>ch;
    for(auto x:q)++f[left?x:z.full^x];zeta(f);
    double total=seconds(before);
    if(z.adjacent&&!left){
        for(Mask v=z.nright;;v=(v-1)&z.nright){
            before=Clock::now();ch.clear();for(auto x:ch0)if((x&v)==v)ch.push_back(z.full^x);total+=seconds(before);
            for(int t=0;t<=d;t++)total+=timed_moment(ch,f,t,p,0,0,rng,samples);
            if(!v)break;
        }
    }else{
        before=Clock::now();for(auto x:ch0)ch.push_back(left?x:z.full^x);total+=seconds(before);
        Mask ie=left?z.nright:z.nleft,cover=left?z.nleft:z.nright;
        for(Mask v=ie;;v=(v-1)&ie){
            before=Clock::now();if(v)for(Mask x=0;x<=z.full;x++)adj[x]=f[x|v];total+=seconds(before);
            const auto& ft=v?adj:f;
            if(ft[0])total+=timed_moment(ch,ft,d,p,z.adjacent?ft[0]:0,cover,rng,samples);
            if(!v)break;
        }
    }
    return total;
}
int main(int argc,char**argv) {
    if(argc!=5)return 2;
    init_model();mt19937_64 rng(stoull(argv[1]));
    int nc=stoi(argv[2]),np=stoi(argv[3]),validate=stoi(argv[4]);string line;int checked=0;
    while(getline(cin,line)){
        istringstream in(line);int id,a,b,j,k;in>>id>>a>>b>>j>>k;vector<Mask> pr;for(Mask v;in>>v;)pr.push_back(v);
        auto before=Clock::now();Parent par(pr);GapPool low(par,j),high(par,k);double setup=seconds(before), sum=0;
        int draws=min(nc,int(par.colors.size()));
        // Uniform sampling without replacement. Per-parent elapsed excludes calibration.
        for(int i=0;i<draws;i++){int z=uniform_int_distribution<int>(i,par.colors.size()-1)(rng);swap(par.colors[i],par.colors[z]);
            before=Clock::now();auto job=pack(par,low,high,a,b,par.colors[i],j==k);double prep=seconds(before);
            double predicted=forecast(job,rng,np);sum+=prep+predicted;
            if(validate && i==0 && predicted<.05 && checked<400 && id%2==0){
                bool left=work_estimate(job,true)<=work_estimate(job,false);
                before=Clock::now();auto answer=exact(job,left);double wall=seconds(before);
                if(job.b<=2 && small_upper(job)!=answer)throw runtime_error("small upper mismatch");
                if(answer>>124)throw runtime_error("count bound");
                cerr<<id<<' '<<predicted<<' '<<wall<<'\n';checked++;
            }
        }
        cout<<id<<' '<<par.colors.size()<<' '<<setprecision(12)<<(setup+sum/draws*par.colors.size())<<' '<<setup<<endl;
    }
    return 0;
}

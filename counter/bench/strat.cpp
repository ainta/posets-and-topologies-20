#define main original_timing_main
#include "time.cpp"
#undef main
#include <boost/multiprecision/cpp_int.hpp>
// Bucket every coloring by estimated work. Take a uniform sample within
// each bucket and apply its exact population as the expansion weight.
int main(int argc,char**argv){
    if(argc!=4)return 2;
    init_model();mt19937_64 rng(stoull(argv[1]));int per=stoi(argv[2]),prefixes=stoi(argv[3]);
    string line;
    while(getline(cin,line)){
        istringstream in(line);int id,a,b,j,k,full;in>>id>>a>>b>>j>>k>>full;vector<Mask> pred;for(Mask v;in>>v;)pred.push_back(v);
        auto before=Clock::now();Parent par(pred);GapPool lo(par,j),hi(par,k);double total=seconds(before);
        int draws=0,sub=0;
        if(full){
            before=Clock::now();boost::multiprecision::cpp_int check=0;
            for(const Coloring& c:par.colors){
                auto z=pack(par,lo,hi,a,b,c,j==k);
                // Consume every result; the per-parent projection includes full packing and summing.
                auto v=solve(z);check+=boost::multiprecision::cpp_int(v)*c.weight;
            }
            sink+=check.convert_to<uint64_t>();total+=seconds(before);draws=par.colors.size();
        }else{
            std::array<std::vector<int>,64> bucket;
            for(size_t i=0;i<par.colors.size();++i){
                auto z=pack(par,lo,hi,a,b,par.colors[i],j==k);
                auto method=upper_method(z);
                double cost=method==UpperMethod::moment?
                    min(work_estimate(z,true),work_estimate(z,false))+.25*z.full:
                    choose_count(z.r.size(),b)*(1u<<__builtin_popcount(z.nleft))+(z.l.size()+z.r.size())*5;
                int bin=std::min(63,int(std::log2(1+cost)));
                bucket[bin].push_back(i);
            }
            for(auto& indices:bucket) if(!indices.empty()){
                ++sub;int n=std::min(per,int(indices.size()));double elapsed=0;
                for(int i=0;i<n;i++){
                    int idx=uniform_int_distribution<int>(i,indices.size()-1)(rng);swap(indices[i],indices[idx]);
                    before=Clock::now();auto job=pack(par,lo,hi,a,b,par.colors[indices[i]],j==k);elapsed+=seconds(before);
                    elapsed+=forecast(job,rng,prefixes);
                }
                draws+=n;total+=elapsed/n*indices.size();
            }
        }
        cout<<id<<' '<<par.colors.size()<<' '<<draws<<' '<<sub<<' '<<setprecision(12)<<total<<endl;
    }
}

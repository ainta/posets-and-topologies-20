#define T20_STANDALONE
#include "../chain_run/model.hpp"
#include "../chain_run/pack.hpp"
#include "../chain_run/dispatch.hpp"
#include <sstream>
#include <iostream>
int main(int argc,char**argv) {
    if(argc!=3)return 2;
    init_model();std::mt19937_64 rng(695700);
    int reps=std::stoi(argv[1]),nc=std::stoi(argv[2]);
    std::vector<split_rank::Packed> jobs;std::string line;
    while(std::getline(std::cin,line)){
        std::istringstream in(line);int id,a,b,j,k;in>>id>>a>>b>>j>>k;std::vector<Mask> pred;for(Mask x;in>>x;)pred.push_back(x);
        Parent p(pred);GapPool low(p,j),high(p,k);
        for(int t=0;t<nc;++t)jobs.push_back(pack(p,low,high,a,b,p.colors[rng()%p.colors.size()],j==k));
    }
    auto start=std::chrono::steady_clock::now();uint64_t checksum=0;
    for(int rep=0;rep<reps;++rep)for(const auto& job:jobs)checksum+=uint64_t(split_rank::solve(job));
    std::cout<<checksum<<' '<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<'\n';
}

#include "../chain_run/dispatch.hpp"
#include <random>
#include <iostream>
int main() {
    using namespace split_rank;
    std::mt19937 rng(912331);
    for(int t=0;t<1200;++t){
        const int m=7+rng()%5,b=1+rng()%3,a=1+rng()%std::min(5,17-m-b);
        const Mask full=(1u<<(m+3))-1;
        bool adjacent=t%2;
        Packed z{{},{},adjacent?0u:Mask(rng()%32),Mask(rng()%64),full,a,b,adjacent};
        for(int i=rng()%25;i>0;--i)z.l.push_back(rng()&full);
        for(int i=rng()%23;i>0;--i)z.r.push_back(rng()&full);
        if(!z.r.empty() && t%3==0)z.r.push_back(z.r.front());
        if(!z.l.empty() && t%5==0)z.l.push_back(z.l.back());
        auto answer=exact(z,false);
        if(table_upper(z)!=answer || (b<=2 && small_upper(z)!=answer) || solve(z)!=answer || (answer>>124))
            return 1;
    }
    std::cout<<"1200 numeric target-dimension jobs agree with the complete generic transfer.\n";
}

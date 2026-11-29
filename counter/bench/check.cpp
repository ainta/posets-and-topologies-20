// Check both separated-layer orientations against the full profile count.
#include "../chain_run/model.hpp"
#include "../chain_run/pack.hpp"
#include "../chain_run/dispatch.hpp"
#include "../speedups/adjacent_native.cpp"
int main(int argc,char**argv){
    if(argc<5)return 2;
    init_model();
    int j=std::stoi(argv[1]),s=std::stoi(argv[2]);
    std::vector<int> shape;for(int i=3;i<argc;i++)shape.push_back(std::stoi(argv[i]));
    const int n=std::accumulate(shape.begin(),shape.end(),0),a=shape[j],b=shape[s],m=n-a-b;
    auto rem=shape;rem.erase(rem.begin()+s);rem.erase(rem.begin()+j);
    graph g[16];int words,size;boolean directed;
    Exact total=0;int jobs=0;bool near=s==j+1;
    while(readgg(stdin,g,0,&words,&size,&directed)){
        if(m!=size||!directed)return 3;
        vector<Mask> pred(m);vector<int> rank(m),widths;
        for(int i=0;i<m;i++){
            if(rank[i]==int(widths.size()))widths.push_back(0);
            ++widths[rank[i]];setword row=g[i*words];
            while(row){int k;TAKEBIT(k,row);pred[k]|=pred[i]|(1u<<i);rank[k]=std::max(rank[k],rank[i]+1);}
        }
        if(widths!=rem)continue;
        Parent p(pred);GapPool lo(p,j),hi(p,s-1);
        Exact sum=0;
        for(auto c:p.colors){
            auto z=pack(p,lo,hi,a,b,c,near);
            auto left=split_rank::exact(z,true),right=split_rank::exact(z,false);
            if(b<=3 && split_rank::table_upper(z)!=left) throw std::runtime_error("table upper mismatch");
            if(b<=2 && split_rank::small_upper(z)!=left)throw std::runtime_error("direct transfer mismatch");
            if(left!=right||(left>>124))throw std::runtime_error("orientations differ");
            if(near){
                vector<Mask> original_upper;
                for(Place q:lo.places_in_gap) {
                    Mask code=q.D|(q.J&~lo.lower);
                    for(auto opts=allowed(q,c,p.full);opts;opts&=opts-1)
                        original_upper.push_back(code|((7u^__builtin_ctz(opts))<<m));
                }
                char out[48];if(adjacent_count(z.l.data(),z.l.size(),original_upper.data(),original_upper.size(),m,z.nright,a,b,out,48)||Exact(out)!=left) throw std::runtime_error("adjacent mismatch");
            }
            sum+=Exact(left)*c.weight;
        }
        static DEFAULTOPTIONS_DIGRAPH(options);statsblk stats;int lab[16],ptn[16],orbits[16];
        densenauty(g,lab,ptn,orbits,&options,&stats,words,m,nullptr);
        uint64_t aut=llround(stats.grpsize1*std::pow(10.0,stats.grpsize2));
        total+=(fac[m]/aut)*sum;jobs++;
    }
    total*=fac[n]/fac[a]/fac[b]/fac[m];std::cout<<jobs<<" "<<total<<std::endl;
}

#include <chrono>
#include <limits>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <numeric>
#include <cstdlib>

static constexpr int P = 45;
static constexpr int T = 15;
using MatT = std::array<std::array<double,T>,T>;

struct RowResult {
    double D = 0, mean = 0, sd = 0, p975 = 0, ratio = 0;
    int exceed = 0;
    double seconds = 0;
};

static std::vector<double> elem_sym(const std::vector<double>& w, int kmax) {
    std::vector<double> e(kmax+1,0.0); e[0]=1.0;
    for(double x:w) for(int k=kmax;k>=1;--k) e[k] += x*e[k-1];
    return e;
}

static MatT expected_cross(const std::array<double,P>& w_in, const std::vector<int>& nk, int kmax) {
    // Conditional fixed-k pair expectations. Scaling all weights does not change the law.
    double mx=*std::max_element(w_in.begin(),w_in.end());
    std::array<double,P> w{};
    for(int i=0;i<P;++i) w[i]=w_in[i]/mx;
    std::vector<double> e(kmax+1,0.0); e[0]=1.0;
    for(int i=0;i<P;++i) for(int k=kmax;k>=1;--k) e[k]+=w[i]*e[k-1];
    MatT E{};
    for(int i=0;i<P;++i) {
        std::vector<double> f(kmax+1,0.0); f[0]=1.0;
        for(int k=1;k<=kmax;++k) f[k]=e[k]-w[i]*f[k-1]; // e excluding i
        for(int j=i+1;j<P;++j) {
            std::vector<double> g(kmax+1,0.0); g[0]=1.0;
            for(int k=1;k<=kmax-2;++k) g[k]=f[k]-w[j]*g[k-1]; // e excluding i,j
            int a=i/3,b=j/3;
            if(a==b) continue;
            double val=0.0;
            for(int k=2;k<=kmax;++k) if(e[k]>0.0 && nk[k]>0)
                val += (double)nk[k] * w[i]*w[j]*g[k-2]/e[k];
            E[a][b]+=val; E[b][a]+=val;
        }
    }
    return E;
}

static double spread_D(const MatT& O, const MatT& E, double pseudo=0.5) {
    double sum=0.0, sum2=0.0; int n=0;
    for(int a=0;a<T;++a) for(int b=a+1;b<T;++b) {
        if(E[a][b]>0.0) {
            double x=std::log((O[a][b]+pseudo)/(E[a][b]+pseudo));
            sum+=x; sum2+=x*x; ++n;
        }
    }
    if(n<=2) return std::numeric_limits<double>::quiet_NaN();
    double mean=sum/n;
    return std::sqrt(std::max(0.0,sum2/n-mean*mean));
}

static std::array<double,P> fit_weights(const std::array<int,P>& counts, int N) {
    std::array<double,P> w{};
    for(int j=0;j<P;++j) {
        double q=std::max(1e-6,std::min(0.999,(double)counts[j]/N));
        w[j]=q/(1.0-q);
    }
    return w;
}

static void update_O_for_row(MatT& O, const std::array<int,T>& c) {
    for(int a=0;a<T;++a) if(c[a])
        for(int b=a+1;b<T;++b) if(c[b]) O[a][b]+=c[a]*c[b], O[b][a]=O[a][b];
}

static std::vector<int> draw_weighted_subset(std::mt19937_64& rng, const std::array<double,P>& w, int k, double maxw) {
    std::uniform_int_distribution<int> pick(0,P-1);
    std::uniform_real_distribution<double> unif(0.0,1.0);
    std::vector<int> s; s.reserve(k);
    std::array<unsigned char,P> used{};
    while(true) {
        s.clear(); used.fill(0);
        while((int)s.size()<k) {
            int j=pick(rng);
            if(!used[j]) { used[j]=1; s.push_back(j); }
        }
        double logacc=0.0;
        for(int j:s) logacc+=std::log(w[j]/maxw);
        if(std::log(std::max(unif(rng),1e-300))<=logacc) return s;
    }
}

static RowResult run_dataset(int N,double rate,int B,uint64_t data_seed,uint64_t null_seed) {
    auto t0=std::chrono::steady_clock::now();
    std::mt19937_64 rng(data_seed);
    std::bernoulli_distribution err(rate);
    std::vector<int> krows(N,0), nk(46,0);
    std::array<int,P> pos_counts{};
    MatT Oobs{};
    // Generate independent homogeneous read errors.
    for(int r=0;r<N;++r) {
        std::array<int,T> c{};
        int k=0;
        for(int j=0;j<P;++j) if(err(rng)) { ++k; ++pos_counts[j]; ++c[j/3]; }
        krows[r]=k; ++nk[k]; update_O_for_row(Oobs,c);
    }
    int kmax=0; for(int k=0;k<=P;++k) if(nk[k]) kmax=k;
    std::vector<int> nk_short(nk.begin(),nk.begin()+kmax+1);
    auto wobs=fit_weights(pos_counts,N);
    MatT Eobs=expected_cross(wobs,nk_short,kmax);
    double Dobs=spread_D(Oobs,Eobs);
    int n1=nk[1];
    double maxw=*std::max_element(wobs.begin(),wobs.end());
    double sumw=std::accumulate(wobs.begin(),wobs.end(),0.0);
    std::array<double,P> cdf{}; double cum=0;
    for(int j=0;j<P;++j){cum+=wobs[j]/sumw;cdf[j]=cum;}
    std::mt19937_64 nrng(null_seed);
    std::uniform_real_distribution<double> unif(0.0,1.0);
    std::vector<double> vals; vals.reserve(B);
    for(int b=0;b<B;++b) {
        std::array<int,P> sim_counts{};
        MatT O{};
        // k >= 2 reads: exact product-weight fixed-k subsets.
        for(int kval=2;kval<=kmax;++kval) {
            for(int rr=0;rr<nk[kval];++rr) {
                std::vector<int> s=draw_weighted_subset(nrng,wobs,kval,maxw);
                std::array<int,T> c{};
                for(int j:s){++sim_counts[j];++c[j/3];}
                update_O_for_row(O,c);
            }
        }
        // k = 1 reads: only their aggregate site counts enter the refitted q; O receives zero.
        for(int rr=0;rr<n1;++rr) {
            double u=unif(nrng); int j=0;
            while(j<P-1 && u>cdf[j]) ++j;
            ++sim_counts[j];
        }
        auto wd=fit_weights(sim_counts,N);
        MatT Ed=expected_cross(wd,nk_short,kmax);
        vals.push_back(spread_D(O,Ed));
    }
    double mean=std::accumulate(vals.begin(),vals.end(),0.0)/B;
    double ss=0; for(double x:vals) ss+=(x-mean)*(x-mean);
    double sd=std::sqrt(ss/B);
    std::sort(vals.begin(),vals.end());
    double q=(B-1)*0.975; int lo=(int)std::floor(q); double frac=q-lo;
    double p975=vals[lo]*(1-frac)+vals[std::min(lo+1,B-1)]*frac;
    int exceed=0; for(double x:vals) if(x>=Dobs) ++exceed;
    RowResult out; out.D=Dobs; out.mean=mean; out.sd=sd; out.p975=p975; out.ratio=Dobs/mean; out.exceed=exceed;
    auto t1=std::chrono::steady_clock::now(); out.seconds=std::chrono::duration<double>(t1-t0).count();
    return out;
}

int main(int argc,char**argv) {
    int N=50000,K=10,B=1000; uint64_t seed=20261217; std::vector<double> rates={0.005,0.01,0.02,0.05}; bool only_rate=false; double selected_rate=0.0;
    for(int i=1;i<argc;++i) {
        std::string a=argv[i];
        if(a=="--N"&&i+1<argc)N=std::atoi(argv[++i]);
        else if(a=="--K"&&i+1<argc)K=std::atoi(argv[++i]);
        else if(a=="--B"&&i+1<argc)B=std::atoi(argv[++i]);
        else if(a=="--seed"&&i+1<argc)seed=std::strtoull(argv[++i],nullptr,10);
        else if(a=="--rate"&&i+1<argc){only_rate=true; selected_rate=std::atof(argv[++i]);}
    }
    if(only_rate) rates={selected_rate};
    std::cout<<std::setprecision(10);
    std::cout<<"N="<<N<<" K_per_rate="<<K<<" B="<<B<<" seed="<<seed<<"\n";
    int idx=0;
    for(double rate:rates) for(int r=0;r<K;++r) {
        RowResult x=run_dataset(N,rate,B,seed+idx*101,seed+1000000+idx*313); 
        std::cout<<"{\"scenario\":\"independent\",\"rate\":"<<rate<<",\"rep\":"<<r<<",\"D\":"<<x.D<<",\"null_mean\":"<<x.mean<<",\"ratio\":"<<x.ratio<<",\"null_sd\":"<<x.sd<<",\"p975\":"<<x.p975<<",\"exceed\":"<<x.exceed<<",\"B\":"<<B<<",\"N\":"<<N<<",\"seconds\":"<<x.seconds<<"}\n"<<std::flush;
        ++idx;
    }
}

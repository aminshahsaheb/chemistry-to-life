#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <numeric>
#include <random>
#include <string>
#include <thread>
#include <vector>

static constexpr int P=45, T=15;
using MatT=std::array<std::array<double,T>,T>;

struct Result { double D, mean, sd, p975, ratio, seconds; int exceed; std::vector<double> null_values; };
using BlockPoly = std::array<std::array<double,4>,T>;
using SuffixDP = std::array<std::array<double,P+1>,T+1>;
using NextCDF = std::array<std::array<std::array<double,T>,P+1>,T>;
using NextWeight = std::array<std::array<std::array<double,T>,P+1>,T>;

static uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static MatT expected_cross(const std::array<double,P>& win, const std::array<int,P+1>& nk, int kmax) {
    double mx=*std::max_element(win.begin(),win.end());
    std::array<double,P> w{};
    for(int i=0;i<P;++i) w[i]=win[i]/mx;
    std::array<double,P+1> e{}; e[0]=1.0;
    for(int i=0;i<P;++i) for(int k=kmax;k>=1;--k) e[k]+=w[i]*e[k-1];
    MatT E{};
    for(int i=0;i<P;++i) {
        std::array<double,P+1> f{}; f[0]=1.0;
        for(int k=1;k<=kmax;++k) f[k]=e[k]-w[i]*f[k-1];
        for(int j=i+1;j<P;++j) {
            std::array<double,P+1> g{}; g[0]=1.0;
            for(int k=1;k<=kmax-2;++k) g[k]=f[k]-w[j]*g[k-1];
            int a=i/3,b=j/3;
            if(a==b) continue;
            double v=0.0;
            for(int k=2;k<=kmax;++k) if(nk[k]>0 && e[k]>0.0)
                v += static_cast<double>(nk[k])*w[i]*w[j]*g[k-2]/e[k];
            E[a][b]+=v; E[b][a]+=v;
        }
    }
    return E;
}

static double spread_D(const MatT& O,const MatT& E) {
    double s=0.0,s2=0.0; int n=0;
    for(int a=0;a<T;++a) for(int b=a+1;b<T;++b) if(E[a][b]>0.0) {
        double x=std::log((O[a][b]+0.5)/(E[a][b]+0.5)); s+=x; s2+=x*x; ++n;
    }
    if(n<=2) return std::numeric_limits<double>::quiet_NaN();
    double m=s/n; return std::sqrt(std::max(0.0,s2/n-m*m));
}

static std::array<double,P> fit_weights(const std::array<int,P>& counts,int N) {
    std::array<double,P> w{};
    for(int j=0;j<P;++j) { double q=std::max(1e-6,std::min(0.999,static_cast<double>(counts[j])/N)); w[j]=q/(1.0-q); }
    return w;
}


static void add_row_O(MatT& O,const std::array<int,T>& c);

static void make_block_dp(const std::array<double,P>& w_in,int kmax,BlockPoly& poly,SuffixDP& F) {
    double mx=*std::max_element(w_in.begin(),w_in.end());
    std::array<double,P> w{};
    for(int j=0;j<P;++j) w[j]=w_in[j]/mx;
    for(int t=0;t<T;++t) {
        double a=w[3*t],b=w[3*t+1],c=w[3*t+2];
        poly[t][0]=1.0; poly[t][1]=a+b+c; poly[t][2]=a*b+a*c+b*c; poly[t][3]=a*b*c;
    }
    for(auto& row:F) row.fill(0.0);
    F[T][0]=1.0;
    for(int t=T-1;t>=0;--t) for(int r=0;r<=kmax;++r) {
        double z=0.0;
        for(int c=0;c<=3 && c<=r;++c) z+=poly[t][c]*F[t+1][r-c];
        F[t][r]=z;
    }
}

static void make_next_tables(const BlockPoly& poly,const SuffixDP& F,int kmax,NextCDF& cdf,NextWeight& sums) {
    for(auto& t:cdf) for(auto& r:t) r.fill(0.0);
    for(auto& t:sums) for(auto& r:t) r.fill(0.0);
    for(int t=0;t<T;++t) for(int r=1;r<=kmax;++r) {
        double prefix_zero=1.0, cumulative=0.0;
        for(int s=t;s<T;++s) {
            double block_sum=0.0;
            for(int c=1;c<=3 && c<=r;++c) block_sum+=poly[s][c]*F[s+1][r-c];
            double weight=prefix_zero*block_sum;
            sums[t][r][s]=block_sum;
            cumulative+=weight;
            cdf[t][r][s]=cumulative/F[t][r];
            prefix_zero*=poly[s][0];
        }
        cdf[t][r][T-1]=1.0; // absorb floating-point roundoff in the final category
    }
}

static double one_null_draw_block(uint64_t draw_seed,int N,int kmax,const std::array<int,P+1>& nk,
                                  const std::array<double,P>& wobs,const std::array<double,P>& cdf1,
                                  const BlockPoly& poly,const SuffixDP& F,const NextCDF& next_cdf,
                                  const NextWeight& next_sums) {
    std::mt19937_64 rng(draw_seed);
    std::uniform_real_distribution<double> unif(0.0,1.0);
    std::array<int,P> pos_counts{}; MatT O{};
    for(int kval=2;kval<=kmax;++kval) for(int rr=0;rr<nk[kval];++rr) {
        int rem=kval,t=0; std::array<int,T> ctrip{};
        while(rem>0 && t<T) {
            double u=unif(rng); int s=t;
            while(s<T-1 && u>next_cdf[t][rem][s]) ++s;
            double sw=next_sums[t][rem][s];
            double v=unif(rng)*sw, acc=0.0; int chosen_c=1;
            for(int c=1;c<=3 && c<=rem;++c) {
                acc+=poly[s][c]*F[s+1][rem-c];
                if(v<=acc) { chosen_c=c; break; }
            }
            ctrip[s]=chosen_c; rem-=chosen_c; t=s+1;
            const int j0=3*s; const double a=wobs[j0],b=wobs[j0+1],c=wobs[j0+2];
            if(chosen_c==1) {
                double z=unif(rng)*(a+b+c);
                int j=(z<a)?0:((z<a+b)?1:2); ++pos_counts[j0+j];
            } else if(chosen_c==2) {
                double ia=1.0/a,ib=1.0/b,ic=1.0/c;
                double z=unif(rng)*(ia+ib+ic);
                int omit=(z<ia)?0:((z<ia+ib)?1:2);
                for(int j=0;j<3;++j) if(j!=omit) ++pos_counts[j0+j];
            } else {
                ++pos_counts[j0]; ++pos_counts[j0+1]; ++pos_counts[j0+2];
            }
        }
        if(rem!=0) return std::numeric_limits<double>::quiet_NaN();
        add_row_O(O,ctrip);
    }
    for(int rr=0;rr<nk[1];++rr) {
        double u=unif(rng); int j=0; while(j<P-1 && u>cdf1[j]) ++j; ++pos_counts[j];
    }
    auto wd=fit_weights(pos_counts,N);
    auto Ed=expected_cross(wd,nk,kmax);
    return spread_D(O,Ed);
}

static void add_row_O(MatT& O,const std::array<int,T>& c) {
    for(int a=0;a<T;++a) if(c[a]) for(int b=a+1;b<T;++b) if(c[b]) {
        O[a][b]+=static_cast<double>(c[a]*c[b]); O[b][a]=O[a][b];
    }
}

static void draw_one_subset(std::mt19937_64& rng,
                            std::uniform_int_distribution<int>& pick,
                            std::uniform_real_distribution<double>& unif,
                            const std::array<double,P>& w,double maxw,int k,
                            std::array<int,P>& chosen,std::array<unsigned char,P>& used,
                            std::array<int,T>& c,std::array<int,P>& pos_counts,MatT& O) {
    for(;;) {
        used.fill(0); double logacc=0.0;
        for(int m=0;m<k;++m) {
            int j; do { j=pick(rng); } while(used[j]);
            used[j]=1; chosen[m]=j; logacc+=std::log(w[j]/maxw);
        }
        if(std::log(std::max(unif(rng),1e-300))<=logacc) break;
    }
    c.fill(0);
    for(int m=0;m<k;++m) { int j=chosen[m]; ++pos_counts[j]; ++c[j/3]; }
    add_row_O(O,c);
}

static double one_null_draw(uint64_t draw_seed,int N,int kmax,const std::array<int,P+1>& nk,
                            const std::array<double,P>& wobs,double maxw,const std::array<double,P>& cdf,
                            const std::array<int,P>& /*unused*/) {
    std::mt19937_64 rng(draw_seed);
    std::uniform_int_distribution<int> pick(0,P-1);
    std::uniform_real_distribution<double> unif(0.0,1.0);
    std::array<int,P> pos_counts{};
    MatT O{};
    std::array<int,P> chosen{}; std::array<unsigned char,P> used{}; std::array<int,T> c{};
    for(int kval=2;kval<=kmax;++kval)
        for(int rr=0;rr<nk[kval];++rr)
            draw_one_subset(rng,pick,unif,wobs,maxw,kval,chosen,used,c,pos_counts,O);
    // k=1 rows enter the fitted position rates, but they do not contribute to O.
    for(int rr=0;rr<nk[1];++rr) {
        double u=unif(rng); int j=0; while(j<P-1 && u>cdf[j]) ++j; ++pos_counts[j];
    }
    auto wd=fit_weights(pos_counts,N);
    auto Ed=expected_cross(wd,nk,kmax);
    return spread_D(O,Ed);
}

static Result run_dataset(int N,double rate,const std::string& mode,int B,uint64_t data_seed,uint64_t null_seed,int threads,const std::string& matrix_out) {
    auto t0=std::chrono::steady_clock::now();
    std::mt19937_64 drng(data_seed);
    std::uniform_real_distribution<double> unif(0.0,1.0);
    std::array<int,P> pos_counts{}; std::array<int,P+1> nk{}; MatT Oobs{};
    std::vector<unsigned char> matrix;
    if(!matrix_out.empty()) matrix.assign(static_cast<size_t>(N)*P,0);
    for(int r=0;r<N;++r) {
        std::array<int,T> c{}; int k=0;
        std::array<unsigned char,T> hot{};
        if(mode=="parity") {
            int parity=0;
            for(int t=0;t<T-1;++t) { hot[t]=(unif(drng)<0.5); parity^=hot[t]; }
            hot[T-1]=parity; // even parity over the 15-bit profile
        }
        for(int j=0;j<P;++j) {
            double q=rate;
            if(mode=="parity") q=hot[j/3]?0.15:0.005;
            if(unif(drng)<q) { ++k; ++pos_counts[j]; ++c[j/3]; if(!matrix.empty()) matrix[static_cast<size_t>(r)*P+j]=1; }
        }
        ++nk[k]; add_row_O(Oobs,c);
    }
    if(!matrix_out.empty()) {
        std::ofstream mf(matrix_out,std::ios::binary);
        mf.write(reinterpret_cast<const char*>(matrix.data()),static_cast<std::streamsize>(matrix.size()));
        if(!mf) throw std::runtime_error("failed to write matrix file");
    }
    int kmax=0; for(int k=0;k<=P;++k) if(nk[k]) kmax=k;
    auto wobs=fit_weights(pos_counts,N);
    auto Eobs=expected_cross(wobs,nk,kmax);
    double Dobs=spread_D(Oobs,Eobs);
    double maxw=*std::max_element(wobs.begin(),wobs.end());
    double sumw=std::accumulate(wobs.begin(),wobs.end(),0.0);
    std::array<double,P> cdf{}; double cum=0;
    for(int j=0;j<P;++j) { cum+=wobs[j]/sumw; cdf[j]=cum; }
    std::vector<double> vals(B);
    BlockPoly block_poly{}; SuffixDP suffix{}; NextCDF next_cdf{}; NextWeight next_sums{};
    if(mode=="parity") { make_block_dp(wobs,kmax,block_poly,suffix); make_next_tables(block_poly,suffix,kmax,next_cdf,next_sums); }
    int nthreads=std::max(1,std::min(threads,B));
    std::vector<std::thread> workers;
    for(int t=0;t<nthreads;++t) {
        int lo=(B*t)/nthreads, hi=(B*(t+1))/nthreads;
        workers.emplace_back([&,lo,hi]() {
            for(int b=lo;b<hi;++b) {
                uint64_t ds=splitmix64(null_seed+static_cast<uint64_t>(b));
                vals[b]=(mode=="parity")
                    ? one_null_draw_block(ds,N,kmax,nk,wobs,cdf,block_poly,suffix,next_cdf,next_sums)
                    : one_null_draw(ds,N,kmax,nk,wobs,maxw,cdf,pos_counts);
            }
        });
    }
    for(auto& th:workers) th.join();
    double mean=std::accumulate(vals.begin(),vals.end(),0.0)/B, ss=0;
    for(double x:vals) ss+=(x-mean)*(x-mean);
    double sd=std::sqrt(ss/B);
    std::sort(vals.begin(),vals.end());
    double q=(B-1)*0.975; int lo=static_cast<int>(std::floor(q)); double frac=q-lo;
    double p975=vals[lo]*(1-frac)+vals[std::min(lo+1,B-1)]*frac;
    int exceed=0; for(double x:vals) if(x>=Dobs) ++exceed;
    auto t1=std::chrono::steady_clock::now();
    return {Dobs,mean,sd,p975,Dobs/mean,std::chrono::duration<double>(t1-t0).count(),exceed,vals};
}

int main(int argc,char** argv) {
    int N=500000,K=10,B=1000,threads=3; uint64_t seed=20261217;
    std::string mode="independent", null_out="", matrix_out=""; std::vector<double> rates={0.005,0.02,0.05};
    bool has_rate=false, has_null_seed=false; double selected_rate=0; uint64_t null_seed_override=0;
    for(int i=1;i<argc;++i) {
        std::string a=argv[i];
        if(a=="--N"&&i+1<argc) N=std::atoi(argv[++i]);
        else if(a=="--K"&&i+1<argc) K=std::atoi(argv[++i]);
        else if(a=="--B"&&i+1<argc) B=std::atoi(argv[++i]);
        else if(a=="--seed"&&i+1<argc) seed=std::strtoull(argv[++i],nullptr,10);
        else if(a=="--threads"&&i+1<argc) threads=std::atoi(argv[++i]);
        else if(a=="--mode"&&i+1<argc) mode=argv[++i];
        else if(a=="--rate"&&i+1<argc) { has_rate=true; selected_rate=std::atof(argv[++i]); }
        else if(a=="--null-seed"&&i+1<argc) { has_null_seed=true; null_seed_override=std::strtoull(argv[++i],nullptr,10); }
        else if(a=="--null-out"&&i+1<argc) null_out=argv[++i];
        else if(a=="--matrix-out"&&i+1<argc) matrix_out=argv[++i];
    }
    if(mode!="independent"&&mode!="parity") { std::cerr<<"--mode must be independent or parity\n"; return 2; }
    if(has_rate) rates={selected_rate};
    if(mode=="parity"&&!has_rate) rates={0.0};
    std::cout<<std::setprecision(10)<<"N="<<N<<" K="<<K<<" B="<<B<<" seed="<<seed<<" mode="<<mode<<" threads="<<threads<<"\n";
    int idx=0;
    for(double rate:rates) for(int rep=0;rep<K;++rep) {
        uint64_t data_seed=seed+static_cast<uint64_t>(idx)*101ULL;
        uint64_t null_seed=has_null_seed ? null_seed_override+static_cast<uint64_t>(idx)*313ULL : seed+1000000ULL+static_cast<uint64_t>(idx)*313ULL;
        std::string mpath=matrix_out;
        if(K>1 && !mpath.empty()) mpath += "."+std::to_string(idx);
        auto x=run_dataset(N,rate,mode,B,data_seed,null_seed,threads,mpath);
        if(!null_out.empty()) {
            std::string path=null_out;
            if(K>1) path += "."+std::to_string(idx);
            std::ofstream f(path); for(double v:x.null_values) f<<std::setprecision(17)<<v<<"\n";
        }
        std::cout<<"{\"scenario\":\""<<mode<<"\",\"rate\":"<<rate<<",\"rep\":"<<rep
                 <<",\"global_index\":"<<idx<<",\"data_seed\":"<<data_seed<<",\"null_seed\":"<<null_seed
                 <<",\"null_draw_seed_rule\":\"splitmix64(null_seed + b), b=0..B-1\""
                 <<",\"D\":"<<x.D<<",\"null_mean\":"<<x.mean<<",\"ratio\":"<<x.ratio
                 <<",\"null_sd\":"<<x.sd<<",\"p975\":"<<x.p975<<",\"exceed\":"<<x.exceed
                 <<",\"B\":"<<B<<",\"N\":"<<N<<",\"seconds\":"<<x.seconds<<"}\n"<<std::flush;
        ++idx;
    }
}

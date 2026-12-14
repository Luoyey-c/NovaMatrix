#include <novamatrix/matrix.hpp>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <random>
using nova::Matrix;
using Clock=std::chrono::steady_clock;
volatile double sink=0;
template<class F> double measure(F f) {
    auto start=Clock::now(); auto c=f(); auto stop=Clock::now();
    sink=c.frobenius_norm(); // observe all output, outside the timed interval
    return std::chrono::duration<double,std::milli>(stop-start).count();
}
double median(std::vector<double> v){std::sort(v.begin(),v.end());return v[v.size()/2];}
int main(){
    std::mt19937 rng(2026);std::uniform_real_distribution<double> d(-1,1);
    std::cout<<"n,naive_ms,ikj_ms,speedup,max_abs_error\n"<<std::fixed<<std::setprecision(6);
    for(std::size_t n:{64,128,256,512}){
        Matrix a(n,n),b(n,n);for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j){a(i,j)=d(rng);b(i,j)=d(rng);}
        auto ref=a.multiply_naive(b), opt=a*b; double error=(ref-opt).max_abs();
        if(error>1e-9){std::cerr<<"Kernel mismatch\n";return 1;}
        std::vector<double> t1,t2;
        // Warmups above; alternate order, 7 samples per kernel, median.
        for(int r=0;r<7;++r){if(r%2==0){t1.push_back(measure([&]{return a.multiply_naive(b);}));t2.push_back(measure([&]{return a*b;}));}else{t2.push_back(measure([&]{return a*b;}));t1.push_back(measure([&]{return a.multiply_naive(b);}));}}
        double x=median(t1),y=median(t2);std::cout<<n<<','<<x<<','<<y<<','<<x/y<<','<<error<<'\n';
    }
}

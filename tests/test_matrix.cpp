#include <novamatrix/novamatrix.hpp>
#include <iostream>
#include <random>
#include <string>
using nova::Matrix;
int checks=0, failures=0;
void check(bool ok,const std::string& name) {++checks; if(!ok) {++failures; std::cerr<<"FAIL: "<<name<<'\n';}}
bool near(double a,double b,double tol=1e-10) {return std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=tol*std::max({1.0,std::abs(a),std::abs(b)});}
bool equal(const Matrix& a,const Matrix& b) {
    if(a.rows()!=b.rows()||a.cols()!=b.cols()) return false;
    for(std::size_t i=0;i<a.rows();++i) for(std::size_t j=0;j<a.cols();++j) if(!near(a(i,j),b(i,j))) return false;
    return true;
}
template<class E,class F> void throws(F f,const std::string& name) {try{f();check(false,name);}catch(const E&){check(true,name);}catch(...){check(false,name);}}
int main(){
    Matrix a{{1,2,3},{4,5,6}}, b{{7,8},{9,10},{11,12}};
    check(a.rows()==2&&a.cols()==3,"shape");
    check(equal(a+a,2*a),"addition and scaling");
    check(equal(a-a,Matrix(2,3)),"subtraction");
    check(equal(a.transpose(),Matrix{{1,4},{2,5},{3,6}}),"transpose");
    check(equal(a*b,Matrix{{58,64},{139,154}}),"rectangular multiply");
    check(equal(a*b,a.multiply_naive(b)),"reference agreement");
    check(equal(a*Matrix::identity(3),a),"identity");
    check(near(Matrix{{3,4}}.frobenius_norm(),5),"norm");
    check(near(a.max_abs(),6),"max abs");
    auto copy=a; copy(0,0)=99; check(a(0,0)==1,"deep copy");
    copy.swap_rows(0,1); check(copy(0,0)==4,"swap rows");
    check(equal(Matrix(2,0)*Matrix(0,3),Matrix(2,3)),"empty inner dimension");
    check(equal(Matrix(0,2).transpose(),Matrix(2,0)),"empty transpose");
    throws<std::invalid_argument>([]{Matrix x{{1},{2,3}};},"ragged input");
    throws<std::out_of_range>([&]{a(0,3);},"column bounds");
    throws<std::out_of_range>([&]{a(2,0);},"row bounds");
    throws<std::invalid_argument>([&]{auto x=a+b; (void)x;},"add shape");
    throws<std::invalid_argument>([&]{auto x=a*a; (void)x;},"multiply shape");
    throws<std::length_error>([]{Matrix x(std::numeric_limits<std::size_t>::max(),2);},"size overflow");
    Matrix s{{0,2},{1,3}}, rhs{{4},{7}};
    check(equal(nova::solve(s,rhs),Matrix{{1},{2}}),"pivot swap solve");
    check(equal(s*nova::inverse(s),Matrix::identity(2)),"inverse");
    check(near(nova::determinant(s),-2),"determinant sign");
    check(nova::rank(a)==2,"rectangular rank");
    check(nova::rank(Matrix{{0,1,2},{0,2,4}})==1,"rank skipped column");
    check(nova::rank(Matrix(3,2))==0,"zero rank");
    check(nova::rank(Matrix(0,3))==0,"empty rank");
    check(nova::determinant(Matrix(0,0))==1,"empty determinant convention");
    check(equal(nova::solve(s,s),Matrix::identity(2)),"multiple RHS");
    check(equal(nova::solve(s*1e-15,rhs*1e-15),Matrix{{1},{2}}),"relative tolerance");
    check(nova::determinant(Matrix{{1,2},{2,4}})==0,"singular determinant");
    throws<std::domain_error>([]{nova::solve(Matrix{{1,2},{2,4}},Matrix{{1},{2}});},"singular rejection");
    throws<std::invalid_argument>([&]{nova::solve(a,rhs);},"nonsquare solve");
    throws<std::invalid_argument>([&]{nova::solve(s,Matrix(3,1));},"rhs shape");
    throws<std::invalid_argument>([&]{nova::rank(s,-1);},"invalid tolerance");
    throws<std::invalid_argument>([]{nova::rank(Matrix{{std::numeric_limits<double>::infinity()}});},"nonfinite rejection");
    std::mt19937 rng(42); std::uniform_real_distribution<double> dist(-1,1);
    for(std::size_t n:{1,3,8,17}) {
        Matrix m(n,n), x(n,2);
        for(std::size_t i=0;i<n;++i){for(std::size_t j=0;j<n;++j)m(i,j)=dist(rng);m(i,i)+=static_cast<double>(n)+1;for(std::size_t j=0;j<2;++j)x(i,j)=dist(rng);}
        auto y=m*x; auto z=nova::solve(m,y);
        check(equal(z,x),"known solution n="+std::to_string(n));
        check((m*z-y).frobenius_norm()<1e-10,"residual n="+std::to_string(n));
        check(equal(m*x,m.multiply_naive(x)),"random kernel agreement n="+std::to_string(n));
    }
    std::cout<<checks-failures<<'/'<<checks<<" checks passed\n"; return failures?1:0;
}

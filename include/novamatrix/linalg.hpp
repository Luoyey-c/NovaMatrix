#pragma once
#include "matrix.hpp"
namespace nova {
// Relative pivot threshold is scaled by max |A_ij|, not by the RHS.
// This is a simple numerical rank heuristic, not a condition estimator.
inline double pivot_threshold(const Matrix& a, double rtol) {
    if(!std::isfinite(rtol) || rtol<0 || rtol>=1) throw std::invalid_argument("rtol must be in [0,1)");
    return rtol*a.max_abs();
}
inline std::size_t pivot_row(const Matrix& a,std::size_t first,std::size_t col) {
    std::size_t p=first;
    for(std::size_t i=first+1;i<a.rows();++i) if(std::abs(a(i,col))>std::abs(a(p,col))) p=i;
    return p;
}
// Numerical rank by forward elimination with partial pivoting.
inline std::size_t rank(Matrix a,double rtol=1e-12) {
    const double tol=pivot_threshold(a,rtol); std::size_t r=0;
    for(std::size_t j=0;j<a.cols() && r<a.rows();++j) {
        auto p=pivot_row(a,r,j); if(std::abs(a(p,j))<=tol) continue;
        a.swap_rows(r,p);
        for(std::size_t i=r+1;i<a.rows();++i) {
            double f=a(i,j)/a(r,j); a(i,j)=0;
            for(std::size_t k=j+1;k<a.cols();++k) a(i,k)-=f*a(r,k);
        }
        ++r;
    }
    a.max_abs(); // reject nonfinite results caused by overflow
    return r;
}
// Solve A X = B, with one or more RHS columns. Inputs remain unchanged.
// v0.1 supports square numerically nonsingular A only.
inline Matrix solve(Matrix a, Matrix b,double rtol=1e-12) {
    if(a.rows()!=a.cols() || a.rows()!=b.rows()) throw std::invalid_argument("solve shape mismatch");
    const auto n=a.rows(); const double tol=pivot_threshold(a,rtol); b.max_abs();
    for(std::size_t k=0;k<n;++k) {
        auto p=pivot_row(a,k,k);
        if(std::abs(a(p,k))<=tol) throw std::domain_error("singular or numerically singular matrix");
        a.swap_rows(k,p); b.swap_rows(k,p);
        for(std::size_t i=k+1;i<n;++i) {
            double f=a(i,k)/a(k,k); a(i,k)=0;
            for(std::size_t j=k+1;j<n;++j) a(i,j)-=f*a(k,j);
            for(std::size_t j=0;j<b.cols();++j) b(i,j)-=f*b(k,j);
        }
    }
    a.max_abs(); b.max_abs(); Matrix x(n,b.cols());
    for(std::size_t i=n;i-- >0;) for(std::size_t j=0;j<b.cols();++j) {
        double s=b(i,j); for(std::size_t k=i+1;k<n;++k) s-=a(i,k)*x(k,j);
        x(i,j)=s/a(i,i);
    }
    x.max_abs(); return x;
}
inline Matrix inverse(const Matrix& a,double rtol=1e-12) {
    return solve(a,Matrix::identity(a.rows()),rtol);
}
inline double determinant(Matrix a,double rtol=1e-12) {
    if(a.rows()!=a.cols()) throw std::invalid_argument("determinant requires square matrix");
    const double tol=pivot_threshold(a,rtol); double d=1;
    for(std::size_t k=0;k<a.rows();++k) {
        auto p=pivot_row(a,k,k); if(std::abs(a(p,k))<=tol) return 0;
        if(p!=k) {a.swap_rows(p,k); d=-d;}
        d*=a(k,k);
        for(std::size_t i=k+1;i<a.rows();++i) {
            double f=a(i,k)/a(k,k); a(i,k)=0;
            for(std::size_t j=k+1;j<a.cols();++j) a(i,j)-=f*a(k,j);
        }
    }
    a.max_abs(); if(!std::isfinite(d)) throw std::overflow_error("determinant overflow"); return d;
}
}

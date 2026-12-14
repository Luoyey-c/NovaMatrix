#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <vector>

namespace nova {
// Dense, row-major, double-precision matrix. Value semantics via std::vector.
class Matrix {
    std::size_t rows_, cols_;
    std::vector<double> data_;
    static std::size_t count(std::size_t r, std::size_t c) {
        if (c && r > std::numeric_limits<std::size_t>::max()/c)
            throw std::length_error("matrix dimensions overflow");
        return r*c;
    }
    void same_shape(const Matrix& b) const {
        if (rows_ != b.rows_ || cols_ != b.cols_) throw std::invalid_argument("shape mismatch");
    }
public:
    Matrix(std::size_t r, std::size_t c, double value = 0.0)
        : rows_(r), cols_(c), data_(count(r,c), value) {}
    Matrix(std::initializer_list<std::initializer_list<double>> rows)
        : Matrix(rows.size(), rows.size() ? rows.begin()->size() : 0) {
        std::size_t i=0;
        for (const auto& row : rows) {
            if (row.size()!=cols_) throw std::invalid_argument("ragged initializer");
            for (double x : row) data_[i++]=x;
        }
    }
    std::size_t rows() const noexcept { return rows_; }
    std::size_t cols() const noexcept { return cols_; }
    // Checked access: safety first. Internal kernels use contiguous storage directly.
    double& operator()(std::size_t i, std::size_t j) {
        if (i>=rows_ || j>=cols_) throw std::out_of_range("matrix index");
        return data_[i*cols_+j];
    }
    const double& operator()(std::size_t i, std::size_t j) const {
        if (i>=rows_ || j>=cols_) throw std::out_of_range("matrix index");
        return data_[i*cols_+j];
    }
    static Matrix identity(std::size_t n) {
        Matrix a(n,n); for(std::size_t i=0;i<n;++i) a(i,i)=1; return a;
    }
    Matrix operator+(const Matrix& b) const {
        same_shape(b); Matrix c(rows_,cols_);
        for(std::size_t i=0;i<data_.size();++i) c.data_[i]=data_[i]+b.data_[i];
        return c;
    }
    Matrix operator-(const Matrix& b) const {
        same_shape(b); Matrix c(rows_,cols_);
        for(std::size_t i=0;i<data_.size();++i) c.data_[i]=data_[i]-b.data_[i];
        return c;
    }
    Matrix operator*(double s) const {
        Matrix c(*this); for(auto& x:c.data_) x*=s; return c;
    }
    Matrix transpose() const {
        Matrix c(cols_,rows_);
        for(std::size_t i=0;i<rows_;++i) for(std::size_t j=0;j<cols_;++j) c.data_[j*rows_+i]=data_[i*cols_+j];
        return c;
    }
    void swap_rows(std::size_t i,std::size_t j) {
        if(i>=rows_ || j>=rows_) throw std::out_of_range("row index");
        for(std::size_t k=0;k<cols_;++k) std::swap(data_[i*cols_+k],data_[j*cols_+k]);
    }
    double max_abs() const {
        double m=0; for(double x:data_) { if(!std::isfinite(x)) throw std::invalid_argument("nonfinite matrix"); m=std::max(m,std::abs(x)); } return m;
    }
    double frobenius_norm() const {
        double norm=0; for(double x:data_) norm=std::hypot(norm,x); return norm;
    }
    // Reference kernel, i-j-k; retained as a correctness and performance baseline.
    Matrix multiply_naive(const Matrix& b) const {
        if(cols_!=b.rows_) throw std::invalid_argument("multiply shape mismatch");
        Matrix c(rows_,b.cols_);
        for(std::size_t i=0;i<rows_;++i) for(std::size_t j=0;j<b.cols_;++j)
            for(std::size_t k=0;k<cols_;++k) c.data_[i*b.cols_+j]+=data_[i*cols_+k]*b.data_[k*b.cols_+j];
        return c;
    }
    // i-k-j traverses rows of B and C contiguously (cache locality).
    Matrix operator*(const Matrix& b) const {
        if(cols_!=b.rows_) throw std::invalid_argument("multiply shape mismatch");
        Matrix c(rows_,b.cols_);
        for(std::size_t i=0;i<rows_;++i) for(std::size_t k=0;k<cols_;++k) {
            const double a=data_[i*cols_+k];
            for(std::size_t j=0;j<b.cols_;++j) c.data_[i*b.cols_+j]+=a*b.data_[k*b.cols_+j];
        }
        return c;
    }
};
inline Matrix operator*(double s,const Matrix& a) { return a*s; }
}

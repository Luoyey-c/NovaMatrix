#include <novamatrix/novamatrix.hpp>
#include <iostream>
int main() {
    nova::Matrix a{{2,1},{1,-1}}, b{{5},{1}};
    auto x=nova::solve(a,b);
    std::cout << "x = " << x(0,0) << ", y = " << x(1,0) << '\n';
    std::cout << "Residual norm: " << (a*x-b).frobenius_norm() << '\n';
}

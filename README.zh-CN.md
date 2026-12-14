# NovaMatrix v0.1.0

面向学习与实验的 C++17 稠密矩阵数值库。以正确性、数值稳定性和可复现性能实验为目标，不宣称替代 Eigen 或 BLAS。

## 快速启动
安装支持 C++17 的编译器和 CMake 3.16 或以上。在项目根目录执行：

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

Linux/macOS 单配置生成器：运行 `./build/nova_example` 和 `./build/nova_benchmark`。Windows Visual Studio 生成器：在 PowerShell 运行 `build\Release\nova_example.exe` 和 `build\Release\nova_benchmark.exe`。其他生成器的程序位置以实际构建结果为准。

## 示例
```cpp
#include <novamatrix/novamatrix.hpp>
#include <iostream>
int main() {
    nova::Matrix A{{2,1},{1,-1}}, b{{5},{1}};
    auto x = nova::solve(A,b);
    std::cout << x(0,0) << ' ' << x(1,0) << '\n';
}
```
输出 2 1，即方程组的解。矩阵采用从 0 开始的下标。

## 模块
| 模块 | 功能 |
|---|---|
| matrix.hpp | 连续行主序存储、加减乘、数乘、转置、范数、行交换 |
| linalg.hpp | 部分主元消元、方阵求解、多右端项、秩、行列式、逆 |
| tests | 不依赖 assert 的正确性检查，Release 同样有效 |
| benchmarks | i-j-k 与 i-k-j 对比，7 次采样中位数 |
| examples | 可运行的线性方程组示例 |

## 使用边界
当前仅支持 double 稠密矩阵。solve 仅支持数值非奇异方阵，暂不返回无解或无穷多解的通解。秩与奇异性判定使用相对阈值 rtol×max(abs(A))，默认 rtol=1e-12；这不是严格的代数秩或稳健的条件数估计。严重病态矩阵可能被判为奇异，行列式可能下溢，基本运算可能出现浮点溢出。求 Ax=b 优先使用 solve 而非求逆。未实现显式 SIMD、多线程、稀疏矩阵。CI 配置已提供但尚未在 GitHub 运行。

## 文档
- [学习指南](docs/LEARNING.zh-CN.md)
- [开发路线](docs/ROADMAP.md)
- [测试与性能报告](docs/VALIDATION.md)
- [Benchmark 原始数据](docs/benchmark.csv)

初始代码由 AI 协助生成。请记录你亲自实现、验证和优化的部分，简历中如实说明贡献。MIT 授权见 LICENSE。

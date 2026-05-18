#include <iostream>

#include <minifem/minifem.h>

/*
Poisson 示例程序。

这个 demo 展示“用户如何调用 MiniFEM 库”：
1. 创建 PoissonSolver。
2. 调用 FEMSolver() 完成网格、装配、边界条件和线性方程求解。
3. 使用 Output 把节点坐标和计算结果写到 out/poisson_data.txt。

面试时可以把它理解成项目的最小使用入口：算法细节在库里，
demo 只负责把完整流程跑起来。
*/
int main()
{
    PoissonSolver solver;
    solver.FEMSolver();

    Output output;
    output.OutputNodeCoordinates(solver.nodes_coo, solver.sol);

    std::cout << "Poisson demo finished. Result: out/poisson_data.txt" << std::endl;
    return 0;
}

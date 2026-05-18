#include <iostream>

#include <minifem/minifem.h>

/*
Heat 示例程序。

这个 demo 只运行瞬态热传导问题，用来展示质量矩阵、刚度矩阵、
时间步进和时变边界条件如何组合在一起。

为了避免示例运行时间太长，这里只算到 final_time = 0.2。
完整原始示例仍然保留在 minifem_demo 中。
*/
int main()
{
    HeatSolver solver;
    solver.Init();

    Output output;
    int step_counter = 0;
    const double final_time = 0.2;

    output.OutputNodeCoordinates(solver.nodes_coo, solver.val, step_counter);
    while (solver.tn < final_time)
    {
        solver.Step();
        step_counter++;
        output.OutputNodeCoordinates(solver.nodes_coo, solver.val, step_counter);
    }

    std::cout << "Heat demo finished. Result folder: out/heat_data" << std::endl;
    return 0;
}

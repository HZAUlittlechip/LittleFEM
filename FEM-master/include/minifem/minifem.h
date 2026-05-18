#pragma once

/*
MiniFEM 的公共入口头文件。

以后如果把项目作为一个小型有限元库给别人使用，对方不需要关心内部源文件
分别叫什么，只要包含这个头文件，就能拿到当前已经整理出的核心模块：

- Mesh2D：二维网格数据结构和规则网格生成。
- Boundary：边界边和边界节点识别，用于把几何边界传给载荷和求解器。
- Tri3Element / Quad4Element：二维常用平面单元的形函数与积分点。
- Loads：体力、Neumann 边界和 Dirichlet 边界的载荷描述。
- PoissonSolver / HeatSolver：两个基础方程的示例求解器。

注意：这个文件本身不实现算法，只负责把“库的入口”收拢起来。
这也是做库时常见的组织方式，方便 README、示例程序和面试讲解。
*/

#include "mesh2d.h"
#include "boundary.h"
#include "tri3_element.h"
#include "quad4_element.h"
#include "loads.h"
#include "assembler.h"
#include "poisson_solver.h"
#include "heat_solver.h"


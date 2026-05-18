# MiniFEM

MiniFEM 是一个用于学习和展示有限元核心流程的小型 C++ 求解器项目。项目基于 Eigen 和 CMake 实现，当前重点放在二维网格、平面单元、稀疏矩阵装配、边界条件处理和基础方程求解上。

这个仓库的定位不是替代 Abaqus、Ansys 或 Nastran 这类工业软件，而是用较小的代码规模把 CAE 求解器底层流程讲清楚，适合作为有限元、计算力学和 CAE 软件开发方向的学习项目。

## 已实现内容

- 二维规则网格生成：三角形网格和四边形网格。
- 平面单元：`Tri3` 三节点线性三角形单元，`Quad4` 四节点双线性四边形单元。
- 单元计算：形函数、形函数导数、Jacobian 映射和高斯积分基础结构。
- 整体装配：使用 Eigen 稀疏矩阵和 `Triplet` 完成整体矩阵装配。
- 边界条件：支持 Dirichlet 和 Neumann 边界条件处理。
- 示例求解：Poisson 方程和瞬态热传导方程。
- 工程组织：核心代码编译为 `minifem_core` 静态库，示例程序放在 `examples` 中。

## 技术栈

- C++17
- Eigen
- CMake
- OpenMP，可选，用于部分装配循环加速

## 项目结构

```text
FEM-master/
├─ CMakeLists.txt
├─ README.md
├─ include/
│  └─ minifem/
│     └─ minifem.h
├─ FEM/
│  └─ src/
│     ├─ mesh2d.h / mesh2d.cpp
│     ├─ tri3_element.h
│     ├─ quad4_element.h
│     ├─ loads.h / loads.cpp
│     ├─ poisson_solver.h / poisson_solver.cpp
│     ├─ heat_solver.h / heat_solver.cpp
│     └─ main.cpp
├─ examples/
│  ├─ poisson_demo.cpp
│  └─ heat_demo.cpp
└─ 讲解文档/
```

## 构建方法

如果 Eigen 已安装到系统路径，可以直接配置：

```powershell
cmake -S . -B build
cmake --build build
```

如果 Eigen 是手动下载的头文件库，例如放在 `D:/libs/eigen-5.0.0`，可以这样配置：

```powershell
cmake -S . -B build -DEIGEN3_INCLUDE_DIR=D:/libs/eigen-5.0.0
cmake --build build
```

Visual Studio 中可以直接打开包含 `CMakeLists.txt` 的文件夹，然后在 CMake 配置参数中加入：

```text
-DEIGEN3_INCLUDE_DIR=D:/libs/eigen-5.0.0
```

## 运行示例

构建后会生成三个可执行目标：

```text
minifem_demo    同时运行 Poisson 和 Heat 示例
poisson_demo    只运行 Poisson 方程示例
heat_demo       只运行瞬态热传导示例
```

在 Visual Studio 中可以从启动项中选择对应目标运行。

命令行中可以进入构建目录运行对应程序。输出结果默认写入 `FEM/out` 或当前工作目录下的 `out` 文件夹。

## 算法流程

有限元求解主流程可以概括为：

```text
网格生成
-> 单元刚度矩阵 / 质量矩阵计算
-> 整体稀疏矩阵装配
-> 体力、热源或边界力装配
-> Dirichlet / Neumann 边界条件处理
-> 稀疏线性方程求解
-> 结果输出
```

更详细的中文讲解见 `讲解文档/` 目录。

## 后续计划

- 进一步整理 `include/minifem` 下的公开头文件结构。
- 扩展二维结构线弹性求解。
- 增加风荷载、波浪荷载到等效节点力的转换模块。
- 增加 Newton-Raphson 非线性求解框架。
- 增加更小规模的验证算例和自动化测试。

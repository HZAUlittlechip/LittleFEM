#include "poisson_solver.h"

/*
函数作用：
    初始化 Poisson 方程求解器所需的全部数据，包括网格、边界条件、整体矩阵、
    整体向量和输出控制参数。

参数：
    _verbose : bool
        是否在终端输出节点数、单元数和各阶段耗时。
*/
PoissonSolver::PoissonSolver(const bool _verbose) : verbose(_verbose)
{
	// 构造函数只负责“准备数据”，不执行真正求解。
	// 真正的有限元主流程在 FEMSolver() 中完成。

	// 生成单位正方形上的 Tri3 三角形网格。
	// Solver 后面的矩阵装配都依赖这些节点坐标和单元连接关系。
	Mesh2D generated_mesh = Mesh2D::UnitSquareTriangularGrid(n, dx);
	Nn = generated_mesh.node_count;
	Ne = generated_mesh.element_count;
	Nv = generated_mesh.vertices_per_element;
	nodes_coo = generated_mesh.nodes;
	mesh = generated_mesh.elements;
	incident_elements = generated_mesh.incident_elements;


	loads = Loads();

	// 根据当前网格的几何位置识别边界，而不是依赖全局常量 n 或固定节点编号。
	// 这样以后即使网格来自 Gmsh / Abaqus inp，只要节点坐标和单元连接正确，
	// Solver 的边界处理流程仍然可以复用。
	dirichlet_boundary = Boundary::FromGeometry(nodes_coo, mesh, BoundarySide::Left);
	dirichlet_nodes = Boundary::MarkNodes(Nn, dirichlet_boundary);

	// 当前 Poisson 示例沿用旧算例：左边界为 Dirichlet，
	// 上、右、下三条边为 Neumann。
	Boundary top_boundary = Boundary::FromGeometry(nodes_coo, mesh, BoundarySide::Top);
	Boundary right_boundary = Boundary::FromGeometry(nodes_coo, mesh, BoundarySide::Right);
	Boundary bottom_boundary = Boundary::FromGeometry(nodes_coo, mesh, BoundarySide::Bottom);
	neumann_edges.insert(neumann_edges.end(), top_boundary.edges.begin(), top_boundary.edges.end());
	neumann_edges.insert(neumann_edges.end(), right_boundary.edges.begin(), right_boundary.edges.end());
	neumann_edges.insert(neumann_edges.end(), bottom_boundary.edges.begin(), bottom_boundary.edges.end());


	// 按节点数初始化整体矩阵和整体向量。
	// Poisson 问题最终求解形式可以理解为 K * u = F。
	global_stiffness.resize(Nn, Nn);
	global_internal_force.setZero(Nn);
	global_dirichlet_force.setZero(Nn);
	global_neumann_force.setZero(Nn);
	global_force.setZero(Nn);
	sol.resize(Nn);

	if (verbose)
	{
		std::cout << "Number of nodes:    " << Nn << std::endl;
		std::cout << "Number of elements: " << Ne << std::endl;
		std::cout << "--------------------------------------------" << std::endl;
	}
}



/* -----------------------------------------------------------------------
|							STIFFNESS MATRIX							 |
----------------------------------------------------------------------- */

/*
函数作用：
    组装 Poisson 方程的整体稀疏刚度矩阵。

传入参数：
    无，使用求解器中已经保存的 nodes_coo、mesh 和边界信息。

返回值：
    无，结果写入 global_stiffness 和 global_dirichlet_force。
*/
void PoissonSolver::GlobalStiffness()
{
	auto start = std::chrono::high_resolution_clock::now();
	if (verbose)
		std::cout << "GlobalStiffness ... ";

	// 局部单元刚度、Triplet 装配和 Dirichlet 修正统一交给 Assembler。
	global_stiffness = Assembler::AssemblePoissonStiffness(
		Nn, Ne, Nv, nodes_coo, mesh, incident_elements, dirichlet_nodes, loads, global_dirichlet_force);

	if (verbose)
	{
		auto stop = std::chrono::high_resolution_clock::now();
		std::chrono::duration<double> elapsed = stop - start;
		time_global_stiffness = (double)(elapsed.count() * 1000.0);
		std::cout << "      DONE";
		std::cout << " -- " << time_global_stiffness << " ms" << std::endl;
	}
}



/* -----------------------------------------------------------------------
|							 INTERNAL FORCE								 |
----------------------------------------------------------------------- */

/*
函数作用：
    组装 Poisson 方程的整体体力/源项向量。

传入参数：
    无。

返回值：
    无，结果写入 global_internal_force。
*/
void PoissonSolver::GlobalInternalForce()
{
	auto start = std::chrono::high_resolution_clock::now();
	if (verbose)
		std::cout << "GlobalInternalForce ... ";

	global_internal_force = Assembler::AssembleInternalForce(
		Nn, Ne, Nv, nodes_coo, mesh, incident_elements, loads);

	if (verbose)
	{
		auto stop = std::chrono::high_resolution_clock::now();
		std::chrono::duration<double> elapsed = stop - start;
		time_global_internal_force = (double)(elapsed.count() * 1000.0);
		std::cout << "  DONE";
		std::cout << " -- " << time_global_internal_force << " ms" << std::endl;
	}
}



/* -----------------------------------------------------------------------
|							 BOUNDARY FORCES							 |
----------------------------------------------------------------------- */

/*
函数作用：
    组装 Poisson 方程的整体 Neumann 边界力向量。

传入参数：
    无。

返回值：
    无，结果写入 global_neumann_force。
*/
void PoissonSolver::GlobalNeumannForce()
{
	auto start = std::chrono::high_resolution_clock::now();
	if (verbose)
		std::cout << "GlobalNeumannForce ... ";

	global_neumann_force = Assembler::AssembleNeumannForce(Nn, nodes_coo, neumann_edges, loads);

	if (verbose)
	{
		auto stop = std::chrono::high_resolution_clock::now();
		std::chrono::duration<double> elapsed = stop - start;
		time_global_neumann_force = (double)(elapsed.count() * 1000.0);
		std::cout << "   DONE";
		std::cout << " -- " << time_global_neumann_force << " ms" << std::endl;
	}
}



/* -----------------------------------------------------------------------
|								SOLVE SYSTEM							 |
----------------------------------------------------------------------- */

/*
函数作用：
    执行 Poisson 方程的完整有限元求解流程。

传入参数：
    无。

返回值：
    无，结果写入 sol。
*/
void PoissonSolver::FEMSolver()
{
	// 这里是 Poisson 有限元程序的主流程入口。
	// 注意：有限元不是直接写出整体 K，而是先算单元贡献，再按节点编号装配成整体系统。

	// Poisson 方程求解主流程：
	// 1. 组装整体刚度矩阵 K；
	// 2. 组装体力/源项向量；
	// 3. 组装 Neumann 边界力；
	// 4. 处理 Dirichlet 边界；
	// 5. 求解线性方程组 K u = F。
	GlobalStiffness();
	GlobalInternalForce();
	GlobalNeumannForce();

	auto start = std::chrono::high_resolution_clock::now();
	if (verbose)
		std::cout << "GlobalForce ... ";

	// 当前符号约定下，整体右端项由体力项、Neumann 项和 Dirichlet 修正项组成。
	VectorXd global_force = global_internal_force - global_neumann_force;

	#pragma omp parallel for schedule (dynamic)
	for (int i = 0; i < Nn; i++)
	{
		if (dirichlet_nodes[i])
		{
			// 对 Dirichlet 节点，强制解等于给定边界值。
			global_dirichlet_force[i] = -loads.DirichletValue(nodes_coo[i]);
			global_force[i] = 0.0;
		}
	}
	global_force -= global_dirichlet_force;
	
	if (verbose)
	{
		auto stop = std::chrono::high_resolution_clock::now();
		std::chrono::duration<double> elapsed = stop - start;
		time_global_force = (double)(elapsed.count() * 1000.0);
		std::cout << "          DONE";
		std::cout << " -- " << time_global_force << " ms" << std::endl;
		std::cout << "Solving linear system ... ";
	}

	// 使用 Eigen 的共轭梯度法求解稀疏线性系统。
	ConjugateGradient<SparseMatrix<double>, Lower | Upper> cg;
	cg.compute(global_stiffness);
	sol = cg.solve(global_force);

	if (verbose)
	{
		auto stop = std::chrono::high_resolution_clock::now();
		std::chrono::duration<double> elapsed = stop - start;
		time_solve = (double)(elapsed.count() * 1000.0);
		std::cout << "DONE";
		std::cout << " -- " << time_solve << " ms" << std::endl;
		std::cout << "--------------------------------------------" << std::endl;
		double total_time = time_global_stiffness + time_global_internal_force + time_global_neumann_force + time_global_force + time_solve;
		std::cout << std::fixed << std::setprecision(2);
		std::cout << "GlobalStiffness     -- " << time_global_stiffness / total_time * 100 << "%" << std::endl;
		std::cout << "GlobalInternalForce -- " << time_global_internal_force / total_time * 100 << "%" << std::endl;
		std::cout << "GlobalNeumannForce  -- " << time_global_neumann_force / total_time * 100 << "%" << std::endl;
		std::cout << "GlobalForce         -- " << time_global_force / total_time * 100 << "%" << std::endl;
		std::cout << "FEMSolver           -- " << time_solve / total_time * 100 << "%" << std::endl;
	}
}


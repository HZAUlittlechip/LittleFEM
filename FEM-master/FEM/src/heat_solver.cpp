#include "heat_solver.h"

/*
函数作用：
    初始化瞬态热传导求解器，包括材料参数、时间积分参数、网格、初始值、
    边界条件、刚度矩阵、质量矩阵和载荷向量。

参数：
    _verbose : bool
        是否输出计算过程信息。
*/
HeatSolver::HeatSolver(const bool _verbose) : verbose(_verbose)
{
	// HeatSolver 和 PoissonSolver 的主要区别：
	// Poisson 是稳态问题，主要矩阵是刚度矩阵 K；
	// Heat 是瞬态问题，除了 K 之外还有质量矩阵 M，并且每个时间步都要解线性系统。

	// 热传导材料参数：
	// rho 为密度，capacity 为比热容，conduc 为导热系数。
	rho = 1.0;
	capacity = 1.0;
	conduc = 1.0;


	// alpha 是广义梯形时间积分参数。
	// alpha = 1.0 接近后向 Euler，稳定性较好。
	alpha = 1.0;
	if (alpha < 0.5)
	{
		std::cout << "Scheme might not be stable for this value of alpha." << std::endl;
		std::cout << "Use alpha > 1/2 for unconditionally stable scheme." << std::endl;
		std::cout << "Press any key to continue." << std::endl;
		std::cin.get();
	}

	tn = 0;

	// 生成单位正方形上的 Tri3 三角形网格。
	Mesh2D generated_mesh = Mesh2D::UnitSquareTriangularGrid(n, dx);
	Nn = generated_mesh.node_count;
	Ne = generated_mesh.element_count;
	Nv = generated_mesh.vertices_per_element;
	nodes_coo = generated_mesh.nodes;
	mesh = generated_mesh.elements;
	incident_elements = generated_mesh.incident_elements;


	// 初始温度/场变量值。当前算例中所有节点初值设为 4.0。
	val.resize(Nn);
	for (int i = 0; i < Nn; i++)
		val[i] = 4.0;


	loads = Loads();

	// 边界识别从 Loads 中拆出来，由 Boundary 根据当前网格几何位置完成。
	// Loads 现在只负责“边界值/载荷值是多少”，不再负责“哪些边是边界”。
	dirichlet_boundary = Boundary::FromGeometry(nodes_coo, mesh, BoundarySide::Left);
	dirichlet_nodes = Boundary::MarkNodes(Nn, dirichlet_boundary);

	Boundary top_boundary = Boundary::FromGeometry(nodes_coo, mesh, BoundarySide::Top);
	Boundary right_boundary = Boundary::FromGeometry(nodes_coo, mesh, BoundarySide::Right);
	Boundary bottom_boundary = Boundary::FromGeometry(nodes_coo, mesh, BoundarySide::Bottom);
	neumann_edges.insert(neumann_edges.end(), top_boundary.edges.begin(), top_boundary.edges.end());
	neumann_edges.insert(neumann_edges.end(), right_boundary.edges.begin(), right_boundary.edges.end());
	neumann_edges.insert(neumann_edges.end(), bottom_boundary.edges.begin(), bottom_boundary.edges.end());


	// 初始化整体刚度矩阵、质量矩阵和载荷向量。
	// 瞬态热传导离散后会出现 M 和 K。
	global_stiffness.resize(Nn, Nn);
	global_stiffness_reduced.resize(Nn, Nn);
	global_mass.resize(Nn, Nn);
	global_mass_reduced.resize(Nn, Nn);
	global_force.setZero(Nn);
	global_force_np1.setZero(Nn);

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
    组装瞬态热传导问题的整体刚度矩阵。

传入参数：
    无。

返回值：
    无，结果写入 global_stiffness。
*/
void HeatSolver::GlobalStiffness()
{
	// ScopedTimer timer("", &time_global_stiffness, false);

	global_stiffness = Assembler::AssembleHeatStiffness(
		Nn, Ne, Nv, nodes_coo, mesh, dirichlet_nodes, conduc);
}



/* -----------------------------------------------------------------------
|							 MASS MATRIX								 |
----------------------------------------------------------------------- */

/*
函数作用：
    组装瞬态热传导问题的整体质量矩阵。

传入参数：
    无。

返回值：
    无，结果写入 global_mass。
*/
void HeatSolver::GlobalMass()
{
	// ScopedTimer timer("", &time_global_mass, false);

	global_mass = Assembler::AssembleHeatMass(
		Nn, Ne, Nv, nodes_coo, mesh, incident_elements, dirichlet_nodes, rho, capacity);
}


/* -----------------------------------------------------------------------
|							 INTERNAL FORCE								 |
----------------------------------------------------------------------- */

/*
函数作用：
    组装某一时间层的整体热源向量。

传入参数：
    _tn：当前时间。

返回值：
    整体热源向量。
*/
VectorXd HeatSolver::GlobalInternalForce(const double _tn)
{
	return Assembler::AssembleInternalForce(
		Nn, Ne, Nv, nodes_coo, mesh, incident_elements, loads, _tn);
}



/* -----------------------------------------------------------------------
|							 BOUNDARY FORCES							 |
----------------------------------------------------------------------- */

/*
函数作用：
    组装某一时间层的整体 Neumann 边界向量。

传入参数：
    _tn：当前时间。

返回值：
    整体 Neumann 边界向量。
*/
VectorXd HeatSolver::GlobalNeumannForce(const double _tn)
{
	return Assembler::AssembleNeumannForce(Nn, nodes_coo, neumann_edges, loads, _tn);
}



/* -----------------------------------------------------------------------
|		   					   TOTAL FORCE								 |
----------------------------------------------------------------------- */

/*
函数作用：
    组装某一时间层的总右端项。

传入参数：
    _tn：当前时间。

返回值：
    无，结果写入 global_force_np1。
*/
void HeatSolver::TotalForce(const double _tn)
{
	// ScopedTimer timer("", &time_global_force, false);

	// 总载荷组成：
	// global_force_np1 = 内部热源项 + Neumann 边界项 - Dirichlet 边界修正项。
	// 对非齐次 Dirichlet 条件，边界节点的已知值会通过 K 和 M 影响右端项。
	// 当前时刻的总载荷由热源/体力、Neumann 边界项和 Dirichlet 修正项组成。
	VectorXd global_internal_force = GlobalInternalForce(_tn);
	VectorXd global_neumann_force = GlobalNeumannForce(_tn);

	// Dirichlet 边界在瞬态问题中不仅影响当前值，也会通过时间导数项影响右端项。
	VectorXd dir_values(Nn), dir_dtvalues(Nn);
	dir_values.setZero(), dir_dtvalues.setZero();

	#pragma omp parallel for schedule(dynamic)
	for (int i = 0; i < Nn; i++)
	{
		if (dirichlet_nodes[i])
		{
			dir_values[i] = loads.DirichletValue(nodes_coo[i], _tn);
			dir_dtvalues[i] = loads.DtDirichletValue(nodes_coo[i], _tn);
		}
	}

	VectorXd global_dirichlet_force = global_stiffness * dir_values + global_mass * dir_dtvalues;

	// 保存 _tn 时刻的总载荷，供时间推进公式使用。
	global_force_np1 = global_internal_force + global_neumann_force - global_dirichlet_force;
}



/* -----------------------------------------------------------------------
|								SOLVE SYSTEM							 |
----------------------------------------------------------------------- */

/*
函数作用：
    初始化瞬态热传导求解所需的时间无关矩阵和第一步载荷。

传入参数：
    无。

返回值：
    无。
*/
void HeatSolver::Init()
{
	// 当前网格、材料参数和边界节点集合不随时间变化，所以 K 和 M 只需要组装一次。
	// 每个时间步变化的是右端项和解向量。

	// 初始化阶段只需要组装一次 K 和 M。
	GlobalStiffness();
	GlobalMass();

	// 构造处理 Dirichlet 边界后的矩阵。
	// reduced 矩阵会在每个时间步的线性系统中使用。
	global_stiffness_reduced = global_stiffness;
	global_mass_reduced = global_mass;
	for (int i = 0; i < Nn; i++)
		if (dirichlet_nodes[i])
		{
			global_stiffness_reduced.col(i) *= 0;
			global_mass_reduced.col(i) *= 0;
			global_mass_reduced.coeffRef(i, i) += 1.0;
		}
	global_stiffness_reduced.makeCompressed();
	global_mass_reduced.makeCompressed();

	// 构造第一步需要的载荷。这里用 tn - dt 是为了和初始 val[] 的时间层保持一致。
	TotalForce(tn - dt); // -dt to be consistant with initial val[]
}

/*
函数作用：
    推进一个时间步，计算新的节点场变量。

传入参数：
    无。

返回值：
    无，结果写入 val 并更新 tn。
*/
void HeatSolver::Step()
{
	// 使用广义梯形法推进时间：
	// alpha = 1.0 接近后向 Euler，alpha = 0.5 类似 Crank-Nicolson。
	// 这里不是每一步重新组装 K 和 M，而是每一步重新组装载荷并求解新的线性系统。

	std::chrono::high_resolution_clock::time_point start = std::chrono::high_resolution_clock::now();

	// 时间推进时，global_force 保存上一时间层载荷，
	// global_force_np1 保存当前新计算出的载荷。
	global_force = global_force_np1;
	TotalForce(tn);					// Update global_force_np1 value

	// 广义梯形法离散后的线性系统：
	// LHS * val_{n+1} = RHS。
	// 其中：
	// LHS = M + alpha * dt * K
	// RHS = (M - (1 - alpha) * dt * K) * val_n + dt * (alpha * F_{n+1} + (1 - alpha) * F_n)
	SparseMatrix<double, RowMajor> LHS = global_mass_reduced + alpha * dt * global_stiffness_reduced;
	VectorXd RHS = (global_mass_reduced - (1 - alpha) * dt * global_stiffness_reduced) * val + dt * (alpha * global_force_np1 + (1.0 - alpha) * global_force);

	// 强制 Dirichlet 节点在当前时间层取给定边界值。
	#pragma omp parallel for schedule (dynamic)
	for (int i = 0; i < Nn; i++)
		if (dirichlet_nodes[i])
			RHS[i] = loads.DirichletValue(nodes_coo[i], tn);

	// 求解当前时间步的线性方程组，得到新的节点场变量 val。
	ConjugateGradient<SparseMatrix<double>, Lower | Upper> solver;
	solver.setTolerance(1e-10);					// Can be lowered
	val = solver.compute(LHS).solve(RHS);
	if (solver.info() != Success)
	{
		std::cout << "Conjugate Gradient solver failed" << std::endl;
		return;
	}

	// 记录本时间步耗时，并在 verbose 模式下输出。
	auto stop = std::chrono::high_resolution_clock::now();
	std::chrono::duration<double> elapsed = stop - start;
	time_system = (double)(elapsed.count() * 1000.0);

	if (verbose)
	{
		std::cout << "Sim time: " << std::setfill(' ') << std::setw(9) << std::fixed << std::setprecision(3) << tn << " s     ||     Comp time" << std::setfill(' ') << std::setw(9) << std::fixed << std::setprecision(3) << time_system + time_global_force << " ms" << std::endl;
	}

	// 更新时间，进入下一步。
	tn += dt;
}


#pragma once

#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "loads.h"
#include "tri3_element.h"

using namespace Eigen;

/*
Assembler 负责有限元“装配”相关工作。

Element 类负责提供形函数、形函数导数等单元数学公式；
Loads 类负责提供体力、边界力和边界值；
Solver 类负责控制求解流程。

Assembler 处在中间，专门负责：
    局部单元矩阵/向量 -> 整体稀疏矩阵/整体向量

这样 PoissonSolver 和 HeatSolver 里就不用重复写大量遍历单元、
Triplet 装配、incident_elements 汇总的代码。
*/
class Assembler
{
public:
	/*
	函数作用：
	    计算 Tri3 标量场问题的单元刚度矩阵。

	传入参数：
	    vertices_coo：当前三角形单元三个节点的物理坐标。
	    coefficient：物理系数，例如 Poisson 中为 1，热传导中为导热系数。

	返回值：
	    3 x 3 单元刚度矩阵。
	*/
	static Matrix3d Tri3Stiffness(const std::vector<Vector2d>& vertices_coo, const double coefficient = 1.0);

	/*
	函数作用：
	    计算 Tri3 单元质量矩阵。

	传入参数：
	    vertices_coo：当前三角形单元三个节点的物理坐标。
	    rho：密度。
	    capacity：比热容。

	返回值：
	    3 x 3 单元质量矩阵。
	*/
	static Matrix3d Tri3Mass(const std::vector<Vector2d>& vertices_coo, const double rho, const double capacity);

	static Vector3d Tri3InternalForce(const std::vector<Vector2d>& vertices_coo, Loads& loads);
	static Vector3d Tri3InternalForce(const std::vector<Vector2d>& vertices_coo, Loads& loads, const double tn);

	static Vector2d LineNeumannForce(const std::vector<Vector2d>& vertices_coo, Loads& loads);
	static Vector2d LineNeumannForce(const std::vector<Vector2d>& vertices_coo, Loads& loads, const double tn);

	static SparseMatrix<double> AssemblePoissonStiffness(
		const int node_count,
		const int element_count,
		const int vertices_per_element,
		const std::vector<Vector2d>& nodes,
		const std::vector<VectorXi>& elements,
		const std::vector<std::vector<Vector2i>>& incident_elements,
		const std::vector<bool>& dirichlet_nodes,
		Loads& loads,
		VectorXd& global_dirichlet_force);

	static SparseMatrix<double, RowMajor> AssembleHeatStiffness(
		const int node_count,
		const int element_count,
		const int vertices_per_element,
		const std::vector<Vector2d>& nodes,
		const std::vector<VectorXi>& elements,
		const std::vector<bool>& dirichlet_nodes,
		const double conductivity);

	static SparseMatrix<double, RowMajor> AssembleHeatMass(
		const int node_count,
		const int element_count,
		const int vertices_per_element,
		const std::vector<Vector2d>& nodes,
		const std::vector<VectorXi>& elements,
		const std::vector<std::vector<Vector2i>>& incident_elements,
		const std::vector<bool>& dirichlet_nodes,
		const double rho,
		const double capacity);

	static VectorXd AssembleInternalForce(
		const int node_count,
		const int element_count,
		const int vertices_per_element,
		const std::vector<Vector2d>& nodes,
		const std::vector<VectorXi>& elements,
		const std::vector<std::vector<Vector2i>>& incident_elements,
		Loads& loads);

	static VectorXd AssembleInternalForce(
		const int node_count,
		const int element_count,
		const int vertices_per_element,
		const std::vector<Vector2d>& nodes,
		const std::vector<VectorXi>& elements,
		const std::vector<std::vector<Vector2i>>& incident_elements,
		Loads& loads,
		const double tn);

	static VectorXd AssembleNeumannForce(
		const int node_count,
		const std::vector<Vector2d>& nodes,
		const std::vector<Vector2i>& neumann_edges,
		Loads& loads);

	static VectorXd AssembleNeumannForce(
		const int node_count,
		const std::vector<Vector2d>& nodes,
		const std::vector<Vector2i>& neumann_edges,
		Loads& loads,
		const double tn);
};


#pragma once

#include <vector>

#include <Eigen/Dense>

using namespace Eigen;

/*
Mesh2D 用来保存二维有限元网格的信息。

在有限元程序里，网格是“几何模型”和“矩阵方程”之间的桥梁：
  - nodes 保存每个全局节点的物理坐标。
  - elements 保存每个单元由哪些全局节点组成。
  - incident_elements 记录每个节点关联了哪些单元。

当前项目先使用单位正方形网格，因为它容易验证，也足够用来学习
有限元从网格、单元计算到整体装配的完整流程。
*/
class Mesh2D
{
public:
	int node_count;					// 全局节点总数。
	int element_count;				// 单元总数。
	int vertices_per_element;		// 每个单元的节点数，Tri3 为 3，Quad4 为 4。

	std::vector<Vector2d> nodes;		// nodes[i] 表示第 i 个全局节点的 (x, y) 坐标。

	/*
	elements[e] 保存第 e 个单元包含的全局节点编号。

	例如：
	  Tri3:  elements[e] = [n0, n1, n2]
	  Quad4: elements[e] = [n0, n1, n2, n3]

	这里使用 VectorXi，而不是固定的 Vector3i 或 Vector4i，是为了让同一个
	网格容器以后可以支持不同节点数的单元，例如 Tri6 或 Quad8。
	*/
	std::vector<VectorXi> elements;

	/*
	incident_elements[node_id] 保存若干个二元组：
	  (element_id, local_node_id)

	例如：
	  incident_elements[10] = [(3, 1), (7, 0)]

	表示全局节点 10 出现在第 3 个单元的局部 1 号节点位置，
	也出现在第 7 个单元的局部 0 号节点位置。

	这个结构在“把单元局部向量累加回全局节点向量”时很有用。
	*/
	std::vector<std::vector<Vector2i>> incident_elements;

	static Mesh2D UnitSquareTriangularGrid(const int grid_size, const double spacing);
	static Mesh2D UnitSquareQuadrilateralGrid(const int grid_size, const double spacing);
};

#include "mesh2d.h"

/*
函数作用：
    在单位正方形区域 [0, 1] x [0, 1] 上生成结构化 Tri3 三角形网格。
    这里的 Tri3 指三节点线性三角形单元，是学习有限元时最常见、最容易入门的
    二维平面单元之一。

输入参数：
    grid_size : int
        每个坐标方向上的节点数量。例如 grid_size = 40 时，x 方向 40 个点，
        y 方向 40 个点，总节点数为 40 * 40。

    spacing : double
        相邻两个节点之间的距离。单位正方形中通常取 spacing = 1.0 / (grid_size - 1)。

返回值：
    Mesh2D
        返回一个完整的网格对象，里面包含：
        1. nodes：每个全局节点的二维坐标。
        2. elements：每个单元由哪些全局节点组成。
        3. incident_elements：每个节点被哪些单元使用。
*/
Mesh2D Mesh2D::UnitSquareTriangularGrid(const int grid_size, const double spacing)
{
	Mesh2D mesh;

	// 实现思路第 1 步：先确定整体网格规模。
	// 有限元里后续所有整体矩阵和整体向量的大小，都由节点数和单元数决定。
	// grid_size x grid_size 的点阵一共有 grid_size^2 个节点。
	mesh.node_count = grid_size * grid_size;

	// 每个正方形网格小块拆成两个 Tri3 三角形单元。
	mesh.element_count = 2 * (grid_size - 1) * (grid_size - 1);
	mesh.vertices_per_element = 3;

	// 实现思路第 2 步：生成规则点阵。
	// 新手要注意：节点编号规则必须始终统一，否则后面的边界识别和矩阵装配会乱。
	// 节点编号规则：(i, j) -> i * grid_size + j。
	// 其中 i 沿 x 方向变化，j 沿 y 方向变化。
	mesh.nodes.resize(mesh.node_count);
	for (int i = 0; i < grid_size; i++) {
		for (int j = 0; j < grid_size; j++)
		{
			mesh.nodes[i * grid_size + j] = Vector2d(i * spacing, j * spacing);
		}
	}

	mesh.elements.resize(mesh.element_count);
	// 实现思路第 3 步：建立“单元 -> 节点”的连接表。
	// 每个小正方形拆成两个三角形。局部节点顺序会影响 Jacobian 行列式符号，
	// 所以后续如果出现单元面积为负，优先检查这里的节点顺序。
	for (int i = 0; i < grid_size - 1; i++) {
		for (int j = 0; j < grid_size - 1; j++)
		{
			int q = (grid_size - 1) * i + j;

			// 把一个正方形小块拆成两个三角形。
			// 局部节点顺序很重要，因为它会影响单元方向和面积符号。
			mesh.elements[2 * q].resize(3);
			mesh.elements[2 * q] << (i + 1) * grid_size + j, (i + 1) * grid_size + j + 1, i * grid_size + j;
			mesh.elements[2 * q + 1].resize(3);
			mesh.elements[2 * q + 1] << i * grid_size + j + 1, i * grid_size + j, (i + 1) * grid_size + j + 1;
		}
	}

	// 实现思路第 4 步：建立“节点 -> 单元”的反向连接表。
	// incident_elements 不是几何必须项，但在把单元向量累加回全局向量时非常方便。
	// 构造反向连接关系：全局节点 -> 与它相连的单元。
	mesh.incident_elements.resize(mesh.node_count);
	for (int e = 0; e < mesh.element_count; e++)
		for (int local_node = 0; local_node < mesh.vertices_per_element; local_node++)
			mesh.incident_elements[mesh.elements[e][local_node]].push_back(Vector2i(e, local_node));

	return mesh;
}

/*
函数作用：
    在单位正方形区域上生成结构化 Quad4 四边形网格。
    Quad4 是四节点双线性四边形单元，后续做二维结构线弹性、平面应力/平面应变时
    很常用，也是面试里比较容易被追问的单元。

输入参数：
    grid_size : int
        每个坐标方向上的节点数量。

    spacing : double
        相邻节点之间的距离。

返回值：
    Mesh2D
        返回包含节点、四边形单元连接关系和 incident_elements 的网格对象。
*/
Mesh2D Mesh2D::UnitSquareQuadrilateralGrid(const int grid_size, const double spacing)
{
	Mesh2D mesh;

	// 实现思路第 1 步：先确定 Quad4 网格规模。
	// 和 Tri3 不同，一个小正方形只对应一个四边形单元，不再拆成两个三角形。
	// 结构化四边形网格中，每个正方形小块对应一个 Quad4 单元。
	mesh.node_count = grid_size * grid_size;
	mesh.element_count = (grid_size - 1) * (grid_size - 1);
	mesh.vertices_per_element = 4;

	// 实现思路第 2 步：节点生成方式和三角形网格完全一致。
	// 理解重点：三角形网格和四边形网格可以共用同一套规则点阵；
	// 真正不同的是 elements 连接关系、形函数和积分方式。
	// 和三角形网格使用相同的节点编号规则。
	mesh.nodes.resize(mesh.node_count);
	for (int i = 0; i < grid_size; i++) {
		for (int j = 0; j < grid_size; j++)
		{
			mesh.nodes[i * grid_size + j] = Vector2d(i * spacing, j * spacing);
		}
	}

	mesh.elements.resize(mesh.element_count);
	// 实现思路第 3 步：每个小正方形直接作为一个 Quad4 单元。
	// Quad4 的局部节点顺序采用逆时针顺序，是为了保证正常情况下 Jacobian 行列式为正。
	for (int i = 0; i < grid_size - 1; i++) {
		for (int j = 0; j < grid_size - 1; j++)
		{
			int e = (grid_size - 1) * i + j;
			mesh.elements[e].resize(4);

			// Quad4 的局部节点顺序采用逆时针：
			//   3 ---- 2
			//   |      |
			//   0 ---- 1
			// 对正常网格来说，逆时针顺序会得到正的 Jacobian 行列式。
			mesh.elements[e] << i * grid_size + j,
				(i + 1) * grid_size + j,
				(i + 1) * grid_size + j + 1,
				i * grid_size + j + 1;
		}
	}

	// 构造反向连接关系，后续装配和节点量累加时会用到。
	mesh.incident_elements.resize(mesh.node_count);
	for (int e = 0; e < mesh.element_count; e++)
		for (int local_node = 0; local_node < mesh.vertices_per_element; local_node++)
			mesh.incident_elements[mesh.elements[e][local_node]].push_back(Vector2i(e, local_node));

	return mesh;
}

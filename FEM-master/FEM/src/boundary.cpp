#include "boundary.h"

#include <algorithm>
#include <cmath>

Boundary::Boundary() : side(BoundarySide::Left), marker(0)
{
}

Boundary::Boundary(const BoundarySide _side, const int _marker) : side(_side), marker(_marker)
{
}

namespace
{
	bool IsOnSide(
		const Vector2d& coo,
		const BoundarySide side,
		const double xmin,
		const double xmax,
		const double ymin,
		const double ymax,
		const double eps)
	{
		// 这里用几何坐标判断边界，而不是用节点编号判断边界。
		// 好处是：只要网格坐标正确，节点编号怎么排都不影响边界识别。
		if (side == BoundarySide::Left)
			return std::abs(coo[0] - xmin) < eps;
		if (side == BoundarySide::Right)
			return std::abs(coo[0] - xmax) < eps;
		if (side == BoundarySide::Bottom)
			return std::abs(coo[1] - ymin) < eps;

		return std::abs(coo[1] - ymax) < eps;
	}
}

Boundary Boundary::FromGeometry(
	const std::vector<Vector2d>& coo,
	const std::vector<VectorXi>& elements,
	const BoundarySide side,
	const double eps,
	const int marker)
{
	Boundary boundary(side, marker);

	if (coo.empty())
		return boundary;

	double xmin = coo[0][0];
	double xmax = coo[0][0];
	double ymin = coo[0][1];
	double ymax = coo[0][1];

	// 第一步：扫描当前网格的几何范围。
	// 对单位正方形来说范围是 [0, 1] x [0, 1]；
	// 但这里不写死 0 和 1，后续换成任意矩形网格时也能继续用。
	for (const Vector2d& node_coo : coo)
	{
		xmin = std::min(xmin, node_coo[0]);
		xmax = std::max(xmax, node_coo[0]);
		ymin = std::min(ymin, node_coo[1]);
		ymax = std::max(ymax, node_coo[1]);
	}

	std::vector<bool> used_nodes(coo.size(), false);

	// 第二步：遍历所有单元的所有边。
	// 一个 Tri3 单元有 3 条边，一个 Quad4 单元有 4 条边；
	// 所以这里不关心单元类型，只用 vertices = element.size() 自动处理。
	for (const VectorXi& element : elements)
	{
		const int vertices = static_cast<int>(element.size());

		for (int local_node = 0; local_node < vertices; local_node++)
		{
			const int next_local_node = (local_node + 1) % vertices;
			const int node_a = element[local_node];
			const int node_b = element[next_local_node];

			// 一条边属于某个几何边界，必须两个端点都在这条边界上。
			// 例如右边界边要求 node_a 和 node_b 的 x 都等于 xmax。
			if (IsOnSide(coo[node_a], side, xmin, xmax, ymin, ymax, eps) &&
				IsOnSide(coo[node_b], side, xmin, xmax, ymin, ymax, eps))
			{
				boundary.edges.push_back(Vector2i(node_a, node_b));

				if (!used_nodes[node_a])
				{
					boundary.nodes.push_back(node_a);
					used_nodes[node_a] = true;
				}

				if (!used_nodes[node_b])
				{
					boundary.nodes.push_back(node_b);
					used_nodes[node_b] = true;
				}
			}
		}
	}

	return boundary;
}

std::vector<bool> Boundary::MarkNodes(const int node_count, const Boundary& boundary)
{
	std::vector<bool> marks(node_count, false);

	// Solver 处理 Dirichlet 条件时通常最方便的是 bool 标记：
	// marks[i] = true 表示第 i 个自由度是已知边界值。
	// Boundary 自己保存的是节点编号列表，这里只是做一次数据格式转换。
	for (const int node : boundary.nodes)
		if (0 <= node && node < node_count)
			marks[node] = true;

	return marks;
}

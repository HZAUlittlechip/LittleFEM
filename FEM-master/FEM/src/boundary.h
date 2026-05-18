#pragma once

#include <vector>

#include <Eigen/Dense>

using Eigen::Vector2d;
using Eigen::Vector2i;
using Eigen::VectorXi;

enum class BoundarySide
{
	Left,
	Right,
	Bottom,
	Top
};

class Boundary
{
public:
	std::vector<Vector2i> edges;		// 边界边数组，每个 Vector2i 保存一条边的两个全局节点编号。
	std::vector<int> nodes;			// 边界节点数组，保存全局节点编号，并且不重复。
	BoundarySide side;				// 当前边界位于几何模型的哪一侧。
	int marker;						// 预留给后续网格文件中的边界标签，例如 loaded_edge / fixed_edge。

	Boundary();
	Boundary(const BoundarySide _side, const int _marker = 0);

	/*
	函数作用：
	    根据节点坐标和单元连接关系，从当前网格中自动识别一侧几何边界。

	传入参数：
	    coo：所有节点的全局坐标。
	    elements：所有单元的全局节点连接关系。
	    side：需要识别的边界侧，例如 Left / Right / Bottom / Top。
	    eps：坐标比较容差，避免浮点数误差导致边界判断失败。
	    marker：边界标签，当前主要用于记录，后续读网格文件时会更有用。

	返回值：
	    Boundary 对象，内部保存边界边 edges 和边界节点 nodes。
	*/
	static Boundary FromGeometry(
		const std::vector<Vector2d>& coo,
		const std::vector<VectorXi>& elements,
		const BoundarySide side,
		const double eps = 1e-12,
		const int marker = 0);

	/*
	函数作用：
	    把 Boundary 中的节点编号转成 bool 标记数组，方便求解器处理 Dirichlet 节点。

	传入参数：
	    node_count：全局节点总数。
	    boundary：需要转换的边界对象。

	返回值：
	    bool 数组，marks[i] = true 表示第 i 个节点属于该边界。
	*/
	static std::vector<bool> MarkNodes(const int node_count, const Boundary& boundary);
};

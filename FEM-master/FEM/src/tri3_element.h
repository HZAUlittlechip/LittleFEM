#pragma once

#include <vector>

#include <Eigen/Dense>

using namespace Eigen;

/*
Tri3Element 表示三节点线性三角形单元。

参考三角形使用局部坐标 (r, s)：
  node 0: (0, 0)
  node 1: (1, 0)
  node 2: (0, 1)

它的形函数为：
  N0 = 1 - r - s
  N1 = r
  N2 = s

Tri3 的特点是 dN/dr 和 dN/ds 都是常数。因此它非常适合作为第一个
学习的有限元单元，因为单元刚度矩阵的计算会比高阶单元或四边形
单元简单很多。
*/
class Tri3Element
{
public:
	// 计算参考三角形中某一点的形函数值 [N0, N1, N2]。
	static Vector3d ShapeFunction(const Vector2d& local_coo)
	{
		Vector3d N;
		N[0] = 1.0 - local_coo[0] - local_coo[1];
		N[1] = local_coo[0];
		N[2] = local_coo[1];
		return N;
	}

	// 二节点边界线单元的线性形函数，局部坐标 t 的范围是 [0, 1]。
	static Vector2d LineShapeFunction(const double local_coo)
	{
		Vector2d Nl;
		Nl[0] = 1.0 - local_coo;
		Nl[1] = local_coo;
		return Nl;
	}

	// 返回形函数对参考坐标 (r, s) 的导数。
	static std::vector<Vector2d> DShapeFunction()
	{
		std::vector<Vector2d> dN(3);
		dN[0] = Vector2d(-1.0, -1.0);
		dN[1] = Vector2d(1.0, 0.0);
		dN[2] = Vector2d(0.0, 1.0);
		return dN;
	}
};

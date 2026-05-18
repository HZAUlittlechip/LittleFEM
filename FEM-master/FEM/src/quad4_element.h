#pragma once

#include <cmath>
#include <vector>

#include <Eigen/Dense>

using namespace Eigen;

/*
Quad4Element 表示四节点双线性四边形单元。

参考正方形使用自然坐标 (xi, eta)，二者范围都是 [-1, 1]：

  node 3 (-1,  1) ---- node 2 ( 1,  1)
        |                    |
        |                    |
  node 0 (-1, -1) ---- node 1 ( 1, -1)

和 Tri3 不同，Quad4 的形函数导数不是常数。
实际计算单元刚度时，通常在高斯积分点上计算形函数导数，
再用 Jacobian 矩阵把导数从自然坐标 (xi, eta) 转换到物理坐标 (x, y)。
*/
class Quad4Element
{
public:
	// 计算自然坐标 (xi, eta) 处的形函数值 [N0, N1, N2, N3]。
	static Vector4d ShapeFunction(const Vector2d& local_coo)
	{
		const double xi = local_coo[0];
		const double eta = local_coo[1];

		Vector4d N;
		N[0] = 0.25 * (1.0 - xi) * (1.0 - eta);
		N[1] = 0.25 * (1.0 + xi) * (1.0 - eta);
		N[2] = 0.25 * (1.0 + xi) * (1.0 + eta);
		N[3] = 0.25 * (1.0 - xi) * (1.0 + eta);
		return N;
	}

	// 返回形函数对自然坐标的导数：
	// dN[i][0] = dNi/dxi，dN[i][1] = dNi/deta。
	static std::vector<Vector2d> DShapeFunction(const Vector2d& local_coo)
	{
		const double xi = local_coo[0];
		const double eta = local_coo[1];

		std::vector<Vector2d> dN(4);
		dN[0] = Vector2d(-0.25 * (1.0 - eta), -0.25 * (1.0 - xi));
		dN[1] = Vector2d(0.25 * (1.0 - eta), -0.25 * (1.0 + xi));
		dN[2] = Vector2d(0.25 * (1.0 + eta), 0.25 * (1.0 + xi));
		dN[3] = Vector2d(-0.25 * (1.0 + eta), 0.25 * (1.0 - xi));
		return dN;
	}

	// 双线性 Quad4 单元常用的 2x2 高斯积分点。
	static std::vector<Vector2d> GaussPoints2x2()
	{
		const double a = 1.0 / std::sqrt(3.0);
		return {
			Vector2d(-a, -a),
			Vector2d(a, -a),
			Vector2d(a, a),
			Vector2d(-a, a)
		};
	}

	// 在参考正方形 [-1, 1]^2 上，2x2 高斯积分的权重都为 1.0。
	static std::vector<double> GaussWeights2x2()
	{
		return { 1.0, 1.0, 1.0, 1.0 };
	}
};

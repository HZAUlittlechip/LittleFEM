#pragma once

#include <Eigen/Dense>
#include <vector>
using namespace Eigen;

class T3Element
{
public:
	// 计算三角形单元某点的形函数值 [N0, N1, N2]
	static Vector3d ShapeFunction(const Vector2d& local_coo){
		Vector3d N;
		N[0] = 1.0 - local_coo[0] - local_coo[1];
		N[1] = local_coo[0];
		N[2] = local_coo[1];
		return N;
	}

	// 处理边界情况的二节点边界线单元的线性形函数，局部坐标t的范围是[0, 1]
	static Vector2d LineShapeFunction(const double local_coo){
		Vector2d Nl;
		Nl[0] = 1 - local_coo;
		Nl[1] = local_coo;
		return Nl;
	}

	// 计算形函数导数
	static std::vector<Vector2d> DShapeFunction(){
		std::vector<Vector2d> dN(3);  
		dN[0] = Vector2d(-1.0, -1.0);
		dN[1] = Vector2d(1.0, 0.0);
		dN[2] = Vector2d(0.0, 1.0);
	}
};
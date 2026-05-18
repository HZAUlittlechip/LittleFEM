#include "loads.h"

/* -----------------------------------------------------------------------
|							 INTERNAL FORCES							 |
----------------------------------------------------------------------- */

/*
函数作用：
    返回 Poisson 方程中的体力项/源项 f(x, y)。

传入参数：
    coo：当前积分点的物理坐标。

返回值：
    当前积分点处的源项数值。
*/
double Loads::InternalForce(const Vector2d& coo)
{
	// 这个函数只给出源项公式；真正进入全局右端项之前，
	// 还要在 Assembler::Tri3InternalForce 中做 ∫ N^T f dOmega。
	// Poisson 方程中的体力/源项 f(x, y)。
	// 当前形式是一个解析算例，方便和理论解或后处理结果对照。
	double force_f = 4 * double(PI) * sin(2 * double(PI) * coo[0]) * cos(2 * double(PI) * coo[1]);

	return force_f;
}

/*
函数作用：
    返回 Heat 方程中的时间相关热源项 f(x, y, t)。

传入参数：
    coo：当前积分点的物理坐标。
    tn：当前时间。

返回值：
    当前积分点和当前时间下的热源项数值。
*/
double Loads::InternalForce(const Vector2d& coo, const double tn)
{
	// 当前公式暂时没有显式使用 tn，但接口保留时间参数；
	// 以后加入周期热源、移动热源或时变载荷时，不需要改求解器主流程。
	// Heat 方程中的时间相关体力/热源项 f(x, y, t)。
	// 当前实现里 tn 暂时没有参与公式，但接口已经预留了时间参数。
	double force_f = 4 * double(PI) * sin(double(PI) * coo[0]) * sin(double(PI) * coo[1]);

	return force_f;
}



/* -----------------------------------------------------------------------
|							NEUMANN FORCES								 |
----------------------------------------------------------------------- */

/*
函数作用：
    返回 Poisson 方程中某个边界积分点的 Neumann 法向通量。

传入参数：
    coo：边界积分点的物理坐标。
    normal：当前边界边的单位外法向量。

返回值：
    g dot n，即法向通量。
*/
double Loads::NeumannForce(const Vector2d& coo, const Vector2d& normal)
{
	// 在二维问题里，边界通量 g 可以先写成向量形式；
	// 但 Neumann 条件真正需要的是穿过边界的法向分量，所以要计算 g dot normal。
	// Poisson 方程中的 Neumann 边界通量。
	// force_g 是一个向量通量，点乘 normal 后得到边界法向通量。
	Vector2d force_g = Vector2d(double(PI)/5.0 * cos(2 * double(PI) * coo[0]), sin(2 * double(PI) * coo[1]));

	return force_g.dot(normal);
}

/*
函数作用：
    返回 Heat 方程中某个边界积分点的时变 Neumann 通量。

传入参数：
    coo：边界积分点物理坐标。
    normal：当前边界边单位外法向量。
    tn：当前时间。

返回值：
    当前时间下的法向热流/边界通量。
*/
double Loads::NeumannForce(const Vector2d& coo, const Vector2d& normal, const double tn)
{
	// 当前算例只在 t < 2 且 x = 1 的右边界施加非零通量。
	// 这能帮助理解“时变边界条件”如何进入瞬态求解器。
	// Heat 方程中的时间相关 Neumann 边界通量。
	// 当前算例只在 t < 2 且 x = 1 的右边界施加载荷。
	Vector2d force_g;

	if (tn < 2)
		force_g = Vector2d(2 * double(PI) * sin(2 * double(PI) * coo[1]), 2 * double(PI) * sin(2 * double(PI) * coo[1]));
	else
		force_g = Vector2d(0, 0);

	if (coo[0] == 1)
		return 4.0 * force_g.dot(normal);
	else
		return 0.0;
}



/* -----------------------------------------------------------------------
|							DIRICHLET FORCES							 |
----------------------------------------------------------------------- */

/*
函数作用：
    返回 Poisson 方程的 Dirichlet 边界值。

传入参数：
    coo：Dirichlet 边界节点坐标。

返回值：
    该节点应该被强制赋予的解值。
*/
double Loads::DirichletValue(const Vector2d& coo)
{
	// Poisson 方程的 Dirichlet 边界值 u_D(x, y)。
	double value_d = cos(2 * double(PI) * coo[0]) * cos(2 * double(PI) * coo[1]);

	return value_d; 
}

/*
函数作用：
    返回 Heat 方程中随时间变化的 Dirichlet 边界值。

传入参数：
    coo：边界节点坐标，当前公式没有用到空间坐标。
    tn：当前时间。

返回值：
    当前时间层的给定温度/场变量值。
*/
double Loads::DirichletValue(const Vector2d& coo, const double tn)
{
	// Heat 方程的时间相关 Dirichlet 边界值 u_D(t)。
	return 4.0 * cos(2 * double(PI) * tn);
}

/*
函数作用：
    返回 Heat 方程中 Dirichlet 边界值对时间的导数。

传入参数：
    coo：边界节点坐标，当前公式没有使用。
    tn：当前时间。

返回值：
    du_D / dt。
*/
double Loads::DtDirichletValue(const Vector2d& coo, const double tn)
{
	// 瞬态热传导里有质量矩阵 M 和时间导数项。
	// 如果 Dirichlet 边界值随时间变化，右端项会出现和 du_D/dt 相关的修正。
	// Heat 方程中 Dirichlet 边界值对时间的导数 du_D/dt。
	// 瞬态问题处理非齐次 Dirichlet 边界时会用到这个量。
	return -8.0 * double(PI) * sin(2 * double(PI) * tn);
}


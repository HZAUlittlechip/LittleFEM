#include "assembler.h"

Matrix3d Assembler::Tri3Stiffness(const std::vector<Vector2d>& vertices_coo, const double coefficient)
{
	// 数学形式：Ke_ij = ∫ grad(N_i) · coefficient · grad(N_j) dOmega。
	// Tri3 的形函数梯度在单元内是常数，所以面积积分可以直接化成矩阵乘法。
	std::vector<Vector2d> dN = Tri3Element::DShapeFunction();

	// Dm 描述参考三角形到真实三角形的坐标映射。
	// Dm_inverse 用于把参考坐标下的导数转换到物理坐标。
	Matrix2d Dm;
	Dm << vertices_coo[1][0] - vertices_coo[0][0], vertices_coo[2][0] - vertices_coo[0][0],
		  vertices_coo[1][1] - vertices_coo[0][1], vertices_coo[2][1] - vertices_coo[0][1];
	Matrix2d Dm_inverse = Dm.inverse();

	// B 中合并了坐标变换和面积积分权重。
	Matrix2d B = Dm_inverse * Dm_inverse.transpose() * Dm.determinant() / 2.0;

	Matrix3d element_stiffness;
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++)
			element_stiffness(i, j) = dN[i].transpose() * B * dN[j];

	return coefficient * element_stiffness;
}

Matrix3d Assembler::Tri3Mass(const std::vector<Vector2d>& vertices_coo, const double rho, const double capacity)
{
	// 数学形式：Me_ij = ∫ rho * c * N_i * N_j dOmega。
	// 质量矩阵表示瞬态问题中场变量随时间变化的“容量”。
	const double area = 0.5;
	std::vector<Vector2d> mids_iso = {
		Vector2d(0.5, 0.0),
		Vector2d(0.5, 0.5),
		Vector2d(0.0, 0.5)
	};
	std::vector<Vector3d> N_iso = {
		Tri3Element::ShapeFunction(mids_iso[0]),
		Tri3Element::ShapeFunction(mids_iso[1]),
		Tri3Element::ShapeFunction(mids_iso[2])
	};

	Matrix2d Dm;
	Dm << vertices_coo[1][0] - vertices_coo[0][0], vertices_coo[2][0] - vertices_coo[0][0],
		  vertices_coo[1][1] - vertices_coo[0][1], vertices_coo[2][1] - vertices_coo[0][1];
	const double Dm_det = Dm.determinant();

	Matrix3d element_mass;
	element_mass.setZero();
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++)
			for (int k = 0; k < 3; k++)
				element_mass(i, j) += N_iso[i][k] * N_iso[j][k];

	element_mass *= (Dm_det * area / 3.0) * rho * capacity;
	return element_mass;
}

Vector3d Assembler::Tri3InternalForce(const std::vector<Vector2d>& vertices_coo, Loads& loads)
{
	const double area = 0.5;
	std::vector<Vector2d> mids_iso = {
		Vector2d(0.5, 0.0),
		Vector2d(0.5, 0.5),
		Vector2d(0.0, 0.5)
	};
	std::vector<Vector3d> N_iso = {
		Tri3Element::ShapeFunction(mids_iso[0]),
		Tri3Element::ShapeFunction(mids_iso[1]),
		Tri3Element::ShapeFunction(mids_iso[2])
	};

	std::vector<Vector2d> mids_global(3);
	for (int i = 0; i < 3; i++)
	{
		mids_global[i].setZero();
		for (int j = 0; j < 3; j++)
			mids_global[i] += N_iso[i][j] * vertices_coo[j];
	}

	Matrix2d Dm;
	Dm << vertices_coo[1][0] - vertices_coo[0][0], vertices_coo[2][0] - vertices_coo[0][0],
		  vertices_coo[1][1] - vertices_coo[0][1], vertices_coo[2][1] - vertices_coo[0][1];
	const double Dm_det = Dm.determinant();

	// 连续体力 f(x, y) 通过 ∫ N^T f dOmega 转换成三个节点上的等效节点力。
	Vector3d element_internal_force;
	element_internal_force.setZero();
	for (int i = 0; i < 3; i++)
		element_internal_force += N_iso[i] * loads.InternalForce(mids_global[i]) * area / 3.0;
	element_internal_force *= Dm_det;

	return element_internal_force;
}

Vector3d Assembler::Tri3InternalForce(const std::vector<Vector2d>& vertices_coo, Loads& loads, const double tn)
{
	const double area = 0.5;
	std::vector<Vector2d> mids_iso = {
		Vector2d(0.5, 0.0),
		Vector2d(0.5, 0.5),
		Vector2d(0.0, 0.5)
	};
	std::vector<Vector3d> N_iso = {
		Tri3Element::ShapeFunction(mids_iso[0]),
		Tri3Element::ShapeFunction(mids_iso[1]),
		Tri3Element::ShapeFunction(mids_iso[2])
	};

	std::vector<Vector2d> mids_global(3);
	for (int i = 0; i < 3; i++)
	{
		mids_global[i].setZero();
		for (int j = 0; j < 3; j++)
			mids_global[i] += N_iso[i][j] * vertices_coo[j];
	}

	Matrix2d Dm;
	Dm << vertices_coo[1][0] - vertices_coo[0][0], vertices_coo[2][0] - vertices_coo[0][0],
		  vertices_coo[1][1] - vertices_coo[0][1], vertices_coo[2][1] - vertices_coo[0][1];
	const double Dm_det = Dm.determinant();

	Vector3d element_internal_force;
	element_internal_force.setZero();
	for (int i = 0; i < 3; i++)
		element_internal_force += N_iso[i] * loads.InternalForce(mids_global[i], tn) * area / 3.0;
	element_internal_force *= Dm_det;

	return element_internal_force;
}

Vector2d Assembler::LineNeumannForce(const std::vector<Vector2d>& vertices_coo, Loads& loads)
{
	const double length = Vector2d(vertices_coo[1] - vertices_coo[0]).norm();
	std::vector<double> pts_iso = { -1 / sqrt(3.0), 1 / sqrt(3.0) };
	for (auto& pt : pts_iso)
		pt = 0.5 * pt + 0.5;
	std::vector<double> weights = { 0.5, 0.5 };
	std::vector<Vector2d> N_iso_line = {
		Tri3Element::LineShapeFunction(pts_iso[0]),
		Tri3Element::LineShapeFunction(pts_iso[1])
	};

	std::vector<Vector2d> pts_global(2);
	for (int i = 0; i < 2; i++)
	{
		pts_global[i].setZero();
		for (int j = 0; j < 2; j++)
			pts_global[i] += N_iso_line[i][j] * vertices_coo[j];
	}

	Vector2d normal = Vector2d(-vertices_coo[1][1] + vertices_coo[0][1],
		vertices_coo[1][0] - vertices_coo[0][0]).normalized();

	Vector2d element_neumann_force;
	element_neumann_force.setZero();
	for (int i = 0; i < 2; i++)
		element_neumann_force += weights[i] * N_iso_line[i] * loads.NeumannForce(pts_global[i], normal);
	element_neumann_force *= length;

	return element_neumann_force;
}

Vector2d Assembler::LineNeumannForce(const std::vector<Vector2d>& vertices_coo, Loads& loads, const double tn)
{
	const double length = Vector2d(vertices_coo[1] - vertices_coo[0]).norm();
	std::vector<double> pts_iso = { -1 / sqrt(3.0), 1 / sqrt(3.0) };
	for (auto& pt : pts_iso)
		pt = 0.5 * pt + 0.5;
	std::vector<double> weights = { 0.5, 0.5 };
	std::vector<Vector2d> N_iso_line = {
		Tri3Element::LineShapeFunction(pts_iso[0]),
		Tri3Element::LineShapeFunction(pts_iso[1])
	};

	std::vector<Vector2d> pts_global(2);
	for (int i = 0; i < 2; i++)
	{
		pts_global[i].setZero();
		for (int j = 0; j < 2; j++)
			pts_global[i] += N_iso_line[i][j] * vertices_coo[j];
	}

	Vector2d normal = Vector2d(-vertices_coo[1][1] + vertices_coo[0][1],
		vertices_coo[1][0] - vertices_coo[0][0]).normalized();

	Vector2d element_neumann_force;
	element_neumann_force.setZero();
	for (int i = 0; i < 2; i++)
		element_neumann_force += weights[i] * N_iso_line[i] * loads.NeumannForce(pts_global[i], normal, tn);
	element_neumann_force *= length;

	return element_neumann_force;
}

SparseMatrix<double> Assembler::AssemblePoissonStiffness(
	const int node_count,
	const int element_count,
	const int vertices_per_element,
	const std::vector<Vector2d>& nodes,
	const std::vector<VectorXi>& elements,
	const std::vector<std::vector<Vector2i>>& incident_elements,
	const std::vector<bool>& dirichlet_nodes,
	Loads& loads,
	VectorXd& global_dirichlet_force)
{
	std::vector<Triplet<double>> global_entries;
	std::vector<Vector3d> elements_dirichlet_force(element_count);

	#pragma omp parallel
	{
		std::vector<Triplet<double>> global_entries_private;

		#pragma omp for nowait
		for (int e = 0; e < element_count; e++)
		{
			std::vector<Vector2d> vertices_coo(vertices_per_element);
			for (int i = 0; i < vertices_per_element; i++)
				vertices_coo[i] = nodes[elements[e][i]];

			Matrix3d element_stiffness = Tri3Stiffness(vertices_coo);

			for (int i = 0; i < vertices_per_element; i++)
			{
				if (!dirichlet_nodes[elements[e][i]])
				{
					for (int j = 0; j < vertices_per_element; j++)
					{
						if (!dirichlet_nodes[elements[e][j]])
							global_entries_private.push_back(Triplet<double>(elements[e][i], elements[e][j], element_stiffness(i, j)));
						else
							elements_dirichlet_force[e][i] += element_stiffness(i, j) * loads.DirichletValue(nodes[elements[e][j]]);
					}
				}
				else
					global_entries_private.push_back(Triplet<double>(elements[e][i], elements[e][i], 1.0 / incident_elements[elements[e][i]].size()));
			}
		}

		#pragma omp critical
		global_entries.insert(global_entries.end(), global_entries_private.begin(), global_entries_private.end());
	}

	SparseMatrix<double> global_stiffness(node_count, node_count);
	global_stiffness.setFromTriplets(global_entries.begin(), global_entries.end());

	global_dirichlet_force.setZero(node_count);
	#pragma omp parallel for
	for (int i = 0; i < node_count; i++)
		for (size_t j = 0; j < incident_elements[i].size(); j++)
			global_dirichlet_force[i] += elements_dirichlet_force[incident_elements[i][j][0]][incident_elements[i][j][1]];

	return global_stiffness;
}

SparseMatrix<double, RowMajor> Assembler::AssembleHeatStiffness(
	const int node_count,
	const int element_count,
	const int vertices_per_element,
	const std::vector<Vector2d>& nodes,
	const std::vector<VectorXi>& elements,
	const std::vector<bool>& dirichlet_nodes,
	const double conductivity)
{
	std::vector<Triplet<double>> global_entries;

	#pragma omp parallel
	{
		std::vector<Triplet<double>> global_entries_private;

		#pragma omp for nowait
		for (int e = 0; e < element_count; e++)
		{
			std::vector<Vector2d> vertices_coo(vertices_per_element);
			for (int i = 0; i < vertices_per_element; i++)
				vertices_coo[i] = nodes[elements[e][i]];

			Matrix3d element_stiffness = Tri3Stiffness(vertices_coo, conductivity);

			for (int i = 0; i < vertices_per_element; i++)
				if (!dirichlet_nodes[elements[e][i]])
					for (int j = 0; j < vertices_per_element; j++)
						global_entries_private.push_back(Triplet<double>(elements[e][i], elements[e][j], element_stiffness(i, j)));
		}

		#pragma omp critical
		global_entries.insert(global_entries.end(), global_entries_private.begin(), global_entries_private.end());
	}

	SparseMatrix<double, RowMajor> global_stiffness(node_count, node_count);
	global_stiffness.setFromTriplets(global_entries.begin(), global_entries.end());
	global_stiffness.makeCompressed();
	return global_stiffness;
}

SparseMatrix<double, RowMajor> Assembler::AssembleHeatMass(
	const int node_count,
	const int element_count,
	const int vertices_per_element,
	const std::vector<Vector2d>& nodes,
	const std::vector<VectorXi>& elements,
	const std::vector<std::vector<Vector2i>>& incident_elements,
	const std::vector<bool>& dirichlet_nodes,
	const double rho,
	const double capacity)
{
	std::vector<Triplet<double>> global_entries;

	#pragma omp parallel
	{
		std::vector<Triplet<double>> global_entries_private;

		#pragma omp for nowait
		for (int e = 0; e < element_count; e++)
		{
			std::vector<Vector2d> vertices_coo(vertices_per_element);
			for (int i = 0; i < vertices_per_element; i++)
				vertices_coo[i] = nodes[elements[e][i]];

			Matrix3d element_mass = Tri3Mass(vertices_coo, rho, capacity);

			for (int i = 0; i < vertices_per_element; i++)
			{
				if (!dirichlet_nodes[elements[e][i]])
					for (int j = 0; j < vertices_per_element; j++)
						global_entries_private.push_back(Triplet<double>(elements[e][i], elements[e][j], element_mass(i, j)));
				else
					global_entries_private.push_back(Triplet<double>(elements[e][i], elements[e][i], 1.0 / incident_elements[elements[e][i]].size()));
			}
		}

		#pragma omp critical
		global_entries.insert(global_entries.end(), global_entries_private.begin(), global_entries_private.end());
	}

	SparseMatrix<double, RowMajor> global_mass(node_count, node_count);
	global_mass.setFromTriplets(global_entries.begin(), global_entries.end());
	global_mass.makeCompressed();
	return global_mass;
}

VectorXd Assembler::AssembleInternalForce(
	const int node_count,
	const int element_count,
	const int vertices_per_element,
	const std::vector<Vector2d>& nodes,
	const std::vector<VectorXi>& elements,
	const std::vector<std::vector<Vector2i>>& incident_elements,
	Loads& loads)
{
	VectorXd global_internal_force(node_count);
	global_internal_force.setZero();
	std::vector<Vector3d> elements_internal_force(element_count);

	#pragma omp parallel for
	for (int e = 0; e < element_count; e++)
	{
		std::vector<Vector2d> vertices_coo(vertices_per_element);
		for (int i = 0; i < vertices_per_element; i++)
			vertices_coo[i] = nodes[elements[e][i]];

		elements_internal_force[e] = Tri3InternalForce(vertices_coo, loads);
	}

	#pragma omp parallel for
	for (int i = 0; i < node_count; i++)
		for (size_t j = 0; j < incident_elements[i].size(); j++)
			global_internal_force[i] += elements_internal_force[incident_elements[i][j][0]][incident_elements[i][j][1]];

	return global_internal_force;
}

VectorXd Assembler::AssembleInternalForce(
	const int node_count,
	const int element_count,
	const int vertices_per_element,
	const std::vector<Vector2d>& nodes,
	const std::vector<VectorXi>& elements,
	const std::vector<std::vector<Vector2i>>& incident_elements,
	Loads& loads,
	const double tn)
{
	VectorXd global_internal_force(node_count);
	global_internal_force.setZero();
	std::vector<Vector3d> elements_internal_force(element_count);

	#pragma omp parallel for
	for (int e = 0; e < element_count; e++)
	{
		std::vector<Vector2d> vertices_coo(vertices_per_element);
		for (int i = 0; i < vertices_per_element; i++)
			vertices_coo[i] = nodes[elements[e][i]];

		elements_internal_force[e] = Tri3InternalForce(vertices_coo, loads, tn);
	}

	#pragma omp parallel for
	for (int i = 0; i < node_count; i++)
		for (size_t j = 0; j < incident_elements[i].size(); j++)
			global_internal_force[i] += elements_internal_force[incident_elements[i][j][0]][incident_elements[i][j][1]];

	return global_internal_force;
}

VectorXd Assembler::AssembleNeumannForce(
	const int node_count,
	const std::vector<Vector2d>& nodes,
	const std::vector<Vector2i>& neumann_edges,
	Loads& loads)
{
	VectorXd global_neumann_force(node_count);
	global_neumann_force.setZero();

	for (size_t e = 0; e < neumann_edges.size(); e++)
	{
		std::vector<Vector2d> vertices_coo(2);
		for (int i = 0; i < 2; i++)
			vertices_coo[i] = nodes[neumann_edges[e][i]];

		Vector2d element_neumann_force = LineNeumannForce(vertices_coo, loads);

		for (int i = 0; i < 2; i++)
			global_neumann_force[neumann_edges[e][i]] += element_neumann_force[i];
	}

	return global_neumann_force;
}

VectorXd Assembler::AssembleNeumannForce(
	const int node_count,
	const std::vector<Vector2d>& nodes,
	const std::vector<Vector2i>& neumann_edges,
	Loads& loads,
	const double tn)
{
	VectorXd global_neumann_force(node_count);
	global_neumann_force.setZero();

	for (size_t e = 0; e < neumann_edges.size(); e++)
	{
		std::vector<Vector2d> vertices_coo(2);
		for (int i = 0; i < 2; i++)
			vertices_coo[i] = nodes[neumann_edges[e][i]];

		Vector2d element_neumann_force = LineNeumannForce(vertices_coo, loads, tn);

		for (int i = 0; i < 2; i++)
			global_neumann_force[neumann_edges[e][i]] += element_neumann_force[i];
	}

	return global_neumann_force;
}


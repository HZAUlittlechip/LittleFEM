#pragma once

#include <chrono>
#include <iomanip>
#include <iostream>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>

#include "constants.h"
#include "assembler.h"
#include "boundary.h"
#include "loads.h"
#include "mesh2d.h"
#include "tri3_element.h"


class PoissonSolver
{
public:

	/* Data */
	int Nn;													// Number of nodes
	int Ne;													// Number of elements
	int Nv;													// Number of vertices per elements
	std::vector<Vector2d> nodes_coo;						// Node coordinates
	std::vector<VectorXi> mesh;								// Mesh connectivity
	std::vector<std::vector<Vector2i>> incident_elements;	// For each nodes, corresponding position in the incident element vectors

	Loads loads;
	Boundary dirichlet_boundary;
	std::vector<Vector2i> neumann_edges;
	std::vector<bool> dirichlet_nodes;

	SparseMatrix<double> global_stiffness;
	VectorXd global_internal_force;
	VectorXd global_dirichlet_force;
	VectorXd global_neumann_force;
	VectorXd global_force;

	VectorXd sol;
	
	bool verbose;
	double time_global_stiffness;
	double time_global_internal_force;
	double time_global_neumann_force;
	double time_global_force;
	double time_solve;


	
	/* Constructors */
	PoissonSolver(const bool _verbose = true);
	~PoissonSolver() {}



	/* Functions */
	void GlobalStiffness();

	void GlobalInternalForce();

	void GlobalNeumannForce();

	void FEMSolver();
};


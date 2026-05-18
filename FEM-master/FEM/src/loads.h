#pragma once

#include <vector>

#include <Eigen/Dense>

#include "constants.h"


class Loads
{
public:

	/* Constructors */
	Loads() {};
	~Loads() {};



	/* Functions */
	double InternalForce(const Vector2d& coo);
	double InternalForce(const Vector2d& coo, const double tn);

	double NeumannForce(const Vector2d& coo, const Vector2d& normal);
	double NeumannForce(const Vector2d& coo, const Vector2d& normal, const double tn);

	double DirichletValue(const Vector2d& coo);
	double DirichletValue(const Vector2d& coo, const double tn);
	double DtDirichletValue(const Vector2d& coo, const double tn);
};

#ifndef MANIFOLD_FACTORY_H
#define MANIFOLD_FACTORY_H

#include "ROPTLIB.h"
#include "ManifoldOptimException.h"

using namespace ROPTLIB;

class ManifoldFactory
{
public:
	static Manifold* GetManifold(const std::string& name, integer n, integer m, integer p = 1);
};

#endif


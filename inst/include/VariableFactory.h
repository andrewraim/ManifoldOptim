#ifndef MANIFOLD_OPTIM_VARIABLE_FACTORY_H
#define MANIFOLD_OPTIM_VARIABLE_FACTORY_H

#include "ROPTLIB.h"
#include "ManifoldOptimException.h"

using namespace ROPTLIB;

class VariableFactory
{
public:
	static Element* GetVariable(const std::string& name, integer n, integer m, integer p = 1);
};

#endif



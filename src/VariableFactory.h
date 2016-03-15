#ifndef VARIABLE_FACTORY_H
#define VARIABLE_FACTORY_H

#include "Util.h"
#include "Manifolds/Stiefel/StieVariable.h"
#include "Manifolds/Sphere/SphereVariable.h"
#include "Manifolds/SPDTensor/SPDTVariable.h"
#include "Manifolds/L2Sphere/L2SphereVariable.h"
#include "Manifolds/OrthGroup/OrthGroupVariable.h"
#include "Manifolds/CpxNStQOrth/CSOVariable.h"
#include "Manifolds/Euclidean/EucVariable.h"
#include "Manifolds/PreShapeCurves/PSCVariable.h"
#include "Manifolds/LowRank/LowRankVariable.h"
#include "Manifolds/Grassmann/GrassVariable.h"
#include "Manifolds/SPDVariable.h"
#include "Manifolds/SPDManifold/SPDVariable.h"
#include "Manifolds/Oblique/ObliqueVariable.h"
#include "def.h"

using namespace ROPTLIB;

class VariableFactory
{
public:
	static Element* GetVariable(const std::string& name, integer n, integer m, integer p = 1);
};

#endif



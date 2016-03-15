#ifndef MANIFOLD_FACTORY_H
#define MANIFOLD_FACTORY_H

#include "Util.h"
#include "Rcpp.h"
#include "Manifolds/Manifold.h"
#include "Manifolds/Stiefel/Stiefel.h"
#include "Manifolds/Sphere/Sphere.h"
#include "Manifolds/ProductManifold.h"
#include "Manifolds/L2Sphere/L2Sphere.h"
#include "Manifolds/OrthGroup/OrthGroup.h"
#include "Manifolds/CpxNStQOrth/CpxNStQOrth.h"
#include "Manifolds/Euclidean/Euclidean.h"
#include "Manifolds/PreShapeCurves/PreShapeCurves.h"
#include "Manifolds/SPDVector.h"
#include "Manifolds/LowRank/LowRank.h"
#include "Manifolds/Grassmann/Grassmann.h"
#include "Manifolds/SPDManifold.h"
#include "Manifolds/Manifold.h"
#include "Manifolds/SPDManifold/SPDManifold.h"
#include "Manifolds/LinearOPE.h"
#include "Manifolds/Oblique/Oblique.h"
#include "Manifolds/ProductElement.h"
#include "def.h"

using namespace ROPTLIB;

class ManifoldFactory
{
public:
	static Manifold* GetManifold(const std::string& name, integer n, integer m, integer p = 1);
};

#endif



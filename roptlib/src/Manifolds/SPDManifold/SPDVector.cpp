
#include "SPDVector.h"

SPDVector::SPDVector(integer row, integer col)
{
	Element::Initialization(2, row, col);
};

SPDVector *SPDVector::ConstructEmpty(void) const
{
	return new SPDVector(size[0], size[1]);
};

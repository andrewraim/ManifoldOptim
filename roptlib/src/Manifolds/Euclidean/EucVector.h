/*
This file defines the class of a point on the tangent space of the Euclidean space.

SmartSpace --> Element --> EucVector

---- WH
*/

#ifndef EUCVECTOR_H
#define EUCVECTOR_H

#include "Element.h"
#include <new>
#include <iostream>
#include "def.h"

class EucVector : public Element{
public:
	/*Construct an empty vector on the Euclidean space with only size information. */
	EucVector(integer r, integer c = 1, integer n = 1);

	/*Create an object of EucVector with same size as this EucVector.*/
	virtual EucVector *ConstructEmpty(void) const;
};

#endif // end of EUCVECTOR_H

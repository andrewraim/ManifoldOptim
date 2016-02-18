
#ifndef RSD_H
#define RSD_H

#include "SolversLS.h"
#include "def.h"

class RSD : public SolversLS{
public:
	RSD(const Problem *prob, const Variable *initialx);
	virtual void SetProbX(const Problem *prob, const Variable *initialx);
	virtual void SetDefaultParams();
protected:
	virtual void GetSearchDir();
	virtual void InitialStepSize();
};

#endif // end of RSD_H

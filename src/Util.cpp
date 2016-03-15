#include "Util.h"

void CopyFrom(SmartSpace* s, const arma::mat& x)
{
	size_t n = x.n_rows;
	size_t p = x.n_cols;

	double* sptr = s->ObtainWriteEntireData();
	for (integer i = 0; i < n; ++i) {
		for (integer j = 0; j < p; ++j) {
			sptr[COLM(i, j, n)] = x(i,j);
		}
	}
}

void CopyFrom(arma::mat& x, const SmartSpace* s)
{
	size_t n = x.n_rows;
	size_t p = x.n_cols;

	const double* sptr = s->ObtainReadData();
	for (integer i = 0; i < n; ++i) {
		for (integer j = 0; j < p; ++j) {
			x(i,j) = sptr[COLM(i, j, n)];
		}
	}
}

void CopyFrom(SmartSpace* s, const NumericMatrix& x)
{
	size_t n = x.nrow();
	size_t p = x.ncol();

	double* sptr = s->ObtainWriteEntireData();
	for (integer i = 0; i < n; ++i) {
		for (integer j = 0; j < p; ++j) {
			sptr[COLM(i, j, n)] = x(i,j);
		}
	}
}

void CopyFrom(NumericMatrix& x, const SmartSpace* s)
{
	size_t n = x.nrow();
	size_t p = x.ncol();

	const double* sptr = s->ObtainReadData();
	for (integer i = 0; i < n; ++i) {
		for (integer j = 0; j < p; ++j) {
			x(i,j) = sptr[COLM(i, j, n)];
		}
	}
}

void CopyFrom(SmartSpace* s, const NumericVector& x)
{
	size_t n = x.size();
	double* sptr = s->ObtainWriteEntireData();
	for (integer i = 0; i < n; ++i) {
		sptr[i] = x(i);
	}
}

void CopyFrom(NumericVector& x, const SmartSpace* s)
{
	size_t n = x.size();
	const double* sptr = s->ObtainReadData();
	for (integer i = 0; i < n; ++i) {
		x(i) = sptr[i];
	}
}

List ExtractElements(const SmartSpace* s)
{
	integer nn = s->Getlength();
	integer ndim = s->Getls();
	const integer* sizes = s->Getsize();
	const double* sptr = s->ObtainReadData();

	Rcpp::IntegerVector ds(ndim);
	for (integer i = 0; i < ndim; ++i) {
		ds(i) = sizes[i];
	}

	Rcpp::Dimension dim(ds);
	Rcpp::NumericVector arr(dim);
	
	for (integer i = 0; i < nn; ++i) {
		arr(i) = sptr[i];
	}

	return Rcpp::List::create(arr);
}

List ExtractElements(const ProductElement* s)
{
	integer nElem = s->GetNumofElement();
	List ret(nElem);

	for (int i = 0; i < nElem; i++) {
		const Element* el = s->GetElement(i);
		const List& singletonList = ExtractElements(el);
		ret[i] = singletonList[0];
	}

	return ret;
}


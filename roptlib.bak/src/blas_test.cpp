#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <cstdio>
#include <stdlib.h>

using namespace Rcpp;

// extern "C"{
//   // product C= alphaA.B + betaC                                               
//   void dgemm_(char* TRANSA, char* TRANSB, const int* M,
// 	      const int* N, const int* K, double* alpha, double* A,
// 	      const int* LDA, double* B, const int* LDB, double* beta,
// 	      double* C, const int* LDC);
//   // product Y= alphaA.X + betaY                                               
//   void dgemv_(char* TRANS, const int* M, const int* N,
// 	      double* alpha, double* A, const int* LDA, double* X,
// 	      const int* INCX, double* beta, double* C, const int* INCY);
// } 

void initvec(double* v, int N){
  for(int i= 0; i<N; ++i){
    v[i]= 0.0;
  }
}

void matvecprod(double* A, double* v, double* u, int N){ 
  double alpha= 1.0, beta= 0.0;
  char no= 'N';//, tr= 'T';
  int m= N, n= N, lda= N, incx= 1, incy= N;
  double* tmp= new double[N];
  initvec(tmp, N);
  dgemv_(&no,&m,&n,&alpha,A,&lda,v,&incx,&beta,tmp,&incy);
  for(int i= 0; i<N; ++i){
    u[i]= tmp[i];
  }
  delete [] tmp;
}

void vecmatprod(double* v, double* A, double* u, int N){
  double alpha= 1.0, beta= 0.0;
  char no= 'N';//, tr= 'T';
  int m= N, n= 1, k= N, lda= N, ldb= N, ldc= N;
  double* tmp= new double[N];
  initvec(tmp, N);
  dgemm_(&no,&no,&m,&n,&k,&alpha,A,&lda,v,&ldb,&beta,tmp,&ldc);
  for(int i= 0; i<N; ++i){ 
    u[i]= tmp[i];
  }
  delete [] tmp;
}

//#define SIZE 2

// [[Rcpp::export]]
List blas_test() {

  size_t SIZE = 2;
  double A[]=
    { 1,2,
      3,4 };
  double v[]= {2,5.2};
  double u[]= {0,0};
  matvecprod(A,v,u,SIZE);
  printf("%f %f\n",u[0],u[1]);
  vecmatprod(v,A,u,SIZE);
  printf("%f %f\n",u[0],u[1]);
  return 0;
}

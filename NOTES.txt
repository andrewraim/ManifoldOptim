FEATURES
o Custom line search functions are not implemented. We have a bunch of
  commented-out blocks related to this in ManifoldOptim.cpp; these are from
  the original Matlab/MEX code.

BUGS
o If DEBUG is set wrong (e.g. to 4), code crashes
o There may be memory leaks. Try solving lots of problems in a loop to check.

## NOTE ON BUILD
For now, we will include Wen's source code in this project. If Wen's project
becomes buildable as a standalone library (on Windows, Linux, and Mac), we
should reconsider including it within the R package.

To prepare a Windows build,
1. Install the devtools package
   https://cran.r-project.org/web/packages/devtools/README.html
2. Install Rtools, which includes compilers
   https://cran.r-project.org/bin/windows/Rtools/
3. Use the following to compile a source code package
   library(devtools)
   devtools::install_local("ManifoldOptim_0.0.1.tar.gz")
4. Prepare a binary version of the package. Note that "ManifoldOptim" below
   is the directory with the package source.
   devtools::build(pkg = "C:/Users/araim/Documents/ManifoldOptim",
       path = "C:/Users/araim/Documents/", binary = TRUE)
5. Install the binary package to a Windows PC the usual way.

Note: there were some initial problems compiling in Windows. Some help was
available here:
http://www.mzan.com/article/11588765-using-rcpp-with-windows-specific-includes.shtml.
One major thing was that the functions Realloc and Free needed to be undefined
before including windows.h.

## Performance Issues
o The following Makevars flags helped to stop all the warnings, but
  they seem to degrade the performance significantly - by ~50%
  -DARMA_DONT_USE_BLAS -DARMA_DONT_USE_LAPACK
o Performance seems to degrade as we use the package within a session


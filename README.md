`ManifoldOptim` is an R interface for the `ROPTLIB` C++ software by Wen Huang
(<http://www.math.fsu.edu/~whuang2/Indices/index_ROPTLIB.html>).  It uses
`RcppArmadillo` for users to define objective, gradient and Hessian functions
and solve optimization problems on manifolds.

To install the package, first ensure ensure that the following packages are
installed:

- `devtools`,
- `Rcpp`,
- `RcppArmadillo`.

Now clone the repository to your computer; suppose you have cloned it to the
path `<path_to_repo>`. From within R, use `devtools` to install the package.

```r
R> devtools::install_local("<path_to_repo>")
```

If installation was successful, the package can be loaded as usual.
```r
R> library(ManifoldOptim)
```

Some examples are located in this repository under
`ManifoldOptim/inst/examples`.

For support, please contact:

- Sean Martin (<smarti1@umbc.edu>), or
- Andrew Raim (<andrew.raim@gmail.com>)


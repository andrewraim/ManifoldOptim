`ManifoldOptim` is an R interface for the [ROPTLIB][ropt] C++ software by Wen
Huang. It uses [RcppArmadillo][rrma] for users to define objective, gradient and
Hessian functions and solve optimization problems on manifolds.

[ropt]: http://www.math.fsu.edu/~whuang2/Indices/index_ROPTLIB.html
[rrma]: https://cran.r-project.org/package=RcppArmadillo

To install the package, first ensure ensure that the following packages are
installed:

- `devtools`,
- `Rcpp`,
- `RcppArmadillo`.

Now clone the repository to your computer; suppose you have cloned it to the
path `<path_to_repo>`. From within R, use `devtools` to install the package.

```r
R> devtools::install_local("/path/to/ManifoldOptim")
```

If installation was successful, the package can be loaded as usual.
```r
R> library(ManifoldOptim)
```

Some examples are located in this repository under
`ManifoldOptim/inst/examples`.


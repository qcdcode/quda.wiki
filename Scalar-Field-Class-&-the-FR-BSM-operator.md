* should derive from `LatticeField` and likely follow a pattern similar to `GaugeField`, except that there won't be any compression

![](https://user-images.githubusercontent.com/1325246/121656150-7bc43880-ca9f-11eb-88ba-1318e081edb6.png)

* needs a `Param` class just like any other QUDA field

![](https://user-images.githubusercontent.com/1325246/121656424-bfb73d80-ca9f-11eb-9019-0db40b2473d4.png)

* needs several smearing routines for use in the fermion operator and observables
  - `include/gauge_stout.cuh` for an example of a smearing kernel

* might be sufficient to base it on `MatrixField`?

* diagonal part of BSM Dirac operator requires scalar field both at the site itself `F(x)` and in the combination `\sum_\mu F(x+mu)+F(x-mu)`

* off-diagonal part of the BSM Dirac operator requires scalar field in the combinations `F(x+mu)+F(x)` and `F(x-mu)+F(x)`

# Initial Research

* QUDA supports multiple gauge fields for a Dirac operator, in particular, for use by the staggered Dirac Operator, both `fatGauge` and `longGauge` are members of the abstract `DiracParam`

* in the Dirac operator, we can rely on the arithmetic operators defined for `color_spinor.h` and have the scalar field as an additional complex number which multiplies the the `link * spinor` summands.

* the off-diagonal part of the operator can be based on the covariant Laplace operator which is available in QUDA, where one would "simply" add the scalar field multiplications in the relevant spots. Splitting the operator into `NdegTwistedClover` (with `eps=0`) and `Scalar+Laplace` also organically accommodates the usage of two different gauge fields in these parts of the operator. 
  - **However, this means that the input spinor is read (and communicated) twice...** -> not optimal as a solution...
  - **At the same time, the Wilson and Laplace parts are different: one allows for projection, the other does not!** This means that the HalfVector sitting in the `Ghost` of the `in` field (see `dslash_wilson.cuh`) cannot be re-used in the Laplace...
  - Since we have lots of free flops, it makes much more sense to re-implement the Wilson part without spin-projection in the exchange... (since we need to exchange the full spinor anyway)

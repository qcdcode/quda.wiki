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

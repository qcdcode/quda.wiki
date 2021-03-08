* should derive from `LatticeField` and likely follow a pattern similar to `GaugeField`, except that there won't be any compression

* needs a `Param` class just like any other QUDA field

* needs several smearing routines for use in the fermion operator and observables

* might be sufficient to base it on `MatrixField`?

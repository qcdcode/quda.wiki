* `include/kernels/dslash_ndeg_twisted_clover[_preconditioned].cuh` the per-idx kernel itself

* `lib/dslash_ndeg_twisted_clover[_preconditioned].cu` the functor with the instantiator in the `apply()` function

* `CMakeLists.txt` -> `QUDA_DIRAC_NDEG_TWISTED_CLOVER` CMake variable to enable the dslash

* `tests/utils/command_line_params.cpp` -> `dslash_type_map` enable testing of ndeg twisted clover (note interaction with `twist_flavor_type_map` -> ndeg-twisted-clover likely `QUDA_TWISTED_CLOVER_DSLASH & QUDA_TWIST_NONDEG_DOUBLET`

* `include/dslash_quda.h` -> signature definitions for `ApplyNdegTwistedClover` and `ApplyNdegTwistedCloverPreconditioned` driver functions

* `tests/host_reference/dslash_reference.cpp` and `tests/host_reference/clover_reference.cpp` -> reference CPU implementation for tests
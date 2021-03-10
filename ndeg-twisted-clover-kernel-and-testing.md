* `include/kernels/dslash_ndeg_twisted_clover[_preconditioned].cuh` the per-idx kernel itself and its argument struct

  - `NdegTwistedCloverArg` extends `WilsonArg`, the latter of which sets the parameters for the Wilson operator employed by `NdegTwistedClover`.

  - `nDegTwistedClover` extends `dslash_default` an implements the per-site functor via `operator()`, which takes the arguments `int idx`, `int flavor` and `int parity`

* `lib/dslash_ndeg_twisted_clover[_preconditioned].cu` the functor with the instantiator in the `apply()` function

  - the functor `NDegTwistedClover` extends `Dslash` and is passed the argument pack, as well as references to input and output `ColorSpinorField` upon instantiation

  - the `apply()` function is passed a `qudaStream_t`, sets up the auto-tuner and uses the `instantiate` template function to instantiate the operator itself

  - `flops()` and `bytes()` functions are self-explanatory

  - the `NdegTwistedCloverApply` struct is used to construct the operator and wrap it inside the policy tuner

  - the `ApplyNdegTwistedClover` free function finally is the interface without any template arguments to apply the operator

* `CMakeLists.txt` -> `QUDA_DIRAC_NDEG_TWISTED_CLOVER` CMake variable to enable the dslash

* `tests/utils/command_line_params.cpp` -> `dslash_type_map` enable testing of ndeg twisted clover (note interaction with `twist_flavor_type_map` -> ndeg-twisted-clover likely `QUDA_TWISTED_CLOVER_DSLASH & QUDA_TWIST_NONDEG_DOUBLET`

* `include/dslash_quda.h` -> signature definitions for `ApplyNdegTwistedClover` and `ApplyNdegTwistedCloverPreconditioned` driver functions

* `tests/host_reference/dslash_reference.cpp` and `tests/host_reference/clover_reference.cpp` -> reference CPU implementation for tests
Development takes place in https://github.com/qcdcode/quda/tree/feature/ndeg-twisted-clover

## some overall conventions

* `arg.kernel_type` differentiates between the "interior" kernel (a kernel which updates all local sites to the extent possible -> `INTERIOR_KERNEL`) and  the "exterior" kernels which require halo sites to have been communicated (`EXTERIOR_KERNEL_[X,Y,Z,T,ALL]`)

* it seems that in QUDA, the variables `a` and `b` are often used with the following definitions: `a = 2 * kappa * mu`, `b = -2 * kappa * epsilon`

* for usage in the even-odd-preconditioned operator, the enum values `QUDA_TWIST_GAMMA5_DIRECT` and `QUDA_TWIST_GAMMA5_INVERSE` of type `QudaTwistGamma5Type` are passed via the `twist` function argument to differentiate between the application of the "clover plus mass term" **(1 + C + imu g_5)** and the case of applying **(1 + C + imu g_5)^{-1} = (1 + C - imu g_5)/((1 + C)^2 + mu^2)** [where C here represents the clover term]. In the non-clover operator, the same parameter sets the normalisation coming via (M_ee)^{-1}.

* the (template) argument `xpay` or `arg.xpay` is used to differentiate between the additive (`xpay=true`) or non-additive application of the stencil piece of the operator in question. For the actions that we employ, only the case `xpay=true` is relevant as we generally have something like `out(cb0) = (1 + mass + clover) * in(cb0) + a * hopping * in(cb1)`. Only for the Wilson operator does it really make sense to also implement the case `out = a * D_W x`, where `D_W` is basically the hopping matrix.

  - At first glance, this way of implementing things may seem strange. However, the fact that the stencil mixes site parities while the diagonal term does not should resolve the strangeness.

* the `ColorSpinor` struct (`include/color_spinor.h`) is equipped with the functions `gamma(dim)` and `igamma(dim)` which apply the gamma matrices (in hardcoded UKQCD basis, s.t. g_t is diagonal) to the spinor in question (the `igamma` function applies the gamma matrix multiplied by the imaginary unit). The argument `dim` takes values `[0,1,2,3,4] <-> [x,y,z,t,g5]`.

* the inline function `i_(complex<real> & a)` of `include/complex_quda.h` returns a complex number multiplied by the imaginary unit

## per-index kernel

* `include/kernels/dslash_ndeg_twisted_clover[_preconditioned].cuh` the per-idx kernel itself and its argument struct

  - `NdegTwistedCloverArg` extends `WilsonArg`, the latter of which sets the parameters for the Wilson operator employed by `NdegTwistedClover`.

  - `nDegTwistedClover` extends `dslash_default` an implements the per-site functor via `operator()`, which takes the arguments `int idx`, `int flavor` and `int parity`

  - **note the subtle differences in case above** `NdegTwistedClover` vs. `nDegTwistedClover`

## functor

* `lib/dslash_ndeg_twisted_clover[_preconditioned].cu` the functor with the instantiator in the `apply()` function

  - the functor `NDegTwistedClover` extends `Dslash` and is passed the argument pack, as well as references to input and output `ColorSpinorField` upon instantiation

  - the `apply()` function is passed a `qudaStream_t`, sets up the auto-tuner and uses the `instantiate` template function to instantiate the operator itself

  - `flops()` and `bytes()` functions are self-explanatory

  - the `NdegTwistedCloverApply` struct is used to construct the operator and wrap it inside the policy tuner

  - the `ApplyNdegTwistedClover` free function finally is the interface without any template arguments to apply the operator

## build system

* `CMakeLists.txt` -> `QUDA_DIRAC_NDEG_TWISTED_CLOVER` CMake variable to enable the dslash

* `lib/CMakeLists.txt` define the source files for the library

  - the source file `dslash_ndeg_twisted_clover.cu` is added to the CMake variable `QUDA_OBS`

  - CMake variable `QUDA_DIRAC_NDEG_TWISTED_CLOVER` controls whether individual kernel functions are compiled and linked into the library (this is a courtesy to those not using certain operators, as compile times can be very long)
    * `target_compile_definitions(quda PUBLIC GPU_NDEG_TWISTED_CLOVER_DIRAC)` sets the preprocessor macro `GPU_NDEG_TWISTED_CLOVER_DIRAC` which enables actual compilation of the kernels

## the operator factory

QUDA's Dirac operators are created by the member function `Dirac::create(const DiracParam &param)` defined in `lib/dirac.cpp`.
The logic determining which `DiracParam` are valid is enforced here.
In particular, at present it is not possible to create a `DiracTwistedClover` operator for more than a single flavour, such that the combination `QUDA_TWIST_NONDEG_DOUBLET` and `QUDA_TWISTED_CLOVER_DIRAC` is disallowed.

## tests

* `tests/utils/command_line_params.cpp` -> `dslash_type_map` enable testing of ndeg twisted clover (note interaction with `twist_flavor_type_map` -> ndeg-twisted-clover likely `QUDA_TWISTED_CLOVER_DSLASH & QUDA_TWIST_NONDEG_DOUBLET`

* `include/dslash_quda.h` -> signature definitions for `ApplyNdegTwistedClover` and `ApplyNdegTwistedCloverPreconditioned` driver functions

* `tests/host_reference/dslash_reference.cpp` and `tests/host_reference/clover_reference.cpp` -> reference CPU implementation for tests
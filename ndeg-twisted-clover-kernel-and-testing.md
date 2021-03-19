Development takes place in https://github.com/qcdcode/quda/tree/feature/ndeg-twisted-clover

## some overall conventions

* `arg.kernel_type` differentiates between the "interior" kernel (a kernel which updates all local sites to the extent possible -> `INTERIOR_KERNEL`) and  the "exterior" kernels which require halo sites to have been communicated (`EXTERIOR_KERNEL_[X,Y,Z,T,ALL]`)

* throughout QUDA, the function arguments `a`, `b`, and `c` are often used to pass `-kappa`, `2 * kappa * mu` and `-2 * kappa * epsilon`.

* when twisted plus clover is used, the parameters `b` and `c` if applied in the chiral basis need a factor `1/2`! (it would actually be also needed for `a`, but this cannot happen). In practice, only the `mu` term is applied in the chiral basis.

* for usage in the even-odd-preconditioned operator, the enum values `QUDA_TWIST_GAMMA5_DIRECT` and `QUDA_TWIST_GAMMA5_INVERSE` of type `QudaTwistGamma5Type` are passed via the `twist` function argument to differentiate between the application of the "clover plus mass term" **(1 + C + imu g_5)** and the case of applying **(1 + C + imu g_5)^{-1} = (1 + C - imu g_5)/((1 + C)^2 + mu^2)** [where C here represents the clover term]. In the non-clover operator, the same parameter sets the normalisation coming via (M_ee)^{-1}.

* the (template) argument `xpay` or `arg.xpay` is used to differentiate between the additive (`xpay=true`) or non-additive application of the stencil piece of the operator in question. 
  - This is particularly important for the preconditioned operator, where the same function is used to apply `\chi = (M_{ee})^{-1} D_{eo} \psi` (`xpay=false`) and the subsequent `\phi = \psi + D_{oe} \chi` (`xpay = true`).

  - `parity` decides between `(M_{ee})^{-1} D_{eo}` and `(M_{oo})^{-1} D_{oe}`

  - For the actions that we employ, for the non-preconditioned operator, only the case `xpay=true` is relevant as we generally have something like `out(cb0) = (1 + mass + clover) * in(cb0) + a * hopping * in(cb1)`. 

  - Only for the Wilson operator does it really make sense to also implement the case `out = a * D_W x` for the full operator.

    * At first glance, this way of implementing things may seem strange. However, the fact that the stencil mixes site parities while the diagonal term does not should resolve the strangeness.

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

 * The volume loop is carried out deep inside `dslash::DslashPolicyTune` which performs the auto-tuning and then calls the tuned kernel.

  - The volume that is iterated over is determined from the input `ColorSpinorField` via `volumeCB()` for single-flavour operators, but via `getDslashConstant().volume_4d_cb` for the two-flavour operator (as well as the 4D piece of the DWF operator). This is because the two-flavour operator abuses the fifth dimension to accommodate the flavour dof, but `VolumeCB()` is twice the four-dimensional volume. Similarly, the pointers returned by `GhostFaceCB()` and the one stored in `getDslashConstant().ghostFaceCB` differ:

```
in.VolumeCB(): 331776, in.getDslashConstant().volume_4d_cb: 165888
in.GhostFaceCB(): 0x561f275abc70, in.getDslashConstant().ghostFaceCB: 0x561f275abfa0
in.VolumeCB(): 331776, in.getDslashConstant().volume_4d_cb: 165888
in.GhostFaceCB(): 0x55f105756540, in.getDslashConstant().ghostFaceCB: 0x55f105756870
in.VolumeCB(): 331776, in.getDslashConstant().volume_4d_cb: 165888
in.GhostFaceCB(): 0x55f105756540, in.getDslashConstant().ghostFaceCB: 0x55f105756870
in.VolumeCB(): 331776, in.getDslashConstant().volume_4d_cb: 165888
in.GhostFaceCB(): 0x561f275abc70, in.getDslashConstant().ghostFaceCB: 0x561f275abfa0
```

Using what is returned by `getDslashConstant()` makes the two-flavour operator run through the test.

## the abstract Dirac operator and its children

The abstract `Dirac` operator base class that is actually instantiated in client code is defined in `include/dirac_quda.h`. The various types of Dirac operators inherit from this base class and add further virtual member functions.

For example, the twisted mass Dirac operator (**singlet and both types of doublets**) is `DiracTwistedMass` for the non-even-odd-version and `DiracTwistedMassPC`.

The function(s) actually applying the operator are `Dslash`, `DslashXpay` (like in Chroma) and `twistedApply`. It is only at this stage that the choice between one or two flavours is made (see `lib/dirac_twisted_mass.cpp`):

```
 50     if (in.TwistFlavor() == QUDA_TWIST_SINGLET) {
 51       // this would really just be a Wilson dslash (not actually instantiated at present)
 52       ApplyTwistedMass(out, in, *gauge, 0.0, 2 * mu * kappa, in, parity, dagger, commDim, profile);
 53       flops += 1392ll * in.Volume();
 54     } else {
 55       // this would really just be a 2-way vectorized Wilson dslash (not actually instantiated at present)
 56       ApplyNdegTwistedMass(                                                                                                            
 57           out, in, *gauge, 0.0, 2 * mu * kappa, -2 * kappa * epsilon, in, parity, dagger, commDim, profile);
 58       flops += (1440ll) * in.Volume();
 59     }
```

The same kind of structure is thus required also for (see `lib/dirac_twisted_clover.cpp`):

```
 70   void DiracTwistedClover::DslashXpay(ColorSpinorField &out, const ColorSpinorField &in, QudaParity parity,
 71                                       const ColorSpinorField &x, const double &k) const
 72   {
 73 
 74     if (in.TwistFlavor() == QUDA_TWIST_SINGLET) {
 75       // k * D * in + (1 + i*2*mu*kappa*gamma_5) *x
 76       ApplyTwistedClover(out, in, *gauge, *clover, k, 2 * mu * kappa, x, parity, dagger, commDim, profile);
 77       flops += (1320ll + 552ll) * in.Volume();
 78 
 79     } else {
 80       errorQuda("Non-degenerate operator is not implemented");
 81     }
 82   }
```

### member functions that need to be generalised or made to dispatch the Ndeg version

* `DiracTwistedClover::TwistClover`

  - this is apparently not used

  - however, the corresponding `TwistClover` and `ApplyTwistClover` of `lib/dslash_quda.cu` as well as the kernel  `TwistCloverApply` of `include/kernels/dslash_misc.cuh` are used

* `DiracTwistedCloverPC::TwistCloverInv`

  - this function is used to apply the inverse of `(C + i gamma_5 mu)` in the preconditioned operator and one might want to generalise this to the two-flavour case 

## the operator factory

QUDA's Dirac operators are created by the member function `Dirac::create(const DiracParam &param)` defined in `lib/dirac.cpp`.
The logic determining which `DiracParam` are valid is enforced here.
In particular, at present it is not possible to create a `DiracTwistedClover` operator for more than a single flavour, such that the combination `QUDA_TWIST_NONDEG_DOUBLET` and `QUDA_TWISTED_CLOVER_DIRAC` is disallowed.

## build system

* `CMakeLists.txt` -> `QUDA_DIRAC_NDEG_TWISTED_CLOVER` CMake variable to enable the dslash

* `lib/CMakeLists.txt` define the source files for the library

  - the source file `dslash_ndeg_twisted_clover.cu` is added to the CMake variable `QUDA_OBS`

  - CMake variable `QUDA_DIRAC_NDEG_TWISTED_CLOVER` controls whether individual kernel functions are compiled and linked into the library (this is a courtesy to those not using certain operators, as compile times can be very long)
    * `target_compile_definitions(quda PUBLIC GPU_NDEG_TWISTED_CLOVER_DIRAC)` sets the preprocessor macro `GPU_NDEG_TWISTED_CLOVER_DIRAC` which enables actual compilation of the kernel.

## tests

* `tests/utils/command_line_params.cpp` -> `dslash_type_map` enable testing of ndeg twisted clover (note interaction with `twist_flavor_type_map` -> ndeg-twisted-clover likely `QUDA_TWISTED_CLOVER_DSLASH & QUDA_TWIST_NONDEG_DOUBLET`

* `include/dslash_quda.h` -> signature definitions for `ApplyNdegTwistedClover` and `ApplyNdegTwistedCloverPreconditioned` driver functions

* `tests/host_reference/dslash_reference.cpp` and `tests/host_reference/clover_reference.cpp` -> reference CPU implementation for tests
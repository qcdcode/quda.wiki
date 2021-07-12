The fermionic and gluonic force contributions of the clover action are computed via the functions `cloverDerivative`, `cmoputeCloverSigmaTrace`, `computeCloverSigmaOprod` and `computeCloverForce` as declared in `include/clover_field.h` and implemented in `lib/clover_deriv_quda.cu`, `lib/clover_trace_quda.cu` and `lib/`lib/clover_outer_product.cu`.

The QUDA interface includes the function `computeCloverForceQuda` as a wrapper of these routines with interfaces for passing a host momentum field, relying on a resident gauge field. This function presently hardcodes a number of parameters which, I believe, are related to how the function is used from within MILC (when doing Wilson-clover runs). It also supports the passing of multiple shifts, suggesting that it can also be used for the RHMC forces of the non-degenerate doublet.

Usage of this wrapper function would entail some generalisations to make it suiteble for our `odd_odd_asym` eo-preconditioning and twisted clover fermions in general.

# Suitability for twisted-clover fermions

# Suitability for non-degenerate twisted-clover fermions
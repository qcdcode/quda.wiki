* ND operators implemented in https://github.com/lattice/quda/pull/1121
* tmLQCD-style mass precon for twisted clover implemented in https://github.com/qcdcode/quda/pull/15
* issues with switching between solves for online measurements and for the HMC: https://github.com/etmc/tmLQCD/issues/495
* GK branch currently does not support 3-level MG (coarse-coarse operator not ported to GK framework) hopefully soon... (2-level works fine)
* MG setup needs to be reset about 5 times per tau=1.0 trajectory to remain performant: https://github.com/Marcogarofalo/tmLQCD/pull/13
* `updateMultigridQuda` is somewhat of an overhead at each change of parameters
* heavy quark residual (for multishift solve refinement) needs to be studied
* CPU overheads for various actions should be mapped on various platforms to guide development
* field reordering may be an overhead, maybe worth fully porting to QUDA? https://github.com/qcdcode/quda/issues/13 (`TM_QUDA: time spent in reorder_spinor_eo_toQuda: 0.005082 secs` on 16c32 lattice on 6-core Zen2 Ryzen 5 3600)
* eigenvalue monitoring via QUDA (or otherwise on the GPU) would be nice ... will be a substantial overhead in HMC runs on dense machines
* introduction of `tm_rho` has led to build tests failing: https://github.com/lattice/quda/pull/1121
* unclear if QUDA multi-shift solver works correctly for two-flavour operator: https://github.com/lattice/quda/blob/feature/generic_kernel/lib/inv_multi_cg_quda.cpp

| monomial | solver | works | notes |
|----------|--------|-------|-------|
| GAUGE    | /      | not yet | CPU gauge derivative is a significant overhead on Marconi 100, Juwels Booster untested, Piz Daint should be fine |
| DET            | double-half CG | **yes** | |
| DET            | MG             | **yes** | MG evolution kind of expensive (but worth it anyway) |
| CLOVERDET      | double-half CG | **yes** | full support for 'rho' mass preconditioning via https://github.com/Marcogarofalo/tmLQCD/pull/15 |
| CLOVERDET      | MG             | **yes** | full support for 'rho' mass preconditining via https://github.com/Marcogarofalo/tmLQCD/pull/15, MG evolution even more expensive than for DET, but still worth it |
| RAT (no clover) | (mixed) multishift CG | **yes** | this is a single-flavour monomial, mixed version can be fine-tuned (mixed-CG refinement of multishift-solve) |
| RAT (clover)    | (mixed) multishift CG | **yes** | this is a single-flavour monomial, mixed version can be fine-tuned (mixed-CG refinement of multishift-solve) |
| RATCOR (no clover) | (mixed) multishift CG | **yes** | this is a single-flavour monomial, mixed version can be fine-tuned (mixed-CG refinement of multishift-solve) |
| RATCOR (clover) | (mixed) multishift CG    | **yes** | this is a single-flavour monomial, mixed version can be fine-tuned (mixed-CG refinement of multishift-solve) |
| NDRAT           | (mixed) multishift CG | not yet | mixed version can be fine-tuned (mixed-CG refinement of multishift-solve) |
| NDRATCOR        | (mixed) multishift CG | not yet | mixed version can be fine-tuned (mixed-CG refinement of multishift-solve) |
| NDCLOVERRAT     | (mixed) multishift CG | not yet | mixed version can be fine-tuned (mixed-CG refinement of multishift-solve) |
| NDCLOVERRATCOR  | (mixed) multishift CG | not yet | mixed version can be fine-tuned (mixed-CG refinement of multishift-solve) |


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

## Accessors and the Wilson Dslash

The way in which accessors are used is most easily understood in `dslash_wilson.cuh` in the `applyWilson` kernel.

We loop over the dimensions:

```{c++}
#pragma unroll
    for (int d = 0; d < 4; d++) { // loop over dimension - 4 and not nDim since this is used for DWF as well
      {                           // Forward gather - compute fwd offset for vector fetch
```

and first do the forward gather. When in the halo we're either at a boundary (but the dimension is fully contained within the process) or we have to access the ghost zone. If we're in the ghost, we compute the relevant index via `ghostFaceIndex` (of which the first template param is the direction (forward - 1, backward - 0) and then extract a HalfVector from the ghost, multiply it with the relevant gauge link and then reconstruct.
 
```
        const int fwd_idx = getNeighborIndexCB(coord, d, +1, arg.dc);
        const int gauge_idx = (Arg::nDim == 5 ? coord.x_cb % arg.dc.volume_4d_cb : coord.x_cb);
        constexpr int proj_dir = dagger ? +1 : -1; 

        const bool ghost
            = (coord[d] + arg.nFace >= arg.dim[d]) && isActive<kernel_type>(active, thread_dim, d, coord, arg);

        if (doHalo<kernel_type>(d) && ghost) {
          // we need to compute the face index if we are updating a face that isn't ours
          const int ghost_idx = (kernel_type == EXTERIOR_KERNEL_ALL && d != thread_dim) ?
            ghostFaceIndex<1, Arg::nDim>(coord, arg.dim, d, arg.nFace) : idx;

          Link U = arg.U(d, gauge_idx, gauge_parity);
          HalfVector in = arg.in.Ghost(d, 1, ghost_idx + coord.s * arg.dc.ghostFaceCB[d], their_spinor_parity);
          if (d == 3) in *= arg.t_proj_scale; // put this in the Ghost accessor and merge with any rescaling?

          out += (U * in).reconstruct(d, proj_dir);
```

if we're in the bulk instead, we extract a HalfVector directly from the neighbour site (by projecting), SU3-multiply and then reconstruct to a full spinor all in one line.

```
        } else if (doBulk<kernel_type>() && !ghost) {

          Link U = arg.U(d, gauge_idx, gauge_parity);
          Vector in = arg.in(fwd_idx + coord.s * arg.dc.volume_4d_cb, their_spinor_parity);

          out += (U * in.project(d, proj_dir)).reconstruct(d, proj_dir);
        }
      }
```

For the backward gather, instead, we have to fetch both the gauge link and the spinor from the ghost or the neighbouring site:

```
      { // Backward gather - compute back offset for spinor and gauge fetch
        const int back_idx = getNeighborIndexCB(coord, d, -1, arg.dc);
        const int gauge_idx = (Arg::nDim == 5 ? back_idx % arg.dc.volume_4d_cb : back_idx);
        constexpr int proj_dir = dagger ? -1 : +1; 

        const bool ghost = (coord[d] - arg.nFace < 0) && isActive<kernel_type>(active, thread_dim, d, coord, arg);

        if (doHalo<kernel_type>(d) && ghost) {
          // we need to compute the face index if we are updating a face that isn't ours
          const int ghost_idx = (kernel_type == EXTERIOR_KERNEL_ALL && d != thread_dim) ?
            ghostFaceIndex<0, Arg::nDim>(coord, arg.dim, d, arg.nFace) : idx;

          const int gauge_ghost_idx = (Arg::nDim == 5 ? ghost_idx % arg.dc.ghostFaceCB[d] : ghost_idx);
          Link U = arg.U.Ghost(d, gauge_ghost_idx, 1 - gauge_parity);
          HalfVector in = arg.in.Ghost(d, 0, ghost_idx + coord.s * arg.dc.ghostFaceCB[d], their_spinor_parity);
          if (d == 3) in *= arg.t_proj_scale;

          out += (conj(U) * in).reconstruct(d, proj_dir);
        } else if (doBulk<kernel_type>() && !ghost) {

          Link U = arg.U(d, gauge_idx, 1 - gauge_parity);
          Vector in = arg.in(back_idx + coord.s * arg.dc.volume_4d_cb, their_spinor_parity);

          out += (conj(U) * in.project(d, proj_dir)).reconstruct(d, proj_dir);
        }
      }
    } // nDim
```

## QUDA's treatment of fixed-point types

Fixed-point types are dealt with in the `copy` functions of `include/convert.h`. Unfortunately, however, the assumption that the fields are always in the range [-1,+1] which is made there does not hold in general. As a result, the conversion routines are supplemented by special scaling factors which are either computed or stored in the `norm` field.

For computing the scaling factor of a static field (from the PoV of the Dirac operator), I guess it is "sufficient" to compute the maximum absolute component and then to use this as a scaling factor and its inverse as the inverse scaling factor.

For fields which are modified by the application of the Dirac operator (i.e. spinors), I guess that it's a bit more difficult as some kind of rescaling might be necessary regularly (in some sense this is already done by the mixed solver). The details are still a bit hazy.

## TODO

 - [x] `QudaGenMatrixParam_s` (`include/quda.h`)
 - [ ] `[new,check]QudaGenMatrixParam` (`lib/check_params.h`)
 - [ ] `tests/gen_matrix_field_test.cpp`


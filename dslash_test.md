The `dslash_test` (`tests/dslash_test.cpp`) is used to benchmark the QUDA Dirac kernels and to test them against a CPU reference implementation.

The benchmark is driven by the `dslashCUDA(niter)` call, which is not of interest at present.

## Structure

The file-scope pointers to CPU fields are `spinor, spinorOut, spinorRef, spinorTmp` as well as `hostGauge[4], hostClover, hostCloverInv`, while CUDA field pointers `cudaSpinor, cudaSpinorOut, tmp1, tmp2` exist.

The Dirac operator pointer `dirac` is also defined at file-scope and is set at the end of the `init()` function based on the parameters set via command line arguments.

```{c++}
    DiracParam diracParam;
    setDiracParam(diracParam, &inv_param, pc); 

    diracParam.tmp1 = tmp1;
    diracParam.tmp2 = tmp2;
    dirac = Dirac::create(diracParam);
```

## Test verification

The (unit) tests in QUDA are implemented via [GoogleTest](https://github.com/google/googletest/tree/master/docs), where the `gTest` listener is restricted to `comm_rank() == 0`.

The actual correctness test is performed at the bottom of the `main()` function. The verification is only triggered if the command-line-argument `--verify=true` is set (which sets the parameter `verify_results`) and this test verification is wrapped by the usual GoogleTest macro `TEST(dslash, verify)`.

```{c++}
TEST(dslash, verify) {
  double deviation = pow(10, -(double)(cpuColorSpinorField::Compare(*spinorRef, *spinorOut)));
  double tol = getTolerance(inv_param.cuda_prec);
  // If we are using tensor core we tolerate a greater deviation
  if (dslash_type == QUDA_MOBIUS_DWF_DSLASH && dtest_type == dslash_test_type::MatPCDagMatPCLocal) tol *= 10;
  if (gauge_param.reconstruct == QUDA_RECONSTRUCT_8) tol *= 10; // if recon 8, we tolerate a greater deviation

  ASSERT_LE(deviation, tol) << "CPU and CUDA implementations do not agree";
}
```

## runtime parameters

The type of `dslash_test` is stored in the variable `dtest_type`, which is set as a command line argument at the top of the `main()`-function of `dslasht_test.cpp`.

```
 970   // command line options
 971   auto app = make_app();
 972   app->add_option("--test", dtest_type, "Test method")->transform(CLI::CheckedTransformer(dtest_type_map));                           
 973   add_eofa_option_group(app);
```

whereas the possible values are enumerated at the top of the file

```
  43 dslash_test_type dtest_type = dslash_test_type::Dslash;
  44 CLI::TransformPairs<dslash_test_type> dtest_type_map {{"Dslash", dslash_test_type::Dslash},
  45                                                       {"MatPC", dslash_test_type::MatPC},
  46                                                       {"Mat", dslash_test_type::Mat},
  47                                                       {"MatPCDagMatPC", dslash_test_type::MatPCDagMatPC},
  48                                                       {"MatPCDagMatPCLocal", dslash_test_type::MatPCDagMatPCLocal},
  49                                                       {"MatDagMat", dslash_test_type::MatDagMat},
  50                                                       {"M5", dslash_test_type::M5},
  51                                                       {"M5inv", dslash_test_type::M5inv},
  52                                                       {"Dslash4pre", dslash_test_type::Dslash4pre}};
```

To test `NdegTwistedClover`, for example, we would launch the test via

```
mpirun -np ${np} ${exe} \
  --gridsize 1 1 1 2 \ 
  --dslash-type 'twisted-clover' \
  --flavor 'nondeg-doublet' \
  --mu 0.02 \
  --clover-coeff 1.0 \
  --epsilon 0.01 \
  --test 'Mat'                                                                                                                             
```

which currently fails:

```
ERROR: Cannot create DiracTwistedClover operator for 2 flavors
```

## how `ColorSpinorParam` sets the structure of the spinor field

In the `init()` function of `dslash_test.cpp`, the parameters `ColorSpinorParam csParam` are set according to the passed command line arguments.
In particular, when `inv_param.twist_flavor != QUDA_TWIST_SINGLET`, a 5D spinor is used (with the number of flavors stored in `inv_param.Ls`.

In `dslash_test` (as in other tests), the default set of parameters is set via the call `setInvertParam(inv_param)` at the top of the `init()` function. `setInvertParam()` itself is defined in `tests/utils/set_params.cpp` together with other parameter setting functions.

The order of indices is determined by what is set in `inv_param.dirac_order` and set to `QUDA_INTERNAL_DIRAC_ORDER` by default. When this mode is used, then the `setPrecision()` function of `ColorSpinorField` is also called with `force_native = true` which then finally decides on the internal vectorisation, setting `QUDA_FLOAT[2,4,8]_FIELD_ORDER` depending on the floating-point precision and the number of spin degrees of freedom.

For the purpose of the tests, as only `double` and `float` precision are supported, the internal ordering will be `QUDA_FLOAT2_FIELD_ORDER` for `double` precision and `QUDA_FLOAT4_FIELD_ORDER` for `float` precision.

While the gamma basis is set to the chiral `QUDA_DEGRAND_ROSSI_GAMMA_BASIS` for the purpose of the test by default (even though a different basis is or may be used in the GPU implementation of the operators).

## `spinorTmp` index order

As indicated above, the order of indices is set by the `dirac_order` property








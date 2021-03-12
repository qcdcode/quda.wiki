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

The order of indices of the CPU `ColorSpinorField`s used in the test is set by the properties `siteOrder` and `fieldOrder`, which are set to `QUDA_EVEN_ODD_SITE_ORDER` and `QUDA_SPACE_SPIN_COLOR_FIELD_ORDER` respectively for the purpose of `dslash_test`.

The gamma basis is set to the chiral `QUDA_DEGRAND_ROSSI_GAMMA_BASIS` for the purpose of the test by default (even though a different basis is or may be used in the GPU implementation of the operators).

## `spinorTmp` index order and size

As indicated above, the order of indices of the CPU fields used in the test is set by the `siteOrder` and `fieldOrder` properties. The volume of a two-flavour `ColorSpinorField` is twice the length of a corresponding single-flavour field and the number of dimensions is set to `4+1`, see `include/color_spinor_field.h`.

For the full reference operator, `tm_ndeg_mat`, this means that we have the following ordering between even/odd sites and flavours:

```
void tm_ndeg_mat(void *out, void **gauge, void *in, double kappa, double mu, double epsilon, 
                 int daggerBit, QudaPrecision precision, QudaGaugeParam &gauge_param) 
{
  //V-4d volume and Vh=V/2, see tests/utils/host_utils.cpp -> setDims()
  void *inEven1  = in; 
  void *inEven2  = (char *) inEven1 + precision * Vh * spinor_site_size;

  void *inOdd1 = (char *)inEven2 + precision * Vh * spinor_site_size;
  void *inOdd2 = (char*)inOdd1 + precision * Vh * spinor_site_size;

  void *outEven1 = out;
  void *outEven2 = (char *)outEven1 + precision * Vh * spinor_site_size;

  void *outOdd1 = (char*)outEven2 + precision * Vh * spinor_site_size;
  void *outOdd2 = (char *)outOdd1 + precision * Vh * spinor_site_size;
[...]
```

such that the flavours are consecutive in memory and the even and oddness runs more slowly.

For the eo-precon operator, we have the following signature (now) and input / output only on even sites:

```
void tm_ndeg_matpc(void *outEven, void **gauge, void *inEven, double kappa, double mu, double epsilon,                                     
     QudaMatPCType matpc_type, int daggerBit, QudaPrecision precision, QudaGaugeParam &gauge_param) {

  void * outEven1 = outEven;
  void * outEven2 = (char*)outEven1 + Vh * spinor_site_size * precision;

  void * inEven1 = inEven;
  void * inEven2 = (char*)inEven1 + Vh * spinor_site_size * precision;
[...]
```

## various global variables

A number of global variables, defined in `tests/utils/host_utils.cpp` are used throughout the files in `tests/host_reference/`, these include for example `Vh`, set in the function `setDims()` and called at the top of the `init()` function of  `dslash_test.cpp`.

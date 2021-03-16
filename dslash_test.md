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

Here, `spinorRef` is the output of the `host_reference` implementation while `spinorOut` is a CPU copy of the output of the GPU operator, the transfer of which is triggered in the process of the kernel benchmark:

```
 965     printfQuda("Executing %d kernel loops...\n", niter);
 966     if (!transfer) dirac->Flops();
 967     DslashTime dslash_time = dslashCUDA(niter);
 968     printfQuda("done.\n\n");
 969 
 970     if (!transfer) *spinorOut = *cudaSpinorOut;                                                                                       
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

# Testing `NdegTwistedClover` top-down view

We begin by setting the command-line parameters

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

based on which the Dirac operator is instantiated in the `init()` function of `dslash_test`.

```
 236     bool pc = (dtest_type != dslash_test_type::Mat && dtest_type != dslash_test_type::MatDagMat);
 237 
 238     DiracParam diracParam;
 239     setDiracParam(diracParam, &inv_param, pc);
 240 
 241     diracParam.tmp1 = tmp1;
 242     diracParam.tmp2 = tmp2;
 243     dirac = Dirac::create(diracParam);                                                                                                
```

The function `dslashRef()` then calls the appropriate reference implementation and the function `dslashCUDA()` calls the GPU implementation (benchmarking it for `niter` iterations in the process).

Depending on the test type, one of the virtual functions in the `Dslash::M` family is called:

```
 327       case dslash_test_type::MatPC:
 328       case dslash_test_type::Mat:
 329         if (transfer) {
 330           MatQuda(spinorOut->V(), spinor->V(), &inv_param);
 331         } else {
 332           dirac->M(*cudaSpinorOut, *cudaSpinor);
 333         }
 334         break;
```

the concrete version of which is defined in `lib/dirac_twisted_clover.cpp` -> `DiracTwistedClover::M()`.

 * It is here when the `DiracTwistedClover` operator calls a particular kernel depending on whether we are calling a one or two-flavour operator.

```
 88   // apply full operator  / (-kappa * D + (1 + A + i*2*mu*kappa*gamma_5*tau_3 - 2*epsilon*kappa*tau_1)) * in
 89   void DiracTwistedClover::M(ColorSpinorField &out, const ColorSpinorField &in) const
 90   {
 91     checkFullSpinor(out, in);
 92     if (in.TwistFlavor() != out.TwistFlavor())
 93       errorQuda("Twist flavors %d %d don't match", in.TwistFlavor(), out.TwistFlavor());
 94 
 95     if (in.TwistFlavor() == QUDA_TWIST_NO || in.TwistFlavor() == QUDA_TWIST_INVALID) {
 96       errorQuda("Twist flavor not set %d\n", in.TwistFlavor());
 97     }
 98 
 99     if(in.TwistFlavor() == QUDA_TWIST_SINGLET) {
100       ApplyTwistedClover(
101           out, in, *gauge, *clover, -kappa, 2.0 * kappa * mu, in, QUDA_INVALID_PARITY, dagger, commDim, profile);
102       // FIXME check flops
103       flops += (1416ll + 552ll) * in.Volume();
104     } else {
105       ApplyNdegTwistedClover(
106           out, in, *gauge, *clover, -kappa, 2 * mu * kappa, -2 * kappa * epsilon, in, QUDA_INVALID_PARITY, dagger, commDim, profile);
107       // FIXME check flops
108       flops += (1464ll + 552ll) * in.Volume();
109     }
110   }
```

The call to `ApplyNdegTwistedClover` of `lib/dslash_ndeg_twisted_clover.cu` should then take care of everything beyond this.

It it here that the volume loop is instantiated:

```
 88   void ApplyNdegTwistedClover(ColorSpinorField &out, const ColorSpinorField &in, const GaugeField &U, const CloverField &A,
 89                               double a, double b,
 90                               double c, const ColorSpinorField &x, int parity, bool dagger, const int *comm_override,
 91                               TimeProfile &profile)
 92   {
 93 #ifdef GPU_NDEG_TWISTED_CLOVER_DIRAC
 94     instantiate<NdegTwistedCloverApply>(out, in, U, A, a, b, c, x, parity, dagger, comm_override, profile);
 95 #else
 96     errorQuda("Non-degenerate twisted-clover dslash has not been built");
 97 #endif // GPU_NDEG_TWISTED_CLOVER_DIRAC
 98   }
```

and the loop over the volume itself happen deep within the call to `dslash::DslashPolicyTune` (of `lib/dslash_policy.cuh`), which itself manages the auto-tuning process for communication policies and kernel tuning parameters:

```
 70   template <typename Float, int nColor, QudaReconstructType recon> struct NdegTwistedCloverApply {
 71     
 72     inline NdegTwistedCloverApply(ColorSpinorField &out, const ColorSpinorField &in, const GaugeField &U,
 73                                   const CloverField &A, double a,
 74                                   double b, double c, const ColorSpinorField &x, int parity, bool dagger,
 75                                   const int *comm_override, TimeProfile &profile)
 76     {
 77       constexpr int nDim = 4;
 78       NdegTwistedCloverArg<Float, nColor, nDim, recon> arg(out, in, U, A, a, b, c, x, parity, dagger, comm_override);
 79       NdegTwistedClover<decltype(arg)> twisted(arg, out, in);
 80       // why not in.VolumeCB() and in. GhostFaceCB() ??
 81       dslash::DslashPolicyTune<decltype(twisted)> policy(
 82         twisted, const_cast<cudaColorSpinorField *>(static_cast<const cudaColorSpinorField *>(&in)),
 83         in.VolumeCB(), in.GhostFaceCB(), profile);
 84
 85     }
 86   };
```

The call graph now becomes extremely complicated because of the auto-tuner, but in the end it boils down to `DslashPolicyTune::apply()` being called which instantiates the actual Dslash and calls the actual operator:

```
1935      DslashPolicyImp<Dslash> *dslashImp = DslashFactory<Dslash>::create(static_cast<QudaDslashPolicy>(tp.aux.x));
1936      (*dslashImp)(dslash, in, volume, ghostFace, profile);
1937      delete dslashImp;
```

In `NdegTwistedCloverApply`, also the argument pack is instantiated (defined in `include/kernels/dslash_ndeg_twisted_clover.cuh`

```
  9   template <typename Float, int nColor, int nDim, QudaReconstructType reconstruct_>
 10     struct NdegTwistedCloverArg : WilsonArg<Float, nColor, nDim, reconstruct_> {
 11     
 12     using WilsonArg<Float, nColor, nDim, reconstruct_>::nSpin;
 13     static constexpr int length = (nSpin / (nSpin / 2)) * 2 * nColor * nColor * (nSpin / 2) * (nSpin / 2) / 2;
 14     typedef typename clover_mapper<Float, length, true>::type C;
 15     typedef typename mapper<Float>::type real;
 16     
 17     const C A; /** the clover field */
 18     real a; /** this is the Wilson-dslash scale factor */
 19     real b; /** this is the chiral twist factor */
 20     real c; /** this is the flavor twist factor */
 21     
 22   NdegTwistedCloverArg(ColorSpinorField &out, const ColorSpinorField &in, const GaugeField &U,
 23                        const CloverField &A, double a, double b,
 24                        double c, const ColorSpinorField &x, int parity, bool dagger, const int *comm_override) :
 25     WilsonArg<Float, nColor, nDim, reconstruct_>(out, in, U, a, x, parity, dagger, comm_override),
 26       A(A, false),
 27       a(a),
 28       // if dagger flip the chiral twist
 29       // factor of 1/2 comes from clover normalization 
 30       b(dagger ? -0.5 * b : 0.5 * b),
 31       c(c)
 32       {
 33         checkPrecision(U, A);
 34         checkLocation(U, A);
 35       }
 36   };
```

and the actual per-idx kernel `nDegTwistedClover`.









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









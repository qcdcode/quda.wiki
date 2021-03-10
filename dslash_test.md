The `dslash_test` (`tests/dslash_test.cpp`) is used to benchmark the QUDA Dirac kernels and to test them against a CPU reference implementation, if the option `verify_results` is set via `--verify=true` (which is the default, see `tests/utils/command_line_params.cpp`).

The benchmark is driven by the `dslashCUDA(niter)` call, which is not of interest at present.

## Structure

The tests in QUDA are implemented via [GoogleTest](https://github.com/google/googletest/tree/master/docs), where the `gTest` listener is restricted to `comm_rank() == 0`.

The actual correctness tests are performed at the bottom of the `main()` function over the test sets that have been defined via command line arguments, which are parsed in the `app->parse()` call near the top of the `main()` function.

The actual set of tests is set up in the `init()` function, also in `tests/dslash_test.cpp`.









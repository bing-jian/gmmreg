# L-BFGS and L-BFGS-B

The netlib optimizers gmmreg used through VXL's `vnl_lbfgs` and `vnl_lbfgsb`, copied here so that it does not need VXL for them. `gmmreg/optimizer.h` wraps them.

- **Unmodified copies** from VXL commit `30cfa520a4d0a095d61fa49c8b4bbecfa9f80773`: `lbfgs.c`, `lbfgs.h`, `lbfgsb.c`, `lbfgsb.h` from `v3p/netlib/opt/`, and `daxpy.c`, `dcopy.c`, `ddot.c`, `dscal.c` from `v3p/netlib/blas/`. Keep them unmodified, so they can be compared with VXL's.
- **Written for gmmreg:** `v3p_netlib.h`, which replaces VXL's header of that name and renames the symbols so that a program can link VXL's copy as well, and `f2c_strings.c`, which replaces two functions of the f2c runtime.

Licenses: see [`LICENSE`](LICENSE).

/* Written for gmmreg: stands in for VXL's v3p_netlib.h, so that the sources in
   this directory compile unmodified without VXL. It provides the f2c types,
   the two f2c string functions they call, and their prototypes.

   Every external symbol is renamed from VXL's v3p_netlib_ prefix (or none) to
   gmmreg_netlib_, so a program can also link VXL's copy. */
#ifndef GMMREG_THIRD_PARTY_LBFGS_V3P_NETLIB_H_
#define GMMREG_THIRD_PARTY_LBFGS_V3P_NETLIB_H_

/* The same widths as in VXL's f2c.h. */
typedef long v3p_netlib_integer;
typedef long v3p_netlib_logical;
typedef long v3p_netlib_ftnlen;
typedef double v3p_netlib_doublereal;

/* Entry points. */
#define v3p_netlib_lbfgs_ gmmreg_netlib_lbfgs_
#define v3p_netlib_lbfgs_init gmmreg_netlib_lbfgs_init
#define v3p_netlib_setulb_ gmmreg_netlib_setulb_

#ifdef GMMREG_LBFGS_SRC

#define v3p_netlib_const

#define integer v3p_netlib_integer
#define logical v3p_netlib_logical
#define ftnlen v3p_netlib_ftnlen
#define doublereal v3p_netlib_doublereal
#define TRUE_ (1)
#define FALSE_ (0)

/* f2c_strings.c */
#define s_cmp gmmreg_netlib_s_cmp
#define s_copy gmmreg_netlib_s_copy
integer s_cmp(char *a, char *b, ftnlen la, ftnlen lb);
void s_copy(char *a, char *b, ftnlen la, ftnlen lb);

/* BLAS */
#define daxpy_ gmmreg_netlib_daxpy_
#define dcopy_ gmmreg_netlib_dcopy_
#define ddot_ gmmreg_netlib_ddot_
#define dscal_ gmmreg_netlib_dscal_

/* lbfgs.c */
#define lbfgs_ gmmreg_netlib_lbfgs_
#define lb1_ gmmreg_netlib_lb1_
#define mcsrch_ gmmreg_netlib_mcsrch_
#define mcstep_ gmmreg_netlib_mcstep_

/* lbfgsb.c: the first name is used in the source, the second in lbfgsb.h. */
#define setulb_ gmmreg_netlib_setulb_
#define active_ gmmreg_netlib_active_
#define v3p_netlib_active_ gmmreg_netlib_active_
#define bmv_ gmmreg_netlib_bmv_
#define v3p_netlib_bmv_ gmmreg_netlib_bmv_
#define cauchy_ gmmreg_netlib_cauchy_
#define v3p_netlib_cauchy_ gmmreg_netlib_cauchy_
#define cmprlb_ gmmreg_netlib_cmprlb_
#define v3p_netlib_cmprlb_ gmmreg_netlib_cmprlb_
#define dcsrch_ gmmreg_netlib_dcsrch_
#define v3p_netlib_dcsrch_ gmmreg_netlib_dcsrch_
#define dcstep_ gmmreg_netlib_dcstep_
#define v3p_netlib_dcstep_ gmmreg_netlib_dcstep_
#define dpmeps_ gmmreg_netlib_dpmeps_
#define v3p_netlib_dpmeps_ gmmreg_netlib_dpmeps_
#define dtrsl_ gmmreg_netlib_dtrsl_
#define v3p_netlib_dtrsl_ gmmreg_netlib_dtrsl_
#define errclb_ gmmreg_netlib_errclb_
#define v3p_netlib_errclb_ gmmreg_netlib_errclb_
#define formk_ gmmreg_netlib_formk_
#define v3p_netlib_formk_ gmmreg_netlib_formk_
#define formt_ gmmreg_netlib_formt_
#define v3p_netlib_formt_ gmmreg_netlib_formt_
#define freev_ gmmreg_netlib_freev_
#define v3p_netlib_freev_ gmmreg_netlib_freev_
#define hpsolb_ gmmreg_netlib_hpsolb_
#define v3p_netlib_hpsolb_ gmmreg_netlib_hpsolb_
#define lnsrlb_ gmmreg_netlib_lnsrlb_
#define v3p_netlib_lnsrlb_ gmmreg_netlib_lnsrlb_
#define mainlb_ gmmreg_netlib_mainlb_
#define v3p_netlib_mainlb_ gmmreg_netlib_mainlb_
#define matupd_ gmmreg_netlib_matupd_
#define v3p_netlib_matupd_ gmmreg_netlib_matupd_
#define projgr_ gmmreg_netlib_projgr_
#define v3p_netlib_projgr_ gmmreg_netlib_projgr_
#define subsm_ gmmreg_netlib_subsm_
#define v3p_netlib_subsm_ gmmreg_netlib_subsm_
#define prn1lb_ gmmreg_netlib_prn1lb_
#define prn2lb_ gmmreg_netlib_prn2lb_
#define prn3lb_ gmmreg_netlib_prn3lb_
#define timer_ gmmreg_netlib_timer_
#define lbfgsb_local_dpofa_ gmmreg_netlib_lbfgsb_local_dpofa_

#else /* callers */
#define v3p_netlib_const const
#endif

#ifdef __cplusplus
extern "C" {
#endif
#include "lbfgs.h"
#include "lbfgsb.h"
#ifdef __cplusplus
}
#endif

#endif /* GMMREG_THIRD_PARTY_LBFGS_V3P_NETLIB_H_ */

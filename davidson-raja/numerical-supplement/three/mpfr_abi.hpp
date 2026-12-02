// Public MPFR 4.x ABI declarations for minimal installations without mpfr.h.
// Prefer the installed MPFR header whenever it is available.
#include <gmp.h>
using mpfr_prec_t=long; using mpfr_exp_t=long;
typedef struct {mpfr_prec_t prec; int sign; mpfr_exp_t exp; mp_limb_t *limb;} mpfr_struct;
typedef mpfr_struct mpfr_t[1];
enum mpfr_rnd_t {MPFR_RNDN=0,MPFR_RNDZ=1,MPFR_RNDU=2,MPFR_RNDD=3};
extern "C" {
void mpfr_init2(mpfr_t,mpfr_prec_t); void mpfr_clear(mpfr_t);
int mpfr_const_pi(mpfr_t,mpfr_rnd_t); double mpfr_get_d(const mpfr_t,mpfr_rnd_t);
int mpfr_set_d(mpfr_t,double,mpfr_rnd_t);
int mpfr_log(mpfr_t,const mpfr_t,mpfr_rnd_t);int mpfr_cos(mpfr_t,const mpfr_t,mpfr_rnd_t);
int mpfr_sin(mpfr_t,const mpfr_t,mpfr_rnd_t);int mpfr_atan2(mpfr_t,const mpfr_t,const mpfr_t,mpfr_rnd_t);
}

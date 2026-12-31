/* Written for gmmreg: the two f2c runtime functions lbfgsb.c calls, for
   Fortran strings, which are padded with blanks to their length. */
#include <string.h>

#include "v3p_netlib.h"

/* <0, 0 or >0 as a is before, equal to or after b; the shorter one is compared
   as if padded with blanks. */
integer s_cmp(char *a, char *b, ftnlen la, ftnlen lb) {
  const ftnlen n = la > lb ? la : lb;
  ftnlen i;
  for (i = 0; i < n; ++i) {
    const unsigned char ca = i < la ? (unsigned char)a[i] : ' ';
    const unsigned char cb = i < lb ? (unsigned char)b[i] : ' ';
    if (ca != cb) return (integer)ca - (integer)cb;
  }
  return 0;
}

/* a = b, truncated or padded with blanks to la characters. */
void s_copy(char *a, char *b, ftnlen la, ftnlen lb) {
  if (la <= lb) {
    memmove(a, b, la);
  } else {
    memmove(a, b, lb);
    memset(a + lb, ' ', la - lb);
  }
}

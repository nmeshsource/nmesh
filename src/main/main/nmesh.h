/* nmesh.h */
/* Wolfgang Tichy, 1/2019 */

/* this needs to go first: */
#include "sources.h"

#include <math.h>
#include <float.h>
#include <limits.h>
#include <stdlib.h>
#include <stdio.h>
#include <errno.h>
#include <string.h>
#include <stdint.h>      /* for uint64_t */
#include <complex.h>
#ifdef MPI_THREAD_CHECK
#include <pthread.h>
#endif

#include "nmesh_automatic_include.h"

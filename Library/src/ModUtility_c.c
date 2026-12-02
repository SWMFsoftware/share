//  Copyright (C) 2002 Regents of the University of Michigan,
// portions used with permission
// For more information, see http://csem.engin.umich.edu/tools/swmf

// feenableexcept is an extension of the GNU C library
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif

#include <sys/stat.h>
#include <errno.h>
#include <stdio.h>
#include <fenv.h>
#if defined(__APPLE__) && defined(__x86_64__)
#include <xmmintrin.h>
#endif

/** 

@brief Create a directory with permission "perm".

@param path Path to new directory

@return 0 for success, -1 for failure

*/
int make_dir_c(const char *path, int perm, int *mkdir_errno)
{

  // printf("perm= %o\n", perm);
  // Make the directory
  int retval = mkdir(path, perm);

  *mkdir_errno = errno;

  // It is not an error if the directory already exists
  if(errno == EEXIST){
    retval = 0;
  }

  return retval;

}

/**

@brief Switch on the floating point traps: the code stops at an invalid
operation (for example 0/0), a division by zero or an overflow, as with the
-ffpe-trap flag of Fortran compilers. The traps are a property of the process,
so they apply to all code that runs after the call, whatever language or
library it is in.

Intended use in the main program of a C or C++ code:

  #ifdef FPE_TRAP
    enable_fpe_trap();
  #endif

where FPE_TRAP is defined by the debugging flags (DEBUGC in Makefile.conf).
A C++ code has to declare the function as
extern "C" int enable_fpe_trap(void);

On Linux the signal is SIGFPE. On Macs with Apple silicon it is SIGILL
("illegal instruction").

@return 1 if the traps are switched on, 0 if the platform is not supported

*/
int enable_fpe_trap(void)
{
#if defined(__linux__) && defined(__GLIBC__)

  feenableexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
  return 1;

#elif defined(__APPLE__) && defined(__aarch64__)

  fenv_t env;
  fegetenv(&env);
  env.__fpcr |= __fpcr_trap_invalid | __fpcr_trap_divbyzero
    | __fpcr_trap_overflow;
  fesetenv(&env);
  return 1;

#elif defined(__APPLE__) && defined(__x86_64__)

  _MM_SET_EXCEPTION_MASK(_MM_GET_EXCEPTION_MASK()
			 & ~(_MM_MASK_INVALID | _MM_MASK_DIV_ZERO
			     | _MM_MASK_OVERFLOW));
  return 1;

#else

  return 0;

#endif
}

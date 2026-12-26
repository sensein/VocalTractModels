#pragma once
// Stand-in for the header of Matlab, so that Audapter's tracker compiles alone.
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <limits>
#include <cmath>
#include <vector>
#include <stdexcept>
#define mexPrintf printf
inline void mexErrMsgTxt(const char*m){fprintf(stderr,"%s\n",m);exit(1);}

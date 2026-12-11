/* Minimal stand-in for MATLAB's tmwtypes.h, enough to compile MATLAB Coder
 * output (rtwtypes.h includes it for the "MATLAB Host Computer" target).
 * Written for this project's tests; types follow the usual LP64/LLP64 sizes. */
#ifndef KG_TMWTYPES_H
#define KG_TMWTYPES_H
#include <limits.h>
#include <float.h>
typedef signed char int8_T;
typedef unsigned char uint8_T;
typedef short int16_T;
typedef unsigned short uint16_T;
typedef int int32_T;
typedef unsigned int uint32_T;
typedef long long int64_T;
typedef unsigned long long uint64_T;
typedef float real32_T;
typedef double real64_T;
typedef double real_T;
typedef double time_T;
typedef unsigned char boolean_T;
typedef int int_T;
typedef unsigned int uint_T;
typedef unsigned long ulong_T;
typedef unsigned long long ulonglong_T;
typedef char char_T;
typedef unsigned char uchar_T;
typedef char_T byte_T;
typedef struct { real32_T re, im; } creal32_T;
typedef struct { real64_T re, im; } creal64_T;
typedef struct { real_T re, im; } creal_T;
typedef struct { int8_T re, im; } cint8_T;
typedef struct { uint8_T re, im; } cuint8_T;
typedef struct { int16_T re, im; } cint16_T;
typedef struct { uint16_T re, im; } cuint16_T;
typedef struct { int32_T re, im; } cint32_T;
typedef struct { uint32_T re, im; } cuint32_T;
typedef struct { int64_T re, im; } cint64_T;
typedef struct { uint64_T re, im; } cuint64_T;
#ifndef true
#define true (1U)
#endif
#ifndef false
#define false (0U)
#endif
#define MAX_int8_T ((int8_T)(127))
#define MIN_int8_T ((int8_T)(-128))
#define MAX_uint8_T ((uint8_T)(255U))
#define MIN_uint8_T ((uint8_T)(0U))
#define MAX_int16_T ((int16_T)(32767))
#define MIN_int16_T ((int16_T)(-32768))
#define MAX_uint16_T ((uint16_T)(65535U))
#define MIN_uint16_T ((uint16_T)(0U))
#define MAX_int32_T ((int32_T)(2147483647))
#define MIN_int32_T ((int32_T)(-2147483647-1))
#define MAX_uint32_T ((uint32_T)(0xFFFFFFFFU))
#define MIN_uint32_T ((uint32_T)(0U))
#define MAX_int64_T ((int64_T)(9223372036854775807LL))
#define MIN_int64_T ((int64_T)(-9223372036854775807LL-1LL))
#define MAX_uint64_T ((uint64_T)(0xFFFFFFFFFFFFFFFFULL))
#define MIN_uint64_T ((uint64_T)(0ULL))
#endif

#ifndef EDI_BUILD_FLAGS_H
#define EDI_BUILD_FLAGS_H

#define EDI_BUILD_CAPTURE_METHOD "configure-generated header compiled into EDI.so"
#define EDI_BUILD_TIMESTAMP "2026-12-10 22:55:53 EST"
#define EDI_BUILD_HOST "MATH-KY604-AK"
#define EDI_BUILD_R_HOME "/usr/local/lib/R"
#define EDI_BUILD_R_VERSION "R Under development (unstable) (2026-07-27 r90309) -- \"Unsuffered Consequences\""
#define EDI_BUILD_R_CXX20 "ccache g++"
#define EDI_BUILD_R_CXX20STD "-std=gnu++20"
#define EDI_BUILD_R_CXX20FLAGS "-O2 -march=native -Wno-ignored-attributes"
#define EDI_BUILD_R_SHLIB_OPENMP_CXXFLAGS "-fopenmp"
#define EDI_BUILD_ENV_EDI_PORTABLE "1"
#define EDI_BUILD_ENV_EDI_DISABLE_VECTORIZATION "0"
#define EDI_BUILD_ENV_EDI_NATIVE_SPEED "1"
#define EDI_BUILD_ENV_EDI_NATIVE_LTO "0"
#define EDI_BUILD_ENV_EDI_UNITY "1"
#define EDI_BUILD_PKG_CPPFLAGS ""
#define EDI_BUILD_PKG_CXXFLAGS "$(SHLIB_OPENMP_CXXFLAGS) -DNDEBUG -DEIGEN_NO_DEBUG"
#define EDI_BUILD_PKG_LIBS "$(SHLIB_OPENMP_CXXFLAGS) $(LAPACK_LIBS) $(BLAS_LIBS) $(FLIBS) -fstack-protector"

#endif

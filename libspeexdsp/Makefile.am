# Disable automatic dependency tracking if using other tools than gcc and gmake
#AUTOMAKE_OPTIONS = no-dependencies

EXTRA_DIST=echo_diagnostic.m meson.build speexdsp.def

AM_CPPFLAGS = -I$(top_srcdir)/include -I$(top_builddir)/include/speex -I$(top_builddir) @FFT_CFLAGS@

lib_LTLIBRARIES = libspeexdsp.la

# Sources for compilation in the library
if BUILD_KISS_FFT
  FFTSRC=kiss_fft.c _kiss_fft_guts.h kiss_fft.h kiss_fftr.c kiss_fftr.h
else
if BUILD_SMALLFT
  FFTSRC=smallft.c
else
  FFTSRC=
endif
endif

libspeexdsp_la_SOURCES = preprocess.c jitter.c mdf.c fftwrap.c filterbank.c resample.c buffer.c scal.c $(FFTSRC)

if BUILD_RVV_ASM
libspeexdsp_la_SOURCES += rvv_cpu.c resample_rvv_asm.S mdf_rvv_asm.S preprocess_rvv_asm.S filterbank_rvv_asm.S
if BUILD_KISS_FFT
libspeexdsp_la_SOURCES += kiss_fft_rvv_asm.S
endif
if BUILD_SMALLFT
libspeexdsp_la_SOURCES += smallft_rvv_asm.S
endif
endif

noinst_HEADERS = 	arch.h 	bfin.h \
		fixed_arm4.h \
		fixed_arm5e.h 	fixed_bfin.h 	fixed_debug.h 	\
		math_approx.h 		misc_bfin.h 	\
		fftwrap.h \
	filterbank.h fixed_generic.h os_support.h \
	pseudofloat.h smallft.h vorbis_psy.h resample_sse.h resample_neon.h resample_rvv.h \
	kiss_fft_rvv.h mdf_rvv.h preprocess_rvv.h smallft_rvv.h fftwrap_rvv.h filterbank_rvv.h rvv_cpu.h cpu_support.h

libspeexdsp_la_LDFLAGS = -no-undefined -version-info @SPEEXDSP_LT_CURRENT@:@SPEEXDSP_LT_REVISION@:@SPEEXDSP_LT_AGE@
libspeexdsp_la_LIBADD = $(LIBM)

if BUILD_EXAMPLES
noinst_PROGRAMS = testdenoise testecho testjitter testresample testresample2 testresample_reset bench_echo
testdenoise_SOURCES = testdenoise.c
testdenoise_LDADD = libspeexdsp.la @FFT_LIBS@
bench_echo_SOURCES = bench_echo.c
bench_echo_LDADD = libspeexdsp.la @FFT_LIBS@
testecho_SOURCES = testecho.c
testecho_LDADD = libspeexdsp.la @FFT_LIBS@
testjitter_SOURCES = testjitter.c
testjitter_LDADD = libspeexdsp.la @FFT_LIBS@
TESTS = testjitter testresample_reset
testresample_SOURCES = testresample.c
testresample_LDADD = libspeexdsp.la @FFT_LIBS@ @LIBM@
testresample2_SOURCES = testresample2.c
testresample2_LDADD = libspeexdsp.la @FFT_LIBS@ @LIBM@
testresample_reset_SOURCES = testresample_reset.c
testresample_reset_LDADD = libspeexdsp.la @FFT_LIBS@ @LIBM@
endif

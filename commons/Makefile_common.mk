########################################################
#  MMC: Mesh-based Monte Carlo
#  Copyright (C) 2009-2025 Qianqian Fang
#                    <q.fang at neu.edu>
#
#  $Id$
########################################################

########################################################
# Base Makefile for all example/tests and main program
#
# This file specifies the compiler options for compiling
# and linking
########################################################

ROOTDIR ?= ..
MMCDIR  ?= $(ROOTDIR)

MMCSRC :=$(MMCDIR)/src

CUDAHOME ?= /usr/local/cuda
OPTIXHOME ?= /usr/local/optix

CXX        := g++
AR         := $(CC)
CUDACC     :=nvcc
BIN        := $(MMCDIR)/bin
BUILT      := built
BINDIR     := $(BIN)
OBJDIR 	   := $(BUILT)
CCFLAGS    += -c -Wall -g -DMCX_EMBED_CL -fno-strict-aliasing#-pedantic -std=c99 -mfpmath=sse -ffast-math -mtune=core2
CXXFLAGS   += -std=c++11
PTXFLAGS   += -O3 -ptx --expt-relaxed-constexpr -use_fast_math
INCLUDEDIR := $(MMCDIR)/src
AROUTPUT   += -o
MAKE       ?= make


LIBOPENCLDIR ?= /usr/local/cuda/lib64
LIBOPENCL  ?=-lOpenCL
EXTRALIB   += -lm -lstdc++ -lpthread -L$(LIBOPENCLDIR)   # pthreads: jdai's parallel zlib/gzip

OPENMP     := -fopenmp
OPENMPLIB  := -fopenmp
FASTMATH   := #-ffast-math
CUCCOPT    +=-Xcompiler $(OPENMP) -use_fast_math -Xptxas -O3,-v
CUDA_STATIC=--cudart static -Xcompiler "-static-libgcc -static-libstdc++"
SSEFLAGS   :=-DMMC_USE_SSE -DHAVE_SSE2 -msse -msse2 -msse3 -mssse3 -msse4.1

ECHO	   := echo
MKDIR      := mkdir

# mmclab and pmmc (MCX_CONTAINER) read and write no files: only the command line builds the JSON,
# BJData and JData unit and jdai (jdai/jdai.hpp)
ifeq (,$(filter $(MAKECMDGOALS),mex oct mexomp octomp cudamex cudaoct optixmex optixoct))
    FILES+=mmc mmc_jdata jdai/jdai_impl mmc_neurojson
endif

MEXLINKLIBS=-L"\$$MATLABROOT/extern/lib/\$$ARCH" -L"\$$MATLABROOT/bin/\$$ARCH" -lmx -lmex

ARCH = $(shell uname -m)
ifeq ($(findstring x86_64,$(ARCH)), x86_64)
     CCFLAGS+=-m64
     PTXFLAGS+=-m64
endif

ISCLANG = $(shell $(CC) --version | grep clang)

MEXLINKOPT +=$(OPENMPLIB)
MKMEX      :=mex
MKMEXOPT    =CC='$(CC)' CXX='$(CXX)' LINKLIBS="$(MEXLINKLIBS) $(MEXLINKOPT)" COMPFLAGS='' DEFINES='' CXXLIBS='$$CXXLIBS $(MEXLINKOPT) $(LIBOPENCL) $(LIBCUDART)' CXXFLAGS='$$CXXFLAGS $(CCFLAGS) $(USERCCFLAGS)' $(FASTMATH) -cxx -outdir $(BINDIR)
MKOCT      :=mkoctfile -v

DLLFLAG=-fPIC

PLATFORM = $(shell uname -s)
ifeq ($(findstring MINGW64,$(PLATFORM)), MINGW64)
    MW_MINGW64_LOC?=/c/msys64/usr/
    MKMEX      :=cmd //c mex.bat
    INCLUDEDIRS+=-I"./mingw64/include"
    LIBOPENCL   ="c:\Windows\System32\OpenCL.dll"
    MKMEXOPT    =-f mexopts_msys2_gcc.xml COMPFLAGS='$$COMPFLAGS $(CCFLAGS) $(USERCCFLAGS)' LDFLAGS='$$LDFLAGS -static $(OPENMPLIB) $(LIBOPENCL) $(MEXLINKOPT)' $(FASTMATH) -outdir ../mmclab
    EXTRALIB   +=-static
    CCFLAGS    +=-D__USE_MINGW_ANSI_STDIO=1
    DLLFLAG    =
    MEXLINKLIBS="\$$LINKLIBS"
else ifeq ($(findstring MSYS,$(PLATFORM)), MSYS)
    MKMEX      :=cmd //c mex.bat
    INCLUDEDIRS+=-I"./mingw64/include"
    LIBOPENCL   ="c:\Windows\System32\OpenCL.dll"
    MKMEXOPT    =-f mexopts_msys2_gcc.xml COMPFLAGS='$$COMPFLAGS $(CCFLAGS) $(USERCCFLAGS)' LDFLAGS='$$LDFLAGS -static $(OPENMPLIB) $(LIBOPENCL) $(MEXLINKOPT)' $(FASTMATH) -outdir ../mmclab
    EXTRALIB   +=-static
    CCFLAGS    +=-D__USE_MINGW_ANSI_STDIO=1
    DLLFLAG    =
    MEXLINKLIBS="\$$LINKLIBS"
else ifeq ($(findstring CYGWIN,$(PLATFORM)), CYGWIN)
    MKMEX      :=cmd /c mex.bat
    MKMEXOPT    =-f mexopts_msys2_gcc.xml COMPFLAGS='$$COMPFLAGS $(CCFLAGS) $(USERCCFLAGS)' LDFLAGS='$$LDFLAGS -static $(OPENMPLIB) $(LIBOPENCL) $(MEXLINKOPT)' $(FASTMATH) -outdir ../mmclab
    LIBOPENCL   ="c:\Windows\System32\OpenCL.dll"
    INCLUDEDIRS+=-I"./mingw64/include"
    EXTRALIB   +=-static
    CCFLAGS    +=-D__USE_MINGW_ANSI_STDIO=1
    DLLFLAG     =
    MEXLINKLIBS="\$$LINKLIBS"
else ifeq ($(findstring Darwin,$(PLATFORM)), Darwin)
    INCLUDEDIRS=-I/System/Library/Frameworks/OpenCL.framework/Headers -I/usr/local/include -I/opt/homebrew/opt/libomp/include
    LIBOPENCL=-framework OpenCL
    LIBOPENCLDIR=/System/Library/Frameworks/OpenCL.framework/Versions/A
    ifeq ($(ISCLANG),)
        OPENMPLIB=-static-libgcc -static-libstdc++ $(shell $(CC) --print-file-name=libgomp.a)
        OPENMP=-fopenmp
    else
        ifneq (,$(wildcard /opt/homebrew/opt/libomp/lib/libomp.a))  # brew on arm64 Apple installs libomp to /opt/homebrew/opt
            ifneq (,$(filter mex,$(MAKECMDGOALS)))
                OPENMPLIB=-lomp
            else
                OPENMPLIB=/opt/homebrew/opt/libomp/lib/libomp.a
            endif
        else
            OPENMPLIB=/usr/local/lib/libomp.a
        endif
        OPENMP=-Xclang -fopenmp
    endif
    CUDA_STATIC=--cudart static
endif

.DEFAULT_GOAL := ssemath

ifeq ($(findstring Darwin,$(PLATFORM)), Darwin)
    ifeq ($(findstring arm64,$(ARCH)), arm64)
       .DEFAULT_GOAL := omp
       ifneq (,$(filter $(MAKECMDGOALS),mex oct))
           SSEFLAGS=
       endif
    endif
endif

ifeq ($(BACKEND),ocelot)
  LINKOPT=-L/usr/local/lib `OcelotConfig -l` -ltinfo
  CUCCOPT=-D__STRICT_ANSI__ -g #--maxrregcount 32
else ifeq ($(BACKEND),cudastatic)
  ifeq ($(findstring Darwin,$(PLATFORM)), Darwin)
      ifeq ($(ISCLANG),)
          CUDART=-lcudadevrt -lcudart_static -ldl -static-libgcc -static-libstdc++
      else
          CUDART=-lcudadevrt -lcudart_static -ldl /usr/local/lib/libomp.a
      endif
  else
      CUDART=-lcudadevrt -lcudart_static -ldl -lrt -static-libgcc -static-libstdc++
  endif
  LINKOPT=-L/usr/local/cuda/lib -lm $(CUDART)
  CUCCOPT+=-g -lineinfo -Xcompiler -Wall#-arch compute_20 #--maxrregcount 32
else
  LINKOPT=-L/usr/local/cuda/lib -lm $(CUDART)
  CUCCOPT+=-g -lineinfo -Xcompiler -Wall#-arch compute_20 #--maxrregcount 32
endif

# a fat binary: native code for each GPU generation from Maxwell (sm_52) to Ampere (sm_86), and the
# PTX of the newest for later GPUs to JIT. PTX targeting a pre-Volta GPU (nvcc's default sm_52,
# or -arch=sm_35) runs the mmc kernel 2-3x slower on Volta and newer GPUs, even compiled for them;
# only the architectures this nvcc lists are used
CUDA_ARCHS ?= 52 60 70 75 80 86
CUDA_SMS    = $(filter $(CUDA_ARCHS),$(patsubst sm_%,%,$(shell $(CUDACC) --list-gpu-code 2> /dev/null)))
CUGENCODE  ?= $(foreach sm,$(CUDA_SMS),-gencode=arch=compute_$(sm),code=sm_$(sm)) \
              $(if $(CUDA_SMS),-gencode=arch=compute_$(lastword $(CUDA_SMS))$(comma)code=compute_$(lastword $(CUDA_SMS)))
comma      := ,

INCLUDEDIR+=$(INCLUDEDIRS)
EXTRALIB+=$(LIBOPENCL)

NACL_SDK_ROOT ?= ../../../nacl
OSNAME := $(shell echo $(PLATFORM) | tr A-Z a-z)
PNACL_TC_PATH := $(abspath $(NACL_SDK_ROOT)/toolchain/$(OSNAME)_pnacl)

DOXY       := doxygen
DOCDIR     := $(MMCDIR)/doc

ifeq ($(CC),icc)
	OPENMP   := -qopenmp
	OPENMPLIB:= $(OPENMP)
	FASTMATH :=
	EXTRALIB :=
endif

ifeq ($(CC),clang)
        OPENMP   := -Xpreprocessor -fopenmp
        OPENMPLIB:= -lomp
endif

# the mex and oct C objects print the log of cfg.flog=2 with mexPrintf, to the MATLAB/Octave console
ifneq (,$(filter $(MAKECMDGOALS),mex cudamex optixmex mexomp oct cudaoct optixoct octomp))
        CCFLAGS+=-DMATLAB_MEX_FILE
endif

ARFLAGS    :=

OBJSUFFIX  := .o
BINSUFFIX  :=
CLHEADER   :=.clh
PTXSUFFIX  :=.ptx

OBJS       := $(addprefix $(OBJDIR)/, $(FILES))
OBJS       := $(subst $(OBJDIR)/$(MMCSRC)/,$(MMCSRC)/,$(OBJS))
OBJS       := $(addsuffix $(OBJSUFFIX), $(OBJS))
CLSOURCE   := $(addsuffix $(CLHEADER), $(CLPROGRAM))

PTXFILE    := $(addprefix $(OBJDIR)/, $(OPTIXPROGRAM))
PTXFILE    := $(addsuffix $(PTXSUFFIX), $(PTXFILE))

release:   CCFLAGS+= -O3
sse ssemath mex oct: CCFLAGS+=$(SSEFLAGS)
sse ssemath omp mex oct mexomp octomp:   CCFLAGS+= -O3 $(OPENMP) $(FASTMATH)
sse ssemath omp:   ARFLAGS+= $(OPENMPLIB) $(FASTMATH)
ssemath:   CCFLAGS+=-DUSE_SSE2 -DMMC_USE_SSE_MATH
mex mexomp:        ARFLAGS+=$(MKMEXOPT)
prof:      CCFLAGS+= -O3 -pg
prof:      ARFLAGS+= -O3 -g -pg

web: CCFLAGS+= -DMMC_USE_SSE -DHAVE_SSE2 -msse -msse2 -msse3 -mssse3
web: CCFLAGS+= -O3 $(OPENMP) $(FASTMATH)
web: ARFLAGS+= $(OPENMPLIB) $(FASTMATH) -DUSE_SSE2 -DMMC_USE_SSE_MATH
web: CFLAGS+=-D__SSE__ -D__SSE2__
web: CC=emcc
web: BINDIR:=webmmc
web: AR=emcc
web: EXTRALIB=-s SIMD=1 -s WASM=1 -s EXTRA_EXPORTED_RUNTIME_METHODS='["cwrap"]' -s FORCE_FILESYSTEM=1 -o $(BINDIR)/webmmc.html

mex oct mexomp octomp:   EXTRALIB=
mex oct mexomp octomp:   CCFLAGS+=$(DLLFLAG) -DMCX_CONTAINER
mex oct mexomp octomp:   CUCCOPT+=-DMCX_CONTAINER
mex oct mexomp octomp:   CPPFLAGS+=-g $(DLLFLAG) -DMCX_CONTAINER
mex oct mexomp octomp:   BINDIR=../mmclab
mex mexomp:     AR=$(MKMEX)
mex mexomp:     AROUTPUT=-output
mex mexomp:     ARFLAGS+=mmclab.cpp -I$(INCLUDEDIR)

OCT_LDFLAGS := $(shell mkoctfile -p LDFLAGS)

oct:            BINARY=mmc.mex
oct octomp:     ARFLAGS+=--mex -DMATLAB_MEX_FILE mmclab.cpp -I$(INCLUDEDIR)
oct octomp:     AR=CC=$(CC) CXX=$(CXX) LDFLAGS='$(OCT_LDFLAGS) $(OPENMPLIB) $(LIBOPENCL) $(LIBCUDART) $(MEXLINKOPT)' CPPFLAGS='$(CCFLAGS) $(USERCCFLAGS)' XTRA_CXXFLAGS='-std=c++11' $(USEROCTOPT) $(MKOCT)
oct octomp:     USERARFLAGS+=-o $(BINDIR)/mmc

debug:     sse
debug:     CUCCOPT+=-DMCX_DEBUG

TARGETSUFFIX:=$(suffix $(BINARY))

ifeq ($(TARGETSUFFIX),.so)
	CCFLAGS+= $(DLLFLAG)
	ARFLAGS+= -shared -Wl,-soname,$(BINARY).1
endif

ifeq ($(TARGETSUFFIX),.a)
        CCFLAGS+=
	AR         := ar
	ARFLAGS    := cr
	AROUTPUT   :=
	EXTRALIB   :=
	OPENMPLIB  :=
endif

cuda: ssemath
cudamex: mex
cudaoct: oct
optix: cuda
optixmex: cudamex
optixoct: cudaoct
trinity: cuda

all release sse ssemath prof omp mex oct mexomp octomp web debug cuda optix optixmex optixoct: $(SUBDIRS) $(BINDIR)/$(BINARY)

$(SUBDIRS):
	$(MAKE) -C $@ --no-print-directory

makedirs:
	@if test ! -d $(OBJDIR); then $(MKDIR) $(OBJDIR); fi
	@if test ! -d $(OBJDIR)/jdai; then $(MKDIR) $(OBJDIR)/jdai; fi
	@if test ! -d $(BINDIR); then $(MKDIR) $(BINDIR); fi

makedocdir:
	@if test ! -d $(DOCDIR); then $(MKDIR) $(DOCDIR); fi

.SUFFIXES : $(OBJSUFFIX) .cpp

##  Compile .cu files to .ptx ##
$(OBJDIR)/%$(PTXSUFFIX): %.cu
	@$(ECHO) Building $@
	$(CUDACC) $(PTXFLAGS) $(USERCCFLAGS) -o $@  $<

##  Ensure ptx-embedded .cpp depends on .ptx file ##
ifneq ($(PTXSOURCE),)
$(OBJDIR)/$(PTXSOURCE)$(OBJSUFFIX): $(PTXFILE)
endif

##  Compile .cu files ##
$(OBJDIR)/%$(OBJSUFFIX): %.cu
	$(CUDACC) -c $(CUCCOPT) $(CUGENCODE) -o $@  $<

##  Compile .cpp files ##
$(OBJDIR)/%$(OBJSUFFIX): %.cpp
	@$(ECHO) Building $@
	$(CXX) $(CCFLAGS) $(CXXFLAGS) $(USERCCFLAGS) -I$(INCLUDEDIR) -o $@  $<

##  Compile .cpp files ##
%$(OBJSUFFIX): %.cpp
	@$(ECHO) Building $@
	$(CXX) $(CCFLAGS) $(USERCCFLAGS) -I$(INCLUDEDIR) -o $@  $<

##  Compile .c files  ##
$(OBJDIR)/%$(OBJSUFFIX): %.c
	@$(ECHO) Building $@
	$(CC) $(CCFLAGS) $(USERCCFLAGS) -I$(INCLUDEDIR) -o $@  $<

%$(CLHEADER): %.cl
	xxd -i $(CLPROGRAM).cl | sed 's/\([0-9a-f]\)$$/\0, 0x00/' > $(CLPROGRAM).clh

##  Link  ##
$(BINDIR)/$(BINARY): makedirs $(CLSOURCE) $(OBJS)
	@$(ECHO) Building $@
	$(AR)  $(ARFLAGS) $(AROUTPUT) $@ $(OBJS) $(USERARFLAGS) $(EXTRALIB)


## the JSON/JData unit uses the jdai header; jdai_impl compiles its implementation once, optimized ##
$(OBJDIR)/mmc_jdata$(OBJSUFFIX): mcx_jdata.hpp jdai/jdai.hpp
$(OBJDIR)/jdai/jdai_impl$(OBJSUFFIX): jdai/jdai.hpp
$(OBJDIR)/jdai/jdai_impl$(OBJSUFFIX) $(OBJDIR)/mmc_jdata$(OBJSUFFIX): CCFLAGS+=-O3

##  Documentation  ##
doc: makedocdir
	$(DOXY) $(DOXYCFG)

## Clean
clean:
	rm -rf $(OBJS) $(OBJDIR) $(BINDIR) $(DOCDIR) $(PTXFILE)
ifdef SUBDIRS
	for i in $(SUBDIRS); do $(MAKE) --no-print-directory -C $$i clean; done
endif

# derived the astyle settings from https://github.com/nlohmann/json
pretty:
	astyle \
	    --style=attach \
	    --indent=spaces=4 \
	    --indent-modifiers \
	    --indent-switches \
	    --indent-preproc-block \
	    --indent-preproc-define \
	    --indent-col1-comments \
	    --pad-oper \
	    --pad-header \
	    --align-pointer=type \
	    --align-reference=type \
	    --add-brackets \
	    --convert-tabs \
	    --lineend=linux \
	    --preserve-date \
	    --suffix=none \
	    --formatted \
	    --break-blocks \
	    --exclude=mmc_bench.c \
	   "*.c" "*.h" "*.cpp" "*.cu" "*.cl"

.PHONY: regression clean arch makedirs dep $(SUBDIRS)

# Test whether necessary environment variables are defined; if not, exit
ifndef HOST_NAME
  $(error HOST_NAME not defined)
endif
ifndef COMPILER
  $(error COMPILER not defined)
endif

SRCB2    = ${PWD}
SRCDIR   = ${SRCB2}/src
DOCDIR   = ${SRCDIR}/documentation
PYTHON  ?= python
TAGSLIST =
SOLPSINCLUDE ?=
AMDIR    = ${SRCB2}/Database/trim.data/refl.data

MAKETAGS ?= ctags -e -f

MAKES = ${SRCB2}/Makefile
DEFINES = ${B25_DEFINES} ${SOLPS_CPP}
# Include global SOLPS compiler settings
ifndef SOLPS_CPP
  NODENAME = $(shell echo `hostname`)
  ifeq ($(shell [ -e ${SOLPSTOP}/SETUP/config.${HOST_NAME}.${COMPILER} ] && echo yes || echo no ),yes)
    include ${SOLPSTOP}/SETUP/config.${HOST_NAME}.${COMPILER}
    MAKES += ${SOLPSTOP}/SETUP/setup.csh.${HOST_NAME}.${COMPILER} ${SOLPSTOP}/SETUP/config.${HOST_NAME}.${COMPILER}
  else
    $(warning ${SOLPSTOP}/SETUP/config.${HOST_NAME}.${COMPILER} not found. Assuming stand-alone compilation.)
  endif
  ifeq ($(shell [ -e ${SOLPSTOP}/SETUP/config.common.${COMPILER} ] && echo yes || echo no ),yes)
    include ${SOLPSTOP}/SETUP/config.common.${COMPILER}
    MAKES += ${SOLPSTOP}/SETUP/config.common.${COMPILER}
  endif
  ifeq ($(shell [ -e ${SOLPSTOP}/SETUP/config.${HOST_NAME}.${COMPILER}.local ] && echo yes || echo no ),yes)
    include ${SOLPSTOP}/SETUP/config.${HOST_NAME}.${COMPILER}.local
    MAKES += ${SOLPSTOP}/SETUP/config.${HOST_NAME}.${COMPILER}.local
  endif
else
  MAKES += ${SOLPSTOP}/Makefile ${SOLPSTOP}/SETUP/setup.csh.${HOST_NAME}.${COMPILER} ${SOLPSTOP}/SETUP/config.${HOST_NAME}.${COMPILER}
  ifeq ($(shell [ -e ${SOLPSTOP}/SETUP/config.common.${COMPILER} ] && echo yes || echo no ),yes)
    MAKES += ${SOLPSTOP}/SETUP/config.common.${COMPILER}
  endif
  ifeq ($(shell [ -e ${SOLPSTOP}/SETUP/config.${HOST_NAME}.${COMPILER}.local ] && echo yes || echo no ),yes)
    MAKES += ${SOLPSTOP}/SETUP/config.${HOST_NAME}.${COMPILER}.local
  endif
endif
ifeq ($(shell [ -e ${SOLPSTOP}/SETUP/setup.csh.${HOST_NAME}.${COMPILER}.local ] && echo yes || echo no ),yes)
  MAKES += ${SOLPSTOP}/SETUP/setup.csh.${HOST_NAME}.${COMPILER}.local
endif

ifdef USE_EIRENE
  ifndef SOLPSTOP
    $(error SOLPSTOP not defined, but trying to compile with Eirene)
  endif
endif
ifdef SOLPS_MPI
  ifndef USE_MPI
    USE_MPI = -DUSE_MPI
  endif
endif
ifdef SOLPS_OPENMP
  ifndef USE_OPENMP
    USE_OPENMP = -D_OPENMP
  endif
endif

# Default prefix for OBJDIR: standalone
PREF_OBJDIR = standalone
ifdef USE_EIRENE
PREF_OBJDIR = couple_SOLPS-ITER
endif

# Extensions for object directories when various options are used
ifdef USE_IMPGYRO
EXT_IMPGYRO = .ig
else
ifdef SOLPS_MPI
EXT_MPI = .mpi
endif
endif
ifdef SOLPS_OPENMP
EXT_OPENMP = .openmp
endif
ifdef SOLPS_DEBUG
EXT_DEBUG = .debug
IMAS_AMNS_DEBUG = yes
else
IMAS_AMNS_DEBUG = no
endif
ifdef DIFF_D
EXT_DIFF = .diff_d
DIFF = yes
DIFFDIR = builds/differentiated_files${EXT_DIFF}
endif
ifdef DIFF_B
EXT_DIFF = .diff_b
DIFF = yes
DIFFDIR = builds/differentiated_files${EXT_DIFF}
endif
ifdef DIFF_DD
EXT_DIFF = .diff_dd
DIFF = yes
DIFFDIR = builds/differentiated_files${EXT_DIFF}
endif
ifdef TGT
EXT_DIFF = .tgt
DIFF = yes
DIFFDIR = src/differentiation/tangent
endif
ifdef ADJ
EXT_DIFF = .adj
DIFF = yes
DIFFDIR = src/differentiation/adjoint
endif
ifdef HESS_TGT
EXT_DIFF = .hess_tgt
DIFF = yes
DIFFDIR = src/differentiation/hessian_tgt
endif
TOOLCHAIN = ${COMPILER}${EXT_OPENMP}${EXT_MPI}${EXT_IMPGYRO}${EXT_DIFF}${EXT_DEBUG}

# Directory where objectcode/binaries will be created
OBJDIR = ${SRCB2}/builds/${PREF_OBJDIR}.${HOST_NAME}.${TOOLCHAIN}
OBNDIR = ${SRCB2}/builds/standalone.${HOST_NAME}.${COMPILER}${EXT_DEBUG}

# If compiling with Eirene, look in default place for Eirene sources/lib
ifdef USE_EIRENE
  SRCEIR = ${SOLPSTOP}/modules/Eirene/src
  EIRDIR = ${SOLPSTOP}/modules/Eirene/builds/couple_SOLPS-ITER.${HOST_NAME}.${COMPILER}${EXT_OPENMP}${EXT_MPI}${EXT_IMPGYRO}${EXT_DEBUG}
endif
ifdef SOLPSTOP
  NCSDIR = ${SOLPSTOP}/scripts/nc2text_simple
  NCODIR = ${SOLPSTOP}/scripts/${HOST_NAME}.${COMPILER}${EXT_DEBUG}
endif

# Defines MPI_VERSION, which is the MPI version number
ifdef USE_IMPGYRO
  USE_MPI ?= -DUSE_MPI
  include ${OBJDIR}/mpiversion.mk
else
 ifdef SOLPS_MPI
  include ${OBJDIR}/mpiversion.mk
 endif
endif

ifndef SKIP_LISTOBJ_INCLUDE
$(shell awk 'FNR==1{if(!/^OBJS *=/){e=1;exit}} END{exit e}' \
        ${OBJDIR}/LISTOBJ 2>/dev/null || rm -f ${OBJDIR}/LISTOBJ)
ifeq ($(shell [ -e ${OBJDIR}/LISTOBJ ] && echo yes || echo no ),yes)
  include ${OBJDIR}/LISTOBJ
endif
endif
include ${SRCB2}/config/compile
MAKES += ${SRCB2}/config/compile ${SRCB2}/config/config.${HOST_NAME}.${COMPILER}
ifeq ($(shell [ -e ${SRCB2}/config/config.${HOST_NAME}.${COMPILER}.local ] && echo yes || echo no ),yes)
  include ${SRCB2}/config/config.${HOST_NAME}.${COMPILER}.local
  MAKES += ${SRCB2}/config/config.${HOST_NAME}.${COMPILER}.local
endif

# Verify that some needed variables are defined
ifndef LD_MSCL
ifndef SOLPS_CPP
$(error LD_MSCL not defined!)
else
$(error LD_MSCL not defined. Run the install_dependencies script first.)
endif
endif

# Add external includes first
ifdef NCDIR
SOLPSINCLUDE += -I${NCDIR}/include
ifeq ($(UNAME),Darwin)
SOLPSINCLUDE += -I${NCFDIR}/include
endif
endif

ifdef USE_IMPGYRO
SOLPSINCLUDE += ${MPI_CPP}
else
ifdef SOLPS_MPI
SOLPSINCLUDE += ${MPI_CPP}
else
SOLPSINCLUDE += -I${SRCDIR}/mpi_dummy
endif
endif

ifdef MDSPLUS_DIR
ifndef LD_MDSPLUS
LD_MDSPLUS ?= -L${MDSPLUS_DIR}/lib -lMdsLib_client
endif
SOLPSINCLUDE += -I${MDSPLUS_DIR}/include
ifndef SOLPS_CPP
DEFINES += -DMDSPLUS
endif
endif

ifdef IMAS_PREFIX
ifeq ($(shell test ${IMAS_MINOR_VERSION} -ge 12; echo $$?),0)
ifeq ($(shell test ${GGD_MAJOR_VERSION} -eq 0; echo $$?),0)
$(warning Asking for an IMAS build but missing a GGD module: build may be incomplete)
endif
endif
endif

# Compiler options with no optimizations
FNOPTS = $(shell echo ${FCOPTS} | sed -e 's:-O[1-3]:-O0:')

# If compiling with Paraview Catalyst
ifdef LD_CATALYST
SRCCAT = ${SRCDIR}/catalyst
PARAVIEW_MAJOR_VERSION ?= `paraview --version | cut -d '.' -f 1 | cut -d ' ' -f 3`
CMAKE_MAJOR_VERSION ?= `cmake --version | head -1 | cut -d ' ' -f 3 | cut -d '.' -f 1`
ifeq ($(shell test ${CMAKE_MAJOR_VERSION} -gt 2; echo $$?),0)
PARAVIEW_INCLUDE ?= $(shell paraview-config --cppflags)
else
PARAVIEW_INCLUDE ?= $(shell paraview-config --include)
endif
else
PARAVIEW_INCLUDE =
endif

# Local includes
BASEDIR = ${OBJDIR}
INCLOCAL = ${SRCDIR}/include.local
MODLOCAL = ${SRCDIR}/modules.local
SRCLOCAL = ${SRCB2}/src.local
SOLPS4 = ${SOLPSTOP}/modules/solps4-5/src/solps4_B2
EIR4 = ${SOLPSTOP}/modules/solps4-5/src/Eirene_modules
ifndef DIFF
ifeq ($(shell [ -d ${MODLOCAL} ] && echo yes || echo no ),yes)
SOLPSINCLUDE += -I${MODLOCAL}
TAGSLIST += ${MODLOCAL}/*.F
endif
ifeq ($(shell [ -d ${SRCLOCAL} ] && echo yes || echo no ),yes)
SOLPSINCLUDE += -I${SRCLOCAL}
TAGSLIST += ${SRCLOCAL}/*.F
endif
ifeq ($(shell [ -d ${INCLOCAL} ] && echo yes || echo no ),yes)
SOLPSINCLUDE += -I${INCLOCAL}
TAGSLIST += ${INCLOCAL}/*.*
endif
endif
SOLPSINCLUDE += -I${SRCDIR}/common -I${SRCDIR}/include
SOLPS4INCLUDE = -I${SOLPSTOP}/modules/solps4-5/src/B2_include
TAGSLIST += ${SRCDIR}/include/*.* ${SRCDIR}/common/*.* ${SRCDIR}/common/COUPLE/*.F ${SRCDIR}/*/*.F ${SRCDIR}/*/*.F90 ${SRCDIR}/*/*/*.F ${SRCDIR}/*/*/*.F90 ${DOCDIR}/*.xml ${DOCDIR}/*.py
ifdef DIFF
SOLPSINCLUDE += -I${SRCB2}/${DIFFDIR}
##SOLPSINCLUDE += -I${SRCDIR}/differentiated_files${EXT_DIFF}
TAGSLIST += ${SRCB2}/${DIFFDIR}/*.F*
#TAGSLIST += ${SRCDIR}/differentiated_files${EXT_DIFF}/*.F
IDSDIFFMODS = ${patsubst %,${SRCDIR}/ids/%,b2mod_cellhelper.F90 b2mod_connectivity.F90 b2mod_constants.F90 b2mod_grid_mapping.F90 b2mod_interp.F90 carre_constants.F90 helper.F90 logging.F90 tradui_constants.F90}
endif
ifdef TAO
SOLPSINCLUDE += -I${PETSC_DIR}/include
MODINCLUDE += -I${PETSC_DIR}/include
ifdef PETSC_ARCH
ifeq ($(shell [ -d ${PETSC_DIR}/${PETSC_ARCH}/include ] && echo yes || echo no ),yes)
SOLPSINCLUDE += -I${PETSC_DIR}/${PETSC_ARCH}/include
MODINCLUDE += -I${PETSC_DIR}/${PETSC_ARCH}/include
endif
endif
endif

ifdef USE_MPI
DPFINES += ${USE_MPI}
else
ifeq ($(shell [ -d ${SOLPSTOP}/modules/solps4-5/src/Eirene_commons ] && echo yes || echo no ),yes)
SOLPS4INCLUDE += -I${SOLPSTOP}/modules/solps4-5/src/Eirene_commons
endif
endif
ifdef USE_OPENMP
DPFINES += ${USE_OPENMP}
endif
ifdef USE_IMPGYRO
DPFINES += ${USE_IMPGYRO}
endif
ifdef PERFMON
DEFINES += ${PERFMON}
endif
ifdef USE_EIRENE
DEFINES += ${USE_EIRENE}
endif
ifdef SOLPS_DEBUG
DEFINES += -DDBG
endif
ifdef FIXED_POINT
DEFINES += -DFIXED_POINT
endif
ifdef DIFF_D
DEFINES += -DTGT
endif
ifdef DIFF_B
DEFINES += -DADJ
endif
ifdef DIFF_DD
DEFINES += -DHESS
endif
ifdef TGT
DEFINES += -DTGT
endif
#ifdef HESS_TGT
#DEFINES += -DHESS_TGT
#endif
ifdef ADJ
DEFINES += -DADJ
endif
ifdef TEST_MAP
DEFINES += -DTEST_MAP
endif

# PARDISO is provided by MKL: enable it only when MKL is on the link line
ifneq ($(findstring -lmkl_,${LD_NAG} ${LD_MKL}),)
DEFINES += -DPARDISO
endif

# Switches to disable individual OpenMP regions, for debugging
# uncomment to activate
#
# It is not necessary to define all these flags to completely disable the
# OpenMP parallelization, in order to do that, just compile without OpenMP
# compiler options (ifort -qopenmp or similar)

ifdef SOLPS_OPENMP
#DPFINES += -DNO_OPENMP_B2NEWS_UNDERSCORE_LOOP1
#DPFINES += -DNO_OPENMP_B2NEWS_UNDERSCORE_LOOP2
#DPFINES += -DNO_OPENMP_B2NEWS_UNDERSCORE_LOOP3
#DPFINES += -DNO_OPENMP_B2NEWS_UNDERSCORE_M_LOOP1
#DPFINES += -DNO_OPENMP_B2NEWS_UNDERSCORE_M_LOOP2
#DPFINES += -DNO_OPENMP_B2NEWS_UNDERSCORE_M_LOOP3
#DPFINES += -DNO_OPENMP_B2NPMO
#DPFINES += -DNO_OPENMP_B2SIFRTF_LOOP1
#DPFINES += -DNO_OPENMP_B2SIFRTF_LOOP2
#DPFINES += -DNO_OPENMP_B2SPCX
#DPFINES += -DNO_OPENMP_B2SPEL
#DPFINES += -DNO_OPENMP_B2SQCX
#DPFINES += -DNO_OPENMP_B2SQEL
#DPFINES += -DNO_OPENMP_B2SRDT
#DPFINES += -DNO_OPENMP_B2SRST
#DPFINES += -DNO_OPENMP_B2STBC
#DPFINES += -DNO_OPENMP_B2STBR
#DPFINES += -DNO_OPENMP_B2STCX
#DPFINES += -DNO_OPENMP_B2STEL
#DPFINES += -DNO_OPENMP_B2TFRN
#DPFINES += -DNO_OPENMP_B2TLC0
#DPFINES += -DNO_OPENMP_B2TLH0
#DPFINES += -DNO_OPENMP_B2TLV0
#DPFINES += -DNO_OPENMP_B2TQCA
#DPFINES += -DNO_OPENMP_B2TQIN
#DPFINES += -DNO_OPENMP_B2TRCL
#DPFINES += -DNO_OPENMP_B2TRNO
#DPFINES += -DNO_OPENMP_B2USHT
#DPFINES += -DNO_OPENMP_B2XPFE
#DPFINES += -DNO_OPENMP_MYBLAS
#DPFINES += -DNO_OPENMP_SFILL
endif

VHEAD =
ifeq ($(shell [ -d ${MODLOCAL} ] && echo yes || echo no ),yes)
VHEAD+=${MODLOCAL}:
endif
ifeq ($(shell [ -d ${SRCLOCAL} ] && echo yes || echo no ),yes)
VHEAD+=${SRCLOCAL}:
endif
# Required spacing variables for substitution
space :=
space +=
empty :=
#VPATH=$(subst $(space),$(empty),${VHEAD}${SRCDIR}/modules:${SRCDIR}/b2aux:${SRCDIR}/convert:${SRCDIR}/documentation:${SRCDIR}/driver:${SRCDIR}/equations:${SRCDIR}/input:${SRCDIR}/output:${SRCDIR}/postprocessing:${SRCDIR}/preprocessing:${SRCDIR}/solvers:${SRCDIR}/sources:${SRCDIR}/transport:${SRCDIR}/utility:${SRCDIR}/b2plot:${SRCDIR}/user)
VPATH=${VHEAD}${SRCDIR}/modules:${SRCDIR}/b2aux:${SRCDIR}/convert:${SRCDIR}/documentation:${SRCDIR}/driver:${SRCDIR}/equations:${SRCDIR}/input:${SRCDIR}/output:${SRCDIR}/postprocessing:${SRCDIR}/preprocessing:${SRCDIR}/solvers:${SRCDIR}/sources:${SRCDIR}/transport:${SRCDIR}/utility:${SRCDIR}/b2plot:${SRCDIR}/user
FPATH := ${VPATH}
VPATH += :${SRCDIR}/test
VPATH += :${SRCDIR}/ids
VPATH += :${SRCDIR}/ids/archive
FFPATH += :${SRCDIR}/ids
FFPATH += :${SRCDIR}/modules
FFPATH += :${SRCDIR}/user
DIFFPATH =
ifdef DIFF
DIFFPATH += ${SRCB2}/${DIFFDIR}
VPATH =: ${SRCB2}/${DIFFDIR}
FPATH := ${SRCB2}/${DIFFDIR}
FFPATH = :${SRCB2}/${DIFFDIR}
endif

MODLIST =
MODLISTF =
MODLISTF90 =
ifndef DIFF
ifeq ($(shell [ -d ${MODLOCAL} ] && echo yes || echo no ),yes)
MODLIST += ${MODLOCAL}/*.F
MODLISTF += ${MODLOCAL}/*.F
endif
MODLIST += ${SRCDIR}/*/b2mod_*.F ${SRCDIR}/*/b2us_*.F ${SRCDIR}/*/b2mod_*.F90 ${SRCDIR}/ids/*.F90
MODLISTF += ${SRCDIR}/*/b2mod_*.F ${SRCDIR}/*/b2us_*.F
MODLISTF90 += ${SRCDIR}/*/b2mod_*.F90 ${SRCDIR}/ids/*.F90
else
MODLIST += ${DIFFPATH}/b2mod_*.F ${DIFFPATH}/b2mod_*.F90 ${DIFFPATH}/b2us_*.F90
MODLIST += ${patsubst ${SRCDIR}/ids/%,${DIFFPATH}/%,${IDSDIFFMODS}}
MODLISTF += ${DIFFPATH}/b2mod_*.F
MODLISTF90 += ${DIFFPATH}/b2mod_*.F90 ${DIFFPATH}/b2us_*.F90
MODLISTF90 += ${patsubst ${SRCDIR}/ids/%,${DIFFPATH}/%,${IDSDIFFMODS}}
endif

ifeq ($(shell [ -d ${SOLPS4} ] && echo yes || echo no ),yes)
S4LIST = ${SOLPS4}/*.F
endif
ifeq ($(shell [ -d ${EIR4} ] && echo yes || echo no ),yes)
ifdef USE_EIRENE
E4LIST = ${EIR4}/precision.F ${EIR4}/parmmod.F ${EIR4}/braeir.F ${EIR4}/ccoupl.F ${EIR4}/clgin.F ${EIR4}/eirdiag.F ${EIR4}/ceirsrt.F
else
E4LIST = ${EIR4}/*.F
endif
endif

ifdef LD_CATALYST
ALLOBJS = ${OBJS:%.o=${OBJDIR}/%.o} ${OBJDIR}/cxxAdaptor.o
else
ALLOBJS = ${OBJS:%.o=${OBJDIR}/%.o}
endif

PROG_GE = b2pl.exe
PROG_GR = b2yg.exe b2yi.exe b2ym.exe b2yn.exe b2yp.exe b2yq.exe b2yr.exe
PROG_MN = b2mn.exe b2mnastra.exe
PROG_AM = b2ab.exe b2ar.exe
PROG_XD = b2xd.exe
PROG_OE = b2ag.exe b2ai.exe b2fu.exe b2ts.exe b2uf.exe b2us.exe b2ye.exe b2yt.exe b2ymb.exe b2yrp.exe b2ydm.exe b2plasmastate_inspect.exe calc_atomic_data.exe
PROG_CO = b2co.exe
PROG_OT = b2ah.exe b2yi_gnuplot.exe b2yh.exe b2yv.exe b2fgmtry_mod.exe
PROG_90 = check_b2_output.exe
PROG_OP = b2op.exe
PROG_OQ = b2mn_opt.exe
PROG_MD = b2md.exe b2rd.exe
PROG_ID = b2_ual_write.exe b2_ual_rewrite.exe b2_ual_write_b2mod.exe
PROG_TT = test_shrink_label.exe
PROG_NC = nc2text_simple.exe
PROG_NR = nc_reduce.exe
PROG_MND = b2mn_d.exe
PROG_MNB = b2mn_b.exe
PROG_MNH = b2mn_hess.exe
ifdef OPT
PROG_OPT = b2optim_${OPT}.exe
endif
OPTEXCL = b2optim_tao.exe

EXCLUDELIST = ${patsubst %.exe, %\\.o, ${PROG_GE} ${PROG_GR} ${PROG_MN} ${PROG_AM} ${PROG_XD} ${PROG_OE} ${PROG_CO} ${PROG_OT} ${PROG_90} ${PROG_MD} ${PROG_OP} ${PROG_OQ} ${PROG_ID} ${PROG_TT} ${PROG_MND} ${PROG_MNB} ${OPTEXCL}}
EXELIST = ${patsubst %.exe, %.o, ${PROG_GE} ${PROG_GR} ${PROG_MN} ${PROG_AM} ${PROG_XD} ${PROG_OE} ${PROG_CO} ${PROG_OT} ${PROG_MD} ${PROG_OP} ${PROG_OQ}}
EX90LIST = ${patsubst %.exe, %.o, ${PROG_90} ${PROG_ID}}
ADEXTRA =
ifdef DIFF_D
ADEXTRA += ${CONTEXTAD} ${JSONAD}
endif
ifdef DIFF_B
ADEXTRA += ${STACKAD}
endif
ifdef ADJ
ADEXTRA += ${STACKAD}
endif
ifdef AD_DEBUG
ADEXTRA = ${DBGAD} ${STACKAD}
endif

GEEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_GE}}
GREXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_GR}}
XDEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_XD}}
MNEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_MN}}
# With OpenMP and MPI, b2mn_eirene_mpi.exe: b2mn.exe with the Eirene built with MPI only (b2run -m -t without -e).
ifdef USE_EIRENE
ifdef SOLPS_OPENMP
ifdef EXT_MPI
EIRMPI = ${SOLPSTOP}/modules/Eirene/builds/couple_SOLPS-ITER.${HOST_NAME}.${COMPILER}${EXT_MPI}${EXT_DEBUG}
ifneq ($(wildcard ${EIRMPI}/libeirene.a),)
EMEXE = ${OBJDIR}/b2mn_eirene_mpi.exe
EMSRCS = b2mod_eirene b2mod_driver b2mod_main b2mod_ual_io cdfchord cdfmovie
else
$(warning b2mn_eirene_mpi.exe for b2run -m -t without -e will not be compiled because the coupled Eirene with MPI is missing.)
endif
endif
endif
endif
AMEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_AM}}
OEEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_OE}}
COEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_CO}}
OTEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_OT}}
O9EXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_90}}
OPEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_OP}}
OQEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_OQ}}
MDEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_MD}}
IDEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_ID}}
TTEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_TT}}
NCEXE = ${patsubst %.exe, ${NCODIR}/%.exe, ${PROG_NC}}
NREXE = ${patsubst %.exe, ${NCODIR}/%.exe, ${PROG_NR}}
MNDEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_MND}}
MNBEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_MNB}}
OPTEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_OPT}}
MNHEXE = ${patsubst %.exe, ${OBJDIR}/%.exe, ${PROG_MNH}}

CONTEXTAD = ${OBJDIR}/adContext.o
JSONAD = ${OBJDIR}/json.o
STACKAD = ${OBJDIR}/adStack.o
DBGAD = ${OBJDIR}/adDebug.o

.PHONY: DEFAULT NOPLOT ALL VERSION TANGENT HESS_TGT ADJOINT DIFF_D DIFF_B DIFF_DD AM_FILES mods clean depend listobj tags echo local force test nc2text_simple nc2text ensure_adas

DEFAULT: VERSION AM_FILES ${MNEXE} ${AMEXE} ${OEEXE} ${COEXE} ${OTEXE} ${O9EXE}
ALL: VERSION AM_FILES ${MNEXE} ${AMEXE} ${OEEXE} ${COEXE} ${OTEXE} ${O9EXE} ${XDEXE}
NOPLOT: VERSION AM_FILES ${MNEXE} ${AMEXE} ${OEEXE} ${COEXE} ${OTEXE} ${O9EXE}
DEFAULT: ${EMEXE}
ALL: ${EMEXE}
NOPLOT: ${EMEXE}
DIFF_D: VERSION AM_FILES ${MNDEXE} ${OPTEXE}
DIFF_B: VERSION AM_FILES ${MNBEXE} ${OPTEXE}
DIFF_DD: VERSION AM_FILES ${MNHEXE}
TANGENT: VERSION AM_FILES ${MNDEXE} ${OPTEXE}
ADJOINT: VERSION AM_FILES ${MNBEXE} ${OPTEXE}
HESS_TGT: VERSION AM_FILES ${MNHEXE}
ifdef NCARG_ROOT
ifeq ($(strip ${GLI_HOME}),)
$(warning B2.5 graphical post-processing programs may not work because GLI_HOME is not defined.)
endif
DEFAULT: ${GEEXE} ${GREXE}
ALL: ${GEEXE} ${GREXE}
else
$(warning B2.5 graphical post-processing programs will not be compiled because NCARG_ROOT is not defined.)
endif
ifdef MDSPLUS_DIR
DEFAULT: ${MDEXE}
ALL: ${MDEXE}
NOPLOT: ${MDEXE}
endif
ifdef PAR_OPT
DEFAULT: ${OPEXE} ${OQEXE}
ALL: ${OPEXE} ${OQEXE}
NOPLOT: ${OPEXE} ${OQEXE}
endif
ifdef IMAS_VERSION
DEFAULT: ${IDEXE}
ALL: ${IDEXE}
ids: ${IDEXE}
NOPLOT: ${IDEXE}
endif
ifdef SOLPS_CPP
ifdef LD_NETCDF
DEFAULT: ${NCEXE} ${NREXE} nc2text
ALL: ${NCEXE} ${NREXE} nc2text
NOPLOT: ${NCEXE} ${NREXE} nc2text
endif
endif
MAIN: VERSION AM_FILES ${MNEXE}
ifdef SOLPSTOP
DEFAULT: ensure_adas
ALL: ensure_adas
NOPLOT: ensure_adas
MAIN: ensure_adas
endif
ifneq ($(wildcard $(EBROOTSUITESPARSE)),)
DEFINES += -DUMFPACK
else ifneq ($(wildcard $(SUITESPARSE_HOME)),)
DEFINES += -DUMFPACK
else ifneq ($(wildcard $(SUITESPARSE_LIB_DIR)),)
DEFINES += -DUMFPACK
endif

DIMSDIR = ${SRCDIR}/modules
ifeq ($(shell [ -s ${SRCDIR}/modules.local/b2mod_dimensions.F ] && echo yes || echo no ),yes)
DIMSDIR = ${SRCDIR}/modules.local
endif
DEFINES += -DDIMENSIONS_MODULE

ifdef USE_EIRENE
VPATH+=${SRCEIR}/modules:${SRCEIR}/interfaces/couple_SOLPS_WG
MODLIST+=${SRCEIR}/modules/*.f ${SRCEIR}/modules/*.[fF]90 ${SRCEIR}/interfaces/couple_SOLPS_WG/eirmod_*.f ${SRCEIR}/interfaces/couple_SOLPS_WG/eirmod_*.F90
MODLISTF+=${SRCEIR}/modules/*.f ${SRCEIR}/interfaces/couple_SOLPS_WG/eirmod_*.f
MODLISTF90+=${SRCEIR}/modules/*.[fF]90 ${SRCEIR}/interfaces/couple_SOLPS_WG/eirmod_*.F90
MNEXTRA=${EIRDIR}/libeirene.a ${EIRDIR}/libgr_dummy.a
EIRLIBS=${MNEXTRA} ${LD_JSON}
else
# MNEXTRA=${EIRDIR}/eirmod_balanced_strategy.o ${EIRDIR}/eirmod_braeir.o ${EIRDIR}/eirmod_brascl.o ${EIRDIR}/eirmod_braspoi.o ${EIRDIR}/eirmod_cadgeo.o ${EIRDIR}/eirmod_cai.o ${EIRDIR}/eirmod_calstr_buffered.o ${EIRDIR}/eirmod_ccona.o ${EIRDIR}/eirmod_ccoupl.o ${EIRDIR}/eirmod_ccrm.o ${EIRDIR}/eirmod_cestim.o ${EIRDIR}/eirmod_cfplk.o ${EIRDIR}/eirmod_cgeom.o ${EIRDIR}/eirmod_cgrid.o ${EIRDIR}/eirmod_cgrptl.o ${EIRDIR}/eirmod_cinit.o ${EIRDIR}/eirmod_clast.o ${EIRDIR}/eirmod_clgin.o ${EIRDIR}/eirmod_clogau.o ${EIRDIR}/eirmod_comnnl.o ${EIRDIR}/eirmod_comprt.o ${EIRDIR}/eirmod_comsig.o ${EIRDIR}/eirmod_comsou.o ${EIRDIR}/eirmod_comspl.o ${EIRDIR}/eirmod_comusr.o ${EIRDIR}/eirmod_comxs.o ${EIRDIR}/eirmod_coutau.o ${EIRDIR}/eirmod_cpes.o ${EIRDIR}/eirmod_cpl3d.o ${EIRDIR}/eirmod_cplmsk.o ${EIRDIR}/eirmod_cplot.o ${EIRDIR}/eirmod_cpolyg.o ${EIRDIR}/eirmod_crand.o ${EIRDIR}/eirmod_crech.o ${EIRDIR}/eirmod_cref.o ${EIRDIR}/eirmod_crefmod.o ${EIRDIR}/eirmod_csdvi.o ${EIRDIR}/eirmod_csdvi_bgk.o ${EIRDIR}/eirmod_csdvi_cop.o ${EIRDIR}/eirmod_cspei.o ${EIRDIR}/eirmod_cspez.o ${EIRDIR}/eirmod_cstep.o ${EIRDIR}/eirmod_ctetra.o ${EIRDIR}/eirmod_ctext.o ${EIRDIR}/eirmod_ctrcei.o ${EIRDIR}/eirmod_ctrig.o ${EIRDIR}/eirmod_ctsurf.o ${EIRDIR}/eirmod_cupd.o ${EIRDIR}/eirmod_cvarusr.o ${EIRDIR}/eirmod_czt1.o ${EIRDIR}/eirmod_eirbra.o ${EIRDIR}/eirmod_eirdiag.o ${EIRDIR}/eirmod_improved_strategy.o ${EIRDIR}/eirmod_infcop.o ${EIRDIR}/eirmod_json.o ${EIRDIR}/eirmod_mcarlo.o ${EIRDIR}/eirmod_module_avltree.o ${EIRDIR}/eirmod_mpi.o ${EIRDIR}/eirmod_octree.o ${EIRDIR}/eirmod_openfile.o ${EIRDIR}/eirmod_openmp.o ${EIRDIR}/eirmod_parmmod.o ${EIRDIR}/eirmod_precision.o ${EIRDIR}/eirmod_solps.o
# EXCLUDELIST += ${patsubst ${OBJDIR}/%.o, %.o, ${MNEXTRA} }
endif
ifeq ($(COMPILER),pgf90)
AMEXTRA=${MNEXTRA}
else
ifeq ($(COMPILER),ifort64)
ifeq ($(shell test ${COMPILER_MAJOR_VERSION} -ge 2023; echo $$?),0)
ifdef SOLPS_DEBUG
AMEXTRA=${MNEXTRA}
endif
endif
endif
endif
ifndef DIFF
ifdef LD_CATALYST
VPATH += :${SRCDIR}/catalyst
FFPATH += :${SRCDIR}/catalyst
endif
endif

IDSMODS = ${PROG_ID:%.exe=${OBJDIR}/%.${MOD}}
MODULES = ${patsubst %.f90,%.o,${patsubst %.F90,%.o,${patsubst %.f,%.o,${patsubst %.F,%.o,$(notdir ${shell echo ${MODLIST} } ) } } } }
MODOBJS = ${MODULES:%.o=${OBJDIR}/%.o}
MODMODS = $(filter-out ${IDSMODS},${MODOBJS:%.o=%.${MOD}})
SOLPS4OBJS = ${patsubst ${SOLPS4}/%.F,${OBJDIR}/%.o,${shell echo ${S4LIST} } }
EIR4MODS = ${patsubst ${EIR4}/%.F,${OBJDIR}/%.${MOD},${shell echo ${E4LIST} } }
EIR4OBJS = ${patsubst ${EIR4}/%.F,${OBJDIR}/%.o,${shell echo ${E4LIST} } }

ifeq (${MOD},o)
LIBOBJS = $(filter-out ${MODOBJS},${ALLOBJS})
else
LIBOBJS = ${ALLOBJS}
endif

mods : ${MODMODS}

# b2cdci.F and b2cdcn.F are generated into a private temporary file and renamed
# into place, so concurrent sub-makes (parallel b25eirene_* targets, or several
# compilers building in the same tree) never compile a truncated file
${DOCDIR}/b2cdci.F: ${DOCDIR}/b2input.xml ${DOCDIR}/b2cdci.py
	-cd ${DOCDIR}; ( ${PYTHON} b2cdci.py b2cdci.F.$$$$ || echo "! Error building b2cdci.F from b2input.xml" > b2cdci.F.$$$$ ) && mv -f b2cdci.F.$$$$ b2cdci.F

${DOCDIR}/b2cdcn.F: ${DOCDIR}/b2input.xml ${DOCDIR}/b2cdcn.py
	-cd ${DOCDIR}; ( ${PYTHON} b2cdcn.py b2cdcn.F.$$$$ || echo "! Error building b2cdcn.F from b2input.xml" > b2cdcn.F.$$$$ ) && mv -f b2cdcn.F.$$$$ b2cdcn.F

${DIFFDIR}/b2mod_dimensions.F: ${DIMSDIR}/b2mod_dimensions.F
	ln -sf $< ${DIFFDIR}

ifdef USE_EIRENE
${OBJDIR}/libgr_dummy.a:
	ln -sf ${EIRDIR}/libgr_dummy.a ${OBJDIR}

${OBJDIR}/libeirene.a:
	ln -sf ${EIRDIR}/libeirene.a ${OBJDIR}

${OBJDIR}/eirmod_extrab25.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_extrab25.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_wneutrals.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_wneutrals.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_balanced_strategy.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_balanced_strategy.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_braeir.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_braeir.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_brascl.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_brascl.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_braspoi.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_braspoi.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cadgeo.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cadgeo.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cai.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cai.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_calstr_buffered.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_calstr_buffered.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_ccona.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_ccona.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_ccoupl.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_ccoupl.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_ccrm.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_ccrm.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cestim.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cestim.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cfplk.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cfplk.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cgeom.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cgeom.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cgrid.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cgrid.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cgrptl.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cgrptl.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cinit.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cinit.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_clast.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_clast.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_clgin.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_clgin.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_clogau.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_clogau.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_clmsur.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_clmsur.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_comnnl.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_comnnl.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_comprt.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_comprt.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_comsig.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_comsig.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_comsou.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_comsou.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_comspl.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_comspl.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_comusr.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_comusr.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_comxs.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_comxs.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_coutau.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_coutau.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cpes.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cpes.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cpl3d.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cpl3d.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cplmsk.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cplmsk.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cplot.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cplot.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cpolyg.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cpolyg.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_crand.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_crand.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_crech.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_crech.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cref.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cref.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_crefmod.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_crefmod.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_csdvi.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_csdvi.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_csdvi_bgk.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_csdvi_bgk.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_csdvi_cop.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_csdvi_cop.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cspei.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cspei.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cspez.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cspez.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cstep.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cstep.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_ctetra.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_ctetra.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_ctext.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_ctext.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_ctrcei.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_ctrcei.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_ctrig.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_ctrig.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_ctsurf.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_ctsurf.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cupd.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cupd.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_cvarusr.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_cvarusr.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_czt1.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_czt1.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_eirbra.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_eirbra.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_eirdiag.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_eirdiag.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_improved_strategy.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_improved_strategy.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_infcop.${MOD}: ${OBJDIR}/eirmod_cplot.${MOD} ${OBJDIR}/eirmod_json.${MOD} ${OBJDIR}/eirmod_openfile.${MOD}
	@ln -sf ${EIRDIR}/eirmod_infcop.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_json.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_json.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_mcarlo.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_mcarlo.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_module_avltree.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_module_avltree.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_mpi.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_mpi.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_octree.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_octree.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_openfile.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_openfile.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_openmp.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_openmp.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_parmmod.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_parmmod.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_pressureloop.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_pressureloop.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_precision.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_precision.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_reflec.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_reflec.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_refusr.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_refusr.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_sheath.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_sheath.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_solps.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_solps.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_sputer.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_sputer.${MOD} ${OBJDIR}

${OBJDIR}/eirmod_statis.${MOD}:
	@ln -sf ${EIRDIR}/eirmod_statis.${MOD} ${OBJDIR}
else
${OBJDIR}/eirmod_balanced_strategy.${MOD}:
	touch ${OBJDIR}/eirmod_balanced_strategy.${MOD}

${OBJDIR}/eirmod_braeir.${MOD}:
	touch ${OBJDIR}/eirmod_braeir.${MOD}

${OBJDIR}/eirmod_cadgeo.${MOD}:
	touch ${OBJDIR}/eirmod_cadgeo.${MOD}

${OBJDIR}/eirmod_ccona.${MOD}:
	touch ${OBJDIR}/eirmod_ccona.${MOD}

${OBJDIR}/eirmod_ccoupl.${MOD}:
	touch ${OBJDIR}/eirmod_ccoupl.${MOD}

${OBJDIR}/eirmod_cestim.${MOD}:
	touch ${OBJDIR}/eirmod_cestim.${MOD}

${OBJDIR}/eirmod_cgeom.${MOD}:
	touch ${OBJDIR}/eirmod_cgeom.${MOD}

${OBJDIR}/eirmod_cgrid.${MOD}:
	touch ${OBJDIR}/eirmod_cgrid.${MOD}

${OBJDIR}/eirmod_cinit.${MOD}:
	touch ${OBJDIR}/eirmod_cinit.${MOD}

${OBJDIR}/eirmod_clgin.${MOD}:
	touch ${OBJDIR}/eirmod_clgin.${MOD}

${OBJDIR}/eirmod_clogau.${MOD}:
	touch ${OBJDIR}/eirmod_clogau.${MOD}

${OBJDIR}/eirmod_comprt.${MOD}:
	touch ${OBJDIR}/eirmod_comprt.${MOD}

${OBJDIR}/eirmod_comsou.${MOD}:
	touch ${OBJDIR}/eirmod_comsou.${MOD}

${OBJDIR}/eirmod_comspl.${MOD}:
	touch ${OBJDIR}/eirmod_comspl.${MOD}

${OBJDIR}/eirmod_comusr.${MOD}:
	touch ${OBJDIR}/eirmod_comusr.${MOD}

${OBJDIR}/eirmod_comxs.${MOD}:
	touch ${OBJDIR}/eirmod_comxs.${MOD}

${OBJDIR}/eirmod_coutau.${MOD}:
	touch ${OBJDIR}/eirmod_coutau.${MOD}

${OBJDIR}/eirmod_cpes.${MOD}:
	touch ${OBJDIR}/eirmod_cpes.${MOD}

${OBJDIR}/eirmod_cplot.${MOD}:
	touch ${OBJDIR}/eirmod_cplot.${MOD}

${OBJDIR}/eirmod_cpolyg.${MOD}:
	touch ${OBJDIR}/eirmod_cpolyg.${MOD}

${OBJDIR}/eirmod_csdvi.${MOD}:
	touch ${OBJDIR}/eirmod_csdvi.${MOD}

${OBJDIR}/eirmod_ctetra.${MOD}:
	touch ${OBJDIR}/eirmod_ctetra.${MOD}

${OBJDIR}/eirmod_ctext.${MOD}:
	touch ${OBJDIR}/eirmod_ctext.${MOD}

${OBJDIR}/eirmod_ctrcei.${MOD}:
	touch ${OBJDIR}/eirmod_ctrcei.${MOD}

${OBJDIR}/eirmod_ctrig.${MOD}:
	touch ${OBJDIR}/eirmod_ctrig.${MOD}

${OBJDIR}/eirmod_czt1.${MOD}:
	touch ${OBJDIR}/eirmod_czt1.${MOD}

${OBJDIR}/eirmod_eirbra.${MOD}:
	touch ${OBJDIR}/eirmod_eirbra.${MOD}

${OBJDIR}/eirmod_eirdiag.${MOD}:
	touch ${OBJDIR}/eirmod_eirdiag.${MOD}

${OBJDIR}/eirmod_extrab25.${MOD}:
	touch ${OBJDIR}/eirmod_extrab25.${MOD}

${OBJDIR}/eirmod_improved_strategy.${MOD}:
	touch ${OBJDIR}/eirmod_improved_strategy.${MOD}

${OBJDIR}/eirmod_infcop.${MOD}:
	touch ${OBJDIR}/eirmod_infcop.${MOD}

${OBJDIR}/eirmod_json.${MOD}:
	touch ${OBJDIR}/eirmod_json.${MOD}

${OBJDIR}/eirmod_mcarlo.${MOD}:
	touch ${OBJDIR}/eirmod_mcarlo.${MOD}

${OBJDIR}/eirmod_module_avltree.${MOD}:
	touch ${OBJDIR}/eirmod_module_avltree.${MOD}

${OBJDIR}/eirmod_mpi.${MOD}:
	touch ${OBJDIR}/eirmod_mpi.${MOD}

${OBJDIR}/eirmod_openmp.${MOD}:
	touch ${OBJDIR}/eirmod_openmp.${MOD}

${OBJDIR}/eirmod_parmmod.${MOD}:
	touch ${OBJDIR}/eirmod_parmmod.${MOD}

${OBJDIR}/eirmod_precision.${MOD}:
	ln -s ${OBJDIR}/precision.${MOD} ${OBJDIR}/eirmod_precision.${MOD}

${OBJDIR}/eirmod_reflec.${MOD}:
	touch ${OBJDIR}/eirmod_reflec.${MOD}

${OBJDIR}/eirmod_refusr.${MOD}:
	touch ${OBJDIR}/eirmod_refusr.${MOD}

${OBJDIR}/eirmod_sheath.${MOD}:
	touch ${OBJDIR}/eirmod_sheath.${MOD}

${OBJDIR}/eirmod_solps.${MOD}:
	touch ${OBJDIR}/eirmod_solps.${MOD}

${OBJDIR}/eirmod_sputer.${MOD}:
	touch ${OBJDIR}/eirmod_sputer.${MOD}

${OBJDIR}/eirmod_statis.${MOD}:
	touch ${OBJDIR}/eirmod_statis.${MOD}

${OBJDIR}/eirmod_wneutrals.${MOD}:
	touch ${OBJDIR}/eirmod_wneutrals.${MOD}
endif

ifeq ($(COMPILER),ifort64)
ifeq ($(shell test ${COMPILER_MAJOR_VERSION} -ge 2023; echo $$?),0)
${OBJDIR}/b2stel.o: b2stel.F
	@- /bin/rm -f ${OBJDIR}/b2stel.f ${OBJDIR}/b2stel.o ${OBJDIR}/b2stel.${MOD}
ifeq ($(strip $(CPP)),)
	${FC} ${FNOPTS} ${FPOPTS} ${FFLAGSEXTRA} ${DEFINES} ${DPFINES} ${EQUIVS} ${SOLPSINCLUDE} -c $<
else
ifeq ($(strip $(SED)),)
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< ${OBJDIR}/b2stel.f
else
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< | ${SED} > ${OBJDIR}/b2stel.f
endif
	${FC} ${FNOPTS} ${FPOPTS} ${FFLAGSEXTRA} -c ${MODINCLUDE} ${INCMODS} -o ${OBJDIR}/b2stel.o ${OBJDIR}/b2stel.f
endif
	@if [ -f b2stel.o ] ; then /bin/mv b2stel.o ${OBJDIR}/ ; fi
	@if [ -f b2stel.${MOD} ] ; then /bin/mv b2stel.${MOD} ${OBJDIR}/ ; fi
	@if [ -f b2stel__genmod.f90 ] ; then /bin/mv b2stel__genmod.f90 ${OBJDIR}/ ; fi
	@if [ -f b2stel__genmod.${MOD} ] ; then /bin/mv b2stel__genmod.${MOD} ${OBJDIR}/ ; fi

${OBJDIR}/b2stel_b.o: b2stel_b.F90
	@- /bin/rm -f ${OBJDIR}/b2stel_b.f90 ${OBJDIR}/b2stel_b.o ${OBJDIR}/b2stel_b.${MOD}
ifeq ($(strip $(CPP)),)
	${FC} ${FNOPTS} ${FPOPTS} ${FFLAGSEXTRA} ${DEFINES} ${DPFINES} ${EQUIVS} ${SOLPSINCLUDE} -c $<
else
ifeq ($(strip $(SED)),)
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< ${OBJDIR}/b2stel_b.f90
else
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< | ${SED} > ${OBJDIR}/b2stel_b.f90
endif
	${FC} ${FNOPTS} ${FPOPTS} ${FFLAGSEXTRA} -c ${MODINCLUDE} ${INCMODS} -o ${OBJDIR}/b2stel_b.o ${OBJDIR}/b2stel_b.f90
endif
	@if [ -f b2stel_b.o ] ; then /bin/mv b2stel_b.o ${OBJDIR}/ ; fi
	@if [ -f b2stel_b.${MOD} ] ; then /bin/mv b2stel_b.${MOD} ${OBJDIR}/ ; fi
	@if [ -f b2stel_b__genmod.f90 ] ; then /bin/mv b2stel_b__genmod.f90 ${OBJDIR}/ ; fi
	@if [ -f b2stel_b__genmod.${MOD} ] ; then /bin/mv b2stel_b__genmod.${MOD} ${OBJDIR}/ ; fi
	@if [ -f b2stel_nodiff__genmod.f90 ] ; then /bin/mv b2stel_nodiff__genmod.f90 ${OBJDIR}/ ; fi
	@if [ -f b2stel_nodiff__genmod.${MOD} ] ; then /bin/mv b2stel_nodiff__genmod.${MOD} ${OBJDIR}/ ; fi

${OBJDIR}/b2stel_dv.o: b2stel_dv.F90
	@- /bin/rm -f ${OBJDIR}/b2stel_dv.f90 ${OBJDIR}/b2stel_dv.o ${OBJDIR}/b2stel_dv.${MOD}
ifeq ($(strip $(CPP)),)
	${FC} ${FNOPTS} ${FPOPTS} ${FFLAGSEXTRA} ${DEFINES} ${DPFINES} ${EQUIVS} ${SOLPSINCLUDE} -c $<
else
ifeq ($(strip $(SED)),)
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< ${OBJDIR}/b2stel_dv.f90
else
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< | ${SED} > ${OBJDIR}/b2stel_dv.f90
endif
	${FC} ${FNOPTS} ${FPOPTS} ${FFLAGSEXTRA} -c ${MODINCLUDE} ${INCMODS} -o ${OBJDIR}/b2stel_dv.o ${OBJDIR}/b2stel_dv.f90
endif
	@if [ -f b2stel_dv.o ] ; then /bin/mv b2stel_dv.o ${OBJDIR}/ ; fi
	@if [ -f b2stel_dv.${MOD} ] ; then /bin/mv b2stel_dv.${MOD} ${OBJDIR}/ ; fi
	@if [ -f b2stel_dv__genmod.f90 ] ; then /bin/mv b2stel_dv__genmod.f90 ${OBJDIR}/ ; fi
	@if [ -f b2stel_dv__genmod.${MOD} ] ; then /bin/mv b2stel_dv__genmod.${MOD} ${OBJDIR}/ ; fi
	@if [ -f b2stel_nodiff__genmod.f90 ] ; then /bin/mv b2stel_nodiff__genmod.f90 ${OBJDIR}/ ; fi
	@if [ -f b2stel_nodiff__genmod.${MOD} ] ; then /bin/mv b2stel_nodiff__genmod.${MOD} ${OBJDIR}/ ; fi

${OBJDIR}/b2stel_dv_dv.o: b2stel_dv_dv.F90
	@- /bin/rm -f ${OBJDIR}/b2stel_dv_dv.f90 ${OBJDIR}/b2stel_dv_dv.o ${OBJDIR}/b2stel_dv_dv.${MOD}
ifeq ($(strip $(CPP)),)
	${FC} ${FNOPTS} ${FPOPTS} ${FFLAGSEXTRA} ${DEFINES} ${DPFINES} ${EQUIVS} ${SOLPSINCLUDE} -c $<
else
ifeq ($(strip $(SED)),)
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< ${OBJDIR}/b2stel_dv_dv.f90
else
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< | ${SED} > ${OBJDIR}/b2stel_dv_dv.f90
endif
	${FC} ${FNOPTS} ${FPOPTS} ${FFLAGSEXTRA} -c ${MODINCLUDE} ${INCMODS} -o ${OBJDIR}/b2stel_dv_dv.o ${OBJDIR}/b2stel_dv_dv.f90
endif
	@if [ -f b2stel_dv_dv.o ] ; then /bin/mv b2stel_dv_dv.o ${OBJDIR}/ ; fi
	@if [ -f b2stel_dv_dv.${MOD} ] ; then /bin/mv b2stel_dv_dv.${MOD} ${OBJDIR}/ ; fi
	@if [ -f b2stel_dv_dv__genmod.f90 ] ; then /bin/mv b2stel_dv_dv__genmod.f90 ${OBJDIR}/ ; fi
	@if [ -f b2stel_dv_dv__genmod.${MOD} ] ; then /bin/mv b2stel_dv_dv__genmod.${MOD} ${OBJDIR}/ ; fi
	@if [ -f b2stel_nodiff__genmod.f90 ] ; then /bin/mv b2stel_nodiff__genmod.f90 ${OBJDIR}/ ; fi
	@if [ -f b2stel_nodiff__genmod.${MOD} ] ; then /bin/mv b2stel_nodiff__genmod.${MOD} ${OBJDIR}/ ; fi
	@if [ -f b2stel_dv_nodiff__genmod.f90 ] ; then /bin/mv b2stel_dv_nodiff__genmod.f90 ${OBJDIR}/ ; fi
	@if [ -f b2stel_dv_nodiff__genmod.${MOD} ] ; then /bin/mv b2stel_dv_nodiff__genmod.${MOD} ${OBJDIR}/ ; fi
	@if [ -f b2stel_nodiff_nodiff__genmod.f90 ] ; then /bin/mv b2stel_nodiff_nodiff__genmod.f90 ${OBJDIR}/ ; fi
	@if [ -f b2stel_nodiff_nodiff__genmod.${MOD} ] ; then /bin/mv b2stel_nodiff_nodiff__genmod.${MOD} ${OBJDIR}/ ; fi
endif
endif

ifeq ($(COMPILER),gfortran)
ifeq ($(shell test ${GFORTRAN_MAJOR_VERSION} -ge 10; echo $$?),0)
${OBJDIR}/b2mod_mdsplus.o: b2mod_mdsplus.F
	@- /bin/rm -f ${OBJDIR}/b2mod_mdsplus.f ${OBJDIR}/b2mod_mdsplus.o ${OBJDIR}/b2mod_mdsplus.${MOD}
ifeq ($(strip $(CPP)),)
	${FC} ${FCOPTS} ${FPOPTS} -fallow-argument-mismatch -w ${FFLAGSEXTRA} ${DEFINES} ${DPFINES} ${EQUIVS} ${SOLPSINCLUDE} -c $<
else
ifeq ($(strip $(SED)),)
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< ${OBJDIR}/b2mod_mdsplus.f
else
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< | ${SED} > ${OBJDIR}/b2mod_mdsplus.f
endif
	${FC} ${FCOPTS} ${FPOPTS} -fallow-argument-mismatch -w ${FFLAGSEXTRA} -c ${MODINCLUDE} ${INCMODS} -o ${OBJDIR}/b2mod_mdsplus.o ${OBJDIR}/b2mod_mdsplus.f
endif
	@if [ -f b2mod_mdsplus.o ] ; then /bin/mv b2mod_mdsplus.o ${OBJDIR}/ ; fi
	@if [ -f b2mod_mdsplus.${MOD} ] ; then /bin/mv b2mod_mdsplus.${MOD} ${OBJDIR}/ ; fi

ifneq (${MOD},o)
${OBJDIR}/b2mod_mdsplus.${MOD}: b2mod_mdsplus.F
	@- /bin/rm -f ${OBJDIR}/b2mod_mdsplus.f ${OBJDIR}/b2mod_mdsplus.o ${OBJDIR}/b2mod_mdsplus.${MOD}
ifeq ($(strip $(CPP)),)
	${FC} ${FCOPTS} ${FPOPTS} -fallow-argument-mismatch -w ${FFLAGSEXTRA} ${DEFINES} ${DPFINES} ${EQUIVS} ${SOLPSINCLUDE} -c $<
else
ifeq ($(strip $(SED)),)
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< ${OBJDIR}/b2mod_mdsplus.f
else
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< | ${SED} > ${OBJDIR}/b2mod_mdsplus.f
endif
	${FC} ${FCOPTS} ${FPOPTS} -fallow-argument-mismatch -w ${FFLAGSEXTRA} -c ${MODINCLUDE} ${INCMODS} -o ${OBJDIR}/b2mod_mdsplus.o ${OBJDIR}/b2mod_mdsplus.f
endif
	@if [ -f b2mod_mdsplus.o ] ; then /bin/mv b2mod_mdsplus.o ${OBJDIR}/ ; fi
ifeq ($(strip $(LINK_MOD)),)
	@if [ -f b2mod_mdsplus.${MOD} ] ; then /bin/mv b2mod_mdsplus.${MOD} ${OBJDIR}/ ; fi
else
	@[ -f b2mod_mdsplus.${MOD} ] && [ ! -L b2mod_mdsplus.${MOD} ] && /bin/mv b2mod_mdsplus.${MOD} ${OBJDIR}/ && /bin/ln -s ${OBJDIR}/b2mod_mdsplus.${MOD} .
endif
endif
endif
endif

ifeq ($(COMPILER),ifort64)
ifdef SOLPS_OPENMP
ifdef USE_EIRENE
${OBJDIR}/b2ytdr.o : b2ytdr.F
	@- /bin/rm -f $*.f $*.o $*.${MOD}
ifeq ($(strip $(CPP)),)
	${FC} ${FCOPTS} ${FPOPTS} -qoverride-limits ${FFLAGSEXTRA} ${DEFINES} ${DPFINES} ${EQUIVS} ${SOLPSINCLUDE} -c $<
else
ifeq ($(strip $(SED)),)
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< $*.f
else
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< | ${SED} > $*.f
endif
	${FC} ${FCOPTS} ${FPOPTS} -qoverride-limits ${FFLAGSEXTRA} -c ${MODINCLUDE} ${INCMODS} -module ${OBJDIR} -o $*.o $*.f
endif
endif
endif
endif

${MNEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${EIRLIBS} ${IMASLIBS} ${PLLIBES} ${LDLIBES} ${LD_CATALYST} ${LDOPTSend}

# A single rule compiles the files in their order (each one uses the module files of the previous ones) and links
${EMEXE}: ${OBJDIR}/b2mn.o $(patsubst %,${OBJDIR}/%.o,${EMSRCS}) ${OBJDIR}/libb2.a ${EIRMPI}/libeirene.a ${MAKES}
	T=`mktemp -d "$${TMPDIR:-/tmp}/b2mn_eirene_mpi.XXXXXX"` && [ -d "$$T" ] || exit 1 ; \
	trap 'rm -f "$$T"/*.f "$$T"/*.f90 "$$T"/*.o "$$T"/*.mod "$$T"/*.smod "$$T"/*__genmod.f90 ; rmdir "$$T" 2> /dev/null' 0 ; \
	for f in ${EMSRCS} ; do \
	  s=$$f.f ; [ -f ${OBJDIR}/$$s ] || s=$$f.f90 ; \
	  cp -f ${OBJDIR}/$$s "$$T"/ || exit 1 ; \
	  ( cd "$$T" && ${FC} ${FCOPTS} ${FPOPTS} ${FFLAGSEXTRA} -c ${INCMOD}"$$T" ${INCMOD}${EIRMPI} ${MODINCLUDE} ${INCMODS} $(subst ${OBJDIR},"$$T",$(filter-out -o %.o,${OBJDEST})) $$s ) || exit 1 ; \
	done ; \
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/b2mn.o $(patsubst %,"$$T"/%.o,${EMSRCS}) ${OBJDIR}/libb2.a $(subst ${EIRDIR},${EIRMPI},${EIRLIBS}) ${IMASLIBS} ${PLLIBES} ${LDLIBES} ${LD_CATALYST} ${LDOPTSend}

${AMEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${AMEXTRA} ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${AMEXTRA} ${IMASLIBS} ${LDLIBES} ${LDOPTSend}

${OEEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${EIRLIBS} ${LDLIBES} ${LDOPTSend}

${COEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${EIRLIBS} ${PLLIBES} ${LDLIBES} ${LDOPTSend}

${OPEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${LDLIBES} ${LDOPTSend}

${OQEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${EIRLIBS} ${LDLIBES} ${LD_CATALYST} ${LDOPTSend}

${OTEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${LDLIBES} ${LDOPTSend}

${O9EXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${EIRLIBS} ${LDLIBES}

${GEEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${EIRLIBS} ${PLLIBES} ${GRLIBES} ${LDLIBES} ${LDOPTSend}

${GREXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${GRLIBES} ${LDLIBES} ${LDOPTSend}

${XDEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${OBJDIR}/libsolps4.a ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${EIRLIBS} ${OBJDIR}/libsolps4.a ${LDLIBES} ${LDEXTRA} ${LDOPTSend}

${MDEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${EIRLIBS} ${LDLIBES} ${LD_MDSPLUS} ${LDOPTSend}

${IDEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${EIRLIBS} ${IMASLIBS} ${PLLIBES} ${LDLIBES} ${LD_CATALYST} ${LDOPTSend}

${TTEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MAKES}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${OBJDIR}/libb2.a ${LDLIBES} ${LDOPTSend}

${NCEXE}: ${NCODIR}/%.exe: ${NCODIR}/%.o ${MAKES}
ifdef LD_NETCDF
ifndef COMPILER_REDEF
	${LN} ${LDOPTS} ${FFLAGSEXTRA} -o $@ ${NCODIR}/$*.o ${LD_NETCDF}
	@-ln -sf $@ ${NCODIR}/$*
	@-ln -sf ${NCODIR}/nc2text_simple ${NCODIR}/nc2text
else
	$(warning Compiler type was redefined: skipping!)
endif
else
	$(warning nc2text_simple compilation skipped because netCDF library not present)
endif

${NREXE}: ${NCODIR}/%.exe: ${NCODIR}/%.o ${OBNDIR}/cdf_routines.o ${OBNDIR}/chcase.o ${OBNDIR}/ifill.o ${OBNDIR}/isadigit.o ${OBNDIR}/machsfr.o ${OBNDIR}/nagsubst.o ${OBNDIR}/open_file.o ${OBNDIR}/prgend.o ${OBNDIR}/prgini.o ${OBNDIR}/prvrt.o ${OBNDIR}/prvrti.o ${OBNDIR}/sfill.o ${OBNDIR}/streql.o ${OBNDIR}/sysend.o ${OBNDIR}/sysini.o ${OBNDIR}/xerrab.o ${OBNDIR}/xertst.o ${MAKES}
ifdef LD_NETCDF
ifndef COMPILER_REDEF
	${LN} ${LDOPTS} ${FFLAGSEXTRA} -o $@ ${NCODIR}/$*.o ${OBNDIR}/b2mod_ipmain.o ${OBNDIR}/b2mod_lwimai.o ${OBNDIR}/b2mod_lwmain.o ${OBNDIR}/b2mod_math.o ${OBNDIR}/b2mod_openmp.o ${OBNDIR}/b2mod_stack.o ${OBNDIR}/b2mod_subsys.o ${OBNDIR}/b2mod_xerset.o ${OBNDIR}/cdf_routines.o ${OBNDIR}/chcase.o ${OBNDIR}/ifill.o ${OBNDIR}/isadigit.o ${OBNDIR}/machsfr.o ${OBNDIR}/nagsubst.o ${OBNDIR}/open_file.o ${OBNDIR}/prgend.o ${OBNDIR}/prgini.o ${OBNDIR}/prvrt.o ${OBNDIR}/prvrti.o ${OBNDIR}/sfill.o ${OBNDIR}/streql.o ${OBNDIR}/sysend.o ${OBNDIR}/sysini.o ${OBNDIR}/xerrab.o ${OBNDIR}/xertst.o ${LD_NETCDF} ${LD_NAG}
ifndef SOLPS_DEBUG
	@-ln -sf $@ ${NCODIR}/$*
endif
else
	$(warning Compiler type was redefined: skipping!)
endif
else
	$(warning nc_reduce compilation skipped because netCDF library not present)
endif

${MNDEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES} ${ADEXTRA}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${ADEXTRA} ${OBJDIR}/libb2.a ${MNEXTRA} ${IMASLIBS} ${PLLIBES} ${LDLIBES} ${LD_CATALYST} ${LDOPTSend}

${MNBEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES} ${ADEXTRA}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${ADEXTRA} ${OBJDIR}/libb2.a ${MNEXTRA} ${IMASLIBS} ${PLLIBES} ${LDLIBES} ${LD_CATALYST} ${LDOPTSend}

ifdef OPT
${OPTEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES} ${ADEXTRA}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${ADEXTRA} ${OBJDIR}/libb2.a ${MNEXTRA} ${IMASLIBS} ${PLLIBES} ${LDLIBES} ${LD_CATALYST} ${LDOPTSend} ${LIBOPT}
endif

${MNHEXE}: ${OBJDIR}/%.exe: ${OBJDIR}/%.o ${OBJDIR}/libb2.a ${MNEXTRA} ${MAKES} ${ADEXTRA}
	${LD} ${LDOPTS} ${LPOPTS} ${FFLAGSEXTRA} -o $@ ${OBJDIR}/$*.o ${ADEXTRA} ${OBJDIR}/libb2.a ${MNEXTRA} ${IMASLIBS} ${PLLIBES} ${LDLIBES} ${LD_CATALYST} ${LDOPTSend}

${CONTEXTAD}: ${DIFFPATH}/adContext.c ${DIFFPATH}/adContext.h ${JSONAD}
	${CC} -c $< -o $@

${JSONAD}: ${DIFFPATH}/json.c ${DIFFPATH}/json.h
	${CC} -c $< -o $@

${STACKAD}: ${DIFFPATH}/adStack.c ${DIFFPATH}/adStack.h
	${CC} -c $< -o $@

${DBGAD}: ${DIFFPATH}/adDebug.c ${DIFFPATH}/adDebug.h
	${CC} -c $< -o $@

${OBJDIR}/libb2.a: ${LIBOBJS} ${SRCDIR}/include/git_version_B25.h ${DOCDIR}/b2cdci.F ${DOCDIR}/b2cdcn.F
	@${BLD} $@ ${LIBOBJS}

test:	${TTEXE}

nc2text: ${NCEXE}

nc2text_simple: ${NCEXE}

nc_reduce: ${NREXE}

${NCODIR}/nc2text_simple.o: ${NCSDIR}/nc2text_simple.F90
ifdef LD_NETCDF
ifndef COMPILER_REDEF
	@-mkdir -p ${NCODIR}
	-${CPP} ${DEFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< $*.F90
	${FN} ${FCOPTS} ${FFLAGSEXTRA} -c -o $*.o $*.F90
endif
endif

${NCODIR}/nc_reduce.o: ${NCSDIR}/nc_reduce.F90 ${OBNDIR}/b2mod_ipmain.${MOD} ${OBNDIR}/b2mod_lwimai.${MOD} ${OBNDIR}/b2mod_lwmain.${MOD} ${OBNDIR}/b2mod_math.${MOD} ${OBNDIR}/b2mod_openmp.${MOD} ${OBNDIR}/b2mod_stack.${MOD} ${OBNDIR}/b2mod_subsys.${MOD} ${OBNDIR}/b2mod_types.${MOD} ${OBNDIR}/b2mod_xerset.${MOD}
ifdef LD_NETCDF
ifndef COMPILER_REDEF
	@-mkdir -p ${NCODIR}
	-${CPP} ${DEFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< $*.F90
	${FN} ${FCOPTS} ${FFLAGSEXTRA} -c ${MODINCLUDE} ${INCMODN} -o $*.o $*.F90
endif
endif

${SOLPS4OBJS}: ${OBJDIR}/%.o: ${SOLPS4}/%.F
	@- /bin/rm -f ${OBJDIR}/$*.f ${OBJDIR}/$*.o
ifeq ($(strip $(CPP)),)
	${FC} ${FCOPTS} ${FPOPTS} ${FFLAGSEXTRA} ${DEFINES} ${DPFINES} ${EQUIVS} ${SOLPSINCLUDE} ${SOLPS4INCLUDE} -c $<
else
ifeq ($(strip $(SED)),)
	-${CPP} ${DEFINES} ${DPFINES} -DSOLPS_ITER -DDIMENSIONS_MODULE ${EQUIVS} -P ${SOLPSINCLUDE} ${SOLPS4INCLUDE} $< ${OBJDIR}/$*.f
else
	-${CPP} ${DEFINES} ${DPFINES} -DSOLPS_ITER -DDIMENSIONS_MODULE ${EQUIVS} -P ${SOLPSINCLUDE} ${SOLPS4INCLUDE} $< | ${SED} > ${OBJDIR}/$*.f
endif
	${FC} ${FCOPTS} ${FPOPTS} ${FFLAGSEXTRA} -c ${MODINCLUDE} ${INCMODS} ${OBJDEST} ${OBJDIR}/$*.f
endif
	@if [ -f $*.o ] ; then /bin/mv $*.o ${OBJDIR}/ ; fi

${EIR4OBJS}: ${OBJDIR}/%.o: ${EIR4}/%.F
	${FC} ${FCOPTS} ${FPOPTS} ${FFLAGSEXTRA} ${DEFINES} ${DPFINES} -DDIMENSIONS_MODULE ${EQUIVS} ${SOLPSINCLUDE} ${OBJDEST} -c $?

${EIR4MODS}: ${OBJDIR}/%.${MOD}: ${EIR4}/%.F
	@- /bin/rm -f ${OBJDIR}/$*.f ${OBJDIR}/$*.o
ifeq ($(strip $(CPP)),)
	${FC} ${FCOPTS} ${FPOPTS} ${FFLAGSEXTRA} ${DEFINES} ${DPFINES} ${EQUIVS} ${SOLPSINCLUDE} ${SOLPS4INCLUDE} -c $<
else
ifeq ($(strip $(SED)),)
	-${CPP} ${DEFINES} ${DPFINES} -DDIMENSIONS_MODULE ${EQUIVS} -P ${SOLPSINCLUDE} ${SOLPS4INCLUDE} $< ${OBJDIR}/$*.f
else
	-${CPP} ${DEFINES} ${DPFINES} -DDIMENSIONS_MODULE ${EQUIVS} -P ${SOLPSINCLUDE} ${SOLPS4INCLUDE} $< | ${SED} > ${OBJDIR}/$*.f
endif
	${FC} ${FCOPTS} ${FPOPTS} ${FFLAGSEXTRA} -c ${MODINCLUDE} ${INCMODS} ${SOLPS4INCLUDE} ${OBJDEST} ${OBJDIR}/$*.f
	@touch ${OBJDIR}/$*.${MOD}
endif

ifdef USE_EIRENE
${OBJDIR}/libsolps4.a: ${SOLPS4OBJS} ${EIR4MODS}
else
${OBJDIR}/libsolps4.a: ${SOLPS4OBJS}
endif
	${BLD} $@ ${SOLPS4OBJS}

${OBJDIR}/b2rw.o: ${OBJDIR}/eirdiag.${MOD}
${OBJDIR}/init.o: ${OBJDIR}/eirdiag.${MOD}
${OBJDIR}/default.o: ${OBJDIR}/ceirsrt.${MOD} ${OBJDIR}/eirdiag.${MOD}
${OBJDIR}/user_default.o: ${OBJDIR}/eirdiag.${MOD}

ifneq (${MOD},o)
${OBJDIR}/adsp.${MOD}: ${OBJDIR}/cadgeo.${MOD} ${OBJDIR}/clogau.${MOD} ${OBJDIR}/comusr.${MOD} ${OBJDIR}/cpes.${MOD} ${OBJDIR}/ctrcei.${MOD} ${OBJDIR}/comprt.${MOD}
${OBJDIR}/avltree.${MOD}: ${OBJDIR}/ccona.${MOD}
${OBJDIR}/braeir.${MOD}: ${OBJDIR}/precision.${MOD} ${OBJDIR}/parmmod.${MOD} ${OBJDIR}/b2mod_dimensions.${MOD}
${OBJDIR}/caprmc.${MOD}: ${OBJDIR}/cgrid.${MOD} ${OBJDIR}/comxs.${MOD} ${OBJDIR}/comsou.${MOD}
${OBJDIR}/ccflux.${MOD}: ${OBJDIR}/ctrig.${MOD} ${OBJDIR}/cgeom.${MOD}
${OBJDIR}/ccoupl.${MOD}: ${OBJDIR}/precision.${MOD} ${OBJDIR}/parmmod.${MOD}
${OBJDIR}/clgin.${MOD}: ${OBJDIR}/parmmod.${MOD}
${OBJDIR}/ccrm.${MOD}: ${OBJDIR}/cestim.${MOD} ${OBJDIR}/csdvi.${MOD} ${OBJDIR}/czt1.${MOD} ${OBJDIR}/photon.${MOD}
${OBJDIR}/ceirsrt.${MOD}: ${OBJDIR}/precision.${MOD} ${OBJDIR}/b2mod_dimensions.${MOD}
${OBJDIR}/clgin.${MOD}: ${OBJDIR}/precision.${MOD} ${OBJDIR}/parmmod.${MOD}
${OBJDIR}/comxs.${MOD}: ${OBJDIR}/cupd.${MOD}
${OBJDIR}/cpes.${MOD}: ${OBJDIR}/comprt.${MOD} ${OBJDIR}/ctrcei.${MOD} ${OBJDIR}/eirmod_precision.${MOD}
${OBJDIR}/cupd.${MOD}: ${OBJDIR}/comsig.${MOD}
${OBJDIR}/eirdiag.${MOD}: ${OBJDIR}/precision.${MOD} ${OBJDIR}/parmmod.${MOD} ${OBJDIR}/braeir.${MOD} ${OBJDIR}/ccoupl.${MOD} ${OBJDIR}/clgin.${MOD}
${OBJDIR}/eirgrid_lib.${MOD}: ${OBJDIR}/eirmap.${MOD}
${OBJDIR}/parmmod.${MOD}: ${OBJDIR}/precision.${MOD}
endif
${OBJDIR}/adsp.o: ${OBJDIR}/cadgeo.o ${OBJDIR}/clogau.o ${OBJDIR}/comusr.o ${OBJDIR}/cpes.o ${OBJDIR}/ctrcei.o ${OBJDIR}/comprt.o
${OBJDIR}/avltree.o: ${OBJDIR}/ccona.o
${OBJDIR}/braeir.o: ${OBJDIR}/precision.o ${OBJDIR}/parmmod.o ${OBJDIR}/b2mod_dimensions.o
${OBJDIR}/caprmc.o: ${OBJDIR}/cgrid.o ${OBJDIR}/comxs.o ${OBJDIR}/comsou.o
${OBJDIR}/ccflux.o: ${OBJDIR}/ctrig.o ${OBJDIR}/cgeom.o
${OBJDIR}/ccoupl.o: ${OBJDIR}/precision.o ${OBJDIR}/parmmod.o
${OBJDIR}/clgin.o: ${OBJDIR}/parmmod.o
${OBJDIR}/ccrm.o: ${OBJDIR}/cestim.o ${OBJDIR}/csdvi.o ${OBJDIR}/czt1.o ${OBJDIR}/photon.o
${OBJDIR}/ceirsrt.o: ${OBJDIR}/precision.o ${OBJDIR}/b2mod_dimensions.o
${OBJDIR}/clgin.o: ${OBJDIR}/precision.o ${OBJDIR}/parmmod.o
${OBJDIR}/comxs.o: ${OBJDIR}/cupd.o
${OBJDIR}/cpes.o: ${OBJDIR}/comprt.o ${OBJDIR}/ctrcei.o ${OBJDIR}/eirmod_precision.o
${OBJDIR}/cupd.o: ${OBJDIR}/comsig.o
${OBJDIR}/eirdiag.o: ${OBJDIR}/precision.o ${OBJDIR}/parmmod.o ${OBJDIR}/braeir.o ${OBJDIR}/ccoupl.o ${OBJDIR}/clgin.o
${OBJDIR}/eirgrid_lib.o: ${OBJDIR}/eirmap.o
${OBJDIR}/parmmod.o: ${OBJDIR}/precision.o

# target 'clean' cleans up the directory.
clean :
	-mkdir ${OBJDIR}/.delete
	-mv -i ${OBJDIR}/*.o ${OBJDIR}/*.f ${OBJDIR}/*.f90 ${OBJDIR}/*.a ${OBJDIR}/*.exe ${SRCDIR}/include/git_version_B25.h ${OBJDIR}/LISTOBJ ${OBJDIR}/dependencies ${OBJDIR}/mpiversion.mk ${OBJDIR}/.delete > /dev/null 2>&1
ifneq (${MOD},o)
	-mv -i ${OBJDIR}/*.${MOD} ${OBJDIR}/.delete > /dev/null 2>&1
endif
ifdef SOLPSTOP
ifdef LD_NETCDF
	-rm -f ${NCODIR}/*.f90 ${NCODIR}/*.o ${NCODIR}/*.exe
endif
endif
	-rm -rf ${OBJDIR}/.delete &

ifndef DIFF
depend: ${OBJDIR}/LISTOBJ ${B2OBJS:.o=.F} ${B2F90OBJS:.o=.F90} ${EXELIST:.o=.F} ${EX90LIST:.o=.F90}
	@`which makedepend` -p'$${OBJDIR}/' ${DEFINES} -f- ${SOLPSINCLUDE} $^ | \
	sed 's,^$${OBJDIR}/[^ ][^ ]*/,\$${OBJDIR}/,' | \
        sed 's,: ${SOLPSTOP},: $${SOLPSTOP},' > ${OBJDIR}/dependencies
	@echo '# 1' >> ${OBJDIR}/dependencies
ifneq (${MOD},o)
	@`which makedepend` -p'$${OBJDIR}/' ${DEFINES} -f- ${SOLPSINCLUDE} ${MODLIST} -o.${MOD} | \
	sed 's,^$${OBJDIR}/[^ ][^ ]*/,\$${OBJDIR}/,' | \
        sed 's,: ${SOLPSTOP},: $${SOLPSTOP},' >> ${OBJDIR}/dependencies
	@echo '# 2' >> ${OBJDIR}/dependencies
endif
ifeq ($(shell [ -d ${SRCLOCAL} ] && echo yes || echo no ),yes)
	@egrep -aiH '^ {6,}use ' ${SRCLOCAL}/*.F | grep -v 'IGNORE' | tr , ' ' | awk '{sub("\\.F:",".o:",$$1);sub("^.*/","$${OBJDIR}/",$$1); print $$1,"$${OBJDIR}/"tolower($$3)".${MOD}"}' >> ${OBJDIR}/dependencies
	@echo '# 3' >> ${OBJDIR}/dependencies
endif
	@egrep -aiH '^ {6,}use ' ${SRCDIR}/*/*.F | grep -v 'IGNORE' | tr , ' ' | awk '{sub("\\.F:",".o:",$$1);sub("^.*/","$${OBJDIR}/",$$1); print $$1,"$${OBJDIR}/"tolower($$3)".${MOD}"}' >> ${OBJDIR}/dependencies
	@echo '# 4a' >> ${OBJDIR}/dependencies
	@egrep -aiH '^ {0,}use ' ${SRCDIR}/*/*.F90 | grep -v 'IGNORE' | tr , ' ' | awk '{sub("\\.F90:",".o:",$$1);sub("^.*/","$${OBJDIR}/",$$1); print $$1,"$${OBJDIR}/"tolower($$3)".${MOD}"}' >> ${OBJDIR}/dependencies
	@echo '# 4b' >> ${OBJDIR}/dependencies
ifneq (${MOD},o)
	@egrep -aiH '^ {6,}use ' ${MODLISTF} | grep -v 'IGNORE' | tr , ' ' | awk '{sub("\\.F:",".${MOD}:",$$1);sub("\\.f:",".${MOD}:",$$1);sub("^.*/","$${OBJDIR}/",$$1); print $$1,"$${OBJDIR}/"tolower($$3)".${MOD}"}' >> ${OBJDIR}/dependencies
	@echo '# 5a' >> ${OBJDIR}/dependencies
ifdef MODLISTF90
	@egrep -aiH '^ {0,}use ' ${MODLISTF90} | grep -v 'IGNORE' | tr , ' ' | awk '{sub("\\.F90:",".${MOD}:",$$1);sub("\\.f90:",".${MOD}:",$$1);sub("^.*/","$${OBJDIR}/",$$1); print $$1,"$${OBJDIR}/"tolower($$3)".${MOD}"}' >> ${OBJDIR}/dependencies
	@echo '# 5b' >> ${OBJDIR}/dependencies
endif
endif

else

depend: ${DIFFDIR}/b2mod_dimensions.F ${OBJDIR}/LISTOBJ ${B2OBJS:.o=.F} ${B2F90OBJS:.o=.F90}
	@`which makedepend` -p'$${OBJDIR}/' ${DEFINES} -f- ${SOLPSINCLUDE} $^ | \
	sed 's,^$${OBJDIR}/[^ ][^ ]*/,\$${OBJDIR}/,' | \
	sed 's,: ${SOLPSTOP},: $${SOLPSTOP},' > ${OBJDIR}/dependencies
	@echo '# 1' >> ${OBJDIR}/dependencies
ifneq (${MOD},o)
	@`which makedepend` -p'$${OBJDIR}/' ${DEFINES} -f- ${SOLPSINCLUDE} ${MODLIST} -o.${MOD} | \
	sed 's,^$${OBJDIR}/[^ ][^ ]*/,\$${OBJDIR}/,' | \
	sed 's,: ${SOLPSTOP},: $${SOLPSTOP},' >> ${OBJDIR}/dependencies
	@echo '# 2' >> ${OBJDIR}/dependencies
endif
	@egrep -aiH '^ {0,}use ' ${DIFFPATH}/*.F | grep -v 'IGNORE' | awk '{sub(/,.*/,""); print}' | awk '{sub("\\.F:",".o:",$$1);sub("^.*/","$${OBJDIR}/",$$1); print $$1,"$${OBJDIR}/"tolower($$3)".${MOD}"}' >> ${OBJDIR}/dependencies
	@echo '# 3' >> ${OBJDIR}/dependencies
	@egrep -aiH '^ {0,}use ' ${DIFFPATH}/*.F90 | grep -v 'IGNORE' | awk '{sub(/,.*/,""); print}' | awk '{sub("\\.F90:",".o:",$$1);sub("^.*/","$${OBJDIR}/",$$1); print $$1,"$${OBJDIR}/"tolower($$3)".${MOD}"}' >> ${OBJDIR}/dependencies
	@echo '# 4' >> ${OBJDIR}/dependencies
ifneq (${MOD},o)
	@egrep -aiH '^ {6,}use ' ${MODLISTF} | grep -v 'IGNORE' | awk '{sub(/,.*/,""); print}' | awk '{sub("\\.F:",".${MOD}:",$$1);sub("\\.f:",".${MOD}:",$$1);sub("^.*/","$${OBJDIR}/",$$1); print $$1,"$${OBJDIR}/"tolower($$3)".${MOD}"}' >> ${OBJDIR}/dependencies
	@echo '# 5a' >> ${OBJDIR}/dependencies
ifdef MODLISTF90
	@egrep -aiH '^ {0,}use ' ${MODLISTF90} | grep -v 'IGNORE' | awk '{sub(/,.*/,""); print}' | awk '{sub("\\.F90:",".${MOD}:",$$1);sub("\\.f90:",".${MOD}:",$$1);sub("^.*/","$${OBJDIR}/",$$1); print $$1,"$${OBJDIR}/"tolower($$3)".${MOD}"}' >> ${OBJDIR}/dependencies
	@echo '# 5b' >> ${OBJDIR}/dependencies
endif
endif

endif

tags:
	rm -f ${SRCB2}/TAGS ; ${MAKETAGS} ${SRCB2}/TAGS ${TAGSLIST} || touch ${SRCB2}/TAGS

listobj: local ${DOCDIR}/b2cdci.F ${DOCDIR}/b2cdcn.F
ifdef USE_EIRENE
	@rm -f ${OBJDIR}/LISTOBJ; touch ${OBJDIR}/LISTOBJ; l="OBJS ="; \
	for d in `echo "${FPATH}" | tr : \ `; do \
		l="$$l `(cd $$d > /dev/null; echo *.F)`"; \
	done; \
	for d in `echo "${FFPATH}" | tr : \ `; do \
		l="$$l `(cd $$d > /dev/null; echo *.F90)`"; \
	done; \
	E="-e 's/ \*\.F90//g' -e 's/ \*\.F//g' -e 's/ eirmod_\*\.F90//g' -e 's/eirmod_\*\.f//g' -e 's/\.F90/\.o/g' -e 's/\.F/\.o/g' -e 's/\.f/\.o/g'" ; for f in ${EXCLUDELIST}; do \
		E="$$E -e 's/ $$f//'"; \
	done; \
	echo "$$l" | eval sed "$$E" > ${OBJDIR}/LISTOBJ
else
	@rm -f ${OBJDIR}/LISTOBJ; touch ${OBJDIR}/LISTOBJ; l="OBJS ="; \
	for d in `echo "${FPATH}" | tr : \ `; do \
		l="$$l `(cd $$d > /dev/null; echo *.F)`"; \
	done; \
	for d in `echo "${FFPATH}" | tr : \ `; do \
		l="$$l `(cd $$d > /dev/null; echo *.F90)`"; \
	done; \
	E="-e 's/ \*\.F90//g' -e 's/ \*\.F//g' -e 's/\.F90/\.o/g' -e 's/\.F/\.o/g'" ; for f in ${EXCLUDELIST}; do \
		E="$$E -e 's/ $$f//'"; \
	done; \
	echo "$$l" | eval sed "$$E" > ${OBJDIR}/LISTOBJ
endif
	@ll="B2OBJS ="; \
	for d in `echo "${FPATH}" | tr : \ `; do \
		ll="$$ll `(cd $$d > /dev/null; echo *.F)`"; \
	done; \
	E="-e 's/ \*\.F//g' -e 's/\.F/\.o/g'" ; for f in ${EXCLUDELIST}; do \
		E="$$E -e 's/ $$f//'"; \
	done; \
	echo "$$ll" | eval sed "$$E" >> ${OBJDIR}/LISTOBJ
	@lll="B2F90OBJS ="; \
	for d in `echo "${FFPATH}" | tr : \ `; do \
		lll="$$lll `(cd $$d > /dev/null; echo *.F90)`"; \
	done; \
	E="-e 's/ \*\.F90//g' -e 's/\.F90/\.o/g'" ; for f in ${EXCLUDELIST}; do \
		E="$$E -e 's/ $$f//'"; \
	done; \
	echo "$$lll" | eval sed "$$E" >> ${OBJDIR}/LISTOBJ

# Rebuild LISTOBJ only when the module structure changes (.new_modules is
# updated whenever modules are added or removed), not on every invocation.
# listobj is still phony so it can be called explicitly; LISTOBJ as a real
# file target avoids the "always stale" behaviour of a phony prerequisite.
# NOTE: SKIP_LISTOBJ_INCLUDE=1 prevents the recursive subprocess from
# including the still-stale LISTOBJ and immediately re-triggering this rule,
# which would otherwise cause infinite recursion.
${OBJDIR}/LISTOBJ: ${SRCDIR}/modules/.new_modules
	$(MAKE) SKIP_LISTOBJ_INCLUDE=1 listobj

VERSION: ${SRCDIR}/include/git_version_B25.h

# The version header is assembled in a scratch file first, then atomically
# moved into the shared src/include only if it changed.  The scratch file lives
# in the per-build ${OBJDIR} (not the shared source tree) so that two concurrent
# B2.5 builds (e.g. 'make -jN all' building b25 and b25eirene together, or the
# CI line 'make -jN solps_nox b25_nox') do not interleave their appends into one
# shared file and corrupt the generated Fortran.  The final mv is atomic and the
# content is identical across builds (git-describe output), so it is race-safe.
${SRCDIR}/include/git_version_B25.h: force
	@echo "      character*32 :: git_version_B25 =" > ${OBJDIR}/git_version_new.h
	@echo "     . '`git describe --tags --dirty --always | cut -c 1-32`'" >> ${OBJDIR}/git_version_new.h
ifdef SOLPS_CPP
	@echo "      character*32 :: git_version_ADAS =" >> ${OBJDIR}/git_version_new.h
	@echo "     . '`( cd $${SOLPSTOP}/modules/adas ; git describe --tags --dirty --always | cut -c 1-32 )`'" >> ${OBJDIR}/git_version_new.h
	@echo "      character*32 :: git_version_SOLPS =" >> ${OBJDIR}/git_version_new.h
	@echo "     . '`( cd $${SOLPSTOP} ; git describe --tags --dirty --always | cut -c 1-32 )`'" >> ${OBJDIR}/git_version_new.h
else
	@echo "      character*32 :: git_version_ADAS = '0.0.0-0-g0000000'" >> ${OBJDIR}/git_version_new.h
	@echo "      character*32 :: git_version_SOLPS = '0.0.0-0-g0000000'" >> ${OBJDIR}/git_version_new.h
endif
	@if cmp -s ${OBJDIR}/git_version_new.h ${SRCDIR}/include/git_version_B25.h; then rm ${OBJDIR}/git_version_new.h; else mv ${OBJDIR}/git_version_new.h ${SRCDIR}/include/git_version_B25.h; fi

${OBJDIR}:
	mkdir -p ${OBJDIR}

${OBJDIR}/dependencies: ${SRCDIR}/modules/.new_modules | ${OBJDIR}
ifneq (${OBJDIR},${OBNDIR})
ifeq ($(shell [ -d ${OBNDIR} ] && echo yes || echo no ),no)
	-mkdir -p ${OBNDIR}
endif
endif
	printf '# Dummy dependencies file for B2.5\n' > ${OBJDIR}/dependencies
	${MAKE} tags
	${MAKE} VERSION
	${MAKE} depend

# retrieve_fnn_datasets fetches all three FNN files in one go, so a single
# stamp file stands for the set and the script runs at most once per make.
# The script leaves unchanged files with their old timestamps, which is why the
# files themselves cannot serve as targets.  A missing file forces a new fetch.
# Separate make processes (e.g. 'make -j b25_nox_openmp b25eirene_nox_openmp')
# share ${AMDIR}, so the fetch and the stamp update run under an exclusive
# lock; a process that waited for the lock skips the fetch if the stamp has
# meanwhile become up to date.  Without flock the fetch runs unlocked.
FNN_FILES = ${AMDIR}/dbe.fnn ${AMDIR}/dc.fnn ${AMDIR}/dw.fnn
FNN_STAMP = ${AMDIR}/.fnn_datasets_retrieved
FNN_LOCK  = ${AMDIR}/.fnn_datasets.lock
ifneq ($(filter-out $(wildcard ${FNN_FILES}),${FNN_FILES}),)
$(shell rm -f ${FNN_STAMP})
endif

AM_FILES: ${FNN_STAMP}

${FNN_STAMP}: ${AMDIR}/retrieve_fnn_datasets
	cd ${AMDIR} ; \
	fetch='[ ${FNN_STAMP} -nt retrieve_fnn_datasets ] || { ./retrieve_fnn_datasets && touch ${FNN_STAMP} ; }' ; \
	if command -v flock > /dev/null 2>&1 ; then \
	  flock ${FNN_LOCK} sh -c "$$fetch" ; \
	else \
	  sh -c "$$fetch" ; \
	fi

$(shell [ -s ${OBJDIR}/dependencies ] || rm -f ${OBJDIR}/dependencies)
include ${OBJDIR}/dependencies
ifeq ($(shell [ -e ${SRCB2}/config/dependencies.local ] && echo yes || echo no ),yes)
include ${SRCB2}/config/dependencies.local
endif

ifeq ($(COMPILER),g77)
${OBJDIR}/b2stbc.o : b2stbc.F
	@- /bin/rm -f ${OBJDIR}/b2stbc.f ${OBJDIR}/b2stbc.o
ifeq ($(strip $(CPP)),)
	${FC} ${FCOPTS} ${FPOPTS} ${FFLAGSEXTRA} ${DEFINES} ${DPFINES} ${EQUIVS} ${SOLPSINCLUDE} -c $<
else
ifeq ($(strip $(SED)),)
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< ${OBJDIR}/b2stbc.f
else
	-${CPP} ${DEFINES} ${DPFINES} ${EQUIVS} -P ${SOLPSINCLUDE} $< | ${SED} > ${OBJDIR}/b2stbc.f
endif
	${FC} ${FCOPTS} ${FPOPTS} ${FFLAGSEXTRA} -O1 -c ${INCMOD}${OBJDIR} ${OBJDIR}/b2stbc.f
endif
	@if [ -f b2stbc.o ] ; then /bin/mv b2stbc.o ${OBJDIR}/ ; fi
endif

echo:
	@echo LD_CATALYST=${LD_CATALYST}
	@echo SOLPSINCLUDE=${SOLPSINCLUDE}
	@echo LDLIBES=${LDLIBES}
	@echo DEFINES=${DEFINES}
	@echo DPFINES=${DPFINES}
	@echo EQUIVS=${EQUIVS}
	@echo VPATH=${VPATH}
	@echo FPATH=${FPATH}
	@echo OBJDIR=${OBJDIR}
	@echo OBJS=${OBJS}
	@echo SOLPS4OBJS=${SOLPS4OBJS}
	@echo EIR4MODS=${EIR4MODS}
	@echo EIR4OBJS=${EIR4OBJS}
	@echo MODLIST=${MODLIST}
	@echo MODLISTF=${MODLISTF}
	@echo MODLISTF90=${MODLISTF90}
	@echo MODULES=${MODULES}
	@echo MODOBJS=${MODOBJS}
	@echo MODMODS=${MODMODS}
	@echo MODLOCAL=${MODLOCAL}
	@echo $(filter-out ${MODOBJS},${ALLOBJS})
	@echo EXCLUDELIST=${EXCLUDELIST}
	@echo EXELIST=${EXELIST}
	@echo EX90LIST=${EX90LIST}
	@echo GREXE=${GREXE}
	@echo MNEXE=${MNEXE}
	@echo AMEXE=${AMEXE}
	@echo XDEXE=${XDEXE}
	@echo OTEXE=${OTEXE}
	@echo O9EXE=${O9EXE}
	@echo IDEXE=${IDEXE}
	@echo NCEXE=${NCEXE}
	@echo NREXE=${NREXE}
	@echo MNDEXE=${MNDEXE}
	@echo MNBEXE=${MNBEXE}
	@echo OPTEXE=${OPTEXE}
	@echo DIFFPATH=${DIFFPATH}
	@echo MNEXTRA=${MNEXTRA}
	@echo AMEXTRA=${AMEXTRA}
	@echo ADEXTRA=${ADEXTRA}

local: ${SRCLOCAL}/b2local.F ${MODLOCAL}/b2mod_local.F ${INCLOCAL}/b2local.h

# Placeholder files for local code. They are created only when missing, so
# user modifications are never overwritten, and each one is written to a
# private temporary file and renamed into place, so concurrent sub-makes
# (parallel b25eirene_* targets, or several compilers building in the same
# tree) cannot interleave their output.
${SRCLOCAL}/b2local.F:
	mkdir -p ${SRCLOCAL}
	{ echo "      subroutine b2local" ; \
	  echo "c" ; \
	  echo "c store local or locally modified subroutines in this directory" ; \
	  echo "c" ; \
	  echo "      use b2mod_local" ; \
	  echo '#include "b2local.h"' ; \
	  echo "c" ; \
	  echo "      end subroutine b2local" ; } > $@.$$$$ && mv -f $@.$$$$ $@

${MODLOCAL}/b2mod_local.F:
	mkdir -p ${MODLOCAL}
	{ echo "      module b2mod_local" ; \
	  echo "c" ; \
	  echo "c store local or locally modified modules in this directory" ; \
	  echo "c" ; \
	  echo "      end module b2mod_local" ; } > $@.$$$$ && mv -f $@.$$$$ $@

${INCLOCAL}/b2local.h:
	mkdir -p ${INCLOCAL}
	{ echo "c" ; \
	  echo "c store local or locally modified include files in this directory" ; \
	  echo "c" ; } > $@.$$$$ && mv -f $@.$$$$ $@

${OBJDIR}/mpiversion.mk: ${MAKES} | ${OBJDIR}
ifdef NO_MPI
	echo 'MPI_VERSION=0' > ${OBJDIR}/mpiversion.mk
else
	printf "use mpi\nWRITE(*,fmt='(A12,I1)') 'MPI_VERSION=', MPI_VERSION\nWRITE(*,fmt='(A9)') 'MPI_MOD=1'\nEND\n" > ${OBJDIR}/mpi_version.f90
	( ${FC} ${FCOPTS} ${FPOPTS} ${SOLPSINCLUDE} -o ${OBJDIR}/mpi_version ${OBJDIR}/mpi_version.f90 ${LD_MPI} && ( ${OBJDIR}/mpi_version | tail -n2 ) || \
	( printf "include 'mpif.h'\nWRITE(*,fmt='(A12,I1)') 'MPI_VERSION=', MPI_VERSION\nWRITE(*,fmt='(A9)') 'MPI_MOD=0'\nEND\n" > ${OBJDIR}/mpi_version.f90 ; \
	${FC} ${FCOPTS} ${FPOPTS} ${SOLPSINCLUDE} -o ${OBJDIR}/mpi_version ${OBJDIR}/mpi_version.f90 ${LD_MPI} && ( ${OBJDIR}/mpi_version | tail -n2 ) || ( echo MPI_VERSION=0 ; echo MPI_MOD=0 ) ) ) > ${OBJDIR}/mpiversion.mk
endif

ensure_adas:
	@if [ ! -d "${SOLPSTOP}/modules/adas" ] || [ -z "$$(ls -A "${SOLPSTOP}/modules/adas" 2>/dev/null)" ]; then \
	echo "ADAS directory missing or empty: running fetch_adas_datafiles"; \
	fetch_adas_datafiles; \
	fi

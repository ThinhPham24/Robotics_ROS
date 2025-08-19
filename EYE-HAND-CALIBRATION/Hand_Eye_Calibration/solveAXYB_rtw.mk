###########################################################################
## Makefile generated for component 'solveAXYB'. 
## 
## Makefile     : solveAXYB_rtw.mk
## Generated on : Mon Jan 15 01:40:04 2024
## Final product: .\solveAXYB.lib
## Product type : static-library
## 
###########################################################################

###########################################################################
## MACROS
###########################################################################

# Macro Descriptions:
# PRODUCT_NAME            Name of the system to build
# MAKEFILE                Name of this makefile
# COMPILER_COMMAND_FILE   Compiler command listing model reference header paths
# CMD_FILE                Command file
# MODELLIB                Static library target

PRODUCT_NAME              = solveAXYB
MAKEFILE                  = solveAXYB_rtw.mk
MATLAB_ROOT               = C:\PROGRA~1\MATLAB\R2022b
MATLAB_BIN                = C:\PROGRA~1\MATLAB\R2022b\bin
MATLAB_ARCH_BIN           = $(MATLAB_BIN)\win64
START_DIR                 = F:\PostDoc\Hand_Eye_3D\probabilisticAXYB-main\probabilisticAXYB-main\AXYB_sgo_solver
TGT_FCN_LIB               = ISO_C++11
SOLVER_OBJ                = 
CLASSIC_INTERFACE         = 0
MODEL_HAS_DYNAMICALLY_LOADED_SFCNS = 
RELATIVE_PATH_TO_ANCHOR   = ..\..\..
COMPILER_COMMAND_FILE     = solveAXYB_rtw_comp.rsp
CMD_FILE                  = solveAXYB_rtw.rsp
C_STANDARD_OPTS           = 
CPP_STANDARD_OPTS         = 
NODEBUG                   = 1
MODELLIB                  = solveAXYB.lib

###########################################################################
## TOOLCHAIN SPECIFICATIONS
###########################################################################

# Toolchain Name:          Microsoft Visual C++ 2022 v17.0 | nmake (64-bit Windows)
# Supported Version(s):    17.0
# ToolchainInfo Version:   2022b
# Specification Revision:  1.0
# 
#-------------------------------------------
# Macros assumed to be defined elsewhere
#-------------------------------------------

# NODEBUG
# cvarsdll
# cvarsmt
# conlibsmt
# ldebug
# conflags
# cflags

#-----------
# MACROS
#-----------

MW_EXTERNLIB_DIR    = $(MATLAB_ROOT)\extern\lib\win64\microsoft
MW_LIB_DIR          = $(MATLAB_ROOT)\lib\win64
CPU                 = AMD64
APPVER              = 5.02
CVARSFLAG           = $(cvarsmt)
CFLAGS_ADDITIONAL   = -D_CRT_SECURE_NO_WARNINGS
CPPFLAGS_ADDITIONAL = -EHs -D_CRT_SECURE_NO_WARNINGS /wd4251 /Zc:__cplusplus
LIBS_TOOLCHAIN      = $(conlibs)

TOOLCHAIN_SRCS = 
TOOLCHAIN_INCS = 
TOOLCHAIN_LIBS = 

#------------------------
# BUILD TOOL COMMANDS
#------------------------

# C Compiler: Microsoft Visual C Compiler
CC = cl

# Linker: Microsoft Visual C Linker
LD = link

# C++ Compiler: Microsoft Visual C++ Compiler
CPP = cl

# C++ Linker: Microsoft Visual C++ Linker
CPP_LD = link

# Archiver: Microsoft Visual C/C++ Archiver
AR = lib

# MEX Tool: MEX Tool
MEX_PATH = $(MATLAB_ARCH_BIN)
MEX = "$(MEX_PATH)\mex"

# Download: Download
DOWNLOAD =

# Execute: Execute
EXECUTE = $(PRODUCT)

# Builder: NMAKE Utility
MAKE = nmake


#-------------------------
# Directives/Utilities
#-------------------------

CDEBUG              = -Zi
C_OUTPUT_FLAG       = -Fo
LDDEBUG             = /DEBUG
OUTPUT_FLAG         = -out:
CPPDEBUG            = -Zi
CPP_OUTPUT_FLAG     = -Fo
CPPLDDEBUG          = /DEBUG
OUTPUT_FLAG         = -out:
ARDEBUG             =
STATICLIB_OUTPUT_FLAG = -out:
MEX_DEBUG           = -g
RM                  = @del
ECHO                = @echo
MV                  = @ren
RUN                 = @cmd /C

#--------------------------------------
# "Faster Runs" Build Configuration
#--------------------------------------

ARFLAGS              = /nologo
CFLAGS               = $(cflags) $(CVARSFLAG) $(CFLAGS_ADDITIONAL) \
                       /O2 /Oy-
CPPFLAGS             = /TP $(cflags) $(CVARSFLAG) $(CPPFLAGS_ADDITIONAL) \
                       /O2 /Oy-
CPP_LDFLAGS          = $(ldebug) $(conflags) $(LIBS_TOOLCHAIN)
CPP_SHAREDLIB_LDFLAGS  = $(ldebug) $(conflags) $(LIBS_TOOLCHAIN) \
                         -dll -def:$(DEF_FILE)
DOWNLOAD_FLAGS       =
EXECUTE_FLAGS        =
LDFLAGS              = $(ldebug) $(conflags) $(LIBS_TOOLCHAIN)
MEX_CPPFLAGS         =
MEX_CPPLDFLAGS       =
MEX_CFLAGS           =
MEX_LDFLAGS          =
MAKE_FLAGS           = -f $(MAKEFILE)
SHAREDLIB_LDFLAGS    = $(ldebug) $(conflags) $(LIBS_TOOLCHAIN) \
                       -dll -def:$(DEF_FILE)



###########################################################################
## OUTPUT INFO
###########################################################################

PRODUCT = .\solveAXYB.lib
PRODUCT_TYPE = "static-library"
BUILD_TYPE = "Static Library"

###########################################################################
## INCLUDE PATHS
###########################################################################

INCLUDES_BUILDINFO = 

INCLUDES = $(INCLUDES_BUILDINFO)

###########################################################################
## DEFINES
###########################################################################

DEFINES_CUSTOM = 
DEFINES_STANDARD = -DMODEL=solveAXYB

DEFINES = $(DEFINES_CUSTOM) $(DEFINES_STANDARD)

###########################################################################
## SOURCE FILES
###########################################################################

SRCS = $(START_DIR)\codegen\lib\solveAXYB\solveAXYB_data.cpp $(START_DIR)\codegen\lib\solveAXYB\rt_nonfinite.cpp $(START_DIR)\codegen\lib\solveAXYB\rtGetNaN.cpp $(START_DIR)\codegen\lib\solveAXYB\rtGetInf.cpp $(START_DIR)\codegen\lib\solveAXYB\solveAXYB_initialize.cpp $(START_DIR)\codegen\lib\solveAXYB\solveAXYB_terminate.cpp $(START_DIR)\codegen\lib\solveAXYB\solveAXYB.cpp $(START_DIR)\codegen\lib\solveAXYB\pinv.cpp $(START_DIR)\codegen\lib\solveAXYB\svd.cpp $(START_DIR)\codegen\lib\solveAXYB\xnrm2.cpp $(START_DIR)\codegen\lib\solveAXYB\xdotc.cpp $(START_DIR)\codegen\lib\solveAXYB\eig.cpp $(START_DIR)\codegen\lib\solveAXYB\xzlartg.cpp $(START_DIR)\codegen\lib\solveAXYB\LogSO3.cpp $(START_DIR)\codegen\lib\solveAXYB\det.cpp $(START_DIR)\codegen\lib\solveAXYB\svd1.cpp $(START_DIR)\codegen\lib\solveAXYB\minOrMax.cpp $(START_DIR)\codegen\lib\solveAXYB\norm.cpp $(START_DIR)\codegen\lib\solveAXYB\LargeSO3.cpp $(START_DIR)\codegen\lib\solveAXYB\xaxpy.cpp $(START_DIR)\codegen\lib\solveAXYB\xrotg.cpp $(START_DIR)\codegen\lib\solveAXYB\xrot.cpp $(START_DIR)\codegen\lib\solveAXYB\xswap.cpp $(START_DIR)\codegen\lib\solveAXYB\schur.cpp $(START_DIR)\codegen\lib\solveAXYB\xzlarf.cpp $(START_DIR)\codegen\lib\solveAXYB\xdhseqr.cpp $(START_DIR)\codegen\lib\solveAXYB\xzlarfg.cpp $(START_DIR)\codegen\lib\solveAXYB\xdlanv2.cpp $(START_DIR)\codegen\lib\solveAXYB\xzggev.cpp $(START_DIR)\codegen\lib\solveAXYB\xzhgeqz.cpp $(START_DIR)\codegen\lib\solveAXYB\sqrt.cpp $(START_DIR)\codegen\lib\solveAXYB\xztgevc.cpp $(START_DIR)\codegen\lib\solveAXYB\solvePQProblem.cpp $(START_DIR)\codegen\lib\solveAXYB\solveAXYB_rtwutil.cpp

ALL_SRCS = $(SRCS)

###########################################################################
## OBJECTS
###########################################################################

OBJS = solveAXYB_data.obj rt_nonfinite.obj rtGetNaN.obj rtGetInf.obj solveAXYB_initialize.obj solveAXYB_terminate.obj solveAXYB.obj pinv.obj svd.obj xnrm2.obj xdotc.obj eig.obj xzlartg.obj LogSO3.obj det.obj svd1.obj minOrMax.obj norm.obj LargeSO3.obj xaxpy.obj xrotg.obj xrot.obj xswap.obj schur.obj xzlarf.obj xdhseqr.obj xzlarfg.obj xdlanv2.obj xzggev.obj xzhgeqz.obj sqrt.obj xztgevc.obj solvePQProblem.obj solveAXYB_rtwutil.obj

ALL_OBJS = $(OBJS)

###########################################################################
## PREBUILT OBJECT FILES
###########################################################################

PREBUILT_OBJS = 

###########################################################################
## LIBRARIES
###########################################################################

LIBS = 

###########################################################################
## SYSTEM LIBRARIES
###########################################################################

SYSTEM_LIBS = 

###########################################################################
## ADDITIONAL TOOLCHAIN FLAGS
###########################################################################

#---------------
# C Compiler
#---------------

CFLAGS_ = /source-charset:utf-8
CFLAGS_BASIC = $(DEFINES) @$(COMPILER_COMMAND_FILE)

CFLAGS = $(CFLAGS) $(CFLAGS_) $(CFLAGS_BASIC)

#-----------------
# C++ Compiler
#-----------------

CPPFLAGS_ = /source-charset:utf-8
CPPFLAGS_BASIC = $(DEFINES) @$(COMPILER_COMMAND_FILE)

CPPFLAGS = $(CPPFLAGS) $(CPPFLAGS_) $(CPPFLAGS_BASIC)

###########################################################################
## INLINED COMMANDS
###########################################################################


!include $(MATLAB_ROOT)\rtw\c\tools\vcdefs.mak


###########################################################################
## PHONY TARGETS
###########################################################################

.PHONY : all build clean info prebuild download execute set_environment_variables


all : build
	@cmd /C "@echo ### Successfully generated all binary outputs."


build : set_environment_variables prebuild $(PRODUCT)


prebuild : 


download : $(PRODUCT)


execute : download


set_environment_variables : 
	@set INCLUDE=$(INCLUDES);$(INCLUDE)
	@set LIB=$(LIB)


###########################################################################
## FINAL TARGET
###########################################################################

#---------------------------------
# Create a static library         
#---------------------------------

$(PRODUCT) : $(OBJS) $(PREBUILT_OBJS)
	@cmd /C "@echo ### Creating static library "$(PRODUCT)" ..."
	$(AR) $(ARFLAGS) -out:$(PRODUCT) @$(CMD_FILE)
	@cmd /C "@echo ### Created: $(PRODUCT)"


###########################################################################
## INTERMEDIATE TARGETS
###########################################################################

#---------------------
# SOURCE-TO-OBJECT
#---------------------

.c.obj :
	$(CC) $(CFLAGS) -Fo"$@" "$<"


.cpp.obj :
	$(CPP) $(CPPFLAGS) -Fo"$@" "$<"


{$(RELATIVE_PATH_TO_ANCHOR)}.c.obj :
	$(CC) $(CFLAGS) -Fo"$@" "$<"


{$(RELATIVE_PATH_TO_ANCHOR)}.cpp.obj :
	$(CPP) $(CPPFLAGS) -Fo"$@" "$<"


{$(START_DIR)\codegen\lib\solveAXYB}.c.obj :
	$(CC) $(CFLAGS) -Fo"$@" "$<"


{$(START_DIR)\codegen\lib\solveAXYB}.cpp.obj :
	$(CPP) $(CPPFLAGS) -Fo"$@" "$<"


{$(START_DIR)}.c.obj :
	$(CC) $(CFLAGS) -Fo"$@" "$<"


{$(START_DIR)}.cpp.obj :
	$(CPP) $(CPPFLAGS) -Fo"$@" "$<"


solveAXYB_data.obj : "$(START_DIR)\codegen\lib\solveAXYB\solveAXYB_data.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\solveAXYB_data.cpp"


rt_nonfinite.obj : "$(START_DIR)\codegen\lib\solveAXYB\rt_nonfinite.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\rt_nonfinite.cpp"


rtGetNaN.obj : "$(START_DIR)\codegen\lib\solveAXYB\rtGetNaN.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\rtGetNaN.cpp"


rtGetInf.obj : "$(START_DIR)\codegen\lib\solveAXYB\rtGetInf.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\rtGetInf.cpp"


solveAXYB_initialize.obj : "$(START_DIR)\codegen\lib\solveAXYB\solveAXYB_initialize.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\solveAXYB_initialize.cpp"


solveAXYB_terminate.obj : "$(START_DIR)\codegen\lib\solveAXYB\solveAXYB_terminate.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\solveAXYB_terminate.cpp"


solveAXYB.obj : "$(START_DIR)\codegen\lib\solveAXYB\solveAXYB.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\solveAXYB.cpp"


pinv.obj : "$(START_DIR)\codegen\lib\solveAXYB\pinv.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\pinv.cpp"


svd.obj : "$(START_DIR)\codegen\lib\solveAXYB\svd.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\svd.cpp"


xnrm2.obj : "$(START_DIR)\codegen\lib\solveAXYB\xnrm2.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xnrm2.cpp"


xdotc.obj : "$(START_DIR)\codegen\lib\solveAXYB\xdotc.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xdotc.cpp"


eig.obj : "$(START_DIR)\codegen\lib\solveAXYB\eig.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\eig.cpp"


xzlartg.obj : "$(START_DIR)\codegen\lib\solveAXYB\xzlartg.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xzlartg.cpp"


LogSO3.obj : "$(START_DIR)\codegen\lib\solveAXYB\LogSO3.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\LogSO3.cpp"


det.obj : "$(START_DIR)\codegen\lib\solveAXYB\det.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\det.cpp"


svd1.obj : "$(START_DIR)\codegen\lib\solveAXYB\svd1.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\svd1.cpp"


minOrMax.obj : "$(START_DIR)\codegen\lib\solveAXYB\minOrMax.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\minOrMax.cpp"


norm.obj : "$(START_DIR)\codegen\lib\solveAXYB\norm.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\norm.cpp"


LargeSO3.obj : "$(START_DIR)\codegen\lib\solveAXYB\LargeSO3.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\LargeSO3.cpp"


xaxpy.obj : "$(START_DIR)\codegen\lib\solveAXYB\xaxpy.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xaxpy.cpp"


xrotg.obj : "$(START_DIR)\codegen\lib\solveAXYB\xrotg.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xrotg.cpp"


xrot.obj : "$(START_DIR)\codegen\lib\solveAXYB\xrot.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xrot.cpp"


xswap.obj : "$(START_DIR)\codegen\lib\solveAXYB\xswap.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xswap.cpp"


schur.obj : "$(START_DIR)\codegen\lib\solveAXYB\schur.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\schur.cpp"


xzlarf.obj : "$(START_DIR)\codegen\lib\solveAXYB\xzlarf.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xzlarf.cpp"


xdhseqr.obj : "$(START_DIR)\codegen\lib\solveAXYB\xdhseqr.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xdhseqr.cpp"


xzlarfg.obj : "$(START_DIR)\codegen\lib\solveAXYB\xzlarfg.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xzlarfg.cpp"


xdlanv2.obj : "$(START_DIR)\codegen\lib\solveAXYB\xdlanv2.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xdlanv2.cpp"


xzggev.obj : "$(START_DIR)\codegen\lib\solveAXYB\xzggev.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xzggev.cpp"


xzhgeqz.obj : "$(START_DIR)\codegen\lib\solveAXYB\xzhgeqz.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xzhgeqz.cpp"


sqrt.obj : "$(START_DIR)\codegen\lib\solveAXYB\sqrt.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\sqrt.cpp"


xztgevc.obj : "$(START_DIR)\codegen\lib\solveAXYB\xztgevc.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\xztgevc.cpp"


solvePQProblem.obj : "$(START_DIR)\codegen\lib\solveAXYB\solvePQProblem.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\solvePQProblem.cpp"


solveAXYB_rtwutil.obj : "$(START_DIR)\codegen\lib\solveAXYB\solveAXYB_rtwutil.cpp"
	$(CPP) $(CPPFLAGS) -Fo"$@" "$(START_DIR)\codegen\lib\solveAXYB\solveAXYB_rtwutil.cpp"


###########################################################################
## DEPENDENCIES
###########################################################################

$(ALL_OBJS) : rtw_proj.tmw $(COMPILER_COMMAND_FILE) $(MAKEFILE)


###########################################################################
## MISCELLANEOUS TARGETS
###########################################################################

info : 
	@cmd /C "@echo ### PRODUCT = $(PRODUCT)"
	@cmd /C "@echo ### PRODUCT_TYPE = $(PRODUCT_TYPE)"
	@cmd /C "@echo ### BUILD_TYPE = $(BUILD_TYPE)"
	@cmd /C "@echo ### INCLUDES = $(INCLUDES)"
	@cmd /C "@echo ### DEFINES = $(DEFINES)"
	@cmd /C "@echo ### ALL_SRCS = $(ALL_SRCS)"
	@cmd /C "@echo ### ALL_OBJS = $(ALL_OBJS)"
	@cmd /C "@echo ### LIBS = $(LIBS)"
	@cmd /C "@echo ### MODELREF_LIBS = $(MODELREF_LIBS)"
	@cmd /C "@echo ### SYSTEM_LIBS = $(SYSTEM_LIBS)"
	@cmd /C "@echo ### TOOLCHAIN_LIBS = $(TOOLCHAIN_LIBS)"
	@cmd /C "@echo ### CFLAGS = $(CFLAGS)"
	@cmd /C "@echo ### LDFLAGS = $(LDFLAGS)"
	@cmd /C "@echo ### SHAREDLIB_LDFLAGS = $(SHAREDLIB_LDFLAGS)"
	@cmd /C "@echo ### CPPFLAGS = $(CPPFLAGS)"
	@cmd /C "@echo ### CPP_LDFLAGS = $(CPP_LDFLAGS)"
	@cmd /C "@echo ### CPP_SHAREDLIB_LDFLAGS = $(CPP_SHAREDLIB_LDFLAGS)"
	@cmd /C "@echo ### ARFLAGS = $(ARFLAGS)"
	@cmd /C "@echo ### MEX_CFLAGS = $(MEX_CFLAGS)"
	@cmd /C "@echo ### MEX_CPPFLAGS = $(MEX_CPPFLAGS)"
	@cmd /C "@echo ### MEX_LDFLAGS = $(MEX_LDFLAGS)"
	@cmd /C "@echo ### MEX_CPPLDFLAGS = $(MEX_CPPLDFLAGS)"
	@cmd /C "@echo ### DOWNLOAD_FLAGS = $(DOWNLOAD_FLAGS)"
	@cmd /C "@echo ### EXECUTE_FLAGS = $(EXECUTE_FLAGS)"
	@cmd /C "@echo ### MAKE_FLAGS = $(MAKE_FLAGS)"


clean : 
	$(ECHO) "### Deleting all derived files..."
	@if exist $(PRODUCT) $(RM) $(PRODUCT)
	$(RM) $(ALL_OBJS)
	$(ECHO) "### Deleted all derived files."



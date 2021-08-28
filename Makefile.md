# The makefile

```bash
#/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#/*                                                                           */
#/*                           David Alonso, 2021 (c)                          */
#/*                                                                           */
#/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#
# Note: If rather than using the recursive make at the project root directory, 
# you compile directly only from here, compilation may fail when calling make. 
# You require to export first these two environment variables:
#
# . ~$ export PROJECT_DIR=${HOME}/PROJECT_AB-COVID19_MODEL/
# . ~$ export CPGPLOT=${HOME}/CPGPLOT/
#
# Alternatively, you can also define these environmental variables here in
# the make file. But, if you do it, then the recursive makefile to generate
# several executable files at the root directory will fail. 
# 
CPGPLOT=${HOME}/CPGPLOT/
PROJECT_DIR=${HOME}/PROJECT_STOCHASTIC_DIFFUSION/
INCLUDE_DIR=${HOME}/PROJECT_STOCHASTIC_DIFFUSION/Include/
TIME_TREND_DIR=${PROJECT_DIR}Definition_Time_Trend_Dependence/
IO_DIR=${PROJECT_DIR}Library/IO_Library/
OPT_DIR= ${PROJECT_DIR}Library/Optimization_Library/
ERROR_DIR=${PROJECT_DIR}Definition_Error_Model/
FIXED_POINTS_DIR=${PROJECT_DIR}Definition_Fixed_Points/
WKD=${PROJECT_DIR}MODEL_CALCULATIONS/TEMPORAL_EVOLUTION_STOCHASTIC/#
DET_DIR=${PROJECT_DIR}MODEL_CALCULATIONS/TEMPORAL_EVOLUTION_DETERMINISTIC/#
C_NR=${PROJECT_DIR}Library/C_NumRecip/#############
GSL_DA=${PROJECT_DIR}Library/GSL_RANDOM/##########
HEAD.H =${PROJECT_DIR}Include/MODEL.h##############
# Mac users, please add this directore to the list 
# of library paths:
# MAC_OPT_DIR=/opt/local/include/
INCLUDE_DIR=${PROJECT_DIR}Include/#################
# Directories where libraries are located 
# the linker will look for at the final linking step, 
# after all object files, *.o, are successfully compiled,
# to create the exectuable code file 
EXTRA_LIBRARY_PATH+=-L${CPGPLOT}###################
EXTRA_LIBRARY_PATH+=-L${CPGPLOT}library/###########
EXTRA_LIBRARY_PATH+=-L${CPGPLOT}library_basic_UTL/#
EXTRA_LIBRARY_PATH+=-L${C_NR}######################
EXTRA_LIBRARY_PATH+=-L${GSL_DA}####################
EXTRA_LIBRARY_PATH+=-L${IO_DIR}
EXTRA_LIBRARY_PATH+=-L${OPT_DIR}
EXTRA_LIBRARY_PATH+=-L${ERROR_DIR}
# Directories where headers files are located:
# (required at the precompilation step, when building 
# the files to compile and create the *.o objects with 
# the suitable header files)
# Mac user, please add:
# EXTRA_INCLUDE_PATH =-I${MAC_OPT_DIR}###############
# Linux users, simply: 
EXTRA_INCLUDE_PATH+=-I${INCLUDE_DIR}###############
EXTRA_INCLUDE_PATH+=-I${PROJECT_DIR}###############
EXTRA_INCLUDE_PATH+=-I${CPGPLOT}###################
EXTRA_INCLUDE_PATH+=-I${CPGPLOT}library/###########
EXTRA_INCLUDE_PATH+=-I${CPGPLOT}library_basic_UTL/#
EXTRA_INCLUDE_PATH+=-I${C_NR}######################
EXTRA_INCLUDE_PATH+=-I${GSL_DA}####################
EXTRA_INCLUDE_PATH+=-I${IO_DIR}
EXTRA_INCLUDE_PATH+=-I${OPT_DIR}
EXTRA_INCLUDE_PATH+=-I${ERROR_DIR}
EXTRA_INCLUDE_PATH+=-I${FIXED_POINTS_DIR}

```
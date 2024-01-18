The main objective of these Wiki pages is to give a humble overview of how my code is structured. The main goal of this project is to address a common [problem](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/wiki/The-introduction-to-the-problem) in science. 

Here I will start with a description of the general structure of a typical main file. This will pave the way to introduce structures and functions in detail about the rest of the code.   

Example of embedded equations (work in progress: translate all the mathematical equations in this wiki into LaTeX using embeded equations!!!):

$$\left( \sum_{k=1}^n a_k b_k \right)^2 \leq \left( \sum_{k=1}^n a_k^2 \right) \left( \sum_{k=1}^n b_k^2 \right)$$

![\Large x=\frac{-b\pm\sqrt{b^2-4ac}}{2a}](https://latex.codecogs.com/svg.latex?\Large&space;x=\frac{-b\pm\sqrt{b^2-4ac}}{2a}) 

# Main code example (main.c)

The main code example can be found [here](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/MODEL_CALCULATIONS/TEMPORAL_EVOLUTION/main.c). Most main files are an only slight variation of this. I will copy-paste lines of code and explain them line per line from the beginning of the `main.c` file up to the end. Some hyperlinks will give more details on every aspect of the code. 

```c
#include <Include/MODEL.h>
#include "global.h"
gsl_rng * r;
```
The first three lines are explained in order:
* MODEL.h is the super header file of the project.  It contains the definitions of all project structures and `#define` variables. 
* global.h defines global variables, this is, all model parameters able to be entered through command-line arguments. 
* `gsl_rng * r` is a pointer to a GSL native structure (of `gsl_rng` type) used in the generation of random numbers.  

There are usually comments (/* */) after (or sometimes before) these three code lines. These comments are used to give a short explanation of what a particular main program is meant for, how to compile and link the code and generate the executable program through a make call (the corresponding makefile is the same directory where them main lies), and, also, examples of execution calls. After all that, you will invariably find the definition of a C main function in the standard way (when command line arguments are required):

```c
int main(int argc, char **argv)
{
  int i;
  Parameter_Table Table;
  Time_Control Time;
  Time_Dependence_Control Time_Dependence;
  P_ARG = &Table;

#include "default.c"

  /* Command line arguments */
  if(argc>1) ArgumentControl(argc,argv);
```
Most main functions rely on:

* Table, a structure of Parameter_Table type. 
* Time, a structure of Time_Control type. 
* Time_Dependence, a structure of Time_Dependence_Control type. 

The definition of these structures is given in the super-super-header file, MODEL.h. I have labeled it "super-super-header" because MODEL.h controls a whole bunch of project compilation/build parameters and, and includes in turn other header files, which in turn include other files. In particular, for example, MODEL.h includes MODEL_Parameter_Table_STRUCT_DEF.h, where the definition of this new `Parameter_Table` type is given as a C typical structure. `P_ARG` is defined in the file global.h, and collects the pointer to the variable `Table` of type `Parameter_Table`. This pointer is then a global variable, which here will be only used by the `ArgumentControl(...)` function, but would be accessible by any function throughout the code.  

After all that, it comes the inclusion of file (default.c), which assigns the default values for the variables of command-line parameters. Those parameters not assigned at the command line will be left with these default values. 

Then, there is the conditional call to the function that reads parameters from the command line (`ArgumentControl(argc,argv)`), which is done, of course, only in case there are parameters to read. When the main code reads the string of command line parameters, this function assigns the values to the correct model parameters. In addition, a similar function (`argumentControl_fprintf(argc,argv)`), if called,  saves the current command-line string you used to run the program for your records. 

Except in some rare cases, I use the prescription of one main file (`main.c`) per working sub-directory. A working sub-directory will contain files to be compiled, linked, and executed. In any such sub-directory where there is the main file, there will be always the following accompanying files: 

- makefile
- main.c
- global.h
- extern.h
- argumentControl.c  (sometimes also argumentControl_fprintf.c)
- default.c
- report.c

Some additional files may be also present, containing functions that are directly called in the main code (in main.c), but are too long to be defined in the same main.c file, such as, for instance, MODEL.c. Of course, when you list all the files from a directory, apart from the files listed above, you usually see the executable file (or files), some output files (`"*.dat", "*.txt", "*.tex", "*.png", and "*.pdf"`), and sometimes object files (`"*.o"`). All object files are irrelevant, and, once the executable file has been built, can be deleted by typing:

```console
dalonso@vankampen92:~$ make clean
```

The reason for more than one executable file within the same directory is that the same code can be compiled in different ways by extensively using conditional compilation. This allows different models from a common family to be built, and requires defining environment variables, which specify which model and how a particular model should be compiled and built. All of them are defined in the [makefile](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/wiki/Makefile) file.  

As mentioned, apart from `P_ARG`, there are other global variables defined in global.h, which may be used by any function, but, for a better organization of the code, I restrain myself from abusing this possibility. As we will see, global variables will be only used by functions called at the beginning of code execution in the `main.c` file, intended to set up every single execution, as you see in the following code lines: 

```c
#include <include.Output_Variables.default.aux.c>
  P_A_R_A_M_E_T_E_R___T_A_B_L_E___A_L_L_O_C( &Table );
  P_A_R_A_M_E_T_E_R___T_A_B_L_E___U_P_L_O_A_D( &Table, Index_Output_Variables );
  printf(" Parameter_Table structure has been correctly allocated and initiated\n");
```    
The objective of these lines of code is to set up the whole code execution. In particular, global variables, which values have been assigned through a default call (see `#include "default.c"`) or through the command line (see [`argumentControl.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/MODEL_CALCULATIONS/TEMPORAL_EVOLUTION/argumentControl.c)), will be uploaded to `Table`, the main structure controlling code execution. If you look at the file [`include.Output_Variables.default.aux.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Include/include.Output_Variables.default.aux.c), you will see there that certain definitions that are made depend on some variables whose value may have been changed by the command line call. Execution calls can be quite complex, for instance: 

```console
dalonso@vankampen92:~$  ./DIFFUSION -y0 0 -y2 1 -HS 1 -HM 100 -HX 10 -HY 10 -Hu 0.1 -n 2 -v0 0 -v1 60 -G0 1 -G1 2 -tn 50 -t0 0.0 -t1 50.0 -t4 0 -tR 10 -xn 0 -xN 1000 -HN 1000 -G2 1 -G3 0.0 -G4 50.0 -G5 1 -G6 0.0 -G7 6000.0
```
All these are all input arguments corresponding to variables that are defined through [`global.h`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/MODEL_CALCULATIONS/TEMPORAL_EVOLUTION/global.h) and read through the [`ArgumentControl()`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/MODEL_CALCULATIONS/TEMPORAL_EVOLUTION/argumentControl.c) function. All over you will find a lot of `#include [FILE]` code lines. Files to include are either headers, included at the beginning of the file, or auxiliary files which are included, often in a hierarchical way, within the code itself. They make definitions and assignations required over and over again. Therefore, they are maintained in only one directory, usually the [`./Include`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Include) directory, and parsed in the different places over the code of a variety of functions at compilation time. Any on my project has usually the following directory structure, which you can check with the command:  

```console
dalonso@vankampen92:~$  tree 
```
Identify, please, at least the following important directories:
- [`./Include`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Include)
- [`./Library`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Library)
- [`./Assign_Model_Variables`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Assign_Model_Variables)
- [`./MODEL_CALCULATIONS`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/MODEL_CALCULATIONS)
- and several directories starting with [`./Definition_*`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master)

Importantly, any included file starting with `include.*` will be found in the `./Include` sub-directory. These files do not include full independent functions, but only lines of code that are parsed at several points of the code. Most required libraries are compiled and built in different sub-directories of the `./Library` directory. Model variables change from model to model, so definitions and assignations are specifically made in the `./Assing_Model_Variables` sub-directories for the different models considered. Finally, the execution of code to make different calculations, and make specific runs and simulations are made in the `./MODEL_CALCULATIONS` sub-directories. 

After Table allocation and initialization, you find the following:

```c
/* B E G I N : Reserving memmory for Parameter Space */
#include <include.Parameter_Space.default.aux.c>
  if( No_of_PARAMETERS == Table.TOTAL_No_of_MODEL_PARAMETERS ) {
    /* Full parameter space is in place. See also Model_Variables_Code.c */
    for(i=0; i<Table.TOTAL_No_of_MODEL_PARAMETERS; i++) Index[i] = Table.Index[i];
    No_of_PARAMETERS = Table.TOTAL_No_of_MODEL_PARAMETERS;
  }
  Parameter_Space * Space = (Parameter_Space *)calloc(1, sizeof(Parameter_Space));
  Parameter_Space_Alloc( Space, No_of_PARAMETERS, d);
  Parameter_Space_Initialization( Space, No_of_PARAMETERS, TOLERANCE, MAX_No_of_ITERATIONS,
    d, Index, Ranges, Acc);
  Table.S = Space;
  printf(" Parameter_Space structure has been correctly allocated and initiated\n");
/*     E N D : ------------------------------------- */
```    
Here the program reserves memory for another important structure, `Space` of type `Parameter_Space` and sets it up. The `if` statement you find controls whether the program will reserve memory for the full model parameter space or not. In the latter case, the program will only reserve memory for a parameter subspace defined by the array `Index`.  Notice that `d`, `Index`, `Ranges`, and `Acc` are global arrays, containing global variables values assigned through either default files or input arguments. They are defined in [include.Parameter_Space.global.h](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Include/include.Parameter_Space.global.h) and allocated in [include.Parameter_Space.default.aux.c](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Include/include.Parameter_Space.default.aux.c) according to certain values that may have been changed by the command line call. In particular, the integer variable `No_of_PARAMETERS`, which may be changed through the command line argument (for instance, `-sP 4`), defines the dimension of parameter subspace. Let me pay attention to the line of code: 
```c 
Table.S = Space;
```
This line emphasizes that `Table`, the structure of the `Parameter_Table` type, is an umbrella for the rest of the data structures. Table defines a series of pointers to several structures (see [MODEL_Parameter_Table_STRUCT_DEF.h](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Include/MODEL_Parameter_Table_STRUCT_DEF.h)). See an extract of this file below:
```c
  /* * * Time_Control amd Time Dependence Control * * * */
  Trend_Control * Tr;
  Time_Control * T;
  Time_Dependence_Control * TDC;
  /* * * Parameter_Model * * * */
  #include "include.Parameter_Model.global.h"
  Parameter_Model * P;
  #include "include.Initial_Conditions.global.h"
  Parameter_Space * IC_Space;
  #include "include.Error_Control.global.h"
  Parameter_Space * E_Space; 
  /* * * Parameter_Space * * * */
  Parameter_Space * S;
#if defined CPGPLOT_REPRESENTATION
  #include <include.CPG.global.h>
  Parameter_CPGPLOT * CPG;
  Parameter_CPGPLOT * CPG_STO;
#endif
  Community ** Patch_System;                      /* Stochastic Dynamics */
  /* * * * * * * * * */
```
As you see, `Table` defines members pointing to the following important structures: 

- `* Tr`, a pointer to a structure of `Trend_Control` type
- `* T`, a pointer to a structure of `Time_Control` type
- `* TDC`, a pointer to a structure of `Time_Dependence_Control` type
- `* P`, a pointer to a structure of `Parameter_Model` type
- `* IC_Space`, a pointer to a structure of `Parameter_Space` type
- `* E_Space`, a pointer to a structure of `Parameter_Space` type
- `* S`, a pointer to a structure of `Parameter_Space` type
- `* CPG`, a pointer to a structure of `Parameter_CPGPLOT` type
- `* CPG_STO`, a pointer to a structure of `Parameter_CPGPLOT` type
- `* Patch_System`, a pointer to a structure of the `Community` type

All these structures are defined in the [`./Include`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Include) directory. See files of the form `MODEL_[Name_of_Structure_Type]_STRUCT_DEF.h`. Notice the conditional inclusion of pointers to CPGPLOT representation-related structures (`CPG` and `CPG_STO`). Variables shared by `Table` structures and each of these structures are defined through the corresponding `#include <include.*.global.h>` code lines. These lines will be also parsed (through `#include <include.*.global.h>`) in the very definition of each of the structures. Understanding how the structure `Table` is allocated and initialized at the beginning of any run, and how the command line can control this, along with all the structures we listed above, which Table points to, is extremely important. A detailed description of the structure `Parameter_Table` is found [here](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/wiki/Parameter-Table-Structure). All over my code, a pointer to `Table` will be the generic way to exchange information between functions. 

Next in the [main code](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/MODEL_CALCULATIONS/TEMPORAL_EVOLUTION/main.c) you will find:
```c
#include <gsl_random_number_Setup.c>
  #if defined VERBOSE
  /* BEGIN: Checking Random Number Generator Setup */
  for(i=0; i<10; i++){
    printf( "f(%d)=%g, ", i, gsl_rng_uniform(r) );
    printf( "f_GAUS(%d)=%g\n", i, gsl_ran_gaussian(r, 1.0) );
  }
  printf("\n"); Press_Key();
  /*   END: Checking Random Number Generator Setup */
  #endif
```
This parses a file ([gsl_random_number_Setup.c](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/blob/master/Library/GSL_RANDOM/gsl_random_number_Setup.c)) that is not a function itself, but it is maintained in a different [directory](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/blob/master/Library/GSL_RANDOM). This is intended to set up a GSL-based random generator. You also see conditional compilation here. If `VERBOSE` is defined, then extra information is printed out. This variable of the environment is defined in the [makefile](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/blob/master/MODEL_CALCULATIONS/TEMPORAL_EVOLUTION/makefile). See line:
```sh 
V=VERBOSE ###################################### Possibilities: 'VERBOSE' / 'NON_VERBOSE'
```
VERBOSE is then a variable of environment that will be passed as an option `-D${D}` to the compiler `GCC` at the compilation step. Several environment variables of this kind are defined in the makefile to control conditional compilation in this manner. 

Reading on the [main code](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/MODEL_CALCULATIONS/TEMPORAL_EVOLUTION/main.c), you will find a block of code devoted to setup and initialize the time control structure:
```c
if (TYPE_of_TIME_DEPENDENCE == 0) {
    printf(" Time_Control structure will be allocated: \n");
    printf(" %d output variables of length %d points will be allocated\n",
	   SUB_OUTPUT_VARIABLES, I_Time);
    T_I_M_E___C_O_N_T_R_O_L___A_L_L_O_C( &Time, &Table, I_Time);
    T_I_M_E___C_O_N_T_R_O_L___U_P_L_O_A_D( &Time, &Table, I_Time);
    printf(" Time_Control structure has been correctly allocated and set up\n");
  }
  else {
    #include <include.Time_Dependence_Control.default.aux.c>
    printf(" Time_Dependence_Control and Time_Control structures will be allocated: \n");
    printf(" %d output variables of length %d points will be allocated\n",
    SUB_OUTPUT_VARIABLES, I_Time);
    Time_Dependence_Control_Alloc(&Time, &Time_Dependence, &Table,
				  I_Time, TIME_DEPENDENT_PARAMETERS, No_of_COVARIATES);

    int No_of_EMPIRICAL_TIMES = I_Time;
    // Number of columns in the data files of time-dependent parameters
    Time_Dependence_Control_Upload(&Time, &Time_Dependence, &Table,
				   I_Time, No_of_EMPIRICAL_TIMES,
				   TIME_DEPENDENT_PARAMETERS, TYPE_of_TIME_DEPENDENCE,
				   TYPE_0_PARAMETERS, TYPE_1_PARAMETERS, TYPE_2_PARAMETERS,
				   No_of_COVARIATES,
				   dependent_parameter, forcing_pattern,
				   "File_of_Covariates.dat", Name_of_FILE[0] );
    printf(" Both Time_Control and Time_Dependence_Control structures have been\n");
    printf(" correctly allocated and set up\n");
  }
```
Here you see that only the `Time` structure (of type [Time_Control](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/blob/master/Include/MODEL_Time_Control_STRUCT_DEF.h)) is required if there are no time-dependent parameters. Otherwise, both `Time` and `Time_Dependence` (of type [Time_Dependence_Control](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/blob/master/Include/MODEL_Time_Dependence_Control_STRUCT_DEF.h)) should be allocated and initialized. These structures are allocated according the several input arguments. These arguments control if there is and the type of parameter time dependence, and determine how every model calculation is conducted. How this is achieved requires to carefully understand these [time structures](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/wiki/Time-Dependence-Control) and their associated input arguments (see [include.Time_Control.global.h](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/blob/master/Include/include.Time_Control.global.h)) and [include.Time_Dependence_Control.global.h](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/blob/master/Include/include.Time_Dependence_Control.global.h)). 

The next block is concerned with setting up the graphical output. This is based on [CPGPLOT](https://github.com/vankampen92/CPGPLOT).

```c
#if defined CPGPLOT_REPRESENTATION
  Table.CPG = A_C_T_I_V_A_T_E___C_P_G_P_L_O_T ( SUB_OUTPUT_VARIABLES, I_Time, 0, CPG_DRIVER_NAME);
  Table.CPG_STO = A_C_T_I_V_A_T_E___2nd___C_P_G_P_L_O_T (0,
							 SUB_OUTPUT_VARIABLES, I_Time,
							 0, CPG_DRIVER_NAME);
  printf(" Two Parameterh_CPGPLOT plotting structures have been correctly allocated and initiated\n");
  printf(" These will open two windows (or two ploting devices of the same kind)\n");
  printf(" Table.CPG will store deterministic dynamic variables to plot\n");
  printf(" Table.CPG_STO will store stochastic dynamic variables to plot\n");
  printf(" As a consquence, deterministic and stochastic dynamics can be plotted\n");
  printf(" on the same device to compare (as it is done here, indicated by the first\n");
  printf(" input argument (0) of the A_Ch_T_I_V_A_T_E___2nd___C_P_G_P_L_O_T function).\n");
  printf(" Alternatively, two different devices (two different pdf files, for instance)\n");
  printf(" can be used, if required (1).\n");
#endif
```
Again this is controlled by conditional compilation through the variable of environment `CPGPLOT_REPRESENTATION`. The generation of code that only calculates and saves results in files (without graphic output) is possible as long as `CPGPLOT_REPRESENTATION` is not defined. 

So far we have prepared the code to do the job by allocating and initializing the `Table` structure and all the relevant structures `Table` points to. Now comes the real job. In this case, the core and the aim of the main function we have discussed so far is to calculate the temporal evolution of a model both deterministically (by numerical integration) and stochastically (by using the Gillespie algorithm): 
```c
  /* Deterministic Time Dynamics                                       */
  M_O_D_E_L( &Table );
#ifndef DIFFUSION_1R1C_2D
#ifndef DIFFUSION_DRAG
#ifndef DIFFUSION_VRG
  /* Stochastic Time Dynamics: A number of stochastic realizations     */
  Parameter_Values_into_Parameter_Table(&Table);
  M_O_D_E_L___S_T_O( &Table );
#endif
#endif
#endif
```  
Different models are defined in this [directory](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/). A summary can be found [here](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/wiki/Definition-of-ODE-Models). Here the code calls the functions `M_O_D_E_L( &Table )` and `M_O_D_E_L___S_T_O( &Table )`, which are the ones doing the real job. They are defined in [MODEL.c](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/blob/master/MODEL_CALCULATIONS/TEMPORAL_EVOLUTION/MODEL.c) and [MODEL_STO.c](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/blob/master/MODEL_CALCULATIONS/TEMPORAL_EVOLUTION/MODEL_STO.c) files, respectively. As commented before, these functions only take as an input argument a pointer to `Table`. Some models (such as `DIFFUSION_1R1C_2D`, `DIFFUSION_DRAG`, and `DIFFUSION_VRG`) do not have a stochastic counter-part implemented yet. This is the reason for the conditional compilation commands you see. The definition of these environment variables is done in the [makefile](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/wiki/Makefile) file. There you will find the line, such as:
```sh 
MODEL=DIFFUSION_1R1C ######################################
```
In this case, `DIFFUSION_1R1C` is a variable of environment that will be passed as a defined option `-D${MODEL}` to the compiler `GCC` at the compilation step. Notice that when invoking the make file you can always change these definitions without explicitly modifying the makefile since it is the definition given at the command line the one that will prevail:
```console
dalonso@vankampen92:~$  make MODEL=DIFFUSION V=NON_VERBOSE 
```
As you see, the rest of the code saves a table of parameters in a LaTeX format and de-allocates all memory in order just before the end of the program `print("\nEnd of progam\n")` and `return (0)` statements: 
```c
  /* BEGIN : -------------------------------------------------------------------------
   */
  char boundary_File[80];
  sprintf(boundary_File, "boundary_Model_Parameter.c");
  write_Parameter_Table___RANGES___VALUES___LATEX ( "Latex_Parameter_Table.tex",
                                                    boundary_File,
                                                    &Table,
                                                    Space->P_MAX->data,
                                                    Space->P_min->data, Space->No_of_PARAMETERS);
  /*  END : ------------------------------------------------------------------------*/
  /* BEGIN : Freeing All Memmory * * * * * * * * * * * * * * */
#if defined CPGPLOT_REPRESENTATION
  P_A_R_A_M_E_T_E_R___C_P_G_P_L_O_T___F_R_E_E( Table.CPG, SUB_OUTPUT_VARIABLES );
  P_A_R_A_M_E_T_E_R___C_P_G_P_L_O_T___F_R_E_E( Table.CPG_STO, SUB_OUTPUT_VARIABLES );
  cpgclos();
#endif
  #include <include.Parameter_Space.default.free.c>
  Parameter_Space_Free(Space, No_of_PARAMETERS); free( Space );
  #include <include.Initial_Conditions.default.free.c>
  #include <include.Output_Variables.default.free.c>
  #include <include.Time_Dependence_Control.default.free.c>
  if (TYPE_of_TIME_DEPENDENCE == 0) T_I_M_E___C_O_N_T_R_O_L___F_R_E_E( &Time, &Table );
  else                        Time_Dependence_Control_Free( &Time_Dependence, &Table );
  P_A_R_A_M_E_T_E_R___T_A_B_L_E___F_R_E_E( &Table );
  /*  END : Freeing  All Memmory * * * * * * * * * * * * * * */

  printf("\nEnd of progam\n");
  return (0);
```
# Code compilation example

# Code execution example


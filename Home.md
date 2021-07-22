# Main code example (main.c)

```
#include <Include/MODEL.h>

#include "global.h"

gsl_rng * r;
```
The first three lines are explained in order:
* MODEL.h is super header file of the project.  It contains the definitions of all project structures and `# define` variables. 
* global.h defines global variables, this is, all model parameters able to be command line arguments. 
* `gsl_rng * r` is a pointer to a GSL native structure used in the generation of random numbers.  

There are usually comments (/* */) after these three lines.  Then, you will invariably find: 

```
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

The definition of these structures is given in the super-super-header file, MODEL.h. 
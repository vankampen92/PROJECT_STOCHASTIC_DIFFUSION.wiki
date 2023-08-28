# ODE systems

This is just to summarize the different models that I have coded so far. For simplicity, I only show the part of the code where the ODE system itself is written. Other files are needed to numerically integrate the system. Two types of source files are compiled and linked to build the executable file conducting the actual numerical integration of a system: (1) genetic files, which are stored in this [directory](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/), and (2) model-specific files, which are stored in model-specific directories, such as, for instance, [directory](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/MODEL_CALCULATIONS/Definition_Numerical_Integration/DIFFUSION_HII_2D). In order to build the code to conduct numerical integrations, please go to this [directory](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/MODEL_CALCULATIONS/TEMPORAL_EVOLUTION), and then use the make utility to compile and link the code, and generate the executable file. Please, remember to define the environment variable `MODEL` accordingly for each particular model (see `MODEL=[TYPE_of_MODEL]` parenthetically below). For each and every model, the ODE systems are coded in separated files (`ODE_sys_DIFFUSION_[MODEL].c`) in this [directory](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/). As you will see here, every model is defined as a reaction-diffusion model, where, in a first loop, the `REACTION` subsystem is calculated, and then, in a 2nd loop, the `DIFFUSION` component is added.  

### No reaction, only diffusion 
(MODEL=DIFFUSION)

File: [`ODE_sys_DIFFUSION.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION.c). Only the relevant lines representing the ODE system are shown:
 
```c 
  n= 0; 
  for (j=0; j<Table->No_of_CELLS; j++) 
    for(i=0; i<Sp; i++)
      dydt[n++] = 0.0;
  
  n= 0; 
  for (j=0; j<Table->No_of_CELLS; j++) { 
    for(i=0; i<Sp; i++) { 
      dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, 0, j) * y[n];;
      n++;
    }
  }
```

The system represents S (`Sp`) species that can diffuse (or jump) between N different local patches (`Table->No_of_CELLS`). A matrix represents migration connections between patches. The corresponding dynamic system is made up by sets of S equations, one set for each of the local populations or cells in the system, from j=1 to N. 

### Immigration, birth and death,  and diffusion 
(MODEL=DIFFUSION_IBD)

File: [`ODE_sys_DIFFUSION_IBD.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_IBD.c). Only the relevant lines representing the ODE system are shown:
 
```c 
  n= 0; 
  for (j=0; j<Table->No_of_CELLS; j++) { 
    for(i=0; i<Sp; i++) {
      dydt[n] = Table->Lambda + Table->Beta*y[n] - Table->Delta*y[n]; 
      n++
    }
  }

  n= 0; 
  for (j=0; j<Table->No_of_CELLS; j++) { 
    for(i=0; i<Sp; i++) { 
      dydt[n] += In_Mu(Table, i, 0, j, y) - Out_Mu_Per_Capita(Table, 0, j) * y[n];;
      n++;
    }
  }
```

### Immigration, and death of multiples species, and diffusion 
(MODEL=DIFFUSION_S_RESOURCES)

File: [`ODE_sys_DIFFUSION_S_RESOURCES.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_S_RESOURCES.c). Only the relevant lines representing the ODE system are shown:
 
```c 
  n= 0; 
  for (j=0; j<Table->No_of_CELLS; j++) 
    for(i=0; i<Sp; i++) {
      n = j*Sp + i; 
      dydt[n] = Table->Lambda_R[i] - Table->Delta_R[i] * y[n];
      n++;
    }
       
  n= 0; 
  for (j=0; j<Table->No_of_CELLS; j++) { 
    for(i=0; i<Sp; i++) { 
      dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
      n++;
    }
  }
```

## Consumer-resource models with diffusion
### 4D resource and consumer dynamics with formation of handling consumers and interacting complexes between consumers 
(MODEL=DIFFUSION_1R1C)

The model File: [`ODE_sys_DIFFUSION_1R1C.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_1R1C.c). This is system corresponds to our interpretation of Beddington-DeAngelis consumer-resource model with formation of complexes or triplets, as it was published in the Entropy paper. Only the relevant lines representing the ODE system are shown:

```c 
  K_R = (double)Table->K_R; 

  for (j=0; j<Table->No_of_CELLS; j++) {
    R   = j*Table->LOCAL_STATE_VARIABLES + Table->R;
    A   = j*Table->LOCAL_STATE_VARIABLES + Table->A;
    RA  = j*Table->LOCAL_STATE_VARIABLES + Table->RA;
    ARA = j*Table->LOCAL_STATE_VARIABLES + Table->ARA;

    dydt[R] = Table->Lambda_R_0 *(K_R-y[R]) +Table->Beta_R *(K_R-y[R])/K_R *y[R] -Table->Delta_R_0 *y[R] -Table->Alpha_C_0 *y[R]/K_R *y[A];
    
    dydt[A] = Table->Lambda_C_0 -Table->Delta_C_0 *y[A] +2.0*Table->Nu_C_0 *y[RA] -Table->Alpha_C_0 *y[R]/K_R *y[A] -Table->Chi_C_0 *y[RA]/K_R *y[A] + Table->Eta_C_0 *y[ARA];

    dydt[RA] = Table->Alpha_C_0 *y[R]/K_R *y[A] -Table->Nu_C_0*y[RA] -Table->Chi_C_0 *y[RA]/K_R *y[A] +Table->Eta_C_0 *y[ARA];

    dydt[ARA] = Table->Chi_C_0 *y[RA]/K_R *y[A] -Table->Eta_C_0 *y[ARA]; 
  }

  if( Table->No_of_CELLS > 1) {   
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
	dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
	n++;
      }
    }
  }
```

### 3D resource-consumer dynamics with formation of handling consumers  
(MODEL=DIFFUSION_MR)

The model File: [`ODE_sys_DIFFUSION_MR.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_MR.c). This is system corresponds to the interpretation of the MacArthur-Rosenzweig consumer-resource model, the one published in the Entropy paper. Only the relevant lines representing the ODE system are shown:
 
```c 
  K_R = (double)Table->K_R; 

  for (j=0; j<Table->No_of_CELLS; j++) {
    R   = j*Table->LOCAL_STATE_VARIABLES + Table->R;
    A   = j*Table->LOCAL_STATE_VARIABLES + Table->A;
    RA  = j*Table->LOCAL_STATE_VARIABLES + Table->RA;

    dydt[R] = Table->Lambda_R_0 *(K_R-y[R]) +Table->Beta_R *(K_R-y[R])/K_R *y[R] -Table->Delta_R_0 *y[R] -Table->Alpha_C_0 *y[R]/K_R *y[A];
    
    dydt[A] = Table->Lambda_C_0 -Table->Delta_C_0 *y[A] +2.0*Table->Nu_C_0 *y[RA] -Table->Alpha_C_0 *y[R]/K_R *y[A] ;

    dydt[RA] = Table->Alpha_C_0 *y[R]/K_R *y[A] -Table->Nu_C_0*y[RA] ;
  }

  if( Table->No_of_CELLS > 1) {   
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
	dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
	n++;
      }
    }
  }
```

### 2D resource-consumer dynamics with formation of handling consumers (MacArthur-Rosenzweig model)
(MODEL=DIFFUSION_1R1C_2D)

The model File: [`ODE_sys_DIFFUSION_1R1C_2D.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_1R1C_2D.c). This is system corresponds to the MacArthur-Rosenzweig consumer-resource model as it was conceived by the authors back in the seventies. Only the relevant lines representing the ODE system are shown:
 
```c 
  K_R = (double)Table->K_R; 

  for (j=0; j<Table->No_of_CELLS; j++) {
    R   = j*Table->LOCAL_STATE_VARIABLES + Table->R;
    A   = j*Table->LOCAL_STATE_VARIABLES + Table->A;

    dydt[R] = Table->Lambda_R_0 *(K_R-y[R]) +Table->Beta_R *(K_R-y[R])/K_R *y[R] -Table->Delta_R_0 *y[R] - Table->Alpha_C_0 * y[R]/(K_R + Table->Alpha_C_0/Table->Nu_C_0 * y[R]) * y[A];

    /* Theta_C should be regarded as "Energy Loss for Maintenace", this is, the fraction of 
       consumed resources that are not transformed in new consumers */
    dydt[A] = (1.0-Table->Theta_C)*Table->Alpha_C_0 * y[R]/(K_R  +Table->Alpha_C_0/Table->Nu_C_0 * y[R]) * y[A] - Table->Delta_C_0 * y[A] ;
  }

  if(Table->No_of_CELLS > 1) { 
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
	dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
	n++;
      }
    }
  }
```

### 4D resource-consumer dynamics with formation of handling consumers (MacArthur-Rosenzweig model)
(MODEL=DIFFUSION_1R1C_2D_STO_4D)

The model File: [`ODE_sys_DIFFUSION_1R1C_2D_STO_4D.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_1R1C_2D_STO_4D.c). This is system corresponds to the typical MacArthur-Rosenzweig consumer-resource model as it was conceived by the authors back in the seventies, but with the addition of two dummy dimensions to make it dimensional-compatible with stochastic simulations of the full 4D DIFFUSION_1R1C model. In that way, the same code can handle the the deterministic MacArthur-Rosenzweig classic 2D model and the stochastic simulations for the full 4D DIFFUSION_1R1C model. Only the relevant lines representing the ODE system are shown:

```c
  K_R = (double)Table->K_R;
    
  for (j=0; j<Table->No_of_CELLS; j++) {
    R   = j*Table->LOCAL_STATE_VARIABLES + Table->R;
    A   = j*Table->LOCAL_STATE_VARIABLES + Table->A;
    RA  = j*Table->LOCAL_STATE_VARIABLES + Table->RA;
    ARA = j*Table->LOCAL_STATE_VARIABLES + Table->ARA;

    dydt[R] = Table->Lambda_R_0 *(K_R-y[R]) +Table->Beta_R *(K_R-y[R])/K_R *y[R] -Table->Delta_R_0 *y[R] - Table->Alpha_C_0 * y[R]/(K_R + Table->Alpha_C_0/Table->Nu_C_0 * y[R]) * y[A];

    /* Theta_C should be regarded as "Energy Loss for Maintenace", this is, the fraction of 
       consumed resources that are not transformed in new consumers */
    dydt[A] = (1.0-Table->Theta_C)*Table->Alpha_C_0 * y[R]/(K_R  +Table->Alpha_C_0/Table->Nu_C_0 * y[R]) * y[A] - Table->Delta_C_0 * y[A] ;

    dydt[RA] = 0.0;

    dydt[ARA] = 0.0; 
  }

  if(Table->No_of_CELLS > 1) { 
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
	dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
	n++;
      }
    }
  }
```

### Resource-consumer dynamics with energy structure in the consumer population
(MODEL=DIFFUSION_1RnC_E)

The model File: [`ODE_sys_DIFFUSION_1RnC_E.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_1RnC_E.c). This system corresponds to an extension of Beddington-DeAngelis dynamics with energy levels for consumers. Consumers can handle resources and interact as the accumulate energy for reproduction and maintenance. Only the relevant lines representing the ODE system are shown:

```c
  Sp = Table->No_of_RESOURCES;
  assert( Sp == 1 ); 

  int *    A = (int *)calloc(Table->N_E, sizeof(int));
  int *   RA = (int *)calloc(Table->N_E, sizeof(int));
  int ** ARA = (int **)calloc(Table->N_E, sizeof(int *));
  for(i=0; i<Table->N_E; i++) 
    ARA[i] = (int *)calloc(Table->N_E, sizeof(int));
  
  /* Definition of the state vector numerical order, from 0 to K, of model variables */
  #include <Model_Variables_Code.Include.c>

  K_R = (double)Table->K_R; 
  p_1 = Table->p_1;
  p_2 = Table->p_2; 
  
  for (j=0; j<Table->No_of_CELLS; j++) {
    R      = j*Table->LOCAL_STATE_VARIABLES + Table->R;

    for(n=0; n<Table->N_E; n++) {
      A[n] = j*Table->LOCAL_STATE_VARIABLES + Table->A_P[n];
      RA[n]= j*Table->LOCAL_STATE_VARIABLES + Table->RA_P[n];
    }
    
    for(n=0; n<Table->N_E; n++)
      for(m=0; m<Table->N_E; m++)
	ARA[n][m] = j*Table->LOCAL_STATE_VARIABLES + Table->ARA_P[n][m];

    A_T = 0.0; A_F = 0.0; RA_T = 0.0; 
    for(i=0; i<Table->N_E; ++) {
      A_T  += y[A[i]];
      RA_T += y[RA[i]]; 
      if( i >= Table->i_0 ) A_F += y[A[i]];  /* Only Mature Population contributing to reproduction */
    }
    
    dydt[R] = Table->Lambda_R_0 *(K_R-y[R]) +Table->Beta_R *(K_R-y[R])/K_R *y[R] -Table->Delta_R_0 *y[R] -Table->Alpha_C_0 *y[R]/K_R * A_T;

    for(i=0; i<Table->N_E; ++) {
      
                      ARA_CD_0 = 0.0; ARA_DC_0 = 0.0; ARA_DD_0 = 0.0;
      ARA_CC_1 = 0.0; ARA_CD_1 = 0.0; ARA_DC_1 = 0.0; ARA_DD_1 = 0.0;
      for(n=0; n<Table->N_E; n++) {
	ARA_CD_0 += Table->Eta_C_0* p_1*(1.0-p_2)*       y[ARA[i][n]] ;
	ARA_DC_0 += Table->Eta_C_0* (1.0-p_1)*p_2*       y[ARA[n][i]] ;
	ARA_DD_0 += Table->Eta_C_0* (1.0-p_1)*(1.0-p_2)* y[ARA[i][n]] ;

	if( i >= Table->k_E) {  
	  ARA_CC_1 += Table->Eta_C_0* p_1*p_2* (y[ARA[i-Table->k_E][n]] + y[ARA[n][i-Table->k_E]]);
	  ARA_DD_1 += Table->Eta_C_0* (1.0-p_1)*(1.0-p_2)* y[ARA[n][i-Table->k_E]];
	}
	if( i >= 2*Table->k_E) {
	  ARA_DC_1 += Table->Eta_C_0* (1.0-p_1)*p_2* y[ARA[i-2*Table->k_E][n]];
	  ARA_CD_1 += Table->Eta_C_0* p_1*(1.0-p_2)* y[ARA[n][i-2*Table->k_E]];
	}
      }

      if(i == 0) 
	dydt[A[0]] = Table->Beta_C*Table->f*A_F +Table->Lambda_C_0 +Table->Theta_C*y[A[1]] -Table->Delta_C_0 *y[A[0]] -Table->Alpha_C_0 *y[R]/K_R *y[A[0]] -Table->Chi_C_0 * RA_T/K_R *y[A[0]] + ARA_CD_0 + ARA_DC_0 + ARA_DD_0;
      else if (i < Table->k_E) 
	dydt[A[i]] = Table->Lambda_C_0 + Table->Theta_C*y[A[i+1]] -Table->Theta_C*y[A[i]] -Table->Delta_C_0 *y[A[i]] -Table->Alpha_C_0 *y[R]/K_R *y[A[i]] -Table->Chi_C_0 * RA_T/K_R *y[A[i]] + ARA_CD_0 + ARA_DC_0 + ARA_DD_0;
      else if (i < 2*Table->k_E)
	dydt[A[i]] = Table->Lambda_C_0 + Table->Theta_C*y[A[i+1]] -Table->Theta_C*y[A[i]] -Table->Delta_C_0 *y[A[i]] -Table->Alpha_C_0 *y[R]/K_R *y[A[i]] -Table->Chi_C_0 * RA_T/K_R *y[A[i]] + ARA_CD_0 + ARA_DC_0 + ARA_DD_0 + ARA_CC_1 + ARA_DD_1;
      else if (i < (Table->N_E-2))
	dydt[A[i]] = Table->Lambda_C_0 + Table->Theta_C*y[A[i+1]] -Table->Theta_C*y[A[i]] -Table->Delta_C_0 *y[A[i]] -Table->Alpha_C_0 *y[R]/K_R *y[A[i]] -Table->Chi_C_0 * RA_T/K_R *y[A[i]] + Table->Nu_C_0 * y[A[i-2*Table->k_E]] + ARA_CD_0 + ARA_DC_0 + ARA_DD_0 + ARA_CC_1 + ARA_CD_1 + ARA_DC_1 + ARA_DD_1;
      else {
	ARA_CC_1 = 0.0; ARA_CD_1 = 0.0; ARA_DC_1 = 0.0; ARA_DD_1 = 0.0;
	for(n=0; n<Table->N_E; n++) { 
	  for(m=0; m<=Table->k_E; m++) { 
	    ARA_CC_1 += Table->Eta_C_0* p_1*p_2* (y[ARA[i-m][n]] + y[ARA[n][i-m]]);
	    ARA_DD_1 += Table->Eta_C_0* (1.0-p_1)*(1.0-p_2)* y[ARA[n][i-m]];
	  }
	  for(m=0; m<=2*Table->k_E; m++) { 
	    ARA_DC_1 += Table->Eta_C_0* (1.0-p_1)*p_2* y[ARA[i-m][n]];
	    ARA_CD_1 += Table->Eta_C_0* p_1*(1.0-p_2)* y[ARA[n][i-m]];
	  }
	}
      
	y_RA = 0.0; 
	for(m=0; m<=2*Table->k_E; m++) y_RA += y[RA[i-m]];  
	  
	dydt[A[i]] = Table->Lambda_C_0 -Table->Theta_C*y[A[i]] -Table->Delta_C_0 *y[A[i]] -Table->Alpha_C_0 *y[R]/K_R *y[A[i]] -Table->Chi_C_0 * RA_T/K_R *y[A[i]] + Table->Nu_C_0 *y_RA + ARA_CD_0 + ARA_DC_0 + ARA_DD_0 + ARA_CC_1 + ARA_CD_1 + ARA_DC_1 + ARA_DD_1;
		
      }   
    }

    for(i=0; i<Table->N_E; ++)
      dydt[RA[i]] = Table->Alpha_C_0 *y[R]/K_R *y[A[i]] -Table->Nu_C_0 *y[RA[i]] -Table->Chi_C_0 * y[RA[i]]/K_R *A_T; 
    
    for(n=0; n<Table->N_E; n++)
      for(m=0; m<Table->N_E; m++) 
	dydt[ARA[n][m]] = Table->Chi_C_0 * y[RA[m]]/K_R *y[A[n]] - Table->Eta_C_0 * y[ARA[n][m]]; 
    
  }
  
  n= 0; 
  for (j=0; j<Table->No_of_CELLS; j++) { 
    for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
      dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
      n++;
    }
  }
    
  for(i=0; i<Table->N_E; i++) free(ARA[i]);
  free(ARA); free(A); free(RA); 
 ``` 

### 2D resource-consumer feeding dynamics with formation of handling consumers
(MODEL=DIFFUSION_HII_AC_2D)

The model File: [`ODE_sys_DIFFUSION_HII_AC_2D.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_HII_AC_2D.c). This system isolates the feeding dynamics of a consumer population with Holling Type II functional response, but keeps an equation that tracks the total amount of resources depleted/consumed by predators (at constant resource density `y_R/K_R`). Only the relevant lines representing the ODE system are shown:

 ```c
  K_R = (double)Table->K_R; 
  y_R = (double)Table->TOTAL_No_of_RESOURCES; 

  for (j=0; j<Table->No_of_CELLS; j++) {
    AC  = j*Table->LOCAL_STATE_VARIABLES + Table->AC;
    A   = j*Table->LOCAL_STATE_VARIABLES + Table->A;

    dydt[AC] = Table->Alpha_C_0 *y_R/K_R *y[A];               \\ Rate of accumulation of feeding events 
 
    dydt[A]  = -Table->Alpha_C_0 *y_R/K_R *y[A] + Table->Nu_C_0*y[RA];   \\ Free predator temporal rate

  }

  if(Table->No_of_CELLS > 1) { 
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
	dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
	n++;
      }
    }
  }  
```

### 1D resource-consumer feeding dynamics with formation of handling consumers
(MODEL=DIFFUSION_HII_1D)

The model File: [`ODE_sys_DIFFUSION_HII_1D.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_HII_1D.c). This system isolates the feeding dynamics of a consumer population with Holling Type II functional response.  The dynamics of the handling predator complexes `y[RA]` can be derived through the constraint: 

```c
   y[A] + y[RA]  = A_0. 
```
where `A_0` represents the total number of consumers, which is a constant of the dynamics. Only the relevant lines representing the ODE system are shown:

 ```c

  y_R = (double)Table->TOTAL_No_of_RESOURCES; 
  A_0 = (double)Table->TOTAL_No_of_CONSUMERS; 
  K_R = (double)Table->K_R; 

  for (j=0; j<Table->No_of_CELLS; j++) {
    A    = j*Table->LOCAL_STATE_VARIABLES + Table->A;

    dydt[A]  = -Table->Alpha_C_0 *y_R/K_R *y[A] + Table->Nu_C_0*(A_0 - y[A]);

  }

  if(Table->No_of_CELLS > 1) { 
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
	dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
	n++;
      }
    }
  }  
```

### 2D resource-consumer feeding dynamics with formation of handling consumers
(MODEL=DIFFUSION_HII_2D)

The model File: [`ODE_sys_DIFFUSION_HII_2D.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_HII_2D.c). This system isolates the feeding dynamics of a consumer population with Holling Type II functional response.  Only the relevant lines representing the ODE system are shown:

 ```c
  K_R = (double)Table->K_R; 
  y_R = (double)Table->TOTAL_No_of_RESOURCES; 

  for (j=0; j<Table->No_of_CELLS; j++) {
    A    = j*Table->LOCAL_STATE_VARIABLES + Table->A;
    RA   = j*Table->LOCAL_STATE_VARIABLES + Table->RA;

    dydt[A]  = -Table->Alpha_C_0 *y_R/K_R *y[A] + Table->Nu_C_0*y[RA];

    dydt[RA] = -Table->Nu_C_0*y[RA] + Table->Alpha_C_0 *y_R/K_R *y[A];
  }

  if(Table->No_of_CELLS > 1) { 
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
	dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
	n++;
      }
    }
  }  
```

### 2D resource-consumer feeding dynamics with formation of handling consumers and consumer interaction
(MODEL=DIFFUSION_BD_2D)

The model File: [`ODE_sys_DIFFUSION_BD_2D.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_BD_2D.c). This system isolates the feeding dynamics of a consumer population with Beddington-DeAngelis like functional response.  The dynamics of the interaction complexes `y[ARA]` can be derived through the constraint: 

```c
   y[A] + y[RA] + 2*y[ARA] = A_0
    
   y[ARA] = 0.5*(A_0 - y[A] - y[RA])  
```
where `A_0` represents the total number of consumers, which is a constant of the dynamics. Only the relevant lines representing the ODE system are shown:

 ```c

  y_R = (double)Table->TOTAL_No_of_RESOURCES; 
  A_0 = (double)Table->TOTAL_No_of_CONSUMERS;
  K_R = (double)Table->K_R; 
  
  for (j=0; j<Table->No_of_CELLS; j++) {
    A    = j*Table->LOCAL_STATE_VARIABLES + Table->A;
    RA   = j*Table->LOCAL_STATE_VARIABLES + Table->RA;
  
    y_ARA = 0.5*(A_0 - y[A] - y[RA]); 
  
    dydt[A]  = -Table->Alpha_C_0 *y_R/K_R *y[A] + Table->Nu_C_0*y[RA] -Table->Chi_C_0* y[RA]/K_R *y[A] +Table->Eta_C_0 *y_ARA;

    dydt[RA] = -Table->Nu_C_0*y[RA] + Table->Alpha_C_0 *y_R/K_R *y[A] -Table->Chi_C_0* y[RA]/K_R *y[A] +Table->Eta_C_0 *y_ARA;

  }

  if(Table->No_of_CELLS > 1) { 
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
	dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
	n++;
      }
    }
  }  
```

### 3D resource-consumer feeding dynamics with formation of handling consumers and consumer interaction
(MODEL=DIFFUSION_BD_3D)

The model File: [`ODE_sys_DIFFUSION_BD_3D.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_BD_3D.c). This system isolates the feeding dynamics of a consumer population with Beddington-DeAngelis-like functional response.  Only the relevant lines representing the ODE system are shown:

 ```c
  K_R = (double)Table->K_R; 
  y_R = (double)Table->TOTAL_No_of_RESOURCES; 

  for (j=0; j<Table->No_of_CELLS; j++) {
    A    = j*Table->LOCAL_STATE_VARIABLES + Table->A;
    RA   = j*Table->LOCAL_STATE_VARIABLES + Table->RA;
    ARA  = j*Table->LOCAL_STATE_VARIABLES + Table->ARA;

    dydt[A]  = -Table->Alpha_C_0 *y_R/K_R *y[A] + Table->Nu_C_0*y[RA] -Table->Chi_C_0* y[RA]/K_R *y[A] +Table->Eta_C_0 *y[ARA];

    dydt[RA] = -Table->Nu_C_0*y[RA] + Table->Alpha_C_0 *y_R/K_R *y[A] -Table->Chi_C_0* y[RA]/K_R *y[A] +Table->Eta_C_0 *y[ARA];

    dydt[ARA] = Table->Chi_C_0* y[RA]/K_R * y[A] -Table->Eta_C_0 *y[ARA];
  }

  if(Table->No_of_CELLS > 1) { 
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
	dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
	n++;
      }
    }
  }  
```


### 3D resource-consumer as presented in [`Stollenberg etal 2017`](https://www.sciencedirect.com/science/article/pii/S1476945X16301143) 
(MODEL=DIFFUSION_STOLLENBERG_3D)

The model File: [`ODE_sys_DIFFUSION_STOLLENBERG_3D.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_STOLLENBERG_3D.c). This system gives naturally rise to the classic MacArthur Rosenzweig (Hollling Type II) model as a 2D model in a limit based on a time-scale separation argument.  Only the relevant lines representing the ODE system are shown:

 ```c
  K_R = (double)Table->K_R;

  for (j=0; j<Table->No_of_CELLS; j++) {

    R   = j*Table->LOCAL_STATE_VARIABLES + Table->R;
    A   = j*Table->LOCAL_STATE_VARIABLES + Table->A;
    RA  = j*Table->LOCAL_STATE_VARIABLES + Table->RA;

    dydt[R] = -Table->Delta_R_0 *y[R] +Table->Lambda_R_0 *(K_R-y[R]) +Table->Beta_R *(K_R-y[R])/K_R *y[R] -Table->Alpha_C_0 *y[R]/K_R *y[A];

    dydt[A] = Table->Lambda_C_0 -Table->Delta_C_0 *y[A] +Table->Nu_C_0 *y[RA] +Table->Beta_C*y[RA] -Table->Alpha_C_0 *y[R]/K_R *y[A] ;

    dydt[RA] = -Table->Delta_C_0*y[RA] +Table->Alpha_C_0 *y[R]/K_R *y[A] -Table->Nu_C_0*y[RA] ;

  }

  if(Table->No_of_CELLS > 1) { 
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
	dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
	n++;
      }
    }
  }
```

## Dragonera island trophic models

These models represent, in as simplified way, the trophic interaction between vegetation, rats, and gulls in Dragonera island. The models were developed for the Master's degree dissertation of Adrea Rodriguez under the supervision of Dani Oro and Josep Sardanyes.

### MODEL 1: Vegetation and gulls DO NOT compete for space
(MODEL=DIFFUSION_DRAG)

The model File: [`ODE_sys_DIFFUSION_DRAG.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_DRAG.c). Only the relevant lines representing the ODE system are shown:

```c
   K_R = (double)Table->K_R; 

  for (j=0; j<Table->No_of_CELLS; j++) {
    V   = j*Table->LOCAL_STATE_VARIABLES + Table->V;
    R   = j*Table->LOCAL_STATE_VARIABLES + Table->R;
    G   = j*Table->LOCAL_STATE_VARIABLES + Table->G;

    dydt[V] = Table->Lambda_R_0 *(K_R-y[V]) + (Table->Beta_R + Table->p_1*y[G]) *(K_R-y[V])/K_R *y[V] - Table->Delta_R_0 *y[V] - Table->Alpha_C_0 *y[V]/K_R *y[R];
    
    dydt[R] = Table->Lambda_C_0*K_R         + Table->Theta_C*Table->Alpha_C_0 *y[V]/K_R *y[R]         - Table->Delta_C_0 *y[R];

    dydt[G] = Table->Lambda_C_1 *(K_R-y[V]) + Table->Beta_C *(K_R -y[V])/K_R* y[G]                    - Table->Delta_C_1 *y[G];
  }

  if( Table->No_of_CELLS > 1) {   
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
      dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
      n++;
      }
    }
  }
```

### MODEL 2: Vegetation and gulls DO compete for space
(MODEL=DIFFUSION_VRG)

The model File: [`ODE_sys_DIFFUSION_VRG.c`](https://github.com/vankampen92/PROJECT_STOCHASTIC_DIFFUSION/tree/master/Definition_Numerical_Integration/ODE_Definitions/ODE_sys_DIFFUSION_VRG.c). Only the relevant lines representing the ODE system are shown:

```c
   K_R = (double)Table->K_R; 

  for (j=0; j<Table->No_of_CELLS; j++) {
    V   = j*Table->LOCAL_STATE_VARIABLES + Table->V;
    R   = j*Table->LOCAL_STATE_VARIABLES + Table->R;
    G   = j*Table->LOCAL_STATE_VARIABLES + Table->G;

    dydt[V] = Table->Lambda_R_0 *(K_R-y[V]-y[G]) + (Table->Beta_R + Table->p_1*y[G]) *(K_R-y[V]-y[G])/K_R *y[V] - Table->Delta_R_0 *y[V] - Table->Alpha_C_0 *y[V]/K_R *y[R];
    
    dydt[R] = Table->Lambda_C_0*K_R         + Table->Theta_C*Table->Alpha_C_0 *y[V]/K_R *y[R]         - Table->Delta_C_0 *y[R];

    dydt[G] = Table->Lambda_C_1 *(K_R-y[V]-y[G]) + Table->Beta_C *(K_R-y[V]-y[G])/K_R* y[G]           - Table->Delta_C_1 *y[G];
  }

  if( Table->No_of_CELLS > 1) {   
    n= 0; 
    for (j=0; j<Table->No_of_CELLS; j++) { 
      for(i=0; i<Table->LOCAL_STATE_VARIABLES; i++) { 
         dydt[n] += In_Mu(Table, n, i, j, y) - Out_Mu_Per_Capita(Table, i, j) * y[n];;
         n++;
      }
    }
  }
```
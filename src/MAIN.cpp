//spectral box Time step self adaptative parallel LES
#include "config.h"

#include <iostream>
#include <cmath>

#include <time.h>
#include <stdlib.h>
#include <stdarg.h>

#include "fftw3-mpi.h"

#include "util.h"
#include "parser.h"
#include "HIT_LES.h"

using namespace std;

//=====================================================================================================================
// Input functions
//=====================================================================================================================
void Read_Ek_Input_File (const int& Last_K, REAL* Ek_input, const char* EkFilename);
void ExportParameters(const char* filename, CParamInitManager * const PM,
        bool isReLambda, bool isReLambda_iter, bool isInitialFieldFromBinaryFile,
        bool isInitialFieldFromASCIIFile, bool isForcedEk, bool isNullifyMissingEk,
        bool isRotating, bool isLES, bool isSelfAdaptive, bool isComplexConjugateCorrected,
        bool isOpenMP,	bool isVelPhysOut, bool isVelPhysOut_iter, bool isVelFourOut,
        bool isVelFourOut_iter, bool isEkOut, bool isEkOut_iter, bool isVelGradInvkOut,
        bool isVelGradInvkOut_iter, bool isSaving, bool isNotCubic, int OMP_Threads, int lcm_Lxyz,
        double time, int iter
 );

//=====================================================================================================================
// main program
//=====================================================================================================================
int main (int argc, char **argv){
	//===================================================
	// PARAMETERS
	//===================================================
	clock_t timebeg = clock(); //Initial time
	// -----------------------------------------------------------
	// File parameters -------------------------------------------
	//OBLIGATORY:
	//Mesh size
	int Nx, Ny, Nz;
	//Kinematic viscosity
	double nu;
	//Reynolds lambda
	double ReLambda;
	int ReLambda_Freq;
	//Last instant of time to be simulated
	double Final_Time;
	//------------
	//OPTIONAL:
	//Outputting obtained results
	char VelPhysfolder[256], VelFourfolder[256], Spectrafolder[256];
	int Velocity_Physical, Velocity_Fourier, Energy_Cascade, VelGradInv_Spectra;  // (1:Output field / elsewhere:No output of the field)
	int Velocity_Phys_Freq, Velocity_Four_Freq, Energy_Cascade_Freq, VelGradInv_Spectra_Freq; // Output frequency (in terms of iteration number)
	//Inputting velocity in phycical space from file
	char ASCII_Input_Filename[256];
	char Binary_Input_Filename[256];
	int Nx_file, Ny_file, Nz_file;
	//Inputting energy cascade to be forced from file
	char EkFilename[256];
	int last_input_rad;
	int nullify_missingEk;
	double Final_Forced_Time;
	//Extra constants
	REAL Lx_factor, Ly_factor, Lz_factor; //Length factors
    int lcm_Lxyz;
	double omega_x, omega_y, omega_z; //Angular rotation velocity of the system
	double C_Smag; //Smagorinsky model constant
	double C_At; //Timestep scaling factor
	int SelfAdaptiveTimestep; //Temporal scheme (1:self-adaptive / elsewhere:CFL+Adams-Bashforth)
	int ComplexConjugateCorrection; //Correction/Omission of complex conjugates at plane k3=0 (z=0)
	int OMP_Threads; //Number of OpenMP threads assigned to each MPI-process
    //Saving Parameters
    char SaveInstFolderBasename[256];
    int SaveInst_Freq;
    //Restarting Parameters
    char RestartFolder[256];
    double start_time;
    int start_iter;
	// -----------------------------------------------------------
	// Derived parameters ----------------------------------------
	bool isReLambda, isReLambda_iter, isInitialFieldFromBinaryFile, isInitialFieldFromASCIIFile, isForcedEk, isNullifyMissingEk, isRotating, isLES, isSelfAdaptive, isComplexConjugateCorrected, isOpenMP;
	bool isVelPhysOut, isVelPhysOut_iter, isVelFourOut, isVelFourOut_iter, isEkOut, isEkOut_iter, isVelGradInvkOut, isVelGradInvkOut_iter, isSaving, isNotCubic, isRestarting;
	int Mx, My, Mz; //De-aliasing mesh size = 3*(N/2) != (3*N)/2 !!!!
	// -----------------------------------------------------------
	// Output parameters -----------------------------------------
	char fname[512];
	const char** VelGradInvfname = new const char*[5];
	for(int coord=0; coord<5; coord++) VelGradInvfname[coord] = new char[512];
	//Output files can be easily stored in folders modifying base_* variables
	const string base_VelPhysfilename = "Velocity";
	const string base_VelFourfilename = "Velocity_Fourier";
	const string base_Ekfilename = "Energy_Cascade";
	const string base_VelGradInvfilename[5] = {"QG", "QS", "RG", "RS", "V2"};
	//File extensions
	const string ASCII_fileformat = "dat"; //ASCII
	const string Binary_fileformat = "bin"; //Binary
	int VelPhys_file_iter = 0;
	int VelFour_file_iter = 0;
	int Ek_file_iter = 0;
	int VelGradInvk_file_iter = 0;
	// -----------------------------------------------------------

	{ //read of number of OMP threads per process in order to initiate parallelization (and parallel output of log file)
		char fparam[128];
		if(argc>1) sprintf(fparam, "%s", argv[1]);
		else sprintf(fparam, "%s","./parameters");

		FILE *File; //All-purpose file descriptor
		File=fopen(fparam,"r");
		if(File==NULL){ crash("Parameters file is missing!!! Include \"%s\", please\n", fparam); return 0;}
		fclose(File);

		CParamInitManager PM;
		FileBuffer FB(fparam, IO_CRASH);
		PM.RequestParameter(OMP_Threads,"OMP_Threads",TYPE_INT,IO_DONTCRASH,GT,0); //Number of OMP threads assigned to each MPI process
		PM.RequestParameter(RestartFolder,"Restarting_Folder",TYPE_WORD,IO_DONTCRASH); //Check for restarting
		PM.ReadParamsFromBuffer(FB);

		if (PM["OMP_Threads"].GetIsSet() && (OMP_Threads > 1)) {
			isOpenMP = true;
		} else {
			isOpenMP = false;
		}
		isRestarting =  PM["Restarting_Folder"].GetIsSet();
    }

	//Beginning of parallelization
	init_parallel(isOpenMP, OMP_Threads, &argc, &argv);
	const int myrank = MyID();
	const int numprocs = NumProc();
	CParamInitManager PM;
	{ //Parameter read from file "parameters" and initialization of derived variables
		char fparam[256];
        if(isRestarting){
            sprintf(fparam, "%s/parameters", RestartFolder);
        }
        else if(argc>1) sprintf(fparam, "%s", argv[1]);
		else sprintf(fparam, "%s","./parameters");

		FILE *File; //All-purpose file descriptor
		File=fopen(fparam,"r");
		if(File==NULL){ crash("Parameters file is missing!!! Include \"%s\", please\n", fparam); return 0;}
		fclose(File);

		FileBuffer FB(fparam, IO_CRASH);

		PM.RequestParameter(Nx,"Nx",TYPE_INT,IO_CRASH,GT,0);
		PM.RequestParameter(Ny,"Ny",TYPE_INT,IO_CRASH,GT,0);
		PM.RequestParameter(Nz,"Nz",TYPE_INT,IO_CRASH,GT,0);
		PM.RequestParameter(nu,"nu",TYPE_DOUBLE,IO_DONTCRASH,GT,0.0);
		PM.RequestParameter(ReLambda,"Reynolds_lambda",TYPE_DOUBLE,IO_DONTCRASH,GT,0.0);
		PM.RequestParameter(ReLambda_Freq,"Reynolds_lambda_Freq",TYPE_INT,IO_DONTCRASH,GE,0);
		PM.RequestParameter(Final_Time,"Final_Time",TYPE_DOUBLE,IO_CRASH,GT,0.0);

		PM.RequestParameter(Velocity_Physical,"Velocity_Physical",TYPE_INT,IO_DONTCRASH); //(1=true/elsewhere=false)
		PM.RequestParameter(Velocity_Fourier,"Velocity_Fourier",TYPE_INT,IO_DONTCRASH); //(1=true/elsewhere=false)
		PM.RequestParameter(Energy_Cascade,"Energy_Cascade",TYPE_INT,IO_DONTCRASH); //(1=true/elsewhere=false)
		PM.RequestParameter(VelGradInv_Spectra,"VelGradInv_Spectra",TYPE_INT,IO_DONTCRASH); //(1=true/elsewhere=false)
		PM.RequestParameter(Velocity_Phys_Freq,"Velocity_Phys_Freq",TYPE_INT,IO_DONTCRASH,GE,0);
		PM.RequestParameter(Velocity_Four_Freq,"Velocity_Four_Freq",TYPE_INT,IO_DONTCRASH,GE,0);
		PM.RequestParameter(Energy_Cascade_Freq,"Energy_Cascade_Freq",TYPE_INT,IO_DONTCRASH,GE,0);
		PM.RequestParameter(VelGradInv_Spectra_Freq,"VelGradInv_Spectra_Freq",TYPE_INT,IO_DONTCRASH,GE,0);
		PM.RequestParameter(VelPhysfolder,"Velocity_Phys_Folder",TYPE_WORD,IO_DONTCRASH);
		PM.RequestParameter(VelFourfolder,"Velocity_Four_Folder",TYPE_WORD,IO_DONTCRASH);
		PM.RequestParameter(Spectrafolder,"Spectra_Folder",TYPE_WORD,IO_DONTCRASH);

		PM.RequestParameter(ASCII_Input_Filename,"ASCII_Input_Filename",TYPE_WORD,IO_DONTCRASH);
		PM.RequestParameter(Binary_Input_Filename,"Binary_Input_Filename",TYPE_WORD,IO_DONTCRASH);
		PM.RequestParameter(Nx_file,"Nx_file",TYPE_INT,IO_DONTCRASH,GT,0);
		PM.RequestParameter(Ny_file,"Ny_file",TYPE_INT,IO_DONTCRASH,GT,0);
		PM.RequestParameter(Nz_file,"Nz_file",TYPE_INT,IO_DONTCRASH,GT,0);

		PM.RequestParameter(EkFilename,"InputEkFilename",TYPE_WORD,IO_DONTCRASH);
		PM.RequestParameter(last_input_rad,"Last_K",TYPE_INT,IO_DONTCRASH,GT,0);
		PM.RequestParameter(nullify_missingEk,"Nullify_MissingK",TYPE_INT,IO_DONTCRASH,GE,0);
		PM.RequestParameter(Final_Forced_Time,"Final_Forced_Time",TYPE_DOUBLE,IO_DONTCRASH,GE,0.0);

		PM.RequestParameter(Lx_factor,"Lx",TYPE_DOUBLE,IO_DONTCRASH,GT,0);
		PM.RequestParameter(Ly_factor,"Ly",TYPE_DOUBLE,IO_DONTCRASH,GT,0);
		PM.RequestParameter(Lz_factor,"Lz",TYPE_DOUBLE,IO_DONTCRASH,GT,0);
		PM.RequestParameter(omega_x,"omega_x",TYPE_DOUBLE,IO_DONTCRASH);
		PM.RequestParameter(omega_y,"omega_y",TYPE_DOUBLE,IO_DONTCRASH);
		PM.RequestParameter(omega_z,"omega_z",TYPE_DOUBLE,IO_DONTCRASH);
		PM.RequestParameter(C_Smag,"C_Smag",TYPE_DOUBLE,IO_DONTCRASH,GE,0.0);
		PM.RequestParameter(C_At,"C_At",TYPE_DOUBLE,IO_DONTCRASH,GT,0.0);
		PM.RequestParameter(SelfAdaptiveTimestep,"SelfAdaptiveTimestep",TYPE_INT,IO_DONTCRASH); //(1=true/elsewhere=false)
		PM.RequestParameter(ComplexConjugateCorrection,"ComplexConjugateCorrection",TYPE_INT,IO_DONTCRASH); //(1=true/elsewhere=false)

		PM.RequestParameter(SaveInstFolderBasename,"Save_Path",TYPE_WORD,IO_DONTCRASH);
		PM.RequestParameter(SaveInst_Freq,"Save_Iterations",TYPE_INT,IO_DONTCRASH,GT,0);

		PM.RequestParameter(start_time,"Start_time",TYPE_DOUBLE,IO_DONTCRASH,GT,0.0);
		PM.RequestParameter(start_iter,"Start_iter",TYPE_INT,IO_DONTCRASH,GT,0);

		PM.ReadParamsFromBuffer(FB);

		if (PM["nu"].GetIsSet() && PM["Reynolds_lambda"].GetIsSet()) crash("Kinematic viscosity and Reynolds lambda cannot be defined simoultaniously!!!\n");
		if (!PM["nu"].GetIsSet() && !PM["Reynolds_lambda"].GetIsSet()) crash("Either kinematic viscosity or Reynolds lambda has to be defined!!!\n");

		Mx = (3*Nx)/2; My = (3*Ny)/2; Mz = (3*Nz)/2;

		if (PM["Reynolds_lambda"].GetIsSet()) {
			isReLambda = true;
			isReLambda_iter = ((PM["Reynolds_lambda_Freq"].GetIsSet() && (ReLambda_Freq > 0)) ? true : false);
		} else {
			isReLambda = false;
			isReLambda_iter = false;
		}

		if (PM["Nx_file"].GetIsSet() && PM["Ny_file"].GetIsSet() && PM["Nz_file"].GetIsSet()) {
			if (PM["Binary_Input_Filename"].GetIsSet()) {
				isInitialFieldFromBinaryFile = true;
				isInitialFieldFromASCIIFile = false;
				if (PM["ASCII_Input_Filename"].GetIsSet()) {
					crash("\"%s\" and \"%s\" have been defined as input files!!\n", Binary_Input_Filename, ASCII_Input_Filename);
				}
			} else if (PM["ASCII_Input_Filename"].GetIsSet()) {
				isInitialFieldFromASCIIFile = true;
				isInitialFieldFromBinaryFile = false;
			} else {
				isInitialFieldFromASCIIFile = false;
				isInitialFieldFromBinaryFile = false;
			}
		} else {
			isInitialFieldFromASCIIFile = false;
			isInitialFieldFromBinaryFile = false;
			Nx_file = -1; //unnecessary, but to avoid valgrind complains in HIT's ctor
			Ny_file = -1; //unnecessary, but to avoid valgrind complains in HIT's ctor
			Nz_file = -1; //unnecessary, but to avoid valgrind complains in HIT's ctor
		}
		if (PM["InputEkFilename"].GetIsSet() && PM["Last_K"].GetIsSet() && PM["Final_Forced_Time"].GetIsSet()) {
			isForcedEk = true;
			isNullifyMissingEk = (PM["Nullify_MissingK"].GetIsSet() && nullify_missingEk ? true : false);
			Final_Forced_Time = ((Final_Forced_Time > 0.0) ? Final_Forced_Time : Final_Time);
		} else {
			isForcedEk = false;
			isNullifyMissingEk = false;
		}
		if ((PM["Lx"].GetIsSet() && (Lx_factor > 1)) ||
			(PM["Ly"].GetIsSet() && (Ly_factor > 1)) ||
			(PM["Lz"].GetIsSet() && (Lz_factor > 1))) {
			// In case only significant length factor has been set
			Lx_factor = ((PM["Lx"].GetIsSet()) ? Lx_factor : 1);
			Ly_factor = ((PM["Ly"].GetIsSet()) ? Ly_factor : 1);
			Lz_factor = ((PM["Lz"].GetIsSet()) ? Lz_factor : 1);

			lcm_Lxyz = lcm(Lx_factor, lcm(Ly_factor, Lz_factor)); //Least common multiple of Lx, Ly and Lz
			// The following change is made on the length factors: Let's assume that (Lx,Ly,Lz) = (L,3L,12L),
			// then we assume that new length is L'=12L (the biggest factor). Thus, (Lx,Ly,Lz) = (L'/12,L'/4,L').
			// This allows us to implement different length factors by setting to zero all coefficients such
			// that k1%12!=0 and k2%4!=0 (bearing that Kx_k1=2PIk1/Ax and Ky_k2=2PIk2/Ay).
			Lx_factor = Lx_factor / (REAL)lcm_Lxyz;
			Ly_factor = Ly_factor / (REAL)lcm_Lxyz;
			Lz_factor = Lz_factor / (REAL)lcm_Lxyz;
            isNotCubic = true;
		} else {
			// Must be initialized to its default value for hit.Real3DimField_to_BinaryFile(...)
            isNotCubic = false;
			Lx_factor = 1.0;
			Ly_factor = 1.0;
			Lz_factor = 1.0;
		}
		if ((PM["omega_x"].GetIsSet() && (fabs(omega_x) > 0.0)) ||
			(PM["omega_y"].GetIsSet() && (fabs(omega_y) > 0.0)) ||
			(PM["omega_z"].GetIsSet() && (fabs(omega_z) > 0.0))) {
			isRotating = true;
			// In case only significant rotation velocity component has been set
			omega_x = ((PM["omega_x"].GetIsSet()) ? omega_x : 0.0);
			omega_y = ((PM["omega_y"].GetIsSet()) ? omega_y : 0.0);
			omega_z = ((PM["omega_z"].GetIsSet()) ? omega_z : 0.0);
		} else {
			isRotating = false;
		}
		if (PM["C_Smag"].GetIsSet() && (C_Smag > 0)) {
			isLES = true;
		} else {
			isLES = false;
		}
		if (PM["SelfAdaptiveTimestep"].GetIsSet() && (SelfAdaptiveTimestep == 1)) {
			isSelfAdaptive = true;
		} else {
			isSelfAdaptive = false;
		}
		if (PM["ComplexConjugateCorrection"].GetIsSet() && (ComplexConjugateCorrection == 1)) {
			isComplexConjugateCorrected = true;
		} else {
			isComplexConjugateCorrected = false;
		}
		if (PM["Velocity_Physical"].GetIsSet() && (Velocity_Physical == 1)) {
			isVelPhysOut = true;
			isVelPhysOut_iter = ((PM["Velocity_Phys_Freq"].GetIsSet() && (Velocity_Phys_Freq > 0)) ? true : false);
			if (!PM["Velocity_Phys_Folder"].GetIsSet()) snprintf(VelPhysfolder, 256, ".");
		} else {
			isVelPhysOut = false;
			isVelPhysOut_iter = false;
		}
		if (PM["Velocity_Fourier"].GetIsSet() && (Velocity_Fourier == 1)) {
			isVelFourOut = true;
			isVelFourOut_iter = ((PM["Velocity_Four_Freq"].GetIsSet() && (Velocity_Four_Freq > 0)) ? true : false);
			if (!PM["Velocity_Four_Folder"].GetIsSet()) snprintf(VelFourfolder, 256, ".");
		} else {
			isVelFourOut = false;
			isVelFourOut_iter = false;
		}
		if (PM["Energy_Cascade"].GetIsSet() && (Energy_Cascade == 1)) {
			isEkOut = true;
			isEkOut_iter = ((PM["Energy_Cascade_Freq"].GetIsSet() && (Energy_Cascade_Freq > 0)) ? true : false);
			if (!PM["Spectra_Folder"].GetIsSet()) snprintf(Spectrafolder , 256, ".");
		} else {
			isEkOut = false;
			isEkOut_iter = false;
		}
		if (PM["VelGradInv_Spectra"].GetIsSet() && (VelGradInv_Spectra == 1)) {
			isVelGradInvkOut = true;
			isVelGradInvkOut_iter = ((PM["VelGradInv_Spectra_Freq"].GetIsSet() && (VelGradInv_Spectra_Freq > 0)) ? true : false);
			if (!PM["Spectra_Folder"].GetIsSet()) snprintf(Spectrafolder , 256, ".");
		} else {
			isVelGradInvkOut = false;
			isVelGradInvkOut_iter = false;
		}
		if (PM["Save_Path"].GetIsSet()) {
            if (PM["Save_Iterations"].GetIsSet()) isSaving = true;
            else crash("Save path was specified but the number of iterations was not.");
        }
        else if(PM["Save_Iterations"].GetIsSet()) crash("Save path was not specified but the number of iterations was set.");
        else isSaving = false;
        if(isRestarting and (!PM["Start_time"].GetIsSet() or !PM["Start_iter"].GetIsSet())){
            crash("Cannot restart since the start time or iteration were not specified.");
        }
	}

	//===================================================
	// INITIALIZATION OF OBJECTS
	//===================================================
	//Homogeneous Isotropic turbulence solver
	HIT hit(Nx,Ny,Nz,Mx,My,Mz,nu,C_Smag,C_At,Lx_factor,Ly_factor,Lz_factor,omega_x,omega_y,omega_z,ASCII_Input_Filename,Binary_Input_Filename,Nx_file,Ny_file,Nz_file,isReLambda,isInitialFieldFromBinaryFile,isInitialFieldFromASCIIFile,isRotating,isLES,isComplexConjugateCorrected,isSelfAdaptive,isRestarting);

	//Energy cascade to be forced (if so)
	REAL *Forced_Ek = NULL;
	if (isForcedEk) {
		//Memory allocation
		Forced_Ek = alloc_real(last_input_rad+1);
		//Reading input file
		Read_Ek_Input_File (last_input_rad, Forced_Ek, EkFilename);
	}

    if(isRestarting){
        hit.LoadInst(RestartFolder);
        hit.Recalculate_Velocity_Antitransform();
        if(!isReLambda){
            hit.Recalculate_TimeStep();
        }
    }
	//If Reynolds lambda is passed, then nu has to be set accordingly
	if (isReLambda) {
		REAL Forced_Ek_Tot, Forced_Enstrophy_Tot;
        if(isRestarting){
            hit.Forcing_Reynolds_Lambda(ReLambda);
        } else if (isForcedEk) {
			Forced_Ek_Tot = 0.0;
			Forced_Enstrophy_Tot = 0.0;
			for (int K=1; K<=last_input_rad; K++) { //Forced_Ek[0] assumed to be 0.0
				Forced_Ek_Tot += Forced_Ek[K];
				Forced_Enstrophy_Tot += (2 * K * K * Forced_Ek[K]);
			}
			nu = Forced_Ek_Tot / ReLambda * sqrt(20.0 / 3.0 / Forced_Enstrophy_Tot);
		} else if (isInitialFieldFromBinaryFile || isInitialFieldFromASCIIFile) {
			Forced_Ek_Tot = hit.getEk_init_file();
			Forced_Enstrophy_Tot = hit.getEnstrophy_init_file();
			nu = Forced_Ek_Tot / ReLambda * sqrt(20.0 / 3.0 / Forced_Enstrophy_Tot);
		} else {
			nu = 1.0e-3;
		}
		hit.setnu(nu);
		//As it depends on nu, the initial time-step was undefined and needs to be recomputed
		hit.Recalculate_TimeStep();
	}

	if (myrank == 0){
		printf("\n################################################\n");
		printf("### BRUTAL FFTW SPECTRAL CODE (BFSC) 2019-V2 ###\n");
		printf("###------------------------------------------###\n");
		printf("### MPI tasks: %4d processes                ###\n", numprocs);
		if (isOpenMP) {
			printf("###------------------------------------------###\n");
			printf("### OMP threads: %2d threads/process          ###\n", OMP_Threads);
		}
		if (isLES) {
			printf("###------------------------------------------###\n");
			printf("### Smagorinsky constant: %.4f             ###\n", C_Smag);
		}
		if (isReLambda) {
			printf("###------------------------------------------###\n");
			printf("### Reynolds lambda:  %5.1f                  ###\n", ReLambda);
		} else {
			printf("###------------------------------------------###\n");
			printf("### Kinematic viscosity: %.2e            ###\n", nu);
		}
		if (isRotating) {
			printf("###------------------------------------------###\n");
			printf("### Rotation velocity:                       ###\n");
			printf("### w_x:%.1e,  w_y:%.1e,  w_z:%.1e ###\n", omega_x, omega_y, omega_z);
		}
		printf("###------------------------------------------###\n");
		printf("### Total number of modes:                   ###\n");
		printf("### Nx:%4d,  Ny:%4d,  Nz:%4d              ###\n", Nx, Ny, Nz);
		printf("### Mx:%4d,  My:%4d,  Mz:%4d              ###\n", Mx, My, Mz); //Values used in FFT
		if (isRestarting) {
			printf("###------------------------------------------###\n");
			printf("### Restarting from:                         ###\n");
			printf("### Iteration: %4d,  Time: %.2f             ###\n", start_iter, start_time);
		}
		printf("################################################\n\n");
	}

	//===================================================
	// MAIN ITERATIVE LOOP
	//===================================================
	//Auxiliary variables
	int iter = 0; //Number of iteration
    if(isRestarting){
        iter = start_iter;
        hit.settime(start_time);
        hit.LoadInst(RestartFolder);
        hit.Recalculate_Velocity_Antitransform();
        if(!isReLambda){
            hit.Recalculate_TimeStep();
        }
    }
    bool save_A = true;
    char save_A_dir[256];
    char save_B_dir[256];
    char save_param_file_A[256];
    char save_param_file_B[256];
    strcpy(save_A_dir, SaveInstFolderBasename);
    strcpy(save_B_dir, SaveInstFolderBasename);
    strcat(save_A_dir, "_A");
    strcat(save_B_dir, "_B");
    strcpy(save_param_file_A, save_A_dir);
    strcpy(save_param_file_B, save_B_dir);
    strcat(save_param_file_A, "/parameters");
    strcat(save_param_file_B, "/parameters");
    
	clock_t timebegloop = clock(); //Time before main loop
#if(QA) //USED FOR QA TESTS
	pprintf("\n\n");
#endif

	while (hit.gettime() < Final_Time) {
		//Periodic NS resolution
		hit.New_Fractional_Step_Method();
		//Update initial dummy viscosity
		if (iter == 0 && isReLambda && !isForcedEk && !isInitialFieldFromBinaryFile && !isInitialFieldFromASCIIFile) {
			hit.Forcing_Reynolds_Lambda(ReLambda);
			hit.Recalculate_TimeStep();
		}
		//Force energy cascade
		if (isForcedEk && (hit.gettime() < Final_Forced_Time)) {
			hit.Forcing_Energy_Cascade(Forced_Ek, last_input_rad, isNullifyMissingEk);
		}
		//Force Reynolds lambda
		if (isReLambda_iter) {
			if (iter % ReLambda_Freq == 0) {
				if(!myrank) printf("\nnu: %f -> ", hit.getnu());
				hit.Forcing_Reynolds_Lambda(ReLambda);
				//Update time-step to new nu
				hit.Recalculate_TimeStep();
				if(!myrank) printf("%f\n", hit.getnu());
			}
		}
		//Update of iteration counter
		iter++;
        if(isSaving and iter%SaveInst_Freq == 0){
            if(save_A){
                if(myrank == 0) printf("Saving instant A...");
                hit.SaveInst(save_A_dir);
                if(myrank == 0) ExportParameters(save_param_file_A, &PM,
                                isReLambda, isReLambda_iter, isInitialFieldFromBinaryFile,
                                isInitialFieldFromASCIIFile, isForcedEk, isNullifyMissingEk,
                                isRotating, isLES, isSelfAdaptive, isComplexConjugateCorrected,
                                isOpenMP,	isVelPhysOut, isVelPhysOut_iter, isVelFourOut,
                                isVelFourOut_iter, isEkOut, isEkOut_iter, isVelGradInvkOut,
                                isVelGradInvkOut_iter, isSaving, isNotCubic, OMP_Threads,lcm_Lxyz,hit.gettime(),iter);
                save_A = false;
                if(myrank == 0) printf("complete\n");
            }
            else{
                if(myrank == 0) printf("Saving instant B...");
                hit.SaveInst(save_B_dir);
                if(myrank == 0) ExportParameters(save_param_file_B, &PM,
                                isReLambda, isReLambda_iter, isInitialFieldFromBinaryFile,
                                isInitialFieldFromASCIIFile, isForcedEk, isNullifyMissingEk,
                                isRotating, isLES, isSelfAdaptive, isComplexConjugateCorrected,
                                isOpenMP,	isVelPhysOut, isVelPhysOut_iter, isVelFourOut,
                                isVelFourOut_iter, isEkOut, isEkOut_iter, isVelGradInvkOut,
                                isVelGradInvkOut_iter, isSaving, isNotCubic, OMP_Threads,lcm_Lxyz,hit.gettime(),iter);
                save_A = true;
                if(myrank == 0) printf("complete\n");
            }
        }
#if(QA) //USED FOR QA TESTS
		if (iter % 1 == 0) {
			hit.Recalculate_Reynolds_Lambda(); //It also recalculates energy and enstrophy
			pprintf("Time: %f,    iter: %8d,    Dt: %e,    Ek: %e,    Om: %e,    ReLambda: %8.3f\n", hit.gettime(), iter, hit.getAt(), hit.getEk_Tot(), hit.getOk_Tot(), hit.getReLambda());
		}
#endif
		if (iter % 1000 == 0) {
			hit.Recalculate_Reynolds_Lambda(); //It also recalculates energy and enstrophy
			if (myrank == 0) {
				printf("Time: %f,    iter: %8d,    Dt: %e,    Ek: %e,    Om: %e,    ReLambda: %8.3f\n", hit.gettime(), iter, hit.getAt(), hit.getEk_Tot(), hit.getOk_Tot(), hit.getReLambda());
			}
		}
		//Data output (Energy cascade and Fourier velocity use iter+1 instead of iter because new real velocity is not computed
		//until New_Fractional_Step_Method() is called (IFFT of Fourier velocity done in Recalculate_Velocity_Antitransform())
		//Thus, in order that all output fields correspond to the same iteration, this modification has to be made)
		if (isEkOut_iter) {
			if ((iter+1) % Energy_Cascade_Freq == 0) {
				snprintf(fname, 512, "%s/%s_%08d.%s", Spectrafolder, base_Ekfilename.c_str(), Ek_file_iter, ASCII_fileformat.c_str());
				hit.Recalculate_Energy_Cascade(fname); //must be called from all ranks

				Ek_file_iter++;
			}
		}
		if (isVelGradInvkOut_iter) {
			if ((iter+1) % VelGradInv_Spectra_Freq == 0) {
				for(int coord=0; coord<5; coord++) {
					snprintf(fname, 512, "%s/%s_%08d.%s", Spectrafolder, base_VelGradInvfilename[coord].c_str(), VelGradInvk_file_iter, ASCII_fileformat.c_str());
					strcpy(const_cast<char*>(VelGradInvfname[coord]), fname);
				}
				hit.Recalculate_Invariants_Distribution(VelGradInvfname); //must be called from all ranks

				VelGradInvk_file_iter++;
			}
		}
		if (isVelFourOut_iter) {
			if ((iter+1) % Velocity_Four_Freq == 0) {
				snprintf(fname, 512, "%s/%s_%08d.%s", VelFourfolder, base_VelFourfilename.c_str(), VelFour_file_iter, Binary_fileformat.c_str());
				hit.FourierVelocity_to_BinaryFile(fname); //must be called from all ranks
				VelFour_file_iter++;
			}
		}
		if (isVelPhysOut_iter) {
			if (iter % Velocity_Phys_Freq == 0) {
				snprintf(fname, 512, "%s/%s_%08d.%s", VelPhysfolder, base_VelPhysfilename.c_str(), VelPhys_file_iter, Binary_fileformat.c_str());
				hit.RealVelocity_to_BinaryFile(fname); //must be called from all ranks
				VelPhys_file_iter++;
			}
		}
	}
	clock_t timeend = clock(); //Time after main loop

	//===================================================
	// FINAL OUTPUT OF RESULTS
	//===================================================
	//Output of energy cascade (ASCII)
	if (isEkOut) {
		snprintf(fname, 512, "%s/%s.%s", Spectrafolder, base_Ekfilename.c_str(), ASCII_fileformat.c_str());
		hit.Recalculate_Energy_Cascade(fname);
	}
	//Output of velocity gradient invariants spectra (ASCII)
	if (isVelGradInvkOut) {
		for(int coord=0; coord<5; coord++) {
			snprintf(fname, 512, "%s/%s.%s", Spectrafolder, base_VelGradInvfilename[coord].c_str(), ASCII_fileformat.c_str());
			strcpy(const_cast<char*>(VelGradInvfname[coord]), fname);
		}
		hit.Recalculate_Invariants_Distribution(VelGradInvfname); //must be called from all ranks
	}
	//Output of velocity Fourier coefficients (binary)
	if (isVelFourOut) {
		snprintf(fname, 512, "%s/%s.%s", VelFourfolder, base_VelFourfilename.c_str(), Binary_fileformat.c_str());
		hit.FourierVelocity_to_BinaryFile(fname);
	}
	//Output of velocity field (binary)
	if (isVelPhysOut) {
		hit.Recalculate_Velocity_Antitransform(); //In order to compute IFFT of velocity (otherwise Fourier velocity-iteration n, and real veocity-iteration n-1)
		snprintf(fname, 512, "%s/%s.%s", VelPhysfolder, base_VelPhysfilename.c_str(), Binary_fileformat.c_str());
		hit.RealVelocity_to_BinaryFile(fname);
	}
	//Terminal print of execution times
	hit.Recalculate_Reynolds_Lambda(); //It also recalculates energy and enstrophy
	double local_timeTot = ((double) (timeend - timebeg)) / CLOCKS_PER_SEC;
	double local_timeLoop = ((double) (timeend - timebegloop)) / CLOCKS_PER_SEC;
	double timeTot = 0.0;
	double timeLoop = 0.0;
	MPI_Allreduce(&local_timeTot, &timeTot, 1, REAL_MPI, MPI_MAX, MCW);
	MPI_Allreduce(&local_timeLoop, &timeLoop, 1, REAL_MPI, MPI_MAX, MCW);
	if (myrank == 0) {
		printf("\n");
		printf("Final time-steps: %d\n", iter);
		printf("Final time:       %f\n", hit.gettime());
		printf("Final energy:     %f\n", hit.getEk_Tot());
		printf("Final ReLambda:   %.3f\n", hit.getReLambda());
		printf("\n");
		printf("Total time: %f\n", timeTot);
		printf("Loop time:  %f\n", timeLoop);
		printf("Time/iter:  %f\n", (timeLoop/iter));
		printf("\n");
	}
#if(QA) //USED FOR QA TESTS
	pprintf("\n");
	pprintf("Final time-steps: %d\n", iter);
	pprintf("Final time:       %f\n", hit.gettime());
	pprintf("Final energy:     %f\n", hit.getEk_Tot());
	pprintf("Final ReLambda:   %.3f\n", hit.getReLambda());
	pprintf("\n");
	pprintf("Total time: %f\n", timeTot);
	pprintf("Loop time:  %f\n", timeLoop);
	pprintf("Time/iter:  %f\n", (timeLoop/iter));
	pprintf("\n");
#endif

	//Free memory
	for(int coord=0; coord<5; coord++) delete[] VelGradInvfname[coord];
	delete[] VelGradInvfname;
	FREE(Forced_Ek);

	//Ending of parallelization
	end_parallel();

	return 0;
}


//=====================================================================================================================
// Auxiliary functions
//=====================================================================================================================
//Read and load of energy cascade from input file of known size
void Read_Ek_Input_File(const int& Last_K, REAL* Ek_input, const char* EkFilename) {
	// Open file
	ifstream infile(EkFilename);
	if (infile.fail()) {
		crash("Read_Ek_Input_File(): Forced energy cascade input file is missing!!! Include \"%s\", please\n", EkFilename);
	}

	// Initialise to zero (handles K=0 mean flow and any missing entries)
	for (int K = 0; K <= Last_K; K++) Ek_input[K] = 0.0;

	// Read (K, Ek[K]) pairs directly (no need for a particular order)
	int K;
	REAL val;
	while (infile >> K >> val) {
		if (K < 0 || K > Last_K) {
			crash("Read_Ek_Input_File(): K=%d out of range [0, %d] in \"%s\"\n", K, Last_K, EkFilename);
		}
		Ek_input[K] = val;
	}

	// Close file
	infile.close();

	// Warn if setting non-zero mean flow. If crash is removed, make sure HIT::Check_PhysFour_Energy() is passed
	// also with non-zero mean flow
	if (Ek_input[0] > 0.0) {
		crash("ERROR: Read_Ek_Input_File(): Passed Ek_input[0]=%f, but it is ignored if initial field is set through HIT::Input_K41_Fiel()\n", Ek_input[0]);
	}
};

void ExportParameters(const char *filename, CParamInitManager * const PM,
        bool isReLambda, bool isReLambda_iter, bool isInitialFieldFromBinaryFile,
        bool isInitialFieldFromASCIIFile, bool isForcedEk, bool isNullifyMissingEk,
        bool isRotating, bool isLES, bool isSelfAdaptive, bool isComplexConjugateCorrected,
        bool isOpenMP,	bool isVelPhysOut, bool isVelPhysOut_iter, bool isVelFourOut,
        bool isVelFourOut_iter, bool isEkOut, bool isEkOut_iter, bool isVelGradInvkOut,
        bool isVelGradInvkOut_iter, bool isSaving, bool isNotCubic, int OMP_Threads, int lcm_Lxyz,
        double time, int iter
){
    FILE* file;
    file = fopen(filename, "w");
    fprintf(file, "################################################\n");
    fprintf(file, "#################### NEEDED ####################\n");
    fprintf(file, "################################################\n");
    fprintf(file, "#### Significant Fourier coefficients to be computed (note that mesh size will be: (3/2*Nx)x(3/2*Ny)x(3/2*Nz))\n");
    fprintf(file, "Nx %d\n", *(int*)(*PM)["Nx"].GetParPointer());
    fprintf(file, "Ny %d\n", *(int*)(*PM)["Ny"].GetParPointer());
    fprintf(file, "Nz %d\n", *(int*)(*PM)["Nz"].GetParPointer());
    fprintf(file, "#### Either kinematic viscosity or Reynolds lambda number has to be fixed\n");
    if(isReLambda){
        fprintf(file, "Reynolds_lambda %.5f   ### Reynolds lambda\n", *(double*)(*PM)["Reynolds_lambda"].GetParPointer());
        if(isReLambda_iter){
            fprintf(file, "Reynolds_lambda_Freq %d   ### Reynolds lambda forcing frequency. (Omitted/equal to zero => Only force at the beginning of the simulation)\n", *(int*)(*PM)["Reynolds_lambda_Freq"].GetParPointer());
        }
    }
    else{
        fprintf(file, "nu %.5e  ### Kinematic viscosity\n", *(double*)(*PM)["nu"].GetParPointer());
    }
    fprintf(file, "\n");
    fprintf(file, "Final_Time %.2f ### Last instant of time to be simulated\n",*(double*)(*PM)["Final_Time"].GetParPointer());
    fprintf(file, "\n");
    fprintf(file, "################################################\n");
    fprintf(file, "################### OPTIONAL ###################\n");
    fprintf(file, "################################################\n");
    fprintf(file, "#### Output of the results obtained:\n");
    fprintf(file, "##		Field = 1				=>	Output of Field, at least, at the end of the simulation\n");
    fprintf(file, "##		Elsewhere (or omitted)	=>	No output of Field\n");
    if(isVelPhysOut){
        fprintf(file, "Velocity_Physical 1\n");
    }
    if(isVelFourOut){
        fprintf(file, "Velocity_Fourier 1\n");
    }
    if(isEkOut){
        fprintf(file, "Energy_Cascade 1\n");
    }
    if(isVelGradInvkOut){
        fprintf(file, "VelGradInv_Spectra 1\n");
    }
    fprintf(file, "#### Output frequency in terms of the number of iterations. (Omitted/equal to zero => Output only at the end of the simulation)\n");
    if(isVelPhysOut_iter){
        fprintf(file, "Velocity_Phys_Freq %d\n", *(int*)(*PM)["Velocity_Phys_Freq"].GetParPointer());
    }
    if(isVelFourOut_iter){
        fprintf(file, "Velocity_Four_Freq %d\n", *(int*)(*PM)["Velocity_Four_Freq"].GetParPointer());
    }
    if(isEkOut_iter){
        fprintf(file, "Energy_Cascade_Freq %d\n", *(int*)(*PM)["Energy_Cascade_Freq"].GetParPointer());
    }
    if(isVelGradInvkOut_iter){
        fprintf(file, "VelGradInv_Spectra_Freq %d\n", *(int*)(*PM)["VelGradInv_Spectra_Freq"].GetParPointer());
    }
    fprintf(file, "#### Storage location of output files relative path from \"./build\". (Omitted => folder containing the executable (\"./build\"))\n");
    if(isVelPhysOut){
        fprintf(file, "Velocity_Phys_Folder %s\n", (char*)(*PM)["Velocity_Phys_Folder"].GetParPointer());
    }
    if(isVelFourOut){
        fprintf(file, "Velocity_Four_Folder %s\n", (char*)(*PM)["Velocity_Four_Folder"].GetParPointer());
    }
    if(isEkOut or isVelGradInvkOut){
        fprintf(file, "Spectra_Folder %s\n", (char*)(*PM)["Spectra_Folder"].GetParPointer());
    }
    fprintf(file, "\n");
    if(isSaving){
        fprintf(file, "#### Location for storing saved instants and frequency of saving\n");
        fprintf(file, "Save_Path %s\n", (char*)(*PM)["Save_Path"].GetParPointer());
        fprintf(file, "Save_Iterations %d\n", *(int*)(*PM)["Save_Iterations"].GetParPointer());
    }
    fprintf(file, "### RESTARTING INFORMATION ###\n");
    fprintf(file, "Start_time %.8f\n",time);
    fprintf(file, "Start_iter %d\n",iter);
    fprintf(file, "\n");
    fprintf(file, "#### Initial velocity in physical space from either ASCII or binary file (missing fields => K41 initial distribution |k|^{-5/3})\n");
    if(isInitialFieldFromASCIIFile){
        fprintf(file, "ASCII_Input_Filename %s\n", (char*)(*PM)["ASCII_Input_Filename"].GetParPointer());
    }
    if(isInitialFieldFromBinaryFile){
        fprintf(file, "Binary_Input_Filename %s\n", (char*)(*PM)["Binary_Input_Filename"].GetParPointer());
    }
    if(isInitialFieldFromASCIIFile or isInitialFieldFromBinaryFile){
        fprintf(file, "#### Number of nodes in file\n");
        fprintf(file, "Nx_file %d\n", *(int*)(*PM)["Nx_file"].GetParPointer());
        fprintf(file, "Ny_file %d\n", *(int*)(*PM)["Ny_file"].GetParPointer());
        fprintf(file, "Nz_file %d\n", *(int*)(*PM)["Nz_file"].GetParPointer());
    }
    fprintf(file, "\n");
    if((*PM)["InputEkFilename"].GetIsSet()){
        fprintf(file, "#### Forced energy cascade from file (Any field omitted => HIT decay)\n");
        fprintf(file, "InputEkFilename %s  ### Ek for |k|=0 must be omitted (and start from |k|=1)\n", (char*)(*PM)["InputEkFilename"].GetParPointer());
        if(isForcedEk){
            fprintf(file, "Last_K %d ### Highest round(|k|) of the forced energy cascade (can be as high as desired, although extra terms will be ignored)\n", *(int*)(*PM)["Last_K"].GetParPointer());
            if(isNullifyMissingEk){
                fprintf(file, "Nullify_MissingK 1 ### Set Ek=0 for all k>Last_K (Omitted/equal to zero => Do not nullify)\n");
            }
            fprintf(file, "Final_Forced_Time %.2f ### Last instant of time on which energy cascade is forced (Final_Forced_Time=0 => Forced Ek until Final_Time is reached)\n",*(double*)(*PM)["Final_Forced_Time"].GetParPointer());
        }
    }
    fprintf(file, "\n");
    if(isNotCubic){
        fprintf(file, "#### Length proportionality factors (INTEGER NUMBERS!!!):\n");
        fprintf(file, "#		(Lx,Ly,Lz) = (a,b,c)  =>  Lx=aL, Ly=bL, Lz=cL\n");
        fprintf(file, "#		Omitted				  =>  Lx=Ly=Lz=L\n");
        fprintf(file, "Lx %.0f\n", lcm_Lxyz * *(double*)(*PM)["Lx"].GetParPointer());
        fprintf(file, "Ly %.0f\n", lcm_Lxyz * *(double*)(*PM)["Ly"].GetParPointer());
        fprintf(file, "Lz %.0f\n", lcm_Lxyz * *(double*)(*PM)["Lz"].GetParPointer());
    }
    fprintf(file, "\n");
    if(isRotating){
        fprintf(file, "#### Rotation of the system\n");
        fprintf(file, "omega_x	%.3f		### Angular rotation velocity of the system x-direction (Omitted => omega_x = 0.0)\n", *(double*)(*PM)["omega_x"].GetParPointer());
        fprintf(file, "omega_y	%.3f		### Angular rotation velocity of the system y-direction (Omitted => omega_x = 0.0)\n", *(double*)(*PM)["omega_y"].GetParPointer());
        fprintf(file, "omega_z	%.3f		### Angular rotation velocity of the system z-direction (Omitted => omega_x = 0.0)\n", *(double*)(*PM)["omega_z"].GetParPointer());
    }
    fprintf(file, "\n");
    if(isLES){
        fprintf(file, "#### LES turbulence modelling\n");
        fprintf(file, "C_Smag	%.3f	### Smagorinsky model constant (Omitted/equal to zero => No LES modelling)\n", *(double*)(*PM)["C_Smag"].GetParPointer());
    }
    fprintf(file, "#### Timestep scaling constant: At = C_At * At\n");
    fprintf(file, "C_At	%.3f	\n", *(double*)(*PM)["C_At"].GetParPointer());
    fprintf(file, "\n");
    fprintf(file, "#### Temporal integration scheme:\n");
    fprintf(file, "##		SelfAdaptiveTimestep = 1  =>  Self-adaptive temporal scheme\n");
    fprintf(file, "##		Elsewhere (or omitted)	  =>  CFL timestep + Adams-Bashforth scheme\n");
    if(isSelfAdaptive){
        fprintf(file, "SelfAdaptiveTimestep	1\n");
    }
    fprintf(file, "#### Correction of machine error on the complex conjugates present in plane k3=0 (z=0):\n");
    fprintf(file, "##		ComplexConjugateCorrection = 1  =>  Correction\n");
    fprintf(file, "##		Elsewhere (or omitted)			=>  Omission (less stable but faster)\n");
    if(isComplexConjugateCorrected){
        fprintf(file, "ComplexConjugateCorrection	1\n");
    }
    fprintf(file, "\n");
    fprintf(file, "#### Parallelization\n");
    if(isOpenMP){
        fprintf(file, "OMP_Threads	%d\n", OMP_Threads);
    }
}

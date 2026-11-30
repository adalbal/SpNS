#ifndef __PROFILER__
#define __PROFILER__

#include <time.h>
#include <mpi.h>
#include <vector>
#include <cstring>
#include <stdlib.h>
#include <iostream>
#include <omp.h>
#include "util.h"

class FunctionProfiler{
    public:
        FunctionProfiler(){};
        FunctionProfiler(const char* _func_name, double _flops_per_exec, double _bandwidth_per_exec);

        std::vector<FunctionProfiler*> children;
        long double avg_t;

        inline void clockStart(){
#if PROFILE 
            t1 = clock();
#endif
        };
        inline void clockEnd(){
#if PROFILE 
            //MPI_Barrier(MCW);
            t2 = clock();
            time += ((long double)(t2 - t1))/CLOCKS_PER_SEC;
		#pragma omp master
		{
            count++;
        }
#endif
        };

        inline double GetTime(){return time;};
        inline int GetCount(){return count;};
        double GetWork();
        double GetBandwidth();
        const char* GetInfoString();

        inline void AddChild(FunctionProfiler* child){children.push_back(child);};
        void DumpProfile(const char* perf_filename);
        void DumpChildren(FILE* perf_file, int depth, long double ref_time);

    private:
        char func_name[256], info_string[256];
        clock_t t1,t2;
        long double time;
        int count;
	double flops_per_exec, bandwidth_per_exec;
};

#endif

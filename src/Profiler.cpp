#include "Profiler.h"

FunctionProfiler::FunctionProfiler(const char* _func_name, double _flops_per_exec, double _bandwidth_per_exec){
    strcpy(func_name,_func_name);
    flops_per_exec     = _flops_per_exec;
    bandwidth_per_exec = _bandwidth_per_exec;
    
    count = 0;
    time  = 0.0;
}

double FunctionProfiler::GetWork(){
    double total_work = (double) count * flops_per_exec / 1.0e9;
    for(unsigned int i = 0;i<children.size();++i){
        total_work += children[i]->GetWork();
    }
    return total_work;
}

double FunctionProfiler::GetBandwidth(){
    double total_band = (double) count * bandwidth_per_exec / 1.0e9;
    for(unsigned int i = 0;i<children.size();++i){
        total_band += children[i]->GetBandwidth();
    }
    return total_band;
}

const char * FunctionProfiler::GetInfoString(){
    long double max_t,min_t;

    MPI_Reduce(&time,&avg_t,1,MPI_LONG_DOUBLE,MPI_SUM,0,MCW);
    avg_t /= (long double) NumProc();
    MPI_Reduce(&time,&max_t,1,MPI_LONG_DOUBLE,MPI_MAX,0,MCW);
    MPI_Reduce(&time,&min_t,1,MPI_LONG_DOUBLE,MPI_MIN,0,MCW);

    snprintf(info_string,256,"%s,%d,%f,%f,%f,%Lf,%Lf,%Lf",func_name,count,GetWork(),GetBandwidth(),GetBandwidth()/(double)avg_t,avg_t,max_t,min_t);

    return info_string;
}


void FunctionProfiler::DumpProfile(const char* perf_filename){
#if PROFILE 
    const char * aux = GetInfoString();
    FILE* perf_file;
    if(MyID() == 0){
        perf_file = fopen(perf_filename,"w");
        fprintf(perf_file,"Performance Report on %s\n",func_name);
        fprintf(perf_file,"MPI Ranks,%d\n",NumProc());
        fprintf(perf_file,"Threads/MPI Rank,%d\n",NumThreads());
        fprintf(perf_file,"DEPTH,Operation,N,GFLOPs,GB,GB/S,t_avg,t_max,t_min,%%\n");
        fprintf(perf_file,"0,%s,100%%\n",aux);
    }
    DumpChildren(perf_file,1,avg_t);
#endif
}
void FunctionProfiler::DumpChildren(FILE* perf_file, int depth, long double ref_time){
    for(unsigned int i = 0;i<children.size();++i){
        const char * aux = children[i]->GetInfoString();
        if(MyID() == 0) fprintf(perf_file,"%d,%s,%.2Lf%%\n",depth,aux,children[i]->avg_t/ref_time * 100);
        children[i]->DumpChildren(perf_file,depth+1,ref_time);
    }
}

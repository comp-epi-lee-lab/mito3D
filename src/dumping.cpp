#include "dumping.h"

char* getOutfile(const char* out_folder, unsigned rep_id, const char* job_prefix)
{
    const char* seperator = "/";
    char rep[10];
    sprintf(rep, "%d", rep_id);
    char* out_file = (char*)malloc(sizeof(char) * MAX_CHAR);
    strcpy(out_file, out_folder);
    if (out_folder[strlen(out_folder) - 1] != *seperator)
    {
        strcat(out_file, seperator);
    }
    strcat(out_file, job_prefix);
    strcat(out_file, ".");
    strcat(out_file, rep);
    strcat(out_file, ".csv");
    return out_file;

}

char* getOutfile(const char* out_folder, const char* job_prefix)
{
    const char* seperator = "/";
    char* out_file = (char*)malloc(sizeof(char) * MAX_CHAR);
    strcpy(out_file, out_folder);
    if (out_folder[strlen(out_folder) - 1] != *seperator)
    {
        strcat(out_file, seperator);
    }
    strcat(out_file, job_prefix);
    strcat(out_file, ".csv");
    return out_file;

}

void dumpSingleChain(my_chain& chain, const char* out_folder, unsigned rep_id, const char* job_prefix)
{
    char* out_file = getOutfile(out_folder, rep_id, job_prefix);
    FILE* output = fopen(out_file, "w");
    if (output == NULL)
    {
        fprintf(stderr, "The output file can not be opened!\n");
        exit(1);
    }
    for (Node node : chain)
    {
        fprintf(output, "%f\t%f\t%f\n", node.x, node.y, node.z);
    }
    fclose(output);
}

void dumpSingleLigc(vector<pair<int,int>>& sim_ligc_sample, const char* out_folder, unsigned rep_id, const char* job_prefix)
{
    char* out_file = getOutfile(out_folder, rep_id, job_prefix);
    FILE* output = fopen(out_file, "w");
    if (output == NULL)
    {
        fprintf(stderr, "The output file can not be opened!\n");
        exit(1);
    }
    for (auto it = sim_ligc_sample.begin(); it != sim_ligc_sample.end(); it++){
        fprintf(output, "%d,%d\n", (*it).first, (*it).second);
    }         
    fclose(output);
}

void dumpEnsemble(my_ensemble& chains, const char* out_folder,unsigned rep_id, const char* job_prefix)
{
    auto n_samples = chains.size();
    char* out_file = getOutfile(out_folder, rep_id, job_prefix);
    FILE* output = fopen(out_file, "w");
    if (output == NULL)
    {
        fprintf(stderr, "The output file can not be opened!\n");
        exit(1);
    }

    for (unsigned i = 0; i != n_samples; ++i)
    {
        fprintf(output, "sample %d\n", i);
        for (Node node : chains[i])
        {
            fprintf(output, "%f\t%f\t%f\n", node.x, node.y, node.z);
        }
    }
    fclose(output);
}


void dumpEnsembleLigc(my_ligc& sim_ligc_outs, const char* out_folder, unsigned rep_id, const char* job_prefix)
{
    char* out_file = getOutfile(out_folder, rep_id, job_prefix);
    FILE* output = fopen(out_file, "w");
    if (output == NULL)
    {
        fprintf(stderr, "The output file can not be opened!\n");
        exit(1);
    }
    auto n_samples = sim_ligc_outs.size();

    for (unsigned i = 0; i != n_samples; ++i)
    {
        fprintf(output, "sample %d\n", i);
        for (auto pair_inter: sim_ligc_outs[i])
        {
            fprintf(output, "%d,%d\n", pair_inter.first, pair_inter.second);
        }
    }
    fclose(output);
}


void dumpEnsembleLigcWeight(my_ligc& sim_ligc_outs, vectord2d interMulti,
vectord2d weightsMulti, const char* out_folder,
unsigned rep_id, const char* job_prefix
)
{
    char* out_file = getOutfile(out_folder, rep_id, job_prefix);
    FILE* output = fopen(out_file, "w");
    if (output == NULL)
    {
        fprintf(stderr, "The output file can not be opened!\n");
        exit(1);
    }
    auto n_samples = sim_ligc_outs.size();

    for (unsigned i = 0; i != n_samples; ++i)
    {
        fprintf(output, "sample %d\n", i);
        double weight = 0;
        for (auto pair_inter: sim_ligc_outs[i])
        {
            weight += interMulti[pair_inter.first][pair_inter.second] * weightsMulti[pair_inter.first][pair_inter.second];
            fprintf(output, "%d,%d\n", pair_inter.first, pair_inter.second);
        }
        fprintf(output, "weight %f\n", weight);
    }
    fclose(output);
}


void makingHiC(my_ligc& sim_ligc_outs, map<pair<int,int>, int>& hic)
{
    auto n_samples = sim_ligc_outs.size();

    for (unsigned i = 0; i != n_samples; ++i)
    {
        for (auto pair_inter: sim_ligc_outs[i])
        {
            unsigned ii = std::min(pair_inter.first,pair_inter.second);
            unsigned jj = std::max(pair_inter.first,pair_inter.second);

            pair<int,int> key = make_pair(ii,jj);
            if (hic.find(key) == hic.end())
            {
                hic[key]=1;
            }else{
                hic[key]++;
            }
        }
    }
}


void dumpHiC(map<pair<int,int>, int>& hic, const char* out_folder, const char* job_prefix)
{
    char* out_file = getOutfile(out_folder, job_prefix);
    FILE* output = fopen(out_file, "w");
    if (output == NULL)
    {
        fprintf(stderr, "The output file can not be opened!\n");
        exit(1);
    }
    for (auto it = hic.begin(); it != hic.end(); it++)
    {
        if(it->first.second-it->first.first>1){
            fprintf(output, "%d,%d,%d\n", it->first.first, it->first.second, it->second);
        }
    }
    fclose(output);
}
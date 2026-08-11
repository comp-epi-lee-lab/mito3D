#ifndef SBIF_DUMPING_H
#define SBIF_DUMPING_H

#include <cstdio>
#include <cstring>
#include <string>
#include <iostream>
#include "loading.h"
#include "check.h"

char* getOutfile(const char* out_folder, unsigned rep_id, const char* job_prefix);
char* getOutfile(const char* out_folder, const char* job_prefix);

void dumpSingleChain(my_chain& chain, const char* out_folder, unsigned rep_id, const char* job_prefix);

void dumpSingleLigc(vector<pair<int,int>>& sim_ligc_sample, const char* out_folder, unsigned rep_id, const char* job_prefix);

void dumpEnsemble(my_ensemble& chains, const char* out_folder, unsigned rep_id, const char* job_prefix);

void dumpEnsembleLigc(my_ligc& sim_ligc_outs, const char* out_folder, unsigned rep_id, const char* job_prefix);

void dumpEnsembleLigcWeight(my_ligc& sim_ligc_outs, vectord2d interMulti, vectord2d weightsMulti, const char* out_folder, unsigned rep_id, const char* job_prefix);

void makingHiC(my_ligc& sim_ligc_outs, map<pair<int,int>, int>& hic);

void dumpHiC(map<pair<int,int>, int>& hic, const char* out_folder, const char* job_prefix);


#endif //SBIF_DUMPING_H

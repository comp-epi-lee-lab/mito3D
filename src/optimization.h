#ifndef SBIF_OPTIMIZATION_H
#define SBIF_OPTIMIZATION_H

#include <random>
#include <iostream>
#include <algorithm>
#include <math.h>
#include "loading.h"



bool acceptance(double& old_p, double& new_p);


indices getNextNodesEvenEnsembMulti(my_ensemble& chains, my_ensemble& candi, vectori3d& sim_ligcsMulti,
    const double diam, unsigned n_sphere, unsigned node_idx,
    unsigned pre_node_idx, const double clash_dist, const double ki_dist,
    unsigned head, unsigned tail, unsigned tailTotal, my_ensemble& FinalchainsMulti,
    unsigned n_nodes, bool confine, pair<string,vectord> volParam, bool loopCon);

indices getNextNodesEvenEnsembMulti(my_ensemble& chains, my_ensemble& candi, vectori3d& sim_ligcsMulti,
    const double diam, unsigned n_sphere, unsigned node_idx,
    unsigned pre_node_idx, const double clash_dist, const double ki_dist,
    unsigned head, unsigned tail, unsigned tailTotal, my_ensemble& FinalchainsMulti,
    unsigned n_nodes, bool confine, pair<string,vectord> volParam, bool loopCon, pair<int,vectord> activeCons);


indices getLastNodesLoop(my_ensemble& chains, my_ensemble& candi, vectori3d& sim_ligcsMulti,
    const double diam, unsigned n_sphere,
    const double clash_dist, const double ki_dist,
    unsigned head, unsigned tail, unsigned tailTotal, my_ensemble& FinalchainsMulti, unsigned n_nodes, bool confine, pair<string,vectord> volParam);

vectori calcuInitiFreqsMulti(vectori3d& sim_ligcsMulti, indices& total_valid_idx, indices& select_idx,
    unsigned head, unsigned tail, unsigned n_samples, unsigned n_nodesTotal, unsigned tailTotal);



void changeOrderInput(vectord2d& interMultiEns, vectord2d& weightsMultiEns, std::vector<int> chrOrder, vectori chrStartBead);

void changeOrderInputCircle(vectord2d& interMultiEns, vectord2d& weightsMultiEns, unsigned node_idx, unsigned tailTotal, unsigned n_nodes);

void changeOrderOutput(my_ensemble& FinalchainsMulti, std::vector<int> chrOrder, vectori chrStartBead);

void changeOrderOutputCircle(my_ensemble& FinalchainsMulti, unsigned node_idx, unsigned tailTotal, unsigned n_nodes);

void changeOrderOutputLigc(my_ligc& sim_lig_outs, std::vector<int> chrOrder, vectori chrStartBead);

void changeOrderOutputLigcCircle(my_ligc& sim_lig_outs, unsigned node_idx, unsigned tailTotal, unsigned n_nodes);


double calcuProbMulti(vectori& select_ligc, unsigned node_idx, unsigned head, unsigned tail,
    vectord2d& interMultiEns, vectord2d& weightsMultiEns, unsigned int chr_init);

double calcuNewProbMulti(vectori& select_ligc, vectori3d& sim_ligcsMulti, indices& total_valid_idx,
    indices& select_idx, unsigned node_idx, unsigned head, unsigned tail,
    unsigned old_select_idx, unsigned new_valid_idx, vectord2d& interMultiEns,
    vectord2d& weightsMultiEns, unsigned int chr_init);

my_ensemble mito3DLinear(vectord2d interMulti, vectord2d weightsMulti, unsigned n_samples, unsigned n_sphere,
    const double diam, const double clash_dist, const double ki_dist, unsigned max_trials,
    unsigned n_iter, my_ligc& sim_lig_out, vectori& chrStartBead, bool confine, pair<string,vectord> volParam);

//Without Constraints on location
my_ensemble mito3DCircle(vectord2d interMulti, vectord2d weightsMulti, unsigned n_samples, unsigned n_sphere,
    const double diam, const double clash_dist, const double ki_dist, unsigned max_trials,
    unsigned n_iter, my_ligc& sim_lig_out, vectori& chrStartBead, bool confine, pair<string,vectord> volParam);

#endif //SBIF_OPTIMIZATION_H


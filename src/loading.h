#ifndef SBIF_LOADING_H
#define SBIF_LOADING_H

#include <map>
#include <string>
#include <ctime>
#include <unistd.h>
#include "check.h"

#define MAX_CHAR 10000

string gen_random(const int len);

map<const string, unsigned long> getChrmLens(const char* chrmfile);


vectord2d readInterFiveCols(const char* inter_file, vectord2d& weights, const char* chrom,
    const char* chrmfile, unsigned start, unsigned long end, unsigned resolution);

vectord2d readInterFiveColsMulti(const char* inter_file, vectord2d& weights, int no_chr, vector<const char*> chromMulti,
    const char* chrmfile, vector<unsigned> startMulti, vector<unsigned long> endMulti, unsigned resolution);

void getInterNum(vectord2d& inter, unsigned n_samples, bool scaling = false, const unsigned scale_diagonal = 1);

#endif //SBIF_LOADING_H once

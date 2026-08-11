#include <cstdlib>
#include <cstring>
#include <cstdio>
#include <map>
#include <ctime>
#include <stdexcept>
#include "loading.h"

string gen_random(const int len) {
    static const char alphanum[] =
        "0123456789"
        "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
        "abcdefghijklmnopqrstuvwxyz";
    std::string tmp_s;
    tmp_s.reserve(len);

    for (int i = 0; i < len; ++i) {
        tmp_s += alphanum[rand() % (sizeof(alphanum) - 1)];
    }
    return tmp_s;
}

map<const string, unsigned long> getChrmLens(const char* chrmfile)
{
    map<const string, unsigned long> all_chrm_lens;
    FILE* file = fopen(chrmfile, "r");
    if (file == NULL)
    {
        fprintf(stderr, "The inputfile can not be opened!\n");
        exit(1);
    }
    char line[MAX_CHAR];
    char chrm_name[MAX_CHAR / 2];
    unsigned long chrm_length;
    while (1)
    {
        if (fgets(line, MAX_CHAR, file) == NULL) break;
        int num = sscanf(line, "%s %lu", chrm_name, &chrm_length);
        if (num != 2)
        {
            fprintf(stderr, "The chrmfile should have two columns, one represents names, the other represents sizes!\n");
            exit(1);
        }
        all_chrm_lens[chrm_name] = chrm_length;
    }
    fclose(file);
    return all_chrm_lens;
}


vectord2d readInterFiveCols(const char* inter_file, vectord2d& weights, const char* chrom,
    const char* chrmfile, unsigned start, unsigned long end, unsigned resolution)
{
    map<const string, unsigned long> all_chrm_lens = getChrmLens(chrmfile);
    unsigned long chrm_size = all_chrm_lens[chrom];
    std::logic_error error("The chromosome does not exist!");
    if (chrm_size <= 0) throw std::exception(error);
    assert((start >= 0) && (start < chrm_size));
    assert((end > 0) && (end <= chrm_size));
    unsigned long region_size = end - start;
    const unsigned bin_size = ((region_size % resolution == 0) ? (region_size / resolution) : (region_size / resolution + 1));
    const unsigned bin_start = start / resolution;
    vectord2d inter(bin_size, vectord(bin_size));
    FILE* file = fopen(inter_file, "r");
    if (file == NULL)
    {
        fprintf(stderr, "The interaction file can not be opened!\n");
        exit(1);
    }
    char line[MAX_CHAR];
    char chrm_name[50];
    unsigned int bin1;
    unsigned int bin2;
    double freq;
    double weight;
    while (1)
    {
        if (fgets(line, MAX_CHAR, file) == NULL) break;
        int num = sscanf(line, "%s %u %u %lf %lf", chrm_name, &bin1, &bin2, &freq, &weight);
        if (num != 5)
        {
            fprintf(stderr, "The interaction file should have five columns(chrm_name bin1 bin2 freq weight) !\n");
            exit(1);
        }
        if (strcmp(chrm_name, chrom) == 0)
        {
            bin1 = bin1 / resolution - bin_start;
            bin2 = bin2 / resolution - bin_start;
            if ((bin1 < 0) || (bin2 < 0)) continue;
            if ((bin1 >= bin_size) || (bin2 >= bin_size)) continue;
            if (weight < 0) continue;
            inter[bin1][bin2] = freq;
            inter[bin2][bin1] = freq;
            weights[bin1][bin2] = weight;
            weights[bin2][bin1] = weight;
        }
    }
    fclose(file);
    return inter;
}

// Reading multiple chains
vectord2d readInterFiveColsMulti(const char* inter_file, vectord2d& weights, int no_chr, vector<const char*> chromMulti,
    const char* chrmfile, vector<unsigned> startMulti, vector<unsigned long> endMulti, unsigned resolution)
{
    map<const string, unsigned long> all_chrm_lens = getChrmLens(chrmfile);
    unsigned bin_size=0;
    vector<unsigned> start_binMulti;
    for (int ii=0; ii<no_chr; ii++){
        const char* chrom = chromMulti[ii];
        unsigned start = startMulti[ii];
        unsigned long end = endMulti[ii];

        unsigned long chrm_size = all_chrm_lens[chrom];
        std::logic_error error("The chromosome does not exist!");
        if (chrm_size <= 0) throw std::exception(error);
        assert((start >= 0) && (start < chrm_size));
        assert((end > 0) && (end <= chrm_size));
        unsigned long region_size = end - start;
        const unsigned bin_start = start / resolution;
        start_binMulti.push_back(bin_size);
        bin_size += ((region_size % resolution == 0) ? (region_size / resolution) : (region_size / resolution + 1));
    }
    start_binMulti.push_back(startMulti[no_chr-1]/resolution+ bin_size);

    vectord2d interMulti(bin_size, vectord(bin_size));

    FILE* file = fopen(inter_file, "r");
    if (file == NULL)
    {
        fprintf(stderr, "The interaction file can not be opened!\n");
        exit(1);
    }
    char line[MAX_CHAR];
    char chrm_name1[50];
    char chrm_name2[50];
    unsigned long bin1;
    unsigned long bin2;
    double freq;
    double weight;

    while (1)
    {
        if (fgets(line, MAX_CHAR, file) == NULL) break;
        int num = sscanf(line, "%s %lu %s %lu %lf %lf", chrm_name1, &bin1, chrm_name2, &bin2, &freq, &weight);
        if (num != 6)
        {
            fprintf(stderr, "The interaction file should have six columns(chrm_name1 bin1 chrm_name2 bin2 freq weight) !\n");
            exit(1);
        }

        for (unsigned ii = 0 ; ii<no_chr; ii++){
            const char* chrom = chromMulti[ii];
            if ((strcmp(chrm_name1, chrom) == 0) & strcmp(chrm_name2, chrom) == 0)
            {
                unsigned start = startMulti[ii];
                unsigned bin_start = start_binMulti[ii];
                bin1 = bin1 / resolution + bin_start - start/resolution;
                bin2 = bin2 / resolution + bin_start - start/resolution;
            }
            if ((bin1<=start_binMulti[ii]) || (bin2<=start_binMulti[ii])) continue;
            if ((bin1>=start_binMulti[ii+1]) || (bin2>=start_binMulti[ii+1])) continue;
            if (weight < 0) continue;
            interMulti[bin1][bin2] = freq;
            interMulti[bin2][bin1] = freq;
            weights[bin1][bin2] = weight;
            weights[bin2][bin1] = weight;
            int num = sscanf(line, "%s %lu %s %lu %lf %lf", chrm_name1, &bin1, chrm_name2, &bin2, &freq, &weight);
        }

        for (unsigned ii = 0 ; ii<no_chr; ii++){
            const char* chrom1 = chromMulti[ii];
            for (unsigned jj = 0 ; jj<no_chr; jj++){
                const char* chrom2 = chromMulti[jj];
                if (strcmp(chrm_name1, chrm_name2) != 0){
                    if ((strcmp(chrm_name1, chrom1) == 0) & strcmp(chrm_name2, chrom2) == 0)
                    {
                        unsigned start = startMulti[ii];
                        unsigned bin_start = start_binMulti[ii];
                        bin1 = bin1 / resolution + bin_start - start/resolution;
                        start = startMulti[jj];
                        bin_start = start_binMulti[jj];
                        bin2 = bin2 / resolution + bin_start - start/resolution;
                    }
                }
                if ((bin1<=start_binMulti[ii]) || (bin2<=start_binMulti[jj])) continue;
                if ((bin1>=start_binMulti[ii+1]) || (bin2>=start_binMulti[jj+1])) continue;
                if (weight < 0) continue;
                interMulti[bin1][bin2] = freq;
                interMulti[bin2][bin1] = freq;
                weights[bin1][bin2] = weight;
                weights[bin2][bin1] = weight;
                int num = sscanf(line, "%s %lu %s %lu %lf %lf", chrm_name1, &bin1, chrm_name2, &bin2, &freq, &weight);
            }
        }
    }
    fclose(file);
    return interMulti;
}


void getInterNum(vectord2d& interMulti, unsigned n_samples, bool scaling, const unsigned scale_diagonal)
{
    if (scaling)
    {
        auto locus_size = interMulti.size();
        double diag_value = 0;
        unsigned num = 0;
        for (unsigned i = 0; i != locus_size - scale_diagonal; ++i)
        {
            diag_value += interMulti[i][i + scale_diagonal];
            if (interMulti[i][i + scale_diagonal] != 0) num += 1;
        }
        diag_value /= num;
        for (unsigned i = 0; i != locus_size; ++i)
        {
            for (unsigned j = 0; j != locus_size; ++j)
            {
                if (i == j)
                {
                    interMulti[i][j] = -1;
                    continue;
                }
                if (((i - j) == scale_diagonal) || ((j - i) == scale_diagonal))
                {
                    interMulti[i][j] = -1;
                    continue;
                }
                interMulti[i][j] = ((interMulti[i][j] > diag_value) ? diag_value : interMulti[i][j]);
                interMulti[i][j] = round(interMulti[i][j] / diag_value * n_samples);
            }
        }
    }
    else
    {
        auto locus_size = interMulti.size();
        for (unsigned i = 0; i != locus_size; ++i)
            for (unsigned j = 0; j != locus_size; ++j)
            {
                if (i == j)
                {
                    interMulti[i][j] = -1;
                    continue;
                }
                if (fabs(i - j) == 1)
                {
                    interMulti[i][j] = -1;
                    continue;
                }
                interMulti[i][j] = round(interMulti[i][j] * n_samples);
            }
    }
}

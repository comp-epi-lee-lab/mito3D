#ifndef SBIF_CHECK_H
#define SBIF_CHECK_H

#include <cmath>
#include <vector>
#include <cassert>
#include <iostream>
using namespace std;
typedef struct {
    double x;
    double y;
    double z;
} Node;

typedef vector<Node> my_chain;
typedef vector<my_chain> my_ensemble;
typedef vector<double> vectord;
typedef vector<unsigned> vectori;
typedef vector<vectord> vectord2d;
typedef vector<vectori> vectori2d;
typedef vector<vectori2d> vectori3d;
typedef vector<pair<unsigned, unsigned>> indices;
typedef vector<vector<pair<int,int>>> my_ligc;

#define PI 3.14159265358979

inline double calcuDist_gpu(const Node& node1, const Node& node2)
{
    return sqrt((node1.x - node2.x) * (node1.x - node2.x) + (node1.y - node2.y) * (node1.y - node2.y) + (node1.z - node2.z) * (node1.z - node2.z));
}
void checkClashMulti_gpu(my_chain& chain, Node& node1, unsigned idx, vectori& sim_ligc,
                    const double clash_dist, const double ki_dist, unsigned head, unsigned tail, unsigned tailTotal,
                    my_chain& chainMulti, unsigned n_nodes, bool confine, char volParamName,
                    vectord& volParamVal, bool loopCon, int& flagAccept);

void checkClashMulti_gpu(my_chain& chain, Node& node1, unsigned idx, vectori& sim_ligc,
                    const double clash_dist, const double ki_dist, unsigned head, unsigned tail, unsigned tailTotal,
                    my_chain& chainMulti, unsigned n_nodes, bool confine, char volParamName,
                    vectord& volParamVal, bool loopCon, int& flagAccept, int consId, vectord& condParam);


inline double calcuDist(const Node& node1, const Node& node2)
{
    return sqrt((node1.x - node2.x) * (node1.x - node2.x) + (node1.y - node2.y) * (node1.y - node2.y) + (node1.z - node2.z) * (node1.z - node2.z));
}

inline double getDiam(const unsigned resolution, const double fiber_density)
{
    return pow(resolution / fiber_density * 6 / PI, (1.0 / 3));
}

inline double poisson_pmf(const double k, const double lambda)
{
    return exp(k * log(lambda) - lgamma(k + 1.0) - lambda);
}

bool checkSphere(Node& node1, const double radius);

bool checkCapsule(Node& node1, const double length, const double radius);

bool checkClashMulti(my_chain& chain, Node& node1, unsigned idx, vectori& sim_ligc,
    const double clash_dist, const double ki_dist, unsigned head, unsigned tail, unsigned tailTotal, my_chain& chainMulti,
    unsigned n_nodes, bool confine, pair<string,vectord> volParam, bool loopCon);

bool checkClashInit(my_chain& chain, Node& node1, const double clash_dist, unsigned tailTotal, vectori& sim_ligc, const double ki_dist, bool confine, pair<string,vectord> volParam);

bool checkClashLoop(my_chain& chains, Node& node1, unsigned head, unsigned tail, unsigned n_nodes, unsigned idx, const double clash_dist);

bool checkClashConst(unsigned idx, Node& node1, int consId, vectord& condParam, const double diam);


#endif //SBIF_CHECK_H


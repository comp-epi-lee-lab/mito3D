#include "check.h"


bool checkSphere(Node& node1, const double radius)
{
    Node origin = { 0.0,0.0,0.0 };
    double dist = calcuDist(node1, origin);
    return (dist > radius);
}

bool checkCapsule(Node& node1, const double length, const double radius)
{
    if (node1.z>=length/2)
    {
        Node origin = { 0.0,0.0,length/2 };
        double dist = calcuDist(node1, origin);
        return (dist > radius);
    }
    else if (node1.z<=-length/2){
        Node origin = { 0.0,0.0,-length/2 };
        double dist = calcuDist(node1, origin);
        return (dist > radius);
    } else{
        Node origin = { 0.0,0.0,node1.z};
        double dist = calcuDist(node1, origin);
        return (dist > radius);
    }
}

void checkClashMulti_gpu(my_chain& chain, Node& node1, unsigned idx, vectori& sim_ligc,
                    const double clash_dist, const double ki_dist, unsigned head, unsigned tail, unsigned tailTotal,
                    my_chain& chainMulti, unsigned n_nodes, bool confine, char volParamName, vectord& volParamVal,
                    bool loopCon, int& flagAccept)
{
    
    int flag = 1;
    if(confine)
    {
        if (volParamName=='s')
        {
            if (checkSphere(node1,volParamVal[0]))
            {
                flag=0;
            }
        }
        if (volParamName=='c')
        {
            if (checkCapsule(node1,volParamVal[0],volParamVal[1]))
            {
                flag=0;
            }
        }
    }
    if(loopCon)
    {
        if (checkClashLoop(chain, node1, head, tail, n_nodes, idx, clash_dist))
        {
            flag=0;
        }
    }

    for (unsigned i = 0; i < tailTotal; i++)
    {
        double dist = calcuDist_gpu(node1, chainMulti[i]);
        if (dist < clash_dist)
        {
            flag=0;
        }else{
            sim_ligc[i] = (dist <= ki_dist) ? 1 : 0;
        }
    }

    for (unsigned i = head; i < tail; ++i)
    {
        if (i == idx) continue;
        if (i == idx - 1) continue;
        if (i == idx + 1) continue;
        double dist = calcuDist_gpu(node1, chain[i]);
        if (dist < clash_dist)
        {
            flag=0;
        }else{
            sim_ligc[tailTotal+i] = (dist <= ki_dist) ? 1 : 0;
        }
    }
    flagAccept = flag;
}


void checkClashMulti_gpu(my_chain& chain, Node& node1, unsigned idx, vectori& sim_ligc,
                    const double clash_dist, const double ki_dist, unsigned head, unsigned tail, unsigned tailTotal,
                    my_chain& chainMulti, unsigned n_nodes, bool confine, char volParamName,
                    vectord& volParamVal, bool loopCon, int& flagAccept, int consId, vectord& condParam)
{
    int flag = 1;
    if(confine)
    {
        if (volParamName=='s')
        {
            if (checkSphere(node1,volParamVal[0]))
            {
                flag=0;
            }
        }
        if (volParamName=='c')
        {
            if (checkCapsule(node1,volParamVal[0],volParamVal[1]))
            {
                flag=0;
            }
        }
    }
    if(loopCon)
    {
        if (checkClashLoop(chain, node1, head, tail, n_nodes, idx, clash_dist))
        {
            flag=0;
        }
    }

    if (checkClashConst(idx, node1, consId, condParam, clash_dist))
    {
            flag=0;
    }

    for (unsigned i = 0; i < tailTotal; i++)
    {
        double dist = calcuDist_gpu(node1, chainMulti[i]);
        if (dist < clash_dist)
        {
            flag=0;
        }else{
            sim_ligc[i] = (dist <= ki_dist) ? 1 : 0;
        }
    }

    for (unsigned i = head; i < tail; ++i)
    {
        if (i == idx) continue;
        if (i == idx - 1) continue;
        if (i == idx + 1) continue;
        double dist = calcuDist_gpu(node1, chain[i]);
        if (dist < clash_dist)
        {
            flag=0;
        }else{
            sim_ligc[tailTotal+i] = (dist <= ki_dist) ? 1 : 0;
        }
    }
    flagAccept = flag;
}



bool checkClashMulti(my_chain& chain, Node& node1, unsigned idx, vectori& sim_ligc,
                    const double clash_dist, const double ki_dist, unsigned head, unsigned tail, unsigned tailTotal,
                    my_chain& chainMulti, unsigned n_nodes, bool confine, pair<string,vectord> volParam, bool loopCon)
{
    
    if(confine)
    {
        if (volParam.first=="sphere")
        {
            if (checkSphere(node1,volParam.second[0]))
            {
                return false;
            }
        }
        if (volParam.first=="capsule")
        {
            if (checkCapsule(node1,volParam.second[0],volParam.second[1]))
            {
                return false;
            }
        }
    }
    if(loopCon)
    {
        if (checkClashLoop(chain, node1, head, tail, n_nodes, idx, clash_dist))
        {
            return false;
        }
    }
    for (unsigned i = 0; i < tailTotal; i++)
    {
        double dist = calcuDist_gpu(node1, chainMulti[i]);
        if (dist < clash_dist)
        {
            return false; 
        }
        sim_ligc[i] = (dist <= ki_dist) ? 1 : 0;
    }

    for (unsigned i = head; i < tail; ++i)

    {
        if (i == idx) continue;
        if (i == idx - 1) continue;
        if (i == idx + 1) continue;
        double dist = calcuDist(node1, chain[i]);
        if (dist < clash_dist)
        {
            return false;
        }
        sim_ligc[tailTotal+i] = (dist <= ki_dist) ? 1 : 0;
    }
    return true;
}



bool checkClashInit(my_chain& chain, Node& node1, const double clash_dist, unsigned tailTotal,
                    vectori& sim_ligc, const double ki_dist, bool confine, pair<string,vectord> volParam)
{
    if(confine)
    {
        if (volParam.first=="sphere")
        {
            if (checkSphere(node1,volParam.second[0]))
            {
                return false;
            }
        }
        if (volParam.first=="capsule")
        {
            if (checkCapsule(node1,volParam.second[0],volParam.second[1]))
            {
                return false;
            }
        }
    }

    for (unsigned i = 0; i < tailTotal; i++)
    {
        double dist = calcuDist(node1, chain[i]);
        if (dist < clash_dist)
        {
	    return false;
        }
        sim_ligc[i] = (dist <= ki_dist) ? 1 : 0;
    }
    return true;
}


bool checkClashLoop(my_chain& chain, Node& node1, unsigned head, unsigned tail, unsigned n_nodes, unsigned idx, const double clash_dist)
{
    unsigned rem = n_nodes - (tail-head);
    double dist;
    
    if (idx==tail)
    {
        dist = calcuDist_gpu(node1, chain[head]);
    }else{
        dist = calcuDist_gpu(node1, chain[tail-1]);
    }
    if (dist>rem*clash_dist)
    {
        return true;
    }
    return false;
}


bool checkClashConst(unsigned idx, Node& node1, int consId, vectord& condParam, const double diam)
{
    double zMinCons = condParam[0];
    double zMaxCons = condParam[1];
    double disCons = fabs(idx-consId)*diam;
    double disActualCons = std::min(fabs(node1.z-zMinCons),fabs(node1.z-zMaxCons));

    if ((node1.z>zMinCons && node1.z<zMaxCons) || (disCons>disActualCons)){
        return false;
    }
    return true;
}

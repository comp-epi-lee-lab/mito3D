#include "optimization.h"

//Finding next nodes in the chain
//Getting all ensemble and candidate nodes, connection between candidate nodes and ensemble
//Using bead dia, number of cand, the id of adding node, the id of previous node, clash_dis: here is as same as dia
//Knockin distance and having head and tail id

indices getNextNodesEvenEnsembMulti(my_ensemble& chains, my_ensemble& candi, vectori3d& sim_ligcsMulti,
    const double diam, unsigned n_sphere, unsigned node_idx,
    unsigned pre_node_idx, const double clash_dist, const double ki_dist,
    unsigned head, unsigned tail, unsigned tailTotal, my_ensemble& FinalchainsMulti,
    unsigned n_nodes, bool confine, pair<string,vectord> volParam, bool loopCon)
{
    // number of sample that we want
    auto n_samples = chains.size();
    double offset = 2.0 / n_sphere;
    double increment = PI * (3.0 - sqrt(5.0));
    double x, y, z, r, phi;
    indices total_valid_idx(0);
    std::vector<int> flagAccept(n_samples*n_sphere,0);
    char volParamName=volParam.first[0];
    vectord volParamVal=volParam.second;
    for (unsigned j = 0; j < n_samples*n_sphere; ++j)
    {
        int k = j/n_sphere;
        int i = j%n_sphere;
        y = ((i * offset) - 1) + (offset / 2);
        r = sqrt(1 - pow(y, 2));
        phi = (i % n_sphere) * increment;
        x = cos(phi) * r;
        z = sin(phi) * r;
        candi[k][i].x = x * diam + chains[k][pre_node_idx].x;
        candi[k][i].y = y * diam + chains[k][pre_node_idx].y;
        candi[k][i].z = z * diam + chains[k][pre_node_idx].z;
        checkClashMulti_gpu(chains[k], candi[k][i], node_idx, sim_ligcsMulti[k][i],
            clash_dist, ki_dist, head, tail, tailTotal, FinalchainsMulti[k], n_nodes,
            confine, volParamName, volParamVal, loopCon, flagAccept[k*n_sphere+i]);
    }
    for (unsigned k = 0; k < n_samples; ++k)
        for (unsigned i = 0; i < n_sphere; ++i)
        {
            if (flagAccept[k*n_sphere+i]==1)
            {
                total_valid_idx.push_back(pair<unsigned, unsigned>(k, i));
            }
        }
    return total_valid_idx;
}

indices getNextNodesEvenEnsembMulti(my_ensemble& chains, my_ensemble& candi, vectori3d& sim_ligcsMulti,
    const double diam, unsigned n_sphere, unsigned node_idx,
    unsigned pre_node_idx, const double clash_dist, const double ki_dist,
    unsigned head, unsigned tail, unsigned tailTotal, my_ensemble& FinalchainsMulti,
    unsigned n_nodes, bool confine, pair<string,vectord> volParam,
    bool loopCon, pair<int,vectord> activeCons)
{
    auto n_samples = chains.size();
    double offset = 2.0 / n_sphere;
    double increment = PI * (3.0 - sqrt(5.0));
    double x, y, z, r, phi;
    indices total_valid_idx(0);
    std::vector<int> flagAccept(n_samples*n_sphere,0);
    int consId = activeCons.first;
    vectord condParam = activeCons.second;
    char volParamName=volParam.first[0];
    vectord volParamVal=volParam.second;
    for (unsigned j = 0; j < n_samples*n_sphere; ++j)
    {
        int k = j/n_sphere;
        int i = j%n_sphere;

        y = ((i * offset) - 1) + (offset / 2);
        r = sqrt(1 - pow(y, 2));
        phi = (i % n_sphere) * increment;
        x = cos(phi) * r;
        z = sin(phi) * r;
        candi[k][i].x = x * diam + chains[k][pre_node_idx].x;
        candi[k][i].y = y * diam + chains[k][pre_node_idx].y;
        candi[k][i].z = z * diam + chains[k][pre_node_idx].z;

        checkClashMulti_gpu(chains[k], candi[k][i], node_idx, sim_ligcsMulti[k][i],
            clash_dist, ki_dist, head, tail, tailTotal, FinalchainsMulti[k],
            n_nodes, confine, volParamName, volParamVal, loopCon, flagAccept[k*n_sphere+i],
            consId, condParam);
    }

    for (unsigned k = 0; k < n_samples; ++k)
        for (unsigned i = 0; i < n_sphere; ++i)
        {
            if (flagAccept[k*n_sphere+i]==1)
            {
                total_valid_idx.push_back(pair<unsigned, unsigned>(k, i));
            }
        }
    return total_valid_idx;
}


indices getLastNodesLoop(my_ensemble& chains, my_ensemble& candi, vectori3d& sim_ligcsMulti,
    const double diam, unsigned n_sphere,const double clash_dist, const double ki_dist,
    unsigned head, unsigned tail, unsigned tailTotal, my_ensemble& FinalchainsMulti,
    unsigned n_nodes, bool confine, pair<string,vectord> volParam)
{
    // number of sample that we want
    auto n_samples = chains.size();

    double phi;
    indices total_valid_idx(0);

    unsigned node_idx;
    unsigned pre_node_idx1;
    unsigned pre_node_idx2;
    if (head==0)
    {
        node_idx = tail;
        pre_node_idx1 = tail-1;
        pre_node_idx2 = head;
    }else{
        node_idx = 0;
        pre_node_idx1 = 1;
        pre_node_idx2 = tail-1;
    }

    for (unsigned k = 0; k < n_samples; ++k)
    {
        //Finding vectors in the surface which has same distance from both nodes
        double a = chains[k][pre_node_idx1].x - chains[k][pre_node_idx2].x;
        double b = chains[k][pre_node_idx1].y - chains[k][pre_node_idx2].y;
        double c = chains[k][pre_node_idx1].z - chains[k][pre_node_idx2].z;
        double x0 = (chains[k][pre_node_idx1].x + chains[k][pre_node_idx2].x)/2;
        double y0 = (chains[k][pre_node_idx1].y + chains[k][pre_node_idx2].y)/2;
        double z0 = (chains[k][pre_node_idx1].z + chains[k][pre_node_idx2].z)/2;
        double d = a*x0 + b*y0 + c*z0;
        Node v1 = {0-x0,0-y0,d/c-z0};

        if (c==0){
            v1 = {d/a-x0,0-y0,0-z0};
            if(a==0){
                v1 = {0-x0,d/b-y0,0-z0};
            }
        }

        double lastDis = calcuDist({a,b,c},{0,0,0});
        double desDis = sqrt(diam*diam-lastDis*lastDis/4);
        double v1Mag = calcuDist(v1, {0,0,0});

        v1.x = v1.x/v1Mag*desDis;
        v1.y = v1.y/v1Mag*desDis;
        v1.z = v1.z/v1Mag*desDis;

        a = a/lastDis;
        b = b/lastDis;
        c = c/lastDis;

        for (unsigned i = 0; i < n_sphere; ++i)
        {
            
            phi = (i / (double)n_sphere) * 2 * PI;
            double cos_theta = cos(phi);
            double sin_theta = sin(phi);
            candi[k][i].x = x0 + ((cos_theta + a*a * (1 - cos_theta))*v1.x+
                                (a * b * (1 - cos_theta) - c * sin_theta)*v1.y+
                                (a * c * (1 - cos_theta) + b * sin_theta)*v1.z);
            
            candi[k][i].y = y0 + ((b * a * (1 - cos_theta) + c * sin_theta)*v1.x +
                                (cos_theta + b*b * (1 - cos_theta))*v1.y + 
                                (b * c * (1 - cos_theta) - a * sin_theta)*v1.z);

            candi[k][i].z = z0 + ((c * a * (1 - cos_theta) - b * sin_theta)*v1.x+
                                (c * b * (1 - cos_theta) + a * sin_theta)*v1.y+
                                (cos_theta + c*c * (1 - cos_theta))*v1.z);

            if (checkClashMulti(chains[k], candi[k][i], node_idx, sim_ligcsMulti[k][i],
                clash_dist, ki_dist, head, tail, tailTotal, FinalchainsMulti[k], n_nodes, confine, volParam, true))
            {
                total_valid_idx.push_back(pair<unsigned, unsigned>(k, i));
            }
        }
    }
    return total_valid_idx;
}

vectori calcuInitiFreqsMulti(vectori3d& sim_ligcsMulti, indices& total_valid_idx, indices& select_idx,
    unsigned head, unsigned tail, unsigned n_samples, unsigned n_nodesTotal, unsigned tailTotal)
{
    assert(sim_ligcsMulti.size() == n_samples);
    assert(sim_ligcsMulti[0][0].size() == n_nodesTotal);
    auto n_valid = (unsigned)total_valid_idx.size();
    random_device rd;
    mt19937 eng(rd());
    uniform_int_distribution<unsigned> select(0, n_valid - 1);
    vectori select_ligc(n_nodesTotal, 0);

    for (unsigned i = 0; i < n_samples; ++i)
    {
        unsigned idx = select(eng);
        select_idx[i] = total_valid_idx[idx];

        for (unsigned j = 0; j < tailTotal; j++)
            select_ligc[j] += sim_ligcsMulti[total_valid_idx[idx].first][total_valid_idx[idx].second][j];
        
        for (unsigned j = head; j < tail; ++j)
            select_ligc[tailTotal+j] += sim_ligcsMulti[total_valid_idx[idx].first][total_valid_idx[idx].second][tailTotal+j];
    }
    return select_ligc;
}


bool acceptance(double& old_p, double& new_p)
{
    return new_p >= old_p;
}



double calcuProbMulti(vectori& select_ligc, unsigned node_idx, unsigned head, unsigned tail,
    vectord2d& interMultiEns, vectord2d& weightsMultiEns, unsigned int chr_init)
{
    double p = 0;
    for (unsigned i = head; i < tail; ++i)
    {
        if (interMultiEns[chr_init+node_idx][chr_init+i] == 0) continue;
        if (i == node_idx) continue;
        if (i == node_idx + 1) continue;
        if (i == node_idx - 1) continue;
        p += log(poisson_pmf(select_ligc[chr_init+i], interMultiEns[chr_init+node_idx][chr_init+i])) * weightsMultiEns[chr_init+node_idx][chr_init+i];
    }
    for (unsigned i = 0; i < chr_init; i++)
    {
        if (interMultiEns[chr_init+node_idx][i] == 0) continue;
        p += log(poisson_pmf(select_ligc[i], interMultiEns[chr_init+node_idx][i])) * weightsMultiEns[chr_init+node_idx][i];
    }
    return p;
}

double calcuNewProbMulti(vectori& select_ligc, vectori3d& sim_ligcsMulti, indices& total_valid_idx,
    indices& select_idx, unsigned node_idx, unsigned head, unsigned tail,
    unsigned old_select_idx, unsigned new_valid_idx, vectord2d& interMultiEns,
    vectord2d& weightsMultiEns, unsigned int chr_init)
{
    double p = 0;
    for (unsigned i = head; i < tail; ++i)
    {
        if (interMultiEns[chr_init+node_idx][chr_init+i] == 0) continue;
        if (i == node_idx) continue;
        if (i == node_idx + 1) continue;
        if (i == node_idx - 1) continue;
        unsigned new_num = select_ligc[chr_init+i] - sim_ligcsMulti[select_idx[old_select_idx].first][select_idx[old_select_idx].second][chr_init+i];
        new_num += sim_ligcsMulti[total_valid_idx[new_valid_idx].first][total_valid_idx[new_valid_idx].second][chr_init+i];
        p += log(poisson_pmf(new_num, interMultiEns[chr_init+node_idx][chr_init+i])) * weightsMultiEns[chr_init+node_idx][chr_init+i];
    }

    for (unsigned i = 0; i < chr_init; i++)
    {
        if (interMultiEns[chr_init+node_idx][i] == 0) continue;

        unsigned new_num = select_ligc[i] - sim_ligcsMulti[select_idx[old_select_idx].first][select_idx[old_select_idx].second][i];
        new_num += sim_ligcsMulti[total_valid_idx[new_valid_idx].first][total_valid_idx[new_valid_idx].second][i];
        p += log(poisson_pmf(new_num, interMultiEns[chr_init+node_idx][i])) * weightsMultiEns[chr_init+node_idx][i];
    }

    return p;
}

void changeOrderInput(vectord2d& interMultiEns, vectord2d& weightsMultiEns, std::vector<int> chrOrder, vectori chrStartBead)
{
    auto n_chrs = (unsigned)chrStartBead.size()-1;
    auto n_nodesTotal = (unsigned)interMultiEns.size();
    vectord2d interMultiTemp (n_nodesTotal, vectord(n_nodesTotal));
    vectord2d weightsMultiTemp (n_nodesTotal, vectord(n_nodesTotal));
    int startPoint = 0;
    for (int ii=0; ii<n_chrs; ii++)
    {
        int chosenChrii = chrOrder[ii];
        int chrSizeii = chrStartBead[chosenChrii+1] - chrStartBead[chosenChrii];
        for (int jj = 0; jj<chrSizeii; jj++)
        {
            for (int kk = 0; kk<chrSizeii; kk++)
            {
                interMultiTemp[startPoint+jj][startPoint+kk] = interMultiEns[chrStartBead[chosenChrii]+jj][chrStartBead[chosenChrii]+kk];
                weightsMultiTemp[startPoint+jj][startPoint+kk] = weightsMultiEns[chrStartBead[chosenChrii]+jj][chrStartBead[chosenChrii]+kk];
            }
        }
        startPoint += chrSizeii;
    }

    int startPointX = 0;
    int startPointY = 0;

    for (int ii=0; ii<n_chrs; ii++)
    {
        int chosenChrii = chrOrder[ii];
        int chrSizeii = chrStartBead[chosenChrii+1] - chrStartBead[chosenChrii];
        startPointY = startPointX+chrSizeii;
        for (int jj=ii+1; jj<n_chrs; jj++)
        {
            int chosenChrjj = chrOrder[jj];
            int chrSizejj = chrStartBead[chosenChrjj+1] - chrStartBead[chosenChrjj];
            for (int kk = 0; kk<chrSizeii; kk++)
            {
                for (int ll = 0; ll<chrSizejj; ll++)
                {
                    interMultiTemp[startPointX+kk][startPointY+ll] = interMultiEns[chrStartBead[chosenChrii]+kk][chrStartBead[chosenChrjj]+ll];
                    interMultiTemp[startPointY+ll][startPointX+kk] = interMultiTemp[startPointX+kk][startPointY+ll];
                    weightsMultiTemp[startPointX+kk][startPointY+ll] = weightsMultiEns[chrStartBead[chosenChrii]+kk][chrStartBead[chosenChrjj]+ll];
                    weightsMultiTemp[startPointY+ll][startPointX+kk] = weightsMultiTemp[startPointX+kk][startPointY+ll];
                }
            }
            startPointY += chrSizejj;

        }
        startPointX += chrSizeii;
 
    }

    interMultiEns = interMultiTemp;
    weightsMultiEns = weightsMultiTemp;
}

void changeOrderInputCircle(vectord2d& interMultiEns, vectord2d& weightsMultiEns, unsigned node_idx, unsigned tailTotal, unsigned n_nodes)
{
    int start = tailTotal;
    int end = n_nodes + tailTotal;
    // cout<<"end: "<<end<<" start: "<<start<<endl;
    vectord2d interMultiTemp (n_nodes, vectord(n_nodes));
    vectord2d weightsMultiTemp (n_nodes, vectord(n_nodes));

    for (int ii=0; ii<n_nodes-node_idx; ii++)
    {
        for (int jj=ii; jj<n_nodes-node_idx; jj++)
        {
            // cout<<ii<<","<<jj<<","<<start+node_idx+ii<<","<<start+node_idx+jj<<endl;
            interMultiTemp[ii][jj] = interMultiEns[start+node_idx+ii][start+node_idx+jj];
            weightsMultiTemp[ii][jj] = weightsMultiEns[start+node_idx+ii][start+node_idx+jj];
            interMultiTemp[jj][ii] = interMultiTemp[ii][jj];
            weightsMultiTemp[jj][ii] = weightsMultiTemp[ii][jj];
        }
    }


    for (int ii=n_nodes-node_idx; ii<n_nodes; ii++)
    {
        for (int jj=ii; jj<n_nodes; jj++)
        {
            // cout<<ii<<","<<jj<<","<<start+node_idx-n_nodes+ii<<","<<start+node_idx-n_nodes+jj<<endl;
            interMultiTemp[ii][jj] = interMultiEns[start+node_idx-n_nodes+ii][start+node_idx-n_nodes+jj];
            weightsMultiTemp[ii][jj] = weightsMultiEns[start+node_idx-n_nodes+ii][start+node_idx-n_nodes+jj];
            interMultiTemp[jj][ii] = interMultiTemp[ii][jj];
            weightsMultiTemp[jj][ii] = weightsMultiTemp[ii][jj];
        }
    }

    for (int ii=0; ii<n_nodes-node_idx; ii++)
    {
        for (int jj=n_nodes-node_idx; jj<n_nodes; jj++)
        {
            interMultiTemp[ii][jj] = interMultiEns[start+node_idx+ii][start+node_idx-n_nodes+jj];
            weightsMultiTemp[ii][jj] = weightsMultiEns[start+node_idx+ii][start+node_idx-n_nodes+jj];
            interMultiTemp[jj][ii] = interMultiTemp[ii][jj];
            weightsMultiTemp[jj][ii] = weightsMultiTemp[ii][jj];
        }
    }

    for (int ii=0; ii<n_nodes; ii++)
    {
        for (int jj=ii; jj<n_nodes; jj++)
        {
            interMultiEns[start+ii][start+jj] = interMultiTemp[ii][jj];
            interMultiEns[start+jj][start+ii] = interMultiEns[start+ii][start+jj];
            weightsMultiEns[start+ii][start+jj] = weightsMultiTemp[ii][jj];
            weightsMultiEns[start+jj][start+ii] = weightsMultiEns[start+ii][start+jj];
        }
    }

}

void changeOrderOutput(my_ensemble& FinalchainsMulti, std::vector<int> chrOrder, vectori chrStartBead)
{
    my_ensemble temp = FinalchainsMulti;
    int n_samples = FinalchainsMulti.size();
    for (int ii=0; ii<n_samples; ii++)
    {
        int counter = 0;
        int n_chrs= chrOrder.size();
        for (int jj = 0; jj<n_chrs; jj++)
        {
            int chosenChr = chrOrder[jj];
            int chrSize = chrStartBead[chosenChr+1] - chrStartBead[chosenChr];
            for (int kk = chrStartBead[chosenChr]; kk<chrStartBead[chosenChr+1]; kk++)
            {
                temp[ii][kk] = FinalchainsMulti[ii][counter];
                counter++;
            }
        }
    }
    FinalchainsMulti = temp;
}

void changeOrderOutputCircle(my_ensemble& chainsMulti, unsigned node_idx, unsigned tailTotal, unsigned n_nodes)
{
    my_ensemble temp = chainsMulti;
    int n_samples = chainsMulti.size();
    for (int ii=0; ii<n_samples; ii++)
    {
        int counter = 0;
        for (int jj = node_idx; jj<n_nodes; jj++)
        {
            temp[ii][jj] = chainsMulti[ii][counter];
            counter++;
        }
        for (int jj = 0; jj<node_idx; jj++)
        {
            temp[ii][jj] = chainsMulti[ii][counter];
            counter++;
        }
    }
    chainsMulti = temp;
}

void changeOrderOutputLigc(my_ligc& sim_lig_outs, std::vector<int> chrOrder, vectori chrStartBead)
{
    my_ligc temp = sim_lig_outs;
    auto n_samples = sim_lig_outs.size();
    auto n_chrs = (unsigned)chrStartBead.size()-1;
    std::map<int,int> beadId;
    int counter = 0;
    for (int jj=0; jj<n_chrs; jj++)
    {
        int chosenChrjj = chrOrder[jj];
        int chrSizejj = chrStartBead[chosenChrjj+1] - chrStartBead[chosenChrjj];
        for (int kk = 0; kk<chrSizejj; kk++)
        {
            beadId[counter] = chrStartBead[chosenChrjj] + kk;
            counter++;
        }
    }
    
    for (int ii=0; ii<n_samples; ii++)
    {
        for (auto& x :sim_lig_outs[ii])
        {
            int oldi = x.first;
            int oldj = x.second;
            x.first = beadId[oldi];
            x.second = beadId[oldj];
        }
    }

}

void changeOrderOutputLigcCircle(my_ligc& sim_lig_outs, unsigned node_idx, unsigned tailTotal, unsigned n_nodes)
{
    my_ligc temp = sim_lig_outs;
    auto n_samples = sim_lig_outs.size();
    std::map<int,int> beadId;
    int counter = tailTotal;
    for (int jj = node_idx; jj<n_nodes; jj++)
    {
        beadId[counter] = tailTotal+jj;
        counter++;
    }
    for (int jj = 0; jj<node_idx; jj++)
    {
        beadId[counter] = tailTotal+jj;
        counter++;
    }
 
    for (int ii=0; ii<n_samples; ii++)
    {
        for (auto& x :sim_lig_outs[ii])
        {
            int oldi = x.first;
            int oldj = x.second;
            if (oldi>=tailTotal)
            {
                x.first = beadId[oldi];
            }
            if (oldj>=tailTotal)
            {
                x.second = beadId[oldj];
            }
        }
    }

}


my_ensemble mito3DLinear(vectord2d interMulti, vectord2d weightsMulti, unsigned n_samples, unsigned n_sphere,
    const double diam, const double clash_dist, const double ki_dist, unsigned max_trials,
    unsigned n_iter, my_ligc& sim_lig_outs, vectori& chrStartBead, bool confine, pair<string,vectord> volParam)
{
    
    auto n_chrs = (unsigned)chrStartBead.size()-1;
    std::vector<int> chrOrder;
    for (int ii=0; ii<n_chrs; ii++){
        chrOrder.push_back(ii);
    }

    random_device rd;
    mt19937 eng(rd());
    uniform_int_distribution<unsigned> direc(0, 1);
    uniform_int_distribution<unsigned> pick_select_idx(0, n_samples - 1);
    uniform_real_distribution<double> pick_init(-20*diam,20*diam);

    

    std::shuffle(chrOrder.begin(),chrOrder.end(), eng);

    
    vectord2d interMultiEns = interMulti;    
    vectord2d weightsMultiEns = weightsMulti;
    changeOrderInput(interMultiEns, weightsMultiEns, chrOrder, chrStartBead);
    
    auto n_nodesTotal = (unsigned)interMultiEns.size();

    Node initi_node = { 0,0,0 };
    char volParamName=volParam.first[0];
    //std::cout<<volParamName<<std::endl;
    if (volParamName=='c')
    {
        std::uniform_real_distribution<double> uni(0.0, 1.0);

        vectord volParamVal=volParam.second;
        double capLen = volParamVal[0]-diam;
        double halfL = capLen/2;
        double capRad = volParamVal[1]-diam;

        double x = (uni(eng) * 2.0 - 1.0) * capRad;
        double y = (uni(eng) * 2.0 - 1.0) * capRad;
        double z = (uni(eng) * 2.0 - 1.0) * (halfL + capRad);

        initi_node = {x, y, z};
    }

    my_ensemble empty_chains(0);
    indices total_valid_idx;
    vectori select_ligc;
    unsigned n_trials = 0;
    unsigned count = 0;
    unsigned headTotal = 0;
    unsigned tailTotal = 0;
    unsigned init_idx, dir_idx, node_idx, pre_node_idx;
    unsigned old_select_idx, new_valid_idx;
    bool shiftFlag;
    bool validFlag;
    vectord final_p;
    while (n_trials < max_trials)
    {
        my_ensemble FinalchainsMultiOld(n_samples, my_chain(n_nodesTotal, initi_node));
        my_ensemble FinalchainsMultiNew(n_samples, my_chain(n_nodesTotal, initi_node));
        vector <vector<pair<int,int>>> sim_lig_vec_old(n_samples);
        vector <vector<pair<int,int>>> sim_lig_vec_new(n_samples);
        vectori3d sim_ligcsMulti(n_samples, vectori2d(n_sphere, vectori(n_nodesTotal)));
        indices select_idx(n_samples);
        double old_p, new_p;

        shiftFlag = true;
        validFlag = true;

        for (int chosenChr_id = 0; chosenChr_id<n_chrs; chosenChr_id++)
        {
            unsigned head = 0;
            unsigned tail = 0;
            unsigned chosenChr = chrOrder[chosenChr_id];
            unsigned n_nodes = chrStartBead[chosenChr+1] - chrStartBead[chosenChr];

            uniform_int_distribution<unsigned> pick_node(0, n_nodes - 1);

            
            //Choosing starting node
            init_idx = pick_node(eng);
            if (shiftFlag){
                if (chosenChr_id > 0)
                {
                    int flag = 0;
                    while(flag<n_samples)
                    {
                        flag = 0;
                        // std::cout<<flag<<std::endl;
                        double x = pick_init(eng);
                        double y = pick_init(eng);
                        double z = pick_init(eng);
                        initi_node = {x,y,z};
                        for (unsigned k = 0; k < n_samples; ++k)
                        {
                            if(checkClashInit(FinalchainsMultiOld[k],initi_node, diam, tailTotal, sim_ligcsMulti[k][0], ki_dist, confine, volParam))
                            {
                                flag++;
                            }
                        }
                    }
                    for (unsigned k = 0; k < n_samples; ++k)
                    {
                        for (unsigned j = 0; j < tailTotal; j++)
                        {
                            if (sim_ligcsMulti[k][0][j]==1)
                            {
                                sim_lig_vec_old[k].push_back(make_pair(tailTotal+init_idx,j));
                            }
                        }
                    }
                    
                }
            }
            else{
                if (chosenChr_id > 0)
                {
                    int flag = 0;
                    while(flag<n_samples)
                    {
                        flag = 0;
                        double x = pick_init(eng);
                        double y = pick_init(eng);
                        double z = pick_init(eng);
                        initi_node = {x,y,z};
                        for (unsigned k = 0; k < n_samples; ++k)
                        {
                            if(checkClashInit(FinalchainsMultiNew[k],initi_node, diam, tailTotal, sim_ligcsMulti[k][0], ki_dist, confine, volParam))
                            {
                                flag++;
                            }
                        }
                    }
                    for (unsigned k = 0; k < n_samples; ++k)
                    {
                        for (unsigned jj = 0; jj < tailTotal; jj++)
                        {
                            if (sim_ligcsMulti[k][0][jj]==1)
                            {
                                sim_lig_vec_new[k].push_back(make_pair(tailTotal+init_idx,jj));
                            }
                        }
                    }
                    
                }
            }

            my_ensemble candi(n_samples, my_chain(n_sphere, initi_node));
            my_ensemble old_chains(n_samples, my_chain(n_nodes, initi_node));
            my_ensemble new_chains(n_samples, my_chain(n_nodes, initi_node));

            head = init_idx;
            tail = init_idx + 1;
            for (unsigned i = 0; i < n_nodes - 1; ++i)
            {
                dir_idx = direc(eng);
                if (dir_idx == 0)
                {
                    if (head == 0)
                    {
                        node_idx = tail;
                        pre_node_idx = tail - 1;
                    }
                    else
                    {
                        node_idx = head - 1;
                        pre_node_idx = head;
                    }
                }
                else
                {
                    if (tail == n_nodes)
                    {
                        node_idx = head - 1;
                        pre_node_idx = head;
                    }
                    else
                    {
                        node_idx = tail;
                        pre_node_idx = tail - 1;
                    }
                }

                //Starting the old chain
                
                if (shiftFlag)
                {
                    total_valid_idx = getNextNodesEvenEnsembMulti(old_chains, candi, sim_ligcsMulti, diam, n_sphere,
                        node_idx, pre_node_idx, clash_dist, ki_dist,
                        head, tail, tailTotal, FinalchainsMultiOld, n_nodes, confine, volParam, false);

                    auto n_valid = total_valid_idx.size();
                    
                    if (total_valid_idx.empty())
                    {
                        validFlag = false;
                        break;
                    }
                    uniform_int_distribution<unsigned> pick_valid_idx(0, (unsigned)n_valid - 1);
                    select_ligc = calcuInitiFreqsMulti(sim_ligcsMulti, total_valid_idx, select_idx,
                            head, tail, n_samples, n_nodesTotal, tailTotal);

                    
                    double total_p = 0;

                    for (unsigned k = head; k < tail; ++k)
                    {
                        if (k == node_idx) continue;
                        if (k == node_idx - 1) continue;
                        if (k == node_idx + 1) continue;
                        total_p += interMultiEns[tailTotal+node_idx][tailTotal+k];
                    }

                    for (unsigned k = 0; k < tailTotal; k++)
                    {
                        total_p += interMultiEns[tailTotal+node_idx][k];
                    }
                    if (total_p > 0)
                    {
                        old_p = calcuProbMulti(select_ligc, node_idx, head, tail, interMultiEns, weightsMultiEns, tailTotal);

                        final_p.clear();
                        final_p.push_back(old_p);

                        count = 0;
                        while (count < n_iter)
                        {
                            old_select_idx = pick_select_idx(eng);
                            new_valid_idx = pick_valid_idx(eng);
                            new_p = calcuNewProbMulti(select_ligc, sim_ligcsMulti, total_valid_idx, select_idx,
                                node_idx, head, tail, old_select_idx, new_valid_idx, interMultiEns, weightsMultiEns, tailTotal);

                            if (acceptance(old_p, new_p))
                            {
                                for (unsigned k = head; k < tail; ++k)
                                {
                                    if (k == node_idx) continue;
                                    if (k == node_idx + 1) continue;
                                    if (k == node_idx - 1) continue;
                                    select_ligc[tailTotal+k] = select_ligc[tailTotal+k] - sim_ligcsMulti[select_idx[old_select_idx].first][select_idx[old_select_idx].second][tailTotal+k]
                                        + sim_ligcsMulti[total_valid_idx[new_valid_idx].first][total_valid_idx[new_valid_idx].second][tailTotal+k];
                                }
                                for (unsigned k = 0; k < tailTotal; k++)
                                {
                                    select_ligc[k] = select_ligc[k] - sim_ligcsMulti[select_idx[old_select_idx].first][select_idx[old_select_idx].second][k]
                                        + sim_ligcsMulti[total_valid_idx[new_valid_idx].first][total_valid_idx[new_valid_idx].second][k];

                                }

                                select_idx[old_select_idx] = total_valid_idx[new_valid_idx];
                                final_p.push_back(new_p);
                                old_p = new_p;
                            }
                            else final_p.push_back(old_p);
                            assert(final_p.size() >= 2);
                            if (final_p[-2] == 0)
                            {
                                count += 1;
                                continue;
                            }
                            if (abs(final_p[final_p.size() - 1] - final_p[final_p.size() - 2]) < 0.000001 * abs(final_p[final_p.size() - 2]))
                                count += 1;
                        }
                    }
                    for (unsigned j = 0; j < n_samples; ++j)
                    {
                        for (unsigned k = head; k < tail; ++k){
                            new_chains[j][k] = old_chains[select_idx[j].first][k];
                        }
                        for (unsigned k = 0; k < tailTotal; k++){
                            FinalchainsMultiNew[j][k] = FinalchainsMultiOld[select_idx[j].first][k];
                        }

                        sim_lig_vec_new[j].clear();
                        for (auto it = sim_lig_vec_old[select_idx[j].first].begin(); it != sim_lig_vec_old[select_idx[j].first].end(); it++){
                            sim_lig_vec_new[j].push_back(*it);
                        }

                        new_chains[j][node_idx] = candi[select_idx[j].first][select_idx[j].second];
                        for (unsigned k_s = head; k_s < tail; ++k_s){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][tailTotal+k_s]==1){
                                sim_lig_vec_new[j].push_back(make_pair(tailTotal+node_idx,tailTotal+k_s));
                            }
                        }
                        for (unsigned k_s = 0; k_s < tailTotal; k_s++){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][k_s]==1){
                                sim_lig_vec_new[j].push_back(make_pair(tailTotal+node_idx,k_s));
                            }
                        }
                    }
                    shiftFlag = false;
                }
                else
                {
                    total_valid_idx = getNextNodesEvenEnsembMulti(new_chains, candi, sim_ligcsMulti, diam, n_sphere,
                        node_idx, pre_node_idx, clash_dist, ki_dist,
                        head, tail, tailTotal, FinalchainsMultiNew, n_nodes, confine, volParam, false);

                    auto n_valid = total_valid_idx.size();
                    if (total_valid_idx.empty())
                    {
                        validFlag = false;
                        break;
                    }
                    uniform_int_distribution<unsigned> pick_valid_idx(0, (unsigned)n_valid - 1);



                    select_ligc = calcuInitiFreqsMulti(sim_ligcsMulti, total_valid_idx, select_idx,
                        head, tail, n_samples, n_nodesTotal, tailTotal);

                    double total_p = 0;
                    for (unsigned k = head; k < tail; ++k)
                    {
                        if (k == node_idx) continue;
                        if (k == node_idx - 1) continue;
                        if (k == node_idx + 1) continue;
                        total_p += interMultiEns[tailTotal+node_idx][tailTotal+k];
                    }

                    for (unsigned k = 0; k < tailTotal; k++)
                    {
                        total_p += interMultiEns[tailTotal+node_idx][k];
                    }
                    
                    if (total_p > 0)
                    {
                        old_p = calcuProbMulti(select_ligc, node_idx, head, tail, interMultiEns, weightsMultiEns, tailTotal);

                        final_p.clear();
                        final_p.push_back(old_p);

                        count = 0;
                        while (count < n_iter)
                        {
                            old_select_idx = pick_select_idx(eng);
                            new_valid_idx = pick_valid_idx(eng);
                            new_p = calcuNewProbMulti(select_ligc, sim_ligcsMulti, total_valid_idx, select_idx,
                                node_idx, head, tail, old_select_idx, new_valid_idx, interMultiEns, weightsMultiEns, tailTotal);
                            if (acceptance(old_p, new_p))
                            {
                                for (unsigned k = head; k < tail; ++k)
                                {
                                    if (k == node_idx) continue;
                                    if (k == node_idx + 1) continue;
                                    if (k == node_idx - 1) continue;
                                    select_ligc[tailTotal+k] = select_ligc[tailTotal+k] - sim_ligcsMulti[select_idx[old_select_idx].first][select_idx[old_select_idx].second][tailTotal+k]
                                        + sim_ligcsMulti[total_valid_idx[new_valid_idx].first][total_valid_idx[new_valid_idx].second][tailTotal+k];
                                }
                                for (unsigned k = 0; k < tailTotal; k++)
                                {
                                    select_ligc[k] = select_ligc[k] - sim_ligcsMulti[select_idx[old_select_idx].first][select_idx[old_select_idx].second][k]
                                        + sim_ligcsMulti[total_valid_idx[new_valid_idx].first][total_valid_idx[new_valid_idx].second][k];
                                }
                                select_idx[old_select_idx] = total_valid_idx[new_valid_idx];
                                final_p.push_back(new_p);
                                old_p = new_p;
                            }
                            else final_p.push_back(old_p);
                            assert(final_p.size() >= 2);
                            if (final_p[-2] == 0)
                            {
                                count += 1;
                                continue;
                            }
                            if (abs(final_p[final_p.size() - 1] - final_p[final_p.size() - 2]) < 0.000001 * abs(final_p[final_p.size() - 2]))
                                count += 1;
                        }
                    }

                    for (unsigned j = 0; j < n_samples; ++j)
                    {
                        for (unsigned k = head; k < tail; ++k){
                            old_chains[j][k] = new_chains[select_idx[j].first][k];
                        }
                        for (unsigned k = 0; k < tailTotal; k++){
                            FinalchainsMultiOld[j][k] = FinalchainsMultiNew[select_idx[j].first][k];
                        }
			sim_lig_vec_old[j].clear();
                        for (auto it = sim_lig_vec_new[select_idx[j].first].begin(); it != sim_lig_vec_new[select_idx[j].first].end(); it++){
                            sim_lig_vec_old[j].push_back(*it);
                        }

                        old_chains[j][node_idx] = candi[select_idx[j].first][select_idx[j].second];
                        for (unsigned k_s = head; k_s < tail; ++k_s){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][tailTotal+k_s]==1){
                                sim_lig_vec_old[j].push_back(make_pair(tailTotal+node_idx,tailTotal+k_s));
                            }
                        }

                        for (unsigned k_s = 0; k_s < tailTotal; k_s++){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][k_s]==1){
                                sim_lig_vec_old[j].push_back(make_pair(tailTotal+node_idx,k_s));
                            }
                        }
                   }

                    shiftFlag = true;
                }

            
                if (dir_idx == 0)
                {
                    if (head == 0)
                        tail = tail + 1;
                    else
                        head = head - 1;
                }
                else
                {
                    if (tail == n_nodes)
                        head = head - 1;
                    else
                        tail = tail + 1;
                }
            }
            

            if (validFlag)
            {
                if (shiftFlag){
                    sim_lig_outs=sim_lig_vec_old;
                    for (int ii = 0; ii<n_samples; ii++)
                    {
                        for (int jj=0; jj<n_nodes; jj++)
                        {
                            FinalchainsMultiOld[ii][tailTotal+jj] = old_chains[ii][jj];
                        }
                    }
                }
                    
                else{
                    sim_lig_outs=sim_lig_vec_new;
                    for (int ii = 0; ii<n_samples; ii++)
                    {
                        for (int jj=0; jj<n_nodes; jj++)
                        {
                            FinalchainsMultiNew[ii][tailTotal+jj] = new_chains[ii][jj];
                        }
                    }
                }
                tailTotal += n_nodes;
            }
        }
        
        if (validFlag)
        {
            
            changeOrderOutputLigc(sim_lig_outs, chrOrder, chrStartBead);
            if (shiftFlag){
                changeOrderOutput(FinalchainsMultiOld, chrOrder, chrStartBead);
                return FinalchainsMultiOld;
            }
            else{
                changeOrderOutput(FinalchainsMultiNew, chrOrder, chrStartBead);
                return FinalchainsMultiNew;
            }
        }
        n_trials += 1;
    }
    return empty_chains;
}

my_ensemble mito3DCircle(vectord2d interMulti, vectord2d weightsMulti, unsigned n_samples, unsigned n_sphere,
    const double diam, const double clash_dist, const double ki_dist, unsigned max_trials,
    unsigned n_iter, my_ligc& sim_lig_outs, vectori& chrStartBead, bool confine, pair<string,vectord> volParam)
{
    
    auto n_chrs = (unsigned)chrStartBead.size()-1;
    std::vector<int> chrOrder;
    for (int ii=0; ii<n_chrs; ii++){
        chrOrder.push_back(ii);
    }

    random_device rd;
    mt19937 eng(rd());
    uniform_int_distribution<unsigned> direc(0, 1);
    uniform_int_distribution<unsigned> pick_select_idx(0, n_samples - 1);
    uniform_real_distribution<double> pick_init(-20*diam,20*diam);

    

    std::shuffle(chrOrder.begin(),chrOrder.end(), eng);   
    vectord2d interMultiEns = interMulti;    
    vectord2d weightsMultiEns = weightsMulti;
    changeOrderInput(interMultiEns, weightsMultiEns, chrOrder, chrStartBead);

    
    auto n_nodesTotal = (unsigned)interMultiEns.size();

    Node initi_node = { 0,0,0 };
    char volParamName=volParam.first[0];
    //std::cout<<volParamName<<std::endl;
    if (volParamName=='c')
    {
        std::uniform_real_distribution<double> uni(0.0, 1.0);

        vectord volParamVal=volParam.second;
        double capLen = volParamVal[0]-diam;
        double halfL = capLen/2;
        double capRad = volParamVal[1]-diam;

        double x = (uni(eng) * 2.0 - 1.0) * capRad;
        double y = (uni(eng) * 2.0 - 1.0) * capRad;
        double z = (uni(eng) * 2.0 - 1.0) * (halfL + capRad);

        initi_node = {x, y, z};
    }
    my_ensemble empty_chains(0);
    indices total_valid_idx;
    vectori select_ligc;
    unsigned n_trials = 0;
    unsigned count = 0;
    unsigned headTotal = 0;
    unsigned tailTotal = 0;
    unsigned init_idx, dir_idx, node_idx, pre_node_idx;
    unsigned old_select_idx, new_valid_idx;
    bool shiftFlag;
    bool validFlag;
    vectord final_p;
    while (n_trials < max_trials)
    {        
        my_ensemble FinalchainsMultiOld(n_samples, my_chain(n_nodesTotal, initi_node));
        my_ensemble FinalchainsMultiNew(n_samples, my_chain(n_nodesTotal, initi_node));
        vector <vector<pair<int,int>>> sim_lig_vec_old(n_samples);
        vector <vector<pair<int,int>>> sim_lig_vec_new(n_samples);
        vectori3d sim_ligcsMulti(n_samples, vectori2d(n_sphere, vectori(n_nodesTotal)));
        indices select_idx(n_samples);
        double old_p, new_p;

        shiftFlag = true;
        validFlag = true;

        for (int chosenChr_id = 0; chosenChr_id<n_chrs; chosenChr_id++)
        {
            unsigned head = 0;
            unsigned tail = 0;
            unsigned chosenChr = chrOrder[chosenChr_id];
            unsigned n_nodes = chrStartBead[chosenChr+1] - chrStartBead[chosenChr];

            uniform_int_distribution<unsigned> pick_node(0, n_nodes - 1);
            init_idx = pick_node(eng);
            
            if (shiftFlag){
                if (chosenChr_id > 0)
                {
                    int flag = 0;
                    while(flag<n_samples)
                    {
                        flag = 0;
                        double x = pick_init(eng);
                        double y = pick_init(eng);
                        double z = pick_init(eng);
                        initi_node = {x,y,z};
                        for (unsigned k = 0; k < n_samples; ++k)
                        {
                            if(checkClashInit(FinalchainsMultiOld[k],initi_node, diam, tailTotal, sim_ligcsMulti[k][0], ki_dist, confine, volParam))
                            {
                                flag++;
                            }
                        }
                    }
                    for (unsigned k = 0; k < n_samples; ++k)
                    {
                        for (unsigned j = 0; j < tailTotal; j++)
                        {
                            if (sim_ligcsMulti[k][0][j]==1)
                            {
                                sim_lig_vec_old[k].push_back(make_pair(tailTotal+init_idx,j));
                            }
                        }
                    }
                    
                }
            }
            else{
                if (chosenChr_id > 0)
                {
                    int flag = 0;
                    while(flag<n_samples)
                    {
                        flag = 0;
                        double x = pick_init(eng);
                        double y = pick_init(eng);
                        double z = pick_init(eng);
                        initi_node = {x,y,z};
                        for (unsigned k = 0; k < n_samples; ++k)
                        {
                            if(checkClashInit(FinalchainsMultiNew[k],initi_node, diam, tailTotal, sim_ligcsMulti[k][0], ki_dist, confine, volParam))
                            {
                                flag++;
                            }
                        }
                    }
                    for (unsigned k = 0; k < n_samples; ++k)
                    {
                        for (unsigned jj = 0; jj < tailTotal; jj++)
                        {
                            if (sim_ligcsMulti[k][0][jj]==1)
                            {
                                sim_lig_vec_new[k].push_back(make_pair(tailTotal+init_idx,jj));
                            }
                        }
                    }
                    
                }
            }
            my_ensemble candi(n_samples, my_chain(n_sphere, initi_node));
            my_ensemble old_chains(n_samples, my_chain(n_nodes, initi_node));
            my_ensemble new_chains(n_samples, my_chain(n_nodes, initi_node));
            changeOrderInputCircle(interMultiEns, weightsMultiEns, init_idx, tailTotal, n_nodes);
            dir_idx = direc(eng);
            if (dir_idx == 0)
            {
                head = 0;
                tail = 1;
            }else{
                head = n_nodes-1;
                tail = n_nodes;
            }

            for (unsigned i = 0; i < n_nodes - 2; ++i)
            {
                if (dir_idx == 0)
                {
                    if (head == 0)
                    {
                        node_idx = tail;
                        pre_node_idx = tail - 1;
                    }
                    else
                    {
                        node_idx = head - 1;
                        pre_node_idx = head;
                    }
                }
                else
                {
                    if (tail == n_nodes)
                    {
                        node_idx = head - 1;
                        pre_node_idx = head;
                    }
                    else
                    {
                        node_idx = tail;
                        pre_node_idx = tail - 1;
                    }
                }
                if (shiftFlag)
                {
                    total_valid_idx = getNextNodesEvenEnsembMulti(old_chains, candi, sim_ligcsMulti, diam, n_sphere,
                        node_idx, pre_node_idx, clash_dist, ki_dist,
                        head, tail, tailTotal, FinalchainsMultiOld, n_nodes, confine, volParam, true);

                    auto n_valid = total_valid_idx.size();
                    if (total_valid_idx.empty())
                    {
                        validFlag = false;
                        break;
                    }
                    uniform_int_distribution<unsigned> pick_valid_idx(0, (unsigned)n_valid - 1);
                    select_ligc = calcuInitiFreqsMulti(sim_ligcsMulti, total_valid_idx, select_idx,
                            head, tail, n_samples, n_nodesTotal, tailTotal);

                    double total_p = 0;
                    for (unsigned k = head; k < tail; ++k)
                    {
                        if (k == node_idx) continue;
                        if (k == node_idx - 1) continue;
                        if (k == node_idx + 1) continue;
                        total_p += interMultiEns[tailTotal+node_idx][tailTotal+k];
                    }

                    for (unsigned k = 0; k < tailTotal; k++)
                    {
                        total_p += interMultiEns[tailTotal+node_idx][k];
                    }

                    if (total_p > 0)
                    {
                        old_p = calcuProbMulti(select_ligc, node_idx, head, tail, interMultiEns, weightsMultiEns, tailTotal);

                        final_p.clear();
                        final_p.push_back(old_p);

                        count = 0;
                        while (count < n_iter)
                        {
                            old_select_idx = pick_select_idx(eng);
                            new_valid_idx = pick_valid_idx(eng);

                            new_p = calcuNewProbMulti(select_ligc, sim_ligcsMulti, total_valid_idx, select_idx,
                                node_idx, head, tail, old_select_idx, new_valid_idx, interMultiEns, weightsMultiEns, tailTotal);

                            if (acceptance(old_p, new_p))
                            {
                                for (unsigned k = head; k < tail; ++k)
                                {
                                    if (k == node_idx) continue;
                                    if (k == node_idx + 1) continue;
                                    if (k == node_idx - 1) continue;
                                    select_ligc[tailTotal+k] = select_ligc[tailTotal+k] - sim_ligcsMulti[select_idx[old_select_idx].first][select_idx[old_select_idx].second][tailTotal+k]
                                        + sim_ligcsMulti[total_valid_idx[new_valid_idx].first][total_valid_idx[new_valid_idx].second][tailTotal+k];

                                }
                                for (unsigned k = 0; k < tailTotal; k++)
                                {
                                    select_ligc[k] = select_ligc[k] - sim_ligcsMulti[select_idx[old_select_idx].first][select_idx[old_select_idx].second][k]
                                        + sim_ligcsMulti[total_valid_idx[new_valid_idx].first][total_valid_idx[new_valid_idx].second][k];
                                }

                                select_idx[old_select_idx] = total_valid_idx[new_valid_idx];
                                final_p.push_back(new_p);
                                old_p = new_p;
                            }
                            else final_p.push_back(old_p);
                            assert(final_p.size() >= 2);
                            if (final_p[-2] == 0)
                            {
                                count += 1;
                                continue;
                            }
                            if (abs(final_p[final_p.size() - 1] - final_p[final_p.size() - 2]) < 0.000001 * abs(final_p[final_p.size() - 2]))
                                count += 1;
                        }
                    }

                    for (unsigned j = 0; j < n_samples; ++j)
                    {
                        for (unsigned k = head; k < tail; ++k){
                            new_chains[j][k] = old_chains[select_idx[j].first][k];
                        }
                        for (unsigned k = 0; k < tailTotal; k++){
                            FinalchainsMultiNew[j][k] = FinalchainsMultiOld[select_idx[j].first][k];
                        }

                        sim_lig_vec_new[j].clear();
                        for (auto it = sim_lig_vec_old[select_idx[j].first].begin(); it != sim_lig_vec_old[select_idx[j].first].end(); it++){
                            sim_lig_vec_new[j].push_back(*it);
                        }
                        new_chains[j][node_idx] = candi[select_idx[j].first][select_idx[j].second];
                        for (unsigned k_s = head; k_s < tail; ++k_s){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][tailTotal+k_s]==1){
                                sim_lig_vec_new[j].push_back(make_pair(tailTotal+node_idx,tailTotal+k_s));
                            }
                        }
                        for (unsigned k_s = 0; k_s < tailTotal; k_s++){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][k_s]==1){
                                sim_lig_vec_new[j].push_back(make_pair(tailTotal+node_idx,k_s));
                            }
                        }
                    }
                    shiftFlag = false;
                }
                else
                {

                    total_valid_idx = getNextNodesEvenEnsembMulti(new_chains, candi, sim_ligcsMulti, diam, n_sphere,
                        node_idx, pre_node_idx, clash_dist, ki_dist,
                        head, tail, tailTotal, FinalchainsMultiNew, n_nodes, confine, volParam, true);

                    auto n_valid = total_valid_idx.size();
                    if (total_valid_idx.empty())
                    {
                        validFlag = false;
                        break;
                    }
                    uniform_int_distribution<unsigned> pick_valid_idx(0, (unsigned)n_valid - 1);

                    select_ligc = calcuInitiFreqsMulti(sim_ligcsMulti, total_valid_idx, select_idx,
                        head, tail, n_samples, n_nodesTotal, tailTotal);

                    double total_p = 0;
                    for (unsigned k = head; k < tail; ++k)
                    {
                        if (k == node_idx) continue;
                        if (k == node_idx - 1) continue;
                        if (k == node_idx + 1) continue;
                        total_p += interMultiEns[tailTotal+node_idx][tailTotal+k];
                    }

                    for (unsigned k = 0; k < tailTotal; k++)
                    {
                        total_p += interMultiEns[tailTotal+node_idx][k];
                    }
                    
                    if (total_p > 0)
                    {
                        old_p = calcuProbMulti(select_ligc, node_idx, head, tail, interMultiEns, weightsMultiEns, tailTotal);

                        final_p.clear();
                        final_p.push_back(old_p);

                        count = 0;
                        while (count < n_iter)
                        {
                            old_select_idx = pick_select_idx(eng);
                            new_valid_idx = pick_valid_idx(eng);
                            new_p = calcuNewProbMulti(select_ligc, sim_ligcsMulti, total_valid_idx, select_idx,
                                node_idx, head, tail, old_select_idx, new_valid_idx, interMultiEns, weightsMultiEns, tailTotal);
                            if (acceptance(old_p, new_p))
                            {
                                for (unsigned k = head; k < tail; ++k)
                                {
                                    if (k == node_idx) continue;
                                    if (k == node_idx + 1) continue;
                                    if (k == node_idx - 1) continue;
                                    select_ligc[tailTotal+k] = select_ligc[tailTotal+k] - sim_ligcsMulti[select_idx[old_select_idx].first][select_idx[old_select_idx].second][tailTotal+k]
                                        + sim_ligcsMulti[total_valid_idx[new_valid_idx].first][total_valid_idx[new_valid_idx].second][tailTotal+k];
                                }
                                for (unsigned k = 0; k < tailTotal; k++)
                                {
                                    select_ligc[k] = select_ligc[k] - sim_ligcsMulti[select_idx[old_select_idx].first][select_idx[old_select_idx].second][k]
                                        + sim_ligcsMulti[total_valid_idx[new_valid_idx].first][total_valid_idx[new_valid_idx].second][k];
                                }
                                select_idx[old_select_idx] = total_valid_idx[new_valid_idx];
                                final_p.push_back(new_p);
                                old_p = new_p;
                            }
                            else final_p.push_back(old_p);
                            assert(final_p.size() >= 2);
                            if (final_p[-2] == 0)
                            {
                                count += 1;
                                continue;
                            }
                            if (abs(final_p[final_p.size() - 1] - final_p[final_p.size() - 2]) < 0.000001 * abs(final_p[final_p.size() - 2]))
                                count += 1;
                        }
                    }
                    for (unsigned j = 0; j < n_samples; ++j)
                    {
                        for (unsigned k = head; k < tail; ++k){
                            old_chains[j][k] = new_chains[select_idx[j].first][k];
                        }
                        for (unsigned k = 0; k < tailTotal; k++){
                            FinalchainsMultiOld[j][k] = FinalchainsMultiNew[select_idx[j].first][k];

                        }

                        sim_lig_vec_old[j].clear();
                        for (auto it = sim_lig_vec_new[select_idx[j].first].begin(); it != sim_lig_vec_new[select_idx[j].first].end(); it++){
                            sim_lig_vec_old[j].push_back(*it);
                        }
                        old_chains[j][node_idx] = candi[select_idx[j].first][select_idx[j].second];
                        for (unsigned k_s = head; k_s < tail; ++k_s){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][tailTotal+k_s]==1){
                                sim_lig_vec_old[j].push_back(make_pair(tailTotal+node_idx,tailTotal+k_s));
                            }
                        }
                        for (unsigned k_s = 0; k_s < tailTotal; k_s++){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][k_s]==1){
                                sim_lig_vec_old[j].push_back(make_pair(tailTotal+node_idx,k_s));
                            }
                        }

                    }
                    shiftFlag = true;

                }
                if (dir_idx == 0)
                {
                    if (head == 0)
                        tail = tail + 1;
                    else
                        head = head - 1;
                }
                else
                {
                    if (tail == n_nodes)
                        head = head - 1;
                    else
                        tail = tail + 1;
                }
            }
            if (head==0)
            {
                node_idx = tail;
            }else{
                node_idx = 0;
            }

            if (shiftFlag)
            {
                total_valid_idx = getLastNodesLoop(old_chains, candi, sim_ligcsMulti, diam, n_sphere,
                    diam, ki_dist, head, tail, tailTotal, FinalchainsMultiOld, n_nodes, confine, volParam);
                
                auto n_valid = total_valid_idx.size();
                if (total_valid_idx.empty())
                {
                    validFlag = false;
                    break;
                }

                uniform_int_distribution<unsigned> pick_valid_idx(0, (unsigned)n_valid - 1);

                select_ligc = calcuInitiFreqsMulti(sim_ligcsMulti, total_valid_idx, select_idx,
                    head, tail, n_samples, n_nodesTotal, tailTotal);

                for (unsigned j = 0; j < n_samples; ++j)
                    {
                        for (unsigned k = head; k < tail; ++k){
                            new_chains[j][k] = old_chains[select_idx[j].first][k];
                        }
                        for (unsigned k = 0; k < tailTotal; k++){
                            FinalchainsMultiNew[j][k] = FinalchainsMultiOld[select_idx[j].first][k];
                        }

                        sim_lig_vec_new[j].clear();
                        for (auto it = sim_lig_vec_old[select_idx[j].first].begin(); it != sim_lig_vec_old[select_idx[j].first].end(); it++){
                            sim_lig_vec_new[j].push_back(*it);
                        }
                        new_chains[j][node_idx] = candi[select_idx[j].first][select_idx[j].second];
                        for (unsigned k_s = head; k_s < tail; ++k_s){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][tailTotal+k_s]==1){
                                sim_lig_vec_new[j].push_back(make_pair(tailTotal+node_idx,tailTotal+k_s));
                            }
                        }
                        for (unsigned k_s = 0; k_s < tailTotal; k_s++){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][k_s]==1){
                                sim_lig_vec_new[j].push_back(make_pair(tailTotal+node_idx,k_s));
                            }
                        }
                    }
                    shiftFlag = false;
            }else{
                total_valid_idx = getLastNodesLoop(new_chains, candi, sim_ligcsMulti, diam, n_sphere,
                    diam, ki_dist, head, tail, tailTotal, FinalchainsMultiNew, n_nodes, confine, volParam);

                auto n_valid = total_valid_idx.size();

                // cout<<n_valid<<endl;

                if (total_valid_idx.empty())
                {
                    validFlag = false;
                    break;
                }

                uniform_int_distribution<unsigned> pick_valid_idx(0, (unsigned)n_valid - 1);

                select_ligc = calcuInitiFreqsMulti(sim_ligcsMulti, total_valid_idx, select_idx,
                    head, tail, n_samples, n_nodesTotal, tailTotal);


                for (unsigned j = 0; j < n_samples; ++j)
                    {
                        for (unsigned k = head; k < tail; ++k){
                            old_chains[j][k] = new_chains[select_idx[j].first][k];
                        }
                        for (unsigned k = 0; k < tailTotal; k++){
                            FinalchainsMultiOld[j][k] = FinalchainsMultiNew[select_idx[j].first][k];
                        }

                        sim_lig_vec_old[j].clear();
                        for (auto it = sim_lig_vec_new[select_idx[j].first].begin(); it != sim_lig_vec_new[select_idx[j].first].end(); it++){
                            sim_lig_vec_old[j].push_back(*it);
                        }

                        old_chains[j][node_idx] = candi[select_idx[j].first][select_idx[j].second];
                        for (unsigned k_s = head; k_s < tail; ++k_s){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][tailTotal+k_s]==1){
                                sim_lig_vec_old[j].push_back(make_pair(tailTotal+node_idx,tailTotal+k_s));
                            }
                        }
                        for (unsigned k_s = 0; k_s < tailTotal; k_s++){
                            if (sim_ligcsMulti[select_idx[j].first][select_idx[j].second][k_s]==1){
                                sim_lig_vec_old[j].push_back(make_pair(tailTotal+node_idx,k_s));
                            }
                        }
                    }
                    shiftFlag = true;
            }

            if (validFlag)
            {
                if (shiftFlag){
                    sim_lig_outs=sim_lig_vec_old;
                    changeOrderOutputCircle(old_chains, init_idx, tailTotal, n_nodes);
                    for (int ii = 0; ii<n_samples; ii++)
                    {
                        for (int jj=0; jj<n_nodes; jj++)
                        {
                            FinalchainsMultiOld[ii][tailTotal+jj] = old_chains[ii][jj];
                        }
                    }
                }
                    
                else{
                    sim_lig_outs=sim_lig_vec_new;
                    changeOrderOutputCircle(new_chains, init_idx, tailTotal, n_nodes);
                    for (int ii = 0; ii<n_samples; ii++)
                    {
                        for (int jj=0; jj<n_nodes; jj++)
                        {
                            FinalchainsMultiNew[ii][tailTotal+jj] = new_chains[ii][jj];
                        }
                    }
                }
                changeOrderOutputLigcCircle(sim_lig_outs, init_idx, tailTotal, n_nodes);

                tailTotal += n_nodes;
            }
        }
        
        if (validFlag)
        {
            
            changeOrderOutputLigc(sim_lig_outs, chrOrder, chrStartBead);
            if (shiftFlag){
                changeOrderOutput(FinalchainsMultiOld, chrOrder, chrStartBead);
                return FinalchainsMultiOld;
            }
            else{
                changeOrderOutput(FinalchainsMultiNew, chrOrder, chrStartBead);
                return FinalchainsMultiNew;
            }
        }

        n_trials += 1;
    }
    return empty_chains;
}
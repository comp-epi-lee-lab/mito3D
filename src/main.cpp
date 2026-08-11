#include <iostream>
#include <time.h>
#include "optimization.h"
#include "dumping.h"
#include "parsingargs.h"
#include <string.h>
#include "help.h"
#include <sstream>


using namespace std;


int main(int argc, char* argv[])
{
    string tmpPara = "";
    for (int i = 1; i < argc; i++)
    {
        //cout << i << "=" << argv[i] <<"---"<< endl;
        if (strlen(argv[i]) == 0)
        {
            std::cout << "find NULL" << endl;
            tmpPara += char(31);
        }
        else
        {
            tmpPara += argv[i];
        }
        tmpPara += " ";
    }
    
    map<string, vector<string> > result;
    ParsingArgs pa;
    pa.AddArgType("i", "inter", ParsingArgs::MUST);
    pa.AddArgType("nc", "nchrom", ParsingArgs::MUST);
    pa.AddArgType("c", "chrom", ParsingArgs::MUST);
    pa.AddArgType("l", "chrlens", ParsingArgs::MUST);
    pa.AddArgType("s", "start", ParsingArgs::MUST);
    pa.AddArgType("e", "end", ParsingArgs::MUST);
    pa.AddArgType("o", "out", ParsingArgs::MUST);
    pa.AddArgType("r", "res", ParsingArgs::MAYBE);
    pa.AddArgType("d", "fibdens", ParsingArgs::MAYBE);
    pa.AddArgType("ns", "nsamp", ParsingArgs::MAYBE);
    pa.AddArgType("nr", "nruns", ParsingArgs::MAYBE);
    pa.AddArgType("n", "nsphere", ParsingArgs::MAYBE);
    pa.AddArgType("k", "kidist", ParsingArgs::MAYBE);
    pa.AddArgType("m", "maxtrial", ParsingArgs::MAYBE);
    pa.AddArgType("ni", "niter", ParsingArgs::MAYBE);
    pa.AddArgType("j", "jobpre", ParsingArgs::MAYBE);
    pa.AddArgType("p", "threads", ParsingArgs::MAYBE);
    pa.AddArgType("v", "volume", ParsingArgs::MAYBE);
    pa.AddArgType("vp", "vparam", ParsingArgs::MAYBE);
    pa.AddArgType("lc", "lcons", ParsingArgs::MAYBE);
    pa.AddArgType("rc", "regcons", ParsingArgs::MAYBE);
    pa.AddArgType("rcp", "regconspara", ParsingArgs::MAYBE);
    pa.AddArgType("os", "outsep", ParsingArgs::MAYBE);
    pa.AddArgType("h", "help", ParsingArgs::NO);


    result.clear();
    //cout << "Input is:" << tmpPara << endl;
    std::string errPos;
    int iRet = pa.Parse(tmpPara, result, errPos);
    if ((0 > iRet)|| (tmpPara.empty()))
    {
        std::cout << "Error: wrong options with flag " << iRet << endl;
        printHelp();
        return 0;
    }
    else
    {
	string inter_file;
        string chrom;
        //Define multiple chromosomes
        vector<string> chromMulti;
        string chrmfile;
        unsigned start;
        unsigned long end;
        vector<unsigned> startMulti;
        vector<unsigned long> endMulti;
        string out_folder;
        string ligc_out_folder;
        string hic_out_folder;
        int no_chr;
        unsigned resolution = 2000;
        double fiber_density = 0.2368;
        unsigned n_samples = 50000;
        unsigned n_samples_per_run = 100;
        unsigned n_sphere = 50;
        unsigned ki_dist = 80;
        unsigned max_trials = 100;
        unsigned n_iter = 100;
        unsigned threads = 1;
        bool confine = false;
        pair<string,vector<double>> volParam;

        bool loopCon = false;
        bool outSep = false;
        /////Input of constraint
        vector<pair<int,vectord>> locCons;
        


        string job_prefix = "test";
        string ligc_job_prefix = "ligc_test";

        if ((result.find("h") != result.end()) && (result.find("help") != result.end()))
        {
            printHelp();
            return 0;
        }
        if ((result.find("i") == result.end()) && (result.find("inter") == result.end()))
        {
            cout << "Error: missing required parameters..." << endl;
            printHelp();
            return 0;
        }
        if ((result.find("c") == result.end()) && (result.find("chrom") == result.end()))
        {
            cout << "Error: missing required parameters..." << endl;
            printHelp();
            return 0;
        }
        if ((result.find("l") == result.end()) && (result.find("chrlens") == result.end()))
        {
            cout << "Error: missing required parameters..." << endl;
            printHelp();
            return 0;
        }
        if ((result.find("s") == result.end()) && (result.find("start") == result.end()))
        {
            cout << "Error: missing required parameters..." << endl;
            printHelp();
            return 0;
        }
        if ((result.find("e") == result.end()) && (result.find("end") == result.end()))
        {
            cout << "Error: missing required parameters..." << endl;
            printHelp();
            return 0;
        }
        map<std::string, std::vector<std::string> >::iterator it = result.begin();
        for (; it != result.end(); ++it)
        {
            if ((it->first.compare("i") == 0) || (it->first.compare("inter") == 0))
                inter_file = it->second[0];
            if ((it->first.compare("nc") == 0) || (it->first.compare("nchrom") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> no_chr;
            }
            if ((it->first.compare("c") == 0) || (it->first.compare("chrom") == 0)){
                chrom = it->second[0];
                size_t pos = 0;
                std::string deli = ",";
                std::string token;
                pos=chrom.find(deli);
                while(pos!= std::string::npos)
                {
                    token = chrom.substr(0,pos);
                    chromMulti.push_back(token);
                    chrom.erase(0,pos+1);
                    pos=chrom.find(deli);
                }
                chromMulti.push_back(chrom.c_str());
            }
            if ((it->first.compare("l") == 0) || (it->first.compare("chrlens") == 0))
                chrmfile = it->second[0];
            if ((it->first.compare("s") == 0) || (it->first.compare("start") == 0))
            {
                string startstr;
                startstr = it->second[0];
                size_t pos = 0;
                std::string deli = ",";
                std::string token;
                pos=startstr.find(deli);
                while(pos!= std::string::npos)
                {
                    token = startstr.substr(0,pos);
                    startMulti.push_back(stoi(token));
                    startstr.erase(0,pos+1);
                    pos=startstr.find(deli);
                }
                startMulti.push_back(stoi(startstr));
            }
            if ((it->first.compare("e") == 0) || (it->first.compare("end") == 0))
            {
                string endstr;
                endstr = it->second[0];
                size_t pos = 0;
                std::string deli = ",";
                std::string token;
                pos=endstr.find(deli);
                while(pos!= std::string::npos)
                {
                    token = endstr.substr(0,pos);
                    endMulti.push_back(stoi(token));
                    endstr.erase(0,pos+1);
                    pos=endstr.find(deli);
                }
                endMulti.push_back(stoi(endstr));
            }
            if ((it->first.compare("o") == 0) || (it->first.compare("out") == 0))
                out_folder = it->second[0];
            if ((it->first.compare("r") == 0) || (it->first.compare("res") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> resolution;
            }
            if ((it->first.compare("d") == 0) || (it->first.compare("fibdens") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> fiber_density;
            }
            if ((it->first.compare("ns") == 0) || (it->first.compare("nsamp") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> n_samples;
            }
            if ((it->first.compare("nr") == 0) || (it->first.compare("nruns") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> n_samples_per_run;
            }
            if ((it->first.compare("n") == 0) || (it->first.compare("nsphere") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> n_sphere;
            }
            if ((it->first.compare("k") == 0) || (it->first.compare("kidist") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> ki_dist;
            }
            if ((it->first.compare("m") == 0) || (it->first.compare("maxtrial") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> max_trials;
            }
            if ((it->first.compare("ni") == 0) || (it->first.compare("niter") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> n_iter;
            }
            if ((it->first.compare("p") == 0) || (it->first.compare("threads") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> threads;
            }
            if ((it->first.compare("v") == 0) || (it->first.compare("volume") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> boolalpha >> confine;
                if (confine)
                {
                    if ((result.find("vp") == result.end()) && (result.find("vparam") == result.end()))
                    {
                        cout << "Error: missing required parameters..." << endl;
                        printHelp();
                        return 0;
                    }
                }
            }
            if ((it->first.compare("vp") == 0) || (it->first.compare("vparam") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                auto param = item.str();
                if (param.find("sphere") != string::npos)
                {
                    param.erase(param.begin(), param.begin()+9);
                    param.erase(param.end()-2,param.end());
                    double rad;
                    try{
                        rad = stod(param);
                    }
                    catch(std::invalid_argument& ia)
                    {
                        cout << "Error: wrong input ..." << endl;
                        printHelp();
                        return 0;
                    }
                    vectord par{rad};
                    volParam=make_pair("sphere",par);
                }else if (param.find("capsule") != string::npos){
                    param.erase(param.begin(), param.begin()+10);
                    param.erase(param.end()-2,param.end());
                    auto length = param;
                    auto iterator = param.find(",");
                    param.erase(param.begin(),param.begin()+iterator+1);
                    length.erase(length.begin()+iterator, length.end());
                    
                    double rad;
                    double len;
                    try{
                        rad = stod(param);
                        len = stod(length);
                    }
                    catch(std::invalid_argument& ia)
                    {
                        cout << "Error: wrong input ..." << endl;
                        printHelp();
                        return 0;
                    }
                    vectord par{len, rad};
                    volParam = make_pair("capsule",par);
                }else{
                    cout << "Error: wrong input ..." << endl;
                    printHelp();
                    return 0;
                }
                
            }

            if ((it->first.compare("lc") == 0) || (it->first.compare("lcons") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> boolalpha >> loopCon;
            }

            if ((it->first.compare("rcp") == 0) || (it->first.compare("regconspara") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                auto param = item.str();
                param.erase(param.begin(),param.begin()+1);
                param.erase(param.end()-1,param.end());
                while(param.find("&") != string::npos){
                    auto iter = param.find("&");
                    auto Currentparam = param;
                    Currentparam.erase(Currentparam.begin()+iter,Currentparam.end());
                    auto locRist = Currentparam;
                    auto iterator = Currentparam.find("(");
                    Currentparam.erase(Currentparam.begin()+iterator,Currentparam.end());
                    int genLoc = stoi(Currentparam);
                    locRist.erase(locRist.begin(),locRist.begin()+iterator+1);
                    locRist.erase(locRist.end()-1,locRist.end());
                    auto locRistMax = locRist;
                    iterator = locRist.find(",");
                    locRist.erase(locRist.begin()+iterator,locRist.end());
                    locRistMax.erase(locRistMax.begin(),locRistMax.begin()+iterator+1);
                    float zmin=stod(locRist);
                    float zmax=stod(locRistMax);
                    vectord vect{zmin,zmax};
                    locCons.push_back(make_pair(genLoc,vect));
                    // std::cout<<"genLoc: "<<genLoc<<" zmin: "<<locRist<<" zmax: "<<locRistMax<<endl;
                    param.erase(param.begin(),param.begin()+iter+1);
                }
                auto locRist = param;
                auto iterator = param.find("(");
                param.erase(param.begin()+iterator,param.end());
                int genLoc = stoi(param);
                locRist.erase(locRist.begin(),locRist.begin()+iterator+1);
                locRist.erase(locRist.end()-1,locRist.end());
                auto locRistMax = locRist;
                iterator = locRist.find(",");
                locRist.erase(locRist.begin()+iterator,locRist.end());
                locRistMax.erase(locRistMax.begin(),locRistMax.begin()+iterator+1);
                float zmin=stod(locRist);
                float zmax=stod(locRistMax);
                vectord vect{zmin,zmax};
                locCons.push_back(make_pair(genLoc,vect));
                // std::cout<<"genLoc: "<<genLoc<<" zmin: "<<locRist<<" zmax: "<<locRistMax<<endl; 
            }

            if ((it->first.compare("os") == 0) || (it->first.compare("os") == 0))
            {
                std::stringstream item;
                item << it->second[0];
                item >> boolalpha >> outSep;
            }

            if ((it->first.compare("j") == 0) || (it->first.compare("jobpre") == 0))
                job_prefix = it->second[0];
        }
        // Add random prefix to jobID
        srand((unsigned)time(NULL)*getpid());
        job_prefix = job_prefix +"."+ gen_random(5);

        if (chromMulti.size()!= no_chr)
        {
            cout<<"The number of chromsome and specified chromsomes are mismatch\n"<<endl;
            return 0;
        }
        if (startMulti.size()!= no_chr)
        {
            cout<<"The number of chromsome and specified start points are mismatch\n"<<endl;
            return 0;
        }
        if (endMulti.size()!= no_chr)
        {
            cout<<"The number of chromsome and specified end points are mismatch\n"<<endl;
            return 0;
        }

        double diam = getDiam(resolution, fiber_density);
        unsigned n_runs = n_samples / n_samples_per_run;
        string command;
        std::cout << "Parameters: " << endl;
        std::cout << "Interaction file :" << inter_file << endl;
        std::cout << "Number of chromosomes :" << no_chr << endl;
        std::cout << "Chromosome :";
        for (int ii=0; ii<no_chr; ii++)
        {
            cout<<chromMulti[ii]<<",";
        }
        cout << endl;
        std::cout << "Chrom lengths file :" << chrmfile << endl;
        std::cout << "Start position:";
        for (int ii=0; ii<no_chr; ii++)
        {
            cout<<startMulti[ii]<<",";
        }
        std::cout<< endl;
        std::cout << "End position :";
        for (int ii=0; ii<no_chr; ii++)
        {
            cout<<endMulti[ii]<<",";
        }
        std::cout<< endl;
        std::cout << "Output folder :" << out_folder << endl;
        std::cout << "Resolution :" << resolution << endl;
        std::cout << "Fiber density :" << fiber_density << endl;
        std::cout << "Number of samples :" << n_samples << endl;
        std::cout << "Number of samples per run :" << n_samples_per_run << endl;
        std::cout << "Number of potential sphere points :" << n_sphere << endl;
        ki_dist += diam;
	    std::cout << "Knock-in distance :" << ki_dist << endl;
        std::cout << "Maximum trials :" << max_trials << endl;
        std::cout << "Number of iteractions :" << n_iter << endl;
        std::cout << "Job prefix :" << job_prefix << endl;
        std::cout << "Number of threads :" << threads << endl;
        std::cout << "Bead diameter: " << diam << endl;
        unsigned long region_size;

        const char* inter_file_char_Multi = inter_file.c_str();
        const char* chrmfile_char = chrmfile.c_str();
        const char* chrom_char = chrom.c_str();

        ligc_out_folder = out_folder + "/ligc";
        command = "mkdir -p " + ligc_out_folder;
        std::system(command.c_str());

        hic_out_folder = out_folder + "/hic";
        command = "mkdir -p " + hic_out_folder;
        std::system(command.c_str());

        out_folder = out_folder+"/cor";
        command = "mkdir -p " + out_folder;
        std::system(command.c_str());


        const char* out_folder_char = out_folder.c_str();
        const char* out_folder_ligc = ligc_out_folder.c_str();
        const char* out_folder_hic = hic_out_folder.c_str();

        const char* job_prefix_char = job_prefix.c_str();

        ligc_job_prefix = "ligc." + job_prefix;
        const char* ligc_job_prefix_char = ligc_job_prefix.c_str();

        vector<const char*> chromChrMulti;

        for (int ii=0; ii<no_chr; ii++){
            chromChrMulti.push_back(chromMulti[ii].c_str());
        }

        // Define the size of chromosomes
        unsigned n_nodesMulti = 0;
        vectori chrStartBead;
        chrStartBead.push_back(0);
        for (int ii=0; ii<no_chr; ii++){
            region_size = endMulti[ii] - startMulti[ii];
            n_nodesMulti += (region_size % resolution == 0) ? (region_size / resolution) : (region_size / resolution + 1);
            chrStartBead.push_back(n_nodesMulti);
        }
	    std::cout << "Total number of beads: "<<n_nodesMulti<< endl;


        vectord2d weightsMulti(n_nodesMulti, vectord(n_nodesMulti));

        // Finding the interaction between beads based on the input for multiple chains
        vectord2d interMulti = readInterFiveColsMulti(inter_file_char_Multi, weightsMulti, no_chr, chromChrMulti, chrmfile_char, startMulti, endMulti, resolution);
        
        // Change the interaction by number of samples per run
        getInterNum(interMulti, n_samples_per_run, false, 1);


        std::cout << "Generating samples ..." << endl;

        // Define HiC for all runs
        map<pair<int,int>, int> hic;

        
        clock_t begin, finish;

        double totaltime;
        begin = clock();

        for (int i = 0; i < n_runs; ++i)
        {
           // std::cout<<i<<std::endl;
            my_ligc sim_lig_outs(n_samples);

            my_ensemble chainsMulti;

            if (loopCon)
            {

                
                chainsMulti = mito3DCircle(interMulti, weightsMulti,
                                        n_samples_per_run, n_sphere,
                                        diam, diam, ki_dist,
                                        max_trials, n_iter,
                                        sim_lig_outs, chrStartBead,
                                        confine, volParam);
                

            }else{
		    //std::cout<<"hi"<<std::endl;
                chainsMulti = mito3DLinear(interMulti, weightsMulti,                   // Input weight functions
                                            n_samples_per_run, n_sphere,                // Modeling parameters
                                            diam, diam, ki_dist,                        // Specification of simulation
                                            max_trials, n_iter,                         // Number of trial
                                            sim_lig_outs, chrStartBead,                 // Output files specification
                                            confine, volParam);                         // Volume confinement
            }
            // Making HiC files
            makingHiC(sim_lig_outs, hic);

            // Dumping files
            if(outSep){
                for (unsigned j = 0; j != n_samples_per_run; j++){

                    // Dumping multiple chain
                    dumpSingleChain(chainsMulti[j], out_folder_char, i * n_samples_per_run + j, job_prefix_char);

                    //Dumping the ligc file
                    dumpSingleLigc(sim_lig_outs[j], out_folder_ligc, i * n_samples_per_run + j, ligc_job_prefix_char);
                }
            }else{
                // Dump whole ensembles in one file
                dumpEnsemble(chainsMulti, out_folder_char, i, job_prefix_char);
                dumpEnsembleLigcWeight(sim_lig_outs, interMulti, weightsMulti, out_folder_ligc, i, ligc_job_prefix_char);
            }
    
        }
        dumpHiC(hic, out_folder_hic, job_prefix_char);

        finish = clock();
        totaltime = (double)(finish-begin) / CLOCKS_PER_SEC;
        std::cout << "Total cost " << totaltime << " seconds!" << endl;

    }
    return 0;
}


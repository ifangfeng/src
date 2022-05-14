#include<iostream>
#include<fstream>
#include<string>
#include<vector>
#include<cmath>
#include<chrono>
#include<utility>
#include<bitset>
#include"mracs.hpp"

using namespace std;

void read_parameter()
{
    extern int PhiGenus;
    extern int SampRate;
    extern int ConvlKernel;
    extern double KernelRadii;
    extern string WFileDir;

    string ParamFile {"param.txt"};

    ifstream iprmfs (ParamFile);
    if(!iprmfs)
    {
        cout << "Reading parameter file " + ParamFile + " with error, Abort " << endl;
        //return 0;
    }
    string temp, itemp;
    while(iprmfs >> itemp)
    {
        if(itemp=="PhiGenus")
        {
            iprmfs >> temp;
            PhiGenus = atoi(temp.c_str());
        }
        else if(itemp=="SampRate")
        {
            iprmfs >> temp;
            SampRate = atoi(temp.c_str());
        }
        else if(itemp == "ConvlKernel")
        {
            iprmfs >> temp;
            ConvlKernel = atoi(temp.c_str());
        }
        else if(itemp == "KernelRadii")
        {
            iprmfs >> temp;
            KernelRadii = atof(temp.c_str());
        }
        else if(itemp == "WFileDir")
            iprmfs >> WFileDir;
        
    }

    cout << PhiGenus << endl;
    cout << SampRate << endl;
    cout << WFileDir << endl;
    cout << ConvlKernel << endl;
    cout << KernelRadii << endl;
    //return 1;
}
void read_in_phi()
{
    read_parameter();
    const int phiGenus   {PhiGenus};                     //Daubechies Wavelet Genus n
    const int phiStart   {0};                     //Wavelet Phi0() has compact support, 
    const int phiEnd     {2*phiGenus - 1};        //start in x == 0, end in phi_end == 2n-1
    const int phiSupport {phiEnd - phiStart};     //Wavelet Phi0() has compact support 
    const int SampRate   {1000};                  //Wavelet Phi sampling rate (points / 1)

    vector<int> step(phiSupport);
    for(int i = 0; i < phiSupport; ++i)
        step[i] = i * SampRate;

    const string DIREC {"/Users/feng/Public"};

    //---------------------------------read in phi-------------------------------------------
    string iwfname {DIREC + "/wfile/DaubechiesG" + to_string(phiGenus) + "Phi.bin"};
    ifstream iwfs{iwfname, ios_base::binary};
    if(!iwfs) 
    {   
        cout << "!Reading " + iwfname + " with error..." << endl;
        //return 0;
    }
    
    double temp;

    vector<double> phi;

    while (iwfs.read(as_bytes(temp), sizeof(double)))
    {
        phi.push_back(temp);
    }

    std::cout << "---Wavelet phi supports: " << phiSupport << '\n';
    std::cout << "---Sampling points: " << phi.size() << '\n';

}

void read_in_binary_MillenniumRunGalaxyCatalog()
{
    

}
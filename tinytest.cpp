#include<iostream>
#include<fstream>
#include<vector>
#include<string>
#include<chrono>
#include<iomanip>
#include<bitset>
//#include<cstdlib>
#include"mracs.hpp"
using namespace std;

void hello()
{
    cout << "hello" << endl;
}

int main()
{
    
    
    int PhiGenes;
    int SampRate;
    string WFileDir;
    int ConvlKernel;
    double KernelRadii;
    string ParamFile {"param.txt"};

#if not define(RESOLUTION_J)
    constexpr int L {1<<RESOLUTION_J};
#else
    #define RESOLUTION_J 5
    constexpr int L {1<<RESOLUTION_J};
    cout << "Using default resolution J = " << RESOLUTION_J << endl;
#endif
    constexpr int N {L*L*L};
    cout << L << endl;
/*
#ifdef RESOLUTION_J
    hello();
#endif
    ifstream iprmfs (ParamFile);
    if(!iprmfs)
    {
        cout << "Reading parameter file " + ParamFile + " with error, Abort " << endl;
        return 0;
    }
    string temp, itemp;
    while(iprmfs >> itemp)
    {
        if(itemp=="PhiGenes")
        {
            iprmfs >> temp;
            PhiGenes = atoi(temp.c_str());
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
    

    cout << PhiGenes << endl;
    cout << SampRate << endl;
    cout << WFileDir << endl;
    cout << ConvlKernel << endl;
    cout << KernelRadii << endl;
    */
}
/*
    //=======================================================================================
    //|||||||||||||||||||||||||||||||| read in particle data ||||||||||||||||||||||||||||||||
    //=======================================================================================
    //----- Millennium Run galaxy catalog, croton_etal
    //----- https://wwwmpa.mpa-garching.mpg.de/galform/agnpaper/
    //---------------------------------------------------------------------------------------
    const string DIREC {"/Users/feng/Public"};
    
    string ipfname {DIREC + "/simdata/croton_etal/croton_etal.ugriz.bin"};
    string extension = ipfname.substr(ipfname.find_last_of(".") + 1);

    ifstream ifs {ipfname, ios_base::binary};
    if(!ifs) 
    {   
        cout << "!Reading " + ipfname + " with error..." << endl;
        return 0;
    }

    string opfilename {DIREC + "/output/DensityField" + ".bin"};
    ofstream ofs {opfilename};
    if(!ofs) 
    {   
        cout << "!Opening " + opfilename + " with error..." << endl;
        return 0;
    }

    std::chrono::steady_clock::time_point begin0, end0;

    vector<Particle> p;

    if(extension=="ascii"||extension=="ASCII")
    {
        cout << "Reading ASCII file..." << endl;
        begin0 = std::chrono::steady_clock::now();

        float x, y, z;                               //position in Mpc/h;
        float vx, vy, vz;                            //velocity in km/s;
        float Mag_u, Mag_g,                          //total galaxy magnitudes in ----
            Mag_r, Mag_i, Mag_z;                     //---- (AB) standard SDSS filters
        float BulgeMag_u, BulgeMag_g,
            BulgeMag_r, BulgeMag_i, BulgeMag_z;      //bulge magnitude only
        float StellarMass, BulgeMass, ColdGas, 
            HotGas, EjectedMass, BlackHoleMass, Sfr; //all mass in 10^10Msun/h, Sfr in Msun/yr


        while(ifs >> x >> y >> z >> vx >> vy >> vz >> Mag_u >> Mag_g >> Mag_r >> Mag_i >> Mag_z >>
            BulgeMag_u >> BulgeMag_g >> BulgeMag_r >> BulgeMag_i >> BulgeMag_z >> StellarMass >>
            BulgeMass >> ColdGas >> HotGas >> EjectedMass >> BlackHoleMass >> Sfr)
        {
            p.push_back(Particle{x, y, z, vx, vy, vz, Mag_u, Mag_g, Mag_r, Mag_i, Mag_z, BulgeMag_u,
                                BulgeMag_g, BulgeMag_r, BulgeMag_i, BulgeMag_z, StellarMass,
                                BulgeMass, ColdGas, HotGas, EjectedMass, BlackHoleMass, Sfr});
        }

        end0 = std::chrono::steady_clock::now();
    }
    else if(extension=="bin"||extension=="BIN")
    {
        cout << "Reading binary file..." << endl;
        begin0 = std::chrono::steady_clock::now();
        
        unsigned int Total;
        readBigEndian(ifs, Total);
        p.resize(Total);
        
        Particle x;
        int L = x.size();
        float* a = new float[Total * L];

        for(int i = 0; i < L; ++i)
            for(int j = 0; j < Total; ++j)
                {
                    readBigEndian(ifs, a[i+j*L]);
                }
        
        for(int i = 0; i < Total; ++i)
        {
            p[i].init(&a[i*L]);
        }

        delete[] a;

        end0 = std::chrono::steady_clock::now();
    }
    else
    {
        cout << "<" + ipfname + "> File has no valid extension, Abort " << endl;
    }

    std::cout << "Time difference 0 Read in Particles = " 
    << std::chrono::duration_cast<std::chrono::milliseconds>(end0 - begin0).count()
    << "[ms]" << std::endl;

    cout << p.size() << endl;
    cout << p[0].x  << " " << p[0].y  << " " << p[0].z  << endl;
    cout << p[0].vx << " " << p[0].vy << " " << p[0].vz << endl;
    cout << p[p.size()-1].vx << " " << p[p.size()-1].vy << " " << p[p.size()-1].vz << endl;

*/
    //const int NParameter {23};                         //number of parameters, according to data, e.g.
                                                    //counting elements {x,y,z,vx,vy,vz,Mass,...} == 23
    
    
    
    //cout << NParticle << endl;
    //return 0;
    /*
    
    float x, y, z;                                 //position in Mpc/h;
    float vx, vy, vz;                              //velocity in km/s;
    float Mag_u, Mag_g,                            //total galaxy magnitudes in ----
           Mag_r, Mag_i, Mag_z;                     //---- (AB) standard SDSS filters
    float BulgeMag_u, BulgeMag_g,
           BulgeMag_r, BulgeMag_i, BulgeMag_z;      //bulge magnitude only
    float StellarMass, BulgeMass, ColdGas, 
           HotGas, EjectedMass, BlackHoleMass, Sfr; //all mass in 10^10Msun/h, Sfr in Msun/yr

    
    


    std::chrono::steady_clock::time_point begin0 = std::chrono::steady_clock::now();

    
    while(ifs >> x >> y >> z >> vx >> vy >> vz >> Mag_u >> Mag_g >> Mag_r >> Mag_i >> Mag_z >>
        BulgeMag_u >> BulgeMag_g >> BulgeMag_r >> BulgeMag_i >> BulgeMag_z >> StellarMass >>
        BulgeMass >> ColdGas >> HotGas >> EjectedMass >> BlackHoleMass >> Sfr)
    {
        p.push_back(Particle{x, y, z, vx, vy, vz, Mag_u, Mag_g, Mag_r, Mag_i, Mag_z, BulgeMag_u,
                            BulgeMag_g, BulgeMag_r, BulgeMag_i, BulgeMag_z, StellarMass,
                            BulgeMass, ColdGas, HotGas, EjectedMass, BlackHoleMass, Sfr});
    }
    

    int NParticle, NParameter;
    readBigEndian(ifs, NParticle);
    vector<Particle> p(NParticle);


    auto a = new float[NParticle][NParameter];

    for(int i = 0; i < p[0].size(); ++i)
        for(int j = 0; j < NParticle; ++j)
            {
                readBigEndian(ifs, a[j][i]);
                //ifs.read((char*) &a[j][i], sizeof(float));
            }
    
    
    std::chrono::steady_clock::time_point end0 = std::chrono::steady_clock::now();
    std::cout << "Time difference 0 Read in Particles = " 
    << std::chrono::duration_cast<std::chrono::milliseconds>(end0 - begin0).count()
    << "[ms]" << std::endl;
    
    std::chrono::steady_clock::time_point begin1 = std::chrono::steady_clock::now();
    for(int i = 0; i < NParticle; ++i)
    {
        p[i].init(&a[i][0]);
    }
    delete[] a;
    std::chrono::steady_clock::time_point end1 = std::chrono::steady_clock::now();
    std::cout << "Time difference 1 Read in Particles = " 
    << std::chrono::duration_cast<std::chrono::milliseconds>(end1 - begin1).count()
    << "[ms]" << std::endl;
    
    //cout << NParticle << endl;
    cout << p.size() << endl;
    cout << p[p.size()-1].vx << endl;
    
    */
 
    



/*
using std::cout; using std::vector;
using std::endl; using std::setw;
constexpr int ROW = 4;
constexpr int COL = 4;
const int MATRIX[ROW][COL] = { 1, 2, 3, 4,
5, 6, 7, 8,
9, 10, 11, 12,
13, 14, 15, 16 };


int main() {
auto vector_2d3 = new int[ROW][COL];
for (int i = 0; i < ROW; i++){
cout << &vector_2d3[i] << ": ";
for (int j = 0; j < COL; j++) {
vector_2d3[i][j] = MATRIX[i][j];
cout << setw(2) << vector_2d3[i][j] << "| ";
}
cout << endl;
}
cout << vector_2d3 << " " << vector_2d3+1 << endl << &vector_2d3[0][0] << " " << vector_2d3[0]+1 << endl;
cout << &vector_2d3[0][1] << endl << &vector_2d3[1][0];
delete [] vector_2d3;
cout << endl;

double x{3.14},y{4},z{5};
y=x;
x=x;
z=x;
cout << x << " " << y << " " << z << endl;

int a{-27}, L{8}, m1, m2, m3;
m1 = a & (L-1);
m2 = div(a,L).rem;
m3 = (a%L+L)%L;
cout << m1 << " " << m2 << " " << m3 << endl;
const int DaubPhiGenus  {4};
string WaveletGenus = to_string(DaubPhiGenus);
string wfname{"/Users/feng/Public/wfile/DaubechiesG" + WaveletGenus + "Phi.bin"};
cout << wfname << endl;
}*/
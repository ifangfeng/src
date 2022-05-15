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

vector<double> read_in_phi(const int phiGenus, const string DIREC);
vector<Particle> read_in_Millennium_Run_galaxy_catalog(const string MilleCata);
template<class T> double* scaling_function_coefficients(vector<T>& p, vector<double>& phi, const int L , const double SimBoxL);


int main()
{
    constexpr int J {7};                        //Multi-Resolution-Analysis (MRA) scale parameter
    const double SimBoxL {62.5};                //simulation box length in Mpc/h
    const double R {8};                         //window radius R in Mpc/h
    const int KernlFunc {1};                    //window function, 0:shell, 1:sphere, 2:Gaussian
    const int phiGenus {10};                     //Daubechies Wavelet Genus n
    

    const string DIREC {"/Users/feng/Public"};
    const string MilleCata {DIREC + "/simdata/croton_etal/croton_etal.ugriz.mini.bin"};


    constexpr int L {1<<J};                 //MRA space length
    constexpr int L2{L<<1};
    constexpr int N {L*L*L};

    auto phi = read_in_phi(phiGenus, DIREC);
    auto p   = read_in_Millennium_Run_galaxy_catalog(MilleCata);
    auto s   = scaling_function_coefficients(p, phi, L, SimBoxL);

}


//=======================================================================================
//|||||||||||||||||||||||||||||| read in wavelets phi data ||||||||||||||||||||||||||||||
//=======================================================================================
//---- numerical value of Daubechies scaling function of genus X, locate in closed
//---- interval [0, 2X-1] with sampling rate 1000 points per unit length (points / 1)
//---------------------------------------------------------------------------------------
vector<double> read_in_phi(const int phiGenus, const string DIREC)
{
    const int phiStart   {0};                     //Wavelet Phi0() has compact support, 
    const int phiEnd     {2*phiGenus - 1};        //start in x == 0, end in phi_end == 2n-1
    const int phiSupport {phiEnd - phiStart};     //Wavelet Phi0() has compact support 
    const int SampRate   {1000};                  //Wavelet Phi sampling rate (points / 1)

    vector<int> step(phiSupport);
    for(int i = 0; i < phiSupport; ++i)
        step[i] = i * SampRate;
    
    string iwfname {DIREC + "/wfile/DaubechiesG" + to_string(phiGenus) + "Phi.bin"};
    ifstream iwfs{iwfname, ios_base::binary};
    if(!iwfs) 
    {   
        cout << "!Reading " + iwfname + " with error..." << endl;
        terminate();
    }
    
    double temp;
    vector<double> phi;
    while (iwfs.read(as_bytes(temp), sizeof(double)))
    {
        phi.push_back(temp);
    }
    
    phi.push_back(phiStart);
    phi.push_back(phiEnd);

    std::cout << "---Daubechies phi genus: " << phiGenus << std::endl;
    std::cout << "---Wavelet phi supports: [0," << phiSupport << ") \n";
    std::cout << "---Sampling points: " << phi.size() - 2 << '\n';

    return phi;
}

//=======================================================================================
//|||||||||||||||||||||||||||||||| read in particle data ||||||||||||||||||||||||||||||||
//=======================================================================================
//----- Millennium Run galaxy catalog, croton_etal
//----- https://wwwmpa.mpa-garching.mpg.de/galform/agnpaper/
//---------------------------------------------------------------------------------------
vector<Particle> read_in_Millennium_Run_galaxy_catalog(const string MilleCata)
{
    string ipfname {MilleCata};
    ifstream ifs {ipfname, ios_base::binary};
    if(!ifs) 
    {   
        cout << "!Reading " + ipfname + " with error..." << endl;
        terminate();
    }


    vector<Particle> p;

    std::chrono::steady_clock::time_point begin0, end0;

    string extension = ipfname.substr(ipfname.find_last_of(".") + 1);
    string ministr   = ipfname.substr(ipfname.find_last_of(".") - strlen("mini"), strlen("mini"));

    int miniflag = (ministr=="mini") ? 1 : 0;
    
    //---------------------------------------------------------------------------------------
    //---------------------------------read if in ASCII--------------------------------------
    //---------------------------------------------------------------------------------------
    if(extension=="ascii"||extension=="ASCII")
    {
        cout << "Reading ASCII file..." << endl;
        begin0 = std::chrono::steady_clock::now();

        float x, y, z;                              // position in Mpc/h;
        float vx, vy, vz;                           // velocity in km/s;
        float Mag_u, Mag_g,                         // total galaxy magnitudes in ----
            Mag_r, Mag_i, Mag_z;                    // ---- (AB) standard SDSS filters
        float BulgeMag_u, BulgeMag_g,
            BulgeMag_r, BulgeMag_i, BulgeMag_z;     // bulge magnitude only
        float StellarMass, BulgeMass, ColdGas, 
            HotGas, EjectedMass, BlackHoleMass, Sfr;// all mass in 10^10Msun/h, Sfr in Msun/yr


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
    //---------------------------------------------------------------------------------------
    //---------------------------------if in binary------------------------------------------
    //---------------------------------------------------------------------------------------
    else if(extension=="bin"||extension=="BIN")
    {
        cout << "Reading binary file..." << endl;
        begin0 = std::chrono::steady_clock::now();
        
        unsigned int Total;                         // read in header of file
        if(miniflag)
        {
            unsigned short x;
            readBigEndian(ifs, x);
            Total = x;
        }
        else
        {
            readBigEndian(ifs, Total);
        }

        p.resize(Total);                            // vector of Particles p
        
        Particle x;
        int L = x.size();                           // number of parameter of each Particle
        float* a = new float[Total * L];

        for(int i = 0; i < L; ++i)
            for(int j = 0; j < Total; ++j)
                {
                    readBigEndian(ifs, a[i+j*L]);   // read all particle data
                }                                   // it takes seconds of time
        
        for(int i = 0; i < Total; ++i)
        {
            p[i].init(&a[i*L]);                     // assign to vector p
        }

        delete[] a;
        end0 = std::chrono::steady_clock::now();
    }
    //---------------------------------------------------------------------------------------
    //---------------------------------invalid file------------------------------------------
    //---------------------------------------------------------------------------------------
    else
    {
        cout << "<" + ipfname + "> File has no valid extension, Abort " << endl;
        terminate();
    }


    std::cout << "---Number of Particles: " << p.size() << std::endl;

    std::cout << std::endl;

    std::cout << "Time difference 0 Read Particles = " 
    << std::chrono::duration_cast<std::chrono::milliseconds>(end0 - begin0).count()
    << "[ms]" << std::endl;

    return p;
}

template<class T> double* scaling_function_coefficients(vector<T>& p, vector<double>& phi, const int L , const double SimBoxL)
{
    auto s = new double[L*L*L]();         // density field coefficients in v_j space

    const int phiStart   = phi[phi.size() - 2];
    const int phiEnd     = phi[phi.size() - 1];
    const int phiSupport = phiEnd - phiStart;
    const int SampRate   = (phi.size() - 2) / phiSupport;
    cout << "==SampRate: " << SampRate << endl;
    const double ScaleFactor {L/SimBoxL};   //used to rescale particle coordinates
    cout << "==phiSupport: "<< phiSupport << endl;

    vector<int> step(phiSupport);
    for(int i = 0; i < phiSupport; ++i)
        step[i] = i * SampRate;

    std::chrono::steady_clock::time_point begin1 = std::chrono::steady_clock::now();

    for(int n = 0; n < p.size(); ++n)
    {
        // rescale the particle coordinates to MRA framework
        double xx = p[n].x * ScaleFactor;
        double yy = p[n].y * ScaleFactor;
        double zz = p[n].z * ScaleFactor;

        // get the 'Coarse' and 'Finer' coodinate, e.g. if
        // position p == 63.25678, then c == 63, f == 256
        int xxc = xx, xxf = SampRate * (xx - xxc);      
        int yyc = yy, yyf = SampRate * (yy - yyc);      
        int zzc = zz, zzf = SampRate * (zz - zzc);

        for(int i = 0; i < phiSupport; ++i)
            for(int j = 0; j < phiSupport; ++j)
                for(int k = 0; k < phiSupport; ++k)
                {
                    s[((xxc - i) & (L - 1)) * L * L+ ((yyc - j) & (L - 1)) * L + ((zzc - k) & (L - 1))] 
                    += phi[xxf + step[i]] * phi[yyf + step[j]] * phi[zzf + step[k]];
                }
                    
    }

    std::chrono::steady_clock::time_point end1 = std::chrono::steady_clock::now();
    std::cout << "Time difference 1 sfc3d = " 
    << std::chrono::duration_cast<std::chrono::milliseconds>(end1 - begin1).count()
    << "[ms]" << std::endl;

    cout << s[7*L*L+9*L+10] << endl;
    return s;
}


/*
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
*/
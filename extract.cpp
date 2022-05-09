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


int main()
{
    //================================ evaluate constants ===================================

    constexpr int J {7};                    //Multi-Resolution-Analysis (MRA) scale parameter
    constexpr int L {1<<J};                 //MRA space length
    constexpr int L2{L<<1};
    constexpr int N {L*L*L};
    const int C {0};                        //window function, 0:shell, 1:sphere, 2:Gaussian
    const int R {8};                        //window radius R in Mpc/h
    const double SimBoxL {62.5};            //simulation box length in Mpc/h
    const double ScaleFactor {L/SimBoxL};   //used to rescale particle coordinates

    //std::cout << "---Grid 3d L = "<< L << "^3"<< std::endl;

    //=======================================================================================
    //||||||||||||||||||||||||||||| read in phi & convol result |||||||||||||||||||||||||||||
    //=======================================================================================
    
    
    const int phiGenus   {2};                     //Daubechies Wavelet Genus n
    const int phiStart   {0};                     //Wavelet Phi0() has compact support, 
    const int phiEnd     {2*phiGenus - 1};        //start in x == 0, end in phi_end == 2n-1
    const int phiSupport {phiEnd - phiStart};     //Wavelet Phi0() has compact support 
    const int SampRate   {1000};                  //Wavelet Phi sampling rate (points / 1)

    vector<int> step(phiSupport);
    for(int i = 0; i < phiSupport; ++i)
        step[i] = i * SampRate;
    
    const string DIREC {"/Users/feng/Public"};
    const string RESOL {"L" + to_string(L)};
    const string RADII {"R" + to_string(R)};
    const string GENUS {"DaubG" + to_string(phiGenus)};

    //---------------------------------read in phi-------------------------------------------
    string iwfname {DIREC + "/wfile/DaubechiesG" + to_string(phiGenus) + "Phi.bin"};
    ifstream iwfs{iwfname, ios_base::binary};
    if(!iwfs) 
    {   
        cout << "!Reading " + iwfname + " with error..." << endl;
        return 0;
    }
    
    double temp;

    vector<double> phi;

    while (iwfs.read(as_bytes(temp), sizeof(double)))
    {
        phi.push_back(temp);
    }
    
    std::cout << "---Wavelet phi supports: " << phiSupport << '\n';
    std::cout << "---Sampling points: " << phi.size() << '\n';

    //---------------------------------read in convl result----------------------------------
    string icfname {DIREC + "/output/Convl" + GENUS + RADII + RESOL + ".bin"};
    ifstream icfs {icfname, ios_base::binary};
    if(!icfs) 
    {   
        cout << "!Reading " + icfname + " with error..." << endl;
        return 0;
    }

    auto s = new double [L][L][L];
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
                icfs.read(as_bytes(s[i][j][k]),sizeof(double));
    
    //=======================================================================================
    //|||||||||||||||||||||||||||||||| read in particle data ||||||||||||||||||||||||||||||||
    //=======================================================================================
    //----- Millennium Run galaxy catalog, croton_etal
    //----- https://wwwmpa.mpa-garching.mpg.de/galform/agnpaper/
    //---------------------------------------------------------------------------------------

    string ipfname {DIREC + "/simdata/croton_etal/croton_etal.ugriz.bin"};
    ifstream ifs {ipfname, ios_base::binary};
    if(!ifs) 
    {   
        cout << "!Reading " + ipfname + " with error..." << endl;
        return 0;
    }
    string opfilename {DIREC + "/output/DensityField" + GENUS + RESOL + ".bin"};
    ofstream ofs {opfilename};
    if(!ofs) 
    {   
        cout << "!Opening " + opfilename + " with error..." << endl;
        return 0;
    }

    //---------------------------------------------------------------------------------------

    vector<Particle> p;

    std::chrono::steady_clock::time_point begin0, end0;
    string extension = ipfname.substr(ipfname.find_last_of(".") + 1);

    //---------------------------------read if in ASCII--------------------------------------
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
    //---------------------------------if in binary------------------------------------------
    else if(extension=="bin"||extension=="BIN")      
    {
        cout << "Reading binary file..." << endl;
        begin0 = std::chrono::steady_clock::now();
        
        unsigned int Total;
        readBigEndian(ifs, Total);                  // read in header of file
        p.resize(Total);
        
        Particle x;
        int L = x.size();                           // number of parameter of each Particle
        float* a = new float[Total * L];

        for(int i = 0; i < L; ++i)
            for(int j = 0; j < Total; ++j)
                {
                    readBigEndian(ifs, a[i+j*L]);   // read in all particle data
                }                                   // it takes seconds of time
        
        for(int i = 0; i < Total; ++i)
        {
            p[i].init(&a[i*L]);                     // assign to vector p
        }

        delete[] a;
        end0 = std::chrono::steady_clock::now();
    }
    //---------------------------------------------------------------------------------------
    else
    {
        cout << "<" + ipfname + "> File has no valid extension, Abort " << endl;
        return 0;
    }

    std::cout << "Time difference 0 Read in Particles = " 
    << std::chrono::duration_cast<std::chrono::milliseconds>(end0 - begin0).count()
    << "[ms]" << std::endl;

    std::cout << "---Number of Particles: " << p.size() << std::endl;
    

    //=======================================================================================
    //|||||||||||||||||||||||||||||||||||| Result interpret |||||||||||||||||||||||||||||||||
    //=======================================================================================
    //print out grid value
    
    vector<double> result;
    for(int n = 0; n < p.size(); ++n)
    {
        double sum {0};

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
                    sum += s[(xxc - i) & (L - 1)][(yyc - j) & (L - 1)][(zzc - k) & (L - 1)] 
                            * phi[xxf + step[i]] * phi[yyf + step[j]] * phi[zzf + step[k]];
                }

        result.push_back(sum);        
    }

    double Expect, Calcul{0}, sigma_R{0};
    Expect = 4./3. * M_PI * pow((R * ScaleFactor), 3) / N * p.size();
    cout << "Expectation of convolved Particle Numbers: " << Expect << endl;

    for(auto x : result) Calcul += x;
    Calcul /= result.size();
    cout << "Calculation of convolved Particle Numbers: " << Calcul << endl;

    for(auto x : result) sigma_R += (x - Expect) * (x - Expect);
    sigma_R /= result.size();
    cout << "sigma_" << R <<": " << sigma_R << endl;
}
#include<iostream>
#include<fstream>
#include<string>
#include<vector>
#include<cmath>
#include<random>
#include<chrono>
#include<bitset>
#include"mracs.hpp"

using namespace std;

#define INASCII 0


int Resolution;                    // MRA scale parameter J
int phiGenus;                      // Daubechies Wavelet Genus n
int SampRate;                      // Wavelet Phi sampling rate (points / 1)
int KernelFunc;                    // window function, 0:shell, 1:sphere, 2:Gaussian
double Radius;                     // window radius R in Mpc/h
double SimBoxL; 

std::string DIREC;
std::string RESOL;
std::string RADII;
std::string GENUS;
std::string MilleCata;




int main()
{
    
    //================================ evaluate constants ===================================

    constexpr int J {7};                    //Multi-Resolution-Analysis (MRA) scale parameter
    constexpr int L {1<<J};                 //MRA space length
    constexpr int L2{L<<1};
    constexpr int N {L*L*L};
    const int C {0};                        //window function, 0:shell, 1:sphere, 2:Gaussian
    const double R {8.9};                        //window radius R in Mpc/h
    const double SimBoxL {62.5};            //simulation box length in Mpc/h
    const double ScaleFactor {L/SimBoxL};   //used to rescale particle coordinates

    std::cout << "---------------------------------------------------" << std::endl;
    std::cout << "------------------ MRA_CS Starting... -------------" << std::endl;
    std::cout << "---------------------------------------------------" << std::endl;
    std::cout << "---Grid 3d L = "<< L << "^3"<< std::endl;

    //=======================================================================================
    //|||||||||||||||||||||||||||||| read in wavelets phi data ||||||||||||||||||||||||||||||
    //=======================================================================================
    //---- numerical value of Daubechies scaling function of genus X, locate in closed
    //---- interval [0, 2X-1] with sampling rate 1000 points per unit length (points / 1)
    //---------------------------------------------------------------------------------------
    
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

    string iwfname {DIREC + "/wfile/DaubechiesG" + to_string(phiGenus) + "Phi.bin"};
    ifstream iwfs{iwfname, ios_base::binary};
    if(!iwfs) 
    {   
        cout << "!Reading " + iwfname + " with error..." << endl;
        return 0;
    }
    string ocfname {DIREC + "/output/Convl" + GENUS + RADII + RESOL + ".bin"};
    ofstream ocfs {ocfname};
    if(!ocfs) 
    {   
        cout << "!Opening " + ocfname + " with error..." << endl;
        return 0;
    }
    
    double temp;

    vector<double> phi;
    while (iwfs.read(as_bytes(temp), sizeof(double)))
    {
        phi.push_back(temp);
    }
    
    std::cout << "---Daubechies phi genus: " << phiGenus << std::endl;
    std::cout << "---Wavelet phi supports: [0," << phiSupport << ") \n";
    std::cout << "---Sampling points: " << phi.size() << '\n';
    
    

    //=======================================================================================
    //|||||||||||||||||||||||||||||||| read in particle data ||||||||||||||||||||||||||||||||
    //=======================================================================================
    //----- Millennium Run galaxy catalog, croton_etal
    //----- https://wwwmpa.mpa-garching.mpg.de/galform/agnpaper/
    //---------------------------------------------------------------------------------------

    string ipfname {DIREC + "/simdata/croton_etal/croton_etal.ugriz.mini.bin"};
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

    vector<Particle> p;

    std::chrono::steady_clock::time_point begin0, end0;

    string extension = ipfname.substr(ipfname.find_last_of(".") + 1);
    string ministr   = ipfname.substr(ipfname.find_last_of(".") - strlen("mini"), strlen("mini"));

    int miniflag = (ministr=="mini") ? 1 : 0;

    //cout << ministr << " " << miniflag << endl;
    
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
        return 0;
    }


    std::cout << "---Number of Particles: " << p.size() << std::endl;

    std::cout << std::endl;

    std::cout << "Time difference 0 Read Particles = " 
    << std::chrono::duration_cast<std::chrono::milliseconds>(end0 - begin0).count()
    << "[ms]" << std::endl;


    
    
    //=======================================================================================
    //|||||||||||||||||||||||||||||||||||||||| sfc3d ||||||||||||||||||||||||||||||||||||||||
    //=======================================================================================

    auto s = new double[L][L][L]();         // density field coefficients in v_j space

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
                    s[(xxc - i) & (L - 1)][(yyc - j) & (L - 1)][(zzc - k) & (L - 1)] 
                    += phi[xxf + step[i]] * phi[yyf + step[j]] * phi[zzf + step[k]];
                }
                    
    }
    

    std::chrono::steady_clock::time_point end1 = std::chrono::steady_clock::now();
    std::cout << "Time difference 1 sfc3d = " 
    << std::chrono::duration_cast<std::chrono::milliseconds>(end1 - begin1).count()
    << "[ms]" << std::endl;

    //cout << s[7][9][10] << endl;
    cout << endl;
    
    //---------------------------------------------------------------------------------------
    //------------------------------------ write out s --------------------------------------
    //---------------------------------------------------------------------------------------
    double sum {0};
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
            {
                sum += s[i][j][k];
                ofs.write(as_bytes(s[i][j][k]), sizeof(double));
                //ofs << s[i][j][k] << '\t';
            }

    //std::cout << "sum sfc3d = " << sum << std::endl;
    
    /*
    //print convl sfc
    std::cout << "---s ----" << std::endl;
    const int Lstride = L >> 2;

    for(int i = 0; i < L; i += Lstride)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < L; j += Lstride)
        {
            for(int k = 0; k < L; k += Lstride)
            {
                std::cout << s[i][j][k] << " ";
            }
            std::cout << endl;
        }
    }
    std::cout << endl;
    */
    

    //=======================================================================================
    //|||||||||||||||||||||||||||||||||||||||| wfc3d ||||||||||||||||||||||||||||||||||||||||
    //=======================================================================================


    phi.push_back(phiStart);
    phi.push_back(phiEnd);
    //cout << phi.size() << endl;
    
    double* PowerPhi = PowerSpectrum(phi, 0, 1, L);
    
    std::chrono::steady_clock::time_point begin2 = std::chrono::steady_clock::now();
    

    const double DeltaXi = 1./(L);
    //cout << "R*ScaleFactor*L= " << R*ScaleFactor << " DeltaXi= " << DeltaXi << endl;

    auto w = new double[L][L][L]();         //window function coefficients in v_j space
    
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
                w[i][j][k] = PowerPhi[i] * PowerPhi[j] * PowerPhi[k]
                             * WindowFunction_Sphere(R*ScaleFactor, i*DeltaXi, j*DeltaXi, k*DeltaXi);
    

    std::chrono::steady_clock::time_point end2 = std::chrono::steady_clock::now();
    std::cout << "Time difference 2 wfc3d = " 
    << std::chrono::duration_cast<std::chrono::milliseconds>(end2 - begin2).count()
    << "[ms]" << std::endl;

    //cout << w[7][9][10] << endl;
    //cout.precision(12);
    /*
    double sumt{0};
    auto t = new double[L][L][L]();
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
            {
                t[i][j][k] =  WindowFunction_Sphere(R*ScaleFactor, i*DeltaXi, j*DeltaXi, k*DeltaXi);
                sumt += t[i][j][k];
            }

    std::cout << "---t---------------------t----" << std::endl;
    
    for(int i = 0; i < L; i += Lstride)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < L; j += Lstride)
        {
            for(int k = 0; k < L; k += Lstride)
            {
                std::cout << t[i][j][k] << " ";
            }
            std::cout << endl;
        }
    }
    std::cout << endl;
    sumt /= N;
    cout << "------------sumt= " << sumt << endl;
    
     //print convl wfc
    std::cout << "---w ----" << std::endl;
    for(int i = 0; i < L; i += Lstride)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < L; j += Lstride)
        {
            for(int k = 0; k < L; k += Lstride)
            {
                std::cout << w[i][j][k] << " ";
            }
            std::cout << endl;
        }
    }
    std::cout << endl;
    

    auto wc = new double[L][L][L2]();
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
                wc[i][j][k*2] = w[i][j][k];

    FFT3D_CUBIC(**wc, J, 0);

    std::cout << "---FFT Backward wc ----" << std::endl;
    //const int Lstride = L >> 2;

    for(int i = 0; i < L; i += Lstride)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < L; j += Lstride)
        {
            for(int k = 0; k < L; k += Lstride)
            {
                std::cout << wc[i][j][2*k]/N << " ";
                std::cout << wc[i][j][2*k+1]/N << " ";
            }
            std::cout << endl;
        }
    }
    std::cout << endl;

    //print sum
    double wsumr{0}, wsumi{0};
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
            {
                wsumr += wc[i][j][2*k];
                wsumi += wc[i][j][2*k+1];
            }
    wsumi /= N;
    wsumr /= N;

    cout << "wsumi= " << wsumi << endl << "wsumr= " << wsumr << endl;
    cout << "average = " << wsumr/N << endl << "average should be: ";
    cout << (4.*M_PI*pow(R*ScaleFactor,3)/3.)/N << endl;
    */
    //=======================================================================================
    //|||||||||||||||||||||||||||||||||| convl sfc: s^tidle 3d ||||||||||||||||||||||||||||||
    //=======================================================================================

    std::chrono::steady_clock::time_point begin3 = std::chrono::steady_clock::now();

    auto sc = new double [L][L][L2]();
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
                sc[i][j][k*2] = s[i][j][k];
    //delete[] s;
    

    FFT3D_CUBIC(**sc, J, 1);
    
    //inner product
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
            {
                sc[i][j][k*2]   *= w[i][j][k];
                sc[i][j][k*2+1] *= w[i][j][k];
            }
    delete[] w;
    
    FFT3D_CUBIC(**sc, J, 0);
    

    std::chrono::steady_clock::time_point end3 = std::chrono::steady_clock::now();
    std::cout << "Time difference 3 s^tidle3d = "
    << std::chrono::duration_cast<std::chrono::milliseconds>(end3 - begin3).count()
    << "[ms]" << std::endl;
    
    //---------------------------------------------------------------------------------------
    //--------------------------------- write out convl sfc ---------------------------------
    //---------------------------------------------------------------------------------------
    /*
    //check!
    //print convl sfc
    std::cout << "---FFT Backward sc ----" << std::endl;
    //const int Lstride = L >> 2;

    for(int i = 0; i < L; i += Lstride)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < L; j += Lstride)
        {
            for(int k = 0; k < L; k += Lstride)
            {
                std::cout << sc[i][j][2*k]/N << " ";
                std::cout << sc[i][j][2*k+1]/N << " ";
            }
            std::cout << endl;
        }
    }
    std::cout << endl;
    */
    //print sum
    double sumr{0}, sumi{0};
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
            {
                sumr += sc[i][j][2*k];
                sumi += sc[i][j][2*k+1];
            }
    sumi /= N;
    sumr /= N;
    cout << endl;
    cout << "sumi= " << sumi << endl << "sumr= " << sumr << endl;
    cout << "average = " << sumr/N << endl << "average should be: ";
    cout << p.size()*(4.*M_PI*pow(R*ScaleFactor,3)/3.)/N << endl;


    

    //write out convl sfc
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
            {
                s[i][j][k] = sc[i][j][2*k] / N;
                ocfs.write(as_bytes(s[i][j][k]), sizeof(double));
                //ocfs << sc[i][j][k] << '\t';
            }


    cout << s[0][0][0] << " " << s[0][0][1] << " " << s[0][0][2] << endl;
    cout << s[1][2][3] << " " << s[1][2][4] << " " << s[1][4][2] << endl;
    
    //=======================================================================================
    //|||||||||||||||||||||||||||||||||||| Result interpret |||||||||||||||||||||||||||||||||
    //=======================================================================================
    //print out grid value
    default_random_engine e;
    uniform_real_distribution<double> u(0,L);
    vector<double> result;
    for(int n = 0; n < p.size(); ++n)
    {
        double sum {0};

        //random coordinate (xx,yy,zz)
        double xx = u(e);
        double yy = u(e);
        double zz = u(e);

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

    for(auto x : result) sigma_R += (x / Expect - 1) * (x / Expect - 1);
    sigma_R /= result.size();
    cout << "sigma_" << R <<": " << sqrt(sigma_R) << endl << endl;
    
    
}
/*
    
    double sigma_8{0};
    double average = sum/N;
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
                sigma_8 += pow(sc[i][j][2*k]/N-average,2);
    cout << average << endl;
    cout << "fake sigma_8: " << sigma_8/N << endl;
    
    
    
    //================================== wfc3d ========================================
    //phi(x)phi(y)phi(z)
    for(int i = 0; i < L/2; ++i)
        for(int j = 0; j < L/2; ++j)
            for(int k = 0; k < L/2; ++k)
            {
                double temp = WindowFunction_Sphere(i/L-0.5, R)*WindowFunction_Sphere(i/L-0.5, R)*WindowFunction_Sphere(i/L-0.5, R)
                for(int ti = 0; ti < 2; ++ti)
                    for(int tj = 0; tj < 2; ++tj)
                        for(int tk = 0; tk < 2; ++tk)
                            w[i + ti*L/2][j + tj*L/2][k + tk*L/2] = temp;
            }
    switch (C)
    {
    case 0:
        
        break;
    
    default:
        break;
    }
}

double f(double x)
{
    WindowFunction_Sphere()
};

double Radius(double x, double y, double z)
{
    return sqrt(x*x + y*y + z*z);
};

*/

/*
for(int n = 0; n < p.size(); ++n)
{
    //---------scale to wavelet box size----------
    p[n].x *= ScaleFactor;
    p[n].y *= ScaleFactor;
    p[n].z *= ScaleFactor;

    //-----get the 'Coarse' and 'Finer' coodinate-----
    pc[n][0] = int(p[n].x);
    pc[n][1] = int(p[n].y);
    pc[n][2] = int(p[n].z);

    pf[n][0] = int((p[n].x - int(p[n].x)) * SampRate);
    pf[n][1] = int((p[n].y - int(p[n].y)) * SampRate);
    pf[n][2] = int((p[n].z - int(p[n].z)) * SampRate);
}

for(int n = 0; n < p.size(); ++n)
{
    ParticleCrush(pf[n], phi, s1);  //calculate 'n' th particle's coefficients and store it in array s1

    for(int i = 0; i < 7; ++i)
    {
        for(int j = 0; j < 7; ++j)
        {
            for(int k = 0; k < 7; ++k)
            {
                S[iTr(pc[n][0] - i)][iTr(pc[n][1] - j)][iTr(pc[n][2] - k)] += s1[i][j][k];
            }
        }
    }
}

//---Transfer index back into intervel [0,L], so the total particle mass is conserved---
int iTr(int x)
{
    if(x >= 0)
        return x;
    else
        return x + 32;
}

//---Take one particle and project to compact support wavelets phi space---
void ParticleCrush(int& Pf, const vector<double>& Phi, double& OPS)
{
    //l = 2*span -1 , span == 7, shift (6, 6, 6)
    vector<int> step;
    for(int i = 0; i < 7; ++i) step[i] = 1000 * i;

    for(int i = 0; i < 7; ++i)
    {
        for(int j = 0; j < 7; ++j)
        {
            for(int k = 0; k < 7; ++k)
            {
                OPS[i][j][k] = Phi[Pf[][0] + step[i]] * Phi[Pf[][1] + step[j]] * Phi[Pf[][2] + step[k]];
            }
        }
    }
}

*/





/*
void main()
{
    ifstream ifs {iname, ios_base::binary};
    if(!ifs) erroe("can't open input file ", iname);
    vector<double> v[][3];
    for(double x; ifs.read())
    int N = 1000;       //particle numbers N
    int j = 10;
    int ll = pow(2, 10);
    vector<double> s[ll][ll][ll]{0};
    for(i = 0; i < N - 1; ++i)
        count()
}

void sfc3d(const vector<double>& v[][3], vector<double>& s[L][L][L])
{

}

void count(vector<double> n[], vector<double>& s)
{
    //int lx{0}, ly{0}, lz{0};

}

vector<double> v[][3];

for()


*/
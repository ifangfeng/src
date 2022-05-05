#include<iostream>
#include<fstream>
#include<string>
#include<vector>
#include<complex>
#include<cmath>
#include<chrono>
//#include<utility>
//#include"fourier.hpp"
#include"mracs.hpp"

using namespace std;


/*
double* Spectrum1(std::vector<double>& v, double k0, double k1, int N_k)
//read in Real Value Vector v, return an array s, which store the continuous fourier
//transform of v, located in frequency space [k0, k1) with N_k sampling points
{
    int N_x= v.size()-2;
    double x0 = v[v.size()-2];
    double x1 = v[v.size()-1];
    
    const double TwoPi {2*M_PI};
    const double Delta_x {(x1-x0)/N_x};
    const double Delta_k {(k1-k0)/N_k};

    double Real, Image, Temp;
    double Phase = -TwoPi * k0 * x0;
    double DeltaPhase = -TwoPi * k0 * Delta_x;
    
    double* s = new double[N_k * 2]();
    for(int i = 0; i < N_k; ++i)
    {
        for(int j = 0; j < N_x; ++j)
        { 
            Phase = -TwoPi * (k0 + i * Delta_k) * (x0 + j * Delta_x);
            Real  = cos(Phase);
            Image = sin(Phase);
            Temp = v[j] * Delta_x;
            s[2*i]   += Temp * Real;  //- v[2*j+1] * Image;
            s[2*i+1] += Temp * Image; //+ v[2*j+1] * Real;
        }
    }
    return s;
}

double* Spectrum(std::vector<double>& v, double k0, double k1, int N_k)
//faster but slightly less accuate than Spectrum1()
{
    int N_x = v.size()-2;
    double x0 = v[v.size()-2];
    double x1 = v[v.size()-1];
    
    const double TwoPi {2*M_PI};
    const double Delta_x {(x1-x0)/N_x};
    const double Delta_k {(k1-k0)/N_k};

    double Real, Image, Temp, Phase;
    double PhaseOut = -TwoPi * k0 * x0;
    double DeltaPhase = -TwoPi * k0 * Delta_x;
    const double dPhaseOut = -TwoPi * Delta_k * x0;
    const double dDeltaPhase = -TwoPi * Delta_k * Delta_x;
    
    double* s = new double[N_k * 2]();
    for(int i = 0; i < N_k; ++i)
    { 
        for(int j = 0; j < N_x; ++j)
        { 
            Real  = cos(Phase);
            Image = sin(Phase);
            Temp = v[j] * Delta_x;
            s[2*i]   += Temp * Real;  //- v[2*j+1] * Image;
            s[2*i+1] += Temp * Image; //+ v[2*j+1] * Real;
            Phase += DeltaPhase;
        }
        PhaseOut += dPhaseOut;
        Phase = PhaseOut;
        DeltaPhase += dDeltaPhase;
    }
    return s;
}

double* PowerSpectrum(std::vector<double>& v, double k0, double k1, int N_k)
//read in Real Value Vector v, calculate its power spectrum located in 
//frequency space [k0, k1) with N_k sampling points, return as array p[]
{
    double* s = Spectrum(v, k0, k1, N_k);
    double* p = new double[N_k];
    for(int i = 0; i < N_k; ++i)
        p[i] = s[2*i] * s[2*i] + s[2*i+1] * s[2*i+1];
    delete[] s;
    return p;
}

double WindowFunction_Shell(double R, double ki, double kj, double kk);
double WindowFunction_Sphere(double R, double ki, double kj, double kk);
double WindowFunction_Gaussian(double R, double ki, double kj, double kk);
#define TWOPI M_PI*2
//shell window function: sin(kR)/kR
double WindowFunction_Shell(double R, double ki, double kj, double kk)
{
    double k = sqrt(ki * ki + kj * kj + kk * kk);
    if(k == 0) return 1.;
    double Phase = TWOPI * k * R;
    return sin(Phase)/Phase;
};

//sphere window function: 3[sin(kR)-kRcos(kR)]/(kR)^3
double WindowFunction_Sphere(double R, double ki, double kj, double kk)
{
    double k = sqrt(ki * ki + kj * kj + kk * kk);
    if(k == 0) return 1.;
    double Phase = TWOPI * k * R;
    return 3*(sin(Phase)-Phase*cos(Phase))/pow(Phase,3);
};

//Gaussian window function: e^(-(1/2)(kR)^2)
double WindowFunction_Gaussian(double R, double ki, double kj, double kk)
{
    double k = sqrt(ki * ki + kj * kj + kk * kk);
    double Phase = TWOPI * k * R;
    return pow(1/M_E,Phase*Phase/2);
}*/


int main()
{
    string ifname{"/Users/feng/Public/wfile/DaubechiesG4Phi.bin"};
    ifstream ifs(ifname, ios::binary);
    vector<double> phi; double temp;
    while(ifs.read(as_bytes(temp), sizeof(double)))
        phi.push_back(temp);

    double phi_start{0};
    double phi_end{7};

    phi.push_back(phi_start);
    phi.push_back(phi_end);
    cout << phi.size() << endl;
    //for(auto i : phi) cout << i << " ";
    //cout << endl;
    const int J{8};
    const int L{1<<J};
    const double R{8}; //Mpc/h

    //double* phiSptrm = Spectrum(phi, 0, 1, L);
    
    cout << "L="<< L << endl;
    std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
    double* PowerPhi = PowerSpectrum(phi, 0, 1, L);
    std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
    std::cout << "Time difference 1 = " << std::chrono::duration_cast<std::chrono::milliseconds>(end - begin).count() << "[ms]" << std::endl;

    
    double DeltaXi = 1./L;
    auto w = new double[L][L][L];
    
    std::chrono::steady_clock::time_point begin2 = std::chrono::steady_clock::now();
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
                w[i][j][k] = PowerPhi[i] * PowerPhi[j] * PowerPhi[k] * WindowFunction_Sphere(R, i*DeltaXi, j*DeltaXi, k*DeltaXi);
        
    std::chrono::steady_clock::time_point end2 = std::chrono::steady_clock::now();
    std::cout << "Time difference 2 = " << std::chrono::duration_cast<std::chrono::milliseconds>(end2 - begin2).count() << "[ms]" << std::endl;
    
    /*
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
                w[i][j][k] *= WindowFunction_Sphere(R, i*DeltaXi, j*DeltaXi, k*DeltaXi);
    */ 


    cout << DeltaXi << endl;
    cout << endl;
    cout << "=====PowerPhi=====" << endl;
    for(int i = 0; i < L; i += 2)
        cout << PowerPhi[i] << " ";
    cout << endl;
    cout << "=====w[L][L][L]=====" << endl;
    cout << w[88][87][8] << " " << w[5][60][7] << " " << w[7][60][5] << " " << w[60][0][1] << " haha ";
    cout << w[40][50][60] << " " << w[50][60][40] << " " << w[40][60][50] << " " << w[50][40][60] 
        << " " << w[60][40][50] << " " << w[60][50][40] << endl;

    
    /*L=256, t=175ms
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
            {
                w[i][j][k][0] = phiSptrm[2*i] * phiSptrm[2*j] * phiSptrm[2*k];
                w[i][j][k][1] = phiSptrm[2*i+1] * phiSptrm[2*j+1] * phiSptrm[2*k+1];
            }
    */
   /*L=256, t=206ms
   for(int i = 0; i < L; ++i)
        for(int j = i; j < L; ++j)
            for(int k = j; k < L; ++k)
            {
                Real  =  phiSptrm[2*i] * phiSptrm[2*j] * phiSptrm[2*k];
                Image =  phiSptrm[2*i+1] * phiSptrm[2*j+1] * phiSptrm[2*k+1];

                w[i][j][k][0] = w[i][k][j][0] = w[j][k][i][0] = w[j][i][k][0] = w[k][i][j][0] = w[k][j][i][0] = Real;
                w[i][j][k][1] = w[i][k][j][1] = w[j][k][i][1] = w[j][i][k][1] = w[k][i][j][1] = w[k][j][i][1] = Image;

            }
    */
    
    //cout << phi.size() << " " << &phi << endl;
    //cout << *phi[] << " " << &phi[0] << " " << &phi[1] << " " << &phi[phi.size()-1] << endl;
    //cout << "hh" << &phi[phi.size()] << " " << &phi[phi.size()+1] << endl;
    /*
    const int n{3};
    const int N=pow(2,n);
    double a[N];
    for(int i = 0; i < N; ++i)
        a[i]=phi[i];

    cout << endl << "Original data:" << endl;
    for(int i = 0; i < N ; ++i)
        cout << a[i] << " ";
    cout << endl;

    cout << endl << "FFT forward data:" << endl;
    FFT(a,n-1,1);
    for(int i = 0; i < N ; ++i)
        cout << a[i] << " ";
    cout << endl;
    cout << endl << "FFT backward data:" << endl;
    FFT(a,n-1,0);
    for(int i = 0; i < N ; ++i)
        cout << 2*a[i]/N << " ";
    cout << endl;
    */
}

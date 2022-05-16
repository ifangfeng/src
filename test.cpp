#include"mracs.hpp"




//=======================================================================================
//||||||||||||||| sfc3d (scaling function coefficients of density field) ||||||||||||||||
//=======================================================================================
double* scaling_function_coefficients(std::vector<Particle>& p, std::vector<double>& phi, const int J , const double SimBoxL)
{
    const int L          = 1 << J;
    const int phiStart   = phi[phi.size() - 2];
    const int phiEnd     = phi[phi.size() - 1];
    const int phiSupport = phiEnd - phiStart;
    const int SampRate   = (phi.size() - 2) / phiSupport;
    const double ScaleFactor {L/SimBoxL};   //used to rescale particle coordinates


    auto s = new double[L*L*L]();         // density field coefficients in v_j space

    std::vector<int> step(phiSupport);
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

    return s;
}

/*
//read in Real Value Vector v, return an array s, which store the continuous fourier
//transform of v, located in frequency space [k0, k1) with N_k sampling points
double* Spectrum1(std::vector<double>& v, double k0, double k1, int N_k)
{
    int N_x= v.size()-2;
    double x0 = v[v.size()-2];
    double x1 = v[v.size()-1];
    
    //const double TWOPI {2*M_PI};
    const double Delta_x {(x1-x0)/N_x};
    const double Delta_k {(k1-k0)/N_k};

    double Real, Image, Temp;
    double Phase = -TWOPI * k0 * x0;
    double DeltaPhase = -TWOPI * k0 * Delta_x;
    
    double* s = new double[N_k * 2]();
    for(int i = 0; i < N_k; ++i)
    {
        for(int j = 0; j < N_x; ++j)
        { 
            Phase = -TWOPI * (k0 + i * Delta_k) * (x0 + j * Delta_x);
            Real  = cos(Phase);
            Image = sin(Phase);
            Temp = v[j] * Delta_x;
            s[2*i]   += Temp * Real;  //- v[2*j+1] * Image;
            s[2*i+1] += Temp * Image; //+ v[2*j+1] * Real;
        }
    }
    return s;
}
*/

//calculate two array's inner product and store result in the first one
void inner_product0(double* v0, double* v1, int N)
{
    for(int i = 0; i < N; ++i)
        v0[i] *= v1[i];
}

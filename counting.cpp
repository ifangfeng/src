#include"mracs.hpp"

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

#define TESTPOINTS 100



int main()
{
    read_parameter();

    auto phi = read_in_phi(phiGenus, DIREC);
    auto g   = read_in_Millennium_Run_galaxy_catalog(MilleCata);
    auto s   = scaling_function_coefficients(g, phi, Resolution, SimBoxL);
    auto w   = window_function_coefficients(phi, Resolution, SimBoxL, Radius);

    specialized_convolution_3d(s, w, Resolution);


    std::vector<Particle> p;
    for(auto i : g) 
    {
        Particle temp;
        temp.x = i.x;
        temp.y = i.y;
        temp.z = i.z;
        p.push_back(temp);
    }

    std::default_random_engine e;
    std::uniform_real_distribution<double> u(0, SimBoxL);

    std::vector<Particle> p0;
    for(int i = 0; i < TESTPOINTS; ++i)
    {
        Particle temp;
        temp.x = u(e);
        temp.y = u(e);
        temp.z = u(e);
        p0.push_back(temp);
    }
    
    std::vector<double> projNum;
    std::vector<double> counNum;

    result_interpret(s, Resolution, SimBoxL, phi, p0, projNum, p.size());
    count_in_sphere(Radius, SimBoxL, p, p0, counNum);

    
    std::cout << "-------------------------[Counting]  :  [MRA_CS]  :  [delta]" << std::endl;
    std::setprecision(6);
    for(int i = 0; i < 100; ++i)
        std::cout << std::setw(8) << p0[i].x << std::setw(8) << p0[i].y << std::setw(8) << p0[i].z << " | "
                  << std::setw(8) << counNum[i] << "  " << std::setw(11) << projNum[i]
                  << std::setw(12) << projNum[i]-counNum[i] << std::endl;

    double temp0{0}, temp1{0};
    for(auto x : counNum) temp0 += x;
    for(auto x : projNum) temp1 += x;

    std::cout << "-------average-------------" << "\n";
    std::cout << "Direct counting: " << temp0/counNum.size() << "        " << "MRA_CS: " << temp1/projNum.size() << "\n";

    
}





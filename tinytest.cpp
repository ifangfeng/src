#include<iostream>
#include<fstream>
#include<vector>
#include<string>
#include<chrono>
#include<iomanip>
#include<bitset>
#include"mracs.hpp"
using namespace std;



int main()
{
    const string DIREC {"/Users/feng/Public"};
    string ipfname {DIREC + "/simdata/croton_etal/croton_etal.ugriz.bin3"};
    ifstream ifs {ipfname};
    if(!ifs) 
    {   
        cout << "!Reading " + ipfname + " with error..." << endl;
        return 0;
    }
    
    
    //const int NParameter {23};                         //number of parameters, according to data, e.g.
                                                    //counting elements {x,y,z,vx,vy,vz,Mass,...} == 23
    int NParticle, NParameter;
    readBigEndian(ifs, NParticle);
    
    
    //cout << NParticle << endl;
    //return 0;

    
    float x, y, z;                                 //position in Mpc/h;
    float vx, vy, vz;                              //velocity in km/s;
    float Mag_u, Mag_g,                            //total galaxy magnitudes in ----
           Mag_r, Mag_i, Mag_z;                     //---- (AB) standard SDSS filters
    float BulgeMag_u, BulgeMag_g,
           BulgeMag_r, BulgeMag_i, BulgeMag_z;      //bulge magnitude only
    float StellarMass, BulgeMass, ColdGas, 
           HotGas, EjectedMass, BlackHoleMass, Sfr; //all mass in 10^10Msun/h, Sfr in Msun/yr

    vector<Particle> p(NParticle);
    Particle pt;


    std::chrono::steady_clock::time_point begin0 = std::chrono::steady_clock::now();

    /*
    while(ifs >> x >> y >> z >> vx >> vy >> vz >> Mag_u >> Mag_g >> Mag_r >> Mag_i >> Mag_z >>
        BulgeMag_u >> BulgeMag_g >> BulgeMag_r >> BulgeMag_i >> BulgeMag_z >> StellarMass >>
        BulgeMass >> ColdGas >> HotGas >> EjectedMass >> BlackHoleMass >> Sfr)
    {
        p.push_back(Particle{x, y, z, vx, vy, vz, Mag_u, Mag_g, Mag_r, Mag_i, Mag_z, BulgeMag_u,
                            BulgeMag_g, BulgeMag_r, BulgeMag_i, BulgeMag_z, StellarMass,
                            BulgeMass, ColdGas, HotGas, EjectedMass, BlackHoleMass, Sfr});
    }
    */

    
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
    
    
 
    
}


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
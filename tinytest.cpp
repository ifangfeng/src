#include<iostream>
#include<fstream>
#include<vector>
#include<string>
#include<iomanip>
#include<bitset>
#include"mracs.hpp"
using namespace std;

template<class T> void readBigEndian(ifstream& i, T& a)
{
    for(int n = sizeof(a) - 1; n >= 0 ; --n)
    {
        i.read(((char*) &a) + n, sizeof(char));
    }
}

int main()
{
    const string DIREC {"/Users/feng/Public"};
    string ipfname {DIREC + "/simdata/croton_etal/croton_etal.ugriz.mini.bin"};
    ifstream ifs {ipfname, ios_base::binary};
    
    const int Nparam {23};                         //number of parameters, according to data, e.g.
                                                    //counting elements {x,y,z,vx,vy,vz,Mass,...} == 23
    short Ntotal;
    readBigEndian(ifs, Ntotal);

    float temp;
    float x, y, z;                                 //position in Mpc/h;
    float vx, vy, vz;                              //velocity in km/s;
    float Mag_u, Mag_g,                            //total galaxy magnitudes in ----
           Mag_r, Mag_i, Mag_z;                     //---- (AB) standard SDSS filters
    float BulgeMag_u, BulgeMag_g,
           BulgeMag_r, BulgeMag_i, BulgeMag_z;      //bulge magnitude only
    float StellarMass, BulgeMass, ColdGas, 
           HotGas, EjectedMass, BlackHoleMass, Sfr; //all mass in 10^10Msun/h, Sfr in Msun/yr

    vector<Particle> p;

    auto a = new float[Nparam][Nparam];

    for(int i = 0; i < Nparam; ++i)
        for(int j = 0; j < Ntotal; ++j)
            {
                readBigEndian(ifs, temp);
                a[j][i] = temp;
            }
    for(int i = 0; i < Ntotal; ++i)
    {
        x               = a[i][0];
        y               = a[i][1];
        z               = a[i][2];
        vx              = a[i][3];
        vy              = a[i][4];
        vz              = a[i][5];
        Mag_u           = a[i][6];
        Mag_g           = a[i][7];
        Mag_r           = a[i][8];
        Mag_i           = a[i][9];
        Mag_z           = a[i][10];
        BulgeMag_u      = a[i][11];
        BulgeMag_g      = a[i][12];
        BulgeMag_r      = a[i][13];
        BulgeMag_i      = a[i][14];
        BulgeMag_z      = a[i][15];
        StellarMass     = a[i][16];
        BulgeMass       = a[i][17];
        ColdGas         = a[i][18];
        HotGas          = a[i][19];
        EjectedMass     = a[i][20];
        BlackHoleMass   = a[i][21];
        Sfr             = a[i][22];

        p.push_back(Particle{x, y, z,
            vx, vy, vz, Mag_u, Mag_g, Mag_r, Mag_i, Mag_z, BulgeMag_u,
            BulgeMag_g, BulgeMag_r, BulgeMag_i, BulgeMag_z, StellarMass,
            BulgeMass, ColdGas, HotGas, EjectedMass, BlackHoleMass, Sfr});
    }
    delete[] a;

    
    cout << p[1].vx << " " << p[1].vy << " " << p[1].vz << " " << p[1].x << endl;
    cout << p.size() << endl;
    cout << p[p.size()-1].vx << " " << p[p.size()-1].vy << " " << p[p.size()-1].vz <<  endl;
    
    
    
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
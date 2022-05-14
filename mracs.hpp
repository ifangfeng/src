#include<iostream>
#include"fourier.hpp"

#ifndef RESOLUTION_J
#define RESOLUTION_J 7
//std::cout << "Using default resolution J = " << RESOLUTION_J << '\n';
#endif


// needed for binary I/O
template<class T> char* as_bytes(T& i)
{
    void* addr = &i;                    // get the address of the first byte
                                        // of memory used to store the object
    return static_cast<char*>(addr);    // treat that memory as bytes
}

// in case the .bin file store in diffrent endianness
// (it happens that Millennium Run galaxy catalog use Big Endian)
template<class T> void readBigEndian(std::ifstream& i, T& a)
{
    for(int n = sizeof(a) - 1; n >= 0 ; --n)
    {
        i.read(((char*) &a) + n, sizeof(char));
    }
}

// Millennium Run galaxy catalog
struct Particle
{
    float x, y, z;                              // position in Mpc/h;
    float vx, vy, vz;                           // velocity in km/s;
    float Mag_u, Mag_g, Mag_r, Mag_i, Mag_z;    // total galaxy magnitudes in (AB) standard SDSS filters
    float BulgeMag_u, BulgeMag_g,
           BulgeMag_r, BulgeMag_i, BulgeMag_z;  // bulge magnitude only
    float StellarMass, BulgeMass, ColdGas, 
           HotGas, EjectedMass, BlackHoleMass, Sfr; // all mass in 10^10Msun/h, Sfr in Msun/yr

    int size() {return 23;}                     // number of parameter {x,y,x,vx,vy...} == 23

    // initialize Particle from contineous memory <float*> a
    void init(float* a)                         
    {
        x               =   a[0];
        y               =   a[1];
        z               =   a[2];
        vx              =   a[3];
        vy              =   a[4];
        vz              =   a[5];
        Mag_u           =   a[6];
        Mag_g           =   a[7];
        Mag_r           =   a[8];
        Mag_i           =   a[9];
        Mag_z           =   a[10];
        BulgeMag_u      =   a[11];
        BulgeMag_g      =   a[12];
        BulgeMag_r      =   a[13];
        BulgeMag_i      =   a[14];
        BulgeMag_z      =   a[15];
        StellarMass     =   a[16];
        BulgeMass       =   a[17];
        ColdGas         =   a[18];
        HotGas          =   a[19];
        EjectedMass     =   a[20];
        BlackHoleMass   =   a[21];
        Sfr             =   a[22];
    }
};

// kernel function declare
double WindowFunction_Shell(double R, double ki, double kj, double kk);
double WindowFunction_Sphere(double R, double ki, double kj, double kk);
double WindowFunction_Gaussian(double R, double ki, double kj, double kk);

/*
    while ( ifs.read(as_bytes(x),               sizeof(float)) &&
            ifs.read(as_bytes(y),               sizeof(float)) &&
            ifs.read(as_bytes(z),               sizeof(float)) &&
            ifs.read(as_bytes(vx),              sizeof(float)) &&
            ifs.read(as_bytes(vy),              sizeof(float)) &&
            ifs.read(as_bytes(vz),              sizeof(float)) &&
            ifs.read(as_bytes(Mag_u),           sizeof(float)) &&
            ifs.read(as_bytes(Mag_g),           sizeof(float)) &&
            ifs.read(as_bytes(Mag_r),           sizeof(float)) &&
            ifs.read(as_bytes(Mag_i),           sizeof(float)) &&
            ifs.read(as_bytes(Mag_z),           sizeof(float)) &&
            ifs.read(as_bytes(BulgeMag_u),      sizeof(float)) &&
            ifs.read(as_bytes(BulgeMag_g),      sizeof(float)) &&
            ifs.read(as_bytes(BulgeMag_r),      sizeof(float)) &&
            ifs.read(as_bytes(BulgeMag_i),      sizeof(float)) &&
            ifs.read(as_bytes(BulgeMag_z),      sizeof(float)) &&
            ifs.read(as_bytes(StellarMass),     sizeof(float)) &&
            ifs.read(as_bytes(BulgeMass),       sizeof(float)) &&
            ifs.read(as_bytes(ColdGas),         sizeof(float)) &&
            ifs.read(as_bytes(HotGas),          sizeof(float)) &&
            ifs.read(as_bytes(EjectedMass),     sizeof(float)) &&
            ifs.read(as_bytes(BlackHoleMass),   sizeof(float)) &&
            ifs.read(as_bytes(Sfr),             sizeof(float)) )
    {
        p.push_back(Particle{x, y, z, vx, vy, vz, Mag_u, Mag_g, Mag_r, Mag_i, Mag_z, BulgeMag_u,
                            BulgeMag_g, BulgeMag_r, BulgeMag_i, BulgeMag_z, StellarMass,
                            BulgeMass, ColdGas, HotGas, EjectedMass, BlackHoleMass, Sfr});
    }
    */
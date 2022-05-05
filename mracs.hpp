#include"fourier.hpp"


template<class T> char* as_bytes(T& i)	// needed for binary I/O
{
	void* addr = &i;	// get the address of the first byte
	                    // of memory used to store the object
	return static_cast<char*>(addr); // treat that memory as bytes
}

//Millennium Run galaxy catalog
struct Particle
{
    double x, y, z;                             //position in Mpc/h;
    double vx, vy, vz;                          //velocity in km/s;
    double Mag_u, Mag_g, Mag_r, Mag_i, Mag_z;   //total galaxy magnitudes in (AB) standard SDSS filters
    double BulgeMag_u, BulgeMag_g,
           BulgeMag_r, BulgeMag_i, BulgeMag_z;  //bulge magnitude only
    double StellarMass, BulgeMass, ColdGas, 
           HotGas, EjectedMass, BlackHoleMass, Sfr; //all mass in 10^10Msun/h, Sfr in Msun/yr
};

double WindowFunction_Shell(double R, double ki, double kj, double kk);
double WindowFunction_Sphere(double R, double ki, double kj, double kk);
double WindowFunction_Gaussian(double R, double ki, double kj, double kk);
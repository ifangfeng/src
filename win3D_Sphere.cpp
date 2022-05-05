#include"matrix.h"
#include<iostream>
#include<fstream>
#include<string>
#include<vector>
#include<cmath>
using namespace std;
using namespace Numeric_lib;

template<class T> char* as_bytes(T& i)	// needed for binary I/O
{
	void* addr = &i;	// get the address of the first byte
	                    // of memory used to store the object
	return static_cast<char*>(addr); // treat that memory as bytes
}

int main()
{
    sting ifname{"/Users/feng/Public/wfile/DaubechiesG4Phi.bin"};
    ifstream ifs(ifname);
    vector<double> phi, temp;
    while(ifs.read(as_bytes(temp), sizeof(double)))
    {
        phi.push_back(temp);
    }
    
    string ofname{"/Users/feng/Public/wfile/winFuncOutput.bin"};
    ofstream ofs(ofname);

    const double R{0.5};    //3D Top_hat radius in Mpc/h
    const int J{5};
    const int L = pow(2, J);
    const int Lphi{7};
    const int SampRate{1000};

    Matrix<double, 3> w(L, L, L);
    
}
#include<iostream>
#include<string>
#include<fstream>
#include<vector>
#include<cmath>
using namespace std;

template<class T> char* as_bytes(T& i)	// needed for binary I/O
{
	void* addr = &i;	// get the address of the first byte
	// of memory used to store the object
	return static_cast<char*>(addr); // treat that memory as bytes
}

int main()
{
    string iname {"/Users/feng/Public/wfile/DaubechiesG4Phi.bin"};
    string oname {"/Users/feng/Public/wfile/Const.bin"};
    ifstream ifs {iname, ios_base::binary};
    ofstream ofs {oname, ios_base::binary};

    vector<double> v;
    for(double x; ifs.read(as_bytes(x), sizeof(double)); )
        v.push_back(x);


    cout << v.size();
    vector<double> v2(v.size());
    for(double x : v2)
    {
        x = 2;
        ofs.write(as_bytes(x), sizeof(double));
    }
}
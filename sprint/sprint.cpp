//=========================================
//a Self Print c++ program named sprint.cpp
//=========================================
#include<iostream>
#include<fstream>
using namespace std;

template<class T> char* as_bytes(T& i)	// needed for binary I/O
{
	void* addr = &i;
	return static_cast<char*>(addr);
}

int main()
{
    ifstream ist("sprint.cpp");
    char c;
    while(ist.read(as_bytes(c), sizeof(char))) cout << c;
    cout << "\n";
}
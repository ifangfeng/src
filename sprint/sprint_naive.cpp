//=========================================
//Self print, but naive!
//=========================================
#include<iostream>
#include<fstream>

using namespace std;

int main()
{
    ifstream ist("sprint_naive.cpp");

    char c;
    while(ist >> c) cout << c;
    cout << "\n";
}

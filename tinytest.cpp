#include<iostream>
#include<vector>
#include<string>
#include<iomanip>
#include<bitset>
using namespace std;



int main()
{
    short x{18960};
    
    for(short i = 0; i < 19; ++i)
    {
        cout << i << "\t" << bitset<32>(x<<i) << " " << (x<<i) << '\t' << bitset<32>(x>>i) << " " << (x>>i) << endl;
    }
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
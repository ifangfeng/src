#include<iostream>
#include<iomanip>
#include<string>
#include<vector>
#include<cmath>

using namespace std;

int main()
{
    const int J{4};
    const int N{pow(2,J)};
    double* A = new double[N][N][N];
    for(int i = 0; i < N; ++i) cout << i << setw(5);
    cout << endl;
    for(int i = 1; i < N; ++i)
        for(int j = 0; j < N; ++j)
        {
            cout << j << setw(5);
        }
        cout << endl;
    for
}
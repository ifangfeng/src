//------------------------------------------------------
//print a 2-D array Tmn, where element t_mn = mod(mn, N)
//------------------------------------------------------
#include<iostream>
#include<iomanip>
#include<string>
#include<cmath>

using namespace std;
int main()
{
    int c {10};
    cout << "Please input an integer: " << '\n';
    cin >> c;

    for(int i = 0; i < c; ++i)
    {
        for(int j = 0; j < c; ++j)
            {
                int a = div(i*j, c).rem;
                cout << setw(4) << a;
            }
        cout << '\n' << endl;
    }
}

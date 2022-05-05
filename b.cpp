#include"matrix.h"
#include<iostream>
#include<string>
#include<fstream>
#include<vector>
#include<valarray>
#include<cmath>
using namespace std;
using namespace Numeric_lib;

int main()
{
    const int L{7};
    vector<int> s(7);
    for(int i = 0; i < L; ++i) s[i] += 1000*i;

    cout << s[0] << '\n' << s[6] << '\n';
    
    
    /*valarray<valarray<double>> s(10);
    double a = s[0][0];
    cout << a << '\n';

    const int J = 5;
    const int L = pow(2,J);
    Matrix<double,3> m(L, L, L);
    m += 1;
    cout << L <<'\n' << m(0,0,0) <<'\n' << m[0][0][0] <<'\n';*/
    //cout << a << '\t' << b << '\t' << c <<'\n';

    //cout << div(8 + 10, 9).quot << "\t" << div(8 + 10, 9).rem << "\n" << div(-11, 9).quot << "\t" << div(-11, 9).rem << "\n";
    //cout << div(-3 + 10, 10).quot << "\t" << div(-3 + 10, 10).rem << "\n" << div(-3 + 10, -7).quot << "\t" << div(-3 + 10, -7).rem << "\n";

    /*
    int ar[3][3][3]{1};
    cout << ar[0][0][0] << '\n';
    double li, lj, lk;
    int a, b, A, B;                               //i,j,k run from 0 to L
    vector<double> p{-399.324, -274.9059041, -0.111, -0.9831, 12.56798876, 2.983498943, 58.020001};
    for(int n = 0; n < p.size(); ++n)
    {
        a = int(p[n]);           //li;
        b = 1000*(p[n] - a);            //int(1000 * modf(p[n], &li));
        cout << a << '\t' << b << '\n';
    }*/
    
}


#include<iostream>
#include<math.h>
using namespace std;
#define PI 3.14159265
class DFT_Coeff {
   public:
   double real, img;
   DFT_Coeff() {
      real = 0.0;
      img = 0.0;
   }
};
int main(int argc, char **argv) {
   int M= 10;
   cout << "Enter the coefficient of simple linear function:\n";
   cout << "ax + by = c\n";
   double a, b, c;
   cin >> a >> b >> c;
   double function[M];
   for (int i = 0; i < M; i++) {
      function[i] = (((a * (double) i) + (b * (double) i)) - c);
      //System.out.print( " "+function[i] + " ");
   }
   cout << "Enter the max K value: ";
   int k;
   cin >> k;
   double cosine[M];
   double sine[M];
   for (int i = 0; i < M; i++) {
      cosine[i] = cos((2 * i * k * PI) / M);
      sine[i] = sin((2 * i * k * PI) / M);
   }
   DFT_Coeff dft_value[k];
   cout << "The coefficients are: ";
   for (int j = 0; j < k; j++) {
      for (int i = 0; i < M; i++) {
         dft_value[j].real += function[i] * cosine[i];
         dft_value[j].img += function[i] * sine[i];
      }
      cout << "(" << dft_value[j].real << ") - " << "(" << dft_value[j].img <<" i)\n";
   }
}
#include"matrix.h"
#include<iostream>
#include<string>
#include<vector>
#include<cmath>
#include<complex>
#include<random>
#include<chrono>
#include<utility>
#include"fourier.hpp"

using namespace std;





int main()
{
    const int n{2};
    const int n1{n},n2{n},n3{n};
    constexpr int N1{1<<n1};
    constexpr int N2{1<<n2};
    constexpr int N3{1<<n3};
    constexpr int N{N1*N2*N3};
    //auto v  = new double [N1][N2][2*N3];
    //auto vc = new double [N1][N2][2*N3];
    auto v1 = new double [N1][N2][2*N3];
    auto v2 = new double [N1][N2][2*N3];
    auto v3 = new double [N1][N2][2*N3];
    default_random_engine e;
    uniform_real_distribution<double> u(-10,10);

    cout << "Orignal " << N1 << "x" << N2 << "x" << N3 << " complex data: " << endl; 
    for(int i = 0; i < N1; ++i)
        for(int j = 0; j < N2; ++j)
            for(int k = 0; k < 2*N3; ++k)
                {
                    v1[i][j][k]  = u(e);
                    v2[i][j][k]  = u(e);
                }
    std::cout << "---v1----" << endl;
    for(int i = 0; i < N1; ++i)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < N2; ++j)
        {
            for(int k = 0; k < 2*N3; ++k)
                std::cout << v1[i][j][k] << " ";
            std::cout << endl;
        }
    }
    std::cout << endl;

    std::cout << "---v2----" << endl;
    for(int i = 0; i < N1; ++i)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < N2; ++j)
        {
            for(int k = 0; k < 2*N3; ++k)
                std::cout << v2[i][j][k] << " ";
            std::cout << endl;
        }
    }
    std::cout << endl;

    //direct convolution
    for(int i = 0; i < N1; ++i)
        for(int j = 0; j < N2; ++j)
            for(int k = 0; k < N3; ++k)
                for(int ic = 0; ic < N1; ++ic)
                    for(int jc = 0; jc < N2; ++jc)
                        for(int kc = 0; kc < N3; ++kc)
                        {
                            v3[i][j][2*k]   += v1[ic][jc][2*kc] * v2[((i-ic)%N1+N1)%N1][((j-jc)%N2+N2)%N2][2*(((k-kc)%N3+N3)%N3)]
                                             - v1[ic][jc][2*kc+1] * v2[((i-ic)%N1+N1)%N1][((j-jc)%N2+N2)%N2][2*(((k-kc)%N3+N3)%N3)+1];
                            v3[i][j][2*k+1] += v1[ic][jc][2*kc] * v2[((i-ic)%N1+N1)%N1][((j-jc)%N2+N2)%N2][2*(((k-kc)%N3+N3)%N3)+1]
                                             + v1[ic][jc][2*kc+1] * v2[((i-ic)%N1+N1)%N1][((j-jc)%N2+N2)%N2][2*(((k-kc)%N3+N3)%N3)];

                        }
    
    std::cout << "---v3 = direct convol(v1,v2)----" << endl;
    for(int i = 0; i < N1; ++i)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < N2; ++j)
        {
            for(int k = 0; k < 2*N3; ++k)
                std::cout << v3[i][j][k] << " ";
            std::cout << endl;
        }
    }
    std::cout << endl;
    delete[] v3;

    //===========================



    FFT3D_CUBIC(**v1, n, 1);
    FFT3D_CUBIC(**v2, n, 1);

    //inner product of v1c and v2c
    auto v3c = new double [N1][N2][2*N3];
    for(int i = 0; i < N1; ++i)
        for(int j = 0; j < N2; ++j)
            for(int k = 0; k < N3; ++k)
            {
                v3c[i][j][2*k]   = v1[i][j][2*k] * v2[i][j][2*k] - v1[i][j][2*k+1] * v2[i][j][2*k+1];
                v3c[i][j][2*k+1] = v1[i][j][2*k] * v2[i][j][2*k+1] + v1[i][j][2*k+1] * v2[i][j][2*k];
            }
            
    FFT3D_CUBIC(**v3c, n, 0);
    /*
    std::cout << "---FFT Forward v1----" << endl;
    for(int i = 0; i < N1; ++i)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < N2; ++j)
        {
            for(int k = 0; k < 2*N3; ++k)
                std::cout << v1[i][j][k] << " ";
            std::cout << endl;
        }
    }
    std::cout << endl;

    std::cout << "---FFT Forward v2----" << endl;
    for(int i = 0; i < N1; ++i)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < N2; ++j)
        {
            for(int k = 0; k < 2*N3; ++k)
                std::cout << v2[i][j][k] << " ";
            std::cout << endl;
        }
    }
    std::cout << endl;
    

    std::cout << "--- v3c = inner product of (v1,v2)----" << endl;
    for(int i = 0; i < N1; ++i)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < N2; ++j)
        {
            for(int k = 0; k < 2*N3; ++k)
                std::cout << v3c[i][j][k] << " ";
            std::cout << endl;
        }
    }
    std::cout << endl;
    */
    delete[] v1;
    delete[] v2;

    
    std::cout << "---FFT Backward v3c ----" << endl;
    for(int i = 0; i < N1; ++i)
    {
        cout << "i= " << i << endl;
        for(int j = 0; j < N2; ++j)
        {
            for(int k = 0; k < 2*N3; ++k)
                std::cout << v3c[i][j][k]/N << " ";
            std::cout << endl;
        }
    }
    std::cout << endl;
    delete[] v3c;

    
    /*
    cout << endl << "---" << endl << "FFT Forward: " << endl;
    FFT(**vc, n1+n2+n3, 1);
    for(int i = 0; i < N1; ++i)
        for(int j = 0; j < N2; ++j)
            for(int k = 0; k < 2 * N3; ++k)
            {
                
                cout << round(vc[i][j][k]*1000000)/1000000 << " ";
            }
    cout << endl << "---" << endl << "FFT Backward: " << endl;
    FFT(**vc, n1+n2+n3, 0);
    for(int i = 0; i < N1; ++i)
        for(int j = 0; j < N2; ++j)
            for(int k = 0; k < 2 * N3; ++k)
            {
                
                cout << round(vc[i][j][k]/N*1000000)/1000000 << " ";
            }
    

    //double* vc = rotate(**v, N1, N2, N3); 
    //cout << endl << "---" << endl << "FFT3D Forward: " << endl;
    std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
    FFT3D(**v, n1, n2, n3, 1);
    std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
    std::cout << "Time difference 1 = " << std::chrono::duration_cast<std::chrono::microseconds>(end - begin).count() << "[µs]" << std::endl;
    cout << v[0][0][0] << " " << v[0][0][1];
    cout << endl;
    
    for(int i = 0; i < N1; ++i)
        for(int j = 0; j < N2; ++j)
            for(int k = 0; k < 2 * N3; ++k)
            {
                
                cout << round(v[i][j][k]*1000000)/1000000 << " ";
            }
    cout << endl << "---" << endl << "FFT3D Backward: " << endl;

    FFT3D(**v, n1, n2, n3, 0);
    for(int i = 0; i < N1; ++i)
        for(int j = 0; j < N2; ++j)
            for(int k = 0; k < 2 * N3; ++k)
            {
                cout << round(v[i][j][k]/N*1000000)/1000000 << " ";
            }
    cout << endl;

    cout << endl << "---" << endl << "FFT3DCUBIC Forward: " << endl;
    
    std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
    FFT3D_CUBIC(**v2, n, 1);
    std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
    std::cout << "Time difference 1 = " << std::chrono::duration_cast<std::chrono::milliseconds>(end - begin).count() << "[ms]" << std::endl;
    //std::cout << "Time difference 1 = " << std::chrono::duration_cast<std::chrono::microseconds>(end - begin).count() << "[µs]" << std::endl;
    
    for(int i = 0; i < N1; ++i)
        for(int j = 0; j < N2; ++j)
            for(int k = 0; k < 2 * N3; ++k)
            {
                
                cout << round(v2[i][j][k]*1000000)/1000000 << " ";
            }
    cout << endl << "---" << endl << "FFT3DCUBIC Backward: " << endl;

    FFT3D_CUBIC(**v2, n1, 0);
    for(int i = 0; i < N1; ++i)
        for(int j = 0; j < N2; ++j)
            for(int k = 0; k < 2 * N3; ++k)
            {
                cout << round(v2[i][j][k]/N*1000000)/1000000 << " ";
            }
    */

    //delete[] v, vc;
}

/*
int main()
{
    const int n=4;
    const int N = pow(2,n);
    double* x = new double[N];
    for(int i = 0; i < N; i += 2)
    {
        x[i] = i+1;
        x[i+1] = 0;}
    cout << "-------original data-------" << endl;
    for(int i = 0; i < N; ++i)
        cout << x[i] << " ";
    cout << endl;
    std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
    FFT(x, n-1, 1);
    std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
    
    cout << endl << "FFT forward data: " << endl;
    for(int i = 0; i < N; ++i)
        cout << x[i] << " ";
    cout << endl;
    
    std::cout << "Time difference 1 = " << std::chrono::duration_cast<std::chrono::microseconds>(end - begin).count() << "[µs]" << std::endl;
    
    
    FFT(x, n-1, 1);
    cout << endl << "FFT backward data: " << endl;
    for(int i = 0; i < N; ++i)
        cout << x[i] * 2/N << " ";
    cout << endl;
    delete [] x;
}

*/
        //double a[N>>1][2];
        //deltaPhase = TwoPi / M2;
        //Phase = 0;
        //for(int i = 0; i < M; ++i)
        //{
        //    a[i][0] = cos(Phase);
        //    a[i][1] = sin(Phase) * sign;
        //    Phase += deltaPhase;
        //}
        /*
        cout << "reorder data v[N]: " << endl;
    for(int i = 0; i < N2; i += 2)
        cout << i/2 << "       " << v[i] << "       " << v[i+1] << endl;
    
    cout << "a[N] :" << endl;
    for(int i = 0; i < N; i+=2)
        cout << i/2 << "       " << a[i] << "       " << a[i+1] << endl;
    
    */
   /*

void FFT(double* v, int n, int Forward)
{
    const int N = pow(2,n) ;
    const int N2 {N*2};

    double c[N];
    circle(c, N, Forward);
    reorder(v, n);
    
    int ij, step, jstep;
    int M, M2{1}, M4;
    double Real, Image;
    for(int m = 0; m < n; ++m)
    {
        M2 = M2 << 1;
        M  = M2 >> 1;     //M == 2^m
        M4 = M2 << 1;

        step = pow(2,n-m);
        //cout << "   " << "Now  m= " << m << " , step= " << step << " :" << endl;
        for(int i = 0; i < N2; i += M4)
        {
            for(int j = 0, jstep = 0; j < M2; j += 2)
            {
                ij = i + j;
                Real  = c[jstep] * v[ij+M2] - c[jstep+1] * v[ij+M2+1];
                Image = c[jstep+1] * v[ij+M2] + c[jstep] * v[ij+M2+1];
                //cout << "         " << "I'm using a[" << jstep << "]*v[" << ij << "]" << " - a[" << jstep+1 << "]*v[" << ij+1<<"] for Real;" <<endl; 
                //cout << "         " << "      and a[" << jstep+1 << "]*v[" << ij << "]" << " + a[" << jstep << "]*v[" << ij+1<<"] for Image;" <<endl; 
                v[ij+M2] = -Real + v[ij];
                v[ij+M2+1] = -Image + v[ij+1];
                v[ij] += Real;
                v[ij+1] += Image;
                jstep += step;
            }
        }
    }
}*/
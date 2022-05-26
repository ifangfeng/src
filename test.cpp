#include<iostream>
//#include <__config>
//#include <ostream>
//#include <istream>
//#include <__locale>
//#include <cstdio>
//#include <cstdlib>
#include <filesystem>

int main()
{
    double x = -10.2;
    double y = 6.5;
    double z = 54.23115;

    std::cout.precision(5);


    std::cout << x << " " << y << " " << z << '\n';
}
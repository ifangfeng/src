//print environment variables
#include<iostream>

int main()
{
    extern char** environ;

    for(size_t i = 0; environ[i] != NULL; ++i)
    {
        std::cout << environ[i] << std::endl;
    }
}
    //============================= evaluate constants ================================

    const int J {5};                //MRA (Multi Resolution Analysis) scale parameter
    const int L = pow(2, J);        //MRA space length
    const double SimBoxL {62.5};    //simulation box length in Mpc/h
    const double ScaleFactor = L / SimBoxL; //used to rescale particle coordinates

    const int Lphi {7};             //Phi0() has compact support [0,7]
    const int SampRate {1000};      //Wavelte Phi sampling rate (points / 1)

    Matrix<double, 3> s(L, L, L);   //density field coefficients in v_j space
    Matrix<double, 3> w(L, L, L);   //window function coefficients in v_j space
    vector<int> step(L);
    for(int i = 0; i < L; ++i) step[i] = i * SampRate;

    //================================== sfc3d =======================================
    //calculate density field scaling function coefficients s
    for(int n = 0; n < p.size(); ++n)
    {
        double xx = p[n].x * ScaleFactor;
        double yy = p[n].y * ScaleFactor;
        double zz = p[n].z * ScaleFactor;

        int xxc = xx, xxf = SampRate * (xx - xxc);      //get the 'Coarse' and 'Finer' coodinate, e.g. if
        int yyc = yy, yyf = SampRate * (yy - yyc);      //position p == 63.25678, then c == 63, f == 256
        int zzc = zz, zzf = SampRate * (zz - zzc);

        for(int i = 0; i < Lphi; ++i)
            for(int j = 0; j < Lphi; ++j)
                for(int k = 0; k < Lphi; ++k)
                    s[div((xxc - i + L), L).rem][div((yyc - j + L), L).rem][div((zzc - k + L), L).rem] +=
                    phi[xxf + step[i]] * phi[yyf + step[j]] * phi[zzf + step[k]];
    }
    //================================ write out s ====================================
    double sum {0};
    for(int i = 0; i < L; ++i)
        for(int j = 0; j < L; ++j)
            for(int k = 0; k < L; ++k)
            {
                sum += s[i][j][k];
                ofs << s[i][j][k] << '\t';
                //ofs.write(as_bytes(s[i][j][k]), sizeof(double));
            }

    cout << sum << '\n';
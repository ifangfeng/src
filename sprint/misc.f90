! -------------------------------------------------------------------------------------------
SUBROUTINE gauleg(x1,x2,x,w,n)
INTEGER n
REAL x1,x2,x(n),w(n)
DOUBLE PRECISION EPS
PARAMETER (EPS=3.d-14)
INTEGER i,j,m
DOUBLE PRECISION p1,p2,p3,pp,xl,xm,z,z1
m=(n+1)/2
xm=0.5d0*(x2+x1)
xl=0.5d0*(x2-x1)
do 12 i=1,m
   z=cos(3.141592654d0*(i-.25d0)/(n+.5d0))
1  continue
   p1=1.d0
   p2=0.d0
   do 11 j=1,n
      p3=p2
      p2=p1
      p1=((2.d0*j-1.d0)*z*p2-(j-1.d0)*p3)/j
11    continue
      pp=n*(z*p1-p2)/(z*z-1.d0)
      z1=z
      z=z1-p1/pp
      if(abs(z-z1).gt.EPS)goto 1
      x(i)=xm-xl*z
      x(n+1-i)=xm+xl*z
      w(i)=2.d0*xl/((1.d0-z*z)*pp*pp)
      w(n+1-i)=w(i)
12 continue
return
end SUBROUTINE gauleg

FUNCTION RAN3(IDUM)
SAVE
PARAMETER (MBIG=1000000000,MSEED=161803398,MZ=0,FAC=1.E-9)
DIMENSION MA(55)
DATA IFF /0/
IF (IDUM.LT.0.OR.IFF.EQ.0)THEN
   IFF=1
   MJ=MSEED-IABS(IDUM)
   MJ=MOD(MJ,MBIG)
   MA(55)=MJ
   MK=1
   DO 11 I=1,54
      II=MOD(21*I,55)
      MA(II)=MK
      MK=MJ-MK
      IF (MK.LT.MZ) MK=MK+MBIG
      MJ=MA(II)
11 CONTINUE
   DO 13 K=1,4
      DO 12 I=1,55
         MA(I)=MA(I)-MA(1+MOD(I+30,55))
         IF(MA(I).LT.MZ)MA(I)=MA(I)+MBIG
12    CONTINUE
13 CONTINUE
   INEXT=0
   INEXTP=31
   IDUM=1
ENDIF
INEXT=INEXT+1
IF(INEXT.EQ.56)INEXT=1
INEXTP=INEXTP+1
IF(INEXTP.EQ.56)INEXTP=1
MJ=MA(INEXT)-MA(INEXTP)
IF(MJ.LT.MZ)MJ=MJ+MBIG
MA(INEXT)=MJ
RAN3=MJ*FAC
RETURN
END

FUNCTION BESSJ0(X)
REAL*8 Y,P1,P2,P3,P4,P5,Q1,Q2,Q3,Q4,Q5,R1,R2,R3,R4,R5,R6,S1,S2,S3,S4,S5,S6
DATA P1,P2,P3,P4,P5/1.D0,-.1098628627D-2,.2734510407D-4, -.2073370639D-5,.2093887211D-6/
DATA Q1,Q2,Q3,Q4,Q5/-.1562499995D-1,.1430488765D-3,-.6911147651D-5,.7621095161D-6,-.934945152D-7/
DATA R1,R2,R3,R4,R5,R6/57568490574.D0,-13362590354.D0,651619640.7D0,-11214424.18D0,77392.33017D0,-184.9052456D0/
DATA S1,S2,S3,S4,S5,S6/57568490411.D0,1029532985.D0,9494680.718D0,59272.64853D0,267.8532712D0,1.D0/

IF (ABS(X).LT.8.)THEN
    Y=X**2
    BESSJ0=(R1+Y*(R2+Y*(R3+Y*(R4+Y*(R5+Y*R6)))))/(S1+Y*(S2+Y*(S3+Y*(S4+Y*(S5+Y*S6)))))
ELSE
    AX=ABS(X)
    Z=8./AX
    Y=Z**2
    XX=AX-.785398164
    BESSJ0=SQRT(.636619772/AX)*(COS(XX)*(P1+Y*(P2+Y*(P3+Y*(P4+Y*P5))))-Z*SIN(XX)*(Q1+Y*(Q2+Y*(Q3+Y*(Q4+Y*Q5)))))
ENDIF

RETURN
END FUNCTION BESSJ0

integer function integer_read(text)
character text*(*)
integer ix
write (*,'(A,$)')text
read (*,*) ix
integer_read=ix
return
end

subroutine CPU_screentime(t_init,text)
character :: text*(*)
real :: t_init,t_run,t_step

call CPU_time(t_run)
t_step=t_run-t_init
write(*,'(A,''='',f15.6)') text,t_step
t_init=t_run

return
end subroutine CPU_screentime

subroutine print_function(ns)
use B_splines
real(kind=8)::xkmin,xkmax,dxk,xk,yk,zk,ck
    
xkmax=1.
xkmin=-xkmax
dxk=(xkmax-xkmin)/float(ns)
    
open(2,file='bspline_new.dat',status='unknown')
do i=1,ns
   xk = xkmin + dxk * float(i-1)
   yk = BLscaling(n,xk)
   zk = betak(n,xk)
   ck = alphak(n,xk)
   write(2,'(4f18.10)')xk,yk,zk,ck
enddo
close(2)
    
end subroutine print_function
    
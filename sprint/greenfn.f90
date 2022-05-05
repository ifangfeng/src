subroutine green_mra(kc,nn,rad,L,gp3,filter)
use B_splines
real,dimension(L/2+1,L/2+1,L/2+1)::gp3
real(kind=8),dimension(L/2+1)::bk
real(kind=8)::rk,gx,gy,gz
external filter

xL=float(L)
sf=1./xL**3
Lc=L/2+1

do i=1,Lc
   rk=dble(float(i-1)/xL)
   if (kc==1) then
      bk(i)=BLscaling(nn,rk)
   else if (kc==-1) then
      bk(i)=BLscaling(nn,rk)*alphak(nn,rk)
   endif
enddo

!$omp parallel do default(shared) private (ix,iy,iz,gx,gy,gz,rx,ry,rz,rkx,rky,rkz,gp3t,rk2n)
do iz=1,Lc
   rz = float(iz-1)/xL
   rkz = tpi * rz
   gz = bk(iz)
   do iy=1,Lc
      ry = float(iy-1)/xL
      rky = tpi * ry
      gy = bk(iy)
      do ix=1,Lc
         rx = float(ix-1)/xL
         rkx = tpi * rx
         gx = bk(ix)         
         rk2n = rkx*rkx + rky*rky + rkz*rkz
         gp3t = gx * gy * gz * filter(sqrt(rk2n)*rad)
         gp3(ix,iy,iz) = gp3t
      enddo
   enddo
enddo
!$omp end parallel do

!$omp parallel do default(shared) private(iz)
do iz=1,Lc
   gp3(:,:,iz) = gp3(:,:,iz) * sf
enddo   
!$omp end parallel do

end subroutine green_mra	

subroutine green_av(nn,rad,delta,L,gp3,filter)
use B_splines
real,dimension(L/2+1,L/2+1,L/2+1)::gp3
real(kind=8),dimension(L/2+1)::bk
real(kind=8)::rk,gx,gy,gz
external filter

xL=float(L)
sf=1./xL**3
Lc=L/2+1

do i=1,Lc
   rk=dble(float(i-1)/xL)
   bk(i)=BLscaling(nn,rk)
enddo

!$omp parallel do default(shared) private (gx,gy,gz,rx,ry,rz,rkx,rky,rkz,gp3t,rk2n)
do iz=1,Lc
   rz = float(iz-1)/xL
   rkz = tpi * rz
   gz = bk(iz)
   do iy=1,Lc
      ry = float(iy-1)/xL
      rky = tpi * ry
      gy = bk(iy)
      do ix=1,Lc
         rx = float(ix-1)/xL
         rkx = tpi * rx
         gx = bk(ix)         
         rk2n = rkx*rkx + rky*rky + rkz*rkz
         gp3t = gx * gy * gz * window_av(sqrt(rk2n)*rad,delta,filter)
         gp3(ix,iy,iz) = gp3t
      enddo
   enddo
enddo
!$omp end parallel do

!$omp parallel do default(shared) private(iz)
do iz=1,Lc
   gp3(:,:,iz) = gp3(:,:,iz) * sf
enddo   
!$omp end parallel do

end subroutine green_av	

function window_av(x,delta,filter)
integer,parameter::ni=16
real,dimension(ni)::xi,wi
save xi,wi,id
data id/0/
external filter

if (id==0) then
    x1=0.
    x2=delta
    call gauleg(x1,x2,xi,wi,ni)
    id=1
endif

s=0.
do i=1,ni
   xx = xi(i)
   wx = wi(i)
   s = s + wx * filter(x*(1.+xx))
enddo

window_av=s/delta

return
end function window_av     


! -----------------------------------------------------------------------------

subroutine green_dwt_3d(kc,nn,bx,by,bz,L,gp3)
use B_splines
real,dimension(L/2+1,L/2+1,L/2+1)::gp3
real(kind=8),dimension(L/2+1)::bk
real(kind=8):: rk

xL=float(L)
sf=1./xL**3
Lc=L/2+1
bx2=bx/2.
by2=by/2.
bz2=bz/2.

do i=1,Lc
   rk=dble(float(i-1)/xL)
   if (kc==1) then
       bk(i)=BLscaling(nn,rk)
   else if (kc==-1) then
       bk(i)=BLscaling(nn,rk)*alphak(nn,rk)
   endif
enddo

!$omp parallel do default(shared) private (ix,iy,iz,gx,gy,gz,rx,ry,rz,rkx,rky,rkz)      
do iz=1,Lc
   rz = float(iz-1)/xL
   rkz = tpi * rz
   gz = bk(iz) * filter_tophat_1d(rkz*bz2)
   do iy=1,Lc
      ry = float(iy-1)/xL
      rky = tpi * ry
      gy = bk(iy) * filter_tophat_1d(rky*by2)
      do ix=1,Lc
         rx = float(ix-1)/xL
         rkx = tpi * rx
         gx = bk(ix) * filter_tophat_1d(rkx*bx2)        
         gp3(ix,iy,iz) = gx * gy * gz 
      enddo
   enddo
enddo
!$omp end parallel do

!$omp parallel do default(shared) private(iz)
do iz=1,Lc
   gp3(:,:,iz) = gp3(:,:,iz) * sf
enddo   
!$omp end parallel do

end subroutine green_dwt_3d	

subroutine green_dwt_cylinder(kc,nn,zcol,rad,L,gp3)
use B_splines
real,dimension(L/2+1,L/2+1,L/2+1)::gp3
real(kind=8),dimension(L/2+1)::bk
real(kind=8):: rk

xL=float(L)
sf=1./xL**3
Lc=L/2+1

do i=1,Lc
   rk=dble(float(i-1)/xL)
   if (kc==1) then
       bk(i)=BLscaling(nn,rk)
   else if (kc==-1) then
       bk(i)=BLscaling(nn,rk)*alphak(nn,rk)
   endif
enddo

!$omp parallel do default(shared) private (gx,gy,gz,rx,ty,rz,rkx,rky,rkz,qz,qr,gp3t,rk2n)
do iz=1,Lc
   rz = float(iz-1)/xL
   rkz = tpi * rz
   gz = bk(iz)
   qz = rkz * zcol
   do iy=1,Lc
      ry = float(iy-1)/xL
      rky = tpi * ry
      gy = bk(iy)
      do ix=1,Lc
         rx = float(ix-1)/xL
         rkx = tpi * rx
         gx = bk(ix)         
         rk2n = rkx*rkx + rky*rky
         qr = sqrt(rk2n) * rad
         gp3t = gx * gy * gz * filter_cylinder(qz, qr)
         gp3(ix,iy,iz) = gp3t
      enddo
   enddo
enddo
!$omp end parallel do

!$omp parallel do default(shared) private(iz)
do iz=1,Lc
   gp3(:,:,iz) = gp3(:,:,iz) * sf
enddo   
!$omp end parallel do

end subroutine green_dwt_cylinder	

function filter_cylinder(qz,qr)
integer,parameter::ni=24,nq=10**7
real,dimension(ni)::xi,wi
real,dimension(nq)::qs,fs
save xi,wi,id,qs,fs
data id/0/

pi=acos(-1.)
tpi=2.*pi
qmin=0.1
qmax=1000.

if (id==0) then

   x1=0.
   x2=1.
   call gauleg(x1,x2,xi,wi,ni)

   open(55,file='./data/'//'bessel_cylinder.bin',form='unformatted',status='old',IOSTAT=ierror)
   
   if (ierror == 0) then
      read(55) nf
      read(55) (qs(k),fs(k),k=1,nq)
      close(55)
   else  
      do i=1,nq
         qq=qmin+(qmax-qmin)*float(i-1)/float(nq)
         nmax=max(int(qq/tpi),1)
         s=0.
         do k=1,nmax
            sk=0.
            do j=1,ni
               xk=qq*sqrt((xi(j)+float(k-1))/float(nmax))
               sk=sk+wi(j)*BESSJ0(xk)  
            enddo
            s=s+sk
         enddo
         qs(i)=qq
         fs(i)=s/float(nmax)
      enddo
      open(60,file='./data/'//'bessel_cylinder.bin',form='unformatted',status='new',IOSTAT=ierror)
      write(60) nq
      write(60) (qs(k),fs(k),k=1,nq)
      close(60)
   endif
   id=1   

endif

! input filter function here
qz2=qz/2
if (qz < 1.d-4) then
   fz = 1. - qz2 * qz2/6.
else   
   fz = sin(qz2) / qz2
endif

if (qr<qmin.or.qr>=qmax) then

   nmax=max(int(qr/tpi),1)
   s=0.
   do k=1,nmax
      sk=0.
      do j=1,ni
         xk=qr*sqrt((xi(j)+float(k-1))/float(nmax))
         sk=sk+wi(j)*BESSJ0(xk)  
      enddo
      s=s+sk
   enddo
   fr=s/float(nmax)
   
else 
   
   kq=int((qr-qmin)/(qmax-qmin)*float(nq))+1
   fr=fs(kq)   

endif

filter_cylinder=fz*fr

end function filter_cylinder

subroutine green_dual(nn,rad,L,gp3,filter)
use B_splines
real,dimension(L/2+1,L/2+1,L/2+1)::gp3
real(kind=8),dimension(L/2+1)::bk
real(kind=8)::rk,gx,gy,gz
external filter

xL=float(L)
sf=1./xL**3
Lc=L/2+1

do i=1,Lc
   rk=dble(float(i-1)/xL)
   bk(i)=BLscaling(nn,rk)*alphak(nn,rk)
enddo

!$omp parallel do default(shared) private (ix,iy,iz,gx,gy,gz,rx,ry,rz,rkx,rky,rkz,gp3t,rk2n)
do iz=1,Lc
   rz = float(iz-1)/xL
   rkz = tpi * rz
   gz = bk(iz)
   do iy=1,Lc
      ry = float(iy-1)/xL
      rky = tpi * ry
      gy = bk(iy)
      do ix=1,Lc
         rx = float(ix-1)/xL
         rkx = tpi * rx
         gx = bk(ix)         
         rk2n = rkx*rkx + rky*rky + rkz*rkz
         gp3t = gx * gy * gz * filter(sqrt(rk2n)*rad)
         gp3(ix,iy,iz) = gp3t
      enddo
   enddo
enddo
!$omp end parallel do

!$omp parallel do default(shared) private(iz)
do iz=1,Lc
   gp3(:,:,iz) = gp3(:,:,iz) * sf
enddo   
!$omp end parallel do

end subroutine green_dual	

! -----------------------  Filter Window Functions -------------------------

function filter_tophat_sphere(rk)
    
if (rk < 1.d-4) then
   filter_tophat_sphere = 1. - 0.1 * rk * rk
else   
   filter_tophat_sphere = 3. * ( sin(rk)- rk * cos(rk) ) / rk**3
endif

end function filter_tophat_sphere

function filter_tophat_shell(x)

if (abs(x)<=1.d-3) then
   filter_tophat_shell=1.-x*x/6.+x*x*x*x/120.
else   
   filter_tophat_shell=sin(x)/x
endif

return
end function filter_tophat_shell

function filter_gauss(x)

filter_gauss=exp(-0.5*x*x)

end function filter_gauss 

function filter_tophat_1d(rk)
    
! input filter function here
if (rk < 1.d-4) then
   filter_tophat_1d = 1. - rk * rk/6.
else   
   filter_tophat_1d = sin(rk) / rk
endif

! end filter function

end function filter_tophat_1d




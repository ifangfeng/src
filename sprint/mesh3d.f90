! *************************************  FFT3D **********************************************    	
	
! convolution of d3 with g3: d3*g3 -> d3
subroutine cnvl3d(Lgx,Lgy,Lgz,d3,g3)
integer,dimension(3)::ndim
real,dimension(Lgx,Lgy,Lgz)::d3
real,dimension(Lgx/2+1,Lgy/2+1,Lgz/2+1)::g3
real,allocatable,dimension(:,:,:)::r3
      
ndim(1)=Lgx
ndim(2)=Lgy
ndim(3)=Lgz
Lgx2=Lgx/2+1
Lgy2=Lgy/2+1
Lgz2=Lgz/2+1
allocate(r3(Lgx,Lgy,Lgz),STAT=istat)

!$omp parallel do default(shared) private(iz)
do iz=1,Lgz
   r3(:,:,iz)=0.
enddo   
!$omp end parallel do

! call CPU_time(time_fft)
call fft3d(d3,r3,ndim,1)
! call CPU_screentime(time_fft,'cpu time in fft')

!$omp parallel do default(shared) private(ix,iy,iz,icx,icy,icz)
do iz=1,Lgz
   if (iz<=Lgz2) then
       icz=iz
   else 
       icz=mod(Lgz+1-iz,Lgz)+1
   endif
   do iy=1,Lgy
      if (iy<=Lgy2) then
         icy=iy
      else 
         icy=mod(Lgy+1-iy,Lgy)+1
      endif
      do ix=1,Lgx
         if (ix<=Lgx2) then
            icx=ix
         else 
            icx=mod(Lgx+1-ix,Lgx)+1
         endif
         d3(ix,iy,iz) = d3(ix,iy,iz) * g3(icx,icy,icz)
         r3(ix,iy,iz) = r3(ix,iy,iz) * g3(icx,icy,icz)
      enddo
   enddo
enddo
!$omp end parallel do
! call CPU_screentime(time_fft,'cpu time in 3d summation')

call fft3d(d3,r3,ndim,-1)

deallocate(r3,STAT=istat)

return
end subroutine cnvl3d

subroutine fft3d(a,b,nn,isn)
use MKL_DFTI
integer,dimension(3)::nn
dimension a(*),b(*)
complex,allocatable,dimension(:)::fft3
type (DFTI_DESCRIPTOR),POINTER:: my_fft
integer ::status

n1=nn(1)
n2=nn(2)
n3=nn(3)
ns=n1*n2*n3

allocate (fft3(n1*n2*n3),STAT=istat)

fft3(1:ns)=cmplx(a(1:ns),b(1:ns))

! status=DftiCreateDescriptor(my_fft,DFTI_double,DFTI_complex,3,nn)
status=DftiCreateDescriptor(my_fft,DFTI_single,DFTI_complex,3,nn)
status=DftiCommitDescriptor(my_fft)
if (isn==1) then
    status=DftiComputeForward(my_fft,fft3)
else if (isn==-1) then
    status=DftiComputebackward(my_fft,fft3)
endif    
status=DftiFreeDescriptor(my_fft)

a(1:ns)=real(fft3(1:ns))
b(1:ns)=imag(fft3(1:ns))

deallocate (fft3,STAT=istat)

return
end subroutine fft3d

! ******************************* SFC computation ******************************************
    
subroutine sfc_product(L,ncpu,sfa,sfb,sab)
real,dimension(L,L,L)::sfa,sfb
real,dimension(ncpu)::ss
integer :: L,mp

mp=L/ncpu

!$omp parallel do default(shared) private(iq,sq,ix,iy,iz)
do iq=1,ncpu
   sq=0.
   do iz=(iq-1)*mp+1, iq*mp
      do iy=1,L
         do ix=1,L
            sq=sq+sfa(ix,iy,iz)*sfb(ix,iy,iz)
         enddo
      enddo
   enddo
   ss(iq)=sq
enddo
!$omp end parallel do

sab=sum(ss(1:ncpu))/float(L*L*L)

end subroutine sfc_product 

subroutine nth_statistics(ks,sd2,sd3,sd4)
use setup, only: n_proc,L,sfc
use B_splines
integer,parameter::n_sampling=10**7
real,dimension(n_proc)::sd2,sd3,sd4
real(kind=8)::px,py,pz

kseed=-7000001
xL=float(L)

s2=0.
s3=0.
s4=0.  

do kq=1,n_sampling 
   
   x = xL*ran3(kseed)
   y = xL*ran3(kseed)
   z = xL*ran3(kseed)
   x = mod(x + xL - 1.,xL) + 1.
   y = mod(y + xL - 1.,xL) + 1.
   z = mod(z + xL - 1.,xL) + 1.
   ix = int(x)
   iy = int(y)
   iz = int(z)
   dx = x - float(ix)
   dy = y - float(iy)
   dz = z - float(iz)
   
   pot = 0.

   do kx = -msp, msp1
      lx = mod(ix - kx + L - 1, L) + 1
      xx = abs(dx + float(kx))
      ibx = int(xx * mpp)
      px = 0.5 * (btable(ibx) + btable(ibx+1))
      do ky = -msp, msp1
         ly = mod(iy - ky + L - 1, L) + 1
         yy = abs(dy + float(ky))
         iby = int(yy * mpp)
         py = 0.5 * (btable(iby) + btable(iby+1))
         do kz = -msp, msp1
            lz = mod(iz - kz + L - 1, L) + 1
            zz = abs(dz + float(kz))
            ibz = int(zz * mpp)
            pz = 0.5 * (btable(ibz) + btable(ibz+1))
            pot = pot + sfc(lx,ly,lz) * px * py * pz
         enddo
      enddo
   enddo
      
   s0 = pot - 1.
   s2 = s2 + s0*s0
   s3 = s3 + s0*s0*s0
   s4 = s4 + s0*s0*s0*s0   
   
enddo

write(*,*) s0,s2,s3,s4
    
sd2(ks)=s2/float(n_sampling-1)
sd3(ks)=s3/float(n_sampling-1)
sd4(ks)=s4/float(n_sampling-1)

return
end subroutine nth_statistics




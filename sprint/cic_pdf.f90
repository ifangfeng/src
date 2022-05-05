subroutine cic_pdf
use setup
use sfc3d
integer,parameter::n_sampling=256**3,mpc=128**3,n_bin=180,n_plot=36000
! real,parameter::rho_min=1.e-3,rho_max=10**4
real,dimension(n_bin)::rho,pdf_mracs,pdf_direct
! integer,allocatable,dimension(:):: ihoc ! ll
real,allocatable,dimension(:)::rho_mracs,rho_direct
character*5 :: geometry

xL=float(L)
rLh=xL/2.
L3=L*L*L

call CPU_time(time_init)
allocate (r(3,nobj),STAT=istat)
call reading_data(1,L,nobj,r,datafile)
call CPU_screentime(time_init,'readin pos file in the simulation sample')

! allocate(ihoc(L3),STAT=istat)
! allocate(ll(nobj),STAT=istat)
allocate(rho_mracs(n_sampling),STAT=istat)
allocate(rho_direct(n_sampling),STAT=istat)

call linklist(nobj,L,r,ll,ihoc)
call CPU_screentime(time_init,'linklist done')

! ig = integer_read('Green Function for sphere (1) / cubic (2) / column (3) =')
ig=1

! ---------------------------------------------------------------------------------------
    
rad_phys=5 ! h^-1Mpc
rad=rad_phys*float(L)/box

volume= 4. * pi * rad**3 / 3.
      
select case (ig)
case(1)
  call green_mra(+1,n,rad,L,gk,filter_tophat_sphere)
  write(*,'(''sphere radius = '',f12.5''h^-1Mpc'')') rad_phys
  write(geometry,'(''sph'',i2.2)') int(rad_phys) 
case(2)
  fx=1.
  fy=1.
  bz = (volume/fx/fy)**(1./3.)
  bx = fx * bz
  by = fy * bz
  call green_dwt_3d(+1,n,bx,by,bz,L,gk)
  write(geometry,'(''cub'',i2.2)') int(rad_phys)
case(3)
  fz=1.
  write(*,'('' z / R = '', f12.6)') fz
  rr = (volume/pi/fz)**(1./3.)
  zz = rr *fz
  call green_dwt_cylinder(+1,n,zz,rr,L,gk)
  write(*,'(''green function done'')') 
  write(geometry,'(''cyl'',i2.2)') int(rad_phys)
end select  
      
sfc=sfc_sim 
call cnvl3d(L,L,L,sfc,gk)
call CPU_screentime(time_init,'CPU time in the Green function and convolution')

n1d=nint(float(n_sampling)**(1./3.))
n1d2=n1d*n1d
spc=xL/float(n1d)

!$omp parallel do default(shared) private (m,r3,delta_p,ns_cell)
do m=1,n_sampling

   r3(1)=mod(m-1,n1d)*spc+0.5
   r3(2)=mod((m-1)/n1d,n1d)*spc+0.5
   r3(3)=mod((m-1)/n1d2,n1d)*spc+0.5
   
   call sfc_interpolation(r3,delta_p)
   rho_mracs(m)=1.+delta_p
      
   select case (ig)
   case(1)
     call cic_sphere(nobj,L,r3,r,ll,ihoc,rad,ns_cell)
   case(2)
     call cic_cubic(nobj,L,r3,r,ll,ihoc,bx,by,bz,ns_cell)
   case(3)
     call cic_cylinder(nobj,L,r3,r,ll,ihoc,rr,zz,ns_cell)
   end select  
   rho_direct(m)=float(ns_cell)/volume

!   if (m==mpc*int(m/mpc)) then    
!     write(*,'(''completed sampling no ='',i10)') m
!      call CPU_screentime(time_init,'CPU time in the native counting')
!      write(*,'(''------------------------------------------------------------'')')
!   endif     
   
enddo 
!$omp end parallel do
call CPU_screentime(time_init,'CPU time in the count_in_cell')

rho_min=1.e-3
rho_min=min(minval(rho_direct,mask=rho_direct>0.),minval(rho_mracs,mask=rho_mracs>0.),rho_min)
rho_max=max(maxval(rho_direct),maxval(rho_mracs))

write(*,'(''max and min density = '', 2f12.5)')rho_min,rho_max

rho_min_log=alog10(rho_min)
rho_max_log=alog10(rho_max)
delta_rho=rho_max_log-rho_min_log

pdf_mracs=0.
pdf_direct=0.
do i=1,n_sampling
   i1=int(float(n_bin)*(alog10(rho_mracs(i))-rho_min_log)/delta_rho)+1
   i2=int(float(n_bin)*(alog10(rho_direct(i))-rho_min_log)/delta_rho)+1
   if (i1>=1.and.i1<=n_bin) pdf_mracs(i1)=pdf_mracs(i1)+1
   if (i2>=1.and.i2<=n_bin) pdf_direct(i2)=pdf_direct(i2)+1
enddo   

open(10,file='./data/'//'pdf'//geometry//datafile(1:lnblnk(datafile))//'.dat',status='unknown')
do k=1,n_bin
   rho(k)=rho_min_log+float(k-1)*delta_rho/float(n_bin)
   rho(k)=10.**rho(k)
   pdf_mracs(k)=pdf_mracs(k)/rho(k)/float(n_sampling)
   pdf_direct(k)=pdf_direct(k)/rho(k)/float(n_sampling)
   write(10,'(3f15.10)')rho(k),pdf_mracs(k),pdf_direct(k)
enddo    
close(10)

open(11,file='./data/'//'rho'//geometry//datafile(1:lnblnk(datafile))//'.dat',status='unknown')
do k=1,n_plot
   write(11,'(2f15.8)')rho_direct(k),rho_mracs(k)
enddo
close(11)   

open(12,file='./data/'//'rho'//geometry//datafile(1:lnblnk(datafile))//'.bin',form='unformatted',status='unknown')
write(12) rho_direct
write(12) rho_mracs
close(12)

! deallocate(ihoc,STAT=istat)  
deallocate(r, STAT=istat)  
deallocate(rho_mracs,rho_direct,STAT=istat)

end subroutine cic_pdf

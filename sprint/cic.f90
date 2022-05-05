subroutine count_in_cell
use setup
use sfc3d
integer,parameter::n_sampling=128**3, nr=100
real,parameter::rmin=5.0,rmax=40. ! h^-1Mpc
real,allocatable,dimension(:)::den_delta
character(len=3)::geometry

xL=float(L)
n1d=nint(float(n_sampling)**(1./3.))
n1d2=n1d*n1d
spc=xL/float(n1d)

! ig = integer_read('Green Function for sphere (1) / cubic (2) / cylinder (3) / Gauss (4) =')
ig=1
select case (ig)
case(1)
geometry='sph'
case(2)
geometry='cub'
case(3)
geometry='cyl'
case(4)
geometry='gas'
end select

! klog=integer_read('linear scale (0) / log scale (1) =')
klog=1

allocate(den_delta(n_sampling),STAT=istat)

rdmin=rmin*float(L)/box
rdmax=rmax*float(L)/box 

select case(klog)
case(0)
  open(10,file='./data/'//'cic_'//geometry//lchar//datafile(1:lnblnk(datafile))//'.dat',status='unknown')
case(1)
  delta=(rdmax/rdmin)**(1./float(nr))-1.   
  rdmin=alog10(rdmin)
  rdmax=alog10(rdmax)
  open(10,file='e:/data/'//'cic_'//geometry//lchar//datafile(1:lnblnk(datafile))//'.dat',status='unknown')
end select

delta_rd=(rdmax-rdmin)/float(nr)

call CPU_time(time_init)
time_step=time_init

! ---------------------------------------------------------------------------------------

do k=1,nr
   
   rd = rdmin + delta_rd * float(k-1)
   
   if (klog==0) then
      rad = rd
   else if (klog==1) then    
      rad = 10.**rd
   endif
   rad_phys = rad*box/float(L)
      
   select case (ig)
     case(1)
        call green_mra(+1,n,rad,L,gk,filter_tophat_sphere)
        call green_mra(-1,n,rad,L,gp,filter_tophat_sphere)
     case(2)
        fx=2.
        fy=2.
        volume= 4. * pi * rad**3 / 3.
        bz = (volume/fx/fy)**(1./3.)
        bx = fx * bz
        by = fy * bz
        call green_dwt_3d(+1,n,bx,by,bz,L,gk)
        call green_dwt_3d(-1,n,bx,by,bz,L,gp)
   case(3)
        fz=4.
        write(*,'('' z / R = '', f12.6)') fz
        volume= 4. * pi * rad**3 / 3.
        rr = (volume/pi/fz)**(1./3.)
        zz = rr *fz
        call green_dwt_cylinder(+1,n,zz,rr,L,gk)
        call green_dwt_cylinder(-1,n,zz,rr,L,gp)
      case(4)
        rg=(sqrt(2./pi)/3.)**(1./3.)*rad
        call green_mra(+1,n,rg,L,gk,filter_gauss)
        call green_mra(-1,n,rg,L,gp,filter_gauss)
   end select  
      
   call CPU_screentime(time_init,'green gunction done')
      
   sfc=sfc_sim 
   call cnvl3d(L,L,L,sfc,gk)
   write(*,'(''average sfc = '', f12.5)') sum(sfc(1:L,1:L,1:L))/float(L**3)

   sfc_dual=sfc_sim
   call cnvl3d(L,L,L,sfc_dual,gp)
   
   call sfc_product(L,n_proc,sfc,sfc_dual,ss)
   write(*,'(''average sfc dual= '', 2f12.5)') sum(sfc_dual(1:L,1:L,1:L))/float(L**3),ss
   call CPU_screentime(time_init,'simulation sample 3d convolution done')
   
   time_cic=time_init
   nout=10**6
!$omp parallel do default(shared) private(ic,r3,delta_p)
   do ic=1,n_sampling 
      if (ic==nout*(ic/nout)) then 
          write(*,'(''ic = '',i10)') ic
          call CPU_screentime(time_init,'CPU time in the cic sampling')
      endif    
      r3(1) = mod(ic-1,n1d)*spc + 0.5
      r3(2) = mod((ic-1)/n1d,n1d)*spc + 0.5
      r3(3) = mod((ic-1)/n1d2,n1d)*spc + 0.5 
      call sfc_interpolation(r3,delta_p)
      den_delta(ic)=delta_p
   enddo   
!$omp end parallel do
   call CPU_screentime(time_cic,'CPU time in the count_in_cell sampling')

   s1=0.
   s2=0.
   s3=0.
   s4=0.
   do ic=1,n_sampling
      d1=den_delta(ic)
      d2=d1*d1
      d3=d2*d1
      d4=d3*d1
      s1=s1+d1
      s2=s2+d2
      s3=s3+d3
      s4=s4+d4
   enddo
   
   sigma2=ss-1.
   sp1=s1/float(n_sampling)
   sp2=s2/float(n_sampling)
   sp3=s3/float(n_sampling)
   sp4=s4/float(n_sampling)
   sp3=sp3/sp2/sp2
   sp4=(sp4-3.*sp2*sp2)/(sp2*sp2*sp2)   
   
   write(*,*) k,rad_phys,sp1,sp2,sp3,sp4
   write(10,'(5f16.8)') rad_phys,sp1,sigma2,sp2,sp3,sp4
   
   write(*,'(''------------------------------------------------------------'')')
     
enddo      

! -------------------------------------------------------------------------------------
  
close(10)

deallocate(den_delta,STAT=istat)

end subroutine count_in_cell

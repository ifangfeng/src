subroutine correlation_function
use setup
integer,parameter::nr=100
real,parameter::rmin=0.5,rmax=15. ! h^-1Mpc

! klog=integer_read('linear scale (0) / log scale (1) =')
klog=1

rdmin=rmin*float(L)/box
rdmax=rmax*float(L)/box 

select case(klog)
case(0)
  open(10,file='./data/'//'cf_sph_shell'//lchar//datafile(1:lnblnk(datafile))//'.dat',status='unknown')
case(1)
  delta=(rdmax/rdmin)**(1./float(nr))-1.   
  rdmin=alog10(rdmin)
  rdmax=alog10(rdmax)
  open(10,file='./data/'//'cf_sph_shell'//lchar//datafile(1:lnblnk(datafile))//'.dat',status='unknown')
end select

delta_rd=(rdmax-rdmin)/float(nr)

call CPU_time(time_init)
time_step=time_init
    
do k=1,nr
   
   rd = rdmin + delta_rd * float(k-1)
   
   if (klog==0) then
      rad=rd
      call green_mra(1,n,rad,L,gk,filter_tophat_shell) 
   else if (klog==1) then    
      rad = 10.**rd
      call green_av(n,rad,delta,L,gk,filter_tophat_shell)
   endif
      
   sfc=sfc_sim 
   call cnvl3d(L,L,L,sfc,gk)
   call sfc_product(L,n_proc,sfc,sfc_sim,sdd) 
   call sfc_product(L,n_proc,sfc,sfc_ran,srd) 
  
   sfc=sfc_ran
   call cnvl3d(L,L,L,sfc,gk)
   call sfc_product(L,n_proc,sfc,sfc_sim,sdr)
   call sfc_product(L,n_proc,sfc,sfc_ran,srr)
   
   ss=(sdr+srd)/2.
    
   rp=rad*box/float(L)
   cf_ph=sdd/srr-1. 
   cf_DP=sdd/ss-1.
   cf_ham=sdd*srr/ss/ss-1.
   cf_LS=(sdd-2.*ss+srr)/srr
             
   write(10,'(9f18.8)') rp,sdd,srd,sdr,srr,cf_ph,cf_DP,cf_ham,cf_LS
   write(*,'(i3,6e12.5)') k,rp,sdd,srd,sdr,srr,cf_LS
      
   call CPU_screentime(time_step,'CPU time per running')
   write(*,'(''------------------------------------------------------------'')')
     
enddo      

close(10)

end subroutine correlation_function
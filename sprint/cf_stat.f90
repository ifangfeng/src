!  Cosmic_stat.f90 
!
!  FUNCTIONS:
!  Cosmic_stat      - Entry point of console application.
!

!****************************************************************************
!
!  PROGRAM: Cosmic_stat
!
!  PURPOSE:  Entry point for the console application.
!
!*************************************************************************** 
        
program cosmic_stat
use setup
use sfc3d
integer:: OMP_get_num_procs

num_procs=OMP_get_num_procs()
call OMP_set_num_threads(num_procs)
write(*,'(''total cpu number ='',i4)')num_procs

call OMP_set_num_threads(num_procs)

! call print_function(10000)

write(lchar,'(i4.4,i2.2,''_'')') L,n
    
!$omp parallel do 
do i=1,nobj
   weight(i)=1.
enddo   
!$omp end parallel do

! datafile='compd7000.z00.pos' 
datafile='r8000.0000'
ran_file='poisson'//lchar//'.pos'   
  
iq=integer_read('computing SFC (1) / readin SFC data file (2) =')
! iq=2

data_sim='e:/data/'//'sfcsim'//lchar//datafile(1:lnblnk(datafile))
data_ran='e:/data/'//'sfcran'//lchar//ran_file(1:lnblnk(ran_file))

call CPU_time(time_init)
call bspline_tablemaker
call CPU_screentime(time_init,'making bspline table')

select case (iq)
  
  case (1)
  
    allocate (r(3,nobj),STAT=istat)
      
    call reading_data(3,L,nobj,r,datafile)
     
    call DWT_decomposition

!$omp parallel do  
    do iz=1,L
       sfc_sim(:,:,iz)=sfc(:,:,iz)
    enddo
!$omp end parallel do    
    
    s0=0.
    do iz=1,L
       do iy=1,L
          do ix=1,L
             sf=sfc_sim(ix,iy,iz)
             s0=s0+(sf-1.)*(sf-1.)
          enddo
       enddo
    enddo
    
    write(*,'(''rms sfc = '',f12.5)') sqrt(s0/float(L**3))         
             
    call CPU_screentime(time_init,'CPU time of computing sfc in the simulation sample')
            
    open(2,file=data_sim(1:lnblnk(data_sim)),status='unknown',form='unformatted')
    write(2) sfc_sim
    close(2)
    
    deallocate (r, STAT=istat)
    
    nobj_ran=nobj
    allocate(r(3,nobj_ran),STAT=istat)
        
    call reading_data(0,L,nobj_ran,r,ran_file)
    
    call DWT_decomposition

!$omp parallel do    
    do iz=1,L
       sfc_ran(:,:,iz)=sfc(:,:,iz)
    enddo
!$omp end parallel do   
   
    call CPU_screentime(time_init,'computing sfc in the random sample')
    
    open(3,file=data_ran(1:lnblnk(data_ran)),status='unknown',form='unformatted')
    write(3) sfc_ran
    close(3)
    
    deallocate (r,STAT=istat)
        
    write(*,'(''computing sfc done '')')
     
  case (2) 
    
    open(2,file=data_sim(1:lnblnk(data_sim)),status='old',form='unformatted')
    read(2) sfc_sim
    close(2)
   
    open(3,file=data_ran(1:lnblnk(data_ran)),status='old',form='unformatted')
    read(3) sfc_ran
    close(3)
    
    call CPU_screentime(time_init,'readin sfc in both simulation and random samples')
    
    write(*,'(''--------------- reading sfc done ---------------'')') 

end select 

kase=integer_read('CF(1) / CIC(2) / CIC_test(3) / CIC_pdf(4) =')

select case (kase)
case(1)
  call correlation_function
case(2)
  call count_in_cell
case(3)
  call cic_test
case(4)
  call cic_pdf
end select

stop
end program cosmic_stat



    
    





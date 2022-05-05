subroutine reading_data(ic,L,nobj,r,simdata)
real,dimension(3,nobj):: r
character(len=60)::simdata

select case (ic)
case(0)
  call poisson_ran(L,nobj,r,simdata)
case(1)
  call virgo_sim(L,nobj,r,simdata)
case(2) 
  call jing_sim(L,nobj,r,simdata)
case(3)
  call feng_sim(L,nobj,r,simdata)
end select

end subroutine reading_data 

subroutine poisson_ran(L,nobj,r,simdata)
real,dimension(3,nobj):: r
data iseed,iseed1/-7000001,-100307/
character(len=60)::simdata

rL=float(L)
rL1= 10.* rL -1.
ran_init=ran3(iseed)

do i=1,nobj
     r(1,i) = mod( rL * ran3(iseed1) + rL1, rL) + 1.
     r(2,i) = mod( rL * ran3(iseed1) + rL1, rL) + 1.
     r(3,i) = mod( rL * ran3(iseed1) + rL1, rL) + 1.
enddo  

! open(10,file='./data/'//simdata(1:lnblnk(simdata)),status='unknown',form='unformatted')
! write(10) r
! close(10)

return
end subroutine poisson_ran

subroutine virgo_sim(L,nobj,r,simdata)
real,parameter::rLbox=239.5
real,dimension(3,nobj):: r
real(kind=4),allocatable,dimension(:):: rc
real(kind=4) zt,box,omega,xlambda,sigma8,gamma,h100
character(len=60)::simdata

allocate (rc(nobj),STAT=istat)
open(10,file='./data/'//simdata(1:lnblnk(simdata)),status='old',form='unformatted')
read(10) zt,box,omega,xlambda,sigma8,gamma,h100
do k=1,3
   read(10) rc
   r(k,1:nobj) = dble(rc(1:nobj))
enddo
close(10)
deallocate (rc,STAT=istat) 
    
rL=float(L)
rL1=10.*rL-1.
do i=1,nobj
   do k=1,3
      r(k,i) = mod( rL * r(k,i) /rLbox + rL1, rL) + 1.
   enddo
enddo    

return
end subroutine virgo_sim

subroutine jing_sim(L,nobj,r,simdata)
real(kind=4)::ztp,omegat,xlambdat,rLbox,xscale,vscale
real(kind=4),allocatable,dimension(:,:)::rt
real,dimension(3,nobj)::r
character(len=60)::simdata

allocate (rt(3,nobj),STAT=istat)

open(10,file='./data/'//simdata(1:lnblnk(simdata)),status='old',form='unformatted')
read(10)np,ips,ztp,omegat,xlambdat,rLbox,xscale,vscale
read(10)((rt(i,j),j=1,np),i=1,3)
close(10)

rL=float(L)
rL1=10.*rL-1.

do i=1,nobj
   do k=1,3
      r(k,i) = mod( rL * rt(k,i) + rL1, rL) + 1.
   enddo
enddo  

deallocate (rt,STAT=istat)

return
end subroutine jing_sim 

subroutine feng_sim(L,nobj,r,simdata)
real(kind=4)::box_size,tnum,znum,r_unit,v_unit
integer ::ist,np,L1,L2,L3,nt,i_out
real,dimension(3,nobj)::r
character(len=60)::simdata

open(10,file='e:/data/'//simdata(1:lnblnk(simdata)),status='old',form='unformatted')
! read(10) ist,np,L1,L2,L3,box_size,nt,i_out,tnum,znum,r_unit,v_unit
! write(*,*)znum,box_size
read(10) r
close(10)

rL=float(L)
rL1=10.*rL-1.

do i=1,nobj
   do k=1,3
!      r(k,i) = mod( rL * r(k,i) + rL1, rL) + 1.
   enddo
enddo  

end subroutine feng_sim






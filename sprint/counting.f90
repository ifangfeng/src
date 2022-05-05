subroutine cic_test
use setup
use sfc3d
integer,parameter::nr=50
real,parameter::rdmin=0.1,rdmax=10. ! h^-1Mpc
real,allocatable,dimension(:)::rho
character(len=3)::geometry

xL=float(L)
rLh=xL/2.
L3=L*L*L

call CPU_time(time_init)
allocate (r(3,nobj),STAT=istat)
call reading_data(1,L,nobj,r,datafile)
call CPU_screentime(time_init,'readin pos file in the simulation sample')

allocate(rho(nobj),STAT=istat)

call linklist_parallel
call CPU_screentime(time_init,'linklist done')

! call linklist(nobj,L,r,ll,ihoc)
! call CPU_screentime(time_init,'linklist done')

ig = integer_read('Green Function for sphere (1) / cubic (2) / cylinder (3) =')
select case (ig)
case(1)
geometry='sph'
case(2)
geometry='cub'
case(3)
geometry='cyl'
end select

delta_rd=(rdmax-rdmin)/float(nr)

!$omp parallel do
do iz=1,L
   sfc(:,:,iz)=sfc_sim(:,:,iz)
enddo
!$omp end parallel do    

!$omp parallel do default(shared) private(i,r3,delta)
do i=1,nobj
   r3(1:3)=r(1:3,i)
   call sfc_interpolation(r3,delta)
   rho(i)=1.+delta
enddo
!$omp end parallel do 

kmax=3857494 ! MAXLOC(rho,dim=1)
kmin=14987179 ! MINLOC(rho,dim=1)
write(*,'(''maximum density location and value='', i8,f14.8)') kmax,rho(kmax)
write(*,'(''mimimum density location and value='', i8,f14.8)') kmin,rho(kmin)
call CPU_screentime(time_init,'computing density at each particle done')

r3(1:3)=r(1:3,kmin)
write(*,'(''3d center = '',3f12.6)') r3(1),r3(2),r3(3)

open(10,file='./data/'//'test'//lchar//geometry//datafile(1:lnblnk(datafile))//'.dat',status='unknown')

! ---------------------------------------------------------------------------------------
    
do k=1,nr
   
   rad = rdmin + delta_rd * float(k-1)
   volume= 4. * pi * rad**3 / 3.
      
   select case (ig)
     case(1)
        call green_mra(+1,n,rad,L,gk,filter_tophat_sphere)
     case(2)
        fx=1.
        fy=1.
        bz = (volume/fx/fy)**(1./3.)
        bx = fx * bz
        by = fy * bz
        call green_dwt_3d(+1,n,bx,by,bz,L,gk)
   case(3)
        fz=.25
        write(*,'('' z / R = '', f12.6)') fz
        rr = (volume/pi/fz)**(1./3.)
        zz = rr *fz
        call green_dwt_cylinder(+1,n,zz,rr,L,gk)
   end select  
      
   sfc=sfc_sim 
   call cnvl3d(L,L,L,sfc,gk)
   call CPU_screentime(time_init,'CPU time in the Green function and convolution')

   call sfc_interpolation(r3,delta_p)
   den_par=1.+delta_p
   
   call CPU_screentime(time_init,'CPU time in the MRA_CS counting')
   
   select case (ig)
     case(1)
        call cic_sphere(nobj,L,r3,r,ll,ihoc,rad,ns_cell)
     case(2)
        call cic_cubic(nobj,L,r3,r,ll,ihoc,bx,by,bz,ns_cell)
   case(3)
        call cic_cylinder(nobj,L,r3,r,ll,ihoc,rr,zz,ns_cell)
   end select  
   den_cell=float(ns_cell)/volume
    
   write(*,*) k,rad,den_par,den_cell
   write(10,'(3f16.8)')  rad,den_par,den_cell

   call CPU_screentime(time_init,'CPU time in the native counting')
   
   write(*,'(''------------------------------------------------------------'')')
     
enddo  

close(10)

deallocate(r, STAT=istat)  

end subroutine cic_test

subroutine linklist(N,Lmesh,r,ll,ihoc)
real r(3,N)
integer ll(N),ihoc(Lmesh**3)

L=Lmesh
rL=float(L)
L2=L*L
Lscube=L**3

ihoc=0
ll=0

do i=1,N
   rrx=r(1,i)
   rry=r(2,i)
   r3i=r(3,i)
   rrz=r3i
   ix= int(rrx)
   iy= int(rry)
   iz= int(rrz)
   ibox=ix+L*(iy-1)+L2*(iz-1)
   inst=ihoc(ibox)
   ins=inst
   insp=inst

5  if (ins > 0) then
      if (r3i < r(3,ins)) then
         insp=ins
         ins=ll(ins)
         goto 5
      end if
   end if
   ll(i)=ins
   if (ins == inst) then
       ihoc(ibox)=i
   else
       ll(insp)=i
   end if
enddo
 
return
end subroutine linklist
      
subroutine cic_cubic(N,Lmesh,rs,r,ll,ihoc,cx,cy,cz,ns_cell)
real rs(3),r(3,N)
integer ll(N),ihoc(Lmesh**3)

L=Lmesh
rL=float(L)
L2=L*L
rLh=rL/2.
rLf=10.5*rL
L10=10*L
cx2=cx/2.
cy2=cy/2.
cz2=cz/2.

xc=rs(1)
yc=rs(2)
zc=rs(3)

ns=0

ixup=int(xc+cx2)+1
ixlow=int((xc-cx2)+200)-201
iyup=int(yc+cy2)+1
iylow=int(yc-cy2+200)-201
izup=int(zc+cz2)+1
izlow=int(zc-cz2+200)-201
do in=izlow,izup
   do im=iylow,iyup
      do il=ixlow,ixup
         ix=mod(il-1+L10,L)+1
         iy=mod(im-1+L10,L)+1
         iz=mod(in-1+L10,L)+1
         ibox=ix+L*(iy-1)+L2*(iz-1)
         i=ihoc(ibox)
         do while (i > 0)
             xx=r(1,i)-xc
             yy=r(2,i)-yc
             zz=r(3,i)-zc
             xx=abs(mod(xx+rLf,rL)-rLh)
             yy=abs(mod(yy+rLf,rL)-rLh)
             zz=abs(mod(zz+rLf,rL)-rLh)
  	         if (xx <= cx2 .and. yy <= cy2 .and. zz <= cz2) then
				 ns=ns+1
	         endif
             i=ll(i)
         enddo   
      enddo
   enddo
enddo

ns_cell=ns

return
end subroutine cic_cubic

subroutine cic_sphere(N,Lmesh,rs,r,ll,ihoc,rad,ns_cell)
real rs(3),r(3,N)
integer ll(N),ihoc(Lmesh**3)

L=Lmesh
rL=float(L)
L2=L*L
rLh=rL/2.
rLf=10.5*rL
L10=10*L

xc=rs(1)
yc=rs(2)
zc=rs(3)

ns=0

ixup=int(xc+rad)+1
ixlow=int((xc-rad)+200)-201
iyup=int(yc+rad)+1
iylow=int(yc-rad+200)-201
izup=int(zc+rad)+1
izlow=int(zc-rad+200)-201
do in=izlow,izup
   do im=iylow,iyup
      do il=ixlow,ixup
         ix=mod(il-1+L10,L)+1
         iy=mod(im-1+L10,L)+1
         iz=mod(in-1+L10,L)+1
         ibox=ix+L*(iy-1)+L2*(iz-1)
         i=ihoc(ibox)
         do while (i > 0)
             xx=r(1,i)-xc
             yy=r(2,i)-yc
             zz=r(3,i)-zc
             xx=abs(mod(xx+rLf,rL)-rLh)
             yy=abs(mod(yy+rLf,rL)-rLh)
             zz=abs(mod(zz+rLf,rL)-rLh)
             rr=sqrt(xx*xx+yy*yy+zz*zz)
  	         if ( rr <= rad) then
				 ns=ns+1
	         endif
             i=ll(i)
         enddo   
      enddo
   enddo
enddo

ns_cell=ns

return
end subroutine cic_sphere

subroutine cic_cylinder(N,Lmesh,rs,r,ll,ihoc,rad,hz,ns_cell)
real rs(3),r(3,N)
integer ll(N),ihoc(Lmesh**3)

L=Lmesh
rL=float(L)
L2=L*L
rLh=rL/2.
rLf=10.5*rL
L10=10*L
hz2=hz/2

xc=rs(1)
yc=rs(2)
zc=rs(3)

ns=0

ixup=int(xc+rad)+1
ixlow=int((xc-rad)+200)-201
iyup=int(yc+rad)+1
iylow=int(yc-rad+200)-201
izup=int(zc+hz2)+1
izlow=int(zc-hz2+200)-201
do in=izlow,izup
   do im=iylow,iyup
      do il=ixlow,ixup
         ix=mod(il-1+L10,L)+1
         iy=mod(im-1+L10,L)+1
         iz=mod(in-1+L10,L)+1
         ibox=ix+L*(iy-1)+L2*(iz-1)
         i=ihoc(ibox)
         do while (i > 0)
             xx=abs(r(1,i)-xc)
             yy=abs(r(2,i)-yc)
             zz=abs(r(3,i)-zc)
             xx=abs(mod(xx+rLf,rL)-rLh)
             yy=abs(mod(yy+rLf,rL)-rLh)
             zz=abs(mod(zz+rLf,rL)-rLh)             
             rr=sqrt(xx*xx+yy*yy)
  	         if ( rr <= rad .and. zz <= hz2) then
				 ns=ns+1
	         endif
             i=ll(i)
         enddo   
      enddo
   enddo
enddo

ns_cell=ns

return
end subroutine cic_cylinder


module setup
    
integer,parameter::L=128,nobj=128**3,Lc=L/2+1,n_proc=1,npp=nobj/n_proc
real,parameter:: box=100.0 ! h^-1Mpc

real,allocatable,dimension(:,:)::r
real,dimension(nobj)::weight

real,dimension(L,L,L)::sfc,sfc_sim,sfc_ran,sfc_dual
real,dimension(Lc,Lc,Lc)::gk,gp
real,dimension(3)::r3

character(len=60)::datafile,ran_file,data_sim,data_ran
character(len=7):: lchar 

external filter_tophat_shell,filter_tophat_sphere,filter_gauss

integer :: iseed
data iseed/-1000007/
   
end module setup
    
! ******************************* SFC computation ******************************************

module sfc3d
use setup, only: nobj,L,weight,r,n_proc,sfc
use B_splines
integer,dimension(nobj)::ll,ll_tmp
integer,dimension(L)::hoc
integer,dimension(2,L,n_proc)::htoc
integer,dimension(L**3)::ihoc

contains

subroutine DWT_decomposition

xL=float(L)
n2_proc = 2 * n_proc
npt = nobj/n_proc + min(1,mod(nobj,n_proc))
kpt = L/n2_proc + min(1,mod(L,n2_proc))

!$omp parallel do default(shared) private(it,ip,iz)
do it=1,n_proc
   htoc(:,:,it)=0
   do ip=1+(it-1)*npt,min(nobj,it*npt)
      iz=int(r(3,ip))
      iz=mod(iz-1+L,L)+1
      ll(ip)=0
      if (htoc(1,iz,it) == 0) then
          htoc(:,iz,it)=ip
      else
         ll(htoc(2,iz,it))=ip
         htoc(2,iz,it)=ip
      endif
   enddo
enddo
!$omp end parallel do

!$omp parallel do default(shared) private(it,iz,toe)
do iz=1,L
   hoc(iz)=0
   do it=1,n_proc
      if (hoc(iz) == 0) then
         hoc(iz)=htoc(1,iz,it)
         toe=htoc(2,iz,it)
      else
         if (htoc(1,iz,it) /= 0) then
            ll(toe)=htoc(1,iz,it)
            toe=htoc(2,iz,it)
         endif
      endif
   enddo
enddo
!$omp end parallel do
   
!$omp parallel do 
do iz=1,L
   SFC(:,:,iz)=0.
enddo
!$omp end parallel do

!$omp parallel do default(shared) private(it,iz,ip)
do it=1,n_proc
   do iz=1+2*(it-1)*kpt,(2*it-1)*kpt
      ip=hoc(iz)
      call assign_sfc(ip)
   enddo
enddo
!$omp end parallel do

!$omp parallel do default(shared) private(it,iz,ip)
do it=1,n_proc
   do iz=1+(2*it-1)*kpt,2*it*kpt
      ip=hoc(iz)
      call assign_sfc(ip)
   enddo
enddo
!$omp end parallel do

vg=xL**3
sfc_av=float(nobj)/vg

!$omp parallel do 
do iz=1,L
   SFC(:,:,iz)=SFC(:,:,iz)/sfc_av
enddo
!$omp end parallel do

sfc_sum=sum(SFC(1:L,1:L,1:L))
write(*,'(''sfc sum ='', f16.10)')sfc_sum/vg
 
end subroutine DWT_decomposition

subroutine assign_sfc(iq)
real(kind=8):: px,py,pz
 
do 
   if (iq==0) exit
   x=r(1,iq)
   y=r(2,iq)
   z=r(3,iq)
   ix=int(x)
   iy=int(y)
   iz=int(z)
   dx=x-float(ix)
   dy=y-float(iy)
   dz=z-float(iz)
   do kx=-msp,msp1
      lx=mod(ix-kx+L-1,L)+1
      xx=abs(dx+float(kx))
      ibx=int(xx*mpp)
      px=0.5*(btable(ibx)+btable(ibx+1))
      do ky=-msp,msp1
         ly=mod(iy-ky+L-1,L)+1
         yy=abs(dy+float(ky))
         iby=int(yy*mpp)
         py=0.5*(btable(iby)+btable(iby+1))
         do kz=-msp,msp1
            lz=mod(iz-kz+L-1,L)+1
            zz=abs(dz+float(kz))
            ibz=int(zz*mpp)
            pz=0.5*(btable(ibz)+btable(ibz+1))
            SFC(lx,ly,lz)=SFC(lx,ly,lz)+weight(iq)*px*py*pz
         enddo
      enddo
   enddo
   iq=ll(iq)
enddo

end subroutine assign_sfc 

subroutine sfc_interpolation(r3,delta)
real(kind=8)::px,py,pz
real,dimension(3)::r3

xL=float(L)

x = mod(r3(1) + xL - 1.,xL) + 1.
y = mod(r3(2) + xL - 1.,xL) + 1.
z = mod(r3(3) + xL - 1.,xL) + 1.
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
   px = btable(ibx) 
   do ky = -msp, msp1
      ly = mod(iy - ky + L - 1, L) + 1
      yy = abs(dy + float(ky))
      iby = int(yy * mpp)
      py = btable(iby) 
      do kz = -msp, msp1
         lz = mod(iz - kz + L - 1, L) + 1
         zz = abs(dz + float(kz))
         ibz = int(zz * mpp)
         pz = btable(ibz) 
         pot = pot + sfc(lx,ly,lz) * px * py * pz
      enddo
   enddo
enddo

delta = pot - 1.
      
return
end subroutine sfc_interpolation  

subroutine linklist_parallel

npt = nobj/n_proc + min(1,mod(nobj,n_proc))
kpt = L/n_proc + min(1,mod(L,n_proc))

!$omp parallel do default(shared) private(it,ip,iz)
do it=1,n_proc
   htoc(:,:,it)=0
   do ip=1+(it-1)*npt,min(nobj,it*npt)
      iz=int(r(3,ip))
      iz=mod(iz-1+L,L)+1
      ll(ip)=0
      if (htoc(1,iz,it) == 0) then
         htoc(:,iz,it)=ip
      else
         ll(htoc(2,iz,it))=ip
         htoc(2,iz,it)=ip
      endif
   enddo
enddo
!$omp end parallel do

!$omp parallel do default(shared) private(it,iz,toe)
do iz=1,L
   hoc(iz)=0
   do it=1,n_proc
      if (hoc(iz) == 0) then
         hoc(iz)=htoc(1,iz,it)
         toe=htoc(2,iz,it)
      else
         if (htoc(1,iz,it) /= 0) then
            ll(toe)=htoc(1,iz,it)
            toe=htoc(2,iz,it)
         endif
      endif
   enddo
enddo
!$omp end parallel do

!$omp parallel do
do i=1,nobj
   ihoc(i)=0
   ll_tmp(i)=0
enddo
!$omp end parallel do    
   
!$omp parallel do default(shared) private(it,iz,ip)
do it=1,n_proc
   do iz=1+(it-1)*kpt,min(it*kpt,nobj)
      ip=hoc(iz)
      call link_list(ip)
   enddo
enddo
!$omp end parallel do

!$omp parallel do
do i=1,nobj
   ll(i)=ll_tmp(i)
enddo
!$omp end parallel do 

end subroutine linklist_parallel

subroutine link_list(iq)

L2=L*L

do 
   if (iq==0) exit
   rrx=r(1,iq)
   rry=r(2,iq)
   r3i=r(3,iq)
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
         ins=ll_tmp(ins)
         goto 5
      end if
   end if
   ll_tmp(iq)=ins
   if (ins == inst) then
       ihoc(ibox)=iq
   else
       ll_tmp(insp)=iq
   end if
   iq=ll(iq)
enddo
 
return
end subroutine link_list

end module sfc3d


module B_splines 

integer,parameter::n=3,msp=(n+1)/2,msp1=msp-1,mpp=10**7
real(kind=8),parameter::pi=3.1415926535897932,tpi=2.*pi
real(kind=8),save,dimension(0:n)::beta_n21
real(kind=8),save,dimension(0:msp*mpp)::btable

contains  

recursive real(kind=8) function beta(nn,x) result(fbeta)
real(kind=8) :: x
   
if (nn==0) then
   if (abs(x)<0.5) then
      fbeta=1.
   else if (abs(x)==0.5) then
      fbeta=0.5
   else 
      fbeta=0.
   endif    
else 
   fbeta=(float(nn+1)/2.+x)/float(nn)*beta(nn-1,x+0.5)+(float(nn+1)/2.-x)/float(nn)*beta(nn-1,x-0.5)        
endif
    
end function beta
   
real(kind=8) function beta_array(x) 
integer,parameter::nb=10**5
real(kind=8),dimension(nb+1)::xb,yb
real(kind=8)::xmin,xmax,dx
save id,xb,yb
data id/0/
    
xmax = float(n+1)/2.
xmin = -xmax 
dx=(xmax-xmin)/float(nb)
       
if (id == 0) then
   do i=1,nb+1
      xb(i) = xmin + dx * float(i-1)
      yb(i) = beta(n,xb(i))
   enddo
   id = 1
endif
    
if (x<xmin.or.x>xmax) then
   beta_array=0.
else    
  iq=int((x-xmin)/(xmax-xmin)*float(nb))+1 
  beta_array=yb(iq)+(yb(iq+1)-yb(iq))*(x-xb(iq))/dx
endif     
    
end function beta_array

real(kind=8) function beta_diff(nn,x)
integer,parameter::nb=10**5
real(kind=8),dimension(nb+1)::xq,yq
real(kind=8) :: x,xmin,xmax,dx
save iq,xq,yq
data iq/0/
    
xmax = float(nn+1)/2.
xmin = -xmax 
dx=(xmax-xmin)/float(nb)
       
if (iq == 0) then
    do i=1,nb+1
       xq(i) = xmin + dx * float(i-1)
       yq(i) = beta(nn-1,xq(i)+0.5)-beta(nn-1,xq(i)-0.5)
    enddo
    iq = 1
endif
    
if (x<xmin.or.x>xmax) then
   beta_diff=0.
else    
   iq = int((x-xmin)/(xmax-xmin)*float(nb))+1 
   beta_diff = yq(iq) + (yq(iq+1)-yq(iq))*(x-xq(iq))/dx
endif     
    
end function beta_diff

subroutine bspline_tablemaker
real(kind=8)::dx,xb
     
dx=1./float(mpp)
    
!$omp parallel do default(shared) private(i,xb)
do i=0,msp*mpp
   xb = dx * float(i)
   btable(i) = beta(n,xb)
enddo
!$omp end parallel do

end subroutine bspline_tablemaker
    
real(kind=8) function betak(nn,xk)
real(kind=8)::xk
    
if (xk==0) then
   betak=1.
else    
   betak=(sin(pi*xk)/pi/xk)**float(nn+1)
endif
    
return
end function betak

real(kind=8) function alphak(nn,xk)
integer,parameter::nmax=15
real(kind=8),dimension(0:nmax)::beta_n21
real(kind=8)::xk,xi,s
save ig, beta_n21
data ig/0/

if (nn>nmax) write(*,'(''exceed the maxmum order of bspline'')')

n21=2*nn+1
	
if (ig==0) then	
    beta_n21=0.
	do i=0,nn
       xi=float(i)
       beta_n21(i)=beta(n21,xi)
    enddo
	ig=1
endif
	
s=0.
do i=1,nn
   xi = float(i)
   s = s + beta_n21(i) * cos(tpi*xi*xk)
enddo
	
alphak = beta_n21(0) + 2. * s   
	
return
end function alphak

real(kind=8) function BLscaling(nn,xk)
real(kind=8)::xk
	
BLscaling=(betak(nn,xk)/alphak(nn,xk))**2
  
end function BLscaling    

end module B_splines
    

	    

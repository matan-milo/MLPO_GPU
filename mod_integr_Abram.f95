MODULE integr_Abram 

USE constantes

IMPLICIT NONE
integer,parameter :: n=2    !number of integration variables on surface
integer :: n1,n2,n_e
!character(LEN=18) :: nom_fich_n1,nom_fich_n2,nom_fich_n_e

REAL(wp),dimension(:,:),allocatable   :: xy
REAL(wp),dimension(:),allocatable   :: wi
integer :: n_wi
REAL(wp),dimension(:),allocatable :: xi_e,wi_e   

INTERFACE def_integr
  MODULE PROCEDURE def_integr
END INTERFACE

INTERFACE points_integr_segment
  MODULE PROCEDURE points_integr_segment
END INTERFACE

INTERFACE points_integr_rectangle
  MODULE PROCEDURE points_integr_rectangle
END INTERFACE

INTERFACE config_integr_Gauss_wonag
  MODULE PROCEDURE config_integr_Gauss_wonag
END INTERFACE

INTERFACE config_integr_Gauss
  MODULE PROCEDURE config_integr_Gauss
END INTERFACE

INTERFACE config_integr_double_Gauss
  MODULE PROCEDURE config_integr_double_Gauss
END INTERFACE

INTERFACE config_integr_simple_Gauss
  MODULE PROCEDURE config_integr_simple_Gauss
END INTERFACE

CONTAINS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE def_integr

IMPLICIT NONE

NAMELIST/INTEGR_ORDER/n1, n2, n_e 
!NAMELIST/GAUSSQ_FILES/nom_fich_n1, nom_fich_n2, nom_fich_n_e

READ (12,NML=INTEGR_ORDER)
!READ (12,NML=GAUSSQ_FILES)

END SUBROUTINE def_integr

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE points_integr_segment(vmin,vmax,vari,Coef)         

IMPLICIT NONE

real(wp), intent(in) :: vmin,vmax
REAL(wp), dimension(:), intent(out):: vari
REAL(wp), intent(out) :: Coef
REAL(wp) :: hv,vmed
INTEGER :: i_wi

hv=0.5_wp*(vmax-vmin)
Coef=hv    
vmed=0.5D0*(vmax+vmin)
do i_wi=1,n_e
vari(i_wi)=hv*xi_e(i_wi)+vmed
end do
END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE points_integr_rectangle(vmin,vmax,vari,Coef)         

IMPLICIT NONE

real(wp), intent(in) :: vmin(n),vmax(n)
REAL(wp), dimension(:,:), intent(out):: vari
REAL(wp), intent(out) :: Coef
REAL(wp),dimension(n) :: h,vmed
INTEGER :: i_wi

h=0.5D0*(vmax-vmin)
Coef=h(1)*h(2)       !4.D0*  
vmed=0.5D0*(vmax+vmin)
do i_wi=1,n_wi
vari(:,i_wi)=(/h(1)*xy(1,i_wi),h(2)*xy(2,i_wi)/)+vmed
end do
END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE config_integr_Gauss_wonag(n,xi,wi)
IMPLICIT NONE
INTEGER, intent(in) :: n  
!character(LEN=*),intent(in) :: nom_fich            
REAL(wp), DIMENSION(:),intent(out) :: xi,wi

character(LEN=18) :: nom_fich   
INTEGER :: ix

if (n < 10) then
 write(nom_fich,'(A9,I1,A8)') 'Gaussq_00',n,'_w_x.txt'
else if (n<100) then
 write(nom_fich,'(A8,I2,A8)') 'Gaussq_0',n,'_w_x.txt'
else
 write(nom_fich,'(A7,I2,A8)') 'Gaussq_',n,'_w_x.txt'
end if

70 FORMAT(2(E23.15))
OPEN(10,file='Gaussquad/'//nom_fich,status='UNKNOWN')
do ix=1,n
  READ(10,fmt=70) wi(ix),xi(ix) 
end do
CLOSE(10)


END SUBROUTINE config_integr_Gauss_wonag

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE config_integr_Gauss(n,xi,wi)
IMPLICIT NONE
INTEGER, intent(in) :: n
REAL(wp), DIMENSION(:), intent(out) :: xi,wi

SELECT CASE (n)    !order of Gaussian quadrature

CASE(2)
 xi(1)=-0.577350269189626D0
 xi(2)= 0.577350269189626D0
 wi(1)= 1.000000000000000D0
 wi(2)= 1.000000000000000D0
CASE(3)
 xi(1)=-0.774596669241483D0
 xi(2)= 0.000000000000000D0
 xi(3)= 0.774596669241483D0
 wi(1)= 0.555555555555556D0
 wi(2)= 0.888888888888889D0
 wi(3)= 0.555555555555556D0
CASE(4)
 xi(1)=-0.861136311594053D0
 xi(2)=-0.339981043584856D0
 xi(3)= 0.339981043584856D0
 xi(4)= 0.861136311594053D0
 wi(1)= 0.347854845137454D0
 wi(2)= 0.652145154862546D0
 wi(3)= 0.652145154862546D0
 wi(4)= 0.347854845137454D0
CASE(5)
 xi(1)=-0.906179845938664D0
 xi(2)=-0.538469310105683D0
 xi(3)= 0.000000000000000D0
 xi(4)= 0.538469310105683D0
 xi(5)= 0.906179845938664D0
 wi(1)= 0.236926885056189D0
 wi(2)= 0.478628670499366D0
 wi(3)= 0.568888888888889D0
 wi(4)= 0.478628670499366D0
 wi(5)= 0.236926885056189D0
CASE(7)
 xi(1)=-0.949107912342758E+00
 xi(2)=-0.741531185599394E+00
 xi(3)=-0.405845151377397E+00
 xi(4)= 0.781344102744529E-16
 xi(5)= 0.405845151377398E+00
 xi(6)= 0.741531185599395E+00
 xi(7)= 0.949107912342759E+00
 wi(1)= 0.129484966168870E+00
 wi(2)= 0.279705391489277E+00
 wi(3)= 0.381830050505119E+00
 wi(4)= 0.417959183673469E+00
 wi(5)= 0.381830050505119E+00
 wi(6)= 0.279705391489276E+00
 wi(7)= 0.129484966168868E+00

END SELECT

END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE config_integr_double_Gauss
!computes the number of integrand points from linear quadrature orders
!allocates coordinates and weights according to quadrature rule
IMPLICIT NONE

INTEGER :: i_wi,ix,iy
REAL(wp), DIMENSION(:), ALLOCATABLE :: xi1,wi1
REAL(wp), DIMENSION(:), ALLOCATABLE :: xi2,wi2

ALLOCATE(xi1(n1))
ALLOCATE(wi1(n1))
ALLOCATE(xi2(n2))
ALLOCATE(wi2(n2))

!CALL config_integr_Gauss_wonag(n1,nom_fich_n1,xi1,wi1)  !suivant rho
!CALL config_integr_Gauss_wonag(n2,nom_fich_n2,xi2,wi2)  !suivant psi
CALL config_integr_Gauss_wonag(n1,xi1,wi1)  !suivant rho
CALL config_integr_Gauss_wonag(n2,xi2,wi2)  !suivant psi

n_wi=n1*n2
ALLOCATE(xy(n,n_wi))
ALLOCATE(wi(n_wi))

i_wi=1
do ix=1,n1
do iy=1,n2
  xy(:,i_wi)=(/xi1(ix),xi2(iy)/)
  wi(i_wi)=wi1(ix)*wi2(iy)           !*0.25D0
  i_wi=i_wi+1
end do
end do

!print *,'n1=',n1,'n2=',n2,'n_wi=',n_wi
END SUBROUTINE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE config_integr_simple_Gauss
!computes the number of integrand points from linear quadrature orders
!allocates coordinates and weights according to quadrature rule
IMPLICIT NONE

  ALLOCATE(xi_e(n_e))
  ALLOCATE(wi_e(n_e))
!  CALL config_integr_Gauss_wonag(n_e,nom_fich_n_e,xi_e,wi_e) 
  CALL config_integr_Gauss_wonag(n_e,xi_e,wi_e) 

END SUBROUTINE


END MODULE integr_Abram

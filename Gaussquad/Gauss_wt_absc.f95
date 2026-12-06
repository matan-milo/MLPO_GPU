PROGRAM GAUSS_WT_ABSC

USE nag_quad_util

IMPLICIT NONE

INTEGER, PARAMETER :: wp=KIND(1.0D0)
INTEGER :: n,ii,longueur
REAL(wp), DIMENSION(:),ALLOCATABLE :: xi,wi
CHARACTER(LEN=18) :: nom_fichier   !nb de coeffs donne avec trois caracteres
CHARACTER(LEN=3) :: nbre

n=113
nbre='113'
print *,nbre

ALLOCATE(xi(1:n))
ALLOCATE(wi(1:n))

nom_fichier='Gaussq_'//nbre//'_w_x.txt'
print *,nom_fichier

CALL nag_quad_gs_wt_absc(0,-1._wp,1._wp,wi,xi)

70 FORMAT(2(E23.15))
OPEN(10,file=nom_fichier,status='UNKNOWN')
do ii=1,n
  WRITE(10,fmt=70) wi(ii),xi(ii) 
end do
CLOSE(10)

!print *,'n1=',n1,'n2=',n2,'n_wi=',n_wi_sub


END PROGRAM GAUSS_WT_ABSC



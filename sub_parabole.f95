SUBROUTINE parabole(coord_integr,norm_sort,omega,var,n)

USE type_point
USE ant_refl          !for h,F

IMPLICIT NONE

!REAL(wp),intent(in) :: var(:)        !var vaut (rho_integr,psi_integr)
integer n
REAL(wp),dimension(n) :: var
TYPE(vect3),intent(out) :: coord_integr
TYPE(vect3),intent(out) :: norm_sort
REAL(wp),intent(out) :: omega             !terme differentiel integration
REAL(wp) :: xintegr,yintegr,zintegr
REAL(wp) :: df

!print*,'h=',h
!print*,'var=',var
xintegr=h+var(1)*cos(var(2))
yintegr=var(1)*sin(var(2))
zintegr=(xintegr**2 + yintegr**2)/(4._wp*F) - F
coord_integr=vect3(xintegr,yintegr,zintegr)

df=SQRT(2._wp+zintegr/F)
norm_sort=vect3(xintegr/(-2._wp*F),yintegr/(-2._wp*F),1._wp)
norm_sort=norm_sort/df    !in repere_surface, defined in mod_ant_refl

omega=var(1)*df

!PRINT *,var(1)/(0.5*Dm),var(2)*180./pi,norm_sort

END SUBROUTINE parabole


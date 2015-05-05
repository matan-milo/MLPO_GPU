SUBROUTINE edge_parabole(coord_integr,repere_local_iwi,omega,rho,var)

USE type_point
USE ant_refl

IMPLICIT NONE

REAL(wp),intent(in) :: var,rho        !var vaut psi_integr
TYPE(vect3),intent(out) :: coord_integr
TYPE(repere),intent(out) :: repere_local_iwi
REAL(wp),intent(out) :: omega             !terme differentiel integration

REAL(wp) :: xintegr,yintegr,zintegr
REAL(wp) :: df,normt
TYPE(vect3) :: norm_sort

!!!in repere_surface
xintegr=h+rho*cos(var)     !h declared in mod_ant_refl
yintegr=rho*sin(var)
zintegr=(xintegr**2 + yintegr**2)/(4._wp*F) - F
coord_integr=vect3(xintegr,yintegr,zintegr)

repere_local_iwi%O=coord_integr
normt=SQRT(1+(h*SIN(var)/(2._wp*F))**2)
repere_local_iwi%c=vect3(-SIN(var),COS(var),-h*SIN(var)/(2*F))/normt
!unit tangent vector

df=SQRT(2._wp+zintegr/F)
norm_sort=vect3(xintegr/(-2.D0*F),yintegr/(-2.D0*F),1.D0)
norm_sort=norm_sort/df    !in repere_surface, defined in mod_ant_refl

repere_local_iwi%a=norm_sort.cross.repere_local_iwi%c
repere_local_iwi%b=repere_local_iwi%c.cross.repere_local_iwi%a

!IF (((deg(var)<91.).AND.(90.<deg(var))).OR.((270.<deg(var)).AND.(deg(var)<271.))) THEN
!PRINT *,deg(var),repere_local_iwi
!END IF

omega=rho*normt

END SUBROUTINE edge_parabole


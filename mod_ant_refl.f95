MODULE ant_refl
!defines repere_parab et repere_source

USE type_repere
USE frequence

IMPLICIT NONE
NAMELIST/GEOM_ANT_REFL/Dm_sur_lamb, h_sur_lamb, theta0_deg, theta_st_deg, F_sur_lamb, decal_y_source_sur_lamb

REAL(wp) :: Dm_sur_lamb,h_sur_lamb,theta0_deg,theta_st_deg
REAL(wp) :: F_sur_lamb,decal_y_source_sur_lamb
REAL(wp) :: F,decal_y,Dm,h,theta0,thetaC,theta_st

TYPE(repere) :: repere_surface = repere_global  !where surface geometry is defined by its equation
TYPE(repere) :: repere_source
TYPE(repere) :: repere_obs = repere_global
TYPE(repere) :: repere_obs2
REAL(wp),DIMENSION(3,3) :: M12_obs_global, M12_obs_surface
REAL(wp),DIMENSION(3,3) :: M12_source_surface
REAL(wp),DIMENSION(3,3) :: M12_source_obs,M12_obs_source

!computed by internal subroutine circ_sphere
!1:source; 2:refl; 3:global
TYPE(vect3) :: O1,O2,O3  !circumscribing sphere centers 
REAL(wp) :: R1,R2,R3     !circumscribing sphere radii

!INTERFACE

! SUBROUTINE parabole(coord_integr,norm_sort,omega,var)
!  USE type_point
!  IMPLICIT NONE
!  REAL(wp), intent(IN) :: var(:)
!  TYPE(vect3), intent(OUT) :: coord_integr
!  TYPE(vect3), intent(OUT) :: norm_sort
!  REAL(wp), intent(OUT) :: omega
! END SUBROUTINE parabole
!
!END INTERFACE

INTERFACE def_repere_source
 MODULE PROCEDURE def_repere_source
END INTERFACE

INTERFACE def_param_geom_unreflparab
 MODULE PROCEDURE def_param_geom_unreflparab
END INTERFACE

INTERFACE ant_circ_sphere
 MODULE PROCEDURE ant_circ_sphere
END INTERFACE

INTERFACE coord_point_parab
 MODULE PROCEDURE coord_point_parab
END INTERFACE

CONTAINS

SUBROUTINE def_repere_source
IMPLICIT NONE
!thetaC=rad(theta0_deg)
decal_y=decal_y_source_sur_lamb*lambda0             !change avec scale_f
print *,'lambda=',lambda0,'decal_y=',decal_y,'theta0=',theta0*180/pi
repere_source%O = vect3(0,decal_y,0)
repere_source%a = COS(theta0)*repere_global%a + SIN(theta0)*repere_global%c
repere_source%b = -repere_global%b
repere_source%c = SIN(theta0)*repere_global%a - COS(theta0)*repere_global%c   ! source tournee en sens inverse du reflecteur

O1=repere_source%O
M12_source_surface=M12(repere_source,repere_surface)
M12_source_obs=M12(repere_source,repere_obs)
M12_obs_source=M12(repere_obs,repere_source)

END SUBROUTINE def_repere_source

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE def_param_geom_unreflparab
IMPLICIT NONE
!REAL :: theta_U
REAL(wp) :: invC
READ (12,NML=GEOM_ANT_REFL)
F=F_sur_lamb*lambda_sc1          !ne change pas avec scale_f
theta_st=rad(theta_st_deg)
IF (Dm_sur_lamb == 0.) THEN
  !antenna geom defined by angle theta0, tilted angle of radiation of the sourceto the center of the parab reflector
  theta0=rad(theta0_deg)
  !h=2*F*tan(theta0/2)
  !theta_U=rad(theta_st_deg+theta0_deg)
  !Dm=4*F*(tan(theta_U/2.)-tan(theta0/2.))
  invC=1/(cos(theta0)+cos(theta_st))
  Dm=4*F*sin(theta_st)*invC
  h=2*F*sin(theta0)*invC
ELSE
  !antenna geom defined by projected parab diameter and height of its **center**
  Dm=Dm_sur_lamb*lambda_sc1
  h=h_sur_lamb*lambda_sc1
  theta0=atan(h/abs(h**2/(4*F)-F))
END IF
 PRINT *, 'Dm=',Dm,'h=',h,'theta0=',theta0*180/pi
 PRINT *,'theta_st_deg=',theta_st_deg,'theta_st=',theta_st
END SUBROUTINE def_param_geom_unreflparab

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE ant_circ_sphere
!point coordinates in global coord system
IMPLICIT NONE
TYPE(vect3) :: H2,Opr2,L2,L1,S
REAL(wp) :: det,n1,n2

H2=coord_point_parab(Dm/2,0._wp)        !highest point of parabola
Opr2=coord_point_parab(0._wp,0._wp)     !center of parabola
L2=coord_point_parab(Dm/2,pi)           !lowest point of parabola
S=coord_point_parab(Dm/2,pi/2)          !lateral point (ymax)
L1=repere_source%O
print *,'H2=',H2
print *,'L2=',L2
print *,'L1=',L1

if (L1%xx /= Opr2%xx) then
!offset antenna config
 det=(L2%xx-H2%xx)*(L1%zz-H2%zz) -(L1%xx-H2%xx)*(L2%zz-H2%zz)
 n2=normv(L2)**2-normv(H2)**2
 n1=normv(L1)**2-normv(H2)**2 
 O3%xx=0.5_wp*(n2*(L1%zz-H2%zz) - n1*(L2%zz-H2%zz))/det
 O3%zz=0.5_wp*(n1*(L2%xx-H2%xx) - n2*(L1%xx-H2%xx))/det
 O3%yy=0._wp
 R3=normv(L1-O3)
 print *,'offset: O3=',O3
 print *,'R3=',R3,normv(H2-O3),normv(Opr2-O3),normv(L2-O3),normv(S-O3)
else
!centered antenna config
 O3=0.5_wp*(L2+H2)
 R3=0.5_wp*Dm;
 print *,'centered: O3=',O3
 print *,'R3=',R3,normv(H2-O3),normv(Opr2-O3),normv(L2-O3),normv(L1-O3),normv(S-O3)
end if 

END SUBROUTINE ant_circ_sphere

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FUNCTION coord_point_parab(rho,psi)
!computes coordinates of a parabola point, from integration variables, in repere_surface (where the surface equation is given)
!called by SUBROUTINE def_config_patches in MODULE config_patches
IMPLICIT NONE
REAL(wp),intent(in) :: rho,psi
TYPE(vect3) :: coord_point_parab
REAL(wp) :: xpp,ypp,zpp
xpp=h+rho*cos(psi)
ypp=rho*sin(psi)
zpp=(xpp**2 + ypp**2)/(4*F) - F
coord_point_parab=vect3(xpp,ypp,zpp) 
END FUNCTION coord_point_parab

END MODULE ant_refl

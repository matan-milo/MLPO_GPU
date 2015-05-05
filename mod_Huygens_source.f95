MODULE Huygens

USE ant_refl

IMPLICIT NONE

INTERFACE  source_Huygens
 MODULE PROCEDURE source_Huygens
END INTERFACE

CONTAINS

!****************************************************
SUBROUTINE source_Huygens(polar_case,H_polar,E_polar,u_incid,amp_commune,un_point)
!donne le champ source dans le repere_source

USE type_point

IMPLICIT NONE
INTEGER, intent(in) :: polar_case
TYPE(point), intent(in) :: un_point
TYPE(vect3), intent(out) :: E_polar, H_polar, u_incid
COMPLEX(wp), intent(out) :: amp_commune
REAL(wp) :: r_s,theta_s,phi_s,k0r_s        !,kx,ky
REAL(wp),DIMENSION(3) :: polar
TYPE(repere) :: repere_sph
 
!d'apres le programme appelant,syst2 = repere_source
r_s=un_point%syst2%ses_coord_sph%r
theta_s=un_point%syst2%ses_coord_sph%theta
phi_s=un_point%syst2%ses_coord_sph%phi

!PRINT *,'r_s/F=',r_s/F,theta_s*180./pi,phi_s*180./pi

k0r_s=k0*r_s 
amp_commune=jk*CMPLX(COS(k0r_s),-SIN(k0r_s),wp)*(1._wp+cos(theta_s))/(4*pi*r_s)

!!!!!E_polar (unit vector) expression in the coordinate system associated to point_surface in spherical coordinates in the source coord system
      polar(3) = 0.            !u_r
      SELECT CASE (polar_case)
       CASE(1)          !x polar
         polar(1) = cos(phi_s)   !u_theta  
         polar(2) = -sin(phi_s)    !u_phi  
       CASE(2)          !y polar
         polar(1) = sin(phi_s)    !u_theta  
         polar(2) = cos(phi_s)       !u_phi        cos(theta_s)* 
      END SELECT

repere_sph = repere_spherique(un_point%syst2%ses_coord_sph,repere_source)      !vecteurs de base spher dans base du repere_source         
!expression de E_polar dans la base du repere_source
E_polar=polar(1)*repere_sph%a + polar(2)*repere_sph%b

u_incid = un_point%syst2%ses_coord_car
u_incid = u_incid/normv(u_incid)            !dans repere_source

H_polar = (u_incid.cross.E_polar)/eta0
!resultats dans repere_source

END SUBROUTINE source_Huygens

END MODULE Huygens
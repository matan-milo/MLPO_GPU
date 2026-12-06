MODULE gauss

USE ant_refl

IMPLICIT NONE
REAL(wp) :: taper,b,Nf_gauss,k0b  !k0b for sub_sprim3D

INTERFACE  def_gauss
 MODULE PROCEDURE def_gauss
END INTERFACE

INTERFACE  source_gauss
 MODULE PROCEDURE source_gauss
END INTERFACE

CONTAINS

!****************************************************
SUBROUTINE def_gauss

     IMPLICIT NONE
     real(wp) :: Int
     NAMELIST/TAPER_GAUSS/taper

     READ (12,NML=TAPER_GAUSS)
   PRINT *,'taper=',taper,'theta_st=',theta_st,'LOG10(e)=',LOG10(e)
     !pour TICRA2
     k0b=(20*LOG10((1+COS(theta_st))*0.5)-taper)/(20*(1-COS(theta_st))*LOG10(e))
     Int=(EXP(2*k0b)*(2.D0*k0b**2-1.5D0*k0b+0.5D0) - EXP(-2*k0b)*0.5D0*k0b*(k0b+1.D0))/(k0b**3)
     Nf_gauss=SQRT(2._wp/Int)*sqrt(2._wp*eta0)*k0
     b=k0b/k0
     R1=1.5_wp*sqrt(lambda0*b/pi)
     PRINT *,'b=',b,'R1=',R1

END SUBROUTINE def_gauss

!********************************************************
SUBROUTINE source_gauss(polar_case,H_polar,E_polar,u_incid,amp_commune,un_point_surface)
!donne le champ source dans le repere_source

USE type_point

IMPLICIT NONE
!REAL(wp) :: k0b
INTEGER, intent(in) :: polar_case
TYPE(point) :: un_point_surface
TYPE(vect3) :: E_polar, H_polar, u_incid
REAL(wp) :: theta_s,phi_s          !,r_s,k0r_s
COMPLEX(wp),DIMENSION(3) :: Rvec
COMPLEX(wp) :: amp_commune,R,kR
REAL(wp),DIMENSION(3) :: polar
TYPE(repere) :: repere_sph
INTRINSIC CMPLX,EXP
 
!d'apres le programme appelant,syst2 = repere_source
!r_s=un_point_surface%syst2%ses_coord_sph%r
Rvec=array(un_point_surface%syst2%ses_coord_car)-(/(0._wp,0._wp),(0._wp,0._wp),-j*b/)
R=sqrt(Rvec(1)**2+Rvec(2)**2+Rvec(3)**2)
theta_s=un_point_surface%syst2%ses_coord_sph%theta
phi_s=un_point_surface%syst2%ses_coord_sph%phi

!k0r_s=k0*r_s
!amp_commune=CMPLX(COS(k0r_s),-SIN(k0r_s),wp)/k0r_s*EXP(k0b*COS(theta_s))*(1+COS(theta_s))*Nf_gauss
!TICRA GRASP8 Techn Descr p.98 (eq 2.3-46): Gaussian feed far field

kR=k0*R
amp_commune=EXP(-j*kR)/kR*(1+COS(theta_s))*Nf_gauss
!TICRA GRASP8 Techn Descr p.96-97 (eq 2.3-39;40): Gaussian feed

!!!!!E_polar (unit vector) expression in the coordinate system associated to point_surface in spherical coodinates in the source coord system
      polar(3) = 0.            !u_r
      SELECT CASE (polar_case)
       CASE(1)          !x polar
         polar(1) = cos(phi_s)   !u_theta  
         polar(2) = -sin(phi_s)    !u_phi  
       CASE(2)          !y polar
         polar(1) = sin(phi_s)    !u_theta  
         polar(2) = cos(phi_s)       !u_phi        cos(theta_s)* 
      END SELECT

repere_sph = repere_spherique(un_point_surface%syst2%ses_coord_sph,repere_source)
!expression de E_polar dans la base du repere_source
E_polar=polar(1)*repere_sph%a + polar(2)*repere_sph%b

u_incid = un_point_surface%syst2%ses_coord_car
u_incid = u_incid/normv(u_incid)            !dans repere_source

H_polar = (u_incid.cross.E_polar)/eta0


END SUBROUTINE source_gauss

END MODULE gauss
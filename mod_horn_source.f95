MODULE horn

USE ant_refl         !for repere_source

IMPLICIT NONE
REAL(wp) :: Lx,Ly,t,Nf_cornet

INTERFACE  def_cornet
 MODULE PROCEDURE def_cornet
END INTERFACE

INTERFACE  source_cornet
 MODULE PROCEDURE source_cornet
END INTERFACE

CONTAINS

!****************************************************
SUBROUTINE def_cornet

    USE frequence

    IMPLICIT NONE
    NAMELIST/OUV_CORNET/Lx, Ly

    READ (12,NML=OUV_CORNET)
    t=sqrt(1-(pi/(k0*Lx))**2)
    Nf_cornet=2.D0*SQRT(eta0*Lx/Ly)
    R1=sqrt(Lx**2+Ly**2)*0.5_wp

END SUBROUTINE def_cornet

!*****************************************************
SUBROUTINE source_cornet(E_polary,H_polary,u_incid,amp_commune,un_point_surface)
!computes radiated source field in repere_source

USE type_point

IMPLICIT NONE

TYPE(point) :: un_point_surface
TYPE(vect3) :: E_polary, H_polary, u_incid
REAL(wp) :: r_s,theta_s,phi_s,kx,ky,kxLx,k0r_s
COMPLEX(wp) :: amp_commune
REAL(wp),DIMENSION(3) :: polar
TYPE(repere) :: repere_sph
REAL(wp),DIMENSION(3,3) :: matrice
 
!d'apres le programme appelant,syst2 = repere_source
r_s=un_point_surface%syst2%ses_coord_sph%r
theta_s=un_point_surface%syst2%ses_coord_sph%theta
phi_s=un_point_surface%syst2%ses_coord_sph%phi

kx=k0*sin(theta_s)*cos(phi_s)
ky=k0*sin(theta_s)*sin(phi_s)
kxLx=kx*Lx
k0r_s=k0*r_s 
amp_commune=jk*CMPLX(COS(k0r_s),-SIN(k0r_s),wp)/r_s*cos(kxLx/2)*sin(ky*Ly/2)/(ky*(pi**2-kxLx**2))*Nf_cornet 

IF (theta_s.EQ.0) THEN
  print *,'amp_commune=',amp_commune
END IF
!print *,'un_point_surface%coord_sph=',r_s,theta_s*180/pi,phi_s*180/pi,'amp_commune=',20*LOG10(ABS(amp_commune))  

!expression of E_polary at point_surface, in the spherical coordinate basis associated to that point in repere source
polar(3) = 0.            !u_r
polar(1) = (t*cos(theta_s)+1.D0)*sin(phi_s)    !u_theta  
polar(2) = (t+cos(theta_s))*cos(phi_s)    !u_phi  
repere_sph = repere_spherique(un_point_surface%syst2%ses_coord_sph,repere_source)
!expression de E_polary dans la base du repere_source
matrice = M12(repere_sph,repere_source)
E_polary=vec_de(MATMUL(matrice,polar))

u_incid = un_point_surface%syst2%ses_coord_car
u_incid = u_incid/normv(u_incid)            !dans repere_source

H_polary = (u_incid.cross.E_polary)/eta0


END SUBROUTINE source_cornet

END MODULE horn
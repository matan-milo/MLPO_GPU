MODULE type_point

USE type_repere
USE constantes
!USE mvect3

IMPLICIT NONE

TYPE coord_spher
  SEQUENCE
  REAL(wp) :: r,theta,phi
END TYPE coord_spher

TYPE coord_cyl
  REAL(wp) :: rho,psi,z
END TYPE coord_cyl

TYPE rep_et_coor
  SEQUENCE
  TYPE(repere) :: un_repere
  TYPE(coord_spher) :: ses_coord_sph
  TYPE(vect3) :: ses_coord_car
END TYPE rep_et_coor

TYPE point
  SEQUENCE
  TYPE(coord_spher) :: c_sph_glob
  TYPE(vect3) :: c_car_glob
  TYPE(rep_et_coor) :: syst1,syst2,syst3
END TYPE point

INTRINSIC ACOS,SQRT,SIN,COS

!Changement de coordonnees, de cartesiennes a spheriques, dans le meme repere
INTERFACE calc_coor_sph_de
 MODULE PROCEDURE coor_sph_de
END INTERFACE

!Changement de coordonnees, de spheriques a cartesiennes, dans le meme repere
INTERFACE calc_coor_car_de
 MODULE PROCEDURE coor_car_de
END INTERFACE

!Changement de coordonnees, de cylindriques a cartesiennes, dans le meme repere
INTERFACE calc_coor_car_de_cyl
 MODULE PROCEDURE coor_car_de_cyl
END INTERFACE

!Changement de coordonnees, de cartesiennes a cylindriques, dans le meme repere
INTERFACE calc_coor_cyl_de_car
 MODULE PROCEDURE coor_cyl_de_car
END INTERFACE

!Changement de coordonnees cartesiennes lie a un changement de repere
INTERFACE calc_coor_car2_de
 MODULE PROCEDURE coor_car2_de
END INTERFACE

INTERFACE def_point_complet_decart
 MODULE PROCEDURE point_complet_decart
END INTERFACE

INTERFACE def_point_complet_despher
 MODULE PROCEDURE point_complet_despher
END INTERFACE

INTERFACE def_repere_spherique
 MODULE PROCEDURE repere_spherique
END INTERFACE

CONTAINS


FUNCTION coor_sph_de(point_car)
 IMPLICIT NONE
 TYPE(vect3),intent(in) :: point_car
 TYPE(coord_spher)      :: coor_sph_de
 IF ((point_car%xx.EQ.0.).AND.(point_car%yy.EQ.0.)) THEN
  IF (point_car%zz>=0.) THEN
   coor_sph_de%r = point_car%zz
   coor_sph_de%theta = 0.
  ELSE
   coor_sph_de%r = -point_car%zz
   coor_sph_de%theta = pi
  END IF
   coor_sph_de%phi = 0.
 ELSE
   coor_sph_de%r = SQRT(point_car%xx**2 + point_car%yy**2 + point_car%zz**2)
   coor_sph_de%theta = ATAN2(SQRT(point_car%xx**2 + point_car%yy**2),point_car%zz)
   coor_sph_de%phi = ATAN2(point_car%yy,point_car%xx)
   IF (coor_sph_de%phi<0.) coor_sph_de%phi=coor_sph_de%phi+2*pi
 END IF 
END FUNCTION coor_sph_de

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FUNCTION coor_car_de(point_sph)
 IMPLICIT NONE
 TYPE(vect3)                  :: coor_car_de
 TYPE(coord_spher),intent(in) :: point_sph
!PRINT *,'point_sph=',point_sph
   coor_car_de%xx = point_sph%r*SIN(point_sph%theta)*COS(point_sph%phi)
   coor_car_de%yy = point_sph%r*SIN(point_sph%theta)*SIN(point_sph%phi)
   coor_car_de%zz = point_sph%r*COS(point_sph%theta)
!PRINT *,'coor_car_de%xx=',coor_car_de%xx
!PRINT *,'coor_car_de%yy=',coor_car_de%yy
END FUNCTION coor_car_de

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FUNCTION coor_car_de_cyl(point_cyl)
 IMPLICIT NONE
 TYPE(vect3)                  :: coor_car_de_cyl
 TYPE(coord_cyl),intent(in) :: point_cyl
   coor_car_de_cyl%xx = point_cyl%rho*COS(point_cyl%psi)
   coor_car_de_cyl%yy = point_cyl%rho*SIN(point_cyl%psi)
   coor_car_de_cyl%zz = point_cyl%z
END FUNCTION coor_car_de_cyl

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FUNCTION coor_cyl_de_car(point_car)
 IMPLICIT NONE
 TYPE(vect3),intent(in)    :: point_car
 TYPE(coord_cyl) :: coor_cyl_de_car
   coor_cyl_de_car%rho = SQRT(point_car%xx**2 + point_car%yy**2)
   IF (coor_cyl_de_car%rho.NE.0) THEN
      coor_cyl_de_car%psi = ACOS(point_car%xx / coor_cyl_de_car%rho)
   ELSE
      coor_cyl_de_car%psi = 0.
      PRINT *,'rho est nul'
   END IF
   coor_cyl_de_car%z = point_car%zz
END FUNCTION coor_cyl_de_car

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FUNCTION coor_car2_de(point_car1,repere1,repere2)
 IMPLICIT NONE
 TYPE(vect3) :: coor_car2_de
 TYPE(vect3),intent(in) :: point_car1
 TYPE(repere), intent(in) :: repere1,repere2
 TYPE(vect3) :: c_car2_O1,v_base2_O1P
 c_car2_O1= M12(repere_global,repere2).prod.(repere1%O-repere2%O)
 v_base2_O1P = M12(repere1,repere2).prod.point_car1  
 coor_car2_de = c_car2_O1 + v_base2_O1P
END FUNCTION coor_car2_de

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FUNCTION point_complet_decart(repere_de_def,des_coord_cart,repere2,repere3)
 IMPLICIT NONE

 TYPE(point)                   :: point_complet_decart
 TYPE(repere), intent(in)      :: repere_de_def,repere2,repere3
 TYPE(vect3), intent(in) :: des_coord_cart

 point_complet_decart%syst1%un_repere = repere_de_def
 point_complet_decart%syst1%ses_coord_car = des_coord_cart
 point_complet_decart%syst1%ses_coord_sph = coor_sph_de(point_complet_decart%syst1%ses_coord_car)

 point_complet_decart%c_car_glob = coor_car2_de(point_complet_decart%syst1%ses_coord_car,repere_de_def,repere_global)
 point_complet_decart%c_sph_glob = coor_sph_de(point_complet_decart%c_car_glob)

 point_complet_decart%syst2%un_repere = repere2
 point_complet_decart%syst2%ses_coord_car = coor_car2_de(point_complet_decart%c_car_glob,repere_global,repere2)
 point_complet_decart%syst2%ses_coord_sph = coor_sph_de(point_complet_decart%syst2%ses_coord_car)

 point_complet_decart%syst3%un_repere = repere3
 point_complet_decart%syst3%ses_coord_car = coor_car2_de(point_complet_decart%c_car_glob,repere_global,repere3)
 point_complet_decart%syst3%ses_coord_sph = coor_sph_de(point_complet_decart%syst3%ses_coord_car)
 
END FUNCTION point_complet_decart

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FUNCTION point_complet_despher(repere_de_def,des_coord_sph,repere2,repere3)
 IMPLICIT NONE

 TYPE(point)                   :: point_complet_despher
 TYPE(repere), intent(in)      :: repere_de_def,repere2,repere3
 TYPE(coord_spher), intent(in) :: des_coord_sph

 point_complet_despher%syst1%un_repere = repere_de_def
 point_complet_despher%syst1%ses_coord_sph = des_coord_sph
 point_complet_despher%syst1%ses_coord_car = coor_car_de(point_complet_despher%syst1%ses_coord_sph)

 point_complet_despher%c_car_glob = coor_car2_de(point_complet_despher%syst1%ses_coord_car,repere_de_def,repere_global)
 point_complet_despher%c_sph_glob = coor_sph_de(point_complet_despher%c_car_glob)

 point_complet_despher%syst2%un_repere = repere2
 point_complet_despher%syst2%ses_coord_car = coor_car2_de(point_complet_despher%c_car_glob,repere_global,repere2)
 point_complet_despher%syst2%ses_coord_sph = coor_sph_de(point_complet_despher%syst2%ses_coord_car)

 point_complet_despher%syst3%un_repere = repere3
 point_complet_despher%syst3%ses_coord_car = coor_car2_de(point_complet_despher%c_car_glob,repere_global,repere3)
 point_complet_despher%syst3%ses_coord_sph = coor_sph_de(point_complet_despher%syst3%ses_coord_car)
 
END FUNCTION point_complet_despher

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FUNCTION repere_spherique(les_coord_sph,le_repere)
 IMPLICIT NONE
 TYPE(repere) :: repere_spherique
 TYPE(repere),intent(in) :: le_repere
 TYPE(coord_spher),intent(in)  :: les_coord_sph
 
 repere_spherique%O = le_repere%O
 repere_spherique%c = coor_car_de(les_coord_sph)/les_coord_sph%r
 repere_spherique%b = vect3(-sin(les_coord_sph%phi),cos(les_coord_sph%phi),0.D0)
 repere_spherique%a = repere_spherique%b.cross.repere_spherique%c
! PRINT *,'repere_spherique dans mod=',repere_spherique
END FUNCTION repere_spherique
 
END MODULE type_point

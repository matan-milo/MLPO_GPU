SUBROUTINE prep_integrand(vari,point_surface,integrand_prep_J)  !,integrand_prep_M)
!2 composantes transverses pour champ rayonne dans le repere d'observation

USE integr_Abram
USE config_obs
USE source      !calls to source_... and Nf shared variable
USE mvect3

IMPLICIT NONE

REAL(wp),dimension(n,n_wi),intent(in) :: vari
TYPE(point), dimension(n_wi), intent(out) :: point_surface
COMPLEX(wp), dimension(3,n_wi), intent(out)  :: integrand_prep_J   !,integrand_prep_M

TYPE(point) :: point_surface_iwi
integer :: i_wi
TYPE(vect3) :: norm_sort,u_incid,E_incid,H_incid,H_trans     !,E_trans
TYPE(vect3) :: coord_integr
REAL(wp) :: omega
COMPLEX(wp) :: amp_commune
COMPLEX(wp), DIMENSION(3) :: cour_eq_J   !,cour_eq_M
REAL(wp),dimension(n) :: var 
REAL(wp),DIMENSION(3,3) :: matrice

do i_wi=1,n_wi
    var=vari(:,i_wi)
	!print*,' in aaaa var=',var
    CALL parabole(coord_integr,norm_sort,omega,var,n)
    point_surface_iwi = point_complet_decart(repere_surface,coord_integr,repere_source,repere_obs2)
    point_surface(i_wi) = point_surface_iwi

SELECT CASE (feed_case)
  CASE(1)
    CALL source_cornet(H_incid,E_incid,u_incid,amp_commune,point_surface_iwi)
  CASE(2)
    CALL source_gauss(polar_case,H_incid,E_incid,u_incid,amp_commune,point_surface_iwi)
  CASE(3)
    CALL source_Huygens(polar_case,H_incid,E_incid,u_incid,amp_commune,point_surface_iwi)
END SELECT
    !E_incid, H_incid vecteurs reels des compos transverses dans repere source du champ rayonne par la source;u_incid dans le meme repere 

    matrice=M12_source_surface
    H_trans=matrice.prod.H_incid
    !E_trans, H_trans vecteurs reels du champ transforme dans base parabole

    cour_eq_J = array(norm_sort.cross.H_trans) 
    cour_eq_J = amp_commune*cour_eq_J 
    integrand_prep_J(:,i_wi) = jk*eta0*cour_eq_J*omega
    !terme d'integration omega lie a changmt de coords

end do

RETURN
END SUBROUTINE prep_integrand




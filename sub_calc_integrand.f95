SUBROUTINE calc_integrand(integrand_prep_J_iwi,rprime_iwi,integrand_th,integrand_ph,i_phiC,i_theC,matrice)
!SUBROUTINE calc_integrand(integrand_prep_J_iwi,integrand_prep_M_iwi,rprime_iwi,integrand_th,integrand_ph,i_phiC,i_theC)
!2 composantes transverses pour champ rayonne dans le repere d'observation

USE config_obs
!USE source
USE type_point

IMPLICIT NONE
COMPLEX(wp),DIMENSION(3),intent(in) :: integrand_prep_J_iwi   !,integrand_prep_M_iwi
!TYPE(point),intent(in) :: point_surface_iwi
integer, intent(in)  :: i_theC,i_phiC
REAL(wp),DIMENSION(3,3), intent(in) :: matrice
COMPLEX(wp),intent(out) :: integrand_th,integrand_ph
TYPE(vect3),intent(in) :: rprime_iwi
COMPLEX(wp) :: deph_transl
REAL(wp) :: scalC
COMPLEX(wp),DIMENSION(3) :: integrand_J   !,integrand_M

!INTRINSIC COS,SIN,CMPLX

!!matrice=M12(repere_surface,repere_sph_obs_NL(i_phiC,i_theC))
integrand_J = matrice.fprod.integrand_prep_J_iwi
!integrand_M = MATMUL(matrice,integrand_prep_M_iwi)

scalC=k0*(C_grid_rhat(i_phiC,i_theC).scal.rprime_iwi)
!rprime_iwi in obs coordinate system centered at O2
deph_transl = CMPLX(COS(scalC),SIN(scalC),wp)

!integrand_th = -(integrand_M(2)+integrand_J(1))*deph_transl
!integrand_ph = (integrand_M(1)-integrand_J(2))*deph_transl
integrand_th =integrand_J(1)*deph_transl
integrand_ph = integrand_J(2)*deph_transl

RETURN
END SUBROUTINE calc_integrand





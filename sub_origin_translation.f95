SUBROUTINE translate_origin(transl_vect,PLpp,PLtt,grid_rhat,Field)

USE config_obs

IMPLICIT NONE

INTEGER, intent(in) :: PLpp,PLtt
TYPE(vect3), dimension(PLpp,PLtt), intent(in) :: grid_rhat
TYPE(vect3), intent(in) :: transl_vect
complex(wp), dimension(3,PLpp,PLtt), intent(inout) :: Field

integer :: ii,i
COMPLEX(wp), dimension(3) :: FF
TYPE(vect3) :: rhat
complex(wp) :: Expjk
real(wp) :: scalF

  do 21 ii=1,PLpp   ! phi pattern length
  do 22 i=1,PLtt   ! theta pattern length
      FF=Field(:,ii,i)
      !field expressed in repere_obs
      rhat=grid_rhat(ii,i)
      scalF=k0*(rhat.scal.transl_vect)
      Expjk=CMPLX(COS(scalF),-SIN(scalF),wp)
      Field(:,ii,i)=FF*Expjk
  22 continue
  21 continue

RETURN

END SUBROUTINE translate_origin

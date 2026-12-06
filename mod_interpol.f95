MODULE interpol
!declares interpol related parameters and computes coeffs for cubic interpol
!can be complemented for other interpol types

USE data_interpol

IMPLICIT NONE


real(wp), dimension(-P+1:P) :: CC 

INTERFACE coeffs_cubic
 MODULE PROCEDURE coeffs_cubic
END INTERFACE

INTERFACE coeffs_cubic_equal_subdiv
 MODULE PROCEDURE coeffs_cubic_equal_subdiv
END INTERFACE

CONTAINS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE coeffs_cubic
IMPLICIT NONE
!real(wp), dimension(-P+1:P), intent(out) :: CC

!       if ((P1+1).eq.2) then
       CC(-1)=-1.d0/16                  ! Cubic Interpolation coefficients
       CC(0)=9.d0/16
       CC(1)=9.d0/16
       CC(2)=-1.d0/16
!       else
!       if ((P1+1).eq.1) then
!	    CC(0)=0.5d0
!	    CC(1)=0.5d0
!        else
!         print*,'Check P'
!        endif
!      endif
END SUBROUTINE coeffs_cubic

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE coeffs_cubic_equal_subdiv(N_subdiv,CC_equal) 

IMPLICIT NONE

integer, intent(in) :: N_subdiv
real(wp), dimension(2:N_subdiv,-P+1:P) :: CC_equal      
integer :: it
real(wp) :: pp            !cf Abram p.879

   do it=2,N_subdiv
      pp=REAL((it-1),wp)/N_subdiv
      CC_equal(it,-1)=-pp*(pp-1)*(pp-2)/6
      CC_equal(it,0)=(pp**2-1)*(pp-2)/2
      CC_equal(it,1)=-pp*(pp+1)*(pp-2)/2
      CC_equal(it,2)=pp*(pp**2-1)/6
   end do

END SUBROUTINE coeffs_cubic_equal_subdiv

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

END MODULE interpol

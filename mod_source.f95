MODULE source

!modules containing the def_... subroutines, called as pre-processing jobs for future source field calculation; also computing R1
USE horn
USE gauss
USE Huygens

IMPLICIT NONE
INTEGER :: feed_case, polar_case

INTERFACE  def_feed
 MODULE PROCEDURE def_feed
END INTERFACE

CONTAINS

!*****************************************************
SUBROUTINE def_feed
!performs the source choice
!initial computation of specific source characteristics (through subroutine calls)
!and of the Normalization factor Nf (through subroutine calls)
!local variables used only in each source module

IMPLICIT NONE
NAMELIST/OPTIONS/feed_case, polar_case

!feed_case: case1: horn; case 2: Gaussian feed; case 3: Huygens source
!polar_case: case1: x; case2: y
READ (12,NML=OPTIONS)

SELECT CASE (feed_case)
  CASE(1)  !horn
     print *,'feed=horn'
     CALL def_cornet
  CASE(2)  !gaussian feed
     print *,'gaussian feed'
     CALL def_gauss
  CASE(3)  !Huygens source
     print *,'feed=Huygens source'
     R1=lambda0
END SELECT

RETURN
END SUBROUTINE def_feed

END MODULE source

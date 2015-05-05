MODULE constantes

IMPLICIT NONE

INTEGER, PARAMETER :: wp=KIND(1.0D0)
REAL(wp) , PARAMETER :: pi=3.14159265358979D0
REAL(wp) , PARAMETER :: e=2.718281828459045235360287
REAL(wp) , PARAMETER :: c=3.D8
REAL(wp) , PARAMETER :: eta0 = 120D0*pi
REAL(wp) , PARAMETER :: n0 = 1.0D0
COMPLEX(wp) , PARAMETER :: j=(0.D0,1.D0)

INTRINSIC KIND

INTERFACE conv_en_rad
 MODULE PROCEDURE rad
END INTERFACE

INTERFACE conv_en_deg
 MODULE PROCEDURE deg
END INTERFACE

CONTAINS

FUNCTION rad(angle_deg)
 IMPLICIT NONE
 REAL(wp), intent(in) :: angle_deg
 REAL(wp) :: rad
 rad = pi*angle_deg/180.D0
END FUNCTION rad

FUNCTION deg(angle_rad)
 IMPLICIT NONE
 REAL(wp),intent(in) :: angle_rad
 REAL(wp) :: deg
 deg = 180.D0*angle_rad/pi
END FUNCTION deg

END MODULE constantes


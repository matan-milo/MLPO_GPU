MODULE frequence

USE constantes

IMPLICIT NONE
NAMELIST/FREQ/fq0, scale_f

REAL(wp) :: fq0,scale_f
REAL(wp) :: lambda0,lambda_sc1
REAL(wp) :: k0
COMPLEX(wp) :: jk

INTERFACE read_frequence
 MODULE PROCEDURE read_frequence
END INTERFACE

CONTAINS

SUBROUTINE read_frequence
  READ (12,NML=FREQ)       !fq0=30D9  scale_f=1.D0
  lambda_sc1=c/fq0
  lambda0=lambda_sc1/scale_f
  k0=2*pi*(fq0*scale_f)/c
  jk=j*k0                  !2*pi*(fq0*scale_f)/c
END SUBROUTINE read_frequence

END MODULE frequence

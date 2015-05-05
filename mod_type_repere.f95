MODULE type_repere

USE mvect3

IMPLICIT NONE

TYPE repere
  SEQUENCE
  TYPE(vect3) :: O,a,b,c
END TYPE repere

TYPE(repere), PARAMETER :: repere_global = &
   repere(vect3(0.D0,0.D0,0.D0),vect3(1.D0,0.D0,0.D0),vect3(0.D0,1.D0,0.D0),vect3(0.D0,0.D0,1.D0))

INTERFACE base_associee
 MODULE PROCEDURE base_de
END INTERFACE

INTERFACE M12_ch_base
 MODULE PROCEDURE M12
END INTERFACE

INTERFACE  OPERATOR (.fprod.)
 MODULE PROCEDURE mat_field_prod
END INTERFACE

CONTAINS

FUNCTION base_de(le_repere)
 IMPLICIT NONE
 REAL(wp), DIMENSION(3,3) :: base_de
 TYPE(repere) :: le_repere
 base_de(:,1) = (/le_repere%a%xx,le_repere%a%yy,le_repere%a%zz/)
 base_de(:,2) = (/le_repere%b%xx,le_repere%b%yy,le_repere%b%zz/)
 base_de(:,3) = (/le_repere%c%xx,le_repere%c%yy,le_repere%c%zz/)
END FUNCTION base_de
 
FUNCTION M12(repere1,repere2)
 IMPLICIT NONE
 REAL(wp), DIMENSION(3,3) :: M12
 TYPE(repere), intent(in) :: repere1,repere2
 REAL(wp), DIMENSION(3,3) :: base1,base2,base2t
 base1=base_de(repere1)
 base2=base_de(repere2)
 base2t=TRANSPOSE(base2)
 M12(1,1)= base2t(1,1)*base1(1,1) + base2t(1,2)*base1(2,1)  + base2t(1,3)*base1(3,1)  
 M12(2,1)= base2t(2,1)*base1(1,1) + base2t(2,2)*base1(2,1)  + base2t(2,3)*base1(3,1) 
 M12(3,1)= base2t(3,1)*base1(1,1) + base2t(3,2)*base1(2,1)  + base2t(3,3)*base1(3,1)  
 M12(1,2)= base2t(1,1)*base1(1,2) + base2t(1,2)*base1(2,2)  + base2t(1,3)*base1(3,2)  
 M12(2,2)= base2t(2,1)*base1(1,2) + base2t(2,2)*base1(2,2)  + base2t(2,3)*base1(3,2) 
 M12(3,2)= base2t(3,1)*base1(1,2) + base2t(3,2)*base1(2,2)  + base2t(3,3)*base1(3,2) 
 M12(1,3)= base2t(1,1)*base1(1,3) + base2t(1,2)*base1(2,3)  + base2t(1,3)*base1(3,3)  
 M12(2,3)= base2t(2,1)*base1(1,3) + base2t(2,2)*base1(2,3)  + base2t(2,3)*base1(3,3) 
 M12(3,3)= base2t(3,1)*base1(1,3) + base2t(3,2)*base1(2,3)  + base2t(3,3)*base1(3,3) 
END FUNCTION M12

FUNCTION mat_field_prod(A,c)
 IMPLICIT NONE
 REAL(wp), DIMENSION(3,3), intent(in) :: A
 COMPLEX(wp), DIMENSION(3), intent(in) :: c
 COMPLEX(wp), DIMENSION(3) :: mat_field_prod
 mat_field_prod(1)= A(1,1)*c(1)  + A(1,2)*c(2) + A(1,3)*c(3) 
 mat_field_prod(2)= A(2,1)*c(1) + A(2,2)*c(2) + A(2,3)*c(3)
 mat_field_prod(3)= A(3,1)*c(1) + A(3,2)*c(2) + A(3,3)*c(3)
END FUNCTION mat_field_prod

END MODULE

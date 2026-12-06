MODULE mvect3

USE constantes  ! for KIND(wp)

IMPLICIT NONE

TYPE vect3
 SEQUENCE
 REAL(wp) :: xx,yy,zz
END TYPE vect3

INTERFACE OPERATOR (.EQ.)
 MODULE PROCEDURE egale
END INTERFACE

INTERFACE array
 MODULE PROCEDURE array_de
END INTERFACE 

INTERFACE vecteur
 MODULE PROCEDURE vec_de
END INTERFACE 

INTERFACE normv
 MODULE PROCEDURE absv
END INTERFACE 

INTERFACE OPERATOR (-)
 MODULE PROCEDURE subv
 MODULE PROCEDURE negv
END INTERFACE

INTERFACE OPERATOR (+)
 MODULE PROCEDURE somv
END INTERFACE

INTERFACE OPERATOR (*)
 MODULE PROCEDURE mulv1
 MODULE PROCEDURE mulv2
END INTERFACE

INTERFACE OPERATOR (.cross.)
 MODULE PROCEDURE prodv
END INTERFACE

INTERFACE OPERATOR (/)
 MODULE PROCEDURE divv
END INTERFACE

INTERFACE OPERATOR (.scal.)
 MODULE PROCEDURE prods
END INTERFACE

INTERFACE OPERATOR (.prod.)
 MODULE PROCEDURE prodmat
END INTERFACE

CONTAINS

function egale(u,v)
 IMPLICIT NONE
 LOGICAL :: egale 
 type(vect3), intent(in) :: u,v
 egale=(u%xx.EQ.v%xx).AND.(u%yy.EQ.v%yy).AND.(u%zz.EQ.v%zz)
end function egale

function array_de(u)
 IMPLICIT NONE
 TYPE(vect3), intent(in) :: u 
 REAL(wp),DIMENSION(3) :: array_de
 array_de = (/u%xx,u%yy,u%zz/) 
end function array_de

function vec_de(u)
 IMPLICIT NONE
 TYPE(vect3) :: vec_de
 REAL(wp),DIMENSION(3),intent(in) :: u
 vec_de = vect3(u(1),u(2),u(3)) 
end function vec_de

function absv(u)
 IMPLICIT NONE
 real(wp) :: absv
 TYPE(vect3), intent(in) :: u
 absv=sqrt(u%xx**2+u%yy**2+u%zz**2)
end function absv

function subv(u,v)
 IMPLICIT NONE
 type(vect3) :: subv
 type(vect3), intent(in) ::u,v
 subv=vect3(u%xx-v%xx, u%yy-v%yy, u%zz-v%zz)
end function subv

function negv(u)
 IMPLICIT NONE
 type(vect3) :: negv
 type(vect3), intent(in) ::u
 negv=vect3(-u%xx, -u%yy, -u%zz)
end function negv

function somv(u,v)
 IMPLICIT NONE
 type(vect3) :: somv
 type(vect3), intent(in) ::u,v
 somv=vect3(u%xx+v%xx, u%yy+v%yy, u%zz+v%zz)
end function somv

function mulv1(u,a)
 implicit none
 type(vect3) ::mulv1
 type(vect3), intent(in) ::u
 real(wp), intent(in) :: a
 mulv1=vect3(u%xx * a, u%yy * a, u%zz * a) 
end function mulv1

function mulv2(a,u)
 implicit none
 type(vect3) ::mulv2
 type(vect3), intent(in) ::u
 real(wp), intent(in) :: a
 mulv2=vect3(u%xx * a, u%yy * a, u%zz * a) 
end function mulv2

function prodv(u,v)
 implicit none
 type(vect3) :: prodv
 type(vect3), intent(in) ::u,v
 prodv%xx=u%yy * v%zz - u%zz * v%yy
 prodv%yy=u%zz * v%xx - u%xx * v%zz
 prodv%zz=u%xx * v%yy - u%yy * v%xx
end function prodv

function divv(u,a)
 implicit none
 type(vect3) ::divv
 type(vect3), intent(in) ::u
 real(wp), intent(in) :: a
 divv=vect3(u%xx / a, u%yy / a, u%zz / a) 
end function divv

function prods(u,v)
 implicit none
 real(wp) :: prods
 type(vect3) ,intent(in) ::u,v
 prods=u%xx * v%xx + u%yy * v%yy + u%zz * v%zz
end function prods

function prodmat(A,v)
 implicit none
 type(vect3) :: prodmat
 real(wp), dimension(3,3), intent(in) :: A
 type(vect3), intent(in) ::v
 prodmat%xx= A(1,1)* v%xx + A(1,2)* v%yy + A(1,3)* v%zz 
 prodmat%yy= A(2,1)* v%xx + A(2,2)* v%yy + A(2,3)* v%zz
 prodmat%zz= A(3,1)* v%xx + A(3,2)* v%yy + A(3,3)* v%zz
end function prodmat

END MODULE

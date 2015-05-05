SUBROUTINE single_interp_equal(Field_C,PL1_C,PL2_C,Nsubdiv_1,Nsubdiv_2,PL1_F,PL2_F,Field_F)
!general interpolation tool for 2-level interp on a grid, with equal subdivision
!along variables 1 and 2, each with its N_subdiv

USE interpol

IMPLICIT NONE
complex(wp), dimension(3,PL2_C,PL1_C), intent(in) :: Field_C 
integer, intent(in) :: PL1_C,PL2_C,Nsubdiv_1,Nsubdiv_2,PL1_F,PL2_F
real(wp), dimension(2:Nsubdiv_1,-P+1:P) :: CC_equal_1
real(wp), dimension(2:Nsubdiv_2,-P+1:P) :: CC_equal_2
complex(wp), dimension(3,PL2_F,PL1_F), intent(out) :: Field_F
complex(wp), dimension(3,PL2_C,PL1_F) :: Field_I
integer :: ii,i,i1,i2,it,mP


  CALL coeffs_cubic_equal_subdiv(Nsubdiv_1,CC_equal_1)
  CALL coeffs_cubic_equal_subdiv(Nsubdiv_2,CC_equal_2)
  !in mod_interpol; interpol coeffs for  2-level interp declared in mod. data_interpol


Field_F(:,:,:)=(0._wp,0._wp)
print *,'Nsubdiv_1=',Nsubdiv_1,'Nsubdiv_2=',Nsubdiv_2
print *,'PL1_C,PL2_C,PL1_F,PL2_F=',PL1_C,PL2_C,PL1_F,PL2_F
print *,'SIZE(CC_equal_1,1)=',SIZE(CC_equal_1,1),'SIZE(CC_equal_1,2)=',SIZE(CC_equal_1,2)
print *,'SIZE(Field_F,1)=',SIZE(Field_F,1),'SIZE(Field_F,2)=',SIZE(Field_F,2),'SIZE(Field_F,3)=',SIZE(Field_F,3)


! interpolation along var.1 for C-grid values of var.2
	  do 24 ii=1,PL2_C         !along var2, C_grid indices
          !for extra first points
             i=P1+1 
             do 25 it=Nsubdiv_1-1,Nsubdiv_1
               i2=P1+1+(i-P-P1)*Nsubdiv_1+it  ! first indices for var1 in fine grid, out of final domain 
!print *,'i2=',i2
               Field_I(:,ii,i2)=(0._wp,0._wp)
               do 27 mP=-P1,P                 ! interpolation along var1
                 Field_I(:,ii,i2)=Field_I(:,ii,i2)+CC_equal_1(it,mP)*Field_C(:,ii,i+mP)
               27 continue
             25 continue
!print *,'end loop 25'

             do 28 i=P+P1,PL1_C-P-1     ! along var1, C-grid indices for interior points, without the last one at the frontier
              i2=P+(i-P-P1)*Nsubdiv_1+1           ! Corresponding index for var1 coarse grid values in fine grid
!print *,'i2 in 28loop =',i2
              Field_I(:,ii,i2)=Field_C(:,ii,i)          ! Field_I: coarse in var2, fine in var1
               do 29 it=2,Nsubdiv_1
                i2=P+(i-P-P1)*Nsubdiv_1+it        ! indices for var1 in fine grid (non common with C grid), for interior points
!print *,'i2 in 29loop =',i2,'it=',it
                Field_I(:,ii,i2)=(0._wp,0._wp)                  ! Initialize
                 do 30 mP=-P1,P  
                   Field_I(:,ii,i2)=Field_I(:,ii,i2)+CC_equal_1(it,mP)*Field_C(:,ii,i+mP)
                 30 continue
              29 continue
             28    continue

             i=PL1_C-P
             !last interior point, at the frontier
               i2=P+(i-P-P1)*Nsubdiv_1+1
!print *,'i2=',i2
               Field_I(:,ii,i2)=Field_C(:,ii,i)
             !last extra points in fine grid, outside final domain
               do 31 it=P,P+1
                i2=P+(i-P-P1)*Nsubdiv_1+it 
!print *,'i2=',i2 
                Field_I(:,ii,i2)=(0._wp,0._wp)                  ! Initialize
                 do 32 mP=-P1,P  
                   Field_I(:,ii,i2)=Field_I(:,ii,i2)+CC_equal_1(it,mP)*Field_C(:,ii,i+mP)
                 32 continue
               31 continue
           24   continue  

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! interpolation along var2, for all fine grid values of var1
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       do 44 i2=1,PL1_F                 !all indices for var1 in fine grid
         !first extra points along var2
           ii=P1+1                      !reference point for interp, index in C-grid (and I-grid)
           do 45 it=Nsubdiv_2-1,Nsubdiv_2
               i1=P1+1+(ii-P-P1)*Nsubdiv_2+it  ! first indices for var1 in fine grid, out of final domain 
!print *,'i1=',i1
               Field_F(:,i1,i2)=(0._wp,0._wp)
               do 47 mP=-P1,P                 ! interpolation along var1
                 Field_F(:,i1,i2)=Field_F(:,i1,i2)+CC_equal_2(it,mP)*Field_I(:,ii+mP,i2)
               47 continue
             45 continue

           !interior points (except the last one at the frontier)
             do 48 ii=P+P1,PL2_C-P-1     ! along var1, C-grid indices for interior points, without the last one at the frontier

           !common points between I-grid and F-grid
              i1=P+(ii-P-P1)*Nsubdiv_2+1           ! Corresponding index in fine grid for var2 coarse grid values
!print *,'i1 in 48loop =',i1
              Field_F(:,i1,i2)=Field_I(:,ii,i2)          ! Field_I: coarse in var2, fine in var1

           !interior points in fine grid along var2 (except points common with I-grid)
               do 49 it=2,Nsubdiv_2
                i1=P+(ii-P-P1)*Nsubdiv_2+it        ! indices for var1 in fine grid (non common with C grid), for interior points
!print *,'i1 in 49loop =',i1,'it=',it
                Field_F(:,i1,i2)=(0._wp,0._wp)                  ! Initialize
                 do 50 mP=-P1,P  
                   Field_F(:,i1,i2)=Field_F(:,i1,i2)+CC_equal_2(it,mP)*Field_I(:,ii+mP,i2)
                 50 continue
              49 continue
             48    continue

           !last points
              ii=PL2_C-P     ! index of frontier (between interior and exterior) point along var2 in coarse grid

           !common point between I-grid and F-grid (frontier point)
              i1=P+(ii-P-P1)*Nsubdiv_2+1           ! Corresponding index in fine grid along var2 
!print *,'i1=',i1
              Field_F(:,i1,i2)=Field_I(:,ii,i2)          ! Field_I: coarse in var2, fine in var1

           !last exterior points in fine grid
               do 51 it=P,P+1
                 i1=P+(ii-P-P1)*Nsubdiv_2+it        ! indices for var1 in fine grid (non common with C grid)
!print *,'i1=',i1
                Field_F(:,i1,i2)=(0._wp,0._wp)                  ! Initialize
                 do 52 mP=-P1,P  
                   Field_F(:,i1,i2)=Field_F(:,i1,i2)+CC_equal_2(it,mP)*Field_I(:,ii+mP,i2)
                 52 continue
               51 continue
           44   continue  

RETURN

END SUBROUTINE single_interp_equal

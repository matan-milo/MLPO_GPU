PROGRAM FASTREFL
! for one refl, with PTD

USE integr_Abram 
USE source
USE config_obs       
USE UnitTestUtilsDecl

IMPLICIT NONE

INTRINSIC CPU_TIME

integer :: ip,ii,i,L,icol
integer :: jjj1,jjj2

complex(wp), dimension(:,:,:),allocatable :: E_F_parab,E_F_sprim_direct,E_F_final
TYPE(vect3) :: transl_vect

real(wp) :: th,ph,dth,dph
!real(wp),dimension(:),allocatable :: phi          !angles for final  pattern
!real(wp),dimension(:),allocatable :: the          !angles for final  pattern

complex(wp),dimension(3) :: Esph_F 
COMPLEX(wp) :: Ecopo,EXpo 
REAL(wp) :: Ecopo_ph       

TYPE(coord_spher) :: point_F_sph
type(repere) :: repere_sph_F
REAL(wp),DIMENSION(3,3) :: matrice
real(wp) :: Enorm_max,Enorm_maxi

real(WP) :: T0,T1,T2,T3,T4,T5
real(WP) :: tot_cptime,cptime_integr,cptime_interpo,cptime_intro,cptime_ecriture,cptime_final

integer i_phiC,i_theC,kk,io

integer :: pos
character(len=128) :: val

CALL CPU_TIME(T0)

call begin_prof_range(11)

CALL read_cmd_line
if( is_cmd_arg_present('--save_inputs')) print *, "running in input save mode"
if( is_cmd_arg_present('--save_outputs')) print *, "running in output save mode"
if( is_cmd_arg_present('--ref_comp')) print *, "running in compare save mode"
!STOP

OPEN(12,file='input_data',status='UNKNOWN')
  CALL read_frequence              !reads frequency, scale_f, and computes related values
  CALL def_param_geom_unreflparab  !in mod_ant_refl.f95; reads antenna geom parameters
  CALL def_feed                    !in mod_source; reads source type and parameters;computes R1
  CALL def_repere_source           !in mod_ant_refl.f95
  CALL def_config_patches          !reads CL for NL; builds the multilevel patches, computes their parameters
  CALL def_config_obs              !reads the obs domain limits and the Os factors
  CALL def_config_obs_ML           !computes pattern lengths at all levels for ML patch decomp from def_config_patches
  CALL grid_length_source
  CALL grid_length_final           !in mod_config_obs; computes CS for antenna system and final no of points in obs grid
  CALL grid_obs_Cparab             !alloc and computes the coarse grid directions and associated spherical coord systems;alloc Ucar
  CALL def_integr
  CALL config_integr_double_Gauss  !reads and computes weights and 2D abscissa for integration on surface
  CALL config_integr_simple_Gauss  !reads and computes weights and 1D abscissa for integration along edge
CLOSE(12)
  CALL coeffs_cubic                !in mod_interpol; interpol coeffs for multilevel interp

PRINT *, 'NL=',NL ,'  ipmax=',ipmax 
PRINT *, 'Ang=',Ang_deg,'Os_tt=',Os_tt,'Ntt=',Ntt,'N2the=',N2the
PRINT *, 'Ang_phi=',Ang_phi_deg,'Os_pp=',Os_pp,'Npp=',Npp,'N2phi=',N2phi
PRINT *, 'final: N3the=',N3the,'N3phi=',N3phi
print *, 'final: PL3p = ', PL3p, 'PL2p = ', PL2p, 'PL3t = ', PL3t, 'PL2t = ', PL2t
PRINT *, 'N1Cphi=',N1Cphi,'N1Cthe=',N1Cthe,'PL1Cp=',PL1Cp,'PL1Ct=',PL1Ct
print *, 'ipb(NL)=',ipb(NL),'ipe(NL)=',ipe(NL),'NL number of patches=',ipe(NL)-ipb(NL)+1
PRINT *, 'GAUSSIAN QUADRATURE: n1=',n1,'n2=',n2,'n_e=',n_e,'(var1=rho,var2=psi,e=edge)'

CALL CPU_TIME(T1)
cptime_intro=T1-T0
PRINT *,'cptime_intro=',cptime_intro,'sec'

call end_prof_range(11)
call begin_prof_range(12)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!Reflector radiated field computation!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!field computation and storage for level NL (coarse grid)

      L=NL

	jjj1=0
	jjj2=0
	jjj1=jjj1+1
       CALL integr_sur_un_patch(ip)

       call end_prof_range(12)
       call begin_prof_range(13)

       do 10 ip=ipb(NL),ipe(NL)
        if (rmax(ip)== rhomaxs) then
!PRINT *,'PTD contribution for ip=',ip
         CALL integr_along_a_patch_edge(ip)
        end if
      10 continue 
       !do ip=ipb(NL),ipe(NL)
       ! io=(ip-ipb(NL))*PL(NL)
       !  do  i_phiC=1,PLp(NL)   !-1  for phi=2*pi ! phi pattern length (coarse grid)
       !   do  i_theC=1,PLt(NL)              ! theta pattern length (coarse grid)
       !    do kk=1,3
       !       write(33,*) Ucar(kk,1,io+(i_phiC-1)*PLt(NL)+i_theC)
       !    enddo
       !    enddo
       !    enddo
       !    enddo
100	format(4(1x,i6),2(1x,e22.16))

!	print*,'jjj1,2=',jjj1,jjj2
 	!stop
      DEALLOCATE(rmin,rmax,pmin,pmax)
!	stop
      
      call end_prof_range(13)
      call begin_prof_range(14)

CALL CPU_TIME(T2)
cptime_integr=T2-T1
PRINT *,'cptime_integr=',cptime_integr,'sec'

PRINT *, 'iterative interpolation for refl,PLp(0),PLt(0)=',PLp(0),PLt(0)
ALLOCATE(E_F_parab(3,PLp(0),PLt(0)))
CALL iterative_interp(icol)
print*,' after iterative...'

   do 11 ii=1,PLp(0) 
   do 12 i=1,PLt(0)
      E_F_parab(:,ii,i)=Ucar(:,icol,(ii-1)*PLt(0)+i)
   12 continue
   11 continue
DEALLOCATE(Ucar)

PRINT *,'end of interpolation for reflector pattern'
!print *,'E_F_parab(:,1+NP,1+NP)=',E_F_parab(:,1+NP,1+NP)
call end_prof_range(14)

call begin_prof_range(15)

CALL CPU_TIME(T3)
cptime_interpo=T3-T2
PRINT *,'cptime_interpo=',cptime_interpo,'sec'
PRINT *,'cptime_calcul_reflector=',T3-T1,'sec'

ALLOCATE(E_F_final(3,PL3p,PL3t))
ALLOCATE(grid3_rhat(PL3p,PL3t))

call begin_prof_range(151)

CALL grid_obs(PL3p,PL3t,grid3_rhat)
!print *,'SHAPE(grid3_rhat) in main2=',SHAPE(grid3_rhat)

call end_prof_range(151)

call begin_prof_range(152)

IF ((PL3p>PL2p).or.(PL3t>PL2t)) THEN
 print *,'(PL3p>PL2p).or.(PL3t>PL2t)'
 CALL single_interp_equal(E_F_parab,PL2t,PL2p,Nsubdiv23_theta,Nsubdiv23_phi,PL3t,PL3p,E_F_final)
ELSE
 print *,'PL3P,PL2p=',PL3P,PL2p,'PL3t,PL2t=',PL3t,PL2t
! PL3p=PL2p
! PL3t=PL2t
! PRINT *,'E_F_final=E_F_parab'
 E_F_final=E_F_parab
END IF
 DEALLOCATE(E_F_parab)
! PRINT *,'DEALLOCATE(E_F_parab)'

call end_prof_range(152)

call begin_prof_range(153)

IF (O3.EQ.O2) THEN
 print *,'no translation:O3=O2'
ELSE
 print *,'translate origin from O2 to O3'
 transl_vect=O3-O2
 CALL translate_origin(transl_vect,PL3p,PL3t,grid3_rhat,E_F_final)
END IF

call end_prof_range(153)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!    Source field computation      !!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
call begin_prof_range(154)

print *,'Source field computation'
!includes origin translation to O3

if ((PL1Cp/=PLp(NL)).or.(PL1Ct/=PLt(NL))) then
  PRINT *,'extended primary source ', PL1Cp, '    ', PL1Ct
  DEALLOCATE(C_grid_rhat)
  ALLOCATE(C_grid_rhat(PL1Cp,PL1Ct))
  CALL grid_obs(PL1Cp,PL1Ct,C_grid_rhat)
end if

call end_prof_range(154)

call begin_prof_range(155)

ALLOCATE(E_F_sprim_direct(3,PL3p,PL3t))
CALL direct_sprim_Huygens(E_F_sprim_direct)
PRINT *,'extended primary source grid: ', PL1Cp, '    ', PL1Ct
!print *,'End of source field computation'

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!    Global field   !!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!E_F_final=(0._wp,0._wp)
E_F_final=E_F_final + E_F_sprim_direct
!E_F_final = E_F_sprim_direct
print *,'End of final field computation'
DEALLOCATE(E_F_sprim_direct)

call end_prof_range(155)

CALL CPU_TIME(T4)
cptime_final=T4-T3
PRINT *,'cptime_final and source=',cptime_final,'sec'
PRINT *,'cptime_calcul=',T4-T1,'sec'

call end_prof_range(15)

call begin_prof_range(16)

  !70 FORMAT(F12.8,' ',F12.8,' ',4(E21.12,' '),F10.5)
  70 FORMAT(F12.8,',',F12.8,',',4(E21.12,','),F10.5)
  
  Enorm_max=0._wp
  
  OPEN(11,file='ml2d_tot.txt',status='UNKNOWN')

    do ii = 1+NP,N3phi+NP,(N3phi-1)/2**NL
    do i = 1+NP,N3the+NP

     dth=Ang/(N3the-1)          ! theta increment at level NL
     dph=Ang_phi/(N3phi-1)      ! phi increment at level NL
     th=(i-1-NP)*dth
     ph=(ii-1-NP)*dph+Phi_offset
      point_F_sph= coord_spher(1._wp,th,ph)
      repere_sph_F = repere_spherique(point_F_sph,repere_obs)
      matrice=M12(repere_obs,repere_sph_F) 
      Esph_F(:)= matrice.fprod.E_F_final(:,ii,i)      !!!!!!!!!!!!!!!/(4*pi)/sqrt(2*eta0) wo PTD
      Ecopo=cos(ph)*Esph_F(1)- sin(ph)*Esph_F(2)         !xpolar pour source - verified in Ramo
      EXpo=sin(ph)*Esph_F(1)+ cos(ph)*Esph_F(2)         !xpolar pour source
!     Ecopo=sin(ph)*Esph_F(1)- cos(ph)*Esph_F(2)         !ypolar pour source
!     EXpo=cos(ph)*Esph_F(1)+ sin(ph)*Esph_F(2)         !ypolar pour source
      Enorm_max=MAX(Enorm_max,ABS(Ecopo))
      Enorm_maxi=20._wp*LOG10(Enorm_max)
      Ecopo_ph=ATAN2(AIMAG(Ecopo),REAL(Ecopo))

      WRITE(11,fmt=70) deg(ph),deg(th),REAL(Ecopo),AIMAG(Ecopo),REAL(EXpo),AIMAG(EXpo),Ecopo_ph  
         
    end do
    end do
       
CLOSE(11)

call end_prof_range(16)

PRINT *,'fin ecriture'

PRINT *,'Enorm_maxi=',Enorm_maxi

CALL CPU_TIME(T5)
cptime_ecriture=T5-T4
PRINT *,'cptime_ecriture=',cptime_ecriture,'sec'
tot_cptime=T5-T0
PRINT *,'tot_cptime=',tot_cptime,'sec'

PRINT *,'************************************************************'
PRINT *,'Total execution time',T4-T1,'seconds'
PRINT *,'************************************************************'
print *,'************************************************************'
        write(6,991) T1-T0
991     format('Init time :', f10.6 ,' seconds')
        write(6,992) T2-T1
992     format('Integration time :', f10.6 ,' seconds')
        write(6,993) T3-T2
993     format('Interpolation time :', f10.6 ,' seconds')
        write(6,994) T4-T3
994     format('Finilize time :', f10.6 ,' seconds')
        write(6,995) T5-T0
995     format('Total execution time', f10.6,' seconds')
print*,'************************************************************'


END PROGRAM FASTREFL

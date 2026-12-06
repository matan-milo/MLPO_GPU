MODULE config_obs

USE type_point
USE interpol       !for the number of extra points P,NP
USE config_patches !for the number of levels NL
USE UnitTestUtilsDecl

IMPLICIT NONE

integer :: Ntt,Npp
real(wp) :: Os_pp,Os_tt

real(wp) :: Ang, Ang_deg                    ! Maximum value of theta (Minimum value is zero)
real(wp) :: Ang_phi,  Ang_phi_deg           ! Phi values interval
real(wp) :: Phi_offset, Phi_offset_deg      ! Minimum value of Phi

!data for ML computation of refl radiation pattern
integer, dimension(:),allocatable :: PLt,PLp,PL    !pattern lengths as a function of level index

!type(repere),dimension(:,:),allocatable :: repere_sph_obs_NL !spherical coordinate systems associated to directions in coarse grid 
REAL(wp),DIMENSION(:,:,:,:),allocatable :: M12_surf_sph_obs,M12_sph_obs_obs

type(vect3),dimension(:,:),allocatable :: C_grid_rhat
!direction vectors in coarse grid; used in subr calc_integrand, integr_along_a_patch_edge, iterative_interp then in sub_sprim_direct
complex(wp), dimension(:,:,:),allocatable :: Ucar  !idem, for all patches at 2 successive levels
integer :: N2the,N2phi,PL2p,PL2t     ! Number of theta and phi points in the fine refl radiation pattern
!real(wp) :: dthe,dphi                    

!data for coarse grid pattern of the primary source
integer :: N1Cphi,N1Cthe,PL1Cp,PL1Ct
real(wp),dimension(:),allocatable :: theC_S,phiC_S
!data for final radiation pattern of the whole antenna system
integer :: N3phi,N3the,PL3p,PL3t

type(vect3),dimension(:,:),allocatable :: grid3_rhat
integer :: Nsubdiv23_phi,Nsubdiv23_theta

character(len=128), dimension(:), allocatable :: cmdArgs

! GPU device pointers - ultimately memory transfers must be minimized to absolute necessary, so pointers must be global:
integer ::    d_Ucar, d_uc, d_uc_temp, d_cen_pat_ccar_ip, d_C_grid_rhat, d_I_grid_rhat1, & 
                d_cen_pat_ccar_ip1, d_tempr, d_tempi, d_e_f_1r, &
                d_e_f_1i, d_e_f_1r_in, d_e_f_1i_in, d_grid_rhat, &
                d_field, d_M12, d_Field_C, d_Field_I, &
                d_Field_F, d_CC_equal_1, d_CC_equal_2, &
                d_rmax, &
                d_point_edge_flat, &
                d_M12_obs_local_flat, &
                d_M12_local_obs_flat, &
                d_repere_local_flat, &
                d_sin_theta0e_flat, &
                d_cos_theta0e_flat, &
                d_sin_theta0e_sq_flat, &
                d_inv_sin_theta0e_flat, &
                d_cot_theta0e_flat, &
                d_cos_phi0e_flat, &
                d_sin_phi0esur2_flat, &
                d_abs_cos_phi0esur2_flat, &
                d_sign_pimphi0e_flat, &
                d_H_zi_flat, &
                d_E_zi_flat

! edge integration shallow loop flattening, for later use by GPU version of deep-loop, see sub_integr_edge_un_patch.f95:

TYPE(vect3),dimension(:, :), ALLOCATABLE :: point_edge_flat
REAL(wp), DIMENSION(:,:,:, :),allocatable :: M12_obs_local_flat, M12_local_obs_flat
TYPE(repere), dimension(:, :), ALLOCATABLE :: repere_local_flat
real(wp),dimension(:, :), ALLOCATABLE :: sin_theta0e_flat, cos_theta0e_flat, sin_theta0e_sq_flat, inv_sin_theta0e_flat, cot_theta0e_flat
real(wp),dimension(:, :), ALLOCATABLE :: cos_phi0e_flat, sin_phi0esur2_flat, abs_cos_phi0esur2_flat, sign_pimphi0e_flat
COMPLEX(wp),dimension(:, :), ALLOCATABLE :: H_zi_flat, E_zi_flat

LOGICAL :: single_interp_active

INTERFACE def_config_obs
 MODULE PROCEDURE def_config_obs
END INTERFACE 

INTERFACE def_config_obs_ML
 MODULE PROCEDURE def_config_obs_ML
END INTERFACE 

INTERFACE grid_obs_Cparab
 MODULE PROCEDURE grid_obs_Cparab
END INTERFACE 

INTERFACE grid_obs
 MODULE PROCEDURE grid_obs
END INTERFACE 

INTERFACE grid_length_source
 MODULE PROCEDURE grid_length_source
END INTERFACE 

INTERFACE grid_length_final
 MODULE PROCEDURE grid_length_final
END INTERFACE

INTERFACE grid_length
 MODULE PROCEDURE grid_length
END INTERFACE

!INTERFACE read_cmd_line
! MODULE PROCEDURE read_cmd_line
!END INTERFACE

!INTERFACE is_cmd_arg_present
!    MODULE PROCEDURE is_cmd_arg_present
!END INTERFACE

!INTERFACE get_cmd_arg_pos
!    MODULE PROCEDURE get_cmd_arg_pos
!END INTERFACE

!INTERFACE get_cmd_arg_val
!    MODULE PROCEDURE get_cmd_arg_val
!END INTERFACE

INTERFACE is_serialize_stage
    MODULE PROCEDURE is_serialize_stage
END INTERFACE

INTERFACE is_serialize_stage_name
    MODULE PROCEDURE is_serialize_stage_name
END INTERFACE

CONTAINS


function is_serialize_stage(curr_stage) result(rc)
!IMPLICIT NONE
    integer :: curr_stage
    integer :: rc, istat
    integer :: req_stage
    character(len=128) :: cmdVal

    rc = 0
    req_stage = -1

    req_stage = get_cmd_arg_val("--stage", cmdVal)

    read(cmdVal,*, iostat = istat)  req_stage
    if( istat.ne.0) then
        rc = 0
    end if

    if( req_stage.eq.curr_stage ) then
        print *, "requested stage is ", curr_stage
        rc = 1
    end if

    return

end function

function is_serialize_stage_name(curr_stage) result(rc)
!IMPLICIT NONE
    character curr_stage*(*)
    integer :: rc
    character(len=128) :: req_stage
    character(len=128) :: cmdVal

    rc = get_cmd_arg_val("--stage", cmdVal)
    print *, 'received command line value stage = ', cmdVal
    if(rc.eq.(-1)) then
        rc = 0
        return
    end if

    rc = 0
    print *, trim(cmdVal), " == ", curr_stage, "?"
    if( cmdVal.eq.curr_stage ) then
        print *, "requested stage is ", curr_stage
        rc = 1
    end if

    return

end function

!SUBROUTINE read_cmd_line
!IMPLICIT NONE    
!    integer :: i
!    character(128) :: literal
!
!    allocate(cmdArgs(iargc()))
!    do i=1, iargc()
!        call getArg(i, cmdArgs(i))
!        !print *, "read literal ", i, " : ", trim(cmdArgs(i))
!    end do   
!    
!END SUBROUTINE read_cmd_line
!
!logical FUNCTION is_cmd_arg_present(arg)
!    character arg*(*)
!    logical :: rc
!    integer :: idx
!
!    idx = get_cmd_arg_pos(arg)
!    rc = (idx .ne. (-1))
!
!    is_cmd_arg_present = rc
!END FUNCTION
!
!integer FUNCTION get_cmd_arg_pos(arg)
!IMPLICIT NONE    
!    character arg*(*)
!    integer :: i, rc
!
!    rc = -1
!    do i=1, iargc()
!        call getArg(i, cmdArgs(i))
!        !print *, "read literal ", i, " : ", trim(cmdArgs(i))
!        if(cmdArgs(i) .eq. arg) then
!            rc = i
!        endif
!    end do
!
!    get_cmd_arg_pos = rc
!END FUNCTION
!
!integer FUNCTION get_cmd_arg_val(arg, val)
!IMPLICIT NONE    
!    character arg*(*)
!    character val*(*)
!    integer :: rc
!
!    rc = get_cmd_arg_pos(arg)
!    !print *, "read literal ", rc, " : ", trim(cmdArgs(rc))
!    if(rc .ne. (-1)) then
!        val = cmdArgs(rc+1)
!    else 
!        val = ' '
!    end if
!
!    get_cmd_arg_val = rc
!END FUNCTION

!************************************************
SUBROUTINE def_config_obs

IMPLICIT NONE
NAMELIST/COARSE_GRID/Os_pp,Os_tt
NAMELIST/OBS_DOMAIN/Ang_deg, Ang_phi_deg, Phi_offset_deg

READ (12,NML=COARSE_GRID)
READ (12,NML=OBS_DOMAIN)
!Ang_deg=Ang_deg/scale_f
Ang=Ang_deg*pi/180.D0                 ! Maximum value of theta
Ang_phi=Ang_phi_deg*pi/180.D0         ! Phi values interval
Phi_offset=Phi_offset_deg*pi/180.D0   !Minimum value of Phi

M12_obs_surface = MATMUL(TRANSPOSE(base_de(repere_surface)),base_de(repere_obs))
M12_obs_global = base_de(repere_obs)

END SUBROUTINE def_config_obs

!************************************************
SUBROUTINE def_config_obs_ML

IMPLICIT NONE

integer :: L              ! Index of levels

CALL grid_length(Rcmean_sur_lamb,Npp,Ntt)
!Npp=MAX(INT(Ang_phi*Rcmean_sur_lamb*Os_pp)*2+1,5)   !Npp impair
!Ntt=MAX(INT(Ang*Rcmean_sur_lamb*Os_tt)*2+1,3)   !Ntt impair

N2the=Ntt*2**NL+1       
N2phi=Npp*2**NL+1
print *,'NL=',NL

ALLOCATE(PLt(0:NL))
ALLOCATE(PLp(0:NL))
ALLOCATE(PL(0:NL))
PLt(0)=N2the+2*NP                   ! NEW theta pattern length
PLp(0)=N2phi+2*NP                   ! NEW phi pattern length
PL(0)=PLt(0)*PLp(0)
PRINT *,'PLt(',0,')=',PLt(0),'PLp(',0,')=',PLp(0),'PL(',0,')=',PL(0) 
do 2 L=1,NL 
  PLt(L)=(PLt(L-1)-1-2*NP)/2+1+2*NP    ! NEW theta pattern length should be corrected for extra end-points
  PLp(L)=(PLp(L-1)-1-2*NP)/2+1+2*NP    ! NEW phi pattern length should be corrected for extra end-points
  PL(L)=PLt(L)*PLp(L)                  ! NEW pattern size
 PRINT *,'PLt(',L,')=',PLt(L),'PLp(',L,')=',PLp(L),'PL(',L,')=',PL(L)  
2 continue

PL2p=PLp(0)
PL2t=PLt(0)
PRINT *,'PL2p=', PL2p,'PL2t=',PL2t

print *,'fin def_config_obs_ML'
END SUBROUTINE def_config_obs_ML

!****************************************************************
SUBROUTINE grid_obs_Cparab
!!!!!useful data at observation points in coarse grid

IMPLICIT NONE

     integer i,ii
     real(wp) :: dth,th,dph,ph
     TYPE(coord_spher) :: point_C_sph
     TYPE(repere) :: repere_sph_obs_NL !spherical coordinate systems associated to directions in coarse grid 
     REAL(wp),DIMENSION(3,3) :: matrice

     ALLOCATE(M12_surf_sph_obs(PLp(NL),PLt(NL),3,3))
     ALLOCATE(M12_sph_obs_obs(PLp(NL),PLt(NL),3,3))
     ALLOCATE(C_grid_rhat(PLp(NL),PLt(NL))) 
     C_grid_rhat=vect3(0._wp,0._wp,0._wp)
     ALLOCATE(Ucar(3,1,(4**NL)*PL(NL)))
     Ucar=(0._wp,0._wp)

     dth=Ang/(PLt(NL)-1-2*NP)          ! theta increment at level NL
     dph=Ang_phi/(PLp(NL)-1-2*NP)      ! phi increment at level NL
      do 9 ii=1,PLp(NL)
       ph=(ii-1-NP)*dph+Phi_offset
       do 10 i=1,PLt(NL)
        th=(i-1-NP)*dth                 ! Observation angle
        C_grid_rhat(ii,i)=coor_car_de(coord_spher(1._wp,th,ph))
        point_C_sph= coord_spher(1._wp,th,ph)
        repere_sph_obs_NL = repere_spherique(point_C_sph,repere_obs) !for sub_integr_un_patch
        matrice=M12(repere_surface,repere_sph_obs_NL)
        M12_surf_sph_obs(ii,i,:,:)=matrice
        matrice=M12(repere_sph_obs_NL,repere_obs)
        M12_sph_obs_obs(ii,i,:,:)=matrice
    10  continue              
    9  continue

END SUBROUTINE grid_obs_Cparab

!****************************************************************
SUBROUTINE grid_obs(PLphi,PLthe,grid_rhat)
!!!!!grid of observation directions (rhat)

IMPLICIT NONE

    INTEGER,intent(in) :: PLphi,PLthe
    integer :: req_serialize
    TYPE(vect3),DIMENSION(PLphi,PLthe),intent(out) :: grid_rhat
!     REAL(wp),DIMENSION(PLphi) :: pphi
!     REAL(wp),DIMENSION(PLthe) :: ttheta
    integer :: i,ii, rc
    real(wp) :: dth,th,dph,ph
    character(len=128) :: file_name, val

    integer :: GetDeviceArrayVect3
    integer :: RemoveDeviceArray

    grid_rhat=vect3(0._wp,0._wp,0._wp)

    dth=Ang/(PLthe-1-2*NP)          ! theta increment at level NL
    dph=Ang_phi/(PLphi-1-2*NP)      ! phi increment at level NL

    if(is_cmd_arg_present("--gpu7")) then
        val = 'grid_rhat'//char(0)
        d_grid_rhat = AddDeviceArrayVect3(shape(grid_rhat), size(shape(grid_rhat)), val)
        print *, 'received device array pointer: ', d_grid_rhat
        
        call grid_obs_gpu(d_grid_rhat, Plthe, Plphi, dth, dph, NP, Phi_offset)
        
        if( is_cmd_arg_present("--gpu9").eqv..FALSE. ) then
            rc = GetDeviceArrayVect3(grid_rhat, shape(grid_rhat), size(shape(grid_rhat)), d_grid_rhat)
            print *, 'GetDeviceArray() returned: ', rc 

            rc = RemoveDeviceArray(d_grid_rhat)
            print *, 'RemoveDeviceArray() returned: ', rc 
            d_grid_rhat = 0
        end if
    else
        print *, 'calculating grid_rhat on CPU' 
        do 9 ii=1,PLphi
            ph=(ii-1-NP)*dph+Phi_offset
!           pphi(ii)=ph
            do 10 i=1,PLthe
                th=(i-1-NP)*dth                 ! Observation angle
!               ttheta(i)=th
                grid_rhat(ii,i)=coor_car_de(coord_spher(1._wp,th,ph))
10          continue              
9       continue
    end if

    req_serialize = is_serialize_stage(7)

    !call test_array_storage(e_f_1r, L)
    if( is_cmd_arg_present("--text_outputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if

    if( is_cmd_arg_present("--save_outputs").and.(req_serialize.eq.1)) then
        if(is_cmd_arg_present("--gpu7")) then
            write (file_name, "(A18,A1)"), "data/grid_rhat_gpu.arr",char(0)
        else 
            write (file_name, "(A18,A1)"), "data/grid_rhat.arr",char(0)
        end if

        call SaveArray(grid_rhat, shape(grid_rhat), size(shape(grid_rhat)), file_name)
    end if


END SUBROUTINE grid_obs

!**********************************************************
SUBROUTINE grid_length_source
!coarse grid

IMPLICIT NONE

  if (R1>2*lambda0) then
   CALL grid_length(R1/lambda0,N1Cphi,N1Cthe)
   PL1Cp=N1Cphi+2*NP
   PL1Ct=N1Cthe+2*NP
  else
   N1Cphi=Npp
   N1Cthe=Ntt
   PL1Cp=PLp(NL)
   PL1Ct=PLt(NL)
  end if

END SUBROUTINE grid_length_source

!**********************************************************
SUBROUTINE grid_length_final
!!!!!useful data at observation points for final grid

IMPLICIT NONE

     CALL ant_circ_sphere
     CALL grid_length(R3/lambda0,N3phi,N3the)
     print *,'initial: N3phi=',N3phi,'N3the=',N3the
     if ((N3phi<N2phi+1).and.(N3the<N2the+1)) then
      N3phi=N2phi
      N3the=N2the
     else
      Nsubdiv23_phi=int((N3phi-1)/N2phi)
      Nsubdiv23_theta=int((N3the-1)/N2the)
      N3phi=Nsubdiv23_phi*N2phi+1
      N3the=Nsubdiv23_theta*N2the+1
     end if
     PL3p=N3phi+2*NP
     PL3t=N3the+2*NP

END SUBROUTINE grid_length_final

!**********************************************************
SUBROUTINE grid_length(Rc_sur_lam,Np,Nt)
!no of points as a function the CS sphere radius

IMPLICIT NONE
REAL(wp) :: Rc_sur_lam
INTEGER :: Np,Nt

Np=MAX(INT(Ang_phi*Rc_sur_lam*Os_pp)*2,5) 
Nt=MAX(INT(Ang*Rc_sur_lam*Os_tt)*2,3) 

END SUBROUTINE grid_length

END MODULE


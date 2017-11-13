SUBROUTINE direct_sprim_Huygens(E_F_sprim)
!donne le champ source dans le repere_obs
!on fine grid 

USE source
USE config_obs
USE interpol
USE UnitTestUtilsDecl

    IMPLICIT NONE
    complex(wp), dimension(3,PL3p,PL3t), intent(out) :: E_F_sprim
    complex(wp), dimension(3,PL1Cp,PL1Ct) :: E_C 

    TYPE(vect3) :: rhat,rhat_source,transl_vect
    TYPE(coord_spher) :: rhat_spher
    COMPLEX(wp) :: amp
    REAL(wp) :: theta_s,phi_s
    REAL(wp),DIMENSION(3) :: polar
    integer :: i_phiC,i_theC
    TYPE(repere) :: repere_sph_source
    complex(wp), dimension(3) :: E_sprim

    integer :: N_subdiv_theta,N_subdiv_phi

    character(len=128) :: file_name, val
    integer :: GetDeviceArrayVect3
    integer :: SetDeviceArrayVect3
    integer :: GetDeviceArrayComplex
    integer :: SetDeviceArrayComplex
    integer :: SetDeviceArray
    integer :: rc, req_serialize

!!!!!!!!!!source field radiated in source centered coordinate system!!!!
!!!!!!!!!!computed on source coarse grid
    TYPE(coord_spher), dimension(:, :), allocatable :: grid_sphr_out
    ALLOCATE (grid_sphr_out(PL1Cp, PL1Ct))

    call begin_prof_range(1551)

    if(is_cmd_arg_present("--gpu11")) then
        val = 'grid_rhat'//char(0)
        d_grid_rhat = AddDeviceArrayVect3(shape(C_grid_rhat), size(shape(C_grid_rhat)), val)
        print *, 'received device array pointer: ', d_grid_rhat
        rc = SetDeviceArrayVect3(C_grid_rhat, shape(C_grid_rhat), size(shape(C_grid_rhat)), d_grid_rhat);

        val = 'M12'//char(0)
        d_M12 = AddDeviceArray(shape(M12_obs_source), size(shape(M12_obs_source)), val)
        print *, 'received device array pointer: ', d_M12
        rc = SetDeviceArray(M12_obs_source, shape(M12_obs_source), size(shape(M12_obs_source)), d_M12);

        !call src_calc_gpu(d_grid_rhat, M12, PL1Cp, PL1Ct)

        rc = GetDeviceArrayVect3(grid_sphr_out, shape(grid_sphr_out), size(shape(grid_sphr_out)), d_grid_rhat)
        print *, 'GetDeviceArray() returned: ', rc
    else
        do 11 i_phiC=1,PL1Cp   ! phi pattern length (coarse grid)
            do 12 i_theC=1,PL1Ct   ! theta pattern length (coarse grid)
                rhat=C_grid_rhat(i_phiC,i_theC)
                rhat_source= M12_obs_source.prod.rhat
                rhat_spher=coor_sph_de(rhat_source)
                theta_s=rhat_spher%theta
                phi_s=rhat_spher%phi


                grid_sphr_out(i_phiC, i_theC) = rhat_spher

                SELECT CASE (feed_case)
                CASE(1)  !horn
                    amp=0._wp
                    print *,'HORN:amp=0._wp' 
                CASE(2)  !gaussian feed
                    amp=4*pi*EXP(k0b*COS(theta_s))*(1._wp+COS(theta_s))*Nf_gauss/k0     
                CASE(3)  !Huygens source
                    amp=jk*(1._wp+cos(theta_s))
                END SELECT

        

                !!!!!!!!!polar (unit vector) expression in the coordinate system associated to obs direction in spherical coordinates in the source coord system
                polar(3) = 0._wp            !u_r
                SELECT CASE (polar_case)
                CASE(1)          !x polar
                    polar(1) = cos(phi_s)   !u_theta  
                    polar(2) = -sin(phi_s)    !u_phi  
                CASE(2)          !y polar
                    polar(1) = sin(phi_s)    !u_theta  
                    polar(2) = cos(phi_s)       !u_phi        cos(theta_s)* 
                END SELECT
 
                repere_sph_source = repere_spherique(rhat_spher,repere_source)
                E_sprim=array_de(polar(1)*repere_sph_source%a + polar(2)*repere_sph_source%b)
                !in repere_source, cartesian axes
                E_sprim=M12_source_obs.fprod.E_sprim
                E_C(:,i_phiC,i_theC)=E_sprim*amp
                !in repere_obs cartesian axes,centered on O1

12          continue
11      continue
 
       call end_prof_range(1551)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!interpolation from coarse to fine grid in repere_obs cartesian axes,centered on repere source origin O1
!!! (here: F_grid_parab=F_grid_global)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        call begin_prof_range(1552)

        N_subdiv_theta=(N3the-1)/N1Cthe    !for single_interp for primary source pattern
        N_subdiv_phi=(N3phi-1)/N1Cphi
        print *,'N_subdiv_theta=',N_subdiv_theta,'N_subdiv_phi=',N_subdiv_phi

        CALL single_interp_equal(E_C,PL1Ct,PL1Cp,N_subdiv_theta,N_subdiv_phi,PL3t,PL3p,E_F_sprim)
        !E_F in repere_obs cartesian axes, centered on O1

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        transl_vect=O3-O1
        CALL translate_origin(transl_vect,PL3p,PL3t,grid3_rhat,E_F_sprim)

        call end_prof_range(1552)
    end if

    req_serialize = is_serialize_stage(11)

    if( is_cmd_arg_present("--text_outputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if

    if( is_cmd_arg_present("--save_outputs").and.(req_serialize.eq.1)) then
        if(is_cmd_arg_present("--gpu11")) then
            write (file_name, "(A22,A1)"), "data/grid_sphr_gpu.arr",char(0)
        else
            write (file_name, "(A18,A1)"), "data/grid_sphr.arr",char(0)
        end if

        call SaveArrayVect3(grid_sphr_out, shape(grid_sphr_out), size(shape(grid_sphr_out)), file_name)
    end if
    
    RETURN

END SUBROUTINE direct_sprim_Huygens

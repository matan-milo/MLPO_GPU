SUBROUTINE integr_sur_un_patch(ip1)

USE integr_Abram
USE config_obs
USE UnitTestUtilsDecl

IMPLICIT NONE

!integer, intent(in) :: ip
integer :: ip,ip1
integer :: io
real(wp) :: rho_begin,rho_end,psi_begin,psi_end
real(wp) :: vmin(n),vmax(n)
REAL(wp),dimension(:,:), allocatable :: vari
TYPE(point),dimension(:),allocatable :: point_surface
TYPE(point),dimension(:,:),allocatable :: point_surface_ip
COMPLEX(wp),dimension(:,:),allocatable :: integrand_prep_J  !,integrand_prep_M
COMPLEX(wp),dimension(:,:,:),allocatable :: integrand_prep_J_ip  !,integrand_prep_M
real(wp),dimension(:,:,:),allocatable :: real_integrand_prep_J_ip  !,integrand_prep_M
real(wp),dimension(:,:,:),allocatable :: imag_integrand_prep_J_ip  !,integrand_prep_M
REAL(wp) :: Coef 
integer :: i_theC,i_phiC
!REAL(wp),DIMENSION(3,3) :: matrice
REAL(wp),DIMENSION(:,:,:), allocatable  :: C_grid_rhat1

real(WP) :: T0,T1,T2,T3
integer :: c0, c1, c2, c3 


INTEGER :: i_wi
COMPLEX(wp) :: integrand_th,integrand_ph
COMPLEX(wp),DIMENSION(3) :: integrand_prep_J_iwi  !,integrand_prep_M_iwi
TYPE(point) :: point_surface_iwi 
TYPE(vect3) :: rprime_iwi 
REAL(wp),DIMENSION(:,:,:), allocatable  :: rprime_iwi1
!complex(wp) :: E_theC,E_phiC 
complex(wp) :: E_theC,E_phiC,ctmp(3)
COMPLEX(wp),DIMENSION(3) :: integrand_J
COMPLEX(wp) :: deph_transl
REAL(wp) :: scalC
real(wp) :: rtmp(3),itmp(3),Ru1,Ru2,Ru3,Iu1,Iu2,Iu3
real(wp) :: rtmp1,itmp1
real(wp) :: rtmp2,itmp2
real(wp) :: rtmp3,itmp3
real(wp) :: RE_theC,RE_phiC,ie_thec,ie_phic
real(wp) ::    r_deph_transl, i_deph_transl
COMPLEX(wp),dimension(:,:,:,:),allocatable :: Uc

character(len=128) :: fileName, val
integer, dimension(:), allocatable :: dims
integer :: n_wi_out(2)
real*8 k0_out(2), req_serialize

integer :: rc
integer :: GetDeviceArray
integer :: SetDeviceArray
integer :: GetDeviceArrayComplex
integer*8 :: d_C_grid_rhat1, d_rprime_iwi1, d_real_integrand_prep_J_ip, d_imag_integrand_prep_J_ip, d_M12_surf_sph_obs, d_M12_sph_obs_obs, d_wi


      ALLOCATE(vari(n,n_wi))
      ALLOCATE(point_surface(n_wi))
      ALLOCATE(point_surface_ip(n_wi,ipe(NL)))
      ALLOCATE(integrand_prep_J(3,n_wi))  !,integrand_prep_M(3,n_wi))
      ALLOCATE(integrand_prep_J_ip(3,n_wi,ipe(NL)))  !,integrand_prep_M(3,n_wi))
      ALLOCATE(real_integrand_prep_J_ip(3,n_wi,ipe(NL)))  !,integrand_prep_M(3,n_wi))
      ALLOCATE(imag_integrand_prep_J_ip(3,n_wi,ipe(NL)))  !,integrand_prep_M(3,n_wi))
      ALLOCATE(rprime_iwi1(3,n_wi,ipe(NL)))
      ALLOCATE(C_grid_rhat1(3,PLp(NL),PLt(NL)))
      ALLOCATE(Uc(3,ipb(nl):ipe(NL),PLp(NL),PLt(NL)))

print *, '------------------------------------------------------------ Uc allocated at:', loc(Uc)
 
CALL CPU_TIME(T0)
!call system_clock( count=c1 ) 
    call begin_prof_range(21)
      
    do ip1=ipb(NL),ipe(NL)

       io=(ip1-ipb(NL))*PL(NL)
       psi_begin=pmin(ip1)
       psi_end=pmax(ip1)
       rho_begin=rmin(ip1)
       rho_end=rmax(ip1)
       vmin=(/rho_begin,psi_begin/)
       vmax=(/rho_end,psi_end/)

       vari(:,:)=0._wp
       CALL points_integr_rectangle(vmin,vmax,vari,Coef)
       CALL prep_integrand(vari,point_surface,integrand_prep_J)
       integrand_prep_J= -2._wp*integrand_prep_J*Coef
        integrand_prep_J_ip(:,:,ip1)=integrand_prep_J(:,:)
        real_integrand_prep_J_ip(:,:,ip1)=real(integrand_prep_J(:,:))
        imag_integrand_prep_J_ip(:,:,ip1)=imag(integrand_prep_J(:,:))
        point_surface_ip(:,ip1)=point_surface(:)
       enddo

       do ip=ipb(NL),ipe(NL)
       point_surface(:)=point_surface_ip(:,ip)
       do i_wi=1,n_wi
          point_surface_iwi=point_surface(i_wi)
          rprime_iwi=point_surface_iwi%syst3%ses_coord_car   !syst3=repere_obs  
          rprime_iwi1(1,i_wi,ip)=rprime_iwi%xx
          rprime_iwi1(2,i_wi,ip)=rprime_iwi%yy
          rprime_iwi1(3,i_wi,ip)=rprime_iwi%zz
        enddo
        enddo

!!$acc  data copyout(C_grid_rhat1) 
!!$acc parallel loop collapse(2) gang
!!$acc kernels loop  independent collapse(2) gang 
!!$acc loop vector (16)
      do i_phiC=1,PLp(NL) 
      do i_theC=1,PLt(NL)  
        C_grid_rhat1(1,i_phiC,i_theC)=C_grid_rhat(i_phiC,i_theC)%xx
        C_grid_rhat1(2,i_phiC,i_theC)=C_grid_rhat(i_phiC,i_theC)%yy
        C_grid_rhat1(3,i_phiC,i_theC)=C_grid_rhat(i_phiC,i_theC)%zz
        enddo
        enddo
!!$acc end kernels
!!$acc end parallel loop

    call end_prof_range(21)

CALL CPU_TIME(T1)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!IN:
! integer :: ipb(L)
! integer :: ipe(L)
! integer :: plp(L)
! integer :: plt(L)
! integer :: n_wi(1)
! real_integrand_prep_J_ip
! real(wp) :: C_grid_rhat1
! imag_integrand_prep_J_ip
! M12_surf_sph_obs
! rprime_iwi1
! wi
! M12_sph_obs_obs

!OUT
! Uc

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    call begin_prof_range(22)

    req_serialize = is_serialize_stage_name("SI") 

    if( is_cmd_arg_present("--text_inputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if

    ! in this mode we save all inputs necessary for a stand-alone unit tester:
    if( is_cmd_arg_present("--save_inputs").and.(req_serialize.eq.1)) then

        n_wi_out(1) = n_wi
        k0_out = k0;       

        !call SetTextMode(0)

        write (fileName, "(A8,I1,A4,A1)"), "data/ipb", 5, ".arr",char(0)
        call SaveArrayInt(ipb, shape(ipb), size(shape(ipb)), fileName)

        write (fileName, "(A8,I1,A4,A1)"), "data/ipe", 5, ".arr",char(0)
        call SaveArrayInt(ipe, shape(ipe), size(shape(ipe)), fileName)

        write (fileName, "(A8,I1,A4,A1)"), "data/plp", 5, ".arr",char(0)
        call SaveArrayInt(plp, shape(plp), size(shape(plp)), fileName)

        write (fileName, "(A8,I1,A4,A1)"), "data/plt", 5, ".arr",char(0)
        call SaveArrayInt(plt, shape(plt), size(shape(plt)), fileName)

        write (fileName, "(A9,I1,A4,A1)"), "data/n_wi", 5, ".arr",char(0)
        call SaveArrayInt(n_wi, shape(n_wi_out), size(shape(n_wi_out)), fileName)

        write (fileName, "(A29,I1,A4,A1)"), "data/real_integrand_prep_J_ip", 5, ".arr",char(0)
        call SaveArray(real_integrand_prep_J_ip, shape(real_integrand_prep_J_ip), size(shape(real_integrand_prep_J_ip)), fileName)

        write (fileName, "(A29,I1,A4,A1)"), "data/imag_integrand_prep_J_ip", 5, ".arr",char(0)
        call SaveArray(imag_integrand_prep_J_ip, shape(imag_integrand_prep_J_ip), size(shape(imag_integrand_prep_J_ip)), fileName)

        write (fileName, "(A17,I1,A4,A1)"), "data/C_grid_rhat1", 5, ".arr",char(0)
        call SaveArray(C_grid_rhat1, shape(C_grid_rhat1), size(shape(C_grid_rhat1)), fileName)

        write (fileName, "(A21,I1,A4,A1)"), "data/M12_surf_sph_obs", 5, ".arr",char(0)
        call SaveArray(M12_surf_sph_obs, shape(M12_surf_sph_obs), size(shape(M12_surf_sph_obs)), fileName)

        write (fileName, "(A20,I1,A4,A1)"), "data/M12_sph_obs_obs", 5, ".arr",char(0)
        call SaveArray(M12_sph_obs_obs, shape(M12_sph_obs_obs), size(shape(M12_sph_obs_obs)), fileName)

        write (fileName, "(A16,I1,A4,A1)"), "data/rprime_iwi1", 5, ".arr",char(0)
        call SaveArray(rprime_iwi1, shape(rprime_iwi1), size(shape(rprime_iwi1)), fileName)

        write (fileName, "(A7,I1,A4,A1)"), "data/wi", 5, ".arr",char(0)
        call SaveArray(wi, shape(wi), size(shape(wi)), fileName)

        write (fileName, "(A7,I1,A4,A1)"), "data/k0", 5, ".arr",char(0)
        call SaveArray(k0_out, shape(k0_out), size(shape(k0_out)), fileName)
    end if

!!$acc kernels loop  independent collapse(3) gang worker(16) 
!!$acc kernels loop  collapse (2) gang  
!!$acc kernels loop   gang  
!!$acc kernels loop independent collapse(3) gang worker(16) vector(16) 
!!$acc kernels loop collapse(3) gang worker(16) vector(16) 
!!$acc kernels loop  independent
!!$acc kernels loop  independent collapse(3) gang 
        print*,' ip=',ipe(nl)-ipb(nl)
        print*,' plp(nl)=',plp(nl)
        print*,' plt(nl)=',plt(nl)
        print*,' size gpu=',(ipe(nl)-ipb(nl))*plp(nl)*plt(nl)*3*16

    if( is_cmd_arg_present("--gpuSI")) then
                d_C_grid_rhat1 = 0
                call begin_prof_range(221)
                val = 'd_C_grid_rhat1'//char(0);
                d_C_grid_rhat1 = AddDeviceArray(shape(C_grid_rhat1), size(shape(C_grid_rhat1)), val)
                print *, 'received device array pointer: ', d_C_grid_rhat1
                print *, 'SetDeviceArray() called for C_grid_rhat1: ', loc(C_grid_rhat1)
                call end_prof_range(221)
                rc = SetDeviceArray(C_grid_rhat1, shape(C_grid_rhat1), size(shape(C_grid_rhat1)), d_C_grid_rhat1)
                print *, 'SetDeviceArray() returned: ', rc

                call begin_prof_range(222)
                d_rprime_iwi1 = 0
                val = 'd_rprime_iwi1'//char(0);
                d_rprime_iwi1 = AddDeviceArray(shape(rprime_iwi1), size(shape(rprime_iwi1)), val)
                print *, 'received device array pointer: ', d_rprime_iwi1
                print *, 'SetDeviceArray() called for rprime_iwi1: ', loc(rprime_iwi1)
                rc = SetDeviceArray(rprime_iwi1, shape(rprime_iwi1), size(shape(rprime_iwi1)), d_rprime_iwi1)
                print *, 'SetDeviceArray() returned: ', rc
                call end_prof_range(222)

                call begin_prof_range(223)
                d_real_integrand_prep_J_ip= 0
                val = 'd_real_integrand_prep_J_ip'//char(0);
                d_real_integrand_prep_J_ip = AddDeviceArray(shape(real_integrand_prep_J_ip), size(shape(real_integrand_prep_J_ip)), val)
                print *, 'received device array pointer: ', d_real_integrand_prep_J_ip
                print *, 'SetDeviceArray() called for real_integrand_prep_J_ip: ', loc(real_integrand_prep_J_ip)
                rc = SetDeviceArray(real_integrand_prep_J_ip, shape(real_integrand_prep_J_ip), size(shape(real_integrand_prep_J_ip)), d_real_integrand_prep_J_ip)
                print *, 'SetDeviceArray() returned: ', rc
                call end_prof_range(223)

                call begin_prof_range(224)
                d_imag_integrand_prep_J_ip = 0
                val = 'd_imag_integrand_prep_J_ip'//char(0);
                d_imag_integrand_prep_J_ip = AddDeviceArray(shape(imag_integrand_prep_J_ip), size(shape(imag_integrand_prep_J_ip)), val)
                print *, 'received device array pointer: ', d_imag_integrand_prep_J_ip
                print *, 'SetDeviceArray() called for imag_integrand_prep_J_ip: ', loc(imag_integrand_prep_J_ip)
                rc = SetDeviceArray(imag_integrand_prep_J_ip, shape(imag_integrand_prep_J_ip), size(shape(imag_integrand_prep_J_ip)), d_imag_integrand_prep_J_ip)
                print *, 'SetDeviceArray() returned: ', rc
                call end_prof_range(224)

                call begin_prof_range(225)
                d_M12_surf_sph_obs = 0
                val = 'd_M12_surf_sph_obs'//char(0);
                d_M12_surf_sph_obs = AddDeviceArray(shape(M12_surf_sph_obs), size(shape(M12_surf_sph_obs)), val)
                print *, 'received device array pointer: ', d_M12_surf_sph_obs
                print *, 'SetDeviceArray() called for M12_surf_sph_obs: ', loc(M12_surf_sph_obs)
                rc = SetDeviceArray(M12_surf_sph_obs, shape(M12_surf_sph_obs), size(shape(M12_surf_sph_obs)), d_M12_surf_sph_obs)
                print *, 'SetDeviceArray() returned: ', rc
                call end_prof_range(225)

                call begin_prof_range(226)
                d_M12_sph_obs_obs = 0
                val = 'd_M12_sph_obs_obs'//char(0);
                d_M12_sph_obs_obs = AddDeviceArray(shape(M12_sph_obs_obs), size(shape(M12_sph_obs_obs)), val)
                print *, 'received device array pointer: ', d_M12_sph_obs_obs
                print *, 'SetDeviceArray() called for M12_sph_obs_obs: ', loc(M12_sph_obs_obs)
                rc = SetDeviceArray(M12_sph_obs_obs, shape(M12_sph_obs_obs), size(shape(M12_sph_obs_obs)), d_M12_sph_obs_obs)
                print *, 'SetDeviceArray() returned: ', rc
                call end_prof_range(226)

                call begin_prof_range(227)
                d_wi = 0
                val = 'd_wi'//char(0);
                d_wi = AddDeviceArray(shape(wi), size(shape(wi)), val)
                print *, 'received device array pointer: ', d_wi
                print *, 'SetDeviceArray() called for wi: ', loc(wi)
                rc = SetDeviceArray(wi, shape(wi), size(shape(wi)), d_wi)
                print *, 'SetDeviceArray() returned: ', rc
                call end_prof_range(227)

                call begin_prof_range(228)
                d_Uc = 0
                dims = shape(Uc)
                !dims(1) = dims(1) * 2
                val = 'd_Uc_temp'//char(0);
                d_Uc_temp = AddDeviceArrayComplex(dims, size(dims), val)
                print *, 'received device array pointer: ', d_Uc_temp

                val = 'd_Uc'//char(0);
                d_Uc = AddDeviceArrayComplex(dims, size(dims), val)
                print *, 'received device array pointer: ', d_Uc
                call end_prof_range(228)

                call begin_prof_range(229)
                write (*, 1010) d_C_grid_rhat1 
                write (*, 1010) d_Uc_temp
                write (*, 1010) d_Uc
                write (*, 1010) d_real_integrand_prep_J_ip
                write (*, 1010) d_imag_integrand_prep_J_ip
                write (*, 1010) d_rprime_iwi1 
                write (*, 1010) d_M12_surf_sph_obs
                write (*, 1010) d_M12_sph_obs_obs
                write (*, 1010) d_wi
                print *, ipb(NL)
                print *, ipe(NL)
                print *, plp(NL)
                print *, plt(NL)
                print *, n_wi
                print *, k0

                1010 FORMAT (Z16)
                call end_prof_range(229)
                
        call end_prof_range(22)
 
        call begin_prof_range(23)
        call fnlvl_integration(d_C_grid_rhat1, d_Uc_temp, d_Uc, d_real_integrand_prep_J_ip, d_imag_integrand_prep_J_ip, d_rprime_iwi1, d_M12_surf_sph_obs, d_M12_sph_obs_obs, d_wi, ipb(NL), ipe(NL), plp(NL), plt(NL), n_wi, k0)        

        print *, 'GetDeviceArray() called for dst: ', loc(Uc)
        !rc = GetDeviceArrayComplex(Uc, dims, size(dims), d_Uc)
        print *, 'GetDeviceArray() returned: ', rc

        !call RemoveDevicearray(C_grid_rhat1)
        !call RemoveDevicearray(rprime_iwi1)
        !call RemoveDevicearray(d_real_integrand_prep_J_ip)
        !call RemoveDevicearray(d_imag_integrand_prep_J_ip)
        !call RemoveDevicearray(d_M12_surf_sph_obs)
        !call RemoveDevicearray(d_M12_sph_obs_obs)
        !call RemoveDevicearray(d_wi)
        !call RemoveDevicearray(d_Uc)
        !call RemoveDevicearray(d_Uc_temp)
 
        call end_prof_range(23)
    else
        call end_prof_range(22)
        call begin_prof_range(23)
        !stop
!!$acc kernels 

!$acc kernels loop gang worker(64) vector
!!$acc kernels loop collapse(3) gang worker(16) vector
!!$acc kernels loop collapse(3) gang worker(16) vector(16) 
!!$acc kernels loop collapse(3) gang worker(8)
!!$acc kernels loop collapse(3) gang 
  do 10 ip=ipb(NL),ipe(NL) 
!!$acc loop gang 
  do 12 i_theC=1,PLt(NL)              ! theta pattern length (coarse grid)
  do 11 i_phiC=1,PLp(NL)   !-1  for phi=2*pi          ! phi pattern length (coarse grid)
    !io=(ip-ipb(NL))*PL(NL)

   re_theC = 0._wp
   ie_theC = 0._wp
   re_phiC = 0._wp
   ie_phiC = 0._wp
!$acc loop vector 
!!$acc loop vector (128)
   do i_wi=1,n_wi
   Rtmp1=real_integrand_prep_J_ip(1,i_wi,ip)
   itmp1=imag_integrand_prep_J_ip(1,i_wi,ip)
   Rtmp2=real_integrand_prep_J_ip(2,i_wi,ip)
   itmp2=imag_integrand_prep_J_ip(2,i_wi,ip)
   Rtmp3=real_integrand_prep_J_ip(3,i_wi,ip)
   itmp3=imag_integrand_prep_J_ip(3,i_wi,ip)
   Ru1=M12_surf_sph_obs(i_phiC,i_theC,1,1)*Rtmp1 + M12_surf_sph_obs(i_phiC,i_theC,1,2)*Rtmp2 + M12_surf_sph_obs(i_phiC,i_theC,1,3)*Rtmp3
   Iu1=M12_surf_sph_obs(i_phiC,i_theC,1,1)*Itmp1 + M12_surf_sph_obs(i_phiC,i_theC,1,2)*Itmp2 + M12_surf_sph_obs(i_phiC,i_theC,1,3)*Itmp3
   Ru2=M12_surf_sph_obs(i_phiC,i_theC,2,1)*Rtmp1 + M12_surf_sph_obs(i_phiC,i_theC,2,2)*Rtmp2 + M12_surf_sph_obs(i_phiC,i_theC,2,3)*Rtmp3
   Iu2=M12_surf_sph_obs(i_phiC,i_theC,2,1)*Itmp1 + M12_surf_sph_obs(i_phiC,i_theC,2,2)*Itmp2 + M12_surf_sph_obs(i_phiC,i_theC,2,3)*Itmp3
   Ru3=M12_surf_sph_obs(i_phiC,i_theC,3,1)*Rtmp1 + M12_surf_sph_obs(i_phiC,i_theC,3,2)*Rtmp2 + M12_surf_sph_obs(i_phiC,i_theC,3,3)*Rtmp3
   Iu3=M12_surf_sph_obs(i_phiC,i_theC,3,1)*Itmp1 + M12_surf_sph_obs(i_phiC,i_theC,3,2)*Itmp2 + M12_surf_sph_obs(i_phiC,i_theC,3,3)*Itmp3
   !Ru1=Rtmp1! + M12_surf_sph_obs(i_phiC,i_theC,1,2)*Rtmp2 + M12_surf_sph_obs(i_phiC,i_theC,1,3)*Rtmp3
   !Iu1=Itmp1! + M12_surf_sph_obs(i_phiC,i_theC,1,2)*Itmp2 + M12_surf_sph_obs(i_phiC,i_theC,1,3)*Itmp3
   !Ru2=Rtmp2! + M12_surf_sph_obs(i_phiC,i_theC,2,2)*Rtmp2 + M12_surf_sph_obs(i_phiC,i_theC,2,3)*Rtmp3
   !Iu2=Itmp2! + M12_surf_sph_obs(i_phiC,i_theC,2,2)*Itmp2 + M12_surf_sph_obs(i_phiC,i_theC,2,3)*Itmp3
   !Ru3=Rtmp3! + M12_surf_sph_obs(i_phiC,i_theC,3,2)*Rtmp2 + M12_surf_sph_obs(i_phiC,i_theC,3,3)*Rtmp3
   !Iu3=Itmp3! + M12_surf_sph_obs(i_phiC,i_theC,3,2)*Itmp2 + M12_surf_sph_obs(i_phiC,i_theC,3,3)*Itmp3

    scalC=      C_grid_rhat1(1,i_phiC,i_theC)*rprime_iwi1(1,i_wi,ip)
    scalC=scalC+C_grid_rhat1(2,i_phiC,i_theC)*rprime_iwi1(2,i_wi,ip)
    scalC=scalC+C_grid_rhat1(3,i_phiC,i_theC)*rprime_iwi1(3,i_wi,ip)
    scalC=k0*scalC

    r_deph_transl=cos(scalc)
    i_deph_transl=sin(scalc)
 
    re_thec=re_thec+(ru1*r_deph_transl-iu1*i_deph_transl)*wi(i_wi)
    ie_thec=ie_thec+(r_deph_transl*iu1+ru1*i_deph_transl)*wi(i_wi)
    re_phic=re_phic+(ru2*r_deph_transl-iu2*i_deph_transl)*wi(i_wi)
    ie_phic=ie_phic+(r_deph_transl*iu2+ru2*i_deph_transl)*wi(i_wi)

   end do

    Ru1=M12_sph_obs_obs(i_phiC,i_theC,1,1)*re_thec + M12_sph_obs_obs(i_phiC,i_theC,1,2)*Re_phic
    Iu1=M12_sph_obs_obs(i_phiC,i_theC,1,1)*Ie_thec + M12_sph_obs_obs(i_phiC,i_theC,1,2)*Ie_phic
    Ru2=M12_sph_obs_obs(i_phiC,i_theC,2,1)*re_thec + M12_sph_obs_obs(i_phiC,i_theC,2,2)*re_phic
    Iu2=M12_sph_obs_obs(i_phiC,i_theC,2,1)*ie_thec + M12_sph_obs_obs(i_phiC,i_theC,2,2)*ie_phic
    Ru3=M12_sph_obs_obs(i_phiC,i_theC,3,1)*re_thec + M12_sph_obs_obs(i_phiC,i_theC,3,2)*re_phic
    Iu3=M12_sph_obs_obs(i_phiC,i_theC,3,1)*ie_thec + M12_sph_obs_obs(i_phiC,i_theC,3,2)*ie_phic

    Uc(1,ip,i_phiC,i_theC) = cmplx(Ru1,Iu1,wp)
    Uc(2,ip,i_phiC,i_theC) = cmplx(Ru2,Iu2,wp)
    Uc(3,ip,i_phiC,i_theC) = cmplx(Ru3,Iu3,wp)
    !Ucar(1,1,io+(i_phiC-1)*PLt(NL)+i_theC) = cmplx(Ru1,Iu1,wp)
    !Ucar(2,1,io+(i_phiC-1)*PLt(NL)+i_theC) = cmplx(Ru2,Iu2,wp) 
    !Ucar(3,1,io+(i_phiC-1)*PLt(NL)+i_theC) = cmplx(Ru3,Iu3,wp)


  11 continue
  12 continue
  10 continue
!!$acc end kernels
!!$acc end data

    call end_prof_range(23)

    CALL CPU_TIME(T2)

    call begin_prof_range(24)
!!$acc kernels 
    do ip=ipb(NL),ipe(NL) 
    io=(ip-ipb(NL))*PL(NL)
    do i_phiC=1,PLp(NL)  
    do i_theC=1,PLt(NL)    
    Ucar(1,1,io+(i_phiC-1)*PLt(NL)+i_theC) = Uc(1,ip,i_phiC,i_theC)
    Ucar(2,1,io+(i_phiC-1)*PLt(NL)+i_theC) = Uc(2,ip,i_phiC,i_theC)
    Ucar(3,1,io+(i_phiC-1)*PLt(NL)+i_theC) = Uc(3,ip,i_phiC,i_theC)
    enddo
    enddo
    enddo
    
    end if
!!$acc end kernels

    if( is_cmd_arg_present("--text_outputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if
   
    if( is_cmd_arg_present("--save_outputs").and.(req_serialize.eq.1) ) then
        !call SetTextMode(0)
        if( is_cmd_arg_present("--gpuSI") ) then 
            fileName = "data/Uc_gpu.arr"//char(0)
        else 
            fileName = "data/Uc_cpu.arr"//char(0)
        end if

        dims = shape(Uc)
        call SaveArrayComplex(Uc, dims, size(dims), fileName)

        if( is_cmd_arg_present("--gpuSI").eqv..FALSE. ) then 
            fileName = "data/Uc_transposed_cpu.arr"//char(0)

            dims = shape(Uc)
            call SaveArrayComplex(Ucar, dims, size(dims), fileName)
        end if
    end if

    CALL CPU_TIME(T3)

    DEALLOCATE(vari)
    DEALLOCATE(point_surface)
    DEALLOCATE(integrand_prep_J)
!call system_clock( count=c2 ) 
    print*,' in subroutine integr_sur_un_patch, t0,t1,t2,t3=',t0,t1,t2,t3
    print*,' in subroutine integr_sur_un_patch, t1-t0=',t1-t0
    print*,' in subroutine integr_sur_un_patch, t2-t1=',t2-t1
    print*,' in subroutine integr_sur_un_patch, t3-t2=',t3-t2
    print*,' in subroutine integr_sur_un_patch, t3-t0=',t3-t0
    call end_prof_range(24)

    !call begin_prof_range(24)

        !print*,' subroutine integr_sur_un_patch, c2-c1=',(c2 - c1)/1e6 
END SUBROUTINE integr_sur_un_patch


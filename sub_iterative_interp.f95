module iterative_modules
 contains

SUBROUTINE gen_coeff(I_grid_rhat1,cen_pat_ccar_ip1)

USE config_obs

IMPLICIT NONE
integer :: icol
integer :: ip,icolt,io,ioo,ii,i,L
integer ::i2,i1,mP 
type(vect3),dimension(2,PLp(0),PLt(0)) :: I_grid_rhat

real(wp) :: dth,th,dph,ph
REAL(wp),DIMENSION(3,plp(0),plt(0),0:nl,2)  :: I_grid_rhat1
REAL(wp) cen_pat_ccar_ip1(3,nl,1:(4**(NL+1)-1)/3)

REAL(wp),DIMENSION(:,:,:,:,:), allocatable  :: I_grid_rhat1_t
REAL(wp),DIMENSION(:,:,:), allocatable  :: cen_pat_ccar_ip1_t

integer :: rc, req_serialize
character(len=128) :: path, val
integer :: int_arr(NL)
real(wp) :: real_arr(10)

integer :: GetDeviceArray
integer :: SetDeviceArray
integer :: GetDeviceArrayVect3
integer :: SetDeviceArrayVect3

integer :: dims_cen_pat(3)
integer :: dims_I_grid(3)

logical :: gpu0, cpu0

    ALLOCATE(cen_pat_ccar_ip1_t(3,nl,1:(4**(NL+1)-1)/3))
    ALLOCATE(I_grid_rhat1_t(3,PLp(0),PLt(0),0:nl,2))

    req_serialize = is_serialize_stage(0)  
 
    if( is_cmd_arg_present("--text_inputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if   
    ! in this mode we save all inputs necessary for a stand-alone unit tester:     
    if( is_cmd_arg_present("--save_inputs").and.(req_serialize.eq.1) ) then
        int_arr(1) = NL
        path = 'data/NL.arr'//char(0)
        call SaveArrayInt(int_arr, shape(int_arr), size(shape(int_arr)), path)        

        int_arr(1) = icol
        path = 'data/icol.arr'//char(0)
        call SaveArrayInt(int_arr, shape(int_arr), size(shape(int_arr)), path)        

        path = 'data/plt.arr'//char(0)
        call SaveArrayInt(PLt, shape(PLt), size(shape(PLt)), path)

        path = 'data/plp.arr'//char(0)
        call SaveArrayInt(PLp, shape(PLp), size(shape(PLp)), path)

        path = 'data/ipb.arr'//char(0)
        call SaveArrayInt(ipb, shape(ipb), size(shape(ipb)), path)

        path = 'data/ipe.arr'//char(0)
        call SaveArrayInt(ipe, shape(ipe), size(shape(ipe)), path)
        
        real_arr(1) = Ang
        path = 'data/Ang_theta.arr'//char(0)
        call SaveArray(real_arr, shape(real_arr), size(shape(real_arr)), path)        
        
        real_arr(1) = Ang_phi
        path = 'data/Ang_phi.arr'//char(0)
        call SaveArray(real_arr, shape(real_arr), size(shape(real_arr)), path)        
        
        real_arr(1) = Phi_offset
        path = 'data/Phi_offset.arr'//char(0)
        call SaveArray(real_arr, shape(real_arr), size(shape(real_arr)), path)        
        
        int_arr(1) = NP
        path = 'data/NP.arr'//char(0)
        call SaveArrayInt(int_arr, shape(int_arr), size(shape(int_arr)), path)        

        path = 'data/dims_I_grid_rhat1.arr'//char(0)
        call SaveArrayInt(shape(I_grid_rhat1), shape(shape(I_grid_rhat1)), size(shape(shape(I_grid_rhat1))), path)

        path = 'data/dims_cen_pat_ccar_ip1.arr'//char(0)
        call SaveArrayInt(shape(cen_pat_ccar_ip1), shape(shape(cen_pat_ccar_ip1)), size(shape(shape(cen_pat_ccar_ip1))), path)

        path = 'data/C_grid_rhat.arr'//char(0)
        call SaveArrayVect3(C_grid_rhat, shape(C_grid_rhat), size(shape(C_grid_rhat)), path)
        
        path = 'data/cen_pat_ccar_ip.arr'//char(0)
        call SaveArrayVect3(cen_pat_ccar_ip, shape(cen_pat_ccar_ip), size(shape(cen_pat_ccar_ip)), path)
    end if 
    
    d_tempr = 0
    d_tempi = 0
    d_e_f_1r = 0
    d_e_f_1i = 0
    d_e_f_1r_in = 0
    d_e_f_1i_in = 0
    d_cen_pat_ccar_ip1 = 0
    d_I_grid_rhat1 = 0
    d_cen_pat_ccar_ip = 0
    d_C_grid_rhat = 0
   
    ! this stage to be executed on GPU:
    gpu0 = .FALSE.
    if(is_cmd_arg_present("--gpu1").or.is_cmd_arg_present("--gpu4").or.(is_cmd_arg_present("--gpu5"))) then
        gpu0 = .TRUE.
    end if 

    cpu0 = .FALSE.
    if((is_cmd_arg_present("--gpu1").eqv..FALSE.).or.(is_cmd_arg_present("--gpu4").eqv..FALSE.).or.(is_cmd_arg_present("--gpu5").eqv..FALSE.)) then
        cpu0 = .TRUE.
    end if 

    if(gpu0.eqv..TRUE.) then
        call begin_prof_range(3110)
    !if(is_cmd_arg_present("--gpu0")) then
        dims_cen_pat(:) = (/3, nl, (4**(NL+1)-1)/3/)    
        dims_I_grid(:) = (/3,PLp(0),PLt(0)/)
        
        !copy inputs of this satge to GPU: 
        val = 'd_cen_pat_ccar_ip'//char(0)
        d_cen_pat_ccar_ip = AddDeviceArrayVect3(shape(cen_pat_ccar_ip), size(shape(cen_pat_ccar_ip)), val)
        print *, 'received device array pointer: ', d_cen_pat_ccar_ip

        print *, 'SetDeviceArray() called for cen_pat_ccar_ip: ', loc(cen_pat_ccar_ip)
        rc = SetDeviceArrayVect3(cen_pat_ccar_ip, shape(cen_pat_ccar_ip), size(shape(cen_pat_ccar_ip)), d_cen_pat_ccar_ip)
        print *, 'SetDeviceArray() returned: ', rc
        
        val = 'd_C_grid_rhat'//char(0)
        d_C_grid_rhat = AddDeviceArrayVect3(shape(C_grid_rhat), size(shape(C_grid_rhat)), val)
        print *, 'received device array pointer: ', d_C_grid_rhat

        print *, 'SetDeviceArray() called for C_grid_rhat: ', loc(C_grid_rhat)
        rc = SetDeviceArrayVect3(C_grid_rhat, shape(C_grid_rhat), size(shape(C_grid_rhat)), d_C_grid_rhat)
        print *, 'SetDeviceArray() returned: ', rc

        !allocate output arrays on GPU:
        val = 'd_cen_pat_ccar_ip1'//char(0)
        d_cen_pat_ccar_ip1 = AddDeviceArray(dims_cen_pat, size(dims_cen_pat), val)
        print *, 'received device array pointer: ', d_cen_pat_ccar_ip1
         
        val = 'd_I_grid_rhat1'//char(0)
        d_I_grid_rhat1 = AddDeviceArray(dims_I_grid, size(dims_I_grid), val)
        print *, 'received device array pointer: ', d_I_grid_rhat1

        !run on GPU:
        call iterative_0_phase_seg_1(d_cen_pat_ccar_ip, d_C_grid_rhat, d_cen_pat_ccar_ip1, d_I_grid_rhat1, ipb, ipe, PLp, PLt, iCol, NL, Ang_phi, Ang, Phi_offset, NP)        

        !remove stage inputs from GPU:
        call RemoveDeviceArray(d_cen_pat_ccar_ip)

        call RemoveDeviceArray(d_C_grid_rhat)

        ! in case next stage is not on GPU, reload the outputs back to host:
        ! however, in modified design tere is redundancy due to difference in layout 
        ! between I_grid on cpu and gpu, i.e. in case at least one of the stages 1, 4, 5 
        ! is done on cpu the folllowing matrices will be created on cpu as well:
        !
        !if((is_cmd_arg_present("--gpu1").eqv..FALSE.).OR.(is_cmd_arg_present("--gpu5").eqv..FALSE.)) then
        !    rc = GetDeviceArray(I_grid_rhat1, shape(I_grid_rhat1), size(shape(I_grid_rhat1)), d_I_grid_rhat1)
        !    print *, 'GetDeviceArray() returned: ', rc
        !
        !    rc = GetDeviceArray(cen_pat_ccar_ip1, shape(cen_pat_ccar_ip1), size(shape(cen_pat_ccar_ip1)), d_cen_pat_ccar_ip1)
        !    print *, 'GetDeviceArray() returned: ', rc
        !end if
        call end_prof_range(3110)
    else   

    call begin_prof_range(3105)    
  
    icol=1 
    I_grid_rhat=vect3(0._wp,0._wp,0._wp)
    I_grid_rhat1_t=0._wp
    
    call end_prof_range(3015)

        call begin_prof_range(3110)

!!$acc kernels 
        do i=1,PLt(NL)
            do ii=1,PLp(NL)
                !C_grid_rhat(i,ii)%xx = i * 3 + 0
                !C_grid_rhat(i,ii)%yy = i * 3 + 1
                !C_grid_rhat(i,ii)%zz = i * 3 + 2
                I_grid_rhat1_t(1,ii,i,nl,icol)=C_grid_rhat(ii,i)%xx
                I_grid_rhat1_t(2,ii,i,nl,icol)=C_grid_rhat(ii,i)%yy
                I_grid_rhat1_t(3,ii,i,nl,icol)=C_grid_rhat(ii,i)%zz
            end do
        end do
    
        call end_prof_range(3110)
        !call dump_instance(loc(C_grid_rhat))
        !stop
!!$acc end kernels

        do 20  L=NL,1,(-1)                        ! for all Levels
        call begin_prof_range(3115)
        PRINT *,'L=',L
        icolt = icol!3-icol 

        !grid of directions at level (L-1)
        dth=Ang/(PLt(L-1)-1-2*NP)              ! theta increment at level L-1
        dph=Ang_phi/(PLp(L-1)-1-2*NP)              ! phi increment at level L-1

        do 8 i=1,PLt(L-1)
            th=(i-1-NP)*dth                 ! Observation angle
            do 7 ii=1,PLp(L-1)
                ph=(ii-1-NP)*dph+Phi_offset
                I_grid_rhat(icolt,ii,i)=coor_car_de(coord_spher(1._wp,th,ph))
        7   continue              
      8 continue
!!$acc kernels 
!!$acc region
        do  ii=1,PLp(L-1)
            do  i=1,PLt(L-1)
                I_grid_rhat1_t(1,ii,i,l-1,icolt)=I_grid_rhat(icolt,ii,i)%xx
                I_grid_rhat1_t(2,ii,i,l-1,icolt)=I_grid_rhat(icolt,ii,i)%yy
                I_grid_rhat1_t(3,ii,i,l-1,icolt)=I_grid_rhat(icolt,ii,i)%zz
            enddo
        enddo
        do ip=ipb(L),ipe(L)
            cen_pat_ccar_ip1_t(1,l,ip)=cen_pat_ccar_ip(ip)%xx
            cen_pat_ccar_ip1_t(2,l,ip)=cen_pat_ccar_ip(ip)%yy
            cen_pat_ccar_ip1_t(3,l,ip)=cen_pat_ccar_ip(ip)%zz
        enddo

        icol=icolt 

!!$acc end kernels
!!$acc end region
        !enddo
        call end_prof_range(3115)
     20 continue          !levels
        call begin_prof_range(3120)
        I_grid_rhat1=I_grid_rhat1_t
        cen_pat_ccar_ip1=cen_pat_ccar_ip1_t
        call end_prof_range(3120)
!$acc update  device (I_grid_rhat1,cen_pat_ccar_ip1)
!!$acc kernels 
!!$acc end kernels
 
        if( is_cmd_arg_present("--gpu1").OR.is_cmd_arg_present("--gpu4").OR.is_cmd_arg_present("--gpu5") ) then
            ! null device pointers mean that this stage was not done on GPU, so download arrays. 
            ! in modified design this should have been done by now, so its an error: 
            if(d_cen_pat_ccar_ip1.eq.0) then
             print *, 'ERROR: was expected to be valid at this stage'
             stop
                !val = 'd_cen_pat_ccar_ip1'//char(0)
                !d_cen_pat_ccar_ip1 = AddDeviceArray(shape(cen_pat_ccar_ip1), size(shape(cen_pat_ccar_ip1)), val)
                !print *, 'received device array pointer: ', d_cen_pat_ccar_ip1
                !print *, 'SetDeviceArray() called for cen_pat_ccar_ip1: ', loc(cen_pat_ccar_ip1)
                !rc = SetDeviceArray(cen_pat_ccar_ip1, shape(cen_pat_ccar_ip1), size(shape(cen_pat_ccar_ip1)), d_cen_pat_ccar_ip1)
                !print *, 'SetDeviceArray() returned: ', rc
            end if

            if(d_I_grid_rhat1.eq.0) then
             print *, 'ERROR: was expected to be valid at this stage'
             stop
                !val = 'd_I_grid_rhat1'//char(0)
                !d_I_grid_rhat1 = AddDeviceArray(shape(I_grid_rhat1), size(shape(I_grid_rhat1)), val)
                !print *, 'received device array pointer: ', d_I_grid_rhat1
                !print *, 'SetDeviceArray() called for I_grid_rhat1: ', loc(I_grid_rhat1)
                !rc = SetDeviceArray(I_grid_rhat1, shape(I_grid_rhat1), size(shape(I_grid_rhat1)), d_I_grid_rhat1)
                !print *, 'SetDeviceArray() returned: ', rc
            end if
        end if

    end if
 
    if( is_cmd_arg_present("--text_outputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if   
    ! in this mode we save all inputs necessary for a stand-alone unit tester:     
    if( is_cmd_arg_present("--save_outputs").and.(req_serialize.eq.1) ) then
        path = 'data/I_grid_rhat1.arr'//char(0)
        !!call SaveArray(I_grid_rhat1, shape(I_grid_rhat1), size(shape(I_grid_rhat1)), path)

        path = 'data/cen_pat_ccar_ip1.arr'//char(0)
        !!call SaveArray(cen_pat_ccar_ip1, shape(cen_pat_ccar_ip1), size(shape(cen_pat_ccar_ip1)), path)
    end if

return
END SUBROUTINE gen_coeff

subroutine iterative_0_phase(l,icol,tempr,tempi, iSize)

USE config_obs

IMPLICIT NONE
    integer icol
    integer i1
    integer :: ip,icolt,io,ioo,ii,i,L, iSize, req_serialize
    real(wp) :: tempr(3,ipb(l):ipe(L),plp(l),plt(l))
    real(wp) ::  tempi(3,ipb(l):ipe(L),plp(l),plt(l))

    integer :: rc
    integer :: GetDeviceArray
    integer :: SetDeviceArray
    integer :: ReshapeDeviceArray
    character(len=128) :: path, val
    integer :: dims_init(2)
    integer :: dims_temp(4)
    integer :: SetDeviceArrayComplex, GetDeviceArrayComplex
    
    req_serialize = is_serialize_stage(0)  
 
    if( is_cmd_arg_present("--text_inputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if   
    ! in this mode we save all inputs necessary for a stand-alone unit tester:     
    if( is_cmd_arg_present("--save_inputs").and.(req_serialize.eq.1) ) then
        path = 'data/Ucar.arr'//char(0)
        call SaveArrayComplex(Ucar, shape(Ucar), size(shape(Ucar)), path)        
    end if
    
    d_Ucar = 0
    ! this stage to be executed on GPU:
    if(is_cmd_arg_present("--gpu0")) then
        call begin_prof_range(3130)
        if((d_Uc.ne.0)) then
            d_Ucar = d_Uc
            print *, '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! d_Ucar = d_Uc !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
        else
            !copy inputs of this satge to GPU: 
            print *, 'calling AddDeviceArrayComplex for Ucar: ', loc(Ucar)
            val = 'd_Ucar'//char(0)
            d_Ucar = AddDeviceArrayComplex(shape(Ucar), size(shape(Ucar)), val)
            print *, 'received device array pointer: ', d_Ucar

            print *, 'SetDeviceArray() called for Ucar: ', loc(Ucar)
            rc = SetDeviceArrayComplex(Ucar, shape(Ucar), size(shape(Ucar)), d_Ucar)
            print *, 'SetDeviceArray() returned: ', rc
        endif
        rc = GetDeviceArrayComplex(Ucar, shape(Ucar), size(shape(Ucar)), d_Ucar)
         
        !allocate output arrays on GPU:
        dims_init = (/3, iSize/)
        dims_temp = (/3, ipe(l) - ipb(l) + 1,plp(l), plt(l)/)

        val = 'd_tempr'//char(0)
        d_tempr = AddDeviceArray(dims_init, size(dims_init), val) 
        !d_tempr = AddDeviceArray(dims_temp, size(dims_temp))
        rc = ReshapeDeviceArray(d_tempr, dims_temp, size(dims_temp))
        print *, "ReshapeDeviceArray() returned"
        print *, 'received device array pointer: ', d_tempr

        val = 'd_tempi'//char(0)
        d_tempi = AddDeviceArray(dims_init, size(dims_init), val)
        !d_tempi = AddDeviceArray(dims_temp, size(dims_temp))
        rc = ReshapeDeviceArray(d_tempi, dims_temp, size(dims_temp))
        print *, "ReshapeDeviceArray() returned"
        print *, 'received device array pointer: ', d_tempi
        !run on GPU:
        call iterative_0_phase_seg_2(d_Ucar, d_tempr, d_tempi, plp, plt, ipb, ipe, iCol, NL)
        !remove stage inputs from GPU:
        
        !call RemoveDeviceArray(d_Ucar)

        !in case next stage is not on GPU, reload the outputs back to host:
        if((is_cmd_arg_present("--gpu1").eqv..FALSE.)) then
            rc = GetDeviceArray(tempr, dims_temp, size(dims_temp), d_tempr)
            print *, 'GetDeviceArray() returned: ', rc
            rc = GetDeviceArray(tempi, dims_temp, size(dims_temp), d_tempi)
            print *, 'GetDeviceArray() returned: ', rc
        end if
        call end_prof_range(3130)
    else 
        call begin_prof_range(3130)
        tempr=0
        tempi=0
!!$acc region
!$acc kernels

        !call test_array_storage(ucar, 0)
        !stop
        do i=1,PLt(l)             
            do ii=1,PLp(L)               
                do ip=ipb(l),ipe(l)          
                    io=(ip-ipb(L))*PL(L)                   ! offset index for L level patch (small patch)
                    tempr(:,ip,ii,i)=real(ucar(:,icol,io+(ii-1)*PLt(L)+i))
                    tempi(:,ip,ii,i)=dimag(ucar(:,icol,io+(ii-1)*PLt(L)+i))
                enddo
            enddo
        enddo
        call end_prof_range(3130)

        if(is_cmd_arg_present("--gpu_loop")) then
            call begin_prof_range(3135)
            !if this stage was done on GPU, i.e. device pointers are null, then no need for the following:
            if(d_tempr.eq.0) then 
                val = 'd_tempr'//char(0)
                d_tempr = AddDeviceArray(shape(tempr), size(shape(tempr)), val)
                !rc = ReshapeDeviceArray(d_tempr, size(shape(tempr)), shape(tempr))
                !print *, 'ReshapeDeviceArray(tempr) returned: ', rc
                print *, 'SetDeviceArray() called for tempr: ', loc(tempr)
                rc = SetDeviceArray(tempr, shape(tempr), size(shape(tempr)), d_tempr)
                print *, 'SetDeviceArray() returned: ', rc
            end if

            if(d_tempi.eq.0) then
                val = 'd_tempi'//char(0)
                d_tempi = AddDeviceArray(shape(tempi), size(shape(tempi)), val)
                !rc = ReshapeDeviceArray(d_tempi, size(shape(tempi)), shape(tempi))
                !print *, 'ReshapeDeviceArray(tempi) returned: ', rc
                print *, 'SetDeviceArray() called for tempi: ', loc(tempi)
                rc = SetDeviceArray(tempi, shape(tempi), size(shape(tempi)), d_tempi)
                print *, 'SetDeviceArray() returned: ', rc
            end if 
            call begin_prof_range(3135)
        end if
    end if


    !call SetTextMode(1)
    !if( is_cmd_arg_present("--gpu0") ) then
    !    val = 'data/ucar_gpu'//char(0)
    !else 
    !    val = 'data/ucar_cpu'//char(0)
    !end if
 
    !call SaveArrayComplex(Ucar, shape(Ucar), size(shape(Ucar)), val)




 
    if( is_cmd_arg_present("--text_outputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if   
    ! in this mode we save all inputs necessary for a stand-alone unit tester:     
    if( is_cmd_arg_present("--save_outputs").and.(req_serialize.eq.1) ) then
        if( is_cmd_arg_present("--gpu0") ) then
            path = 'data/tempr_gpu.arr'//char(0)
        else
            path = 'data/tempr_cpu.arr'//char(0)
        end if
        call SaveArray(tempr, shape(tempr), size(shape(tempr)), path)

        if( is_cmd_arg_present("--gpu0") ) then
            path = 'data/tempi_gpu.arr'//char(0)
        else 
            path = 'data/tempi_cpu.arr'//char(0)
        end if
        call SaveArray(tempi, shape(tempi), size(shape(tempi)), path)
        !stop
    end if
!!$acc end region
!$acc end kernels

    return
end

subroutine iterative_1_phase(l,icol,I_grid_rhat1,cen_pat_ccar_ip1,tempr,tempi)
USE config_obs

IMPLICIT NONE

    integer icol
    integer i1,i2
    integer :: ip,io,ioo,ii,i,L
    complex(wp) :: Expjk
    real(wp) :: Expjk_r,Expjk_i
    real(wp) :: scalC
    real(wp) :: tempr(3,ipb(l):ipe(L),plp(l),plt(l))
    real(wp) :: tempi(3,ipb(l):ipe(L),plp(l),plt(l))
    REAL(wp),DIMENSION(3,plp(0),plt(0),0:nl,2)  :: I_grid_rhat1
    REAL(wp) cen_pat_ccar_ip1(3,nl,1:(4**(NL+1)-1)/3)
    real(wp) tempr1,tempr2,tempr3
    real(wp) tempi1,tempi2,tempi3
    real(wp) tempexp_r1,tempexp_i1
    real(wp) tempexp_r2,tempexp_i2
    real(wp) tempexp_r3,tempexp_i3

    character(len=128) :: fileName, val
    integer elementSize, req_serialize
    integer, dimension(:), allocatable :: dims

    integer :: temp_buffer(0:9)
    real(wp) :: temp_rbuffer(0:9)
    
    integer :: rc
    integer :: GetDeviceArray
    integer :: SetDeviceArray
    integer :: ReshapeDeviceArray
   
    req_serialize = is_serialize_stage_name('1')  
 
    !call test_array_storage(e_f_1r, L)
    if( is_cmd_arg_present("--text_inputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if   
    ! in this mode we save all inputs necessary for a stand-alone unit tester:     
    if( is_cmd_arg_present("--save_inputs").and.(req_serialize.eq.1) ) then
        ! ipb(l), ipe(l), iColt, plp(l-1), plt(l-1)

        write (fileName, "(A10,I1,A4,A1)"), "data/tempr", L, ".arr",char(0)
        call SaveArray(tempr, shape(tempr), size(shape(tempr)), fileName)
        
        write (fileName, "(A10,I1,A4,A1)"), "data/tempi", L, ".arr",char(0)
        call SaveArray(tempi, shape(tempi), size(shape(tempi)), fileName)

        write (fileName, "(A17,I1,A4,A1)"), "data/I_grid_rhat1", L, ".arr",char(0)
        call SaveArray(I_grid_rhat1, shape(I_grid_rhat1), size(shape(I_grid_rhat1)), fileName)

        write (fileName, "(A21,I1,A4,A1)"), "data/cen_pat_ccar_ip1", L, ".arr",char(0)
        call SaveArray(cen_pat_ccar_ip1, shape(cen_pat_ccar_ip1), size(shape(cen_pat_ccar_ip1)), fileName)

        temp_buffer(0) = iCol
        write (fileName, "(A9,I1,A4,A1)"), "data/iCol", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = ipb(L)
        write (fileName, "(A8,I1,A4,A1)"), "data/ipb", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = ipe(L)
        write (fileName, "(A8,I1,A4,A1)"), "data/ipe", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = plp(L)
        temp_buffer(1) = plp(0)
        write (fileName, "(A8,I1,A4,A1)"), "data/plp", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = plt(L)
        temp_buffer(1) = plt(0)
        write (fileName, "(A8,I1,A4,A1)"), "data/plt", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = NL
        write (fileName, "(A7,I1,A4,A1)"), "data/NL", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_rbuffer(0) = k0
        print *, "writing value of k0: ", k0, temp_rbuffer(0) 
        write (fileName, "(A7,I1,A4,A1)"), "data/k0", L, ".arr",char(0)
        call SaveArray(temp_rbuffer, shape(temp_rbuffer), size(shape(temp_rbuffer)), fileName)
    end if
    
    if(is_cmd_arg_present("--gpu1")) then
        if(is_cmd_arg_present("--gpu_loop")) then
          rc = ReshapeDeviceArray(d_tempr, size(shape(tempr)), shape(tempr))
          print *, "ReshapeDeviceArray() returned"
          rc = ReshapeDeviceArray(d_tempi, size(shape(tempi)), shape(tempi))
          print *, "ReshapeDeviceArray() returned"
        else
            if(d_tempr.eq.0) then
                val = 'd_tempr'//char(0)
                d_tempr = AddDeviceArray(shape(tempr), size(shape(tempr)), val)
                print *, 'received device array pointer: ', d_tempr
                print *, 'SetDeviceArray() called for tempr: ', loc(tempr)
                rc = SetDeviceArray(tempr, shape(tempr), size(shape(tempr)), d_tempr)
                print *, 'SetDeviceArray() returned: ', rc
            end if

            if(d_tempi.eq.0) then
                val = 'd_tempi'//char(0)
                d_tempi = AddDeviceArray(shape(tempi), size(shape(tempi)), val)
                print *, 'received device array pointer: ', d_tempi
                print *, 'SetDeviceArray() called for tempi: ', loc(tempi)
                rc = SetDeviceArray(tempi, shape(tempi), size(shape(tempi)), d_tempi)
                print *, 'SetDeviceArray() returned: ', rc
            end if
        end if

        write (*, 1010) d_tempr
        write (*, 1010) d_tempi
        write (*, 1010) d_cen_pat_ccar_ip1
        write (*, 1010) d_I_grid_rhat1 
        print *, ipb(L)
        print *, ipe(L)
        print *, plp(L)
        print *, plt(L)
        print *, plp(0)
        print *, plt(0)
        print *, iCol
        print *, NL
        print *, k0

        1010 FORMAT (Z16)

        call begin_prof_range(3310)
        call phase_removal(d_tempr, d_tempi, d_cen_pat_ccar_ip1, d_I_grid_rhat1, ipb(L), ipe(L), plp(L), plt(L), plp(0), plt(0), iCol, L, NL, k0)
        call end_prof_range(3310)

        if( is_cmd_arg_present("--gpu4").eqv..FALSE. ) then
            print *, 'GetDeviceArray() called for dst: ', loc(tempr)
            rc = GetDeviceArray(tempr, shape(tempr), size(shape(tempr)), d_tempr)
            print *, 'GetDeviceArray() returned: ', rc

            print *, 'GetDeviceArray() called for dst: ', loc(tempi)
            rc = GetDeviceArray(tempi, shape(tempi), size(shape(tempi)), d_tempi)
            print *, 'GetDeviceArray() returned: ', rc
            
            call RemoveDeviceArray(d_tempr);
            print *, 'RemoveDeviceArray() returned: ', rc
            d_tempr = 0
            call RemoveDeviceArray(d_tempi);
            print *, 'RemoveDeviceArray() returned: ', rc
            d_tempi = 0
        end if
    else
        call begin_prof_range(3310)
        !!$acc kernels loop collapse(3) 
        !!$acc region
        !!$acc kernels present(tempr,tempi,I_grid_rhat1,cen_pat_ccar_ip1)
        !$acc kernels present(tempr,tempi,I_grid_rhat1,cen_pat_ccar_ip1)
        do 21 ip=ipb(l),ipe(l)                 ! for all L level patches (small patches)
            do 22 ii=1,PLp(L)                      ! pattern length phi, coarse (L level)
                do 26 i=1,PLt(L)                    ! pattern length theta, coarse (L level)
                    scalC=      I_grid_rhat1(1,ii,i,l,icol)*cen_pat_ccar_ip1(1,l,ip)
                    scalC=scalC+I_grid_rhat1(2,ii,i,l,icol)*cen_pat_ccar_ip1(2,l,ip)
                    scalC=scalC+I_grid_rhat1(3,ii,i,l,icol)*cen_pat_ccar_ip1(3,l,ip)
                    scalC=k0*scalC

                    Expjk_r=COS(scalC)
                    Expjk_i=-SIN(scalC)
                    tempr1=tempr(1,ip,ii,i)
                    tempr2=tempr(2,ip,ii,i)
                    tempr3=tempr(3,ip,ii,i)
                    tempi1=tempi(1,ip,ii,i)
                    tempi2=tempi(2,ip,ii,i)
                    tempi3=tempi(3,ip,ii,i)
                    tempexp_r1=tempr1*expjk_r-tempi1*expjk_i
                    tempexp_r2=tempr2*expjk_r-tempi2*expjk_i
                    tempexp_r3=tempr3*expjk_r-tempi3*expjk_i
                    tempexp_i1=tempr1*expjk_i+tempi1*expjk_r
                    tempexp_i2=tempr2*expjk_i+tempi2*expjk_r
                    tempexp_i3=tempr3*expjk_i+tempi3*expjk_r
                    tempr(1,ip,ii,i)=tempexp_r1
                    tempr(2,ip,ii,i)=tempexp_r2
                    tempr(3,ip,ii,i)=tempexp_r3
                    tempi(1,ip,ii,i)=tempexp_i1
                    tempi(2,ip,ii,i)=tempexp_i2
                    tempi(3,ip,ii,i)=tempexp_i3


                    !tempr(1,ip,ii,i) = I_grid_rhat1(1,ii,i,l,icol)
                    !tempr(2,ip,ii,i) = I_grid_rhat1(2,ii,i,l,icol)
                    !tempr(3,ip,ii,i) = I_grid_rhat1(3,ii,i,l,icol)

                    !tempi(1,ip,ii,i) = cen_pat_ccar_ip1(1,l,ip)
                    !tempi(2,ip,ii,i) = cen_pat_ccar_ip1(2,l,ip)
                    !tempi(3,ip,ii,i) = cen_pat_ccar_ip1(3,l,ip)
    26          continue
    22      continue
    21  continue
        call end_prof_range(3310)
    !!$acc end region
    !$acc end kernels
    end if

    if( is_cmd_arg_present("--text_outputs").and.(is_cmd_arg_present("--gpu4").eqv..FALSE.) ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if   

    if( is_cmd_arg_present("--save_outputs").and.(req_serialize.eq.1)) then
        write (fileName, "(A14,I1,A4,A1)"), "data/tempr_out", L, ".arr",char(0)
        call SaveArray(tempr, shape(tempr), size(shape(tempr)), fileName)
        
        write (fileName, "(A14,I1,A4,A1)"), "data/tempi_out", L, ".arr",char(0)
        call SaveArray(tempi, shape(tempi), size(shape(tempi)), fileName)
    end if

return
end

!function is_serialize_stage(curr_stage) result(rc)
!!IMPLICIT NONE
!    integer :: curr_stage
!    integer :: rc
!    integer :: req_stage
!    character(len=128) :: cmdVal 
!
!    rc = 0
!    req_stage = -1
!    
!    req_stage = get_cmd_arg_val("--stage", cmdVal)
!    read(cmdVal,*) req_stage
!
!    if( req_stage.eq.curr_stage ) then
!        print *, "requested stage is", curr_stage
!        rc = 1
!    end if
!
!    return
!    
!end function

subroutine iterative_4_phase_acc(l,e_f_1r,e_f_1i,tempr,tempi)
    USE config_obs
    USE UnitTestUtilsDecl

    IMPLICIT NONE
    integer i1,i2
    integer :: ip,io,ioo,ii,i,L
    real(wp) :: tempr(3,ipb(l):ipe(L),plp(l),plt(l))
    real(wp) :: tempi(3,ipb(l):ipe(L),plp(l),plt(l))

    real(wp)   e_f_1r(3,plp(l-1),plt(l-1),ipb(l):(ipe(l)))
    real(wp)   e_f_1i(3,plp(l-1),plt(l-1),ipb(l):(ipe(l)))
    real(wp), dimension(3,(-P+1):PLp(0)+P,PLt(0)) :: E_Fr
    real(wp), dimension(3,(-P+1):PLp(0)+P,PLt(0)) :: E_Fi
    real(wp) tempr1(3,20000,20000)
    real(wp) tempi1(3,20000,20000)
    integer :: mP, req_serialize

    character(len=128) :: fileName, val
    integer :: temp_buffer(0:9)
    real(wp) :: temp_rbuffer(0:9)

    integer*8 :: d_e_f_1r_out, d_e_f_1i_out!, d_e_f_1r_in, d_e_f_1i_in 
    integer :: dims(4)
    integer :: rc, tile_size, thread_factor
    integer :: GetDeviceArray
    integer :: SetDeviceArray
    

    !call read_cmd_line()

    req_serialize = is_serialize_stage(4)
    
    if( is_cmd_arg_present("--text_inputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if   
    print *, "req_serialize: ", req_serialize
    ! in this mode we save all inputs necessary for a stand-alone unit tester:     
    if( is_cmd_arg_present("--save_inputs").and.(req_serialize.eq.1) ) then
        ! ipb(l), ipe(l), iColt, plp(l-1), plt(l-1)

        write (fileName, "(A10,I1,A4,A1)"), "data/tempr", L, ".arr",char(0)
        call SaveArray(tempr, shape(tempr), size(shape(tempr)), fileName)
        
        write (fileName, "(A10,I1,A4,A1)"), "data/tempi", L, ".arr",char(0)
        call SaveArray(tempi, shape(tempi), size(shape(tempi)), fileName)

        write (fileName, "(A7,I1,A4,A1)"), "data/CC", L, ".arr",char(0)
        call SaveArray(CC, shape(CC), size(shape(CC)), fileName)

        temp_buffer(0) = P
        write (fileName, "(A6,I1,A4,A1)"), "data/P", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = P1
        write (fileName, "(A7,I1,A4,A1)"), "data/P1", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = ipb(L)
        write (fileName, "(A8,I1,A4,A1)"), "data/ipb", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = ipe(L)
        write (fileName, "(A8,I1,A4,A1)"), "data/ipe", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = plp(L)
        write (fileName, "(A8,I1,A4,A1)"), "data/plp", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = plt(L)
        write (fileName, "(A8,I1,A4,A1)"), "data/plt", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = plp(L-1)
        write (fileName, "(A10,I1,A4,A1)"), "data/plpm1", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = plt(L-1)
        write (fileName, "(A10,I1,A4,A1)"), "data/pltm1", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = 16
        write (fileName, "(A14,I1,A4,A1)"), "data/tile_size", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = 8
        write (fileName, "(A18,I1,A4,A1)"), "data/thread_factor", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)
    end if
    if( is_cmd_arg_present("--gpu4") ) then
        if(is_cmd_arg_present("--gpu1").eqv..FALSE.) then
            val = 'd_tempr'//char(0)
            d_tempr = 0
            d_tempr = AddDeviceArray(shape(tempr), size(shape(tempr)), val)
            print *, 'received device array pointer: ', d_tempr
            print *, 'SetDeviceArray() called for tempr: ', loc(tempr)
            rc = SetDeviceArray(tempr, shape(tempr), size(shape(tempr)), d_tempr)
            print *, 'SetDeviceArray() returned: ', rc

            val = 'd_tempi'//char(0)
            d_tempi = 0
            d_tempi = AddDeviceArray(shape(tempi), size(shape(tempi)), val)
            print *, 'received device array pointer: ', d_tempi
            print *, 'SetDeviceArray() called for tempi: ', loc(tempi)
            rc = SetDeviceArray(tempi, shape(tempi), size(shape(tempi)), d_tempi)
            print *, 'SetDeviceArray() returned: ', rc
        end if
        
        tile_size = 16
        thread_factor = 8

        dims = shape(e_f_1r)
        dims(2) = dims(2) + 4
        dims(3) = dims(3) + 4

        d_e_f_1r_in = 0
        if( d_e_f_1r_in.eq.0 ) then 
            val = 'd_e_f_1r_in'//char(0)
            d_e_f_1r_in = AddDeviceArray(dims, size(dims), val)
            print *, 'received device array pointer: ', d_e_f_1r_in
        end if

        d_e_f_1i_in = 0
        if( d_e_f_1i_in.eq.0 ) then 
            val = 'd_e_f_1i_in'//char(0)
            d_e_f_1i_in = AddDeviceArray(dims, size(dims), val)
            print *, 'received device array pointer: ', d_e_f_1i_in
        end if

        if( d_e_f_1r_out.ne.0 ) then 
             call RemoveDeviceArray(d_e_f_1r_out)
        end if
        val = 'd_e_f_1r_out'//char(0)
        d_e_f_1r_out = 0
        d_e_f_1r_out = AddDeviceArray(dims, size(dims), val)
        print *, 'received device array pointer: ', d_e_f_1r_out        

        if( d_e_f_1i_out.ne.0 ) then 
             call RemoveDeviceArray(d_e_f_1i_out)
        end if
        val = 'd_e_f_1i_out'//char(0)
        d_e_f_1i_out = 0
        d_e_f_1i_out = AddDeviceArray(dims, size(dims), val)
        print *, 'received device array pointer: ', d_e_f_1i_out        

        write (*, 1010) d_tempr
        write (*, 1010) d_tempi
        write (*, 1010) d_e_f_1r_in
        write (*, 1010) d_e_f_1i_in
        write (*, 1010) d_e_f_1r_out
        write (*, 1010) d_e_f_1i_out
        print *, P
        print *, P1
        print *, ipb(L)
        print *, ipe(L)
        print *, plp(L)
        print *, plt(L)
        print *, plp(L-1)
        print *, plt(L-1)
        print *, tile_size
        print *, thread_factor
        print *, CC

        1010 FORMAT (Z16)

        call begin_prof_range(3320)
        call iterative_4_phase_host_rt(d_tempr, d_e_f_1r_out, d_e_f_1r_in, CC, P, P1, ipb(L), ipe(L), plp(L), plt(L), plp(L-1), plt(L-1), tile_size, thread_factor)
        call iterative_4_phase_host_rt(d_tempi, d_e_f_1i_out, d_e_f_1i_in, CC, P, P1, ipb(L), ipe(L), plp(L), plt(L), plp(L-1), plt(L-1), tile_size, thread_factor)
        call end_prof_range(3320)
        
        d_e_f_1r = d_e_f_1r_out
        d_e_f_1i = d_e_f_1i_out
        
        call RemoveDeviceArray(d_e_f_1r_in)
        call RemoveDeviceArray(d_e_f_1i_in)
        d_e_f_1r_in = 0
        d_e_f_1i_in = 0
        
        if( is_cmd_arg_present("--gpu5").eqv..FALSE.) then
            call RemoveDeviceArray(d_tempr)
            call RemoveDeviceArray(d_tempi)

            print *, 'GetDeviceArray() called for dst: ', loc(e_f_1r)
            rc = GetDeviceArray(e_f_1r, shape(e_f_1r), size(shape(e_f_1r)), d_e_f_1r_out)
            print *, 'GetDeviceArray() returned: ', rc

            print *, 'GetDeviceArray() called for dst: ', loc(e_f_1i)
            rc = GetDeviceArray(e_f_1i, shape(e_f_1i), size(shape(e_f_1i)), d_e_f_1i_out)
            print *, 'GetDeviceArray() returned: ', rc
            
            !call RemoveDeviceArray(d_e_f_1r_out)
            !call RemoveDeviceArray(d_e_f_1i_out)
        end if
    else
        call begin_prof_range(3320)
        e_f_1r=0
        e_f_1i=0
        do 2110 ip=ipb(L),ipe(L)                  ! for all L level patches (small patches)
            do  ii=1,PLp(L)                      ! pattern length phi, coarse (L level)
                do  i=1,PLt(L)                      ! pattern length phi, coarse (L level)
                    tempr1(:,ii,i)=tempr(:,ip,ii,i)
                    tempi1(:,ii,i)=tempi(:,ip,ii,i)
                enddo
            enddo

            ! in transition from level L to L-1, the grid dimensions change as foolows:
            ! PLp(L-1) = ((PLp(L) * 2) - 5)
            ! can we depend on this?
                                                                                                                    
                                                                                                                        ! indexing examples following for PLp = 1000 ,PLt = 1000:
            do 221 ii=1,PLp(L)                      ! pattern length phi, coarse (L level)                          ii: 1, 2, 3, ... , 1000
                i1=(ii-P1)*2-1                          ! Corresponding row, level L-1 (phi, fine)                  i1: -1, 1, 3, ... , 1997 --- correct? according to this, it crosses the next level bounds (see above) 
                do 27 i=(P1+1),(PLt(L)-P1)              ! along theta column, coarse                                i : 2, 3, 4, ... , 999
                    i2=(i-P1)*2-1                          ! Corresponding column, level L-1 (theta, fine, odd)     i2: 1, 3, 5, ..., 1995
                    E_Fr(:,i1,i2)=tempr1(:,ii,i)! No Interpolation ODD points
                    E_Fi(:,i1,i2)=tempi1(:,ii,i)! No Interpolation ODD points
        27      continue

                do 28 i=(P1+1),(PLt(L)-P1-1)            ! along theta,coarse (L level)                              i : 2, 3, 4, ... , 998
                    i2=(i-P1)*2                            ! along theta,fine, even columns                         i2: 2, 4, 6, ... , 1994
                    E_Fr(:,i1,i2)=0                           ! Initialize
                    E_Fi(:,i1,i2)=0                           ! Initialize
                    do 29 mP=-P1,P
                        E_Fr(:,i1,i2)=E_Fr(:,i1,i2)+CC(mP)*tempr1(:,ii,i+mp)
                        E_Fi(:,i1,i2)=E_Fi(:,i1,i2)+CC(mP)*tempi1(:,ii,i+mp)
    29              continue
    28          continue

    221     continue      ! Phi - Row loop

            do 34 i=1,PLt(L-1)                        ! Theta - Column loop                                         i : 1, 2, 3, ... , 1995
                do 35 ii=1,(PLp(L-1)-1),2                ! Phi - ODD Row loop                                       ii: 1, 3, 5, ... , 1993 b
                    E_Fr(:,ii+1,i)=0                           ! Initialize EVEN phi points                 (ii+1)  i1: 2, 4, 6, ... , 1994     
                    E_Fi(:,ii+1,i)=0                           ! Initialize EVEN phi points                 (i)     i2: 1, 2, 3, ... , 1995
                    do 32 mP=-P1,P                                                                      !           mp: -1, 0, 1, 2
                        E_Fr(:,ii+1,i)=E_Fr(:,ii+1,i)+CC(mP)*E_Fr(:,ii+2*mP,i) ! Interpolation EVEN points  
                        E_Fi(:,ii+1,i)=E_Fi(:,ii+1,i)+CC(mP)*E_Fi(:,ii+2*mP,i) ! Interpolation EVEN points
    32              continue
    35          continue       ! Phi - ODD Row loop
    34      continue       ! Theta - Column loop

            do i=1,PLt(L-1)                          ! pattern lengt
                do  ii=1,PLp(L-1)                          ! pattern length
                    E_F_1r(:,ii,i,ip)=E_Fr(:,ii,i)
                    E_F_1i(:,ii,i,ip)=E_Fi(:,ii,i)
                enddo
            enddo

2110    continue        !subdomains
        call end_prof_range(3320)
    end if

    ! in this mode we save all outputs necessary for comparison to the results of a stand-alone 
    ! unit-tester:
    if( is_cmd_arg_present("--text_outputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if   

    if( (is_cmd_arg_present("--save_outputs").and.(req_serialize.eq.1)).eqv..TRUE. ) then !.OR.(is_cmd_arg_present("--gpu4").eqv..TRUE..AND.is_cmd_arg_present("--gpu5").eqv..TRUE.) ) then
        dims = shape(e_f_1r)
        !dims(4) = dims(4) + 4
        
        if( is_cmd_arg_present("--gpu4") ) then
            print *, 'GetDeviceArray() called for dst: ', loc(e_f_1r)
            !rc = GetDeviceArray(e_f_1r, dims, size(dims), d_e_f_1r_out)
            rc = GetDeviceArray(e_f_1r, shape(e_f_1r), size(shape(e_f_1r)), d_e_f_1r_out)
            print *, 'GetDeviceArray() returned: ', rc

            print *, 'GetDeviceArray() called for dst: ', loc(e_f_1i)
            !rc = GetDeviceArray(e_f_1i, dims, size(dims), d_e_f_1i_out)
            rc = GetDeviceArray(e_f_1i, shape(e_f_1i), size(shape(e_f_1i)), d_e_f_1i_out)
            print *, 'GetDeviceArray() returned: ', rc
        end if
        
        write(val, *) L

        !if( is_cmd_arg_present("--save_outputs").and.(req_serialize.eq.1) ) then
            !write (fileName, "(A11,I1,A4,A1)"), "data/e_f_1r", L, ".arr",char(0)
            if( is_cmd_arg_present("--gpu4") ) then
                write (fileName, "(A15,I1,A4,A1)"), "data/e_f_1r_gpu", L, ".arr",char(0)
                !fileName = 'data/e_f_1r_gpu'//val//'.arr'//char(0)
                print *, '--------------------------------------------------------------------------'
                print *, fileName
                print *, '--------------------------------------------------------------------------'
            else
                write (fileName, "(A15,I1,A4,A1)"), "data/e_f_1r_cpu", L, ".arr",char(0)
                !fileName = 'data/e_f_1r_cpu'//val//'.arr'//char(0)
            end if
            call SaveArray(e_f_1r, dims, size(dims), fileName)
            
            !write (fileName, "(A11,I1,A4,A1)"), "data/e_f_1i", L, ".arr",char(0)
            if( is_cmd_arg_present("--gpu4") ) then
                write (fileName, "(A15,I1,A4,A1)"), "data/e_f_1i_gpu", L, ".arr",char(0)
                !fileName = 'data/e_f_1i_gpu'//val//'.arr'//char(0)
            else
                write (fileName, "(A15,I1,A4,A1)"), "data/e_f_1i_cpu", L, ".arr",char(0)
                !fileName = 'data/e_f_1i_cpu'//val//'.arr'//char(0)
            end if
            call SaveArray(e_f_1i, dims, size(dims), fileName)
        !end if
    end if
        
    if( is_cmd_arg_present("--gpu4").and.(is_cmd_arg_present("--gpu5").eqv..FALSE.)) then
        call RemoveDeviceArray(d_e_f_1r_out)
        call RemoveDeviceArray(d_e_f_1i_out)
    end if
   
    return
end

subroutine iterative_4_phase(l,e_f_1r,e_f_1i,tempr,tempi)
        USE config_obs

        IMPLICIT NONE
        integer i1,i2
        integer :: ip,io,ioo,ii,i,L
        real(wp) :: tempr(3,ipb(l):ipe(L),plp(l),plt(l))
        real(wp) :: tempi(3,ipb(l):ipe(L),plp(l),plt(l))

        real(wp)   e_f_1r(3,plp(l-1),plt(l-1),ipb(l):ipe(l))
        real(wp)   e_f_1i(3,plp(l-1),plt(l-1),ipb(l):ipe(l))
        real(wp), dimension(3,(-P+1):PLp(0)+P,PLt(0)) :: E_Fr
        real(wp), dimension(3,(-P+1):PLp(0)+P,PLt(0)) :: E_Fi
        integer :: mP

        e_f_1r=0
        e_f_1i=0
        !call iterative_4_phase_host(p,p1,cc, 1, ipe(l) - ipb(l) + 1,plp(l),plt(l),plp(l-1),plt(l-1),e_f_1r,tempr)
        !call iterative_4_phase_host(p,p1,cc, 1, ipe(l) - ipb(l) + 1,plp(l),plt(l),plp(l-1),plt(l-1),e_f_1i,tempi)

        return
end



! ----------------------------------------------------------------------------------------------------------------------------
! demonstration of the unit-testing utillities library:
! ----------------------------------------------------------------------------------------------------------------------------

subroutine test_array_storage(grid1, levelIndex)
use UnitTestUtilsDecl
use config_obs

!interface CmpArray
!function CmpArray(lhs, rhs, lDims, rDims, nlDims, nrDims) result(rcmp)
!    IMPLICIT NONE
!    integer :: rcmp
!    integer :: nlDims
!    integer :: nrDims
!    integer :: lDims(nlDims)
!    integer :: rDims(nrDims)
!    real*8 :: lhs(product(lDims))
!    real*8 :: rhs(product(rDims))
!end function
!end interface
    !IMPLICIT NONE
    character(len = 128) :: fileName, path, val
    complex(wp), dimension(:,:,:) :: grid1
    complex(wp), dimension(:,:,:), allocatable :: grid2
    complex(wp), dimension(:,:,:), allocatable :: grid3
    real*8 :: tolerance
    integer, dimension(:), allocatable :: dims
    integer :: elementSize, levelIndex, allocStat, rc
    integer*8 :: devArr
    integer :: shape1(3), i, k, l, diffCount, itrCount
    integer :: CmpArray

    call SetTextMode(0)

    ! we prepare the file path:
    write (fileName, "(A10,I1,A4,A1)"), "data/grid1", levelIndex, ".arr",char(0)
    path = fileName//char(0)
    
    ! for test purposes only, to be compared with what we load from storage later: 
    print *, "dimensions of grid1: (", size(shape(grid1)), ")", shape(grid1)
    
    devArr = 0
    val = 'devArr'//char(0)
    devArr = AddDeviceArrayComplex(shape(grid1), size(shape(grid1)), val)
    print *, 'received device array pointer: ', devArr   
   
    print *, 'SetDeviceArray() called for src: ', loc(grid1) 
    rc = SetDeviceArrayComplex(grid1, shape(grid1), size(shape(grid1)), devArr)    
    print *, 'SetDeviceArray() returned: ', rc

    ! store the array at the path given above:
    call SaveArrayComplex(grid1, shape(grid1), size(shape(grid1)), path)
    
    ! a program using this library will usualy first need to know the dimensions of the array to be read from storage:
    call Queryarray(elementSize, dims, path)
    
    ! it would then allocate local storage, as unfortunately FORTRAN 95 offers no simple
    ALLOCATE(grid2(dims(1), dims(2), dims(3)), STAT=allocStat)

    ! for debug only:
    print *, "allocating with shape: ", dims, " return code: ", allocStat
    ALLOCATE(grid3(dims(1), dims(2), dims(3)), STAT=allocStat)
    
    ! for debug only:
    print *, "allocating with shape: ", dims, " return code: ", allocStat

    print *, 'GetDeviceArray() called for dst: ', loc(grid3) 
    rc = GetDeviceArrayComplex(grid3, shape(grid3), size(shape(grid3)), devArr)
    print *, 'GetDeviceArray() returned: ', rc
    
    ! read the array from storage 
    call LoadArrayComplex(grid2, dims, size(dims), path)
    
    if( is_cmd_arg_present("--insert_error")) grid2(11, 1, 3) = grid2(11, 1, 3) - 0.001
    if( is_cmd_arg_present("--insert_error")) grid2(11, 2, 3) = grid2(11, 2, 3) - 0.001
    if( is_cmd_arg_present("--insert_error")) grid2(11, 3, 3) = grid2(11, 3, 3) - 0.001

    ! path for debug duplicate, see below:
    write (fileName, "(A10,I1,A4,A1)"), "data/grid2", levelIndex, ".arr",char(0)
    path = fileName//char(0)
    
    ! testing only - comparison of the source array with its copy loaded from storage:
    print *, "dimensions of grid2: ", shape(grid2)
    if(sum(abs(grid1 - grid3)).ne.0) then
        print *, "ERROR: arrays not equal in x. diff is: ", sum(abs(grid1 - grid3))
    else
        print *, "SUCCESS"
    endif

    !if(sum(abs(grid1(:,:)%yy - grid3(:, :)%yy)).ne.0) then
    !    print *, "ERROR: arrays not equal in y. diff is: ", sum(abs(grid1(:, :)%yy - grid3(:, :)%yy))
    !else
    !    print *, "SUCCESS"
    !endif

    !if(sum(abs(grid1(:,:)%zz - grid3(:, :)%zz)).ne.0) then
    !    print *, "ERROR: arrays not equal in z. diff is: ", sum(abs(grid1(:, :)%zz - grid3(:, :)%zz))
    !else
    !    print *, "SUCCESS"
    !endif

    shape1 = shape(grid1)
    !li = shape(e_f_1r)(4)
    !lj = shape(e_f_1r)(3)
    !lk = shape(e_f_1r)(2)
    !ll = shape(e_f_1r)(1)
    diffCount = 0
    itrCount = 0
    zeroCount = 0  
    zeroCountInc = 0
        do i=1, shape1(3)   
            do k=1, shape1(2)
                do l=1, shape1(1)
                    itrCount = itrCount + 1
                    if( grid1(l, k, i).eq.0) zeroCount = zeroCount + zeroCountInc
                    if((grid1(l, k, i) - grid3(l, k, i)).ne.0) then 
                        diffCount = diffCount + 1
                        zeroCountInc = 1
                        if(diffCount.lt.100) then
                            print *, "difference ", diffCount, " at element ", itrCount, " (",l,k,i,") : ", grid1(l, k, i), "/", grid3(l, k, i)
                        end if
                    end if
                    if(mod(itrCount, 1000).eq.1) grid3(k, l, i) = grid1(k, l, i) * 1.0001
                    
                    !if( grid1(l, k)%yy.eq.0) zeroCount = zeroCount + zeroCountInc
                    !if((grid1(l, k)%yy - grid3(l, k)%yy).ne.0) then 
                    !    diffCount = diffCount + 1
                    !    zeroCountInc = 1
                    !    if(diffCount.lt.100) then
                    !        print *, "difference ", diffCount, " at element ", itrCount, " (",l,k,") : ", grid1(l, k)%yy, "/", grid3(l, k)%yy
                    !    end if
                    !end if
                    !if(mod(itrCount, 1000).eq.1) grid3(l, k)%yy = grid1(l, k)%yy * 1.0001
                    
                    !if( grid1(l, k)%zz.eq.0) zeroCount = zeroCount + zeroCountInc
                    !if((grid1(l, k)%zz - grid3(l, k)%zz).ne.0) then 
                    !    diffCount = diffCount + 1
                    !    zeroCountInc = 1
                    !    if(diffCount.lt.100) then
                    !        print *, "difference ", diffCount, " at element ", itrCount, " (",l,k,") : ", grid1(l, k)%zz, "/", grid3(l, k)%zz
                    !    end if
                    !end if
                    !if(mod(itrCount, 1000).eq.1) grid3(l, k)%zz = grid1(l, k)%zz * 1.0001
                end do
            end do
        end do
    print *, "ERRORS FOUND: ", diffCount, "/", zeroCount, "/", product(shape1)

    print *, 'current tolerance: ', GetTolerance()
    tolerance = 0.00001
    call SetTolerance(tolerance)

    rc = CmpArray(grid1, grid3, shape(grid1), shape(grid3), size(shape(grid1)), size(shape(grid3)))
    print *, 'current tolerance: ', GetTolerance()
    print *, 'diff count: ', GetDiffCount()
    print *, 'first diff: ', GetFirstDiff() 
    print *, 'CmpArray returned: ', rc
    ! more testing, this is not necessary in realtime. we write what we loaded,
    ! in order to compare using file diff.  
    call SaveArrayComplex(grid2, shape(grid2), size(shape(grid2)), path)

    if(devArr.ne.0) then
        call RemoveDeviceArray(devArr)
        print *, 'devArr deallocated'
    end if

end subroutine




subroutine iterative_5_phase(l,icolt,I_grid_rhat1,cen_pat_ccar_ip1,e_f_1r,e_f_1i,tempr,tempi,dt10)
USE config_obs
USE UnitTestUtilsDecl

    IMPLICIT NONE
    integer :: ill,ill1,ill2
    integer ip1,ip2
    integer :: ip,icolt,io,ioo,ii,i,L

    real(wp)   e_f_1r(3,plp(l-1),plt(l-1),ipb(l):(ipe(l) + 1))
    real(wp)   e_f_1i(3,plp(l-1),plt(l-1),ipb(l):(ipe(l) + 1))
    real(wp) :: tempr(3,(ipe(l)-ipb(l)+1)/4,plp(l-1),plt(l-1))
    real(wp) :: tempi(3,(ipe(l)-ipb(l)+1)/4,plp(l-1),plt(l-1))
    real(wp) cen_pat_ccar_ip1(3,nl,1:(4**(NL+1)-1)/3)
    real(wp) I_grid_rhat1(3,PLp(0),PLt(0),0:nl,2)
    complex(wp) :: Expjk
    real(wp) :: scalF
    integer im1
    real(wp) tempr1,tempi1
    real(wp) tempr2,tempi2
    real(wp) tempr3,tempi3
    real(wp) expjk_r,expjk_i
    real(wp) temp_r1,temp_i1,e_f_1_r1,e_f_1_i1
    real(wp) temp_r2,temp_i2,e_f_1_r2,e_f_1_i2
    real(wp) temp_r3,temp_i3,e_f_1_r3,e_f_1_i3
    real(WP) :: T0,T1
    real(WP) :: dt10
    integer ipb1(10000)
    integer ipe1(10000),lll
    real(wp), dimension(:,:,:,:), allocatable :: tempr_t
    real(wp), dimension(:,:,:,:), allocatable :: tempi_t

    character(len=128) :: fileName, val
    integer elementSize, req_serialize, rc
    integer, dimension(:), allocatable :: dims

    integer :: temp_buffer(0:9)
    real(wp) :: temp_rbuffer(0:9)

    integer :: GetDeviceArray
    integer :: SetDeviceArray
    integer*8 :: d_tempr_in, d_tempi_in, d_tempr_out, d_tempi_out  

    allocate(tempr_t(3, plp(l-1), plt(l-1), (ipe(l) - ipb(l) + 1) / 4))
    allocate(tempi_t(3, plp(l-1), plt(l-1), (ipe(l) - ipb(l) + 1) / 4))
    
    req_serialize = is_serialize_stage(5)  
 
    !call test_array_storage(e_f_1r, L)
    if( is_cmd_arg_present("--text_inputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if   
    ! in this mode we save all inputs necessary for a stand-alone unit tester:     

            !call SLEEP(2)

    if( is_cmd_arg_present("--save_inputs").and.(req_serialize.eq.1) ) then
        ! ipb(l), ipe(l), iColt, plp(l-1), plt(l-1)

        if( (is_cmd_arg_present("--gpu4").eqv..TRUE.) ) then
            print *, 'GetDeviceArray() called for dst: ', loc(e_f_1r)
            rc = GetDeviceArray(e_f_1r, shape(e_f_1r), size(shape(e_f_1r)), d_e_f_1r)
            print *, 'GetDeviceArray() returned: ', rc

            print *, 'GetDeviceArray() called for dst: ', loc(e_f_1i)
            rc = GetDeviceArray(e_f_1i, shape(e_f_1i), size(shape(e_f_1i)), d_e_f_1i)
            print *, 'GetDeviceArray() returned: ', rc
            
        end if

        write (fileName, "(A11,I1,A4,A1)"), "data/e_f_1r", L, ".arr",char(0)
        call SaveArray(e_f_1r, shape(e_f_1r), size(shape(e_f_1r)), fileName)
        
        write (fileName, "(A11,I1,A4,A1)"), "data/e_f_1i", L, ".arr",char(0)
        call SaveArray(e_f_1i, shape(e_f_1i), size(shape(e_f_1i)), fileName)

        write (fileName, "(A17,I1,A4,A1)"), "data/I_grid_rhat1", L, ".arr",char(0)
        call SaveArray(I_grid_rhat1, shape(I_grid_rhat1), size(shape(I_grid_rhat1)), fileName)

        write (fileName, "(A21,I1,A4,A1)"), "data/cen_pat_ccar_ip1", L, ".arr",char(0)
        call SaveArray(cen_pat_ccar_ip1, shape(cen_pat_ccar_ip1), size(shape(cen_pat_ccar_ip1)), fileName)

        temp_buffer(0) = iColt
        write (fileName, "(A10,I1,A4,A1)"), "data/iColt", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = ipb(L)
        write (fileName, "(A8,I1,A4,A1)"), "data/ipb", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = ipe(L)
        write (fileName, "(A8,I1,A4,A1)"), "data/ipe", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = plp(L-1)
        temp_buffer(1) = plp(0)
        write (fileName, "(A8,I1,A4,A1)"), "data/plp", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = plt(L-1)
        temp_buffer(1) = plt(0)
        write (fileName, "(A8,I1,A4,A1)"), "data/plt", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_buffer(0) = NL
        write (fileName, "(A7,I1,A4,A1)"), "data/NL", L, ".arr",char(0)
        call SaveArrayInt(temp_buffer, shape(temp_buffer), size(shape(temp_buffer)), fileName)

        temp_rbuffer(0) = k0
        print *, "writing value of k0: ", k0, temp_rbuffer(0) 
        write (fileName, "(A7,I1,A4,A1)"), "data/k0", L, ".arr",char(0)
        call SaveArray(temp_rbuffer, shape(temp_rbuffer), size(shape(temp_rbuffer)), fileName)
    end if

    if(is_cmd_arg_present("--test_inputs")) then
        write (fileName, "(A11,I1,A4,A1)"), "data/e_f_1r", L, ".arr",char(0)
        call QueryArray(elementSize, dims, fileName)
        !print *, "input matix read from ", trim(fileName), " with dimensions: ", dims
    end if

    if( is_cmd_arg_present("--gpu5") ) then
        if( d_tempr.ne.0 ) then 
            call RemoveDeviceArray(d_tempr)
            d_tempr = 0
        end if
        
        if( d_tempi.ne.0 ) then
            call RemoveDeviceArray(d_tempi)
            d_tempi = 0
        end if
        
        if( d_e_f_1r.eq.0 ) then
            val = 'd_e_f_1r'//char(0)
            d_e_f_1r = AddDeviceArray(shape(e_f_1r), size(shape(e_f_1r)), val)
            print *, 'received device array pointer: ', d_e_f_1r
            print *, 'SetDeviceArray() called for e_f_1r: ', loc(e_f_1r)
            rc = SetDeviceArray(e_f_1r, shape(e_f_1r), size(shape(e_f_1r)), d_e_f_1r, val)
            print *, 'SetDeviceArray() returned: ', rc
        end if
        
        if( d_e_f_1i.eq.0 ) then 
            val = 'd_e_f_1i'//char(0)
            d_e_f_1i = AddDeviceArray(shape(e_f_1i), size(shape(e_f_1i)), val)
            print *, 'received device array pointer: ', d_e_f_1i
            print *, 'SetDeviceArray() called for e_f_1i: ', loc(e_f_1i)
            rc = SetDeviceArray(e_f_1i, shape(e_f_1i), size(shape(e_f_1i)), d_e_f_1i)
            print *, 'SetDeviceArray() returned: ', rc
        end if
        
        ! according to modified design, the following 2 matrices must be present from preparation stage 
        ! as long as at least one of the stages is 1, 4, 5 is done on GPU:
        if( d_cen_pat_ccar_ip1.eq.0 ) then
             print *, 'ERROR: was expected to be valid at this stage'
             stop
        !    val = 'd_cen_pat_ccar_ip1'//char(0)
        !    d_cen_pat_ccar_ip1 = AddDeviceArray(shape(cen_pat_ccar_ip1), size(shape(cen_pat_ccar_ip1)), val)
        !    print *, 'received device array pointer: ', d_cen_pat_ccar_ip1
        !    print *, 'SetDeviceArray() called for cen_pat_ccar_ip1: ', loc(cen_pat_ccar_ip1)
        !    rc = SetDeviceArray(cen_pat_ccar_ip1, shape(cen_pat_ccar_ip1), size(shape(cen_pat_ccar_ip1)), d_cen_pat_ccar_ip1)
        !    print *, 'SetDeviceArray() returned: ', rc
        end if
        
        if( d_I_grid_rhat1.eq.0 ) then 
             print *, 'ERROR: was expected to be valid at this stage'
             stop
        !    val = 'd_I_grid_rhat1'//char(0)
        !    d_I_grid_rhat1 = AddDeviceArray(shape(I_grid_rhat1), size(shape(I_grid_rhat1)), val)
        !    print *, 'received device array pointer: ', d_I_grid_rhat1
        !    print *, 'SetDeviceArray() called for I_grid_rhat1: ', loc(I_grid_rhat1)
        !    rc = SetDeviceArray(I_grid_rhat1, shape(I_grid_rhat1), size(shape(I_grid_rhat1)), d_I_grid_rhat1)
        !    print *, 'SetDeviceArray() returned: ', rc
        end if

        d_tempr_in = 0
        val = 'd_tempr_in'//char(0)
        d_tempr_in = AddDeviceArray(shape(tempr), size(shape(tempr)), val)
        print *, 'received device array pointer: ', d_tempr_in

        d_tempi_in = 0
        val = 'd_tempi_in'//char(0)
        d_tempi_in = AddDeviceArray(shape(tempi), size(shape(tempi)), val)
        print *, 'received device array pointer: ', d_tempi_in

        d_tempr_out = 0
        val = 'd_tempr_out'//char(0)
        d_tempr_out = AddDeviceArray(shape(tempr), size(shape(tempr)), val)
        print *, 'received device array pointer: ', d_tempr_out

        d_tempi_out = 0
        val = 'd_tempi_out'//char(0)
        d_tempi_out = AddDeviceArray(shape(tempi), size(shape(tempi)), val)
        print *, 'received device array pointer: ', d_tempi_out

        write (*, 1010) d_e_f_1r
        write (*, 1010) d_e_f_1i 
        write (*, 1010) d_cen_pat_ccar_ip1
        write (*, 1010) d_I_grid_rhat1 
        write (*, 1010) d_tempr_in
        write (*, 1010) d_tempi_in
        write (*, 1010) d_tempr_out
        write (*, 1010) d_tempi_out
        print *, ipb(L)
        print *, ipe(L)
        print *, plp(L-1)
        print *, plt(L-1)
        print *, plp(0)
        print *, plt(0)
        print *, iColt
        print *, NL
        print *, k0

        1010 FORMAT (Z16)

        ! according to modified design, we must now prepare the next level's grid, as it wll be used in 
        ! phase-restoration: 
        call iterative_0_phase_seg_3(d_I_grid_rhat1, ipb, ipe, PLp, PLt, L-1, Ang_phi, Ang, Phi_offset, NP)        
        
        call begin_prof_range(3330)
        if( (ipe(L) - ipb(L) + 1).gt.4) then
            call agregation(d_e_f_1r, d_e_f_1i, d_cen_pat_ccar_ip1, d_I_grid_rhat1, d_tempr_in, d_tempi_in, d_tempr_out, d_tempi_out, ipb(L), ipe(L), plp(L-1), plt(L-1), plp(0), plt(0), iColt, L, NL, k0)
        else
            print *, "!!!!!!!! LAST LEVEL - transpose is skipped !!!!!!!!!!"
            call agregation(d_e_f_1r, d_e_f_1i, d_cen_pat_ccar_ip1, d_I_grid_rhat1, d_tempr_out, d_tempi_out, d_tempr_out, d_tempi_out, ipb(L), ipe(L), plp(L-1), plt(L-1), plp(0), plt(0), iColt, L, NL, k0)
        end if
        call end_prof_range(3330)
        
        call RemoveDeviceArray(d_tempr_in)
        call RemoveDeviceArray(d_tempi_in)
        call RemoveDeviceArray(d_e_f_1r)
        call RemoveDeviceArray(d_e_f_1i)
        if(is_cmd_arg_present("--gpu_loop")) then
            d_tempr = d_tempr_out
            d_tempi = d_tempi_out
        else
            print *, 'GetDeviceArray() called for dst: ', loc(tempr)
            rc = GetDeviceArray(tempr, shape(tempr), size(shape(tempr)), d_tempr_out)
            print *, 'GetDeviceArray() returned: ', rc

            print *, 'GetDeviceArray() called for dst: ', loc(tempi)
            rc = GetDeviceArray(tempi, shape(tempi), size(shape(tempi)), d_tempi_out)
            print *, 'GetDeviceArray() returned: ', rc
                    
            call RemoveDeviceArray(d_tempr_out)
            call RemoveDeviceArray(d_tempi_out)

            d_tempr = 0
            d_tempi = 0
            d_e_f_1r = 0
            d_e_f_1i = 0
        end if
        
        !call RemoveDeviceArray(d_e_f_1r_in)
        !call RemoveDeviceArray(d_e_f_1i_in)
        !d_e_f_1r_in = 0
        !d_e_f_1i_in = 0
         
    else 
        call begin_prof_range(3330)
            ill1=1
            ill2=(ipe(l)-ipb(l)+1)/4
            do ill=ill1,ill2
                ipb1(ill)=(ill-1)*4+ipb(l)
                ipe1(ill)=ill*4+ipb(l)-1
            enddo

            tempr=0
            tempi=0

            CALL CPU_TIME(T0)
        !!$acc region

        !!$acc kernels present(tempr,tempi,E_f_1r,E_f_1i,I_grid_rhat1,cen_pat_ccar_ip1)
        !$acc kernels  loop gang worker(64) vector present(tempr,tempi,E_f_1r,E_f_1i,I_grid_rhat1,cen_pat_ccar_ip1) 

        !!$acc kernels present(tempr,tempi,E_f_1r,E_f_1i)
            do 211 ill=ill1,ill2
                    do 25 i=1,PLt(L-1)                          ! pattern lengt
                do 33 ii=1,PLp(L-1)                          ! pattern length
                        tempr1=0!tempr(1,ill,ii,i)
                        tempr2=0!tempr(2,ill,ii,i)
                        tempr3=0!tempr(3,ill,ii,i)
                        tempi1=0!tempi(1,ill,ii,i)
                        tempi2=0!tempi(2,ill,ii,i)
                        tempi3=0!tempi(3,ill,ii,i)
                        !do ip=ipb1(ill),ipe1(ill)
        !$acc loop vector 
                        do ip1=1,4
                            ip=ipb(l)+(ill-1)*4+ip1-1
                            scalF=      I_grid_rhat1(1,ii,i,l-1,icolt)*cen_pat_ccar_ip1(1,l,ip)
                            scalF=scalF+I_grid_rhat1(2,ii,i,l-1,icolt)*cen_pat_ccar_ip1(2,l,ip)
                            scalF=scalF+I_grid_rhat1(3,ii,i,l-1,icolt)*cen_pat_ccar_ip1(3,l,ip)
                            scalF=k0*scalF

                            Expjk_r=COS(scalF)
                            Expjk_i=SIN(scalF)
                
                            e_f_1_r1=(E_f_1r(1,ii,i,ip))
                            e_f_1_r2=(E_f_1r(2,ii,i,ip))
                            e_f_1_r3=(E_f_1r(3,ii,i,ip))
                            e_f_1_i1=(E_f_1i(1,ii,i,ip))
                            e_f_1_i2=(E_f_1i(2,ii,i,ip))
                            e_f_1_i3=(E_f_1i(3,ii,i,ip))

                            temp_r1=e_f_1_r1*expjk_r-e_f_1_i1*expjk_i
                            temp_r2=e_f_1_r2*expjk_r-e_f_1_i2*expjk_i
                            temp_r3=e_f_1_r3*expjk_r-e_f_1_i3*expjk_i
                            temp_i1=e_f_1_r1*expjk_i+e_f_1_i1*expjk_r
                            temp_i2=e_f_1_r2*expjk_i+e_f_1_i2*expjk_r
                            temp_i3=e_f_1_r3*expjk_i+e_f_1_i3*expjk_r
                            !temp_r1 = cen_pat_ccar_ip1(1, l, ip)
                            !temp_r2 = cen_pat_ccar_ip1(2, l, ip)
                            !temp_r3 = cen_pat_ccar_ip1(3, l, ip)

                      
                            tempr1=tempr1+temp_r1 ! pattern phase compensated
                            tempr2=tempr2+temp_r2 ! pattern phase compensated
                            tempr3=tempr3+temp_r3 ! pattern phase compensated
                            tempi1=tempi1+temp_i1 ! pattern phase compensated
                            tempi2=tempi2+temp_i2 ! pattern phase compensated
                            tempi3=tempi3+temp_i3 ! pattern phase compensated
                            !tempi1 = I_grid_rhat1(1,ii,i,l-1,icolt) ! pattern phase compensated
                            !tempi2 = I_grid_rhat1(2,ii,i,l-1,icolt) ! pattern phase compensated
                            !tempi3 = I_grid_rhat1(3,ii,i,l-1,icolt) ! pattern phase compensated
                        enddo
                      
                        tempr(1,ill,ii,i)=tempr1
                        tempr(2,ill,ii,i)=tempr2
                        tempr(3,ill,ii,i)=tempr3
                        tempi(1,ill,ii,i)=tempi1
                        tempi(2,ill,ii,i)=tempi2
                        tempi(3,ill,ii,i)=tempi3
                      
                        tempr_t(1,ii,i,ill)=tempr1
                        tempr_t(2,ii,i,ill)=tempr2
                        tempr_t(3,ii,i,ill)=tempr3
                        tempi_t(1,ii,i,ill)=tempi1
                        tempi_t(2,ii,i,ill)=tempi2
                        tempi_t(3,ii,i,ill)=tempi3

        33          continue
        25      continue
        211 continue        !subdomains
        !!$acc end region
        !$acc end kernels 
        call end_prof_range(3330)
    end if
    
    CALL CPU_TIME(T1)
    dt10=t1-t0
    print *, 'TIMING: aggregation time for level', L, ' was ', dt10, 'sec'
    ! in this mode we save all outputs necessary for comparison to the results of a stand-alone 
    ! unit-tester:
    if( is_cmd_arg_present("--text_outputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if   

    if( is_cmd_arg_present("--save_outputs").and.(req_serialize.eq.1)) then
        if( is_cmd_arg_present("--gpu5") ) then      
            write (fileName, "(A14,I1,A4,A1)"), "data/tempr_gpu", L, ".arr",char(0)
        else
            write (fileName, "(A14,I1,A4,A1)"), "data/tempr_cpu", L, ".arr",char(0)
        end if
        call SaveArray(tempr, shape(tempr), size(shape(tempr)), fileName)
        
        if( is_cmd_arg_present("--gpu5") ) then 
            write (fileName, "(A14,I1,A4,A1)"), "data/tempi_gpu", L, ".arr",char(0)
        else 
            write (fileName, "(A14,I1,A4,A1)"), "data/tempi_gpu", L, ".arr",char(0)
        end if
        call SaveArray(tempi, shape(tempi), size(shape(tempi)), fileName)
        
        write (fileName, "(A12,I1,A4,A1)"), "data/tempr_t", L, ".arr",char(0)
        !call SaveArray(tempr_t, shape(tempr_t), size(shape(tempr_t)), fileName)
        
        write (fileName, "(A12,I1,A4,A1)"), "data/tempi_t", L, ".arr",char(0)
        !call SaveArray(tempi_t, shape(tempi_t), size(shape(tempi_t)), fileName)
    end if
   
    deallocate(tempr_t)
    deallocate(tempi_t)    

    return

end subroutine


!subroutine iterative_6_phase(l,icolt,tempr,tempi,hosttempr,hosttempi)
subroutine iterative_6_phase(l,icolt,tempr,tempi)

USE config_obs

IMPLICIT NONE
integer :: ip,ip1,ip2,icolt,ioo,ii,i,L
integer im1
real(wp) :: tempr(3,(ipe(l)-ipb(l)+1)/4,plp(l-1),plt(l-1))
real(wp) :: tempi(3,(ipe(l)-ipb(l)+1)/4,plp(l-1),plt(l-1))
!real(wp), hosttempr(3,(ipe(l)-ipb(l)+1)/4,plp(l-1),plt(l-1))
!real(wp), hosttempi(3,(ipe(l)-ipb(l)+1)/4,plp(l-1),plt(l-1))
integer ill,ill1,ill2
integer isize,istat
integer ind(1000000)
integer :: rc, req_serialize
integer :: GetDeviceArray
integer :: GetDeviceArrayComplex
character(len=128) :: fileName
integer, allocatable :: dims(:)

    do ip=ipb(L),ipe(L)
        ip1=ip-ipb(l)+1

        if(mod(ip1,4).eq.0) then
            ill=ip1/4
        else
            ill=float(ip1)/4.+0.8
        endif

        ind(ip)=ill
    enddo

    if(is_cmd_arg_present("--gpu_loop")) then
        call begin_prof_range(3340)
        if(is_cmd_arg_present("--gpu6").eqv..FALSE.) then
                print *, 'GetDeviceArray() called for dst: ', loc(tempr)
                rc = GetDeviceArray(tempr, shape(tempr), size(shape(tempr)), d_tempr)
                print *, 'GetDeviceArray() returned: ', rc

                print *, 'GetDeviceArray() called for dst: ', loc(tempi)
                rc = GetDeviceArray(tempi, shape(tempi), size(shape(tempi)), d_tempi)
                print *, 'GetDeviceArray() returned: ', rc
        end if
        call end_prof_range(3340)
    end if                
!$acc update host(tempr,tempi)

    !isize=3*((ipe(l)-ipb(l)+1)/4)*plp(l-1)*plt(l-1)
    !call copy_cuda2host(tempr,hosttempr,isize)
    !call copy_cuda2host(tempi,hosttempi,isize)
!!$acc kernels present(tempr,tempi) private(ucar)
!!$acc region present(tempr,tempi)
    call begin_prof_range(3350)
       
    if(is_cmd_arg_present("--gpu6")) then
        call interp_finalize(d_tempr, d_tempi, d_Ucar, ipb(L-1), ipe(L-1), plp, plt)
        !if(is_cmd_arg_present("--gpuInt").eqv..FALSE.)  then        
            print *, 'GetDeviceArray() called for dst: ', loc(Ucar)
            rc = GetDeviceArrayComplex(Ucar, shape(Ucar), size(shape(Ucar)), d_Ucar)
            print *, 'GetDeviceArray() returned: ', rc
        !end if
    else
        do ip=ipb(L),ipe(L)
            ioo=(iL(ip)-ipb(L-1))*PL(L-1)          ! offset index for L-1 level parent patch (large patch)
            ill=ind(ip)

            print *, 'tempr_patch: ', ill, ' Ucar_patch: ', IL(ip) - ipb(L-1)

            do  ii=1,PLp(L-1)                          ! pattern length
                do  i=1,PLt(L-1)                          ! pattern lengt
                    !Ucar(:,icolt,ioo+(ii-1)*PLt(L-1)+i)=cmplx(hosttempr(:,ill,ii,i),hosttempi(:,ill,ii,i),wp)
                    Ucar(:,icolt,ioo+(ii-1)*PLt(L-1)+i)=cmplx(tempr(:,ill,ii,i),tempi(:,ill,ii,i),wp)
                    !Ucar(:,icolt,ioo+(ii-1)*PLt(L-1)+i)=tempr(:,ill,ii,i)
                enddo
            enddo
        enddo
    endif

    req_serialize = is_serialize_stage(6)  
    if( is_cmd_arg_present("--text_outputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if

    if( is_cmd_arg_present("--save_outputs").and.(req_serialize.eq.1)) then
        if( is_cmd_arg_present("--gpu6")) then 
            fileName = 'data/Ucar_gpu.arr'//char(0)
        else
            fileName = "data/Ucar_cpu.arr"//char(0)
        end if

        dims = shape(Ucar)
        call SaveArrayComplex(Ucar, dims, size(dims), fileName)
    endif



    call end_prof_range(3350)
!!$acc end kernels 
!!$acc end region
    if( d_cen_pat_ccar_ip1.ne.0 ) then 
        call RemoveDeviceArray(d_cen_pat_ccar_ip1)
        print *, 'RemoveDeviceArray() returned: ', rc
        d_cen_pat_ccar_ip1 = 0
    end if
    
    if( d_I_grid_rhat1.ne.0 ) then 
        call RemoveDeviceArray(d_I_grid_rhat1)
        print *, 'RemoveDeviceArray() returned: ', rc
        d_I_grid_rhat1 = 0
    end if
    
return
end

subroutine copy_cuda2host(a_cuda,a_host,n)
        IMPLICIT NONE
    real*8 :: a_cuda(n)
    real*8 :: a_host(n)
        integer n

!$acc data copyout(a_cuda)
    a_host=a_cuda
!$acc end data 

    return
    end

end module iterative_modules


!!!! jump


SUBROUTINE iterative_interp(icol)
! fait interpol iterative
!computes refl pattern in refl coord system on its fine grid

USE config_obs
use iterative_modules
!use device_alloc_mem

IMPLICIT NONE
integer, intent(out) :: icol
integer :: ip,icolt,io,ioo,ii,i,L
integer ::i2,i1,mP 
type(vect3),dimension(2,PLp(0),PLt(0)) :: I_grid_rhat
complex(wp) :: Expjk
real(wp) :: scalC,scalF
complex(wp), dimension(3,PLp(0),PLt(0)) :: E_C   !E field vector values on coarse grids at successive levels
real(wp), dimension(:,:), allocatable  :: e_f_1r,e_f_temp
real(wp), dimension(:,:), allocatable  :: e_f_1i
real(wp),  dimension(:,:), allocatable  :: tempr,tempi
real(wp),  dimension(:,:), allocatable  :: hosttempr,hosttempi


integer isize

real(wp) :: dth,th,dph,ph
REAL(wp),DIMENSION(:,:,:,:,:), allocatable  :: I_grid_rhat1
REAL(wp),DIMENSION(:,:,:), allocatable  :: cen_pat_ccar_ip1
real(WP) :: T0,T1,T2,T3,t4,t5,t6,t7
real(WP) :: dt10,dt21,dt32,dt43,dt54,dt65,dt76
real(WP) :: ddt,ddt10
real(WP) :: dtl(5,20)
     call add_prof_marker(30)
     ALLOCATE(cen_pat_ccar_ip1(3,nl,1:(4**(NL+1)-1)/3))
     ALLOCATE(I_grid_rhat1(3,PLp(0),PLt(0),0:nl,2))

!      icol=1 
!      I_grid_rhat=vect3(0._wp,0._wp,0._wp)
!      I_grid_rhat1=0._wp

!!$acc kernels 
!      do ii=1,PLp(NL)
!       do i=1,PLt(NL)
!        I_grid_rhat1(1,icol,ii,i)=C_grid_rhat(ii,i)%xx
!        I_grid_rhat1(2,icol,ii,i)=C_grid_rhat(ii,i)%yy
!        I_grid_rhat1(3,icol,ii,i)=C_grid_rhat(ii,i)%zz
!       end do
!      end do
!!$acc end kernels


! allocating maximal size for temp array

      !isize=140000000/2
      !isize=100000000/2
      isize=120000000
      !isize=1000000/2

      isize = plp(0) * plt(0) * 8
      print *, '-------------------- ALLOCATION UNIT: ', isize, ' vectors ------------------------' 
      !stop
CALL CPU_TIME(T0)
          ALLOCATE(tempr(3,isize))
          ALLOCATE(tempi(3,isize))

          if(is_cmd_arg_present("--gpu_loop")) then 
        d_tempr = 0
        !d_tempr = AddDeviceArray(shape(tempr), size(shape(tempr)))
        d_tempi = 0
        !d_tempi = AddDeviceArray(shape(tempi), size(shape(tempi)))
          end if
          !ALLOCATE(hosttempr(3,isize))
          !ALLOCATE(hosttempi(3,isize))
          ALLOCATE(e_f_1r(3,isize))
          ALLOCATE(e_f_1i(3,isize))
          ALLOCATE(e_f_temp(3,isize))

    icol=1
    CALL CPU_TIME(T1)
    print*,' time for allocation:',t1-t0
    CALL CPU_TIME(T0)
    call begin_prof_range(310)
!$acc data create(tempr,tempi,e_f_1r,e_f_1i,e_f_temp,I_grid_rhat1,cen_pat_ccar_ip1)
    call gen_coeff(I_grid_rhat1,cen_pat_ccar_ip1)
    call end_prof_range(310)
    CALL CPU_TIME(T1)
    print*,' time for gen_coeff:',t1-t0
    CALL CPU_TIME(T0)
    call begin_prof_range(315)
    call iterative_0_phase(nl,icol,tempr,tempi, isize)
    call end_prof_range(315)
    CALL CPU_TIME(T1)
    print*,' time for phase_0:',t1-t0
    call begin_prof_range(32)
!   print*,' here is in iter....'
!!$acc data create(tempr,tempi,e_f_1r,e_f_1i,e_f_temp,I_grid_rhat1,cen_pat_ccar_ip1)
      do 20 L=NL,1,(-1)                        ! for all Levels
       PRINT *,'L=',L
       icolt = icol!3-icol 

       do i=1,(PL(L-1)*(ipe(L-1)-ipb(L-1)+1))  ! Initialize patterns for level L-1
         Ucar(:,icolt,i)=0      
       end do

       !grid of directions at level (L-1)
!       dth=Ang/(PLt(L-1)-1-2*NP)              ! theta increment at level L-1
!       dph=Ang_phi/(PLp(L-1)-1-2*NP)              ! phi increment at level L-1
!       do 7 ii=1,PLp(L-1)
!        ph=(ii-1-NP)*dph+Phi_offset
!       do 8 i=1,PLt(L-1)
!        th=(i-1-NP)*dth                 ! Observation angle
!        I_grid_rhat(icolt,ii,i)=coor_car_de(coord_spher(1._wp,th,ph))
!    8  continue              
!    7  continue
!!!$acc kernels present(I_grid_rhat1,cen_pat_ccar_ip1)
!!$acc kernels 
!       do  ii=1,PLp(L-1)
!       do  i=1,PLt(L-1)
!        I_grid_rhat1(1,icolt,ii,i)=I_grid_rhat(icolt,ii,i)%xx
!        I_grid_rhat1(2,icolt,ii,i)=I_grid_rhat(icolt,ii,i)%yy
!        I_grid_rhat1(3,icolt,ii,i)=I_grid_rhat(icolt,ii,i)%zz
!   enddo
!   enddo
!          do ip=ipb(L),ipe(L)
!          cen_pat_ccar_ip1(1,ip)=cen_pat_ccar_ip(ip)%xx
!          cen_pat_ccar_ip1(2,ip)=cen_pat_ccar_ip(ip)%yy
!          cen_pat_ccar_ip1(3,ip)=cen_pat_ccar_ip(ip)%zz
!     enddo
!!$acc end kernels
call end_prof_range(32)
call begin_prof_range(33)
CALL CPU_TIME(T1)
!!$acc update  device (tempr,tempi,e_f_1r,e_f_1i,e_f_temp,I_grid_rhat1,cen_pat_ccar_ip1)
    call iterative_1_phase(l,icol,I_grid_rhat1,cen_pat_ccar_ip1,tempr,tempi)
CALL CPU_TIME(T2)
!!-----------------------------------------------------------------------------------------------------
!$acc host_data use_device(tempr,tempi,e_f_1r,e_f_1i,e_f_temp)
        !call iterative_4_phase_host_rt(p,p1,cc, 1, ipe(l) - ipb(l) + 1,plp(l),plt(l),plp(l-1),plt(l-1),e_f_1r,e_f_temp,tempr,16,3)
        !call iterative_4_phase_host_rt(p,p1,cc, 1, ipe(l) - ipb(l) + 1,plp(l),plt(l),plp(l-1),plt(l-1),e_f_1i,e_f_temp,tempi,16,3)
        call  iterative_4_phase_acc(l,e_f_1r,e_f_1i,tempr,tempi)
        !call iterative_4_phase(l,e_f_1r,e_f_1i,tempr,tempi)
!!-----------------------------------------------------------------------------------------------------
!$acc end host_data
CALL CPU_TIME(T5)
    call iterative_5_phase(l,icolt,I_grid_rhat1,cen_pat_ccar_ip1,e_f_1r,e_f_1i,tempr,tempi,ddt)
!!$acc update self(tempr,tempi)
CALL CPU_TIME(T6)

    !e_f_1r=0
    !e_f_1i=0

        icol=icolt 
    dt21=dt21+t2-t1
    dt54=dt54+t5-t2
    dt65=dt65+t6-t5
    dtl(1,l)=t2-t1
    dtl(2,l)=t5-t2
    dtl(3,l)=t6-t5

   20 continue          !levels
!!$acc update host(tempr,tempi)
!!$acc update self(tempr)
!!$acc update self(tempi)
!!$acc end data
    l=1
    !call iterative_6_phase(l,icolt,tempr,tempi,hosttempr,hosttempi)
!!$acc data delete(e_f_1r,e_f_1i,e_f_temp,I_grid_rhat1,cen_pat_ccar_ip1)
    call end_prof_range(33)
    call begin_prof_range(34)
    call iterative_6_phase(l,icolt,tempr,tempi)
    call end_prof_range(34)
    call begin_prof_range(35)
!$acc end data
print*,' in subroutine phase1 =',dt21
print*,' in subroutine phase4 =',dt54
print*,' in subroutine phase5 =',dt65
print*,'       phases  phase1  phase2   phase3'
print*,'  L     '
    do l=nl,1,-1
print 111,l,(dtl(ii,l),ii=1,3)      
111 format(' ',i3,4x,5(f5.2,3x))
    enddo
    call end_prof_range(35)
END SUBROUTINE iterative_interp



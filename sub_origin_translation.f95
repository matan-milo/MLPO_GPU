SUBROUTINE translate_origin(transl_vect,PLpp,PLtt,grid_rhat,Field)

    USE config_obs

    IMPLICIT NONE

    INTEGER, intent(in) :: PLpp,PLtt
    TYPE(vect3), dimension(PLpp,PLtt), intent(in) :: grid_rhat
    TYPE(vect3), intent(in) :: transl_vect
    complex(wp), dimension(3,PLpp,PLtt), intent(inout) :: Field

    integer :: ii,i
    COMPLEX(wp), dimension(3) :: FF
    TYPE(vect3) :: rhat
    complex(wp) :: Expjk
    real(wp) :: scalF

    character(len=128) :: file_name, val
    integer :: GetDeviceArrayVect3
    integer :: SetDeviceArrayVect3
    integer :: GetDeviceArrayComplex
    integer :: SetDeviceArrayComplex
    integer :: RemoveDeviceArray
    integer :: rc, req_serialize

    if(is_cmd_arg_present("--gpu9")) then
        if( is_cmd_arg_present("--gpu7").eqv..FALSE. ) then
            val = 'grid_rhat'//char(0)
            d_grid_rhat = AddDeviceArrayVect3(shape(grid_rhat), size(shape(grid_rhat)), val)
            print *, 'received device array pointer: ', d_grid_rhat
            rc = SetDeviceArrayVect3(grid_rhat, shape(grid_rhat), size(shape(grid_rhat)), d_grid_rhat);
        end if
        if( is_cmd_arg_present("--gpu6").eqv..FALSE. ) then
            d_field = AddDeviceArrayComplex(shape(Field), size(shape(Field)), val)
            print *, 'received device array pointer: ', d_Field
            rc = SetDeviceArrayComplex(Field, shape(field), size(shape(Field)), d_field);
        else
            if( d_field.eq.0 ) then 
                d_field = d_Ucar
            else
                d_field = d_Field_F
            end if
        end if

        call translate_origin_gpu(d_grid_rhat, d_field, transl_vect, PLtt, PLpp, k0)

        if( d_field.ne.d_Ucar) then 
            rc = GetDeviceArrayComplex(Field, shape(Field), size(shape(Field)), d_Field)
        end if
        print *, 'GetDeviceArray() returned: ', rc
         
        if( is_cmd_arg_present("--gpuInt").eqv..FALSE. ) then
            rc = RemoveDeviceArray(d_grid_rhat)
            print *, 'RemoveDeviceArray() returned: ', rc
            d_grid_rhat = 0
 
            rc = RemoveDeviceArray(d_Field);
            print *, 'RemoveDeviceArray() returned: ', rc
            d_field = 0
        end if

    
    else
        do 21 ii=1,PLpp   ! phi pattern length
            do 22 i=1,PLtt   ! theta pattern length
                FF=Field(:,ii,i)
                !field expressed in repere_obs
                rhat=grid_rhat(ii,i)
                scalF=k0*(rhat.scal.transl_vect)
                Expjk=CMPLX(COS(scalF),-SIN(scalF),wp)
                Field(:,ii,i)=FF*Expjk

                !Field(1,ii,i)=CMPLX(grid_rhat(ii,i)%xx, grid_rhat(ii,i)%xx)
                !Field(2,ii,i)=CMPLX(grid_rhat(ii,i)%yy, grid_rhat(ii,i)%yy)
                !Field(3,ii,i)=CMPLX(grid_rhat(ii,i)%zz, grid_rhat(ii,i)%zz)
    22      continue
    21  continue
    end if

    req_serialize = is_serialize_stage(9)

    !call test_array_storage(e_f_1r, L)
    if( is_cmd_arg_present("--text_outputs") ) then
        call SetTextMode(1)
    else
        call SetTextMode(0)
    end if

    if( is_cmd_arg_present("--save_outputs").and.(req_serialize.eq.1)) then
        if(is_cmd_arg_present("--gpu9")) then
            write (file_name, "(A18,A1)"), "data/field_gpu.arr",char(0)
        else
            write (file_name, "(A14,A1)"), "data/field.arr",char(0)
        end if

        call SaveArrayComplex(Field, shape(Field), size(shape(Field)), file_name)
    end if

RETURN

END SUBROUTINE translate_origin

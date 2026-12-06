SUBROUTINE integr_along_a_patch_edge(ip)

USE integr_Abram
USE config_obs
USE source
USE UnitTestUtilsDecl

IMPLICIT NONE

integer, intent(in) :: ip

REAL(wp),dimension(:), ALLOCATABLE    :: vari
TYPE(point),dimension(:), ALLOCATABLE :: point_edge
TYPE(repere), dimension(:), ALLOCATABLE :: repere_local
real(wp),dimension(:), ALLOCATABLE :: sin_theta0e,cos_theta0e, sin_theta0e_sq,inv_sin_theta0e,cot_theta0e
real(wp),dimension(:), ALLOCATABLE :: cos_phi0e,sin_phi0esur2,abs_cos_phi0esur2,sign_pimphi0e
COMPLEX(wp),dimension(:), ALLOCATABLE :: H_zi,E_zi

integer  :: io
real(wp) :: psi_begin,psi_end,rho
REAL(wp) :: Coef 

INTEGER     :: i_wi
TYPE(vect3) :: coord_integr
TYPE(repere):: repere_local_iwi
REAL(wp)    :: omega,var
TYPE(point) :: point_edge_iwi 
COMPLEX(wp) :: amp_commune
TYPE(vect3) :: u_incid,E_incid,H_incid

TYPE(vect3) :: ri_hat,ri_hat_0e
REAL(wp), DIMENSION(3,3) :: M12_global_local,M12_obs_local_iwi, M12_local_obs_iwi
REAL(wp), DIMENSION(:,:,:),allocatable :: M12_obs_local,M12_local_obs 
TYPE(coord_spher) :: ri_hat_0e_coorsph
REAL(wp)    :: theta0e,phi0e,Ct0,St0,ISt0,CTt0,St02,Cp0,ACps2,SG

integer  :: i_theC,i_phiC
COMPLEX(wp),DIMENSION(3) :: integrand
TYPE(vect3) ::rprime_iwi,C_grid_rhat_in_loc
TYPE(coord_spher) :: rhat_spher_loc
REAL(wp)    :: theta_e,phi_e,St,Ct,Sp,Cp,sin_alphas2,inv_sin_alphas2,fden,sq
REAL(wp) :: scalC
COMPLEX(wp) :: deph_transl
COMPLEX(wp) :: integrand_th,integrand_ph
TYPE(repere):: repere_spher_local

complex(wp), dimension(:,:,:),allocatable :: E_C
COMPLEX(wp),DIMENSION(3) :: Contrib

!72 FORMAT(I3,' ',I4,' ',F10.4)  !***********************

!-----------------------------------

    ALLOCATE(vari(n_e))
    ALLOCATE(point_edge(n_e))
    ALLOCATE(repere_local(n_e))
    ALLOCATE(M12_obs_local(3,3,n_e),M12_local_obs(3,3,n_e))
    ALLOCATE(H_zi(n_e))
    ALLOCATE(E_zi(n_e))
    ALLOCATE(sin_theta0e(n_e))
    ALLOCATE(cos_theta0e(n_e))
    ALLOCATE(sin_theta0e_sq(n_e))
    ALLOCATE(inv_sin_theta0e(n_e))
    ALLOCATE(cot_theta0e(n_e))
    ALLOCATE(cos_phi0e(n_e))
    ALLOCATE(sin_phi0esur2(n_e))
    ALLOCATE(abs_cos_phi0esur2(n_e))
    ALLOCATE(sign_pimphi0e(n_e))
    ALLOCATE(E_C(3,PLp(NL),PLt(NL)))
    E_C=(0._wp,0._wp)
    
!------------------------------------

    io=(ip-ipb(NL))*PL(NL)
    psi_begin=pmin(ip)
    psi_end=pmax(ip)
    rho=rhomaxs

!   PRINT *,ip,'psi_begin=',psi_begin/pi*180,'psi_end=',psi_end/pi*180
    vari(:)=0._wp
    CALL points_integr_segment(psi_begin,psi_end,vari,Coef)    !in mod_integr_Abram; depends on ip

!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! prep_integrand (boucle sur les points de calcul de l'integrand)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    do i_wi=1,n_e
        var=vari(i_wi)
!       PRINT *,'i_wi=',i_wi,'psi integrand=',vari(i_wi)/pi*180
        CALL edge_parabole(coord_integr,repere_local_iwi,omega,rho,var) 
        point_edge_iwi = point_complet_decart(repere_surface,coord_integr,repere_source,repere_obs2)
        M12_global_local=TRANSPOSE(base_de(repere_local_iwi))  !base locale definie dans repere_global
        M12_obs_local_iwi=MATMUL(M12_obs_global,M12_global_local) 

        point_edge(i_wi) = point_edge_iwi
        repere_local(i_wi) = repere_local_iwi
        M12_obs_local(:,:,i_wi)=M12_obs_local_iwi
        M12_local_obs(:,:,i_wi)=TRANSPOSE(M12_obs_local_iwi)

        SELECT CASE (feed_case)
        CASE(1)
            CALL source_cornet(H_incid,E_incid,u_incid,amp_commune,point_edge_iwi)
        CASE(2)
            CALL source_gauss(polar_case,H_incid,E_incid,u_incid,amp_commune,point_edge_iwi)
        CASE(3)
            CALL source_Huygens(polar_case,H_incid,E_incid,u_incid,amp_commune,point_edge_iwi)
        END SELECT
        !E_incid, H_incid vecteurs reels des compos transverses dans repere source du champ rayonne par la source;u_incid dans le meme repere 

        E_incid=M12_source_surface.prod.E_incid
        H_incid=M12_source_surface.prod.H_incid
        E_zi(i_wi) = (repere_local_iwi%c.scal.E_incid) * amp_commune * omega * Coef   !!!amp_commune is complex
        H_zi(i_wi) = (repere_local_iwi%c.scal.H_incid) * amp_commune * omega * Coef 
        !common to all obs points, changes with i_wi (from source_...) - not multiplied before because complex

        ri_hat = point_edge_iwi%c_car_glob - O1       !direction of prop of incident field, in global vector basis
        ri_hat = ri_hat/normv(ri_hat)
 
        ri_hat_0e = M12_obs_local_iwi.prod.ri_hat    !in repere_local_iwi     
        Ct0 = -ri_hat_0e%zz
        cos_theta0e(i_wi) = Ct0
        ri_hat_0e_coorsph=coor_sph_de(-ri_hat_0e)
        theta0e=ri_hat_0e_coorsph%theta
        phi0e=ri_hat_0e_coorsph%phi

        St0 = SIN(theta0e)
        ISt0 = 1/St0
        St02 = St0**2
        CTt0 = Ct0/St0
        Cp0 = COS(phi0e)
        ACps2 = ABS(COS(0.5*phi0e))
        SG = SIGN(1._wp,pi-phi0e)  

        sin_theta0e(i_wi) = St0
        inv_sin_theta0e(i_wi) = ISt0
        sin_theta0e_sq(i_wi) = St02
        cot_theta0e(i_wi) = CTt0
        cos_phi0e(i_wi) = Cp0
        abs_cos_phi0esur2(i_wi) = ACps2
        sin_phi0esur2(i_wi) = SIN(phi0e*0.5)
        sign_pimphi0e(i_wi) = SG

        if(is_cmd_arg_present("--gpuEdge")) then
            point_edge_flat(i_wi, ip) = point_edge(i_wi)%syst3%ses_coord_car
            repere_local_flat(i_wi, ip) = repere_local(i_wi)
            M12_obs_local_flat(:, :, i_wi, ip) = M12_obs_local(:, :, i_wi)
            M12_local_obs_flat(:, :, i_wi, ip) = M12_local_obs(:, :, i_wi)
            H_zi_flat(i_wi, ip) = H_zi(i_wi)
            E_zi_flat(i_wi, ip) = E_zi(i_wi)
            sin_theta0e_flat(i_wi, ip) = sin_theta0e(i_wi)
            cos_theta0e_flat(i_wi, ip) = cos_theta0e(i_wi)
            sin_theta0e_sq_flat(i_wi, ip) = sin_theta0e_sq(i_wi)
            inv_sin_theta0e_flat(i_wi, ip) = inv_sin_theta0e(i_wi)
            cot_theta0e_flat(i_wi, ip) = cot_theta0e(i_wi)
            cos_phi0e_flat(i_wi, ip) = cos_phi0e(i_wi)
            sin_phi0esur2_flat(i_wi, ip) = sin_phi0esur2(i_wi)
            abs_cos_phi0esur2_flat(i_wi, ip) = abs_cos_phi0esur2(i_wi)
            sign_pimphi0e_flat(i_wi, ip) = sign_pimphi0e(i_wi)
        endif

    end do

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!calcul_integrand et quadrature (boucle sur les points obs)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    if(is_cmd_arg_present("--gpuEdge").eqv..FALSE.) then

        call begin_prof_range(131)

        do 11 i_phiC=1,PLp(NL)   !-1  for phi=2*pi          ! phi pattern length (coarse grid)
            do 12 i_theC=1,PLt(NL)              ! theta pattern length (coarse grid)

                integrand = (0._wp,0._wp)   
  
                do i_wi=1,n_e

                    point_edge_iwi=point_edge(i_wi)
                    rprime_iwi=point_edge_iwi%syst3%ses_coord_car     !in repere_obs2, edge point coord
                    repere_local_iwi=repere_local(i_wi)
                    M12_obs_local_iwi=M12_obs_local(:,:,i_wi)
                    M12_local_obs_iwi=M12_local_obs(:,:,i_wi)

                    !!!calcul des coord spher angul de C_grid_rhat(i_phiC,i_theC) dans repere_local(iwi), qui tourne avec iwi
                    C_grid_rhat_in_loc=M12_obs_local_iwi.prod.C_grid_rhat(i_phiC,i_theC)

                    !!!calcul de l'integrand dans base_locale
                    rhat_spher_loc=coor_sph_de(C_grid_rhat_in_loc)
                    theta_e=rhat_spher_loc%theta
                    phi_e=rhat_spher_loc%phi
                    St=SIN(theta_e)
                    Ct=COS(theta_e)
                    Sp=SIN(phi_e)
                    Cp=COS(phi_e)

                    sin_alphas2=SQRT((1-St*Cp*sin_theta0e(i_wi) + cos_theta0e(i_wi)*Ct)*0.5)*inv_sin_theta0e(i_wi)   !signe???
                    sq=SQRT((1-St*Cp*sin_theta0e(i_wi) + cos_theta0e(i_wi)*Ct)*0.5)
                    inv_sin_alphas2=1._wp/sin_alphas2
                    fden=inv_sin_theta0e(i_wi)/(abs_cos_phi0esur2(i_wi) + sin_alphas2)

                    integrand_th = fden*(E_zi(i_wi)*St*2.*sin_phi0esur2(i_wi)*inv_sin_theta0e(i_wi)  &
                        + eta0*H_zi(i_wi)*inv_sin_alphas2*sign_pimphi0e(i_wi)*(Cp*Ct + cot_theta0e(i_wi)*St   &
                                                *(1+2.*abs_cos_phi0esur2(i_wi)*sin_alphas2))) 

                    integrand_ph = fden*H_zi(i_wi)*inv_sin_alphas2*sign_pimphi0e(i_wi)*(-Sp)*eta0

                    scalC=k0*(C_grid_rhat(i_phiC,i_theC).scal.rprime_iwi)
                    deph_transl = CMPLX(COS(scalC),SIN(scalC),wp)

                    repere_spher_local=repere_spherique(rhat_spher_loc,repere_local_iwi)
                    integrand=integrand_th*array_de(repere_spher_local%a) + integrand_ph*array_de(repere_spher_local%b)  
                    !composantes dans la base de repere_local_iwi
                    integrand=M12_local_obs_iwi.fprod.integrand
                    !composantes dans la base de repere_obs

                    !!calcul champ rayonne (quadrature) 
                    Contrib=integrand*wi_e(i_wi)*deph_transl
                    E_C(:,i_phiC,i_theC)=E_C(:,i_phiC,i_theC)+ Contrib
                end do
!!!fin boucle i_wi
!   PRINT *,'Ucar_PO=',Ucar(:,1,io+(i_phiC-1)*PLt(NL)+i_theC),'PTD=',E_C(:,i_phiC,i_theC)
                Ucar(:,1,io+(i_phiC-1)*PLt(NL)+i_theC)=Ucar(:,1,io+(i_phiC-1)*PLt(NL)+i_theC) + E_C(:,i_phiC,i_theC)  
   !Coef from points_integr_segment in mod_integr_Abram (unique for a given patch)
   !Ucar variable partagee declaree dans mod_config_obs

12          continue
11      continue

        call end_prof_range(131)

    endif

    DEALLOCATE(vari)
    DEALLOCATE(point_edge)
    DEALLOCATE(repere_local)
    DEALLOCATE(H_zi,E_zi)
    DEALLOCATE(sin_theta0e,cos_theta0e,sin_theta0e_sq,inv_sin_theta0e,cot_theta0e)
    DEALLOCATE(cos_phi0e,sin_phi0esur2,abs_cos_phi0esur2,sign_pimphi0e)
    DEALLOCATE(E_C)

END SUBROUTINE integr_along_a_patch_edge


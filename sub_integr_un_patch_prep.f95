SUBROUTINE integr_sur_un_patch_prep(point_surface_ip,integrand_prep_J_ip)


USE integr_Abram
USE config_obs

IMPLICIT NONE

integer  :: ip
integer :: io
real(wp) :: rho_begin,rho_end,psi_begin,psi_end
real(wp) :: vmin(n),vmax(n)
REAL(wp),dimension(:,:), allocatable :: vari
TYPE(point),dimension(:),allocatable :: point_surface
TYPE(point),dimension(n_wi,ipe(NL))  :: point_surface_ip
COMPLEX(wp),dimension(:,:),allocatable :: integrand_prep_J  !,integrand_prep_M
COMPLEX(wp),dimension(3,n_wi,ipe(NL)) :: integrand_prep_J_ip  !,integrand_prep_M
REAL(wp) :: Coef 
integer :: i_theC,i_phiC
REAL(wp),DIMENSION(3,3) :: matrice

INTEGER :: i_wi
COMPLEX(wp) :: integrand_th,integrand_ph
COMPLEX(wp),DIMENSION(3) :: integrand_prep_J_iwi  !,integrand_prep_M_iwi
TYPE(point) :: point_surface_iwi 
TYPE(vect3) :: rprime_iwi 
complex(wp) :: E_theC,E_phiC 

      ALLOCATE(vari(n,n_wi))
      ALLOCATE(point_surface(n_wi))
      ALLOCATE(integrand_prep_J(3,n_wi))  !,integrand_prep_M(3,n_wi))
      !ALLOCATE(integrand_prep_J_ip(3,n_wi,ipe(NL)))  !,integrand_prep_M(3,n_wi))
 
      do  ip=ipb(NL),ipe(NL)
	print*,'ip=',ip
       io=(ip-ipb(NL))*PL(NL)
       psi_begin=pmin(ip)
       psi_end=pmax(ip)
       rho_begin=rmin(ip)
       rho_end=rmax(ip)
       vmin=(/rho_begin,psi_begin/)
       vmax=(/rho_end,psi_end/)

       vari(:,:)=0._wp
       CALL points_integr_rectangle(vmin,vmax,vari,Coef)
       CALL prep_integrand(vari,point_surface,integrand_prep_J)
       integrand_prep_J= -2._wp*integrand_prep_J*Coef
       integrand_prep_J_ip(:,:,ip)=integrand_prep_J(:,:)
	point_surface_ip(:,ip)=point_surface(:)
	enddo
	
   DEALLOCATE(vari)
   DEALLOCATE(point_surface)
   DEALLOCATE(integrand_prep_J)

END SUBROUTINE integr_sur_un_patch_prep


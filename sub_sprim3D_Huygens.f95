SUBROUTINE direct_sprim_Huygens(E_F_sprim)
!donne le champ source dans le repere_obs
!on fine grid 

USE source
USE config_obs
USE interpol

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

!!!!!!!!!!source field radiated in source centered coordinate system!!!!
!!!!!!!!!!computed on source coarse grid

  do 11 i_phiC=1,PL1Cp   ! phi pattern length (coarse grid)
  do 12 i_theC=1,PL1Ct   ! theta pattern length (coarse grid)
        rhat=C_grid_rhat(i_phiC,i_theC)
        rhat_source= M12_obs_source.prod.rhat
        rhat_spher=coor_sph_de(rhat_source)
        theta_s=rhat_spher%theta
        phi_s=rhat_spher%phi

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

  12 continue
  11 continue
 

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!interpolation from coarse to fine grid in repere_obs cartesian axes,centered on repere source origin O1
!!! (here: F_grid_parab=F_grid_global)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

     N_subdiv_theta=(N3the-1)/N1Cthe    !for single_interp for primary source pattern
     N_subdiv_phi=(N3phi-1)/N1Cphi
!     print *,'N_subdiv_theta=',N_subdiv_theta,'N_subdiv_phi=',N_subdiv_phi

   CALL single_interp_equal(E_C,PL1Ct,PL1Cp,N_subdiv_theta,N_subdiv_phi,PL3t,PL3p,E_F_sprim)
   !E_F in repere_obs cartesian axes, centered on O1

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  transl_vect=O3-O1
  CALL translate_origin(transl_vect,PL3p,PL3t,grid3_rhat,E_F_sprim)

RETURN

END SUBROUTINE direct_sprim_Huygens

MODULE config_patches

USE ant_refl

IMPLICIT NONE

real(wp) :: rhomaxs,psimaxs      !max rho and psi values for integration
integer :: ipmax           !maximum patch index
real(wp), dimension(:),allocatable :: rmin,rmax,pmin,pmax  !  patch limits indexed by ip
type(vect3),dimension(:),allocatable :: cen_pat_ccar_ip  !cartesian coord of patch centers indexed by ip
integer, dimension(:),allocatable :: ipb,ipe  ! index of begin and end patches at all levels L; indexed by L
integer, dimension(:),allocatable :: iL      !parent patch index; indexed by ip
integer :: NL                    !number of levels
real(wp) :: Rcmean_sur_lamb       !mean radius of level NL patches; used by def_config_obs in mod_config_obs

INTERFACE def_config_patches
 MODULE PROCEDURE def_config_patches
END INTERFACE 

CONTAINS

SUBROUTINE def_config_patches
IMPLICIT NONE
NAMELIST/NUMBER_OF_LEVELS/CL 

real(wp) :: CL
TYPE(vect3)::OM1,OM4,OM2,OM3,OC
real(wp) ::Rcmax,Rcmin,R2,SIZE
real(wp) :: Rc             !, dimension(:),allocatable
integer :: i,ips,ip,irh,L

READ (12,NML=NUMBER_OF_LEVELS)
print *,'CL=',CL
NL=int(log(CL*Dm/2/lambda0)/log(2.D0))
print *,'calcul NL dans config_patches: NL=',NL

!ALLOCATE(Rc(1:(4**(NL+1)-1)/3))
ALLOCATE(rmin(1:(4**(NL+1)-1)/3))
ALLOCATE(rmax(1:(4**(NL+1)-1)/3))
ALLOCATE(pmin(1:(4**(NL+1)-1)/3))
ALLOCATE(pmax(1:(4**(NL+1)-1)/3))
ALLOCATE(cen_pat_ccar_ip(1:(4**(NL+1)-1)/3))
ALLOCATE(ipb(0:NL))
ALLOCATE(ipe(0:NL))
ALLOCATE(iL(1:(4**(NL+1)-1)/3))

rhomaxs=0.5_wp*Dm    !radius of projected integration surface on the parabola
psimaxs=2._wp*pi    
ipmax=(4**(NL+1)-1)/3           !max ip index

Rcmean_sur_lamb=0._wp

!      CALL def_param_geom_unreflparab

      L=0                            ! ZEROTH LEVEL
	  ipb(L)=1                       ! begin patch   
	  ipe(L)=1                       ! end patch
	  ip=1                           ! first patch
 !         cen_pat_ccar_ip(ip)=coord_point_parab(0.,0.)    ! Center point
	  rmin(ip)=0._wp                     ! rho min      PROBABLY NOT NEEDED
          rmax(ip)=rhomaxs                   !       max
	  pmin(ip)=0._wp                     ! psi min
	  pmax(ip)=psimaxs                  !     max
         !patch center calculation
           OM1=coord_point_parab(rmax(ip),pmin(ip))
           OM2=coord_point_parab(rmax(ip),pmin(ip)+pi/2)
	   OM3=coord_point_parab(rmax(ip),pmin(ip)+pi)
           OM4=coord_point_parab(rmax(ip),pmin(ip)+3*pi/2)
print *,'OM1=',OM1
print *,'OM2=',OM2
print *,'OM3=',OM3
print *,'OM4=',OM4
	   O2=0.25_wp*(OM1+OM2+OM3+OM4)
           cen_pat_ccar_ip(ip)=O2
         !calcul Rc du reflecteur 
           R2=MAX(absv(OM1-O2),absv(OM2-O2),absv(OM3-O2),absv(OM4-O2))
           R2=MAX(R2,0.5_wp*Dm)
           SIZE=k0*R2
           print *,'O2=',O2,'R2=',R2

     repere_obs2=repere_obs
     repere_obs2%O=O2


	  iL(ip)=0


      L=1                            ! FIRST LEVEL
	  ipb(L)=ipe(L-1)+1              ! begin patch   
	  do 1 i=1,4
	   ip=ip+1                        ! patch index
           iL(ip)=1                       ! parent patch
           rmin(ip)=0                     ! theta max 
           rmax(ip)=rhomaxs                  !       min
           pmin(ip)=(i-1)*psimaxs/4            ! phi min
           pmax(ip)=i*psimaxs/4                  !     max
 
         !patch center calculation
           OM1=coord_point_parab(rmin(ip),pmin(ip))
	   OM3=coord_point_parab(rmax(ip),pmax(ip))
           OM4=coord_point_parab(rmax(ip),pmin(ip))
           cen_pat_ccar_ip(ip)=(OM1+OM3+OM4)/3._wp
  print *,'L=1, ip=',ip,': OC=',cen_pat_ccar_ip(ip)
          1 continue

          ipe(L)=ip

 

     do 2 L=2,NL                     ! HIGHER LEVELS

 	   IF (L.EQ.NL) THEN 
	    Rcmax=0.
	    Rcmin=100.*lambda0
	   END IF      
	   ipb(L)=ipe(L-1)+1              ! begin patch   
	   do 3 i=ipb(L-1),ipe(L-1)       ! all previous level patches
	    do 4 irh=1,2                  ! subdivision into two along rho
	     do 5 ips=1,2                 !                  two along psi
	      ip=ip+1                     ! patch index
              iL(ip)=i                    ! parent patch
              rmin(ip)=rmin(i)+(irh-1)*(rmax(i)-rmin(i))/2.  ! rho min 
              rmax(ip)=rmin(i)+irh*(rmax(i)-rmin(i))/2.      !       max
              pmin(ip)=pmin(i)+(ips-1)*(pmax(i)-pmin(i))/2.  ! psi min
              pmax(ip)=pmin(i)+ips*(pmax(i)-pmin(i))/2.      !     max

           OM1=coord_point_parab(rmin(ip),pmin(ip))
           OM2=coord_point_parab(rmin(ip),pmax(ip))
	   OM3=coord_point_parab(rmax(ip),pmax(ip))
           OM4=coord_point_parab(rmax(ip),pmin(ip))
           cen_pat_ccar_ip(ip)=0.25_wp*(OM1+OM2+OM3+OM4)
	   OC=cen_pat_ccar_ip(ip)

	     IF (L.EQ.NL) THEN 
!	         print *,ip,rmin(ip),pmin(ip)*180/pi,rmax(ip),pmax(ip)*180/pi
!                print *,absv(OM1-OC),absv(OM2-OC),absv(OM3-OC),absv(OM4-OC)
                Rc=MAX(absv(OM1-OC),absv(OM2-OC),absv(OM3-OC),absv(OM4-OC))
                Rcmean_sur_lamb=Rcmean_sur_lamb+Rc
!	        Rcmax=max(Rcmax,Rc(ip))
!	        Rcmin=min(Rcmin,Rc(ip))
!                print *,ip,Rc(ip)
	     END IF

          5   continue
          4  continue
          3 continue
!	IF (L.EQ.NL) THEN 
!         print *,'Rcmax=',Rcmax,'Rcmin=',Rcmin
!	END IF

       ipe(L)=ip

!     print *,'L=',L,'ipb(L)=',ipb(L),'ipe(L)=',ipe(L)

     2 continue

     do ip=1,ipmax
       cen_pat_ccar_ip(ip)=cen_pat_ccar_ip(ip)-O2       !patch centers with respect to O2
     end do

!     Rcmean_sur_lamb=(Rcmin+Rcmax)/(2*lambda0)
!     print *,'Rcmean_sur_lamb=',Rcmean_sur_lamb
     Rcmean_sur_lamb=Rcmean_sur_lamb/(ipe(NL)-ipb(NL)+1)/lambda0
     print *,'Rcmean_sur_lamb=',Rcmean_sur_lamb

!DEALLOCATE(Rc)
print *,'fin def_config_patches'
END SUBROUTINE def_config_patches


END MODULE config_patches


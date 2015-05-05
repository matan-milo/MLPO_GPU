MODULE data_interpol
!declares useful data for interpolations

USE constantes

IMPLICIT NONE

integer, parameter :: P=2         !2P - order of interpolation (for Cubic P=2)
integer :: P1=P-1       ! number of extra points for theta or phi interpolation
integer ::  NP=2*(P-1)  ! NEW number of extra points in each side of each pattern 
!integer :: N_subdiv_theta,N_subdiv_phi   !number of points in fine array for 1 point in coarse array
!real(wp), dimension(:,:),allocatable :: CC_equal_theta
!real(wp), dimension(:,:),allocatable :: CC_equal_phi

END MODULE data_interpol

program evolve_advection
use real_type_mod, only: dp
use advection_mod
use box_mod
use grid_mod
use patch_mod
use read_parameters_mod
use advection_initial_data_mod
use simulation_mod
use AMR_simulation_mod
use AMR_level_mod

implicit none
type(box) :: base_box, shadow_box
type(grid) :: base_grid, shadow_grid
type(patch) :: base_patch, shadow_patch
! type(patch), allocatable :: child_patches(:)
type(advection) :: advection_sys
type(AMR_simulation) :: advec_AMR_simulation
type(AMR_level), allocatable :: AMR_hierarchy(:)
integer :: beginning, end
real(dp) :: rate
! real(dp), parameter :: pi = acos(-1.0_dp)

!Timing code
call system_clock(beginning, rate)

!#######################################
!# Load Simulation Parameters
!#######################################
call read_params()

call advection_sys%system_init()


!#######################################
!# Create AMR hierarchy
!#######################################

! Create Shadow Patch
if (mod(Nx,2) /= 0) then
    print *, "Base patch resolution is not divisible by 2!"
    print *, "Exiting simulation..."
    stop
end if

call create_base_box(Nx/2,Ngz,shadow_box)

call create_patch_grid(0.0_dp,2.0_dp*pi,shadow_box,shadow_grid)

call create_base_patch(shadow_grid,advection_sys,t0,shadow_patch)

call initialise_advection_data(shadow_patch)

shadow_patch%level = 0


! Create Base Patch
call create_base_box(Nx,Ngz,base_box)

call create_patch_grid(0.0_dp,2.0_dp*pi,base_box,base_grid)

call create_base_patch(base_grid,advection_sys,t0,base_patch)

call initialise_advection_data(base_patch)


call create_AMR_hierarchy(AMR_hierarchy,shadow_patch,base_patch)

AMR_hierarchy(1)%patches(1)%local_error(30:80) = 1.0_dp 
call regrid_AMR_level(AMR_hierarchy,1,0.5_dp)
! call regrid_AMR_level(AMR_hierarchy,2,0.1_dp)

!Initialise simulation
call initialise_AMR_simulation(AMR_hierarchy,0.25_dp,t0,tend,filename,max_levels,1e-6_dp,advec_AMR_simulation)

! Evolvd system
call advec_AMR_simulation%evolve()

! call system_clock(end)
! print *, "elapsed time: ", real(end - beginning) / real(rate)


end program evolve_advection





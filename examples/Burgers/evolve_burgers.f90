program evolve_burgers
use real_type_mod, only: dp
use burgers_mod
use box_mod
use grid_mod
use patch_mod
use read_parameters_mod
use burgers_initial_data_mod
use simulation_mod
use AMR_simulation_mod
use AMR_level_mod

implicit none
type(box) :: base_box, shadow_box
type(grid) :: base_grid, shadow_grid
type(patch) :: base_patch, shadow_patch
! type(patch), allocatable :: child_patches(:)
type(burgers) :: burgers_sys
type(AMR_simulation) :: burgers_AMR_simulation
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

call burgers_sys%system_init()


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

call create_base_patch(shadow_grid,burgers_sys,t0,shadow_patch)

call initialise_burgers_data(shadow_patch)

shadow_patch%level = 0


! Create Base Patch
call create_base_box(Nx,Ngz,base_box)

call create_patch_grid(0.0_dp,2.0_dp*pi,base_box,base_grid)

call create_base_patch(base_grid,burgers_sys,t0,base_patch)

call initialise_burgers_data(base_patch)

! Create AMR hierarchy
max_levels = 5
call create_AMR_hierarchy(AMR_hierarchy,shadow_patch,base_patch,max_levels)


!#######################################
!# Initialise Simulation
!#######################################

!Initialise simulation
call initialise_AMR_simulation(AMR_hierarchy,0.25_dp,t0,tend,filename,max_levels,0.1_dp,burgers_AMR_simulation)

! Evolvd system
call burgers_AMR_simulation%evolve()

call system_clock(end)
print *, "elapsed time: ", real(end - beginning) / real(rate)


end program evolve_burgers





program evolve_euler
use real_type_mod, only: dp
use euler_mod
use box_mod
use grid_mod
use patch_mod
use read_parameters_mod
use euler_initial_data_mod
use simulation_mod
use AMR_simulation_mod
use AMR_level_mod
use simulation_mod

implicit none
type(box) :: base_box, shadow_box
type(grid) :: base_grid, shadow_grid
type(patch) :: base_patch, shadow_patch
! type(patch), allocatable :: child_patches(:)
type(euler) :: euler_sys
type(simulation) :: euler_sim
type(AMR_simulation) :: euler_AMR_simulation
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

call euler_sys%system_init()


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

call create_patch_grid(0.0_dp,100.0_dp,shadow_box,shadow_grid)

call create_base_patch(shadow_grid,euler_sys,t0,shadow_patch)

call initialise_euler_data(shadow_patch)

shadow_patch%level = 0


! Create Base Patch
call create_base_box(Nx,Ngz,base_box)

call create_patch_grid(0.0_dp,100.0_dp,base_box,base_grid)

call create_base_patch(base_grid,euler_sys,t0,base_patch)

call initialise_euler_data(base_patch)

! Cretae AMR hierarchy
call create_AMR_hierarchy(AMR_hierarchy,shadow_patch,base_patch,max_levels)


!#######################################
!# Initialise Simulation
!#######################################

!Initialise simulation
call initialise_AMR_simulation(AMR_hierarchy,0.1_dp,t0,tend,filename,max_levels,0.005_dp,euler_AMR_simulation)

! Evolve system
call euler_AMR_simulation%evolve()


! Create Base Patch
! call create_base_box(Nx,Ngz,base_box)

! call create_patch_grid(0.0_dp,10.0_dp,base_box,base_grid)

! call create_base_patch(base_grid,euler_sys,t0,base_patch)

! call initialise_euler_data(base_patch)

! call initialise_simulation(base_patch,0.3_dp,t0,tend,filename,euler_sim)

! call euler_sim%evolve_system()


call system_clock(end)
print *, "elapsed time: ", real(end - beginning) / real(rate)


end program evolve_euler





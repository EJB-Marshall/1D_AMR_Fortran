module AMR_simulation_mod
    use real_type_mod, only: dp
    use AMR_level_mod
    use AMR_timestepping_mod, only: rk4_AMR, rk4_AMR_level
    use patch_mod
    use hdf5_IO_AMR_mod

    implicit none

    type AMR_simulation 

    real(dp) :: t0, tend, CFL
    type(AMR_level), allocatable :: AMR_hierarchy(:)
    character(len=128) :: filename
    integer :: max_levels ! Max number of levels of AMR hierarchy
    real(dp) :: threshold ! Error threshold for regridding

    ! Grid level N should check for refinement every 2*(N-1) steps
    ! For example level 2 needs to take 2*iteration_steps(2) to be 
    ! aligned in time with level 1. 
    integer, allocatable :: iteration_steps(:) 

    integer :: regrid_count

    contains

    procedure :: evolve
    procedure :: evolve_one_step

    end type AMR_simulation

    contains

    !------------------------------------------
    ! Evolve the base level of AMR hierarchy
    !------------------------------------------
    subroutine evolve(this)
        implicit none
        class(AMR_simulation), intent(inout) :: this
        real(dp) :: dt, tsave
        !# File and Storage Buffer Variables
        ! integer, parameter :: buffer_size = 1000
        ! real(dp), allocatable :: solution_buffer(:,:,:)
        ! real(dp) :: time_buffer(buffer_size)
        ! integer :: buffer_index = 0
        integer :: steps !, step_count
        integer :: Nx_base, Nvar_base
        real(dp) :: x_min, x_max
        ! integer :: i, num_patches

        !-----------------------------
        ! HDF Setup
        !-----------------------------

        Nx_base = this%AMR_hierarchy(1)%patches(1)%cgrid%Nx
        Nvar_base = this%AMR_hierarchy(1)%patches(1)%system%Nvar
        x_min = this%AMR_hierarchy(1)%patches(1)%cgrid%x_min
        x_max = this%AMR_hierarchy(1)%patches(1)%cgrid%x_max

        ! Allocate buffer and save initial data
        ! allocate(solution_buffer(Nx_base, Nvar_base, buffer_size))
        ! buffer_index = 1
        ! solution_buffer(:,:, buffer_index) = this%AMR_hierarchy(1)%patches(1)%tl_current%soln(1:Nx_base,:)

        ! Adjust how frequently we save data

        tsave = this%t0 + 0.01_dp ! Save every tsave increments of coordinate time

        ! step_count = 40 ! Save every step_count amount of time steps


        ! Initialise HDF5 File and write initial data
        call initialise_hdf(trim(this%filename),Nx_base,x_min,x_max)
        call write_AMR_timestep(this%AMR_hierarchy,this%t0,this%max_levels)

        !-----------------------------
        ! Set regridding counter
        !-----------------------------
        this%regrid_count = 0

        !-----------------------------
        ! Set initial timestep
        !-----------------------------

        ! Set timestep for shadow grid
        dt = 2.0_dp*this%CFL * this%AMR_hierarchy(1)%patches(1)%cgrid%dx
    
        !-----------------------------
        ! Main Evolution Loop
        !-----------------------------

        do while (this%t0 < this%tend)

            ! Adjust timestep using characteristic speeds computed on base grid
            dt = min(2.0_dp*this%CFL*this%AMR_hierarchy(1)%patches(1)%cgrid%dx/this%AMR_hierarchy(1)%patches(1)%system%CS_x, &
                    2.0_dp*this%CFL*this%AMR_hierarchy(1)%patches(1)%cgrid%dx)


            ! Force code to finish at correct time
            if (this%t0 + dt > this%tend) then
                dt = this%tend - this%t0
            end if

            ! Force code to save every tsave interval
            if (this%t0 + dt > tsave) then
                dt = tsave - this%t0
            end if

            steps = steps + 1

            ! Iterate regrid counter
            ! this%regrid_count = this%regrid_count + 1
            this%regrid_count = 1


            ! Evolve in time using Berger-Oliger recursive timestepping
            call this%evolve_one_step(0,dt)
            this%t0 = this%t0 + dt

            ! if (this%regrid_count == 4) then
            !     this%regrid_count = 0
            ! end if

            
            ! print *, this%t0
            

            !# Save solution data every X timesteps
            ! if (steps == step_count) then 

            !     ! time_buffer(buffer_index) = this%t0
            !     ! tsave = tsave + 0.01_dp
            !     ! print *, "t is", this%t0
            !     ! print *, "dt is", dt
            !     ! print *, " "
                
            !     ! Save buffer array to file when full
            !     ! if (buffer_index == buffer_size) then
            !     !     call write_to_hdf(solution_buffer,time_buffer,buffer_index,Nx,Ny,Nvar)
            !     !     buffer_index = 0
            !     ! end if

            !     call write_AMR_timestep(this%AMR_hierarchy,this%t0,this%max_levels)
                    
            !     steps = 0
            ! end if
            
            !# Future Saving
            if (this%t0 >= tsave) then 
                ! buffer_index = buffer_index + 1
                ! solution_buffer(:,:, buffer_index) = this%AMR_hierarchy(1)%patches(1)%tl_current%soln(1:Nx_base,:)

                ! time_buffer(buffer_index) = this%t0
                tsave = tsave + 0.01_dp
                ! print *, "t is", this%t0
                ! print *, "dt is", dt
                ! print *, " "
                
                ! Save buffer array to file when full
                ! if (buffer_index == buffer_size) then
                !     call write_to_hdf(solution_buffer,time_buffer,buffer_index,Nx_base,Nvar_base)
                !     buffer_index = 0
                ! end if

                ! num_patches = 0
                ! do i = 1, this%max_levels
                !     num_patches = num_patches + this%AMR_hierarchy(i)%n_patches
                ! end do
                ! print *, "There are ", num_patches, " patches at t = ", this%t0
                ! print *, "The max_level has ", this%AMR_hierarchy(this%max_levels)%n_patches, " patches"


                call write_AMR_timestep(this%AMR_hierarchy,this%t0,this%max_levels)
                
            end if


        end do

        ! Save any remaining data in buffer array
        ! if (buffer_index > 0) then
        !     call write_to_hdf(solution_buffer,time_buffer,buffer_index,Nx_base,Nvar_base)
        ! end if

        ! Close HDF file
        call close_hdf()
        ! deallocate(solution_buffer)

    end subroutine evolve


    !--------------------------------------
    ! Berger-Oliger Recursive Routine
    !--------------------------------------
    recursive subroutine evolve_one_step(this,level,dt)
        implicit none
        class(AMR_simulation), intent(inout) :: this
        integer, intent(in) :: level
        real(dp), intent(in) :: dt
        integer :: i


        !------------------------- START NOT PERIODIC BC RK LOOP --------------------------------------

        ! First, we evolve all patches at this level
        do i = 1, this%AMR_hierarchy(level)%n_patches

            associate(current_patch =>this%AMR_hierarchy(level)%patches(i))

            ! Switch timelevels (i.e. tl_current is now tl_previous and vice versa)
            call current_patch%swap_timelevels()
            current_patch%dt = dt

            ! Update solution using Runge Kutta routine
            call rk4_AMR(this%AMR_hierarchy, i, dt, level, this%iteration_steps)

            ! Update time after a single timestep
            current_patch%tl_current%t = current_patch%tl_current%t + dt
            current_patch%t = current_patch%t + dt

            ! Update patch iterations
            current_patch%iterations = current_patch%iterations + this%iteration_steps(level)

            end associate

        end do

        !------------------------- END NOT PERIODIC BC RK LOOP -----------------------------------------

        !------------------------- START PERIODIC BC RK LOOP --------------------------------------

        ! call rk4_AMR_level(this%AMR_hierarchy,dt,level,this%iteration_steps)


        !------------------------- END PERIODIC BC RK LOOP -----------------------------------------


        ! Check if patches on level+1 need to be evolved
        if (level + 1 <= this%max_levels) then
            if (this%AMR_hierarchy(level+1)%n_patches /= 0) then
                call this%evolve_one_step(level+1,dt/2.0_dp)
                call this%evolve_one_step(level+1,dt/2.0_dp)
            end if
        end if


        ! If level N has taken 2*(N-1) steps, then restrict patches and check for regridding
        if ((level >= 1)) then
            if ((this%AMR_hierarchy(level)%patches(1)%iterations == this%AMR_hierarchy(level-1)%patches(1)%iterations)) then ! Check that child and parent are aligned in time
                ! The check for iterations just uses the first patches on current and parent levels, rather than the
                ! each patch's specific parent. In principle this shouldn't matter because we evolve all patches
                ! on a level before restricting/regridding but worth being aware of...
                
                ! Inject fine grid data to coarse parent, calculate error estimate
                call restrict_level(this%AMR_hierarchy,level,this%threshold)

                ! Reflux boundaries
                call reflux_boundaries(this%AMR_hierarchy,level)

                ! Currently need to regrid every time levels are synchronised otherwise conservation is lost
                ! Need to figure out what is causing this...
                if ((this%regrid_count == 1) .and. (level < this%max_levels)) then 
                    ! Check for regridding, construct child patches at level+1 if necessary
                    call regrid_AMR_level(this%AMR_hierarchy,level,this%threshold,this%max_levels)
                end if



            end if
        end if
        

    end subroutine evolve_one_step



    subroutine initialise_AMR_simulation(AMR_hierarchy,CFL,t0, tend, filename, max_levels, threshold, sim_obj)
        implicit none
        type(AMR_level), intent(in) :: AMR_hierarchy(0:)
        type(AMR_simulation), intent(out) :: sim_obj
        real(dp), intent(in) :: CFL, t0, tend
        character(len=128), intent(in) :: filename
        integer, intent(in) :: max_levels
        real(dp), intent(in) :: threshold
        integer :: i
        
        sim_obj%AMR_hierarchy = AMR_hierarchy
        sim_obj%CFL = CFL
        sim_obj%t0 = t0
        sim_obj%tend = tend
        sim_obj%filename = filename
        sim_obj%max_levels = max_levels
        allocate(sim_obj%iteration_steps(0:max_levels))

        do i = 0, max_levels
            sim_obj%iteration_steps(i) = 2**(max_levels-i)
        end do

        sim_obj%threshold = threshold
        
    end subroutine initialise_AMR_simulation

end module AMR_simulation_mod
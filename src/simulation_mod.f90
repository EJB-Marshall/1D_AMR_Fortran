module simulation_mod
    use real_type_mod, only: dp
    use patch_mod
    use timestepping_mod, only: rk4
    use hdf5_IO_mod
    implicit none

    ! public
    ! private


    type :: simulation 

    real(dp) :: CFL, t0, tend
    type(patch) :: patches
    character(len=128) :: filename
    

    contains 
    
    procedure :: evolve_system
    

    end type simulation


    contains

    subroutine evolve_system(this)
        implicit none
        class(simulation), intent(inout) :: this
        integer :: Nx, Nvar 
        real(dp) :: dt, tsave

        !# File and Storage Buffer Variables
        integer, parameter :: buffer_size = 1000
        real(dp), allocatable :: solution_buffer(:,:,:)
        real(dp) :: time_buffer(buffer_size)
        integer :: buffer_index = 0
        integer :: steps, step_count


        Nx = this%patches%cgrid%Nx
        Nvar = this%patches%system%Nvar

        !-----------------------------
        ! HDF Setup
        !-----------------------------

        ! Allocate buffer and save initial data
        allocate(solution_buffer(Nx, Nvar, buffer_size))
        buffer_index = 1
        solution_buffer(:,:, buffer_index) = this%patches%tl_current%soln(1:Nx,:)


        ! Adjust how frequently we save data

        tsave = this%t0 + 0.01_dp ! Save every (tsave-t0) increments of coordinate time

        ! step_count = 10 ! Save every step_count amount of time steps


        ! Initialise HDF5 File
        call initialise_hdf(trim(this%filename),this%patches,buffer_size)


        !-----------------------------
        ! Set initial timestep
        !-----------------------------

        ! Set timestep - This needs to be updated to account for characteristic speeds etc.
        dt = this%CFL * this%patches%cgrid%dx
    
        !-----------------------------
        ! Main Evolution Loop
        !-----------------------------

        do while (this%t0 < this%tend)


            dt = min(this%CFL*this%patches%cgrid%dx/this%patches%system%CS_x, &
                    this%CFL*this%patches%cgrid%dx)


            ! Force code to finish at correct time
            if (this%t0 + dt > this%tend) then
                dt = this%tend - this%t0
            end if

            ! Force code to save every tsave interval
            if (this%t0 + dt > tsave) then
                dt = tsave - this%t0
            end if

            steps = steps + 1

            

            ! Update solution using Runge Kutta routine
            call rk4(this%patches,dt)

            ! Update time after a single timestep
            ! This needs to be cleaned up! Don't need to store time in simulation and patches (why is each patch storing time twice?)
            this%t0 = this%t0 + dt
            this%patches%tl_current%t = this%patches%tl_current%t + dt
            this%patches%t = this%patches%t + dt

            
            
            !# Save solution data every X timesteps
            ! if (steps == step_count) then 
            !     buffer_index = buffer_index + 1
            !     do p = 1,6
            !         solution_buffer(p,:,:,:, buffer_index) = this%patches%tl_current%soln(1:Nx,1:Ny,:)
            !     end do 

            !     time_buffer(buffer_index) = this%t0
            !     tsave = tsave + 0.01_dp
            !     ! print *, "t is", this%t0
            !     ! print *, "dt is", dt
            !     ! print *, " "
                
            !     ! Save buffer array to file when full
            !     if (buffer_index == buffer_size) then
            !         call write_to_hdf(solution_buffer,time_buffer,buffer_index,Nx,Ny,Nvar)
            !         buffer_index = 0
            !     end if
                    
            !     steps = 0
            ! end if

            
            !# Future Saving
            if (this%t0 >= tsave) then 
                buffer_index = buffer_index + 1
                solution_buffer(:,:, buffer_index) = this%patches%tl_current%soln(1:Nx,:)

                time_buffer(buffer_index) = this%t0
                tsave = tsave + 0.01_dp
                ! print *, "t is", this%t0
                ! print *, "dt is", dt
                ! print *, " "
                
                ! Save buffer array to file when full
                if (buffer_index == buffer_size) then
                    call write_to_hdf(solution_buffer,time_buffer,buffer_index,Nx,Nvar)
                    buffer_index = 0
                end if
                
            end if


        end do

        ! Save any remaining data in buffer array
        if (buffer_index > 0) then
            call write_to_hdf(solution_buffer,time_buffer,buffer_index,Nx,Nvar)
        end if

        ! Close HDF file
        call close_hdf()
        deallocate(solution_buffer)


    end subroutine evolve_system



    subroutine initialise_simulation(patches,CFL,t0, tend, filename, sim_obj)
        implicit none
        type(patch), intent(in) :: patches
        type(simulation), intent(out) :: sim_obj
        real(dp) :: CFL, t0, tend
        character(len=128) :: filename
        
        sim_obj%patches = patches
        sim_obj%CFL = CFL
        sim_obj%t0 = t0
        sim_obj%tend = tend
        sim_obj%filename = filename
        

        
    end subroutine initialise_simulation
    
    
end module simulation_mod
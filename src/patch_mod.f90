module patch_mod
    use real_type_mod, only: dp
    use grid_mod
    use timelevel_mod
    use pde_system_mod
    implicit none

    !!################################ PATCH MOD ###############################################
    !!                       
    !! A patch links the grid, solution data, and PDE system together.
    !! It is essentially a grid with solution data. 
    !!
    !! cgrid - The computational grid \
    !! p_num - The patch number (w.r.t Ronchi et al. patch numbering) \
    !! tl_current - The current timelevel (i.e. solution data) \
    !! tl_previous - The previous timelevel (i.e. solution data) \
    !! system - The PDE system which is being solved \
    !!#########################################################################################


    type :: patch

        type(grid) ::  cgrid
        real(dp) :: t 
        real(dp) :: dt
        type(timelevel), allocatable :: tl_current 
        type(timelevel), allocatable :: tl_previous 
        real(dp), allocatable :: local_error(:)
        class(pde_system), allocatable :: system
        integer :: iterations
        
        ! In order to find parent/child grids in the AMR hierarchy 
        ! we store the patch's own level, and the indices of its parents/children
        integer :: level
        integer :: patch_index ! Index of patch on the AMR hierarchy
        integer :: parent_index
        integer :: num_children
        integer, allocatable :: child_indices(:)


        ! Flux register - used to correct conservation errors at fine-coarse boundaries
        real(dp), allocatable :: flux_register(:,:)

        ! Temporary array for storing Runge-Kutta substep updates
        real(dp), allocatable :: RK_tmp(:,:)

        contains 

        procedure :: swap_timelevels

    end type patch

    contains 

    !#----------------------------------------------
    !# Swap timelevels
    !#---------------------------------------------- 

    subroutine swap_timelevels(this)
        !-----------------------------------------------------
        !! Swaps the timelevels at the start of each timestep
        !-----------------------------------------------------
        implicit none
        class(patch) :: this
        type(timelevel), allocatable :: temp_tl
    
        ! Switch solution data between timelevels
        ! Move_alloc exchanges memory ownership instead of copying
        ! so it should be faster...
        call move_alloc(this%tl_current, temp_tl)
        call move_alloc(this%tl_previous, this%tl_current)
        call move_alloc(temp_tl, this%tl_previous)

        ! Update time
        this%tl_current%t = this%tl_previous%t


    end subroutine swap_timelevels
    
    !#----------------------------------------------
    !# Create Base Patch
    !#---------------------------------------------- 

    subroutine create_base_patch(new_grid,sys,t0,new_patch)
        implicit none
        type(grid), intent(in) :: new_grid
        class(pde_system), intent(in) :: sys
        real(dp), intent(in) :: t0
        integer :: Nx, Ngz, Nvar
        type(patch), intent(inout) :: new_patch

        ! Grid size and number of variables
        Nx = new_grid%Nx
        Ngz = new_grid%Ngz
        Nvar = sys%Nvar

        ! Set initial time + timestep
        new_patch%t = t0
        new_patch%dt = 0.0_dp

        ! Set AMR level, child indices etc.
        new_patch%level = 1
        allocate(new_patch%child_indices(0))
        new_patch%num_children = 0
        new_patch%patch_index = 1
        new_patch%parent_index = 1 ! This should only be used if we incorporate a shadow grid for truncation error estimates

        ! Set the grid
        new_patch%cgrid = new_grid

        ! Set iterations
        new_patch%iterations = 0

        ! Set initial error
        allocate(new_patch%local_error(1-Ngz:Nx+Ngz))
        new_patch%local_error = 0.0_dp
        
        ! Allocate the PDE system
        if (allocated(new_patch%system)) deallocate(new_patch%system)
        allocate(new_patch%system, source=sys)
        
        
        ! Allocate time level objects
        allocate(new_patch%tl_current)
        allocate(new_patch%tl_previous)
        
        ! Allocate solution arrays with ghost zones
        allocate(new_patch%tl_current%soln(1-Ngz:Nx+Ngz, Nvar))
        allocate(new_patch%tl_previous%soln(1-Ngz:Nx+Ngz, Nvar))

        
        ! Initialise arrays
        new_patch%tl_current%soln = 0.0_dp
        new_patch%tl_current%t = t0
        new_patch%tl_previous%soln = 0.0_dp
        new_patch%tl_previous%t = t0

        ! Initialise the flux register
        allocate(new_patch%flux_register(2,new_patch%system%Nvar))
        new_patch%flux_register = 0.0_dp
        allocate(new_patch%system%flux(0:Nx,new_patch%system%Nvar))
        new_patch%system%flux = 0.0_dp

        ! Initialise the RK_tmp array
        allocate(new_patch%RK_tmp(1-Ngz:Nx+Ngz, Nvar))
        new_patch%RK_tmp = 0.0_dp



    end subroutine create_base_patch


    !#----------------------------------------------
    !# Create Child Patch
    !#---------------------------------------------- 

    subroutine create_child_patch(parent,child_grid,t0,child_patch)
        !-----------------------------------------------------
        !! Create child patch for given parent patch. \
        !! Child data is filled in using slope-limited
        !! piecewise linear interpolation.
        !-----------------------------------------------------
        implicit none
        type(patch), intent(in) :: parent
        type(grid), intent(in) :: child_grid
        real(dp), intent(in) :: t0
        type(patch), intent(out) :: child_patch
        real(dp) :: ratio, phi, u_left, u_right
        integer :: i, k, Nx, Ngz, Nvar, child_index

        child_patch%cgrid = child_grid
        allocate(child_patch%system, source=parent%system)
        child_patch%t = t0
        child_patch%dt = 0.0_dp

        Nx = child_grid%Nx
        Ngz = child_grid%Ngz
        Nvar = parent%system%Nvar

        ! Allocate time level objects
        allocate(child_patch%tl_current)
        allocate(child_patch%tl_previous)

        ! Set child timelevel time
        child_patch%tl_current%t = t0
        child_patch%tl_previous%t = t0

        ! Set iterations
        child_patch%iterations = 0

        ! Set initial error
        allocate(child_patch%local_error(1-Ngz:Nx+Ngz))
        child_patch%local_error = 0.0_dp

        ! Allocate child solution arrays 
        allocate(child_patch%tl_current%soln(1-Ngz:Nx+Ngz, Nvar))
        allocate(child_patch%tl_previous%soln(1-Ngz:Nx+Ngz, Nvar))

        ! Use linear interpolation to fill in child data
        do k = 1, parent%system%Nvar
            do i = child_grid%grid_box%boundaries(1)-1, child_grid%grid_box%boundaries(2)+1

            ratio = (parent%tl_current%soln(i,k) - parent%tl_current%soln(i-1,k))&
                    /(parent%tl_current%soln(i+1,k) - parent%tl_current%soln(i,k) + 1e-16_dp) 

            ! Minmod limiter
            phi = max(0.0_dp,min(1.0_dp,ratio))

            ! Compute the child states using slope-limited linear interpolation
            ! Since our new cell centres are ∆x/4 away from the previous 
            ! centre we must have 0.25 in front of limiter terms
            u_right= parent%tl_current%soln(i,k) + 0.25_dp*phi*(parent%tl_current%soln(i+1,k) - parent%tl_current%soln(i,k))

            u_left = parent%tl_current%soln(i,k) - 0.25_dp*phi*(parent%tl_current%soln(i+1,k) - parent%tl_current%soln(i,k))


            ! Fill child timelevels
            child_index = 2*(i - (child_grid%grid_box%boundaries(1))) + 1 
            
            child_patch%tl_current%soln(child_index,k) = u_left
            child_patch%tl_current%soln(child_index+1,k) = u_right

            child_patch%tl_previous%soln(child_index,k) = u_left
            child_patch%tl_previous%soln(child_index+1,k) = u_right

            end do
        end do

        


        ! Set AMR level of child
        child_patch%level = parent%level + 1

        ! Assign parent's patch index
        child_patch%parent_index = parent%patch_index

        ! Patch index - this is set by regridding routine!
        child_patch%patch_index = 0 

        !Assign child indices/number of children
        allocate(child_patch%child_indices(0))
        child_patch%num_children = 0


        ! Initialise the flux register
        allocate(child_patch%flux_register(2,child_patch%system%Nvar))
        child_patch%flux_register = 0.0_dp
        if (allocated(child_patch%system%flux)) deallocate(child_patch%system%flux)
        allocate(child_patch%system%flux(0:Nx, child_patch%system%Nvar))
        child_patch%system%flux = 0.0_dp

        ! Initialise the RK_tmp array
        allocate(child_patch%RK_tmp(1-Ngz:Nx+Ngz, Nvar))
        child_patch%RK_tmp = 0.0_dp


    end subroutine create_child_patch

    
        

end module patch_mod

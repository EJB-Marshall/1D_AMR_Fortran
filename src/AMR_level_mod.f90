module AMR_level_mod
    use real_type_mod, only: dp
    ! use read_parameters_mod, only: max_levels
    use patch_mod
    implicit none

    type AMR_level

        type(patch), allocatable :: patches(:)
        integer :: n_patches

    end type AMR_level

    contains

    !################################################
    !# Create initial grid hierarchy
    !################################################
    subroutine create_AMR_hierarchy(AMR_hierarchy, shadow_patch, base_patch,max_levels)
        implicit none
        type(AMR_level), allocatable, intent(inout) :: AMR_hierarchy(:)
        type(patch), intent(in) :: shadow_patch
        type(patch), intent(in) :: base_patch
        integer, intent(in) :: max_levels
        integer :: i

        allocate(AMR_hierarchy(0:max_levels))

        ! Allocate shadow patch
        allocate(AMR_hierarchy(0)%patches(1))
        AMR_hierarchy(0)%patches = shadow_patch
        AMR_hierarchy(0)%n_patches = 1

        ! Allocate base patch
        allocate(AMR_hierarchy(1)%patches(1))
        AMR_hierarchy(1)%patches = base_patch
        AMR_hierarchy(1)%n_patches = 1

        ! All higher levels initially have size zero
        do i = 2,max_levels

            allocate(AMR_hierarchy(i)%patches(0)) 
            AMR_hierarchy(i)%n_patches = 0

        end do


    end subroutine create_AMR_hierarchy


    !#################################################
    !# Restriction Operator
    !#################################################

    subroutine restrict_level(AMR_hierarchy,level,threshold)
        !-----------------------------------------------------
        !! Updates parent grid with data from child and
        !! computes the local error for re-grdding process.
        !-----------------------------------------------------
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:)
        integer, intent(in) :: level
        real(dp), intent(in) :: threshold
        real(dp) :: update_coarse, eps, max_soln
        integer :: i, k, Nx, Ngz, Nvar, parent_index, child_index
        ! real(dp), allocatable :: child_error_tmp(:,:)

        
        do i = 1, AMR_hierarchy(level)%n_patches

            associate(child => AMR_hierarchy(level)%patches(i))

            ! Reset local error of child
            child%local_error = 0.0_dp
            Nx = child%cgrid%Nx
            Ngz = child%cgrid%Ngz
            Nvar = child%system%Nvar

            ! allocate(child_error_tmp(1-Ngz:Nx+Ngz,Nvar))
            ! child_error_tmp = 0.0_dp

            do k = 1, Nvar

                do parent_index = child%cgrid%grid_box%boundaries(1), child%cgrid%grid_box%boundaries(2)

                    child_index = 2*(parent_index - (child%cgrid%grid_box%boundaries(1))) + 1

                    ! Take average of child cells contained in parent cell
                    update_coarse = 0.5_dp*(child%tl_current%soln(child_index,k) + child%tl_current%soln(child_index+1,k)) 

                    ! Estimate truncation error - currently just a simple difference between parent and child
                    ! child_error_tmp(child_index:child_index+1,k) &
                    ! = abs(update_coarse - AMR_hierarchy(child%level-1)%patches(child%parent_index)%tl_current%soln(parent_index,k))


                    ! Update parent solution 
                    AMR_hierarchy(child%level-1)%patches(child%parent_index)%tl_current%soln(parent_index,k) = update_coarse


                end do

            end do

            ! Estimate error using undivided central differences (Inspired by Clawpack)
            ! child%local_error(1:Nx) = maxval(abs(child%tl_current%soln(2:Nx+1,:) - child%tl_current%soln(0:Nx-1,:)),2)

            ! Estimate error using normalised central differences (Inspired by Clawpack)
            ! max_soln = max(maxval(abs(child%tl_current%soln(1:Nx,:))), 1.0e-10_dp)
            ! child%local_error(1:Nx) = maxval(abs(child%tl_current%soln(2:Nx+1,:) - child%tl_current%soln(0:Nx-1,:)),2)/max_soln

            ! Löhner Error Estimate (see page 325 of "An adaptive finite element scheme
            ! for transient problems in CFD", Rainald Löhner, 1987 )
            eps = 0.001_dp
            child%local_error(1:Nx) = maxval(abs(child%tl_current%soln(2:Nx+1,:) - 2.0_dp*child%tl_current%soln(1:Nx,:) +  child%tl_current%soln(0:Nx-1,:))&
                                        /(abs(child%tl_current%soln(2:Nx+1,:) - child%tl_current%soln(1:Nx,:)) + abs(child%tl_current%soln(1:Nx,:) - child%tl_current%soln(0:Nx-1,:)) &
                                        + eps*( abs(child%tl_current%soln(2:Nx+1,:)) + 2.0_dp*abs(child%tl_current%soln(1:Nx,:)) + abs(child%tl_current%soln(0:Nx-1,:)))), 2)


            ! Use truncation error estimate
            ! child%local_error(1:Nx) = maxval(child_error_tmp(1:Nx,:),2)
            ! deallocate(child_error_tmp)

            end associate

        end do

        ! Update error flags for periodic BCs if necessary
        ! if (any(AMR_hierarchy(level)%patches(1)%local_error(1:3) > threshold) .and. (AMR_hierarchy(level)%patches(1)%cgrid%grid_box%boundary_type(1))) then

        !     AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%local_error(&
        !     AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx-2:AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx) = 1e6_dp
            
        ! end if

        ! if (any(AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%local_error(Nx-2:Nx) > threshold) .and. (AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%grid_box%boundary_type(2))) then

        !     AMR_hierarchy(level)%patches(1)%local_error(1:3) = 1e6_dp
            
        ! end if



    end subroutine restrict_level


    !#################################################
    !# Regrid Patch
    !#################################################

    subroutine regrid_patch(AMR_hierarchy, level, patch_idx,threshold,child_patches)
        !-----------------------------------------------------
        !! Flags points where re-gridding needs to occur
        !! and constructs child patches, if necessary.
        !-----------------------------------------------------
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:)
        integer, intent(in) :: level, patch_idx
        real(dp), intent(in) :: threshold
        type(patch), allocatable, intent(out) :: child_patches(:)
        logical, allocatable :: error_flag(:), error_flag2(:)
        type(box), allocatable :: child_boxes(:)
        type(grid), allocatable :: child_grids(:)
        integer, allocatable :: starts(:), ends(:)
        integer :: i, Nx, Ngz, n_boxes

        ! Temporary quantities for intialising boxes, grids etc.
        type(box) :: bbox_tmp
        integer :: boundaries_tmp(2)
        logical :: boundary_type_tmp(2)
        type(grid) :: grid_tmp
        real(dp) :: x_min_tmp, x_max_tmp
        type(patch) :: patch_tmp

        associate(patch_current => AMR_hierarchy(level)%patches(patch_idx))

        Nx = patch_current%cgrid%Nx
        Ngz = patch_current%cgrid%Ngz

        ! Allocate error flag arrays
        allocate(error_flag(1-Ngz:Nx+Ngz))
        allocate(error_flag2(1-Ngz:Nx+Ngz))

        ! Copy error from child grids to ensure grandchild grids are nested correctly
        call update_error_from_child(AMR_hierarchy,threshold,level, patch_idx)
        
        ! Fill boolean arrays with flagged cells
        error_flag = patch_current%local_error > threshold
        error_flag2 = error_flag

        ! Reset ghost cells to false, so they are not refined
        error_flag2(:0) = .False.
        error_flag2(Nx+1:) = .False.


        ! Flag error if any cells within Ngz of i are flagged 
        ! This creates what Pretorius calls the "buffer zone". 
        ! For Ngz = 2, we flag two buffer cells (on each boundary) which corresponds to 8 child buffer cells. 
        ! This might be too many or too few, needs further testing
        do i = 1, Nx 
            error_flag2(i) = error_flag(i) .or. any(error_flag(i-Ngz:i+Ngz))
        end do



        ! Reset error flags for the ghost cells.
        ! If parent boundary is internal reset flag 1 cell away from boundary of parent.
        ! This ensures no child grid entirely refines its parent except when touching an external boundary.
        ! This is stated to occur in step (2) of the Berger-Colella regridding algorithm,
        ! see pg. 73 of Berger-Colella 1989. 
        ! East et al.  do something similar by not allowing a single cell to be both type A and B,
        ! see East et al. "Hydrodynamics in Full General Relativity with Conservative AMR" 2012.
        if (patch_current%cgrid%grid_box%boundary_type(1)) then
            error_flag2(:0) = .False. ! If parent boundary is external, we allow refinement to the outer boundary
        else
            error_flag2(:1) = .False. !# If parent boundary is internal, insert 1 cell buffer between new child grid and parent boundary
        end if

        if (patch_current%cgrid%grid_box%boundary_type(2)) then
            error_flag2(Nx+1:) = .False.
        else
            error_flag2(Nx:) = .False.
        end if

        ! Find number of boundary boxes
        n_boxes = 0
        do i = 1, Nx
            if (.not.(error_flag2(i-1)) .and. error_flag2(i)) then
                n_boxes = n_boxes + 1
            end if
        end do

        ! If n_boxes = 0, exit early
        if (n_boxes == 0) then
            allocate(child_patches(0)) ! Child patch array returned with size(child_patches) = 0
            return
        end if

        ! Allocate size of child box, grid, patch arrays 
        allocate(starts(n_boxes))
        allocate(ends(n_boxes))
        allocate(child_boxes(n_boxes))
        allocate(child_grids(n_boxes))
        allocate(child_patches(n_boxes))


        ! Find boundaries of boxes 
        n_boxes = 0
        do i = 1, Nx
            if ((.not.(error_flag2(i-1))) .and. (error_flag2(i))) then
                n_boxes = n_boxes + 1
                starts(n_boxes) = i
            elseif ((error_flag2(i)) .and. (.not.(error_flag2(i+1))))  then
                ends(n_boxes) = i
            end if
        end do

        ! Create the child boxes, grids, and patches
        do i = 1, n_boxes
            boundaries_tmp(1) = starts(i)
            boundaries_tmp(2) = ends(i)
            boundary_type_tmp = [.False.,.False.]
            
            ! Check if the child grid contains external boundaries
            if (boundaries_tmp(1) == 1) then
                boundary_type_tmp(1) = patch_current%cgrid%grid_box%boundary_type(1)
            end if

            if (boundaries_tmp(2) == Nx) then
                boundary_type_tmp(2) = patch_current%cgrid%grid_box%boundary_type(2)
            end if

            ! Create the box
            call create_bbox(boundaries_tmp,boundary_type_tmp,Ngz,bbox_tmp)

            ! Create the grid
            x_min_tmp = patch_current%cgrid%x_min + (boundaries_tmp(1) - 1) * patch_current%cgrid%dx
            x_max_tmp = patch_current%cgrid%x_min + (boundaries_tmp(2)) * patch_current%cgrid%dx
            call create_patch_grid(x_min_tmp,x_max_tmp,bbox_tmp,grid_tmp)

            ! Create the patch
            call create_child_patch(patch_current,grid_tmp,patch_current%t,patch_tmp)

            patch_tmp%iterations = patch_current%iterations ! Update iterations to match parent

            child_patches(i) = patch_tmp

        end do

        end associate


    end subroutine regrid_patch


    !################################################
    !# Update level of hierarchy with new patches
    !################################################

    subroutine regrid_AMR_level(AMR_hierarchy, level, threshold,max_levels)
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:)
        integer, intent(in) :: level
        real(dp), intent(in) :: threshold
        integer, intent(in) :: max_levels
        type(patch), allocatable :: new_patches(:)
        type(patch), allocatable :: patches_tmp1(:), patches_tmp2(:)
        integer :: size_old, n_add
        integer :: i, k 


        ! Allocate new patches to zero. This works because move_alloc does deallocation automatically
        allocate(new_patches(0))

        do i = 1, AMR_hierarchy(level)%n_patches

            ! Regrid each patch
            call regrid_patch(AMR_hierarchy,level,i,threshold,patches_tmp1)

            ! Reset patch child number
            deallocate(AMR_hierarchy(level)%patches(i)%child_indices)
            AMR_hierarchy(level)%patches(i)%num_children = 0

            n_add = size(patches_tmp1)
            AMR_hierarchy(level)%patches(i)%num_children = n_add ! Assign new number of children for patch
            allocate(AMR_hierarchy(level)%patches(i)%child_indices(n_add))            

            if (n_add == 0) then ! If no new patches in this iteration skip immediately to next iteration
                cycle
            end if

            ! Grow new_patches array if necessary
            size_old = size(new_patches)
            allocate(patches_tmp2(size_old+n_add))
            patches_tmp2(1:size_old) = new_patches ! This copies the whole patch array which is not ideal...
            patches_tmp2(size_old+1:) = patches_tmp1
            call move_alloc(patches_tmp2, new_patches)  ! Move ownership to new_patches

            ! Set child indices for parent patch
            AMR_hierarchy(level)%patches(i)%child_indices = [(k, k=size_old+1,size_old+n_add)]


        end do

        ! Update new child grid data using old child grids where they overlap
        ! This appears to be essential for preserving conservation
        call copy_data_from_old_grid(AMR_hierarchy,level+1,new_patches)

        ! Update child grids on AMR hierarchy
        deallocate(AMR_hierarchy(level+1)%patches)
        allocate(AMR_hierarchy(level+1)%patches(size(new_patches)))
        AMR_hierarchy(level+1)%patches = new_patches
        AMR_hierarchy(level+1)%n_patches = size(new_patches)

        ! Assign patch index
        do i = 1, AMR_hierarchy(level+1)%n_patches
            AMR_hierarchy(level + 1)%patches(i)%patch_index = i
        end do

        
        ! If patches exist at level+2, then update parent-child links for level+1 and level+2 
        if (level+2 <= max_levels) then
            if (AMR_hierarchy(level+2)%n_patches /= 0) then

                call update_parent_of_child(AMR_hierarchy,level+1) 

            end if
        end if

        ! Correct the boundaries for grandchild grids
        if ((2 <= level+1) .and. (level+1 < max_levels) ) then
            if ((AMR_hierarchy(level+1)%n_patches /= 0) .and. &
                (AMR_hierarchy(level+2)%n_patches /= 0)) then
                call correct_child_box_boundaries(AMR_hierarchy,level+1)
            end if
        end if


    end subroutine regrid_AMR_level

    !#######################################
    !# Helper Functions for Regridding
    !######################################

    subroutine update_error_from_child(AMR_hierarchy, threshold, level, patch_idx)
        !------------------------------------
        ! Suppose the grids at level N are being regridded. This occurs after the grids 
        ! at level N+1 have been regridded and potentially created child grids at level N+2
        ! (i.e grandchild grids for level N). 
        
        ! To ensure the grandchild grids remain within one parent grid, 
        ! we copy error flags from level N+1 to level N.
        !------------------------------------
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:) 
        real(dp), intent(in) :: threshold
        integer, intent(in) :: level, patch_idx
        integer :: i, j, child_index

        associate(patch_current => AMR_hierarchy(level)%patches(patch_idx))
       
        do i = 1, patch_current%num_children

            
    
            associate(child =>AMR_hierarchy(patch_current%level+1)%patches(patch_current%child_indices(i)))

            do j = child%cgrid%grid_box%boundaries(1), child%cgrid%grid_box%boundaries(2)


                child_index =  2*(j - (child%cgrid%grid_box%boundaries(1))) + 1 

                if (max(child%local_error(child_index),child%local_error(child_index+1)) > threshold) then

                    patch_current%local_error(j) = max(child%local_error(child_index),child%local_error(child_index+1))

                end if
            end do
            end associate
        end do

        end associate


    end subroutine update_error_from_child


    subroutine copy_data_from_old_grid(AMR_hierarchy, level, new_patches)
        !------------------------------------
        ! Copies the solution data from the old grids at level N
        ! to the newly created grids at level N if they overlap.

        ! If this function is not used, new grids are created using 
        ! interpolation only, however this seems to spoil the conservation
        !------------------------------------
        implicit none
        type(AMR_level), intent(in) :: AMR_hierarchy(0:) 
        integer, intent(in) :: level
        type(patch), intent(inout) :: new_patches(:)
        integer :: i, j
        real(dp) :: new_phys_bnds(2), child_phys_bnds(2)
        real(dp) :: overlap_start, overlap_end, dx
        integer :: offset, ostart, oend

        do i = 1, size(new_patches)

            new_phys_bnds(1) = new_patches(i)%cgrid%x_min
            new_phys_bnds(2) = new_patches(i)%cgrid%x_max
            dx = new_patches(i)%cgrid%dx

            do j = 1, AMR_hierarchy(level)%n_patches

                child_phys_bnds(1) = AMR_hierarchy(level)%patches(j)%cgrid%x_min
                child_phys_bnds(2) = AMR_hierarchy(level)%patches(j)%cgrid%x_max

                overlap_start = max(new_phys_bnds(1),child_phys_bnds(1))
                overlap_end = min(new_phys_bnds(2),child_phys_bnds(2))

                ! Check if intervals overlap
                if (overlap_start < overlap_end + 1e-13_dp) then 

                    !### Check these formulas!
                    ostart = nint((overlap_start - new_phys_bnds(1)) / dx) + 1
                    offset = nint((new_phys_bnds(1) - child_phys_bnds(1)) / dx)
                    oend = nint((overlap_end - new_phys_bnds(1)) / dx)

                    ! Update new_patch data
                    new_patches(i)%tl_current%soln(ostart:oend,:) = AMR_hierarchy(level)%patches(j)%tl_current%soln(ostart+offset:oend+offset,:)
                    new_patches(i)%tl_previous%soln(ostart:oend,:) = AMR_hierarchy(level)%patches(j)%tl_current%soln(ostart+offset:oend+offset,:)

                    new_patches(i)%tl_current%soln(ostart:oend,:) = AMR_hierarchy(level)%patches(j)%tl_current%soln(ostart+offset:oend+offset,:)
                    new_patches(i)%tl_previous%soln(ostart:oend,:) = AMR_hierarchy(level)%patches(j)%tl_current%soln(ostart+offset:oend+offset,:)


                else
                    cycle ! If no overlap skip to next old child patch 

                end if

            end do
        end do
        
    end subroutine copy_data_from_old_grid
    
    
    subroutine correct_child_box_boundaries(AMR_hierarchy, level)
        !------------------------------------
        ! If we are re-gridding level N (i.e. creating grids at level N+1)
        ! we may shift the parent grids (at level N+1) of grids at level N+2 (i.e. the grandchild grids.)

        ! This function updates the boundaries of grandchild grids 
        ! during the re-gridding stage.
        !------------------------------------
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:)
        integer :: level ! This is level N+1 created during the regridding step
        integer :: i, offset


        do i = 1, AMR_hierarchy(level+1)%n_patches

            associate(child => AMR_hierarchy(level+1)%patches(i), &
                      parent => AMR_hierarchy(level)%patches(AMR_hierarchy(level+1)%patches(i)%parent_index))

                ! Check these formulas make sense w.r.t re-gridding formulas!
                offset = nint((child%cgrid%x_min - parent%cgrid%x_min)/parent%cgrid%dx)

                child%cgrid%grid_box%boundaries(1) = offset + 1
                child%cgrid%grid_box%boundaries(2) = child%cgrid%grid_box%boundaries(1) + child%cgrid%Nx/2 - 1 ! From definition of Nx in box module


            end associate


        end do

        

    end subroutine correct_child_box_boundaries

    
    
    subroutine update_parent_of_child(AMR_hierarchy, level)
        !------------------------------------
        ! New grids at level N must be re-linked to their children (and vice versa).
        ! This is necessary because we regrid from fine to coarse!
        !------------------------------------
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:)
        integer, intent(in):: level ! This is level N+1 created during the regridding step
        integer :: i, j
        integer, allocatable :: child_count(:)
        

        AMR_hierarchy(level+1)%patches(:)%parent_index = 0 ! Reset parent indices for grandchild patches

        !----------------------------------------------------
        ! Count number of children, assign parent indices
        !---------------------------------------------------
        allocate(child_count(AMR_hierarchy(level)%n_patches))
        child_count = 0
        do j = 1, AMR_hierarchy(level+1)%n_patches
            associate(child => AMR_hierarchy(level+1)%patches(j))

            do i = 1, AMR_hierarchy(level)%n_patches
                associate(parent => AMR_hierarchy(level)%patches(i))

                    if ( child%cgrid%x_min > parent%cgrid%x_min - 0.5_dp*parent%cgrid%dx .and. &
                         child%cgrid%x_max < parent%cgrid%x_max + 0.5_dp*parent%cgrid%dx ) then

                        child%parent_index = i
                        child_count(i) = child_count(i) + 1
                        exit

                    end if

                end associate
            end do

            ! Check that no child grids were orphaned
            if (child%parent_index == 0) then
                print *, "During update_parent_of_child:"
                print *, "Grandchild grid orphaned at level ", level+1, " patch ", j
                stop
            end if

            end associate
        end do


        !----------------------------------------------------
        ! Update child indices for parent
        !---------------------------------------------------
        do i = 1, AMR_hierarchy(level)%n_patches

            ! Update child count
            AMR_hierarchy(level)%patches(i)%num_children = child_count(i)

            ! Allocate number of child indices
            deallocate(AMR_hierarchy(level)%patches(i)%child_indices)
            allocate(AMR_hierarchy(level)%patches(i)%child_indices(child_count(i)))
            AMR_hierarchy(level)%patches(i)%child_indices = 0
            

        end do

        child_count = 0
        do j = 1, AMR_hierarchy(level+1)%n_patches
            associate(child => AMR_hierarchy(level+1)%patches(j))

                i = child%parent_index  ! already set in pass 1
                child_count(i) = child_count(i) + 1
                AMR_hierarchy(level)%patches(i)%child_indices(child_count(i)) = j

            end associate
        end do

    end subroutine update_parent_of_child


    !#################################################
    !# Boundary Interpolation
    !#################################################

    subroutine interpolate_child_boundary(parent, child, tplus, iteration_steps, level, u)
        !-----------------------------------------------------
        !! Updates the patch boundaries for child grids
        !! using linear interpolation in time and space 
        !! of parent grid.
        !-----------------------------------------------------
        implicit none
        type(patch), intent(in) :: parent
        type(patch), intent(in) :: child
        real(dp), intent(in) :: tplus
        integer, intent(in) :: iteration_steps(0:)
        integer, intent(in) :: level
        real(dp), intent(inout) :: u(1-child%cgrid%Ngz:child%cgrid%Nx+child%cgrid%Ngz,child%system%Nvar)
        real(dp) :: current_weight, previous_weight, slope_l, slope_r, slope
        real(dp) :: child_NgzL_current, child_NgzR_current
        real(dp) :: child_NgzL_previous, child_NgzR_previous
        real(dp) :: child_NgzL, child_NgzR
        logical :: do_left, do_right
        integer :: i, parent_index


        ! Compute the weights for linear interpolation in time
        ! These formulas can be computed from the point gradient form a line etc.
        if (child%iterations == parent%iterations) then
            if (tplus /= 0.0_dp) then
                print *, "Parent and child grids are aligned in time but tplus is not zero!"
                print *, "Exiting simulation..."
                stop
            end if
            
            current_weight = 1.0_dp
            previous_weight = 0.0_dp

        elseif (child%iterations == parent%iterations-iteration_steps(level)) then
            
            current_weight = 0.5_dp * (1.0_dp + tplus)
            previous_weight = 0.5_dp * (1.0_dp - tplus)

        elseif (child%iterations == parent%iterations -iteration_steps(level-1)) then
            
            current_weight = 0.5_dp * tplus
            previous_weight = 0.5_dp * (2.0_dp - tplus)

        else
            print *, "Error when computing boundary interpolation!"
            print *, "Exiting simulation..."
            stop
        end if


        !----------------------------------------------------
        ! Check whether boundaries are internal or external
        !----------------------------------------------------

        ! Note, for Periodic BCs we always have to use interpolation for child grids!
        ! We would need to implement communication between child patches to use periodic BCs
        ! without interpolating from parent grids. This would also be necessary to preserve discrete conservation

        ! For non-periodic BCs:
        do_left = .not.(child%cgrid%grid_box%boundary_type(1))
        do_right = .not.(child%cgrid%grid_box%boundary_type(2))


        ! For periodic BCs:
        ! do_left = .True.
        ! do_right = .True.



        !--------------------------------------------------------
        ! Update internal boundaries using linear interpolation
        !--------------------------------------------------------

        ! NB: Since, the parent level always finishes its timesteps 
        ! before the child, tl_previous *is* the *previous* step
        ! and tl_current *is* the *current* step for the parent solution. (i.e. don't worry about the swap timelevels stuff)

        ! Make sure we only have 2 ghost points
        if (child%cgrid%Ngz /= 2) then
            print *, "AMR is only implemented for 2 ghost points!"
            print *, "Exiting simulation"
            stop
        end if

        do i = 1, child%system%Nvar

            if (do_left) then

                parent_index = child%cgrid%grid_box%boundaries(1) - 1 !Index of parent cell covering left child ghost cells

                !### Compute linear slopes for *current* time step of parent grid
                slope_l = parent%tl_current%soln(parent_index,i) - parent%tl_current%soln(parent_index-1,i) 
                slope_r = parent%tl_current%soln(parent_index+1,i) - parent%tl_current%soln(parent_index,i) 

                ! Minmod limited slope
                slope = 0.5_dp*(sign(1.0_dp,slope_l) + sign(1.0_dp,slope_r))*min(abs(slope_l),abs(slope_r))

                ! Compute values at child ghost point locations
                child_NgzL_current = parent%tl_current%soln(parent_index,i) - 0.25_dp*slope
                child_NgzR_current = parent%tl_current%soln(parent_index,i) + 0.25_dp*slope


                !### Compute linear slopes for *previous* time step of parent grid

                slope_l = parent%tl_previous%soln(parent_index,i) - parent%tl_previous%soln(parent_index-1,i) 
                slope_r = parent%tl_previous%soln(parent_index+1,i) - parent%tl_previous%soln(parent_index,i) 

                ! Minmod limited slope
                slope = 0.5_dp*(sign(1.0_dp,slope_l) + sign(1.0_dp,slope_r))*min(abs(slope_l),abs(slope_r))

                ! Compute values at child ghost point locations
                child_NgzL_previous = parent%tl_previous%soln(parent_index,i) - 0.25_dp*slope
                child_NgzR_previous = parent%tl_previous%soln(parent_index,i) + 0.25_dp*slope
                

                ! Interpolate in time
                child_NgzL = current_weight * child_NgzL_current + previous_weight * child_NgzL_previous
                child_NgzR = current_weight * child_NgzR_current + previous_weight * child_NgzR_previous


                ! Fill in child data
                u(1-child%cgrid%Ngz,i) = child_NgzL
                u(1-child%cgrid%Ngz+1,i) = child_NgzR


            end if


            if (do_right) then

                parent_index = child%cgrid%grid_box%boundaries(2) + 1 !Index of parent cell covering left child ghost cells

                !### Compute linear slopes for *current* time step of parent grid

                slope_l = parent%tl_current%soln(parent_index,i) - parent%tl_current%soln(parent_index-1,i) 
                slope_r = parent%tl_current%soln(parent_index+1,i) - parent%tl_current%soln(parent_index,i) 

                ! Minmod limited slope
                slope = 0.5_dp*(sign(1.0_dp,slope_l) + sign(1.0_dp,slope_r))*min(abs(slope_l),abs(slope_r))

                ! Compute values at child ghost point locations
                child_NgzL_current = parent%tl_current%soln(parent_index,i) - 0.25_dp*slope
                child_NgzR_current = parent%tl_current%soln(parent_index,i) + 0.25_dp*slope


                !### Compute linear slopes for *previous* time step of parent grid

                slope_l = parent%tl_previous%soln(parent_index,i) - parent%tl_previous%soln(parent_index-1,i) 
                slope_r = parent%tl_previous%soln(parent_index+1,i) - parent%tl_previous%soln(parent_index,i) 

                ! Minmod limited slope
                slope = 0.5_dp*(sign(1.0_dp,slope_l) + sign(1.0_dp,slope_r))*min(abs(slope_l),abs(slope_r))

                ! Compute values at child ghost point locations
                child_NgzL_previous = parent%tl_previous%soln(parent_index,i) - 0.25_dp*slope
                child_NgzR_previous = parent%tl_previous%soln(parent_index,i) + 0.25_dp*slope
                


                ! Interpolate in time
                child_NgzL = current_weight * child_NgzL_current + previous_weight * child_NgzL_previous
                child_NgzR = current_weight * child_NgzR_current + previous_weight * child_NgzR_previous


                ! Fill in child data
                u(child%cgrid%Nx+1,i) = child_NgzL
                u(child%cgrid%Nx+2,i) = child_NgzR


            end if

        end do


    end subroutine interpolate_child_boundary



    !###################################################
    !# Refluxing Routines
    !###################################################

    !# To ensure that conservation is preserved across fine/coarse grid boundaries
    !# we need to correct the boundary cell averages on the coarse grid using the flux from the fine grids.
    !# This was first done in the 1989 Berger-Collela AMR paper "Local Adaptive Mesh Refinement for Shock Hydrodynamics"
    !# I think a better explanation of refluxing is given in the paper
    !# "Adaptive Mesh Refinement Using Wave-Propagation Algorithms For Hyperbolic Systems", 1998
    !# by  Berger-LeVeque. 


    subroutine update_flux_register_fine(parent, patch_current, weight)
        !--------------------------------------------
        !! The child grid updates its flux register 
        !! at its parent coarse-fine boundary
        !-------------------------------------------
        implicit none
        type(patch), intent(inout) :: patch_current
        type(patch), intent(in) :: parent
        real(dp), intent(in) :: weight ! Weights for RK substeps

        !# Left Boundary
        if (patch_current%cgrid%grid_box%boundaries(1) /= 1) then

            patch_current%flux_register(1,:) = patch_current%flux_register(1,:) &
                                                + 0.5_dp*weight*patch_current%system%flux(0,:)

        end if

        !# Right Boundary
        if (patch_current%cgrid%grid_box%boundaries(2) /= parent%cgrid%Nx) then

            patch_current%flux_register(2,:) = patch_current%flux_register(2,:) &
                                                + 0.5_dp*weight*patch_current%system%flux(patch_current%cgrid%Nx,:)

        end if

    end subroutine update_flux_register_fine


    subroutine update_flux_register_coarse(AMR_hierarchy,patch_current, weight)
        !--------------------------------------------
        !! The parent grid updates the flux register 
        !! of its children at each of its child
        !! coarse-fine boundaries
        !-------------------------------------------
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:)
        type(patch), intent(in) :: patch_current
        real(dp), intent(in) :: weight ! Weights for RK substeps
        integer :: i, k, child_idx, level 


        do i = 1, patch_current%num_children

            child_idx = patch_current%child_indices(i)
            level = patch_current%level

            !# Left Boundary
            if (AMR_hierarchy(level+1)%patches(child_idx)%cgrid%grid_box%boundaries(1) /= 1) then

                ! Remember flux array has n+1 entries!
                ! Index i-1 is the bdy to left of cell i, index i is the bdy to the right of cell i
                k = AMR_hierarchy(level+1)%patches(child_idx)%cgrid%grid_box%boundaries(1)-1

                ! Note: left boundary of child is right bdy of parent
                AMR_hierarchy(level+1)%patches(child_idx)%flux_register(1,:) = &
                        AMR_hierarchy(level+1)%patches(child_idx)%flux_register(1,:) - weight*patch_current%system%flux(k,:)

            end if

            !# Right Boundary
            if (AMR_hierarchy(level+1)%patches(child_idx)%cgrid%grid_box%boundaries(2) /= patch_current%cgrid%Nx) then

                k = AMR_hierarchy(level+1)%patches(child_idx)%cgrid%grid_box%boundaries(2)

                ! Note: right boundary of child is left bdy of parent
                AMR_hierarchy(level+1)%patches(child_idx)%flux_register(2,:) = &
                        AMR_hierarchy(level+1)%patches(child_idx)%flux_register(2,:) - weight*patch_current%system%flux(k,:)

            end if


        end do



    end subroutine update_flux_register_coarse


    subroutine reflux_boundaries(AMR_hierarchy, level)
        !--------------------------------------------------------
        !! Child grids at level apply flux register corrections
        !! to their parents after restriction
        !--------------------------------------------------------
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:)
        integer , intent(in) :: level 
        integer :: i, k, Nx, Ngz, Nvar

        do i = 1, AMR_hierarchy(level)%n_patches

            associate(child => AMR_hierarchy(level)%patches(i), &
                        parent => AMR_hierarchy(level-1)%patches(AMR_hierarchy(level)%patches(i)%parent_index))

            ! Reset local error of child
            Nx = child%cgrid%Nx
            Ngz = child%cgrid%Ngz
            Nvar = child%system%Nvar

           !# Left Boundary
            if (child%cgrid%grid_box%boundaries(1) /= 1) then

                k = child%cgrid%grid_box%boundaries(1)-1

                ! Note: left boundary of child is right bdy of parent
                parent%tl_current%soln(k,:) = parent%tl_current%soln(k,:) - (parent%dt/parent%cgrid%dx)*child%flux_register(1,:)
                        

            end if

            ! Right Boundary
            if (child%cgrid%grid_box%boundaries(2) /= parent%cgrid%Nx) then

                k = child%cgrid%grid_box%boundaries(2)+1

                ! Note: left boundary of child is right bdy of parent
                parent%tl_current%soln(k,:) = parent%tl_current%soln(k,:) + (parent%dt/parent%cgrid%dx)*child%flux_register(2,:)
                        

            end if

            ! Reset flux register
            child%flux_register = 0.0_dp

            end associate

        end do


    end subroutine reflux_boundaries




end module AMR_level_mod
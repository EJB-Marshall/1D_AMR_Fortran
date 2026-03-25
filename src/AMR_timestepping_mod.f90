module AMR_timestepping_mod
    use real_type_mod, only: dp
    use patch_mod
    use AMR_level_mod

    contains

    !----------------------------------------
    !! This module contains Runge-Kutta
    !! routines adapted for AMR simulations
    !----------------------------------------


    !#####################################
    !# "Classic" RK4 Solver
    !#####################################

    subroutine rk4_AMR(AMR_hierarchy, patch_idx, dt, level, iteration_steps)
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:)
        integer, intent(in) :: patch_idx
        real(dp), intent(in) :: dt
        integer, intent(in) :: level
        integer, intent(in) :: iteration_steps(0:)
        real(dp) :: t0 
        real(dp) :: tplus
        ! Runge-Kutta Substeps - Ideally would like to not allocate these arrays every timestep
        ! but this seems awkward since patch size can change dynamically after regridding
        real(dp), allocatable :: y0(:,:), y1(:,:), y2(:,:), y3(:,:)
        real(dp), allocatable :: k1(:,:), k2(:,:), k3(:,:), k4(:,:)
        integer :: parent_level, parent_index
        
        ! This ensures that level-1 != 0, for level 1 RK update
        ! For level 1, parent should *never* be accessed, only external boundaries applied
        parent_level = max(level-1,1) 
        parent_index = max(AMR_hierarchy(level)%patches(patch_idx)%parent_index, 1)

        ! Check patches are not orphaned
        if (level > 1 .and. AMR_hierarchy(level)%patches(patch_idx)%parent_index < 1) then
            print *, "ERROR: Patch at level ", level, " is orphaned!"
            print *, "Stopping RK iteration..."
            stop
        end if

        associate(patch => AMR_hierarchy(level)%patches(patch_idx), &
                parent => AMR_hierarchy(parent_level)%patches(parent_index))

        allocate(y0, y1, y2, y3, k1, k2, k3, k4, mold=patch%tl_previous%soln)   


        ! Note that we are using tl_previous, as we have just called
        ! swap_timelevels before taking this timestep
        t0 = patch%tl_previous%t
        y0(:,:) = patch%tl_previous%soln

        ! Update boundaries
        call patch%system%apply_BCs(patch%cgrid,y0) ! Update external boundaries
        if (level > 1) then
            tplus = 0.0_dp
            call interpolate_child_boundary(parent, patch, tplus, iteration_steps, level, y0)
        end if



        ! if (level > 1) then

        !     print *, AMR_hierarchy(2)%patches(1)%system%K
        !     print *, patches(2)%patches(1)%system%n
        !     print *, patches(2)%patches(1)%system%sigma

        ! end if

        !---------------------------
        ! Step 1
        !---------------------------
        call patch%system%compute_rhs(t0,y0(:,:),patch%cgrid,k1(:,:))
        y1(:,:) = y0(:,:) + 0.5_dp*dt*k1(:,:)

        ! Update boundaries
        call patch%system%apply_BCs(patch%cgrid,y1) ! Update external boundaries
        if (level > 1) then
            tplus = 0.5_dp
            call interpolate_child_boundary(parent, patch, tplus, iteration_steps, level, y1)
        end if

        ! Update flux register
        if (level >= 1) then
            call update_flux_register_fine(parent,patch,1.0_dp/6.0_dp)

            if (patch%num_children /= 0) then
                call update_flux_register_coarse(AMR_hierarchy,patch,1.0_dp/6.0_dp)
            end if
            
        end if
        


        !---------------------------
        ! Step 2
        !---------------------------
        call patch%system%compute_rhs(t0+0.5_dp*dt,y1(:,:),patch%cgrid,k2(:,:))
        y2(:,:) = y0(:,:) + 0.5_dp*dt*k2(:,:)

        ! Update boundaries
        call patch%system%apply_BCs(patch%cgrid,y2) ! Update external boundaries
        if (level > 1) then
            tplus = 0.5_dp
            call interpolate_child_boundary(parent, patch, tplus, iteration_steps, level, y2)
        end if

        ! Update flux register
        if (level >= 1) then
            call update_flux_register_fine(parent,patch,1.0_dp/3.0_dp)

            if (patch%num_children /= 0) then
                call update_flux_register_coarse(AMR_hierarchy,patch,1.0_dp/3.0_dp)
            end if

        end if



        !---------------------------
        ! Step 3
        !---------------------------
        call patch%system%compute_rhs(t0+0.5_dp*dt,y2(:,:),patch%cgrid,k3(:,:))
        y3(:,:) = y0(:,:) + dt*k3(:,:)
 
        ! Update boundaries
        call patch%system%apply_BCs(patch%cgrid,y3) ! Update external boundaries
        if (level > 1) then
            tplus = 1.0_dp
            call interpolate_child_boundary(parent, patch, tplus, iteration_steps, level, y3)
        end if


        ! Update flux register
        if (level >= 1) then
            call update_flux_register_fine(parent,patch,1.0_dp/3.0_dp)

            if (patch%num_children /= 0) then
                call update_flux_register_coarse(AMR_hierarchy,patch,1.0_dp/3.0_dp)
            end if
            
        end if




        !---------------------------
        ! Step 4
        !---------------------------
        call patch%system%compute_rhs(t0+dt,y3(:,:),patch%cgrid,k4(:,:))
        y0(:,:) = y0(:,:) + dt*((1.0_dp/6.0_dp)*k1(:,:) + (1.0_dp/3.0_dp)*k2(:,:) &
                        + (1.0_dp/3.0_dp)*k3(:,:)  + (1.0_dp/6.0_dp)*k4(:,:))


        ! Update boundaries - is this necessary...? Ghost points should be corrected by first boundary update of next rk call?
        call patch%system%apply_BCs(patch%cgrid,y0) ! Update external boundaries
        if (level > 1) then
            tplus = 1.0_dp
            call interpolate_child_boundary(parent, patch, tplus, iteration_steps, level, y0)
        end if

        ! Update flux register
        if (level >= 1) then
            call update_flux_register_fine(parent,patch,1.0_dp/6.0_dp)

            if (patch%num_children /= 0) then
                call update_flux_register_coarse(AMR_hierarchy,patch,1.0_dp/6.0_dp)
            end if
            
        end if

        ! Update current timelevel array
        patch%tl_current%soln = y0(:,:)

        end associate

        end subroutine rk4_AMR

    


    !###########################################################
    !# RK4 Solver for entire level - used for periodic BCs
    !###########################################################

    subroutine rk4_AMR_level(AMR_hierarchy, dt, level, iteration_steps)
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:)
        real(dp), intent(in) :: dt
        integer, intent(in) :: level
        integer, intent(in) :: iteration_steps(0:)
        real(dp) :: t0 
        real(dp) :: tplus
        integer :: i, parent_level, parent_index, Nx_tmp, Ngz_tmp
        real(dp), allocatable :: y0(:,:), k_tmp(:,:)

        ! Update Boundaries Initially 
        do i = 1, AMR_hierarchy(level)%n_patches
        ! Update boundaries boundaries at this level
            associate(patch =>AMR_hierarchy(level)%patches(i))

            call patch%system%apply_BCs(patch%cgrid,patch%tl_current%soln) ! Update external boundaries
            if (level > 1) then
                ! tplus = 0.0_dp
                call interpolate_child_boundary(AMR_hierarchy(level-1)%patches(patch%parent_index), patch, 0.0_dp, iteration_steps, level, patch%tl_current%soln)
            end if

            ! Update periodic BCs for external boundary patches
            if ((patch%patch_index == 1) .and. (patch%cgrid%grid_box%boundary_type(1))) then

                Nx_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx
                Ngz_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Ngz

                patch%tl_current%soln(:0,:) = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%tl_current%soln(Nx_tmp-Ngz_tmp+1:Nx_tmp,:)

            end if

            if ((patch%patch_index == AMR_hierarchy(level)%n_patches) .and. (patch%cgrid%grid_box%boundary_type(2))) then
                
                Nx_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx
                Ngz_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Ngz

                patch%tl_current%soln(Nx_tmp+1:Nx_tmp+Ngz_tmp,:) = AMR_hierarchy(level)%patches(1)%tl_current%soln(1:Ngz_tmp,:)

            end if

            end associate
        end do
        
        !---------------------------
        ! Step 1
        !---------------------------
        do i = 1, AMR_hierarchy(level)%n_patches
            ! This ensures that level-1 != 0, for level 1 RK update
            ! For level 1, parent should *never* be accessed, only external boundaries applied
            parent_level = max(level-1,1) 
            parent_index = max(AMR_hierarchy(level)%patches(i)%parent_index, 1)

            associate(patch =>AMR_hierarchy(level)%patches(i), parent =>AMR_hierarchy(parent_level)%patches(parent_index) )

            ! Switch timelevels (i.e. tl_current is now tl_previous and vice versa)
            call patch%swap_timelevels()
            patch%dt = dt

            t0 = patch%tl_previous%t
            allocate(y0,k_tmp, mold=patch%tl_previous%soln)  
            y0(:,:) = patch%tl_previous%soln
            
            call patch%system%compute_rhs(t0,y0(:,:),patch%cgrid,k_tmp(:,:))
            patch%tl_current%soln = y0(:,:) + 0.5_dp*dt*k_tmp(:,:) ! Use tl_current to store substep stages
            patch%RK_tmp(:,:) = y0(:,:) + dt*(1.0_dp/6.0_dp * k_tmp(:,:)) ! Use RK_tmp to accumulate weighted sum for final update
            deallocate(y0,k_tmp)

            ! Update boundaries
            call patch%system%apply_BCs(patch%cgrid,patch%tl_current%soln) ! Update external boundaries
            if (level > 1) then
                tplus = 0.5_dp
                call interpolate_child_boundary(parent, patch, tplus, iteration_steps, level, patch%tl_current%soln)
            end if

            ! Update flux register
            if (level >= 1) then
                call update_flux_register_fine(parent,patch,1.0_dp/6.0_dp)

                if (patch%num_children /= 0) then
                    call update_flux_register_coarse(AMR_hierarchy,patch,1.0_dp/6.0_dp)
                end if
                
            end if

            end associate
        end do

        ! Update periodic BCs for external boundary patches - recall that tl_current holds current RK substep
        if ((AMR_hierarchy(level)%patches(1)%cgrid%grid_box%boundary_type(1))) then

            Nx_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx
            Ngz_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Ngz

            AMR_hierarchy(level)%patches(1)%tl_current%soln(:0,:) &
                = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%tl_current%soln(Nx_tmp-Ngz_tmp+1:Nx_tmp,:)

        end if

        if ((AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%grid_box%boundary_type(2))) then
            
            Nx_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx
            Ngz_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Ngz

            AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%tl_current%soln(Nx_tmp+1:Nx_tmp+Ngz_tmp,:) &
                    = AMR_hierarchy(level)%patches(1)%tl_current%soln(1:Ngz_tmp,:)

        end if

        !---------------------------
        ! Step 2
        !---------------------------
        do i = 1, AMR_hierarchy(level)%n_patches
            ! This ensures that level-1 != 0, for level 1 RK update
            ! For level 1, parent should *never* be accessed, only external boundaries applied
            parent_level = max(level-1,1) 
            parent_index = max(AMR_hierarchy(level)%patches(i)%parent_index, 1)

            associate(patch =>AMR_hierarchy(level)%patches(i), parent =>AMR_hierarchy(parent_level)%patches(parent_index) )

            t0 = patch%tl_previous%t
            allocate(y0, k_tmp,mold=patch%tl_previous%soln)  
            y0(:,:) = patch%tl_previous%soln
            
            call patch%system%compute_rhs(t0+0.5_dp*dt,patch%tl_current%soln ,patch%cgrid,k_tmp(:,:))
            patch%tl_current%soln = y0(:,:) + 0.5_dp*dt*k_tmp(:,:) ! Use tl_current to store substep stages
            patch%RK_tmp(:,:) = patch%RK_tmp(:,:) + dt*(1.0_dp/3.0_dp * k_tmp(:,:)) ! Use RK_tmp to accumulate weighted sum for final update
            deallocate(y0,k_tmp)

            ! Update boundaries
            call patch%system%apply_BCs(patch%cgrid,patch%tl_current%soln) ! Update external boundaries
            if (level > 1) then
                tplus = 0.5_dp
                call interpolate_child_boundary(parent, patch, tplus, iteration_steps, level, patch%tl_current%soln)
            end if

            ! Update flux register
            if (level >= 1) then
                call update_flux_register_fine(parent,patch,1.0_dp/3.0_dp)

                if (patch%num_children /= 0) then
                    call update_flux_register_coarse(AMR_hierarchy,patch,1.0_dp/3.0_dp)
                end if
                
            end if

            end associate
        end do

        ! Update periodic BCs for external boundary patches - recall that tl_current holds current RK substep
        if ((AMR_hierarchy(level)%patches(1)%cgrid%grid_box%boundary_type(1))) then

            Nx_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx
            Ngz_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Ngz

            AMR_hierarchy(level)%patches(1)%tl_current%soln(:0,:) &
                = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%tl_current%soln(Nx_tmp-Ngz_tmp+1:Nx_tmp,:)

        end if

        if ((AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%grid_box%boundary_type(2))) then
            
            Nx_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx
            Ngz_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Ngz

            AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%tl_current%soln(Nx_tmp+1:Nx_tmp+Ngz_tmp,:) &
                    = AMR_hierarchy(level)%patches(1)%tl_current%soln(1:Ngz_tmp,:)

        end if


        !---------------------------
        ! Step 3
        !---------------------------
        do i = 1, AMR_hierarchy(level)%n_patches
            ! This ensures that level-1 != 0, for level 1 RK update
            ! For level 1, parent should *never* be accessed, only external boundaries applied
            parent_level = max(level-1,1) 
            parent_index = max(AMR_hierarchy(level)%patches(i)%parent_index, 1)

            associate(patch =>AMR_hierarchy(level)%patches(i), parent =>AMR_hierarchy(parent_level)%patches(parent_index) )

            t0 = patch%tl_previous%t
            allocate(y0,k_tmp, mold=patch%tl_previous%soln)  
            y0(:,:) = patch%tl_previous%soln
            
            call patch%system%compute_rhs(t0+0.5_dp*dt,patch%tl_current%soln ,patch%cgrid,k_tmp(:,:))
            patch%tl_current%soln = y0(:,:) + dt*k_tmp(:,:) ! Use tl_current to store substep stages
            patch%RK_tmp(:,:) = patch%RK_tmp(:,:) + dt*(1.0_dp/3.0_dp * k_tmp(:,:)) ! Use RK_tmp to accumulate weighted sum for final update
            deallocate(y0,k_tmp)

            ! Update boundaries
            call patch%system%apply_BCs(patch%cgrid,patch%tl_current%soln) ! Update external boundaries
            if (level > 1) then
                tplus = 1.0_dp
                call interpolate_child_boundary(parent, patch, tplus, iteration_steps, level, patch%tl_current%soln)
            end if

            ! Update flux register
            if (level >= 1) then
                call update_flux_register_fine(parent,patch,1.0_dp/3.0_dp)

                if (patch%num_children /= 0) then
                    call update_flux_register_coarse(AMR_hierarchy,patch,1.0_dp/3.0_dp)
                end if
                
            end if

            end associate
        end do

        ! Update periodic BCs for external boundary patches - recall that tl_current holds current RK substep
        if ((AMR_hierarchy(level)%patches(1)%cgrid%grid_box%boundary_type(1))) then

            Nx_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx
            Ngz_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Ngz

            AMR_hierarchy(level)%patches(1)%tl_current%soln(:0,:) &
                = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%tl_current%soln(Nx_tmp-Ngz_tmp+1:Nx_tmp,:)

        end if

        if ((AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%grid_box%boundary_type(2))) then
            
            Nx_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx
            Ngz_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Ngz

            AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%tl_current%soln(Nx_tmp+1:Nx_tmp+Ngz_tmp,:) &
                    = AMR_hierarchy(level)%patches(1)%tl_current%soln(1:Ngz_tmp,:)

        end if


        !---------------------------
        ! Step 4
        !---------------------------
       do i = 1, AMR_hierarchy(level)%n_patches
            ! This ensures that level-1 != 0, for level 1 RK update
            ! For level 1, parent should *never* be accessed, only external boundaries applied
            parent_level = max(level-1,1) 
            parent_index = max(AMR_hierarchy(level)%patches(i)%parent_index, 1)

            associate(patch =>AMR_hierarchy(level)%patches(i), parent =>AMR_hierarchy(parent_level)%patches(parent_index) )

            t0 = patch%tl_previous%t
            allocate(y0,k_tmp, mold=patch%tl_previous%soln)  
            y0(:,:) = patch%tl_previous%soln
            
            call patch%system%compute_rhs(t0+dt,patch%tl_current%soln ,patch%cgrid,k_tmp(:,:))
            patch%RK_tmp(:,:) = patch%RK_tmp(:,:) + dt*(1.0_dp/6.0_dp * k_tmp(:,:)) ! Use RK_tmp to accumulate weighted sum for final update
            deallocate(y0,k_tmp)


            ! Update flux register
            if (level >= 1) then
                call update_flux_register_fine(parent,patch,1.0_dp/6.0_dp)

                if (patch%num_children /= 0) then
                    call update_flux_register_coarse(AMR_hierarchy,patch,1.0_dp/6.0_dp)
                end if
                
            end if

            ! Update current timelevel array using accumulated RK_tmp, reset RK_tmp
            patch%tl_current%soln = patch%RK_tmp(:,:)
            patch%RK_tmp = 0.0_dp

            ! Update boundaries
            call patch%system%apply_BCs(patch%cgrid,patch%tl_current%soln) ! Update external boundaries
            if (level > 1) then
                tplus = 1.0_dp
                call interpolate_child_boundary(parent, patch, tplus, iteration_steps, level, patch%tl_current%soln)
            end if

            end associate
        end do

        ! Update periodic BCs for external boundary patches - recall that tl_current holds current RK substep
        if ((AMR_hierarchy(level)%patches(1)%cgrid%grid_box%boundary_type(1))) then

            Nx_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx
            Ngz_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Ngz

            AMR_hierarchy(level)%patches(1)%tl_current%soln(:0,:) &
                = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%tl_current%soln(Nx_tmp-Ngz_tmp+1:Nx_tmp,:)

        end if

        if ((AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%grid_box%boundary_type(2))) then
            
            Nx_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Nx
            Ngz_tmp = AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%cgrid%Ngz

            AMR_hierarchy(level)%patches(AMR_hierarchy(level)%n_patches)%tl_current%soln(Nx_tmp+1:Nx_tmp+Ngz_tmp,:) &
                    = AMR_hierarchy(level)%patches(1)%tl_current%soln(1:Ngz_tmp,:)

        end if


        !---------------------------------
        ! Update time, iterations etc.
        !--------------------------------

        do i = 1, AMR_hierarchy(level)%n_patches

            associate(patch => AMR_hierarchy(level)%patches(i))

            ! Update time after timestep
            patch%tl_current%t = patch%tl_current%t + dt
            patch%t = patch%t + dt

            ! Update patch iterations
            patch%iterations = patch%iterations + iteration_steps(level)

            end associate

        end do




    end subroutine
    


end module AMR_timestepping_mod
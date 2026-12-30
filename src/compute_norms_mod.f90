module compute_norms_mod
    use real_type_mod, only: dp
    use AMR_level_mod
    use patch_mod
    use diff_op_mod, only: FD3_C2, FD_OC4

    contains

    !####################################################
    !# Construct Finest Solution at Timestep
    !####################################################

    subroutine construct_finest_solution(AMR_hierarchy, max_levels, deriv, soln_merged, grid_merged, n_merge)
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:)
        integer, intent(in) :: max_levels
        integer, intent(in) :: deriv
        real(dp), allocatable, intent(out) :: soln_merged(:,:)
        real(dp), allocatable, intent(out) :: grid_merged(:)
        integer, intent(out) :: n_merge
        real(dp), allocatable :: soln_tmp(:,:), p_soln(:,:)
        real(dp), allocatable :: grid_tmp(:)
        integer :: Nvar
        integer :: i, j, k
        integer :: old_size, new_size, base_start, base_end, &
                    insert_start, insert_end
        real(dp) :: dx_fine

        if ((deriv /= 0) .and. (deriv /= 3)) then

            print *, "Creating fine grids only supported for no derivative or third derivative!"
            print *, "Exiting simulation..."
            stop

        end if

        n_merge = AMR_hierarchy(1)%patches(1)%cgrid%Nx
        Nvar= AMR_hierarchy(1)%patches(1)%system%Nvar

        ! Begin with base level
        allocate(soln_merged(1:n_merge,Nvar))
        allocate(grid_merged(1:n_merge))

        grid_merged = AMR_hierarchy(1)%patches(1)%cgrid%coordinates_x(1:n_merge)
        if (deriv == 0) then
            soln_merged = AMR_hierarchy(1)%patches(1)%tl_current%soln(1:n_merge,:)
        elseif (deriv == 3) then
            call FD3_C2(AMR_hierarchy(1)%patches(1)%cgrid%dx,&
                                AMR_hierarchy(1)%patches(1)%cgrid%Nx, &
                                AMR_hierarchy(1)%patches(1)%cgrid%Ngz, &
                                AMR_hierarchy(1)%patches(1)%system%Nvar, &
                                AMR_hierarchy(1)%patches(1)%tl_current%soln(:,:), &
                                soln_merged)
        end if


        do i = 2, max_levels
            do j = 1, AMR_hierarchy(i)%n_patches

                associate(p => AMR_hierarchy(i)%patches(j))

                dx_fine    = p%cgrid%dx
                old_size   = n_merge

                ! Find where this patch starts and ends in x_merged
                insert_start = -1
                insert_end   = -1
                do k = 1, n_merge
                    if (grid_merged(k) > p%cgrid%x_min .and. insert_start == -1) then
                        insert_start = k
                    end if
                    if (grid_merged(k) < p%cgrid%x_max) then
                        insert_end = k
                    end if
                end do

                new_size = old_size - (insert_end - insert_start + 1) + p%cgrid%Nx

                ! Number of coarse cells being replaced
                base_start = insert_start
                base_end   = insert_end

                ! Build new merged arrays with fine data inserted
                allocate(grid_tmp(new_size))
                allocate(soln_tmp(new_size, Nvar))

                ! Copy left part unchanged
                grid_tmp(1:base_start-1) = grid_merged(1:base_start-1)
                soln_tmp(1:base_start-1, :) = soln_merged(1:base_start-1, :)

                ! If necessary, compute derivative on fine patch
                allocate(p_soln(1:p%cgrid%Nx,p%system%Nvar))
                if (deriv == 0) then
                    p_soln = p%tl_current%soln(1:p%cgrid%Nx,:)
                elseif (deriv == 3) then
                    call FD3_C2(p%cgrid%dx,p%cgrid%Nx, p%cgrid%Ngz, &
                                p%system%Nvar,p%tl_current%soln(:,:), p_soln)
                end if

                ! Insert fine patch data
                do k = 1, p%cgrid%Nx
                    grid_tmp(base_start-1+k) = p%cgrid%coordinates_x(k)
                    ! soln_tmp(base_start-1+k, :) = p%tl_current%soln(k, :)
                    soln_tmp(base_start-1+k, :) = p_soln(k, :)
                end do
                deallocate(p_soln)

                ! Copy right part unchanged
                grid_tmp(base_start+p%cgrid%Nx:) = grid_merged(base_end+1:)
                soln_tmp(base_start+p%cgrid%Nx:, :) = soln_merged(base_end+1:, :)

                ! Replace merged arrays
                call move_alloc(grid_tmp, grid_merged)
                call move_alloc(soln_tmp, soln_merged)
                n_merge = new_size

                end associate

            end do
        end do


    end subroutine construct_finest_solution


    !####################################################
    ! Compute the discrete L2 norm at a single timestep
    !####################################################
    subroutine compute_l2_norm(grid_merged,soln_merged,norm)
        implicit none
        real(dp), intent(in) :: grid_merged(:) ! Fine to use implied shape, since ghost points should already
        real(dp), intent(in) :: soln_merged(:,:) !  have been removed during creation of merged grid/soln
        real(dp), allocatable, intent(out) :: norm(:)
        real(dp), allocatable :: interfaces_merged(:)
        integer :: i

        call compute_cell_interfaces(grid_merged,interfaces_merged)

        allocate(norm(size(soln_merged,dim=2))) ! norm has size Nvar

        norm = 0.0_dp
        do i = 1, size(grid_merged)

            ! For a non-uniform grid, dx can change cell by cell
            ! so we must compute the size of each cell from its boundary locations
            norm = norm + (interfaces_merged(i+1)-interfaces_merged(i))*soln_merged(i,:)**(2)

            ! if (interfaces_merged(i+1)-interfaces_merged(i) < 1e-14_dp) then
            !     print *, "Adjacent interfaces at same location!"
            !     print *, "Terminating solution"
            !     stop
            ! end if

        end do

        norm = sqrt(norm)

    end subroutine compute_l2_norm


    !####################################################
    ! Compute location of cell interfaces
    !####################################################
    subroutine compute_cell_interfaces(grid_merged,interfaces_merged)
        ! Given the first boundary value, compute location of cell interfaces
        implicit none
        real(dp), intent(in) :: grid_merged(:)
        real(dp), allocatable, intent(out) :: interfaces_merged(:)
        real(dp) :: dx_half
        integer :: i, Nx

        Nx = size(grid_merged)
        allocate(interfaces_merged(1:Nx+1)) ! If Nx cells, then Nx+1 boundaries

        interfaces_merged(1) = 0.0_dp ! Assume first boundary at x=0.0_dp -> Needs to be updated for arbitrary grids!

        do i = 1, Nx
            dx_half = grid_merged(i) - interfaces_merged(i)
            interfaces_merged(i+1) = grid_merged(i) + dx_half
        end do

    end subroutine compute_cell_interfaces



    

    

    


end module compute_norms_mod
module hdf5_IO_AMR_mod
    use real_type_mod, only: dp
    use patch_mod
    use read_parameters_mod, only: aux1, aux2, aux3 
    use AMR_level_mod
    use hdf5
    implicit none

    integer(hid_t) :: file_id, time_dset_id
    ! integer(hid_t) :: patch_group_ids, soln_dset_ids
    integer :: error
    integer :: nt_written = 0 ! Number of timesteps saved to file


    ! Note: error *should* return a *negative* value when a call is unsuccessful
    ! This code should be updated to clarify what all the HDF routines do, add error checks etc.
    ! For further details on the HDF library/functions see: https://davis.lbl.gov/Manuals/HDF5-1.6.5/RM_H5S.html

    contains 

    !####################################################
    !# Create HDF5 File, Groups etc.
    !####################################################
    subroutine initialise_hdf(filename)
        implicit none
        character(len=*), intent(in) :: filename

        integer(hsize_t), dimension(1) :: dims_time, maxdims_time, chunk_dims_time
        integer(hid_t) :: plist_time  ! Property list for chunking
        integer(hid_t) :: time_dspace
        integer(hid_t) :: aux_dspace_id, aux_dset_id
        character(len=256) :: folder
        real(dp) :: aux(3)


        nt_written = 0 ! Initialise variable

        ! First we initialise the Fortran interface
        call h5open_f(error)

        ! Next, we create the HDF5 file
        folder = 'HDF_Files/'

        ! Create the HDF file
        call h5fcreate_f(trim(folder)//trim(filename), H5F_ACC_TRUNC_F, file_id, error)


        !##################################################
        !# Create time dataset
        !##################################################
        
        dims_time = (/ 0 /)
        maxdims_time = (/ H5S_UNLIMITED_F /)
        chunk_dims_time = (/ 1 /)

        ! Create data space for the time data
        call h5screate_simple_f(1, dims_time, time_dspace, error, maxdims_time)

        call h5pcreate_f(H5P_DATASET_CREATE_F, plist_time, error)
        call h5pset_chunk_f(plist_time, 1, chunk_dims_time, error)
        call h5pset_deflate_f(plist_time, 6, error) 

        ! Create the time dataset (Note this is *not* in a group)
        call h5dcreate_f(file_id, "Time", H5T_NATIVE_DOUBLE, time_dspace, time_dset_id, error, plist_time)

        ! Close the dataspace
        call h5sclose_f(time_dspace, error)

        ! Close property list
        call h5pclose_f(plist_time, error)

        !##################################################
        !# Store Auxiliary Parameters
        !##################################################
        ! Create vector with auxiliary quantities
        aux(1) = aux1
        aux(2) = aux2
        aux(3) = aux3

        ! Create dataspace for aux vector
        call h5screate_simple_f(1, (/ 3_8 /), aux_dspace_id, error)
        
        ! Create aux dataset 
        call h5dcreate_f(file_id, "Aux", H5T_NATIVE_DOUBLE, aux_dspace_id, &
                        aux_dset_id, error)
        
        ! Write aux vector 
        call h5dwrite_f(aux_dset_id, H5T_NATIVE_DOUBLE, aux, (/ 3_8 /), error)
        
        ! Close datasets
        call h5dclose_f(aux_dset_id, error)
        call h5sclose_f(aux_dspace_id, error)

    end subroutine initialise_hdf

    !####################################################
    !# Write AMR hierarchy at a single timestep
    !####################################################

    subroutine write_AMR_timestep(AMR_hierarchy, t, max_levels)
        implicit none
        type(AMR_level), intent(in) :: AMR_hierarchy(0:)
        real(dp), intent(in) :: t
        integer, intent(in) :: max_levels
        real(dp), allocatable :: grid_merged(:), soln_merged(:,:)
        integer(hid_t) :: time_group_id, level_group_id, patch_group_id, &
                        dspace_id, dset_id, attr_space_id, attr_id
        integer(hsize_t) :: dims2(2), dims1(1), scalar_dims(1)
        character(len=64) :: group_name
        integer :: level, i, Nx, Nvar, Ngz, n_merge, num_patches, num_levels

        ! Create a group named by timestep index
        write(group_name, '(A,I0)') 't_', nt_written
        call h5gcreate_f(file_id, trim(group_name), time_group_id, error)


        ! Compute the total number of patches in hierarchy 
        ! and number of levels with patches
        num_patches = 0
        num_levels = 0
        do i = 1, max_levels
            num_patches = num_patches + AMR_hierarchy(i)%n_patches
            if (AMR_hierarchy(i)%n_patches /= 0) then
                num_levels = num_levels + 1
            end if
        end do

        ! Construct merged grid/solution
        call construct_finest_solution(AMR_hierarchy, max_levels, &
                                    soln_merged, grid_merged, n_merge)

        Nvar = AMR_hierarchy(1)%patches(1)%system%Nvar

        
        ! grid_merged dataset
        dims1 = [int(n_merge, hsize_t)]
        call h5screate_simple_f(1, dims1, dspace_id, error)
        call h5dcreate_f(time_group_id, 'grid_merged', H5T_NATIVE_DOUBLE, &
                        dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, grid_merged(:), dims1, error)
        call h5dclose_f(dset_id, error)
        call h5sclose_f(dspace_id, error)

        ! soln_merged dataset
        dims2 = [int(n_merge, hsize_t), &
                int(AMR_hierarchy(1)%patches(1)%system%Nvar, hsize_t)]
        call h5screate_simple_f(2, dims2, dspace_id, error)
        call h5dcreate_f(time_group_id, 'soln_merged', H5T_NATIVE_DOUBLE, &
                        dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, soln_merged(:,:), dims2, error)
        call h5dclose_f(dset_id, error)
        call h5sclose_f(dspace_id, error)

        call append_time(t)
        nt_written = nt_written + 1

        call h5gclose_f(time_group_id, error)

    end subroutine write_AMR_timestep


    subroutine append_time(t)
        implicit none
        real(dp), intent(in) :: t
        integer(hsize_t) :: new_dims(1), start(1), count(1)
        integer(hid_t) :: memspace, filespace

        new_dims = [int(nt_written + 1, hsize_t)]
        start    = [int(nt_written,     hsize_t)]
        count    = [1_hsize_t]

        call h5dset_extent_f(time_dset_id, new_dims, error)
        call h5dget_space_f(time_dset_id, filespace, error)
        call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, start, count, error)
        call h5screate_simple_f(1, count, memspace, error)
        call h5dwrite_f(time_dset_id, H5T_NATIVE_DOUBLE, [t], count, error, &
                        memspace, filespace)
        call h5sclose_f(memspace,  error)
        call h5sclose_f(filespace, error)

    end subroutine append_time


    !####################################################
    !# Close HDF File
    !####################################################
    subroutine close_hdf()
        implicit none
    
        ! Close time dataset
        call h5dclose_f(time_dset_id, error)
        
        ! Close the file
        call h5fclose_f(file_id, error)
        
        ! Close the Fortran interface
        call h5close_f(error)

    end subroutine close_hdf



    !####################################################
    !# Construct Finest Solution at Timestep
    !####################################################

    subroutine construct_finest_solution(AMR_hierarchy,max_levels, soln_merged, grid_merged, n_merge)
        implicit none
        type(AMR_level), intent(in) :: AMR_hierarchy(0:)
        integer, intent(in) :: max_levels
        real(dp), allocatable, intent(out) :: soln_merged(:,:)
        real(dp), allocatable, intent(out) :: grid_merged(:)
        integer, intent(out) :: n_merge
        real(dp), allocatable :: soln_tmp(:,:)
        real(dp), allocatable :: grid_tmp(:)
        integer :: Nvar
        integer :: i, j, k
        integer :: old_size, new_size, base_start, base_end, &
                    insert_start, insert_end
        real(dp) :: dx_fine

        n_merge = AMR_hierarchy(1)%patches(1)%cgrid%Nx
        Nvar= AMR_hierarchy(1)%patches(1)%system%Nvar

        ! Begin with base level
        allocate(soln_merged(1:n_merge,Nvar))
        allocate(grid_merged(1:n_merge))

        soln_merged = AMR_hierarchy(1)%patches(1)%tl_current%soln(1:n_merge,:)
        grid_merged = AMR_hierarchy(1)%patches(1)%cgrid%coordinates_x(1:n_merge)

        ! do i = 2, max_levels
        !     do j = 1, AMR_hierarchy(i)%n_patches

        !         associate(p => AMR_hierarchy(i)%patches(j))

        !         dx_fine    = p%cgrid%dx
        !         old_size   = n_merge

        !         ! Find where this patch starts and ends in x_merged
        !         insert_start = -1
        !         insert_end   = -1
        !         do k = 1, n_merge
        !             if (grid_merged(k) > p%cgrid%x_min .and. insert_start == -1) then
        !                 insert_start = k
        !             end if
        !             if (grid_merged(k) < p%cgrid%x_max) then
        !                 insert_end = k
        !             end if
        !         end do

        !         new_size = old_size - (insert_end - insert_start + 1) + p%cgrid%Nx

        !         ! Number of coarse cells being replaced
        !         base_start = insert_start
        !         base_end   = insert_end

        !         ! Build new merged arrays with fine data inserted
        !         allocate(grid_tmp(new_size))
        !         allocate(soln_tmp(new_size, Nvar))

        !         ! Copy left part unchanged
        !         grid_tmp(1:base_start-1) = grid_merged(1:base_start-1)
        !         soln_tmp(1:base_start-1, :) = soln_merged(1:base_start-1, :)

        !         ! Insert fine patch data
        !         do k = 1, p%cgrid%Nx
        !             grid_tmp(base_start-1+k) = p%cgrid%coordinates_x(k)
        !             soln_tmp(base_start-1+k, :) = p%tl_current%soln(k, :)
        !         end do

        !         ! Copy right part unchanged
        !         grid_tmp(base_start+p%cgrid%Nx:) = grid_merged(base_end+1:)
        !         soln_tmp(base_start+p%cgrid%Nx:, :) = soln_merged(base_end+1:, :)

        !         ! Replace merged arrays
        !         call move_alloc(grid_tmp, grid_merged)
        !         call move_alloc(soln_tmp, soln_merged)
        !         n_merge = new_size

        !         end associate

        !     end do
        ! end do



    end subroutine construct_finest_solution


end module hdf5_IO_AMR_mod
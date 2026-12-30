module hdf5_IO_AMR_mod
    use real_type_mod, only: dp
    use patch_mod
    use read_parameters_mod, only: aux1, aux2, aux3 
    use AMR_level_mod
    use compute_norms_mod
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
    subroutine initialise_hdf(filename,Nx_base,x_min,x_max)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: Nx_base
        real(dp), intent(in) :: x_min, x_max

        integer(hsize_t), dimension(1) :: dims_time, maxdims_time, chunk_dims_time
        integer(hid_t) :: plist_time  ! Property list for chunking
        integer(hid_t) :: time_dspace
        integer(hid_t) :: aux_dspace_id, aux_dset_id
        integer(hid_t) :: attr_space_id, attr_id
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

        !##################################################
        !# Store Base Grid Parameters
        !##################################################

        call h5screate_f(H5S_SCALAR_F, attr_space_id, error)

        ! x_min
        call h5acreate_f(file_id, "x_min", H5T_NATIVE_DOUBLE, attr_space_id, attr_id, error)
        call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, x_min, (/ 1_hsize_t /), error)
        call h5aclose_f(attr_id, error)

        ! x_max
        call h5acreate_f(file_id, "x_max", H5T_NATIVE_DOUBLE, attr_space_id, attr_id, error)
        call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, x_max, (/ 1_hsize_t /), error)
        call h5aclose_f(attr_id, error)

        ! Nx_base
        call h5acreate_f(file_id, "Nx_base", H5T_NATIVE_INTEGER, attr_space_id, attr_id, error)
        call h5awrite_f(attr_id, H5T_NATIVE_INTEGER, Nx_base, (/ 1_hsize_t /), error)
        call h5aclose_f(attr_id, error)

        call h5sclose_f(attr_space_id, error)
        


    end subroutine initialise_hdf

    !####################################################
    !# Write AMR hierarchy at a single timestep
    !####################################################

    subroutine write_AMR_timestep(AMR_hierarchy, t, max_levels)
        implicit none
        type(AMR_level), intent(inout) :: AMR_hierarchy(0:)
        real(dp), intent(in) :: t
        integer, intent(in) :: max_levels
        real(dp), allocatable :: grid_merged(:), soln_merged(:,:), norm(:)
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
        call construct_finest_solution(AMR_hierarchy, max_levels, 0,&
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

        ! Compute L2 norm
        call compute_l2_norm(grid_merged,soln_merged,norm)

        ! L2 norm dataset
        dims1 = [int(Nvar, hsize_t)]
        call h5screate_simple_f(1, dims1, dspace_id, error)
        call h5dcreate_f(time_group_id, 'L2_norm', H5T_NATIVE_DOUBLE, &
                        dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, norm, dims1, error)
        call h5dclose_f(dset_id, error)
        call h5sclose_f(dspace_id, error)


        ! Compute merged solution array for third derivative
        call construct_finest_solution(AMR_hierarchy, max_levels, 3,&
                                    soln_merged, grid_merged, n_merge)


        ! Compute L2 norm of third derivative
        call compute_l2_norm(grid_merged,soln_merged,norm)

        ! L2 norm of third derivative dataset
        dims1 = [int(Nvar, hsize_t)]
        call h5screate_simple_f(1, dims1, dspace_id, error)
        call h5dcreate_f(time_group_id, 'L2_FD3_norm', H5T_NATIVE_DOUBLE, &
                        dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, norm, dims1, error)
        call h5dclose_f(dset_id, error)
        call h5sclose_f(dspace_id, error)


        ! Update time array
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



end module hdf5_IO_AMR_mod
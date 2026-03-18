module burgers_initial_data_mod
    use real_type_mod, only: dp
    use patch_mod
    implicit none

    contains

    subroutine initialise_burgers_data(patches)
        implicit none
        type(patch) :: patches
        integer :: i, Nx, Ngz
        real(dp), parameter :: pi = acos(-1.0_dp)

        Nx = patches%cgrid%Nx
        Ngz = patches%cgrid%Ngz

        do i = 1-Ngz,Nx+Ngz
        
            ! patches%tl_current%soln(i,:) = sin(patches%cgrid%coordinates_x(i))

            patches%tl_current%soln(i,:) = 1.0_dp*exp(-20_dp*(patches%cgrid%coordinates_x(i)-patches%cgrid%x_max/4)**2)

        end do

        ! Force discontinuity in initial data
        ! patches%tl_current%soln(Nx/2:,:) = 0.0_dp




    end subroutine



end module burgers_initial_data_mod
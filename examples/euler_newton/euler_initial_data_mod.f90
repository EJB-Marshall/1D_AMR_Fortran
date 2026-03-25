module euler_initial_data_mod
    use real_type_mod, only: dp
    use patch_mod
    implicit none

    contains

    subroutine initialise_euler_data(patches)
        implicit none
        type(patch) :: patches
        integer :: i, Nx, Ngz
        real(dp), parameter :: pi = acos(-1.0_dp)

        Nx = patches%cgrid%Nx
        Ngz = patches%cgrid%Ngz

        do i = 1-Ngz,Nx+Ngz
            
            ! Initialise density to positive constant 
            patches%tl_current%soln(i,1) = 1.0_dp

            ! Initialise velocity to sin function
            patches%tl_current%soln(i,2) = 0.001_dp*sin(patches%cgrid%coordinates_x(i))

            ! patches%tl_current%soln(i,:) = 1.0_dp*exp(-20_dp*(patches%cgrid%coordinates_x(i)-patches%cgrid%x_max/4)**2)

        end do




    end subroutine



end module euler_initial_data_mod
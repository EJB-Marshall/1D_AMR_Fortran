module euler_initial_data_mod
    use real_type_mod, only: dp
    use patch_mod
    use read_parameters_mod, only: aux1, aux2
    implicit none

    contains

    subroutine initialise_euler_data(patches)
        implicit none
        type(patch) :: patches
        integer :: i, Nx, Ngz
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: mu, w, Gamma2, K, tau, S, centre

        Nx = patches%cgrid%Nx
        Ngz = patches%cgrid%Ngz

        ! centre = (patches%cgrid%x_min + (patches%cgrid%x_max-patches%cgrid%x_min)/2.0_dp)
        centre = 50.0_dp

        do i = 1-Ngz,Nx+Ngz
        
            K = aux1
            ! mu = 0.1_dp*exp(-5.0_dp*(patches%cgrid%coordinates_x(i)-(patches%cgrid%x_min + (patches%cgrid%x_max-patches%cgrid%x_min)/2.0_dp))**2) + 1.0_dp
            ! mu = 1e-1*exp(-20.0_dp*(patches%cgrid%coordinates_x(i)-15.0_dp)**2) + 1.0_dp
            w = 0.0_dp

            !----------- Bump Function ---------
            if ((patches%cgrid%coordinates_x(i) < centre + 1.0_dp) .and. (patches%cgrid%coordinates_x(i) > centre -1.0_dp)) then
                mu = exp(1.0_dp/((patches%cgrid%coordinates_x(i)-centre)**2 - 1.0_dp )) + 1.0_dp
            else
                mu = 1.0_dp
            end if


            ! mu = 1.0_dp
            ! w = 1e-1_dp*sin(patches%cgrid%coordinates_x(i))
            Gamma2 = 1.0_dp/(1.0_dp - w**2)
            
            tau = (K+1.0_dp)*Gamma2*mu - K*mu
            S = (K+1.0_dp)*Gamma2*mu*w
            patches%tl_current%soln(i,1) = tau + S ! =: \Pi
            patches%tl_current%soln(i,2) = tau - S ! =: \Phi


        end do

        ! Force discontinuity in initial data
        ! patches%tl_current%soln(Nx/2:,2) = 0.1_dp





    end subroutine



end module euler_initial_data_mod
module diff_op_mod
    use real_type_mod, only: dp
    use grid_mod
    implicit none

    contains

    !############################################
    !# Finite Difference Stencils
    !############################################

    !----------------------------------------------------
    ! Fourth-Order Central Stencil for 1st Derivative 
    !----------------------------------------------------

    subroutine FD_C4(dx,Nx,Ngz,u,du)
        ! Inputs:            
        ! dx - The spatial step size, real(dp)
        ! Nx - The number of grid points, integer
        ! Ngz - The number of ghost points, integer
        ! u - The function to be differentiated, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        ! Output:
        ! du - The derivative, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        implicit none
        real(dp), intent(in) :: dx 
        integer, intent(in) :: Nx, Ngz 
        real(dp), intent(in) :: u(1-Ngz:Nx+Ngz,1)
        real(dp), intent(out) :: du(1-Ngz:Nx+Ngz,1)
        ! integer :: i

        ! do i = 1, Nx
        !     du(1,i) = (u(1,i-2) - 8.0_dp*u(1,i-1) + 8.0_dp*u(1,i+1) - u(1, i+2))/(12.0_dp*dx)
        ! end do

        ! Initialise derivative array
        du(:,:) = 0.0_dp

        ! Compute derivative
        du(1:Nx,:) = (u(-1:Nx-2,:) - 8.0_dp*u(0:Nx-1,:) + 8.0_dp*u(2:Nx+1,:) - u(3:Nx+2,:))/(12.0_dp*dx)

    
    end subroutine FD_C4


    !----------------------------------------------------
    ! Second-Order Central Stencil for 3rd Derivative 
    !----------------------------------------------------

    ! Warning: This function is only used for saving norm of third derivative right now!
    ! Needs modification to use in PDEs etc.!
    subroutine FD3_C2(dx,Nx,Ngz,Nvar,u,du)
        ! Inputs:            
        ! dx - The spatial step size, real(dp)
        ! Nx - The number of grid points, integer
        ! Ngz - The number of ghost points, integer
        ! u - The function to be differentiated, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        ! Output:
        ! du - The derivative, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        implicit none
        real(dp), intent(in) :: dx 
        integer, intent(in) :: Nx, Ngz, Nvar
        real(dp), intent(inout) :: u(1-Ngz:Nx+Ngz,Nvar)
        real(dp), intent(out) :: du(1:Nx,Nvar)

        ! Initialise derivative array
        du(:,:) = 0.0_dp

        ! Centred stencil in interior
        du(3:Nx-2,:) = (-0.5_dp*u(1:Nx-4,:)  + u(2:Nx-3,:) - u(4:Nx-1,:) + 0.5_dp*u(5:Nx,:))/(dx**(3))

        ! One-sided stencils at boundary
        du(1,:) = (-(5.0_dp)/(2.0_dp)*u(1,:)  + 9.0_dp*u(2,:) - 12.0_dp*u(3,:)&
                     + 7.0_dp*u(4,:) -(3.0_dp)/(2.0_dp)*u(5,:))/(dx**(3))

        du(2,:) = (-(5.0_dp)/(2.0_dp)*u(2,:)  + 9.0_dp*u(3,:) - 12.0_dp*u(4,:)&
                     + 7.0_dp*u(5,:) -(3.0_dp)/(2.0_dp)*u(6,:))/(dx**(3))

        du(Nx-1,:) = ((5.0_dp)/(2.0_dp)*u(Nx-1,:)  - 9.0_dp*u(Nx-2,:) + 12.0_dp*u(Nx-3,:)&
                     - 7.0_dp*u(Nx-4,:) +(3.0_dp)/(2.0_dp)*u(Nx-5,:))/(dx**(3))

        du(Nx,:) = ((5.0_dp)/(2.0_dp)*u(Nx,:)  - 9.0_dp*u(Nx-1,:) + 12.0_dp*u(Nx-2,:)&
                     - 7.0_dp*u(Nx-3,:) +(3.0_dp)/(2.0_dp)*u(Nx-4,:))/(dx**(3))

    
    end subroutine FD3_C2


    !############################################
    !# Polynomial Reconstruction Operators
    !############################################

    !------------------------------------------------
    ! Piecewise Linear Reconstruction (2nd Order)
    !------------------------------------------------

    ! This code should be changed to use loops like the WENO5 reconstruction
    ! so it doesn't have to initialise the arrays ratio_x/y and phi
    ! This might make it faster...

    subroutine linear_reconstruct(Nvar,cgrid,u,u_plus_x,u_minus_x)
        implicit none
        type(grid), intent(in) :: cgrid
        integer, intent(in) :: Nvar
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,Nvar)
        real(dp), intent(out) :: u_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,Nvar), &
                                u_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,Nvar)
        real(dp) :: ratio_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,Nvar), &
                     phi(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,Nvar)
        integer :: Nx, Ngz 


        ! Initialise arrays to zero
        ratio_x = 0.0_dp
        phi = 0.0_dp
        u_plus_x = 0.0_dp
        u_minus_x = 0.0_dp

        Nx = cgrid%Nx
        Ngz = cgrid%Ngz

        ! Compute ratio of slopes for limiter along x-direction
        ! NB: We add small number to the denominator to 
        ! stop NaN issues when neighbouring points are close to equal
        ratio_x(0:Nx+1,:) = (u(0:Nx+1,:) - u(-1:Nx,:))/(u(1:Nx+2,:) - u(0:Nx+1,:) + 1e-16_dp) 

        ! Minmod limiter
        phi = max(0.0_dp,min(1.0_dp,ratio_x))

        ! Superbee limiter
        ! phi = max(0.0_dp,min(2*ratio_x,1.0_dp),min(ratio_x,2.0_dp))

        ! van Leer limiter
        ! phi = (ratio_x + abs(ratio_x))/(1+abs(ratio_x))

        ! Compute the slope-limited reconstruction
        u_minus_x(-1:Nx+1,:) = u(-1:Nx+1,:) + 0.5_dp*phi(-1:Nx+1,:)*(u(0:Nx+2,:) - u(-1:Nx+1,:))

        u_plus_x(-1:Nx,:) = u(0:Nx+1,:) - 0.5_dp*phi(0:Nx+1,:)*(u(1:Nx+2,:) - u(0:Nx+1,:))

        ! u_minus_x(1-Ngz:Nx+Ngz,:,:) = u(1-Ngz:Nx+Ngz,:,:)

        ! u_plus_x(1-Ngz:Nx+Ngz-1,:,:) = u(1-Ngz+1:Nx+Ngz,:,:)


    end subroutine linear_reconstruct


    !############################################
    !# Flux Computation
    !############################################


    !---------------------------------------------
    ! Central Upwind/Local Lax-Friedrichs
    !---------------------------------------------

    subroutine local_lax_friedrichs(cgrid,Nvar_local,flux_plus,flux_minus,cons_plus,cons_minus,char_speed,flux)
        implicit none
        type(grid) ::  cgrid
        integer, intent(in) :: Nvar_local
        real(dp), intent(in) :: flux_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,Nvar_local), flux_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,Nvar_local)
        real(dp), intent(in) :: cons_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,Nvar_local), cons_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,Nvar_local)
        real(dp), intent(in) :: char_speed(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz)
        real(dp), intent(out) :: flux(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,Nvar_local)
        integer :: i, Nx

        flux = 0.0_dp
        Nx = cgrid%Nx

        do i = 1, Nvar_local
            flux(0:Nx,i) = 0.5_dp*( (flux_plus(0:Nx,i) + flux_minus(0:Nx,i))  - char_speed(0:Nx)*(cons_plus(0:Nx,i)  - cons_minus(0:Nx,i))) ! Future flux

            ! flux(:,:,i) = 0.5_dp*( (flux_plus(:,:,i) + flux_minus(:,:,i))  + char_speed(:,:)*(cons_plus(:,:,i)  - cons_minus(:,:,i))) ! Past flux
        end do

    end subroutine local_lax_friedrichs



end module diff_op_mod
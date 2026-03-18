module advection_mod
    use real_type_mod, only: dp
    use pde_system_mod
    use diff_op_mod
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)


    type, extends(pde_system) :: advection 


    contains 

    procedure :: system_init => advection_init
    procedure :: compute_rhs => advection_compute_rhs    
    procedure :: apply_BCs => advection_apply_BCs

    end type advection


    contains


    subroutine advection_init(this)
        implicit none
        class(advection), intent(inout) :: this

        this%Nvar = 1 ! Number of variables
        this%CS_x = 1.0_dp
    
    end subroutine advection_init


    subroutine advection_compute_rhs(this,t,u,cgrid,dudt)
        implicit none
        class(advection), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(in) :: t
        real(dp), intent(out) :: dudt(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)

        ! Auxiliary Variables
        ! real(dp) :: q(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        integer :: Nvar, Nx, Ngz
        real(dp) :: dx 
        real(dp) :: char_speed_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz)

        ! Linear Reconstructions
        real(dp) :: u_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp) :: u_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)


        ! Fluxes (F1 =  x-direction, F2 = y-direction)
        real(dp) :: flux_F1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp) :: flux_F1_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar), &
                    flux_F1_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)



        Ngz = cgrid%Ngz
        Nx = cgrid%Nx
        dx = cgrid%dx
        Nvar = this%Nvar
        
        ! Initialise time derivative
        dudt(:,:) = 0.0_dp


        !#---------------------------------------
        !# Reconstruct Primitives at Cell Edges
        !#---------------------------------------

        call linear_reconstruct(Nvar,cgrid,u,u_plus_x,u_minus_x)
        


        ! Set characteristic speeds for flux/timestep calculations
        char_speed_x = 1.0_dp

        this%CS_x = maxval(char_speed_x(0:Nx))


        !#---------------------------------------
        !# Construct the Fluxes
        !#---------------------------------------


        ! flux_F1_plus(:,1) = u_plus_x(:,1)
        ! flux_F1_minus(:,1) = u_minus_x(:,1)

        ! flux_F2_plus(:,1) = u_plus_y(:,1)
        ! flux_F2_minus(:,1) = u_minus_y(:,1)

        flux_F1_plus(:,1) = 1.0_dp*u_plus_x(:,1)
        flux_F1_minus(:,1) =  1.0_dp*u_minus_x(:,1)

        ! print *, flux_F1_minus(Nx+1,25,1)
        ! stop

        call local_lax_friedrichs(cgrid,1,flux_F1_plus,flux_F1_minus,u_plus_x,u_minus_x,char_speed_x,flux_F1)

        dudt(1:Nx,1) = -1.0_dp/(dx)*(flux_F1(1:Nx,1) - flux_F1(0:Nx-1,1)) 


    end subroutine advection_compute_rhs



    subroutine advection_apply_BCs(this,cgrid,u)
        implicit none
        class(advection), intent(in) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(inout) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1)
        integer :: Nx, Ngz

        Nx = cgrid%Nx
        Ngz = cgrid%Ngz

        !-------------------------
        ! Periodic BCs
        !-------------------------

        ! Right Boundary
        u(Nx+1:Nx+Ngz,:) = u(1:Ngz,:)

        ! Left Boundary
        u(1-Ngz:0,:) = u(Nx-Ngz+1:Nx,:)


    end subroutine advection_apply_BCs



end module advection_mod
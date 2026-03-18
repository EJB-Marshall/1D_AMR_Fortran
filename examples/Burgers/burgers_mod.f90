module burgers_mod
    use real_type_mod, only: dp
    use pde_system_mod
    use diff_op_mod
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)


    type, extends(pde_system) :: burgers 


    contains 

    procedure :: system_init => burgers_init
    procedure :: compute_rhs => burgers_compute_rhs    
    procedure :: apply_BCs => burgers_apply_BCs

    end type burgers


    contains


    subroutine burgers_init(this)
        implicit none
        class(burgers), intent(inout) :: this

        this%Nvar = 1 ! Number of variables
        this%CS_x = 1.0_dp
        ! allocate(this%bdy_flux(1:,this%Nvar)) ! Allocate bdy flux for flux register corrections
    
    end subroutine burgers_init


    subroutine burgers_compute_rhs(this,t,u,cgrid,dudt)
        implicit none
        class(burgers), intent(inout) :: this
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
        char_speed_x = max(abs(2*u_plus_x(:,1)),abs(2*u_minus_x(:,1)))

        this%CS_x = maxval(char_speed_x(0:Nx))


        !#---------------------------------------
        !# Construct the Fluxes
        !#---------------------------------------


        flux_F1_plus(:,1) = u_plus_x(:,1)**(2)
        flux_F1_minus(:,1) =  u_minus_x(:,1)**(2)

        call local_lax_friedrichs(cgrid,1,flux_F1_plus,flux_F1_minus,u_plus_x,u_minus_x,char_speed_x,flux_F1)

        ! Update flux register
        this%flux(0:Nx,:) = flux_F1(0:Nx,:) 

        ! Update evolution equation
        dudt(1:Nx,1) = -1.0_dp/(dx)*(flux_F1(1:Nx,1) - flux_F1(0:Nx-1,1)) 


    end subroutine burgers_compute_rhs



    subroutine burgers_apply_BCs(this,cgrid,u)
        implicit none
        class(burgers), intent(in) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(inout) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1)
        integer :: Nx, Ngz, i

        Nx = cgrid%Nx
        Ngz = cgrid%Ngz

        !-------------------------
        ! Periodic BCs
        !-------------------------

        ! ! Right Boundary
        u(Nx+1:Nx+Ngz,:) = u(1:Ngz,:)

        ! Left Boundary
        u(1-Ngz:0,:) = u(Nx-Ngz+1:Nx,:)


        !-------------------------
        ! Outflow BCs
        !-------------------------

        ! do i = 1, Ngz
        !     ! Right Boundary
        !     u(Nx+i,:) = u(Nx,:)

        !     ! Left Boundary
        !     u(1-i,:) = u(1,:)
        ! end do


    end subroutine burgers_apply_BCs



end module burgers_mod
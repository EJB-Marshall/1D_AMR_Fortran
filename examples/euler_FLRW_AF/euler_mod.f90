module euler_mod
    use real_type_mod, only: dp
    use pde_system_mod
    use diff_op_mod
    use read_parameters_mod, only: aux1, aux2
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)


    type, extends(pde_system) :: euler 
    real(dp) :: K, sigma


    contains 

    procedure :: system_init => euler_init
    procedure :: compute_rhs => euler_compute_rhs    
    procedure :: apply_BCs => euler_apply_BCs
    procedure :: conserved_to_primitive
    procedure :: primitive_to_conserved
    procedure :: compute_characteristic_speeds
    procedure :: compute_flux
   
    
    end type euler


    contains


    subroutine euler_init(this)
        implicit none
        class(euler), intent(inout) :: this

        this%Nvar = 2 ! Number of variables
        this%CS_x = 1.0_dp
        ! allocate(this%bdy_flux(1:,this%Nvar)) ! Allocate bdy flux for flux register corrections
        this%K = aux1
        this%sigma = aux2

    end subroutine euler_init


    subroutine conserved_to_primitive(this,cgrid,cons,prims)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: cons(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp) :: w, mu, Gamma2, tau, S, Q, K
        integer :: i

        K = this%K

        do i = 1-cgrid%Ngz,cgrid%Nx+cgrid%Ngz

            tau = cons(i,1)
            S = cons(i,2)
            Q = (S**2)/((K+1.0_dp)**2*tau**2)

            Gamma2 = (1.0_dp - 2.0_dp*K*(1.0_dp + K)*Q + sqrt(1.0_dp - 4.0_dp*K*Q))/(2.0_dp*(1.0_dp - (1.0_dp + K)**2*Q))

            mu = tau/(Gamma2*(K+1.0_dp) - K)
            w = S/(tau + K*mu)

            prims(i,1) = mu
            prims(i,2) = w

        end do


    end subroutine conserved_to_primitive

    subroutine primitive_to_conserved(this,cgrid,prims,cons)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: cons(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp) :: mu, w, Gamma2, tau, S, K
        integer :: i

        K = this%K

        do i = 1-cgrid%Ngz,cgrid%Nx+cgrid%Ngz

            mu = prims(i,1)
            w = prims(i,2)
            Gamma2 = 1.0_dp/(1.0_dp - w**2)
            
            tau = (K+1.0_dp)*Gamma2*mu - K*mu
            S = (k + 1.0_dp)*Gamma2*mu*w

            cons(i,1) = tau
            cons(i,2) = S

        end do 

    end subroutine primitive_to_conserved

    subroutine compute_characteristic_speeds(this,cgrid,prims_plus,prims_minus,char_speed)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: prims_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar), &
                                prims_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: char_speed(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz)
        real(dp) :: lam1_minus, lam1_plus, lam2_minus, lam2_plus
        real(dp) :: w_plus, w_minus, K
        integer :: i

        K = this%K

        do i = 1-cgrid%Ngz,cgrid%Nx+cgrid%Ngz

            w_plus = prims_plus(i,2)
            w_minus = prims_minus(i,2)

            lam1_plus = ((-1.0_dp+K)*w_plus + sqrt(K)*(1.0_dp - w_plus**2))/(-1.0_dp + K*w_plus**2)
            lam1_minus = ((-1.0_dp+K)*w_minus + sqrt(K)*(1.0_dp - w_minus**2))/(-1.0_dp + K*w_minus**2)

            lam2_plus = ((-1.0_dp+K)*w_plus - sqrt(K)*(1.0_dp - w_plus**2))/(-1.0_dp + K*w_plus**2)
            lam2_minus = ((-1.0_dp+K)*w_minus - sqrt(K)*(1.0_dp - w_minus**2))/(-1.0_dp + K*w_minus**2)

            char_speed(i) = max(abs(lam1_plus), abs(lam2_plus), abs(lam1_minus), abs(lam2_minus))

        end do

    end subroutine compute_characteristic_speeds

    subroutine compute_flux(this,cgrid,prims_plus,prims_minus,flux_plus,flux_minus)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: prims_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar), &
                                prims_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: flux_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar), &
                                 flux_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp) :: w_plus, mu_plus, Gamma2_plus, w_minus, mu_minus, Gamma2_minus, K
        real(dp) :: r_bdy
        integer :: i

        K = this%K

        do i = 1-cgrid%Ngz,cgrid%Nx+cgrid%Ngz

            mu_plus = prims_plus(i,1)
            w_plus = prims_plus(i,2)
            Gamma2_plus = 1.0_dp/(1.0_dp - w_plus**2)

            mu_minus = prims_minus(i,1)
            w_minus = prims_minus(i,2)
            Gamma2_minus = 1.0_dp/(1.0_dp - w_minus**2)

            r_bdy = cgrid%coordinates_x(i) + cgrid%dx/2.0_dp

            flux_plus(i,1) = r_bdy**2*(K+1.0_dp)*Gamma2_plus*mu_plus*w_plus
            flux_minus(i,1) = r_bdy**2*(K+1.0_dp)*Gamma2_minus*mu_minus*w_minus

            flux_plus(i,2) = r_bdy**2*(K+1.0_dp)*Gamma2_plus*mu_plus*w_plus**2
            flux_minus(i,2) = r_bdy**2*(K+1.0_dp)*Gamma2_minus*mu_minus*w_minus**2

        end do

    end subroutine compute_flux

    subroutine compute_pressure_flux(this,cgrid,prims_plus,prims_minus,flux_pressure)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: prims_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar), &
                                prims_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: flux_pressure(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz)
        real(dp) :: mu_plus, mu_minus, K
        integer :: i

        K = this%K

        do i = 1-cgrid%Ngz,cgrid%Nx+cgrid%Ngz

            mu_plus = prims_plus(i,1)
            mu_minus = prims_minus(i,1)

            flux_pressure(i) = K*0.5_dp*(mu_plus+mu_minus)

        end do

    end subroutine compute_pressure_flux


    subroutine euler_compute_rhs(this,t,u,cgrid,dudt)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(in) :: t
        real(dp), intent(out) :: dudt(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)

        ! Auxiliary Variables
        ! real(dp) :: q(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        integer :: Nvar, Nx, Ngz
        real(dp) :: dx, K, sigma, kappa
        real(dp) :: w(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz), Gamma2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz), &
                    mu(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz)
        real(dp) :: char_speed_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz)
        real(dp) :: coords_interfaces(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz)

        ! Linear Reconstructions
        real(dp) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp) :: prims_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar), &
                    prims_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp) :: cons_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar), &
                    cons_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)

        ! Fluxes (F1 =  x-direction)
        real(dp) :: flux_F1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar), &
                    flux_pressure(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz)
        real(dp) :: flux_F1_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar), &
                    flux_F1_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)




        Ngz = cgrid%Ngz
        Nx = cgrid%Nx
        dx = cgrid%dx
        Nvar = this%Nvar
        K = this%K
        sigma = this%sigma
        kappa = (1.0_dp - sigma)
    
        
        ! Initialise time derivative
        dudt(:,:) = 0.0_dp


        !#---------------------------------------
        !# Reconstruct Primitives at Cell Edges
        !#---------------------------------------

        call conserved_to_primitive(this,cgrid,u,prims)

        mu = prims(:,1)
        w = prims(:,2)
        Gamma2 = 1.0_dp/(1.0_dp - w**2)

        call linear_reconstruct(Nvar,cgrid,prims,prims_plus_x,prims_minus_x)

        call primitive_to_conserved(this,cgrid,prims_plus_x,cons_plus_x)
        call primitive_to_conserved(this,cgrid,prims_minus_x,cons_minus_x)


        !#---------------------------------------
        !# Compute Characteristic Speeds
        !#---------------------------------------

        call compute_characteristic_speeds(this,cgrid,prims_plus_x,prims_minus_x,char_speed_x)
        

        ! Set characteristic speeds for flux/timestep calculations
        this%CS_x = maxval(char_speed_x(0:Nx))


        !#---------------------------------------
        !# Construct the Fluxes
        !#---------------------------------------

        call compute_flux(this,cgrid,prims_plus_x,prims_minus_x,flux_F1_plus,flux_F1_minus)
        call local_lax_friedrichs(cgrid,2,flux_F1_plus,flux_F1_minus,cons_plus_x,cons_minus_x,char_speed_x,flux_F1)

        call compute_pressure_flux(this,cgrid,prims_plus_x,prims_minus_x,flux_pressure)

        ! Update flux register
        ! this%flux(0:Nx,:) = flux_F1(0:Nx,:) 


        !#---------------------------------------
        !# Update the evolution equations
        !#---------------------------------------

        ! Derivatives involving \frac{1}{r^{2}} are re-expressed as derivatives w.r.t \del_{r^{3}} a la Choptuik-Neilsen
        ! see pages 21-22 of "Ultrarelativistic Fluid Dynamics" by Neilsen and Choptuik (1999)

        ! This appears to be equivalent to evaluating the equations at the cell centroid which is necessary for
        ! finite volume methods in curvilinear coordinates, see for example "High-order conservative reconstruction schemes for finite volume methods
        ! in cylindrical and spherical coordinates", Mignone (2014).
        ! In principle, the source terms should also be evaluated at the centroid and not the cell centre to obtain second-order accuracy...



        coords_interfaces = cgrid%coordinates_x + cgrid%dx/2.0_dp

        
        dudt(1:Nx,1) = -3.0_dp/(coords_interfaces(1:Nx)**3 - coords_interfaces(0:Nx-1)**3)*(flux_F1(1:Nx,1) - flux_F1(0:Nx-1,1)) &
                        + ((3.0_dp*K - 1.0_dp)*(1.0_dp + K)*sigma)/(kappa*t)*Gamma2(1:Nx)*mu(1:Nx)*w(1:Nx)**2

        dudt(1:Nx,2) = -3.0_dp/(coords_interfaces(1:Nx)**3 - coords_interfaces(0:Nx-1)**3)*(flux_F1(1:Nx,2) - flux_F1(0:Nx-1,2)) &
                        - 1.0_dp/(dx)*(flux_pressure(1:Nx) - flux_pressure(0:Nx-1)) &
                        + ((3.0_dp*K - 1.0_dp)*(1.0_dp + K)*sigma)/(kappa*t)*Gamma2(1:Nx)*mu(1:Nx)*w(1:Nx)


    end subroutine euler_compute_rhs



    subroutine euler_apply_BCs(this,cgrid,u)
        implicit none
        class(euler), intent(in) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(inout) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        integer :: Nx, Ngz, i

        Nx = cgrid%Nx
        Ngz = cgrid%Ngz

        !-------------------------
        ! Periodic BCs
        !-------------------------

        ! ! Right Boundary
        ! u(Nx+1:Nx+Ngz,:) = u(1:Ngz,:)

        ! Left Boundary
        ! u(1-Ngz:0,:) = u(Nx-Ngz+1:Nx,:)


        !-------------------------
        ! Outflow BCs
        !-------------------------

        do i = 1, cgrid%Ngz
            ! Right Boundary
            u(Nx+i,:) = u(Nx,:)

            ! Left Boundary
            ! u(1-i,:) = u(1,:)
        end do

        !-------------------------
        ! Spherical Symmetry BCs
        !-------------------------
        ! tau is even at the origin, S is odd
        do i = 1, cgrid%Ngz

            !# Left Boundary
            u(1-i,1) = u(i,1)
            u(1-i,2) = -u(i,2)

        end do 


    end subroutine euler_apply_BCs



end module euler_mod
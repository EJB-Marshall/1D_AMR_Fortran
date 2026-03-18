module euler_mod
    use real_type_mod, only: dp
    use pde_system_mod
    use grid_mod
    use read_parameters_mod, only: aux1, aux2, aux3
    use diff_op_mod
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)


    type, extends(pde_system) :: euler 

    real(dp) :: K, n, sigma


    contains 

    procedure :: system_init => euler_init
    procedure :: compute_rhs => euler_compute_rhs    
    procedure :: apply_BCs => euler_apply_BCs
    procedure :: conserved_to_primitive
    procedure :: primitive_to_conserved
    procedure :: compute_characteristic_speeds
    procedure :: compute_flux_F1

    end type euler


    contains

    !####################################################
    !# Initialise System
    !####################################################

    subroutine euler_init(this)
        implicit none
        class(euler), intent(inout) :: this

        this%Nvar = 2 ! Number of variables
        this%CS_x = 1.0_dp
        
        this%K = aux1
        this%n = aux2
        this%sigma = aux3
    
    end subroutine euler_init

    !####################################################
    !# Auxiliary Functions
    !####################################################

    subroutine conserved_to_primitive(this,cgrid,u,prims)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)

        prims(:,1) = u(:, 1)
        prims(:,2) = u(:,2)/u(:,1)

    end subroutine conserved_to_primitive

    subroutine primitive_to_conserved(this,cgrid,prims,cons)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: cons(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)

        cons(:,1) = prims(:,1)
        cons(:,2) = prims(:,1)*prims(:,2)

    end subroutine primitive_to_conserved

    subroutine compute_characteristic_speeds(this,cgrid,t, prims_plus, prims_minus, char_speed)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: prims_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(in) :: prims_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: char_speed(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz)
        integer :: i, Nx, Ngz
        real(dp) :: mu_plus, mu_minus, nu_plus, nu_minus
        real(dp) :: lam1_plus, lam1_minus, lam2_plus, lam2_minus
        real(dp) :: exp_sigma, exp_sigma2

        Nx = cgrid%Nx
        Ngz = cgrid%Ngz

        ! Define exp factors which are repeatedly used
        exp_sigma = exp((1.0_dp-this%sigma)*t)
        exp_sigma2 = exp(3.0_dp*this%sigma*t/(1.0_dp + this%n))

        ! exp_sigma = 1.0_dp
        ! exp_sigma2 = 1.0_dp

        do i = 1-Ngz, Nx+Ngz

            mu_plus = prims_plus(i,1)
            mu_minus = prims_minus(i,1)

            nu_plus = prims_plus(i,2)
            nu_minus = prims_minus(i,2)

            ! Compute characteristic speeds
            lam1_plus = exp_sigma*(nu_plus + sqrt(exp_sigma2*this%n*this%K/(this%n + 1.0_dp)*mu_plus**(-1.0_dp/(this%n + 1.0_dp)) ))
            lam1_minus = exp_sigma*(nu_minus + sqrt(exp_sigma2*this%n*this%K/(this%n + 1.0_dp)*mu_minus**(-1.0_dp/(this%n + 1.0_dp)) ))

            lam2_plus = exp_sigma*(nu_plus - sqrt(exp_sigma2*this%n*this%K/(this%n + 1.0_dp)*mu_plus**(-1.0_dp/(this%n + 1.0_dp)) ))
            lam2_minus = exp_sigma*(nu_minus - sqrt(exp_sigma2*this%n*this%K/(this%n + 1.0_dp)*mu_minus**(-1.0_dp/(this%n + 1.0_dp)) ))

            ! Classical Euler (for testing)
            ! lam1_plus = exp_sigma*(nu_plus + sqrt(this%K))
            ! lam1_minus = exp_sigma*(nu_minus + sqrt(this%K))

            ! lam2_plus = exp_sigma*(nu_plus - sqrt(this%K))
            ! lam2_minus = exp_sigma*(nu_minus - sqrt(this%K))


            char_speed(i) = max(abs(lam1_plus), abs(lam1_minus), &
                                abs(lam2_plus), abs(lam2_minus))


        end do


    end subroutine

    subroutine compute_flux_F1(this,cgrid,t,prims_plus,prims_minus,flux_F1_plus, flux_F1_minus)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: prims_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(in) :: prims_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: flux_F1_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(out) :: flux_F1_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        integer :: i, Nx, Ngz
        real(dp) :: mu_plus, mu_minus, nu_plus, nu_minus
        real(dp) :: mu_flux_minus, mu_flux_plus
        real(dp) :: mu_nu_flux_minus, mu_nu_flux_plus
        real(dp) :: exp_sigma, exp_sigma2

        Nx = cgrid%Nx
        Ngz = cgrid%Ngz

        ! Define exp factors which are repeatedly used
        exp_sigma = exp((1.0_dp-this%sigma)*t)
        exp_sigma2 = exp(3.0_dp*this%sigma*t/(1.0_dp + this%n))

        ! exp_sigma = 1.0_dp
        ! exp_sigma2 = 1.0_dp

        do i = 1-Ngz, Nx+Ngz


            mu_plus = prims_plus(i,1)
            mu_minus = prims_minus(i,1)

            nu_plus = prims_plus(i,2)
            nu_minus = prims_minus(i,2)

            ! Define fluxes for mu evo
            mu_flux_plus = exp_sigma*mu_plus*nu_plus
            mu_flux_minus = exp_sigma*mu_minus*nu_minus

            ! Define fluxes for mu*nu evo
            mu_nu_flux_plus = exp_sigma*(mu_plus*nu_plus*nu_plus + exp_sigma2*this%K*mu_plus**(this%n/(this%n + 1.0_dp)))
            mu_nu_flux_minus = exp_sigma*(mu_minus*nu_minus*nu_minus + exp_sigma2*this%K*mu_minus**(this%n/(this%n + 1.0_dp)))


            ! Classical Euler (for testing)
            ! mu_flux_plus = mu_plus*nu_plus
            ! mu_flux_minus = mu_minus*nu_minus
            ! mu_nu_flux_plus = (mu_plus*nu_plus*nu_plus + this%K*mu_plus)
            ! mu_nu_flux_minus = (mu_minus*nu_minus*nu_minus + this%K*mu_minus)
            
            ! Construct flux vector
            flux_F1_plus(i,1) = mu_flux_plus 
            flux_F1_minus(i,1) = mu_flux_minus

            flux_F1_plus(i,2) = mu_nu_flux_plus 
            flux_F1_minus(i,2) = mu_nu_flux_minus


        end do



    end subroutine compute_flux_F1



    !####################################################
    !# Compute RHS of PDE
    !####################################################

    subroutine euler_compute_rhs(this,t,u,cgrid,dudt)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp), intent(in) :: t
        real(dp), intent(out) :: dudt(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)

        ! Auxiliary Variables
        integer :: Nvar, Nx, Ngz
        real(dp) :: dx 
        real(dp) :: char_speed(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz)
        real(dp) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)

        ! Linear Reconstructions
        real(dp) :: prims_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp) :: prims_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp) :: cons_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        real(dp) :: cons_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)


        ! Fluxes 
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
        !# Recover Primitives
        !#---------------------------------------

        call conserved_to_primitive(this,cgrid,u,prims)

        !#---------------------------------------
        !# Reconstruct Primitives at Cell Edges
        !#---------------------------------------

        call linear_reconstruct(Nvar,cgrid,prims,prims_plus,prims_minus)
        
        ! Obtain reconstructed conservative variables
        call primitive_to_conserved(this,cgrid,prims_plus,cons_plus)
        call primitive_to_conserved(this,cgrid,prims_minus,cons_minus)

        !#---------------------------------------
        !# Compute Characteristic Speeds
        !#---------------------------------------

        call compute_characteristic_speeds(this,cgrid,t,prims_plus,prims_minus,char_speed)

        this%CS_x = maxval(char_speed(0:Nx))

        !#---------------------------------------
        !# Construct the Fluxes
        !#---------------------------------------

        call compute_flux_F1(this,cgrid,t,prims_plus,prims_minus,flux_F1_plus,flux_F1_minus)


        call local_lax_friedrichs(cgrid,2,flux_F1_plus,flux_F1_minus,cons_plus,cons_minus,char_speed,flux_F1)

        ! Update flux register
        this%flux(0:Nx,:) = flux_F1(0:Nx,:) 

        !#---------------------------------------
        !# Conmpute time derivatives
        !#---------------------------------------

        ! mu evolution
        dudt(1:Nx,1) = -1.0_dp/(dx)*(flux_F1(1:Nx,1) - flux_F1(0:Nx-1,1)) 

        ! mu*nu evolution
        dudt(1:Nx,2) = -1.0_dp/(dx)*(flux_F1(1:Nx,2) - flux_F1(0:Nx-1,2)) - this%sigma*prims(1:Nx,1)*prims(1:Nx,2)


    end subroutine euler_compute_rhs



    subroutine euler_apply_BCs(this,cgrid,u)
        implicit none
        class(euler), intent(in) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(inout) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,this%Nvar)
        integer :: Nx, Ngz

        Nx = cgrid%Nx
        Ngz = cgrid%Ngz

        !-------------------------
        ! Periodic BCs
        !-------------------------

        ! ! Right Boundary
        u(Nx+1:Nx+Ngz,:) = u(1:Ngz,:)

        ! Left Boundary
        u(1-Ngz:0,:) = u(Nx-Ngz+1:Nx,:)


    end subroutine euler_apply_BCs



end module euler_mod
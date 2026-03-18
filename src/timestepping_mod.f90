module timestepping_mod
    use real_type_mod, only: dp
    use patch_mod
    implicit none


    contains



    !#######################################
    !# "Classic" RK4 Solver
    !#######################################
    subroutine rk4(patch_tmp,dt)
        implicit none
        type(patch), intent(inout) :: patch_tmp
        real(dp), intent(in) :: dt
        real(dp) :: t0
        real(dp) :: y0(1-patch_tmp%cgrid%Ngz:patch_tmp%cgrid%Nx+patch_tmp%cgrid%Ngz,patch_tmp%system%Nvar), &
                    y1(1-patch_tmp%cgrid%Ngz:patch_tmp%cgrid%Nx+patch_tmp%cgrid%Ngz,patch_tmp%system%Nvar), & 
                    y2(1-patch_tmp%cgrid%Ngz:patch_tmp%cgrid%Nx+patch_tmp%cgrid%Ngz,patch_tmp%system%Nvar), &
                    y3(1-patch_tmp%cgrid%Ngz:patch_tmp%cgrid%Nx+patch_tmp%cgrid%Ngz,patch_tmp%system%Nvar)
        real(dp) :: k1(1-patch_tmp%cgrid%Ngz:patch_tmp%cgrid%Nx+patch_tmp%cgrid%Ngz,patch_tmp%system%Nvar), &
                    k2(1-patch_tmp%cgrid%Ngz:patch_tmp%cgrid%Nx+patch_tmp%cgrid%Ngz,patch_tmp%system%Nvar), &
                    k3(1-patch_tmp%cgrid%Ngz:patch_tmp%cgrid%Nx+patch_tmp%cgrid%Ngz,patch_tmp%system%Nvar), & 
                    k4(1-patch_tmp%cgrid%Ngz:patch_tmp%cgrid%Nx+patch_tmp%cgrid%Ngz,patch_tmp%system%Nvar)! Runge-Kutta Substeps

        t0 = patch_tmp%tl_current%t
        y0(:,:) = patch_tmp%tl_current%soln


        call patch_tmp%system%apply_BCs(patch_tmp%cgrid,y0) ! Update Boundary Conditions

        call patch_tmp%system%compute_rhs(t0,y0(:,:),patch_tmp%cgrid,k1(:,:))
        y1(:,:) = y0(:,:) + 0.5_dp*dt*k1(:,:)

        call patch_tmp%system%apply_BCs(patch_tmp%cgrid,y1) ! Update Boundary Conditions
        
        ! Step 2
        call patch_tmp%system%compute_rhs(t0+0.5_dp*dt,y1(:,:),patch_tmp%cgrid,k2(:,:))
        y2(:,:) = y0(:,:) + 0.5_dp*dt*k2(:,:)

        call patch_tmp%system%apply_BCs(patch_tmp%cgrid,y2) ! Update Boundary Conditions

        ! Step 3
        call patch_tmp%system%compute_rhs(t0+0.5_dp*dt,y2(:,:),patch_tmp%cgrid,k3(:,:))
        y3(:,:) = y0(:,:) + dt*k3(:,:)
 
        call patch_tmp%system%apply_BCs(patch_tmp%cgrid,y3) ! Update Boundary Conditions

        ! Step 4
        call patch_tmp%system%compute_rhs(t0+dt,y3(:,:),patch_tmp%cgrid,k4(:,:))
        y0(:,:) = y0(:,:) + dt*((1.0_dp/6.0_dp)*k1(:,:) + (1.0_dp/3.0_dp)*k2(:,:) &
                        + (1.0_dp/3.0_dp)*k3(:,:)  + (1.0_dp/6.0_dp)*k4(:,:))


        ! Update current timelevel array
        patch_tmp%tl_current%soln = y0(:,:)

    end subroutine rk4



end module timestepping_mod
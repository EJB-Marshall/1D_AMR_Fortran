module box_mod
    implicit none


    !!################################ BOX MOD ######################################################
    !!                       
    !! A box defines the location of boundaries with respect to a parent grid.
    !! It also distinguishes between external (physical) and internal (i.e. those caused by 
    !! constructing a refined grid) boundaries.
    !! 
    !! 
    !! 
    !! boundaries - The indices of the boundary with respect to the parent grid \
    !! boundary_type - Boolean array, True for external bdy, False for internal bdy \
    !! Ngz - Number of ghost points at each boundary (same in x and y directions) \
    !! Npoints - The number of cell centres \
    !! 
    !!
    !!################################################################################################


    type :: box

        integer :: boundaries(2)
        logical :: boundary_type(2)
        integer :: Ngz
        integer :: Nx

    end type box


    contains

    subroutine create_base_box(Nx,Ngz,bbox)
        implicit none
        integer, intent(in) :: Nx
        integer, intent(in) :: Ngz
        type(box), intent(out) :: bbox

        bbox%boundaries = [0,0]
        bbox%boundary_type = [.True.,.True.]
        bbox%Ngz = Ngz
        bbox%Nx = Nx


    end subroutine

    subroutine create_bbox(boundaries,boundary_type,Ngz,bbox)
        implicit none
        integer, intent(in) :: boundaries(2)
        logical, intent(in) :: boundary_type(2)
        integer, intent(in) :: Ngz
        type(box), intent(out) :: bbox

        bbox%boundaries = boundaries
        bbox%boundary_type = boundary_type
        bbox%Ngz = Ngz
        bbox%Nx = 2*(1 + boundaries(2) - boundaries(1)) ! Child grids have double the resolution


    end subroutine

end module box_mod
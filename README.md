# 1D_AMR_Fortran
A Fortran implementation of Berger-Collela adaptive mesh refinment for 1+1 hyperbolic PDEs. This is an extended and updated version of my earlier python toy code: https://github.com/EJB-Marshall/1D_AMR

This library is a work in progress! The code was designed to use (cell-centred) central upwind finite volume methods with 2nd-order TVD reconstruction, however it should also be straightforward to implement finite difference methods.

## To do:

* Clean up HDF routines, include option to save all patches separately rather than just the merged solution


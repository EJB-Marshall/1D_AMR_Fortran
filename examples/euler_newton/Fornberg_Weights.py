import numpy as np
from matplotlib import pyplot as plt
import h5py


def compute_interfaces(grid):
    interfaces = np.zeros((np.shape(grid)[0]+1))
    interfaces[0] = 0
    for i in range(np.shape(grid)[0]):

        dx_half = grid[i]-interfaces[i]
        interfaces[i+1] = grid[i] + dx_half

    return interfaces


def compute_integral_abs(soln,grid):

    interfaces = compute_interfaces(grid)
    dx = np.diff(interfaces) # Array of cell sizes

    norm = np.abs(np.sum(dx*soln[:,0]))
        
    return norm


def compute_l2_norm(soln,grid):

    interfaces = compute_interfaces(grid)
    dx = np.diff(interfaces) # Array of cell sizes

    norm = np.sqrt(np.sum(dx*soln[:]**2))
        
    return norm

norm_ratio_list = []

Output_AMR = h5py.File('./HDF_Files/test_N3200_K02_nparam3_sigma075_A0001.hdf5', 'r')
t = Output_AMR['Time'][:]

for time in range(0,np.shape(t)[0],30):
    soln_merged = Output_AMR['t_'+str(time)+'/soln_merged'][:,:].T
    grid_merged = Output_AMR['t_'+str(time)+'/grid_merged'][:]


    ############## Compute derivative weights
    M = 4 # Order of derivative
    N = 6 # N+1 points are used in the stencil
    delta = np.zeros((np.shape(grid_merged)[0],M+1,N+1,N+1))
    n_tot = np.shape(grid_merged)[0]
    for k in range(np.shape(grid_merged)[0]):
        x0 = grid_merged[k]

        left = int((N)/2)
        right = int((N)/2)
        if (k-right)<0:
            right = abs(k-(N))
            left = N-right
        if (k+left)>(n_tot-1):
            left = abs(k+(N)-(n_tot-1))
            right = N-left

        alphas = grid_merged[k-left:k+right+1]

            
        delta[k,0,0,0] = 1
        c1 = 1
        for n in range(1,N+1):
            c2 = 1
            for v in range(n):
                c3 = alphas[n] - alphas[v]
                c2 = c2*c3

                # Not needed if initially setting delta to zero...
                # if n <= M:
                #     delta[k,n,n-1,v] =0 

                for m in range(0,min(n,M)+1):
                    delta[k,m,n,v] = ((alphas[n] - x0)*delta[k,m,n-1,v] - m*delta[k,m-1,n-1,v])/c3
                
            for m in range(0,min(n,M)+1):
                delta[k,m,n,n] = c1/c2*(m*delta[k,m-1,n-1,n-1] - (alphas[n-1]-x0)*delta[k,m,n-1,n-1])
            
            c1 = c2

    ############## Compute derivatives
    derivative = np.zeros_like(soln_merged)
    N = 6
    for k in range(np.shape(grid_merged)[0]):

        left = int((N)/2)
        right = int((N)/2)
        if (k-right)<0:
            right = abs(k-(N))
            left = N-right
        if (k+left)>(n_tot-1):
            left = abs(k+(N)-(n_tot-1))
            right = N-left
        
        # Second Derivatives
        derivative[k,0] = np.sum(delta[k,3,N,:N+1]*soln_merged[k-left:k+right+1,0])
        # derivative[k,1] = np.sum(delta[k,3,N,:N+1]*soln_merged[k-left:k+right+1,1])
        derivative[k,1] = np.sum(delta[k,3,N,:N+1]*(soln_merged[k-left:k+right+1,1]/soln_merged[k-left:k+right+1,0]))

    

    ######## Compute Norms
    mu_deriv_norm = compute_l2_norm(derivative[:,0],grid_merged)
    munu_deriv_norm = compute_l2_norm(derivative[:,1],grid_merged)

    mu_norm = compute_l2_norm(soln_merged[:,0],grid_merged)
    # munu_norm = compute_l2_norm(soln_merged[:,1],grid_merged)
    munu_norm = compute_l2_norm(soln_merged[:,1]/soln_merged[:,0],grid_merged)

    if time == 0:
        norm_ratio_init = (mu_deriv_norm**2 + munu_deriv_norm**2)/(mu_norm**2 + munu_norm**2)
        # norm_ratio_init = (mu_deriv_norm**2 + munu_deriv_norm**2)

    

    norm_ratio = ((mu_deriv_norm**2 + munu_deriv_norm**2)/(mu_norm**2 + munu_norm**2))/norm_ratio_init
    # norm_ratio = (mu_deriv_norm**2 + munu_deriv_norm**2)/norm_ratio_init
    # norm_ratio = ((mu_deriv_norm**2 + munu_deriv_norm**2)/(mu_norm**2 + munu_norm**2))

    norm_ratio_list.append(norm_ratio)
    # print(np.shape(norm_ratio_list))


plt.rcParams.update({"text.usetex": True,
    "font.family": "serif",
    "font.serif": "Computer Modern",
    "savefig.bbox": "tight",
    "savefig.format": "pdf"})
plt.rc('font', size=16)

plt.plot(t[::30],norm_ratio_list)
plt.yscale('log')
plt.ylabel(r'$\frac{\|(\mu,\nu)\|_{3}}{\|(\mu,\nu)\|_{0}}(t)/\frac{\|(\mu,\nu)\|_{3}}{\|(\mu,\nu)\|_{0}}(0)$')
plt.xlabel(r'$\tau$')
plt.title(r'$N = 3200$, $K=0.2$, $n = 3$, $\alpha = 0.75$, $\epsilon = 0.001$')
plt.show()

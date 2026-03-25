import numpy as np
from matplotlib import pyplot as plt
import h5py

Output_AMR = h5py.File('./HDF_Files/test_normratio_n30.hdf5', 'r')
t = Output_AMR['Time'][:]

norm_ratio_list = []
for time in range(0,np.shape(t)[0],15):
    # soln_merged = Output_AMR['t_'+str(time)+'/soln_merged'][:,:].T
    grid_merged = Output_AMR['t_'+str(time)+'/grid_merged'][:]
    l2_norm = Output_AMR['t_'+str(time)+'/L2_norm'][:]
    l2_FD3_norm = Output_AMR['t_'+str(time)+'/L2_FD3_norm'][:]

    mu_norm = l2_norm[0]**2
    munu_norm = l2_norm[1]**2

    mu_norm_derivative = l2_FD3_norm[0]**2
    munu_norm_derivative = l2_FD3_norm[1]**2

    print(grid_merged.shape)

    norm_ratio = (mu_norm_derivative + munu_norm_derivative)/(mu_norm + munu_norm)
    # norm_ratio = (mu_norm + munu_norm)
    norm_ratio_list.append(norm_ratio)



plt.rcParams.update({"text.usetex": True,
    "font.family": "serif",
    "font.serif": "Computer Modern",
    "savefig.bbox": "tight",
    "savefig.format": "pdf"})
plt.rc('font', size=16)



plt.plot(t[::15],norm_ratio_list/norm_ratio_list[0])
plt.yscale('log')
plt.ylabel(r'$\frac{\|(\mu,\nu)\|_{3}}{\|(\mu,\nu)\|_{0}}(\tau)/\frac{\|(\mu,\nu)\|_{3}}{\|(\mu,\nu)\|_{0}}(0)$')
plt.xlabel(r'$\tau$')
plt.title(r'$N = 400$, up to 2 levels of refinement, $K=0.2$, $n = 30$, $\alpha = 0.75$, $\epsilon = 0.001$')
# plt.title(r'$N = 1600$, no AMR, $K=0.2$, $n = 30$, $\alpha = 0.75$, $\epsilon = 0.001$')
plt.show()
    
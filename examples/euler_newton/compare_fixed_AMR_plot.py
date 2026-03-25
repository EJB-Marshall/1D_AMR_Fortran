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


Output_fixed = h5py.File('./HDF_Files/Convergence_N6400_K02_Nparam3_Sigma07_A1.hdf5', 'r')
Output_AMR = h5py.File('./HDF_Files/test.hdf5', 'r')
t = Output_fixed['Time'][:]
# soln_merged = Output['t_'+str(i)+'/soln_merged'][:,:].T
# grid_merged = Output['t_'+str(i)+'/grid_merged'][:]


# for i in range(0,np.shape(t)[0]):


#     soln_merged = Output_fixed['t_'+str(i)+'/soln_merged'][:,:].T
#     grid_merged = Output_fixed['t_'+str(i)+'/grid_merged'][:]

#     soln_merged_AMR = Output_AMR['t_'+str(i)+'/soln_merged'][:,:].T
#     grid_merged_AMR = Output_AMR['t_'+str(i)+'/grid_merged'][:]

#     # print(np.shape(soln_merged[:,1]))

#     plt.plot(grid_merged,soln_merged[:,1],label='Fixed Mesh, N=6400')

#     plt.plot(grid_merged_AMR,soln_merged_AMR[:,1],'--',label='AMR, Base N = 400, max_levels = 8')
#     # plt.plot(grid_merged,soln_merged[:,0])
#     # plt.ylim([-0.1,1.5])
#     plt.title(t[i])
#     plt.legend()
#     plt.draw()
#     plt.pause(0.01)
#     plt.cla()


plt.rcParams.update({"text.usetex": True,
    "font.family": "serif",
    "font.serif": "Computer Modern",
    "savefig.bbox": "tight",
    "savefig.format": "pdf"})
plt.rc('font', size=16)

norm_fixed = []
norm_AMR = []
for i in range(0,np.shape(t)[0]):
    # soln_merged0 = Output_fixed['t_'+str(0)+'/soln_merged'][:,:].T
    soln_merged = Output_fixed['t_'+str(i)+'/soln_merged'][:,:].T
    grid_merged = Output_fixed['t_'+str(i)+'/grid_merged'][:]
    conservation_fixed = compute_integral_abs(soln_merged,grid_merged)
    norm_fixed.append(conservation_fixed)
    soln_merged = Output_AMR['t_'+str(i)+'/soln_merged'][:,:].T
    grid_merged = Output_AMR['t_'+str(i)+'/grid_merged'][:]
    conservation_AMR = compute_integral_abs(soln_merged,grid_merged)
    norm_AMR.append(conservation_AMR)

# plt.plot(t,norm_fixed-norm_fixed[0],label=r'Fixed Grid')
# plt.plot(t,norm_AMR-norm_AMR[0],label=r'AMR')
# plt.xlabel(r'$\tau$')
# plt.ylabel(r'$|\sum_{i=1}^{N}(\Delta x)_{i}\;\mu_{i}|(\tau) - |\sum_{i=1}^{N}(\Delta x)_{i}\;\mu_{i}|(0) $')
# # plt.yscale('log')
# # plt.ylim([norm_fixed[0]+-10**-12,norm_fixed[0]+10**(-12)])
# plt.tight_layout()
# plt.legend()
# plt.show()


end = np.shape(t)[-1]-1

soln_merged = Output_fixed['t_'+str(end)+'/soln_merged'][:,:].T
grid_merged = Output_fixed['t_'+str(end)+'/grid_merged'][:]

soln_merged_AMR = Output_AMR['t_'+str(end)+'/soln_merged'][:,:].T
grid_merged_AMR = Output_AMR['t_'+str(end)+'/grid_merged'][:]

plt.plot(grid_merged,soln_merged[:,1],label=r'Fixed Mesh')

plt.plot(grid_merged_AMR,soln_merged_AMR[:,1],label=r'AMR')
# plt.plot(grid_merged,soln_merged[:,0])
# plt.ylim([-0.1,1.5])
# plt.title("AMR vs Fixed Grid at t =" + str(t[end]))
plt.xlabel(r'$x$')
plt.ylabel(r'$\mu\nu$')
plt.tight_layout
plt.legend()
plt.show()
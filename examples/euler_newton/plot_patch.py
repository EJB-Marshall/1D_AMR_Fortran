import numpy as np
from matplotlib import pyplot as plt
import h5py


Output = h5py.File('./HDF_Files/test_N800_K02_nparam3_sigma075.hdf5', 'r')
t = Output['Time'][:]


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

norm = []
for i in range(0,np.shape(t)[0]):
    soln_merged0 = Output['t_'+str(0)+'/soln_merged'][:,:].T
    soln_merged = Output['t_'+str(i)+'/soln_merged'][:,:].T
    grid_merged = Output['t_'+str(i)+'/grid_merged'][:]
    conservation = compute_integral_abs(soln_merged,grid_merged)
    norm.append(conservation)

plt.plot(t,norm)
# plt.yscale('log')
plt.tight_layout()
plt.show()

# i = 0

# soln_merged = Output['t_'+str(i)+'/soln_merged'][:,:].T
# grid_merged = Output['t_'+str(i)+'/grid_merged'][:]

# plt.plot(grid_merged,soln_merged[:,0])
# # plt.plot(grid_merged,soln_merged[:,0])
# # plt.ylim([-0.1,0.1])
# plt.title(t[i])
# plt.show()

for i in range(0,np.shape(t)[0]):


    soln_merged = Output['t_'+str(i)+'/soln_merged'][:,:].T
    grid_merged = Output['t_'+str(i)+'/grid_merged'][:]

    # print(np.shape(soln_merged[:,1]))

    plt.plot(grid_merged,soln_merged[:,0],'.',markersize = 1.5)
    # plt.plot(grid_merged,soln_merged[:,0])
    # plt.ylim([-0.1,1.5])
    plt.title(t[i])
    plt.draw()
    plt.pause(0.01)
    plt.cla()






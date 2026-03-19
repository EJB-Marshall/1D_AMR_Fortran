import numpy as np
from matplotlib import pyplot as plt
import h5py


Output = h5py.File('./HDF_Files/output.hdf5', 'r')
t = Output['Time'][:]


def compute_integral_abs(soln):

    dx = (2*np.pi-0.0)/400
    print(np.shape(soln))
    norm = np.abs(dx*np.sum(soln[:,0]))
        
    return norm

norm = []
# for i in range(0,np.shape(t)[0]):
#     soln_merged0 = Output['t_'+str(0)+'/soln_merged'][:,:].T
#     soln_merged = Output['t_'+str(i)+'/soln_merged'][:,:].T
#     consveration = compute_integral_abs(soln_merged-soln_merged0)
#     norm.append(consveration)

# plt.plot(t,norm)
# plt.yscale('log')
# plt.tight_layout()
# plt.show()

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

    print(np.shape(soln_merged[:,1]))

    plt.plot(grid_merged,soln_merged[:,1],'.',markersize = 1.5)
    # plt.plot(grid_merged,soln_merged[:,0])
    # plt.ylim([-0.1,1.5])
    plt.title(t[i])
    plt.draw()
    plt.pause(0.01)
    plt.cla()






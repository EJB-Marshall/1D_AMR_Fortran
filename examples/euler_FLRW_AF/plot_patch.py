import numpy as np
from matplotlib import pyplot as plt
import h5py


Output_1 = h5py.File('./HDF_Files/test_run.hdf5', 'r')
t = Output_1['Time'][:]

# Output_3 = h5py.File('./HDF_Files/output_level3.hdf5', 'r')
# t = Output_3['Time'][:]

# Output_6 = h5py.File('./HDF_Files/output_level6.hdf5', 'r')
# t = Output_6['Time'][:]



def compute_integral_abs(soln):

    dx = (2*np.pi-0.0)/400
    print(np.shape(soln))
    norm = np.abs(dx*np.sum(soln[:,0]))
        
    return norm

norm = []
# for i in range(0,np.shape(t)[0]):
#     soln_merged0 = Output_6['t_'+str(0)+'/soln_merged'][:,:].T
#     soln_merged = Output_6['t_'+str(i)+'/soln_merged'][:,:].T
#     conservation = compute_integral_abs(soln_merged-soln_merged0)
#     norm.append(conservation)

# plt.plot(t,norm)
# plt.yscale('log')
# plt.tight_layout()
# plt.show()

for i in range(0,np.shape(t)[0],3):

    soln_merged = Output_1['t_'+str(i)+'/soln_merged'][:,:].T
    grid_merged = Output_1['t_'+str(i)+'/grid_merged'][:]

    mask = grid_merged < 40.0

    plt.plot(grid_merged[mask],0.5*(soln_merged[mask,0]-soln_merged[mask,1]),'.',markersize=0.5)
    # plt.plot(grid_merged,soln_merged[:,0])
    # plt.ylim([-0.1,1.5])
    # plt.ylim([0.75,1.5])
    plt.title(t[i])
    plt.draw()
    plt.pause(0.01)
    plt.cla()


# soln_merged = Output_1['Solution/Solution_Array'][:,:]
# grid_merged = Output_1['x_coordinates'][:]


# for i in range(0,np.shape(t)[0],3):

    
#     plt.plot(grid_merged,soln_merged[i,0,:])
#     # plt.plot(grid_merged,soln_merged[:,0])
#     plt.ylim([0.75,1.5])
#     plt.title(t[i])
#     plt.draw()
#     plt.pause(0.01)
#     plt.cla()





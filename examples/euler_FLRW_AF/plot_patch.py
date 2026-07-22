import numpy as np
from matplotlib import pyplot as plt
import h5py


Output_1 = h5py.File('./HDF_Files/euler_test.hdf5', 'r')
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
#     consveration = compute_integral_abs(soln_merged-soln_merged0)
#     norm.append(consveration)

# plt.plot(t,norm)
# plt.yscale('log')
# plt.tight_layout()
# plt.show()

for i in range(0,np.shape(t)[0],5):

    soln_merged = Output_1['t_'+str(i)+'/soln_merged'][:,:].T
    grid_merged = Output_1['t_'+str(i)+'/grid_merged'][:]

    plt.plot(grid_merged,soln_merged[:,0],'.',markersize = 1.5)
    # plt.plot(grid_merged,soln_merged[:,0])
    plt.ylim([-0.1,1.5])
    plt.title(t[i])
    plt.draw()
    plt.pause(0.005)
    plt.cla()



# Create figure and axis
# fig, ax = plt.subplots(3,1)
# for i in range(0,np.shape(t)[0],5):

#     soln_merged1 = Output_1['t_'+str(i)+'/soln_merged'][:,:].T
#     grid_merged1 = Output_1['t_'+str(i)+'/grid_merged'][:]

#     soln_merged3 = Output_3['t_'+str(i)+'/soln_merged'][:,:].T
#     grid_merged3 = Output_3['t_'+str(i)+'/grid_merged'][:]

#     soln_merged6 = Output_6['t_'+str(i)+'/soln_merged'][:,:].T
#     grid_merged6 = Output_6['t_'+str(i)+'/grid_merged'][:]


#     # plt.plot(grid_merged1,soln_merged1[:,0],'.',markersize = 1.5)
#     # plt.plot(grid_merged3,soln_merged3[:,0],'.',markersize = 1.5)
#     # plt.plot(grid_merged6,soln_merged6[:,0],'.',markersize = 1.5)

    
#     ax[0].plot(grid_merged1,soln_merged1[:,0],'.',markersize = 1.5,label='1 level')
#     ax[1].plot(grid_merged3,soln_merged3[:,0],'.',markersize = 1.5,label='Up to 3 levels')
#     ax[2].plot(grid_merged6,soln_merged6[:,0],'.',markersize = 1.5,label='Up to 6 levels')
#     ax[0].set_ylim([-0.1,0.7])
#     ax[1].set_ylim([-0.1,0.7])
#     ax[2].set_ylim([-0.1,0.7])
#     ax[0].set_title(t[i])
#     ax[0].legend()
#     ax[1].legend()
#     ax[2].legend()
#     plt.draw()
#     plt.pause(0.01)
#     ax[0].cla()
#     ax[1].cla()
#     ax[2].cla()






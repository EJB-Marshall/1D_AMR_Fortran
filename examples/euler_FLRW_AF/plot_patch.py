import numpy as np
from matplotlib import pyplot as plt
import h5py


Output_1 = h5py.File('./HDF_Files/test_run.hdf5', 'r')
t = Output_1['Time'][:]
x_min   = Output_1.attrs["x_min"]
x_max   = Output_1.attrs["x_max"]
Nx_base = Output_1.attrs["Nx_base"]

print(x_min)
print(x_max)
print(Nx_base)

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


#########################################
# Plot H^{3} Norm
#########################################
H3_w = np.zeros_like(t)
L2_w = np.zeros_like(t)
H3_mu = np.zeros_like(t)
L2_mu = np.zeros_like(t)
for i in range(0,np.shape(t)[0]):

    L2_mu[i], L2_w = Output_1['t_'+str(i)+'/L2_norm'][:]
    H3_mu[i], H3_w = Output_1['t_'+str(i)+'/L2_FD3_norm'][:]


H3_func = H3_mu**2 + H3_w**2
L2_func = L2_mu**2 + L2_w**2
norm_ratio = (H3_func/L2_func)
plt.plot(t,H3_func,label='H3')
plt.plot(t,L2_func,label='l2')
# plt.plot(t,norm_ratio/norm_ratio[0],label='H3/L2')
plt.legend()
plt.yscale('log')
plt.show()

    

#     # mask = grid_merged < 40.0

#     # print(soln_merged.shape)
#     # print(grid_merged.shape)

#     deriv = np.gradient(soln_merged[:,1],grid_merged,edge_order=2)

#     plt.plot(grid_merged,deriv,markersize=0.5)
#     # plt.plot(grid_merged,soln_merged[:,0])
#     # plt.ylim([-0.1,1.5])
#     # plt.ylim([0.8,1.2])
#     plt.title(t[i])
#     plt.xlabel(r'$r$')
#     plt.draw()
#     plt.pause(0.01)
#     plt.cla()





#########################################
# Plot animation
########################################

for i in range(0,np.shape(t)[0],20):

    soln_merged = Output_1['t_'+str(i)+'/soln_merged'][:,:].T
    grid_merged = Output_1['t_'+str(i)+'/grid_merged'][:]

    # mask = grid_merged < 40.0

    # print(soln_merged.shape)
    # print(grid_merged.shape)

    # deriv = np.gradient(soln_merged[:,1],grid_merged,edge_order=2)

    plt.plot(grid_merged,soln_merged[:,1],'.',markersize=1.0)
    # plt.ylim([0.5,1.5])
    # plt.ylim([0.8,1.2])
    plt.title(t[i])
    plt.xlabel(r'$r$')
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





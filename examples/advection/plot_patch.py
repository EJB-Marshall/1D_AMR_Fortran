import numpy as np
from matplotlib import pyplot as plt
import h5py


Output_1 = h5py.File('./HDF_Files/output.hdf5', 'r')
t = Output_1['Time'][:]
x_coords = Output_1['x_coordinates'][:]
dx = np.abs(x_coords[1]-x_coords[2])


soln_1 = Output_1['Solution/Solution_Array'][:,:,:]

print(soln_1.shape)

for i in range(1,np.shape(t)[0],2):

    plt.plot(x_coords,soln_1[i,0,:])
    plt.draw()
    plt.pause(0.005)
    plt.cla()






#!/usr/bin/python3

import sys

import math
import numpy as np
import matplotlib.pyplot as plt
import os
import io

if len(sys.argv) > 1:
    with open(sys.argv[1], "r") as f:
        rho_data = f.read()
        rho_data_lines = rho_data.split("\n")
else:
    print("need the stm cube file")  
    exit(0)

xcells = 1
ycells = 1

rho_data_lines = [s for s in rho_data_lines if '#' not in s]
num_atoms = int(rho_data_lines[0].split()[0])
real_or_complex = int(rho_data_lines[0].split()[4])
if real_or_complex == 2:
    print("STM data cannot be complex, check the .cube file")
    exit(0)
nx = int(rho_data_lines[1].split()[0])
ny = int(rho_data_lines[2].split()[0])
nz = int(rho_data_lines[3].split()[0])

atom_zpos = []
bohr = 0.529177
for i in range(num_atoms):
    atom_zpos.append(float(rho_data_lines[i+4].split()[4]) * bohr)


vec = np.ndarray([3,3], dtype = float)
for i in range(3):
    for j in range(3):
        vec[i][j] = float(rho_data_lines[1+i].split()[j+1]) * bohr

if abs(vec[0][1]) > 1.0e-5 or abs(vec[0][2]) > 1.0e-5:
    print(vec[0][1], vec[0][2])
    print("the first vector need to be along x axis")
    exit(0)

zmax = float(max(atom_zpos))
zmin = float(min(atom_zpos))
z_length = vec[2][2] * nz

vol_data = ''.join(rho_data_lines[num_atoms+4:]).split()
rho_1d = np.array(vol_data, dtype= float)

rho_3d = rho_1d.reshape(nx,ny,nz*real_or_complex)
rho_xy = np.ndarray([nx,ny], dtype = float)


vol_data = ''.join(rho_data_lines[num_atoms+4:]).split()
z_height = zmax + float(sys.argv[2])
z_plane = int(z_height/vec[2][2])
z_height = z_plane * vec[2][2] - zmax
print("atom zmax zmin ", zmax, zmin, z_height)

rho_xy = rho_3d[:,:, z_plane]

 
#color_map = st.sidebar.radio("color map", ["hot", "inferno", "Greys_r"])
color_map = "hot"
color_map = "inferno"

#spline_type = col3.checkbox("spline interpolation for image", False)
X = np.ndarray([nx *xcells, ny *ycells], dtype = float)
Y = np.ndarray([nx *xcells, ny *ycells], dtype = float)
rho_ext = np.ndarray([nx *xcells,ny *ycells], dtype = float)
a_length = vec[0][0] * nx
for j in range(ny * ycells):
    for i in range(nx * xcells):
        X[i][j] = i * vec[0][0] + j * vec[1][0]
        Y[i][j] = i * vec[0][1] + j * vec[1][1]
        rho_ext[i][j] = float(rho_xy[i%nx][j%ny])

fig, ax = plt.subplots(figsize=(15,15))

    #pos = ax.imshow(rho_ext, cmap =color_map, x_ax = X, y_ax = Y)
pos = ax.pcolormesh(X, Y, rho_ext, cmap =color_map)
#ax.set_aspect((ymax-ymin)/(xmax-xmin))
ax.set_aspect("equal")
ax.set_xlabel('X($\mathrm{\AA}$)')
ax.set_ylabel('Y($\mathrm{\AA}$)')

cax = fig.add_axes([ax.get_position().x1+0.01,ax.get_position().y0,0.02,ax.get_position().height])

plt.colorbar(pos, cax=cax)


format(z_height, ".2f")
       
fn=sys.argv[1].replace('cube', 'height_'+ format(z_height, ".1f") + 'A.png')

print(len(fn))
plt.savefig(fn, format='png', dpi =600)


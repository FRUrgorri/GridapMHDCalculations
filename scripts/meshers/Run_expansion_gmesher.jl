using DrWatson
@quickactivate "GridapMHDCalculations" 

using GridapMHDCalculations.models.meshers

#Output mesh name
msh_name="gmsh_test.msh"

#Flow parameters affecting the mesh
Ha = 10.0   

#Geometry parameters
r = 4.0         # Expansion ratio
β = 0.2         # Outlet channel aspect ratio
L_in = 1.0      # Inlet length
L_out = 2.0     # Outlet length

#Mesh parameters

N_Ha = 4        # Total number of cells along the Hartmann direction
N_side = 4      # Total number of cells along the side direction
dx = 0.1        # Distance of the first cell in the sudden expansion (x=0)
N_in = 4        # Number of cells along the inlet channel
N_out = 4      # Number of cells along the outlet channel

R_in = R_calc(N_in, dx, L_in)
R_out = R_calc(N_out, dx, L_out)

params = @dict Ha r β L_in L_out N_Ha N_side dx N_in N_out R_in R_out

expansion_gmesh_generator(params; output_file=msh_name)
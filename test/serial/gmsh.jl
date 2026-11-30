"""
Test of an abrupt expansion along the direction of B with an extrusion mesh generated with gmsh.
The mesh has been generated using the expansion gmesh generator of the .models.meshers module 
"""

function Run_test_gmsh(mesh_file::String;
    Ha::Real = 10.0,          #Hartmann number
    Re::Real = 1.0,           #Reynolds number
    β::Real = 0.2,          #Channel aspect ratio
    solve::Bool = true,     #Solve the problem
    mesh2vtk::Bool = false, #Save the mesh
  )

    #Definne the gmsh model
    g_mesh=gmsh_mesh(mesh_file)

    #Define the boundary fields
    Q = hcubature(x->Shercliff_u(β,-1.0, Ha,20)(x[1],x[2]),[-β,-1.0],[β,1.0])[1]
    U_inlet((x,y,z))=VectorValue(Shercliff_u(β, Ha, 20, Q)(y,z),0.0,0.0)

    tags_U = ["wall","inlet"]
    tags_J = ["wall","outlet","inlet"]
    tags_φ = String[]
    tags_domain = ["fluid"]

    tags = BC_tags(tags_U,tags_J,tags_φ,tags_domain)
    values = BC_values([VectorValue(0.0,0.0,0.0),U_inlet])
    bounds = BC(tags,values)

    #Define the mounted expansion model
    mounted_gmodel = mounted_gmsh_model(g_mesh, bounds)

    #Define the dimensionless numbets
    numbers = Dimensionless_numbers(;Ha=Ha,Re=Re)

    #Define solver (direct solver MUMPS in H1Hdiv formulation)
  """
   solver_direct = Dict(
    :solver => :petsc,
    :matrix_type    => SparseMatrixCSR{0,PetscScalar,PetscInt},
    :vector_type    => Vector{PetscScalar},
    :petsc_options  => "-snes_monitor -ksp_error_if_not_converged true \\
                        -ksp_converged_reason -ksp_type preonly -pc_type lu \\
                        -pc_factor_mat_solver_type mumps -mat_mumps_icntl_7 0 \\
                        -mat_mumps_icntl_28 1 -mat_mumps_icntl_29 2 -mat_mumps_icntl_4 3 \\
                        -mat_mumps_cntl_1 0.001",
    :niter          => 100,
    :rtol           => 1e-5,
    :initial_values => Dict(
      :u => U_inlet,
      :j => VectorValue(0.0,0.0,0.0),
      :p => 0.0,
      :φ => 0.0,
      ),
  )
 """
 
    SteadyState(mounted_gmodel, numbers;
          title = "gmsh_test",
          path = "./data/tests/serial",
          np = 1,
          solver = :julia,
          convection = :none,
          fespaces = FEspaces_options(:Qk_dPkm1,:H1),
          post_process = writeFields_vtk,
          solve = solve, 
          mesh2vtk = mesh2vtk
    )

    return nothing

end
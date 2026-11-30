module GridapMHDCalculations

using Revise

#include("../../master/GridapMHD.jl/src/GridapMHD.jl")       #TDB: Add a global path or something along those lines
#using .GridapMHD: main, default_solver_params, uses_petsc     #.GridapMHD = GridapMHDCalculations.GridapMHD This is necessary to get the exports from GridapMHD

using GridapMHD: main, default_solver_params, uses_petsc

using PartitionedArrays
using SparseArrays
using SparseMatricesCSR

using Gridap
using Gridap.Helpers, Gridap.Algebra, Gridap.CellData, Gridap.ReferenceFEs
using Gridap.Geometry, Gridap.FESpaces, Gridap.MultiField, Gridap.ODEs
using Gridap.Fields

using GridapDistributed
using GridapGmsh
using GridapPETSc
using GridapP4est
using GridapSolvers

using FileIO
using BSON

using Cubature

include("types.jl")
export Dimensionless_numbers, mounted_models, FEspaces_options

include("models/models.jl")

include("SteadyState.jl")
export SteadyState

include("MagneticFields.jl")
include("PostProcess.jl")
export exec_post_process, output_info

include("utils.jl")
export get_tag_names, get_tag_domain_names

#Plots
include("plots/plots.jl")

#Tests
include("../test/serial/serialTest.jl")
include("../test/mpi/mpiTest.jl")

end # module GridapMHDCalculations

"""
  SteadyState(arguments...; keyword arguments...)

Driver that solves an MHD inductionless problem in steady state.

# Positional arguments
- `mounted_model`: struct of the supertype mounted_models. See insulated_channel for an example
- `numbers` : Dimensionless numbers that defines the simulation (Ha, Re, N). It is given as a Dimensionless_numbers struct

# Keyword arguments  
- `backend = nothing`: backend for parallelization. Values: nothing, :sequential or :mpi.
- `np = nothing`: array describing mesh partitioning for parallelization. Partitions perlevel in case of multigrid
- `title = "Solid"`: job title used for saved files.
- `path = "."`: path where saved files are stored.
- `normalization = :mhd` normalization of the problem variables (pressure) :mhd or :cfd
- `convection = true`: toggle for the weak form convective term.
- `solve = true`: toggle to run the solver.
- `solver = :julia`: solver to be used and additional solver parameters.
- `verbose = true`: print time statistics.
- `fespaces = Dict{Symbol,Any}(:order_u => 2, :order_j => 2, :fluid_disc => :Qk_dPkm1, :current_disc => :RT): Dictionay with the fe spaces options
- `μ_BC::Real = 2.0`: Penalty factor of the no slip BC in the HdivH1 and HdivHdiv formulations
- `ζ::Real = 0.0`: Augmented Lagrangian factor for the iterative solver
"""
function SteadyState(args...;
  backend::Union{Nothing,Symbol} = nothing,
  np::Union{Integer,NTuple{3,Integer}} = (1,1,1),
  title::String = "MHD_SS",
  path::String = ".",
  kwargs...
 ) 
  if isa(backend,Nothing)
    @assert np ∈ [1,(1,1,1)] "Attempt to perform a serial calculations but not identity partition tupple is given"
    info, t, pp_out = _SteadyState(args...;title=title,rank_partition=np,path=path,kwargs...)
  else
    @assert backend ∈ [:sequential,:mpi]
    if backend === :sequential
      info, t, pp_out = _SteadyState(args...;distribute=DebugArray,rank_partition=np,title=title,path=path,kwargs...)
    else
      info, t, pp_out = with_mpi() do distribute
        _SteadyState(args...;distribute=distribute,rank_partition=np,title=title,path=path,kwargs...)
      end
    end
  end

    info[:np] = np
    info[:backend] = backend
    info[:title] = title
    map_main(t.data) do data
      for (k,v) in data
        info[Symbol("time_$k")] = v.max
      end
      save(joinpath(path,"info","$title.bson"),info)
    end

  return pp_out
end

function _SteadyState(mounted_model::mounted_models, numbers::Dimensionless_numbers;
  title::String = "MHD_SS",
  path::String = ".",
  distribute::Union{Nothing,Type{DebugArray},Function} = nothing, 
  rank_partition::Union{Nothing,Integer,NTuple{3,Integer}} = nothing,           
  normalization::Symbol = :mhd,                 
  convection::Symbol = :newton,   
  solve::Bool = true,
  solver::Union{Dict,Symbol} = :julia,
  verbose::Bool = true,
  mesh2vtk::Bool = false,
 #  μ = 0.0,
  μ_BC::Real = 2.0,
  ζ::Real = 0.0,
  fespaces::FEspaces_options = FEspaces_options(),
  post_process::Union{Nothing,Function,Vector{Function}} = nothing,
 ) 

  info = Dict{Symbol,Any}()

  params = Dict{Symbol,Any}(
    :solve=>solve,
   #    :res_assemble=>res_assemble,
   #    :jac_assemble=>jac_assemble,
  )

  # Communicator
  if isa(distribute,Nothing)
    distribute = DebugArray
  end
  
  # With the mpi backend, distribute(x;kwargs) is an anonymus function definded inside with_mpi(f;kwargs) (inside PartitionedArrays). 
  # It is defined as x->distribute_with_mpi(x;kwargs) which returns an MPIArray. x is the collection that is distributed, in this case a LinearIndices array (AbstracArray) 
  
  ranks = length(rank_partition) == 3 ?  (prod(rank_partition),) : (rank_partition,)
  parts = distribute(LinearIndices(ranks))
  
  # Timer
  t = PTimer(parts,verbose=verbose)
  params[:ptimer] = t
  tic!(t,barrier=true)

  # Solver
  if isa(solver,Symbol)
    solver = default_solver_params(Val(solver))
  end
  params[:solver] = solver
  
  #Fespaces parameters

  (;fluid_disc,current_disc,order_u,order_j) = fespaces

  params[:fespaces] = Dict{Symbol,Any}(
    :fluid_disc => fluid_disc,
    :current_disc => current_disc,
    :order_u => order_u,
    :order_j => order_j,
  )

  #Unpack inputs
  (;Ha,Re,N) = numbers

  # Reduced quantities
  @assert normalization ∈ [:mhd,:cfd]
  if normalization == :mhd
    α = 1.0/N
    β = 1.0/Ha^2
    γ = 1.0
  else
    α = 1.0
    β = 1.0/Re
    γ = N
  end
  
  #Build the model from mounted model structure
  
  # model = rank_partition == (1,1,1) ? mounted_model() : mounted_model(parts,rank_partition)
  # There is something prevetin the serial call of CartesianDiscreteModel inside GridapMHD.main.jl. It is probably a minnor fix but in the meantime mounted_model() is not callable

  if length(rank_partition) == 1
    model = ranks== 1 ? mounted_model() : mounted_model(parts)
    multigrid = nothing #TBD: Multigrid wiht gmsh models. Keep it simple for now
  else
    model,multigrid =  mounted_model(parts,rank_partition)  
  end

  params[:multigrid] = multigrid  #Ignored in single grid case

  params[:model] = model

  domain_tags = get_tag_domain_names(mounted_model)
  Ω = isempty(domain_tags) ? Interior(model) : Interior(model;tags=domain_tags[1])

  if mesh2vtk
    meshpath = joinpath(path, title*"_mesh")
    mkpath(meshpath)
    writevtk(model, meshpath)
  end
 
  #Prepare the input dictionary
  params[:fluid] = Dict{Symbol, Any}(
    :domain=>isempty(domain_tags) ? nothing : domain_tags[1],
    :α=>α,
    :β=>β,
    :γ=>γ,
    :f=>mounted_model.source,
    :B=>mounted_model.B,
    :ζᵤ => ζ,
    :convection=>convection,
    :μ => μ_BC,
  )
   
 """ 
  if (tw_s > 0.0) || (tw_Ha > 0.0)
    params[:fluid][:domain] = "fluid"
    σ_Ω = σ_field(model, Ω, cw_Ha, cw_s, tw_Ha, tw_s)
    params[:solid] = Dict(:domain=>"solid", :σ=>σ_Ω)
  end
 """

  #Unpack BC tags and values
  
  (;tags_U, tags_J, tags_φ) = mounted_model.BCs.tags
  (;U, J, φ) = mounted_model.BCs.values

  # Boundary conditions dictionary
    j_BC = Dict(
      :tags => tags_J,
      :values => J
    )

    u_BC = Dict(
      :tags => tags_U,
      :values => U
    )
  
  params[:bcs] = Dict(
    :u => u_BC,
    :j => j_BC,
   #    :thin_wall=>thinWall_params, #TBD
  )

  if current_disc == :H1
    if isempty(tags_φ)
      params[:bcs][:φ] = Dict(:tags=>[])
      params[:fespaces][:φ_constrain] = :zeromean
    else
      params[:bcs][:φ] = Dict(
        :tags => tags_φ,
        :values => φ
        )
    end
  end

 """
 TBD: Allow a more general stabilization (at least a bit)
  # Stabilization method
  if μ > 0
    ĥ = b/nl[1]    See how the cell size is computed in GridapTritium
    params[:bcs][:stabilization] = Dict(:μ=>μ*ĥ, :domain=>"fluid")
  end
 """
  toc!(t,"pre_process")

  # Solve it
  if !uses_petsc(params[:solver])
    xh,fullparams,info = main(params;output=info)
  else
    petsc_options = params[:solver][:petsc_options]
    xh,fullparams,info = GridapPETSc.with(args=split(petsc_options)) do
      xh,fullparams,info = main(params;output=info)
      GridapPETSc.gridap_petsc_gc() # Destroy all PETSc objects
      return xh,fullparams,info
    end
  end
  
  

  #Post process functions
  if isnothing(post_process)
    println("No postprocess actions")
  else
    #Construct the output_info and execute the selected postprocess function
    outputs=output_info(xh,Ω,mounted_model.B,path,title)
    pp_out=exec_post_process(post_process)(outputs)
    toc!(t,"post_process")
  end

  t = fullparams[:ptimer]

  if verbose
    display(t)
  end


 # Info about the solution
  info[:order_u] = order_u
  info[:order_j] = order_j
  info[:ncells] = num_cells(model)
  info[:fluid_disc] = fluid_disc
  info[:current_disc] = current_disc
  info[:ndofs] = length(get_free_dof_values(xh))
  info[:ndofs_u] = length(get_free_dof_values(xh[1]))
  info[:ndofs_p] = length(get_free_dof_values(xh[2]))
  if current_disc == :RT
    info[:ndofs_j] = length(get_free_dof_values(xh[3]))
    info[:ndofs_φ] = length(get_free_dof_values(xh[4]))
  else
    info[:ndofs_j] = "No current dofs"
    info[:ndofs_φ] = length(get_free_dof_values(xh[3]))
  end
  info[:normalization] = normalization
  info[:Re] = Re
  info[:Ha] = Ha
  info[:N] = N
  info[:convection] = convection
  info[:ζ] = ζ
  info[:μ_BC] = μ_BC
  
 #  info[:cw] = cw
  
 #  info[:μ] = μ

  return info, t, pp_out 
end


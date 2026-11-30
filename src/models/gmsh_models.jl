"""
 Struct containing the information of gmsh mesh
#Fields
 -`geom_file`: Name of the gmsh geometry file located in the src/meshers/gmsh_files/gmsh_files directory
 -`mesh_file`: Name of the gmsh mesh file located in the src/meshers/gmsh_files/gmsh_files directory

 Provide either the geometry file to generate the mesh or the mesh itself. If both are provided, the provided mesh will be used and the geometry file will be ignored. If only the geometry file is provided, the mesh will be generated from it.

"""

struct gmsh_mesh 
    geom_file::String                #Name of the gmsh geometry file located in the src/models/gmsh_files directory
    mesh_file::String                #Name of the gmsh mesh file located in the src/models/gmsh_files directory   

    function gmsh_mesh(geom_file::String, mesh_file::String)  #Geom file is ignored if mesh file is provided
        endswith(mesh_file, ".msh")  || throw(ArgumentError("mesh_file field must end with .msh"))
        new(geom_file, mesh_file)
    end
end


function gmsh_mesh(file::String)

    if endswith(file, ".geo")  

        geo = joinpath(@__DIR__, "meshers/gmsh_files", file)
        msh = joinpath(@__DIR__, "meshers/gmsh_files", replace(file, ".geo" => ".msh"))

      gmsh.initialize()
        try
            gmsh.option.setNumber("General.Terminal", 1)
            gmsh.open(geo)                   # Loads and executes the .geo geometry
            gmsh.model.mesh.generate(3)       # Creates the 3D mesh
            gmsh.write(msh)  # Saves the mesh to a .msh file
        finally
            gmsh.finalize()
        end
      gmsh_mesh(file,replace(file, ".geo" => ".msh"))

    elseif endswith(file, ".msh")       
        gmsh_mesh("",file)

    else
        throw(ArgumentError("files field must be a path to a .geo or .msh file"))
    end
end

"""
Struct containing the information of a GridapMHD mounted gmsh model
#Fields
 -`mesh`: Instance of the gmsh_mesh struct
 -`BCs`: tags and BC values of the model
 -`B`: External magnetic field
 -`source`: external source
"""

struct mounted_gmsh_model <: mounted_models
   mesh::gmsh_mesh
   BCs::BC
   B::Union{VectorValue{3,Float64},Function}
   source::Union{VectorValue{3,Float64},Function}  
end

#Default instance for mounted_gmsh_model with B field in the y direction
mounted_gmsh_model(mesh::gmsh_mesh,BCs::BC, B::Union{VectorValue{3,Float64},Function}) = mounted_gmsh_model(mesh,BCs,B,VectorValue(0.0,0.0,0.0))
mounted_gmsh_model(mesh::gmsh_mesh,BCs::BC) = mounted_gmsh_model(mesh,BCs,VectorValue(0.0,1.0,0.0))

#Serial and parallel constructors for mounted_gmsh_model. 

function (mounted_gmodel::mounted_gmsh_model)() 
    
    mesh_path = joinpath(@__DIR__, "meshers/gmsh_files", mounted_gmodel.mesh.mesh_file)
    isfile(mesh_path) || throw(ArgumentError("Mesh file $(mesh_path) does not exist. Please provide a valid mesh file or generate the mesh from the geometry file."))

    model = GmshDiscreteModel(mesh_path)
    tags_gmsh = get_tag_names(model)

    tags_BC = get_tag_names(mounted_gmodel)
    tags_domain = get_tag_domain_names(mounted_gmodel)
    tags_mounted = vcat(tags_BC, tags_domain)
    false ∈ map(isequal,tags_gmsh,tags_mounted) && error("The defined BC tags do not match the gmsh tags")
    
    return model
end

function (mounted_gmodel::mounted_gmsh_model)(parts::Union{AbstractVector,MPIArray}) 
    
    mesh_path = joinpath(@__DIR__, "meshers/gmsh_files", mounted_gmodel.mesh.mesh_file)
    isfile(mesh_path) || throw(ArgumentError("Mesh file $(mesh_path) does not exist. Please provide a valid mesh file or generate the mesh from the geometry file."))

    model = GmshDiscreteModel(parts,mesh_path)
    tags_gmsh = get_tag_names(model)
    
    tags_gmsh = get_tag_names(model)
    tags_BC = get_tag_names(mounted_gmodel)
    tags_domain = get_tag_domain_names(mounted_gmodel)
    tags_mounted = vcat(tags_BC, tags_domain)
    false ∈ map(isequal,tags_gmsh,tags_mounted) && error("The defined BC tags do not match the gmsh tags")
    
    return model
end
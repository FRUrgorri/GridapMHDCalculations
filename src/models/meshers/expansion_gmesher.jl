"""
Expansion mesh generator for Gmsh
"""


#Inflaction ratio calculator for a geometric progression of the mesh ceel
function R_calc(N::Integer,   #Total number of cells along the segment
                Dx::Real, #Distance of the first node
		        L::Real   #Total lenght of the segment
)

    f(r;_N,_Dx) =_Dx*(1-r[1]^_N)/(1-r[1])-L
    fs(r) = f(r;_N=N,_Dx=Dx)
    sol = nlsolve(fs,[2.0])
    return sol.zero[1]
end

function smolentsev_layers(Ha::Real, n_layers::Integer, direction::Symbol)
    Ha > 1 || throw(ArgumentError("Ha must be greater than 1"))
    n_layers > 0 || throw(ArgumentError("The number of layers must be positive"))

    a = if direction === :side
        sqrt(sqrt(Ha) / (sqrt(Ha) - 1))
    elseif direction === :field
        sqrt(Ha / (Ha - 1))
    else
        throw(ArgumentError("direction must be :side or :field"))
    end
    c = (a + 1) / (a - 1)

    return [
        begin
            s = c^(2 * (i / n_layers - 0.5))
            ((a + 1) * s - a + 1) / (2 * (1 + s))
        end
        for i in 1:n_layers
    ]
end

function add_physical_group(dim, entities, name)
    tag = gmsh.model.addPhysicalGroup(dim, entities)
    gmsh.model.setPhysicalName(dim, tag, name)
    return tag
end

function set_flowwise_transfinite_curves!(L_in, L_out, N_in, N_out, R_in, R_out)
    tolerance = 1e-8 * max(1.0, L_in, L_out)
    inlet_curves = 0
    outlet_curves = 0

    for (_, curve_tag) in gmsh.model.getEntities(1)
        bounds = gmsh.model.getBoundingBox(1, curve_tag)
        xmin, xmax = bounds[1], bounds[4]

        is_outlet = isapprox(xmin, 0.0; atol=tolerance) &&
                    isapprox(xmax, L_out; atol=tolerance)
        is_inlet = isapprox(xmin, -L_in; atol=tolerance) &&
                   isapprox(xmax, 0.0; atol=tolerance)
        (is_outlet || is_inlet) || continue

        endpoints = gmsh.model.getBoundary([(1, curve_tag)], false, true, false)
        start_point = gmsh.model.getValue(0, abs(endpoints[1][2]), Float64[])
        starts_at_expansion = isapprox(start_point[1], 0.0; atol=tolerance)

        if is_outlet
            coefficient = starts_at_expansion ? R_out : 1 / R_out
            gmsh.model.mesh.setTransfiniteCurve(curve_tag, N_out + 1, "Progression", coefficient)
            outlet_curves += 1
        else
            coefficient = starts_at_expansion ? R_in : 1 / R_in
            gmsh.model.mesh.setTransfiniteCurve(curve_tag, N_in + 1, "Progression", coefficient)
            inlet_curves += 1
        end
    end

    inlet_curves > 0 && outlet_curves > 0 ||
        error("Could not find the inlet and outlet curves for transfinite meshing")
end

function expansion_gmesh_generator(params; output_file="expansion.msh")
    
    @unpack Ha, r, β, L_in, L_out, N_Ha, N_side, N_in, N_out, R_in, R_out = params

    Ha > 1 || throw(ArgumentError("Ha must be greater than 1"))
    r > 1 || throw(ArgumentError("The expansion ratio r must be greater than 1"))
    L_in > 0 && L_out > 0 && β > 0 ||
        throw(ArgumentError("L_in, L_out, and β must be positive"))
    all(n -> n > 0, (N_Ha, N_side, N_in, N_out)) ||
        throw(ArgumentError("All mesh cell counts must be positive"))
    all(isfinite, (R_in, R_out)) && R_in >= 1.0 && R_out >= 1.0 ||
        throw(ArgumentError("R_in and R_out must be finite and positive"))

    mesh_path = joinpath(projectdir("src","models","meshers","gmsh_files"),output_file)
    

    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.model.add("expansion")

        # Source edges at the bottom of the outlet and inlet channels.
        gmsh.model.geo.addPoint(0.0, -1.0, -β, 1.0, 1)
        gmsh.model.geo.addPoint(L_out, -1.0, -β, 1.0, 2)
        gmsh.model.geo.addPoint(-L_in, -1 / r, -β, 1.0, 3)
        gmsh.model.geo.addPoint(0.0, -1 / r, -β, 1.0, 4)
        outlet_line = gmsh.model.geo.addLine(1, 2, 1)
        inlet_line = gmsh.model.geo.addLine(3, 4, 2)

        gmsh.model.geo.synchronize()

        
        side_layers = smolentsev_layers(Ha, N_side, :side)
        field_layers = smolentsev_layers(Ha, N_Ha, :field)
        side_counts = ones(Int, N_side)
        field_counts = ones(Int, N_Ha)

        # Extrude both source edges across the channel depth.
        side = gmsh.model.geo.extrude(
            [(1, outlet_line), (1, inlet_line)],
            0.0, 0.0, 2β, side_counts, side_layers, true,
        )
        gmsh.model.geo.synchronize()

        # The returned entities are ordered as in Gmsh's .geo Extrude list:
        # top entity, volume (for surfaces), then entities on each boundary.
        right = gmsh.model.geo.extrude(
            [(2, side[2][2])],
            0.0, (r - 1) / r, 0.0, field_counts, field_layers, true,
        )
        gmsh.model.geo.synchronize()

        middle = gmsh.model.geo.extrude(
            [(2, right[1][2]), (2, side[6][2])],
            0.0, 2 / r, 0.0, field_counts, field_layers, true,
        )
        gmsh.model.geo.synchronize()

        left = gmsh.model.geo.extrude(
            [(2, middle[1][2])],
            0.0, (r - 1) / r, 0.0, field_counts, field_layers, true,
        )
        gmsh.model.geo.synchronize()

        set_flowwise_transfinite_curves!(L_in, L_out, N_in, N_out, R_in, R_out)

        wall_surfaces = [
            side[2][2], side[6][2],
            right[3][2], right[5][2], right[6][2],
            middle[3][2], middle[5][2],
            middle[7][2], middle[9][2], middle[11][2],
            left[1][2], left[3][2], left[5][2], left[6][2],
        ]
        outlet_surfaces = [right[4][2], middle[4][2], left[4][2]]
        inlet_surfaces = [middle[12][2]]
        volumes = [right[2][2], middle[2][2], middle[8][2], left[2][2]]

        wall_points = [tag for (_, tag) in gmsh.model.getEntities(0)]
        wall_lines = [tag for (_, tag) in gmsh.model.getEntities(1)]

        add_physical_group(0, wall_points, "wall")
        add_physical_group(1, wall_lines, "wall")
        add_physical_group(2, wall_surfaces, "wall")
        add_physical_group(2, outlet_surfaces, "outlet")
        add_physical_group(2, inlet_surfaces, "inlet")
        add_physical_group(3, volumes, "fluid")

        gmsh.model.mesh.generate(3)
        gmsh.write(mesh_path)
    finally
        gmsh.finalize()
    end
    return mesh_path
end
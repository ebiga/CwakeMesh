"""
    write_paraview_vtk(path, m)

Write the mesh `m` to VTK unstructured grid format (ASCII, .vtk file) for ParaView visualization.
Includes cell data showing boundary region classification.
"""
function write_paraview_vtk(path::AbstractString, m::CMesh)
    open(path, "w") do io
        ni, nj = m.ni, m.nj
        n_nodes = (ni + 1) * (nj + 1)
        n_cells = ni * nj

        # VTK header
        println(io, "# vtk DataFile Version 2.0")
        println(io, "FPmesh C-mesh around airfoil")
        println(io, "ASCII")
        println(io, "DATASET UNSTRUCTURED_GRID")

        # POINTS section
        println(io, "POINTS $n_nodes float")
        for j in 1:nj+1, i in 1:ni+1
            println(io, m.x[i, j], " ", m.y[i, j], " 0.0")
        end

        # CELLS section
        # Each quad cell: 4 node indices
        n_entries = 5 * n_cells  # 1 (count) + 4 (node indices) per cell
        println(io, "CELLS $n_cells $n_entries")
        for j in 1:nj, i in 1:ni
            n1 = node_index(i, j, ni) - 1  # VTK uses 0-indexing
            n2 = node_index(i + 1, j, ni) - 1
            n3 = node_index(i + 1, j + 1, ni) - 1
            n4 = node_index(i, j + 1, ni) - 1
            println(io, "4 $n1 $n2 $n3 $n4")
        end

        # CELL_TYPES section
        # 9 = VTK_QUAD
        println(io, "CELL_TYPES $n_cells")
        for _ in 1:n_cells
            println(io, 9)
        end

        # CELL_DATA section: assign regions
        println(io, "CELL_DATA $n_cells")
        println(io, "SCALARS region int 1")
        println(io, "LOOKUP_TABLE default")
        for j in 1:nj, i in 1:ni
            region = cell_region(i, j, ni, nj, m.nw, m.nb)
            println(io, region)
        end
    end
    return path
end

"Assign region code for display/filtering in ParaView."
function cell_region(i::Int, j::Int, ni::Int, nj::Int, nw::Int, nb::Int)
    # Region 0: interior (most of the mesh)
    # Region 1: near-wall cells (j=1 for the airfoil)
    # Region 2: near-wake cells (j=1 for wake)
    # Region 3: outer/far-field cells (j=nj)

    if j == 1
        if i > nw && i <= nw + nb
            return 1  # wall
        else
            return 2  # wake
        end
    elseif j == nj
        return 3  # far-field
    else
        return 0  # interior
    end
end

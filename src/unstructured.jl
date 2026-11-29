"""
    write_unstructured_mesh(prefix, m)

Write the mesh `m` to unstructured format using three files:
- `{prefix}.2`: node coordinates (fort.2)
- `{prefix}.3`: cell connectivity (fort.3)
- `{prefix}.5`: boundary faces with types (fort.5)

Boundary types:
  1 = wall (airfoil surface)
  2 = farfield (inlet/outlet)
  9 = wake (duplicated for Kutta condition)
"""
function write_unstructured_mesh(prefix::AbstractString, m::CMesh)
    write_nodes("$(prefix).2", m)
    write_cells("$(prefix).3", m)
    write_boundaries("$(prefix).5", m)
    return prefix
end

function write_nodes(path::AbstractString, m::CMesh)
    open(path, "w") do io
        ni, nj = m.ni, m.nj
        n_nodes = (ni + 1) * (nj + 1)
        println(io, n_nodes)
        for j in 1:nj+1, i in 1:ni+1
            println(io, m.x[i, j], " ", m.y[i, j], " ", 0.0)
        end
    end
    return path
end

function write_cells(path::AbstractString, m::CMesh)
    open(path, "w") do io
        ni, nj = m.ni, m.nj
        println(io, ni * nj)
        for j in 1:nj, i in 1:ni
            n1 = node_index(i, j, ni)
            n2 = node_index(i + 1, j, ni)
            n3 = node_index(i + 1, j + 1, ni)
            n4 = node_index(i, j + 1, ni)
            println(io, 4, " ", n1, " ", n2, " ", n3, " ", n4)
        end
    end
    return path
end

function write_boundaries(path::AbstractString, m::CMesh)
    open(path, "w") do io
        nw, nb, ni, nj = m.nw, m.nb, m.ni, m.nj
        boundaries = Tuple{Int,Int,Int}[]

        # Wall: j=1 for nodes nw+1..nw+nb+1
        for i in nw+1:nw+nb
            n1 = node_index(i, 1, ni)
            n2 = node_index(i + 1, 1, ni)
            push!(boundaries, (1, n1, n2))
        end

        # Farfield: j=nj+1 (outer boundary)
        for i in 1:ni
            n1 = node_index(i, nj + 1, ni)
            n2 = node_index(i + 1, nj + 1, ni)
            push!(boundaries, (2, n1, n2))
        end

        # Wake: j=1 for nodes 1..nw and nw+nb+2..ni+1 (wake cut, duplicated)
        # Lower wake
        for i in 1:nw
            n1 = node_index(i, 1, ni)
            n2 = node_index(i + 1, 1, ni)
            push!(boundaries, (9, n1, n2))
        end
        # Upper wake
        for i in nw+nb+1:ni
            n1 = node_index(i, 1, ni)
            n2 = node_index(i + 1, 1, ni)
            push!(boundaries, (9, n1, n2))
        end

        # Outflow boundaries (vertical lines at i=1 and i=ni+1)
        for j in 1:nj
            # i=1 (downstream end, lower)
            n1 = node_index(1, j, ni)
            n2 = node_index(1, j + 1, ni)
            push!(boundaries, (2, n1, n2))
            # i=ni+1 (downstream end, upper)
            n1 = node_index(ni + 1, j, ni)
            n2 = node_index(ni + 1, j + 1, ni)
            push!(boundaries, (2, n1, n2))
        end

        println(io, length(boundaries))
        for (btype, n1, n2) in boundaries
            println(io, btype, " ", n1, " ", n2, " ", 0.0, " ", 0.0)
        end
    end
    return path
end

"Convert (i, j) structured indices to unstructured node number (1-indexed)."
function node_index(i::Int, j::Int, ni::Int)
    return (j - 1) * (ni + 1) + i
end

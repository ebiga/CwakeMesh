"""
    write_plot3d(path, m; multiblock=true)

Write the nodes of the mesh `m` to `path` as an ASCII 2-D Plot3D grid: the block count `1` (omitted with
`multiblock=false`), the node counts `ni+1 nj+1`, then all x and all y, i running fastest. The values are written in
shortest round-trip form, four per line. Returns `path`.
"""
function write_plot3d(path::AbstractString, m::CMesh; multiblock::Bool=true)
    open(path, "w") do io
        multiblock && println(io, 1)
        println(io, m.ni + 1, " ", m.nj + 1)
        for a in (m.x, m.y), k in eachindex(a)
            print(io, a[k], k % 4 == 0 || k == lastindex(a) ? '\n' : ' ')
        end
    end
    return path
end

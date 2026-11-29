const CLI_USAGE = """
usage: julia --project=<FPmesh> <FPmesh>/bin/cmesh.jl AIRFOIL OUTPUT [options]

  AIRFOIL          coordinate file (plain, Selig or Lednicer), or nacaXXXX for a NACA 4-digit section
  OUTPUT           output file (Plot3D grid, unstructured mesh prefix, or VTK filename)

The airfoil is normalized (LE at the origin, unit chord) and repaneled. Options (the `cmesh` defaults if omitted):
  --panels N       surface points of the repaneled airfoil (default 161; 0 keeps the points as read)
  --alpha DEG      wake on the dividing streamline of the potential flow at this angle of attack (`potential_wake`);
                   default: straight wake along +x
  --nwake N  --radius R  --h0 H  --growth G  --nj N  --xwake X  --smooth S  --slide Q
  --te-smooth N  --te-window N  --te-spacing N  --te-spacing-from D  --te-close C
                   `cmesh` keywords
  --single-block   Plot3D file without the block-count line
  --unstructured   write unstructured mesh format (fort.2, fort.3, fort.5) instead of Plot3D
  --paraview       write VTK format for ParaView visualization
"""

const _CLI_INT = (:nwake, :nj, :te_smooth, :te_window, :te_spacing)
const _CLI_REAL = (:radius, :h0, :growth, :xwake, :smooth, :slide, :te_spacing_from, :te_close)

function _cli_parse(T, opt, v)
    x = tryparse(T, v)
    x === nothing && throw(ArgumentError("option $opt: cannot parse \"$v\" as $T"))
    return x
end

"""
    main(args)

Command-line entry point (`bin/cmesh.jl`, see `CLI_USAGE`): C-mesh of the airfoil `args[1]` written to the Plot3D file
`args[2]`. Returns the mesh (`nothing` for `--help`); invalid arguments throw an `ArgumentError`.
"""
function main(args::AbstractVector{<:AbstractString})
    if isempty(args) || any(in(("-h", "--help")), args)
        print(CLI_USAGE)
        return nothing
    end
    pos = String[]; kw = Dict{Symbol,Any}()
    panels = 161; alpha = nothing; multiblock = true; unstructured = false; paraview = false
    k = 1
    while k <= length(args)
        a = args[k]
        if a == "--single-block"
            multiblock = false
        elseif a == "--unstructured"
            unstructured = true
        elseif a == "--paraview"
            paraview = true
        elseif startswith(a, "--")
            k < length(args) || throw(ArgumentError("option $a needs a value\n\n$CLI_USAGE"))
            key = Symbol(replace(a[3:end], "-" => "_")); v = args[k+1]; k += 1
            if key == :panels
                panels = _cli_parse(Int, a, v)
            elseif key == :alpha
                alpha = _cli_parse(Float64, a, v)
            elseif key in _CLI_INT
                kw[key] = _cli_parse(Int, a, v)
            elseif key in _CLI_REAL
                kw[key] = _cli_parse(Float64, a, v)
            else
                throw(ArgumentError("unknown option $a\n\n$CLI_USAGE"))
            end
        else
            push!(pos, a)
        end
        k += 1
    end
    length(pos) == 2 || throw(ArgumentError("expected AIRFOIL and OUTPUT\n\n$CLI_USAGE"))
    src, out = pos
    raw = occursin(r"^naca\d{4}$"i, src) ? naca4(src[5:8]) : read_airfoil(src)
    af = normalize(raw)
    panels > 0 && (af = panel(af; n=panels))
    if alpha !== nothing
        # the potential-flow wake ends on the outflow plane of the straight wake
        xout = get(kw, :xwake, 0.5 + get(kw, :radius, 20.0))
        kw[:wake] = potential_wake(af; alpha_deg=alpha, wake_length=xout - 0.5 * (af.x[1] + af.x[end]))
    end
    t = @elapsed m = cmesh(af; kw...)
    q = mesh_quality(m)
    if unstructured
        write_unstructured_mesh(out, m)
    elseif paraview
        write_paraview_vtk("$out.vtk", m)
    else
        write_plot3d(out, m; multiblock=multiblock)
    end
    wake = alpha === nothing ? "straight wake" : "potential-flow wake at alpha = $alpha deg"
    println("$(raw.name): $(length(af)) surface points, TE thickness $(round(m.te_gap; sigdigits=3)), $wake")
    println("C-mesh $(m.ni) x $(m.nj) cells ($(m.nb) wall panels, $(m.nw) wake cells per side) in $(round(t; digits=2)) s: ",
            "$(q.n_bad) non-positive cells, max skew $(round(q.max_skew_deg; digits=1)) deg, max stretch $(round(q.max_stretch; digits=2))")
    if unstructured
        println("wrote $(out).2, $(out).3, $(out).5")
    else
        println("wrote $out")
    end
    return m
end

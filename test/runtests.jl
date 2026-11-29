using Test
using FPmesh

const DATA = joinpath(@__DIR__, "..", "data")

@testset "airfoil" begin
    af = naca4("0012"; n=201)
    @test length(af) == 401
    afn = normalize(af)
    c = CurveSpline(afn.x, afn.y)
    sle, _, _ = find_le(c)
    @test isapprox(FPmesh.xval(c, sle), 0.0; atol=1e-6)
    # NACA0012 LE radius = 1.1019 t^2 = 0.01587
    kle = abs(FPmesh.curvature(c, sle))
    @test isapprox(1 / kle, 0.01587; rtol=0.03)

    pa = panel(afn; n=121)
    @test length(pa) == 121
    ds = hypot.(diff(pa.x), diff(pa.y))
    @test all(ds .> 0)
    imin = argmin(pa.x)
    @test ds[imin] < 0.3 * maximum(ds)    # LE bunching
    @test ds[1] < ds[2] && ds[end] < ds[end-1]   # TE bunching
    # geometric TE clustering: no jump in panel length at the TE (RAE 2822: its TE curvature spike is ignored)
    for p in (pa, panel(normalize(read_airfoil(joinpath(DATA, "rae2822.dat"))); n=121))
        d = hypot.(diff(p.x), diff(p.y))
        @test maximum(max(d[i+1] / d[i], d[end-i] / d[end-i+1]) for i in 1:10) < 1.4
        @test 0.15 < d[1] / (sum(d) / length(d)) < 0.25
    end

    for f in ("e387.dat", "la203.dat", "dae11.dat", "rae2822.dat")
        a = read_airfoil(joinpath(DATA, f))
        @test length(a) > 20
        @test a.x[1] > 0.9
    end
end

@testset "C-mesh" begin
    af = panel(normalize(naca4("0012")); n=81)
    m = cmesh(af; nwake=20, radius=15.0, h0=2e-3, growth=1.2)
    q = mesh_quality(m)
    @test q.n_bad == 0
    @test q.max_stretch < 2
    # wall-normal first cell height follows h0 and the growth ratio
    i = m.nw + 1 + div(m.nb, 4)
    h(j) = hypot(m.x[i, j+1] - m.x[i, j], m.y[i, j+1] - m.y[i, j])
    @test isapprox(h(1), 2e-3; rtol=0.1)
    @test isapprox(h(2) / h(1), 1.2; rtol=0.1)
    # blunt TE (NACA 0012 polynomial, 0.25 % thick): the wall is the airfoil as given and the base is open, the
    # two wake lines leave the TE corners and stay one TE thickness apart down to the outflow plane
    gap = af.y[1] - af.y[end]
    w = m.nw .+ (1:m.nb+1)
    @test m.nb == length(af) - 1 && m.x[w, 1] == reverse(af.x) && m.y[w, 1] == reverse(af.y)
    @test isapprox(m.te_gap, gap; rtol=1e-12)
    iu, il = m.nw + m.nb + 1, m.nw + 1
    opening = [m.y[iu+k, 1] - m.y[il-k, 1] for k in 0:m.nw]
    @test all(o -> isapprox(o, gap; rtol=1e-9), opening) && all(g -> isapprox(g, gap; rtol=1e-9), m.wgap)
    @test m.x[1:m.nw+1, 1] ≈ reverse(m.x[m.nw+m.nb+1:end, 1])
    # grid lines at the TE fan out instead of converging: the first wake cell keeps its width
    cw(mm, j) = hypot(mm.x[iu+1, j] - mm.x[iu, j], mm.y[iu+1, j] - mm.y[iu, j])
    @test minimum(cw(m, j) / cw(m, 1) for j in 1:div(m.nj, 2)) > 0.15

    # sharp TE: a single TE node and coincident wake lines
    ar = panel(normalize(read_airfoil(joinpath(DATA, "rae2822.dat"))); n=81)
    mr = cmesh(ar; nwake=20, radius=15.0, h0=2e-3, growth=1.2)
    @test mesh_quality(mr).n_bad == 0 && mr.te_gap == 0
    @test (mr.x[mr.nw+1, 1], mr.y[mr.nw+1, 1]) == (mr.x[mr.nw+mr.nb+1, 1], mr.y[mr.nw+mr.nb+1, 1])
    @test mr.x[1:mr.nw+1, 1] == reverse(mr.x[mr.nw+mr.nb+1:end, 1]) && mr.y[1:mr.nw+1, 1] == reverse(mr.y[mr.nw+mr.nb+1:end, 1])

    # the streamwise cell size is continuous through the TE and across the grid lines leaving it (te_spacing)
    function te_cell_ratio(mm)
        r = 1.0
        for apex in (mm.nw + 1, mm.nw + mm.nb + 1), j in 1:mm.nj+1, i in max(apex - 20, 1):min(apex + 20, mm.ni - 1)
            a = hypot(mm.x[i+1, j] - mm.x[i, j], mm.y[i+1, j] - mm.y[i, j])
            b = hypot(mm.x[i+2, j] - mm.x[i+1, j], mm.y[i+2, j] - mm.y[i+1, j])
            r = max(r, a / b, b / a)
        end
        return r
    end
    @test te_cell_ratio(mr) < 1.6
    sx = [0.0; cumsum(1.2 .^ (0:9))]; sy = zeros(11)
    FPmesh.smooth_spacing!(sx, sy, 1, 11, 10)
    @test sx ≈ [0.0; cumsum(1.2 .^ (0:9))] && sy == zeros(11)   # a geometric spacing is unchanged

    # cambered sections from the data folder: E387 (sharp TE) and OAT15A (blunt TE)
    for (f, n) in (("e387.dat", 101), ("oat15a.dat", 121))
        a = panel(normalize(read_airfoil(joinpath(DATA, f))); n=n)
        mc = cmesh(a; nwake=20, radius=15.0, h0=2e-3, growth=1.2)
        @test mesh_quality(mc).n_bad == 0 && te_cell_ratio(mc) < 1.6
    end
end

@testset "potential wake" begin
    af = panel(normalize(naca4("0012")); n=61)
    dirn(w, k) = rad2deg(atan(w[2][k+1] - w[2][k], w[1][k+1] - w[1][k]))
    # symmetric section at zero incidence: straight along the chord line
    @test maximum(abs, potential_wake(af; alpha_deg=0.0, wake_length=12.0)[2]) < 1e-10
    # at incidence it leaves the TE along the bisector (here the chord line) and turns into the free stream
    w = potential_wake(af; alpha_deg=4.0, wake_length=12.0)
    @test FPmesh.arclength(w...)[end] ≈ 12.0
    @test abs(dirn(w, 1)) < 1e-6 && 3.5 < dirn(w, length(w[1]) - 1) < 4.0
    m = cmesh(af; nwake=16, radius=12.0, h0=3e-3, growth=1.25, wake=w)
    wc = wake_centerline(m)
    @test mesh_quality(m).n_bad == 0
    @test (wc.x[end], wc.y[end]) == (w[1][end], w[2][end])       # the polyline sets the outflow end
    @test all(g -> isapprox(g, m.te_gap; rtol=1e-9), m.wgap)    # blunt TE: the wake lines stay parallel

    # blunt cambered section: the wake leaves the TE well below the chord line
    ao = panel(normalize(read_airfoil(joinpath(DATA, "oat15a.dat"))); n=101)
    wo = potential_wake(ao; alpha_deg=2.0, wake_length=14.0)
    mo = cmesh(ao; nwake=20, radius=15.0, h0=2e-3, growth=1.2, wake=wo)
    @test dirn(wo, 1) < -5 && mesh_quality(mo).n_bad == 0 && mo.te_gap > 0
end

@testset "Plot3D and command line" begin
    mktempdir() do dir
        af = panel(normalize(naca4("0012")); n=41)
        kw = (nwake=8, radius=8.0, h0=4e-3, growth=1.3)
        m = cmesh(af; kw...)
        n = (m.ni + 1) * (m.nj + 1)
        tok = split(read(write_plot3d(joinpath(dir, "m.x"), m), String))
        @test parse.(Int, tok[1:3]) == [1, m.ni + 1, m.nj + 1]
        @test parse.(Float64, tok[4:end]) == [vec(m.x); vec(m.y)]     # i fastest, exact round trip
        @test split(read(write_plot3d(joinpath(dir, "s.x"), m; multiblock=false), String)) == tok[2:end]

        out = joinpath(dir, "cli.x")
        args = ["NACA0012", out, "--panels", "41", "--nwake", "8", "--radius", "8", "--h0", "4e-3", "--growth", "1.3"]
        mc = redirect_stdout(() -> FPmesh.main([args; "--alpha"; "3"]), devnull)
        # the potential-flow wake ends on the outflow plane of the straight wake
        wake = potential_wake(af; alpha_deg=3.0, wake_length=0.5 + 8.0 - 0.5 * (af.x[1] + af.x[end]))
        @test mc.x == cmesh(af; kw..., wake=wake).x && mc.y == cmesh(af; kw..., wake=wake).y
        @test parse.(Float64, split(read(out, String))[4:end]) == [vec(mc.x); vec(mc.y)]
        ms = redirect_stdout(() -> FPmesh.main([args; "--single-block"]), devnull)
        @test ms.x == m.x && split(read(out, String)) == tok[2:end]
        @test_throws ArgumentError FPmesh.main([args; "--bogus"; "1"])
        @test_throws ArgumentError FPmesh.main([args; "--nwake"; "eight"])
        @test_throws ArgumentError FPmesh.main(["naca0012"])
    end
end

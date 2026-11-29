"""
Airfoil import and surface paneling (concept from XFoil AREAD / NACA4 / PANGEN).

Airfoil coordinates are stored in XFoil (Selig) order: upper-surface trailing edge,
around the leading edge, to the lower-surface trailing edge.
"""
struct Airfoil
    name::String
    x::Vector{Float64}
    y::Vector{Float64}
    Airfoil(name, x, y) = new(String(name), collect(float.(x)), collect(float.(y)))
end

Base.length(a::Airfoil) = length(a.x)

# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------

function _parse_numbers(line::AbstractString)
    toks = split(replace(strip(line), "," => " "))
    vals = Float64[]
    for t in toks
        v = tryparse(Float64, t)
        v === nothing && return nothing
        push!(vals, v)
    end
    return vals
end

"""
    read_airfoil(path)

Read a plain, labeled (Selig) or Lednicer coordinate file. Lednicer files, whose
second line holds the two point counts and whose surfaces both run LE -> TE, are
converted to Selig ordering.
"""
function read_airfoil(path::AbstractString)
    lines = [strip(l) for l in readlines(path)]
    filter!(l -> !isempty(l) && !(l[1] in ('#', '!')), lines)
    isempty(lines) && error("empty airfoil file: $path")

    first_nums = _parse_numbers(lines[1])
    name = ""
    start = 1
    if first_nums === nothing || length(first_nums) < 2
        name = lines[1]
        start = 2
    else
        name = splitext(basename(path))[1]
    end

    lednicer = false
    counts = (0, 0)
    if start == 2 && length(lines) >= 2
        nums = _parse_numbers(lines[2])
        if nums !== nothing && length(nums) >= 2 && nums[1] > 1.5 && nums[2] > 1.5
            lednicer = true
            counts = (round(Int, nums[1]), round(Int, nums[2]))
            start = 3
        end
    end

    pts = Tuple{Float64,Float64}[]
    for l in lines[start:end]
        nums = _parse_numbers(l)
        nums === nothing && continue
        length(nums) < 2 && continue
        push!(pts, (nums[1], nums[2]))
    end

    if lednicer
        nu, nl = counts
        length(pts) >= nu + nl || error("Lednicer file $path has fewer points than declared")
        upper = pts[1:nu]
        lower = pts[nu+1:nu+nl]
        pts = vcat(reverse(upper), lower[2:end])   # lower[1] duplicates the LE point
    end
    length(pts) >= 5 || error("too few airfoil points in $path")
    return Airfoil(name, first.(pts), last.(pts))
end

"""
    naca4(code; n=161)

NACA 4-digit section with XFoil's TE bunching, `n` points per surface (open TE as defined
by the standard thickness polynomial).
"""
function naca4(code::AbstractString; n::Int=161)
    length(code) == 4 || error("NACA 4-digit code expected")
    m = parse(Int, code[1:1]) / 100
    p = parse(Int, code[2:2]) / 10
    t = parse(Int, code[3:4]) / 100
    an = 1.5
    anp = an + 1
    xx = zeros(n); yt = zeros(n); yc = zeros(n)
    for i in 1:n
        frac = (i - 1) / (n - 1)
        xx[i] = i == n ? 1.0 : 1.0 - anp * frac * (1 - frac)^an - (1 - frac)^anp
        yt[i] = (0.2969 * sqrt(xx[i]) - 0.1260 * xx[i] - 0.3516 * xx[i]^2 +
                 0.2843 * xx[i]^3 - 0.1015 * xx[i]^4) * t / 0.2
        if p == 0
            yc[i] = 0.0
        elseif xx[i] < p
            yc[i] = m / p^2 * (2p * xx[i] - xx[i]^2)
        else
            yc[i] = m / (1 - p)^2 * ((1 - 2p) + 2p * xx[i] - xx[i]^2)
        end
    end
    xb = vcat(reverse(xx), xx[2:end])
    yb = vcat(reverse(yc .+ yt), (yc .- yt)[2:end])
    return Airfoil("NACA " * code, xb, yb)
end

# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------

"""
    find_le(c::CurveSpline)

Arc length of the leading edge: the surface point farthest from the trailing edge
(XFoil LEFIND), refined by Newton iteration. Returns the TE-midpoint too.
"""
function find_le(c::CurveSpline)
    n = length(c.s)
    xte = 0.5 * (c.x[1] + c.x[n]); yte = 0.5 * (c.y[1] + c.y[n])
    # sharp LE: doubled point nearest the min-x point
    imin = argmin(c.x)
    for i in max(1, imin - 2):min(n - 1, imin + 1)
        c.s[i] == c.s[i+1] && return c.s[i], xte, yte
    end
    g(s) = (xval(c, s) - xte) * deval(s, c.s, c.x, c.xs) + (yval(c, s) - yte) * deval(s, c.s, c.y, c.ys)
    lo = c.s[max(imin - 1, 1)]; hi = c.s[min(imin + 1, n)]
    glo = g(lo); ghi = g(hi)
    if glo * ghi > 0
        return c.s[imin], xte, yte
    end
    for _ in 1:60
        mid = 0.5 * (lo + hi)
        gm = g(mid)
        if glo * gm <= 0
            hi = mid; ghi = gm
        else
            lo = mid; glo = gm
        end
        hi - lo < 1e-14 && break
    end
    return 0.5 * (lo + hi), xte, yte
end

"""
    normalize(af)

Translate/scale so the LE is at the origin and the chord length is 1 (no rotation, so the
angle of attack stays relative to the file's x axis).
"""
function normalize(af::Airfoil)
    c = CurveSpline(af.x, af.y)
    sle, xte, yte = find_le(c)
    xle = xval(c, sle); yle = yval(c, sle)
    chord = hypot(xte - xle, yte - yle)
    return Airfoil(af.name, (af.x .- xle) ./ chord, (af.y .- yle) ./ chord)
end

# ---------------------------------------------------------------------------
# Paneling (curvature-attracted node distribution, after XFoil PANGEN)
# ---------------------------------------------------------------------------

"""
    panel(af; n=161, cvpar=1.0, dste=0.17, te_ratio=1.28)

Redistribute the airfoil onto `n` surface nodes. As in XFoil, node density follows
`1 + 6*cvpar*k(s)` where `k` is the smoothed curvature normalised by its maximum. The curvature within one mean panel
length of each TE is ignored (it is not resolved by the panels; e.g. the last tabulated points of the RAE 2822 make a
curvature spike there larger than at the LE). The TE clustering is geometric: the TE panel is `dste` times the mean
panel length and the panels grow away from the TE by at most `te_ratio` until they meet the curvature distribution
(the density is the larger of the two), so there is no jump in panel length at the TE.
"""
function panel(af::Airfoil; n::Int=161, cvpar::Real=1.0, dste::Real=0.17, te_ratio::Real=1.28)
    c = CurveSpline(af.x, af.y)
    nb = length(c.s)
    sbref = 0.5 * (c.s[end] - c.s[1])
    sle, _, _ = find_le(c)
    sharp_le = any(i -> c.s[i] == c.s[i+1], 1:nb-1)

    cvle = abs(curvature(c, sle)) * sbref
    nk = 3
    cvavg = sum(abs(curvature(c, sle + k / nk * sbref / max(cvle, 20.0))) * sbref for k in -nk:nk) / (2nk + 1)
    sharp_le && (cvavg = 10.0)

    # curvature sampled finely (segment-aware: nudge off doubled points)
    m = 40 * n
    sf = collect(range(c.s[1], c.s[end]; length=m))
    kap = zeros(m)
    for i in 1:m
        s = sf[i]
        sh = 1e-9 * sbref
        sevl = s
        for j in 1:nb-1
            if c.s[j] == c.s[j+1] && abs(s - c.s[j]) < 2sh
                sevl = s + (s >= c.s[j] ? sh : -sh) * 2
            end
        end
        kap[i] = abs(curvature(c, clamp(sevl, c.s[1], c.s[end]))) * sbref
    end
    # ignore the curvature within one mean panel length of each TE (held at its value there)
    dmean = 2sbref / (n - 1)
    dte = [min(s - sf[1], sf[end] - s) for s in sf]
    i1 = findfirst(>=(dmean), sf .- sf[1]); i2 = findlast(>=(dmean), sf[end] .- sf)
    kap[1:i1-1] .= kap[i1]; kap[i2+1:end] .= kap[i2]

    # smooth: (1 - L^2 d2/ds2) k = kap, ends fixed
    smool = max(1.0 / max(cvavg, 20.0), 0.25 / (n / 2))
    L2 = (smool * sbref)^2
    h = sf[2] - sf[1]
    a = fill(1.0 + 2L2 / h^2, m); lo = fill(-L2 / h^2, m); up = fill(-L2 / h^2, m)
    a[1] = a[m] = 1.0; up[1] = 0.0; lo[m] = 0.0
    rhs = copy(kap)
    for i in 2:m
        w = lo[i] / a[i-1]
        a[i] -= w * up[i-1]
        rhs[i] -= w * rhs[i-1]
    end
    ksm = similar(rhs)
    ksm[m] = rhs[m] / a[m]
    for i in m-1:-1:1
        ksm[i] = (rhs[i] - up[i] * ksm[i+1]) / a[i]
    end
    ksm ./= maximum(ksm)

    # density: the larger of the scaled curvature density and the geometric TE clustering 1/(hte + (te_ratio-1)*d),
    # the scale chosen (bisection) so that the density integrates to n-1 panels
    dcurv = 1.0 .+ 6.0 * cvpar .* ksm
    dtec = 1.0 ./ (dste * dmean .+ (te_ratio - 1.0) .* dte)
    integ(d) = sum(0.5 * (d[i] + d[i-1]) * (sf[i] - sf[i-1]) for i in 2:m)
    integ(dtec) < n - 1 || error("panel: TE clustering (dste=$dste, te_ratio=$te_ratio) needs more than $n nodes")
    lo, hi = 0.0, (n - 1) / integ(dcurv)
    for _ in 1:100
        k = 0.5 * (lo + hi)
        integ(max.(k .* dcurv, dtec)) < n - 1 ? (lo = k) : (hi = k)
    end
    dens = max.(0.5 * (lo + hi) .* dcurv, dtec)
    cum = zeros(m)
    for i in 2:m
        cum[i] = cum[i-1] + 0.5 * (dens[i] + dens[i-1]) * (sf[i] - sf[i-1])
    end
    cum ./= cum[end]
    tpar = collect(range(0.0, 1.0; length=n))

    snew = zeros(n)
    for i in 1:n
        k = clamp(searchsortedlast(cum, tpar[i]), 1, m - 1)
        f = (tpar[i] - cum[k]) / (cum[k+1] - cum[k])
        snew[i] = sf[k] + f * (sf[k+1] - sf[k])
    end
    snew[1] = c.s[1]; snew[n] = c.s[end]
    xn = [xval(c, s) for s in snew]
    yn = [yval(c, s) for s in snew]
    return Airfoil(af.name, xn, yn)
end

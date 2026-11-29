"""
C-mesh around a single-element airfoil.

Node index i runs from the lower-surface wake outflow end, along the lower wake, around the
airfoil (lower TE -> LE -> upper TE) and out along the upper wake. j runs from the body/wake
cut (j = 1) to the outer boundary (j = nj+1). The wake follows a centerline from the TE mid-point (straight
along +x, or a given polyline such as the dividing streamline of `potential_wake`). Behind a
sharp TE the lower and upper wake lines coincide with it; behind a blunt TE they leave the two TE corners and stay
one TE thickness apart, parallel to the centerline, down to the outflow plane (the open base: the dead-air region
keeps the base thickness). Across the cut, lower wake cell i (i = 1..nw) faces upper wake cell ni+1-i, and node i at
j = 1 faces node ni+2-i (the same point behind a sharp TE).
(i, j) is right handed (xi ~ clockwise around the body, eta ~ outward).
"""
struct CMesh
    x::Matrix{Float64}      # (ni+1, nj+1) node coordinates
    y::Matrix{Float64}
    ni::Int                 # cells in i
    nj::Int                 # cells in j
    nw::Int                 # wake cells per side
    nb::Int                 # wall panels (lower TE corner -> LE -> upper TE corner)
    te_gap::Float64         # TE (base) thickness normal to the wake (0 for a sharp TE)
    wgap::Vector{Float64}   # distance between the two wake lines normal to the centerline, wake nodes k = 0..nw
end

ite_lower(m::CMesh) = m.nw + 1              # node index of the lower TE
ite_upper(m::CMesh) = m.nw + m.nb + 1       # node index of the upper TE

"""
    wake_growth(ds0, n, L)

Geometric ratio r such that ds0*(1 + r + ... + r^(n-1)) = L.
"""
function wake_growth(ds0::Real, n::Int, L::Real)
    f(r) = r == 1 ? ds0 * n - L : ds0 * (r^n - 1) / (r - 1) - L
    f(1.0) >= 0 && return 1.0
    lo, hi = 1.0, 1.5
    while f(hi) < 0
        hi += 0.5
        hi > 20 && error("cannot fit wake: reduce nwake or wake length")
    end
    for _ in 1:200
        mid = 0.5 * (lo + hi)
        f(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    return 0.5 * (lo + hi)
end

"Implicit smoothing of a front polyline in arclength, (1 - lam^2 d2/ds2) X = Xp, ends fixed."
function smooth_front!(x::Vector{Float64}, y::Vector{Float64}, lam::Float64)
    n = length(x)
    lam <= 0 && return
    s = arclength(x, y)
    a = ones(n); lo = zeros(n); up = zeros(n)
    rx = copy(x); ry = copy(y)
    l2 = lam^2
    for i in 2:n-1
        dm = s[i] - s[i-1]; dp = s[i+1] - s[i]
        c = 2.0 * l2 / (dm + dp)
        lo[i] = -c / dm; up[i] = -c / dp
        a[i] = 1.0 + c / dm + c / dp
    end
    for i in 2:n
        w = lo[i] / a[i-1]
        a[i] -= w * up[i-1]
        rx[i] -= w * rx[i-1]; ry[i] -= w * ry[i-1]
    end
    x[n] = rx[n] / a[n]; y[n] = ry[n] / a[n]
    for i in n-1:-1:1
        x[i] = (rx[i] - up[i] * x[i+1]) / a[i]
        y[i] = (ry[i] - up[i] * y[i+1]) / a[i]
    end
end

"Move the nodes of a polyline to the given arclength fractions (piecewise-linear interpolation)."
function redistribute!(x::Vector{Float64}, y::Vector{Float64}, frac::Vector{Float64})
    s = arclength(x, y)
    L = s[end]
    xo = copy(x); yo = copy(y)
    for i in 2:length(x)-1
        t = frac[i] * L
        k = clamp(searchsortedlast(s, t), 1, length(s) - 1)
        f = (t - s[k]) / (s[k+1] - s[k])
        x[i] = xo[k] + f * (xo[k+1] - xo[k])
        y[i] = yo[k] + f * (yo[k+1] - yo[k])
    end
end

"""
    smooth_spacing!(x, y, a, b, npass)

Smooth the node spacing along the polyline: nodes `a+1 .. b-1` move along it (`npass` Jacobi passes, relaxation 1/2)
so that the ratio of their two adjacent spacings becomes the geometric mean of the ratios at the two neighbouring
nodes. A geometric spacing is unchanged and nodes outside `a+1 .. b-1` do not move; a local dip in the spacing (lines
converging) is filled from its neighbours.
"""
function smooth_spacing!(x::Vector{Float64}, y::Vector{Float64}, a::Int, b::Int, npass::Int)
    n = length(x)
    a = max(a, 2); b = min(b, n - 1)
    (npass < 1 || b - a < 2) && return
    lo, hi = a - 1, b + 1
    s = arclength(view(x, lo:hi), view(y, lo:hi))
    sn = copy(s)
    for _ in 1:npass
        so = copy(sn)
        d(m) = so[m+1] - so[m]                                 # spacing between local nodes m and m+1
        for i in a+1:b-1
            k = i - lo + 1                                     # local index of node i
            rho = sqrt(d(k - 2) / d(k - 1) * d(k) / d(k + 1))  # target d(k-1)/d(k)
            snew = so[k-1] + (so[k+1] - so[k-1]) * rho / (1 + rho)
            sn[k] = 0.5 * (so[k] + snew)
        end
    end
    xo = x[lo:hi]; yo = y[lo:hi]
    for i in a+1:b-1
        t = sn[i-lo+1]
        k = clamp(searchsortedlast(s, t), 1, length(s) - 1)
        f = (t - s[k]) / (s[k+1] - s[k])
        x[i] = xo[k] + f * (xo[k+1] - xo[k])
        y[i] = yo[k] + f * (yo[k+1] - yo[k])
    end
end

"""
    cmesh(af; nwake=50, radius=20.0, xwake=nothing, h0=1e-3, growth=1.15, nj=nothing,
          smooth=0.1, slide=1.2, te_smooth=12, te_window=10, te_spacing=10, te_spacing_from=0.01,
          wake=nothing, te_close=2.5)

Build a C-mesh around the paneled airfoil `af` given in Selig order by hyperbolic
(normal) marching away from the body/wake line. The wall is the airfoil as given.

The wake centerline starts at the TE mid-point: straight along +x to the outflow plane, or the polyline
`wake = (x, y)` (its first point is moved to the TE mid-point, its length sets the outflow end; `potential_wake` gives
the dividing streamline of the potential flow at an angle of attack). The wake nodes are spaced along it geometrically
from the TE panel size.
Behind a blunt TE the base is open and keeps its thickness: the two wake lines leave the TE corners and run parallel to
the centerline at the TE thickness `h` normal to it (the component of the TE gap normal to the wake), down to the
outflow plane. If the base is not normal to the wake, the stagger of the two corners along the wake is taken out
smoothly over `te_close * h`. The dead-air region behind the base is thus a wake strip of constant thickness.
`wgap` (= `h`) is the distance of the two wake lines. A sharp TE has coincident wake lines.

* `te_smooth`, `te_window` passes and half-width (nodes) of the smoothing of the marching normals
            around the two TE nodes (fans the grid lines out so they do not converge there).
* `te_spacing` passes of the smoothing of the log node spacing along each marched front over the same `te_window`
            around the two TE lines (`smooth_spacing!`): the lines leaving the wall near the TE and the first wake
            lines still converge above and below the TE, which this keeps from pinching the streamwise cell size.
* `te_spacing_from` distance from the wall (chords) of the first front so smoothed: the cells next to the wall keep
            the wall spacing (smoothing them changed the viscous lift loss of the FPfoil solver on coarse meshes by
            about 1 %).
* `h0`      first-cell height normal to the wall (chords).
* `growth`  geometric growth ratio of the cell height away from the wall.
* `radius`  approximate far-field distance (chords). The number of layers follows from `h0`,
            `growth` and `radius` unless `nj` is given.
* `xwake`   x of the downstream outflow plane for the straight wake (default: mid-chord + `radius`).
* `nwake`   wake cells on each side; the first wake cell matches the TE panel size and the
            spacing grows geometrically to the outflow end.
* `smooth`  front smoothing length as a fraction of the marched distance (suppresses kinks
            and cell folding where normals converge).
* `slide`   exponent `q` of the weight `eta^q` with which nodes slide along each new front
            toward a uniform-in-index distribution, so near-field clustering (TE, LE) relaxes
            smoothly toward the far field.
"""
function cmesh(af::Airfoil; nwake::Int=50, radius::Real=20.0, xwake=nothing, h0::Real=1e-3,
               growth::Real=1.15, nj=nothing, smooth::Real=0.1, slide::Real=1.2, te_smooth::Int=12,
               te_window::Int=10, te_spacing::Int=10, te_spacing_from::Real=0.01, wake=nothing, te_close::Real=2.5)
    xs = reverse(af.x); ys = reverse(af.y)      # lower TE -> LE -> upper TE
    gx = xs[end] - xs[1]; gy = ys[end] - ys[1]  # TE gap vector, lower to upper corner
    xte = 0.5 * (xs[1] + xs[end]); yte = 0.5 * (ys[1] + ys[end])
    blunt = hypot(gx, gy) > 1e-9
    if blunt
        gy > 0 || error("blunt trailing edge: the upper surface must end above the lower one")
    else
        xs[1] = xs[end] = xte; ys[1] = ys[end] = yte
    end
    nb = length(xs) - 1

    # --- wake centerline and its nodes, geometric spacing along the arclength from the TE panel size
    if wake === nothing
        xout = xwake === nothing ? 0.5 + radius : float(xwake)
        cxp = [xte, xout]; cyp = [yte, yte]
    else
        cxp = collect(float.(wake[1])); cyp = collect(float.(wake[2]))
        cxp[1] = xte; cyp[1] = yte
    end
    sp = arclength(cxp, cyp)
    sp[end] > 1 || error("outflow end too close to the trailing edge")
    ds0 = hypot(xs[2] - xs[1], ys[2] - ys[1])
    r = wake_growth(ds0, nwake, sp[end])
    wk = r == 1.0 ? [ds0 * k for k in 0:nwake] : [ds0 * (r^k - 1) / (r - 1) for k in 0:nwake]
    wk[end] = sp[end]
    cx = [_polyline_at(cxp, cyp, sp, s)[1] for s in wk]; cy = [_polyline_at(cxp, cyp, sp, s)[2] for s in wk]

    # --- wake lines: coincident with the centerline, or one TE thickness apart from the TE corners (open base)
    ux = copy(cx); uy = copy(cy); lx = copy(cx); ly = copy(cy)
    if blunt
        nx = zeros(nwake + 1); ny = zeros(nwake + 1)           # centerline normals (as `wake_centerline`)
        for k in 0:nwake
            km = max(k, 1); kp = min(k + 2, nwake + 1)
            tx, ty = _unit(cx[kp] - cx[km], cy[kp] - cy[km])
            nx[k+1] = -ty; ny[k+1] = tx
        end
        h = gx * nx[1] + gy * ny[1]                            # TE thickness normal to the wake
        a = gx * ny[1] - gy * nx[1]                            # stagger of the corners along the wake
        h > 0 || error("blunt trailing edge: the base must face downstream along the wake")
        lc = te_close * h
        lc < sp[end] || error("TE stagger blend longer than the wake")
        for k in 0:nwake
            t = min(wk[k+1] / lc, 1.0); f = 1 - t^2 * (3 - 2t)
            ux[k+1] = cx[k+1] + 0.5 * (h * nx[k+1] + f * a * ny[1]); uy[k+1] = cy[k+1] + 0.5 * (h * ny[k+1] - f * a * nx[1])
            lx[k+1] = cx[k+1] - 0.5 * (h * nx[k+1] + f * a * ny[1]); ly[k+1] = cy[k+1] - 0.5 * (h * ny[k+1] - f * a * nx[1])
        end
    end
    wgap = zeros(nwake + 1)
    for k in 0:nwake
        km = max(k, 1); kp = min(k + 2, nwake + 1)
        tx, ty = _unit(cx[kp] - cx[km], cy[kp] - cy[km])
        wgap[k+1] = (ux[k+1] - lx[k+1]) * (-ty) + (uy[k+1] - ly[k+1]) * tx
    end
    minimum(wgap) > 0 || !blunt || error("the open-base wake lines cross")
    ni = 2 * nwake + nb
    xb = zeros(ni + 1); yb = zeros(ni + 1)
    for k in 0:nwake
        xb[nwake+1-k] = lx[k+1]; yb[nwake+1-k] = ly[k+1]
        xb[nwake+nb+1+k] = ux[k+1]; yb[nwake+nb+1+k] = uy[k+1]
    end
    xb[nwake+1:nwake+nb+1] = xs; yb[nwake+1:nwake+nb+1] = ys

    nj_est = ceil(Int, log(1 + radius * (growth - 1) / h0) / log(growth))
    nj = nj === nothing ? nj_est : nj
    h = [h0 * growth^(j - 1) for j in 1:nj]
    rr = [0.0; cumsum(h)]
    eta = rr ./ rr[end]
    target = [(i - 1) / ni for i in 1:ni+1]

    x = zeros(ni + 1, nj + 1); y = zeros(ni + 1, nj + 1)
    x[:, 1] = xb; y[:, 1] = yb
    fx = copy(xb); fy = copy(yb)
    wprev = 0.0
    for j in 1:nj
        # unit normals of the current front (eta direction, right-handed)
        nx = zeros(ni + 1); ny = zeros(ni + 1)
        for i in 1:ni+1
            ip = min(i + 1, ni + 1); im = max(i - 1, 1)
            tx = fx[ip] - fx[im]; ty = fy[ip] - fy[im]
            hh = hypot(tx, ty)
            nx[i] = -ty / hh; ny[i] = tx / hh
        end
        # the downstream end lines stay vertical
        nx[1] = 0.0; ny[1] = -1.0
        nx[ni+1] = 0.0; ny[ni+1] = 1.0
        # fan the lines out smoothly around the TE nodes, where the wall turns into the wake line
        for apex in (nwake + 1, nwake + nb + 1), _ in 1:te_smooth
            nxo = copy(nx); nyo = copy(ny)
            for i in max(apex - te_window, 2):min(apex + te_window, ni)
                a = 0.25 * nxo[i-1] + 0.5 * nxo[i] + 0.25 * nxo[i+1]
                b = 0.25 * nyo[i-1] + 0.5 * nyo[i] + 0.25 * nyo[i+1]
                hh = hypot(a, b)
                nx[i] = a / hh; ny[i] = b / hh
            end
        end
        # marched (and smoothed) front; nodes keep their positions except for a relaxation of
        # their arclength fractions toward the target distribution by the weight increment
        fx = fx .+ h[j] .* nx; fy = fy .+ h[j] .* ny
        smooth_front!(fx, fy, smooth * rr[j+1])
        wgt = eta[j+1]^slide
        dw = clamp((wgt - wprev) / (1 - wprev), 0.0, 1.0)
        wprev = wgt
        s1 = arclength(fx, fy)
        frac1 = s1 ./ s1[end]
        redistribute!(fx, fy, frac1 .+ dw .* (target .- frac1))
        if sum(view(h, 1:j)) >= te_spacing_from
            for apex in (nwake + 1, nwake + nb + 1)
                smooth_spacing!(fx, fy, max(apex - te_window, 1), min(apex + te_window, ni + 1), te_spacing)
            end
        end
        x[:, j+1] = fx; y[:, j+1] = fy
    end
    return CMesh(x, y, ni, nj, nwake, nb, wgap[1], wgap)
end

_unit(x, y) = (h = hypot(x, y); (x / h, y / h))

"Point (x, y) and unit tangent of the polyline (`px`, `py`, arclengths `ps`) at arclength `s`."
function _polyline_at(px, py, ps, s)
    k = clamp(searchsortedlast(ps, s), 1, length(ps) - 1)
    f = (s - ps[k]) / (ps[k+1] - ps[k])
    tx, ty = _unit(px[k+1] - px[k], py[k+1] - py[k])
    return px[k] + f * (px[k+1] - px[k]), py[k] + f * (py[k+1] - py[k]), tx, ty
end

"""
    wake_centerline(m)

Wake centerline of the mesh `m` at the wake nodes k = 0..nw: mid-points of the two wake lines `(x, y)`, their
arclength `s` from the TE mid-point and the unit normals `(nx, ny)` pointing to the upper side.
"""
function wake_centerline(m::CMesh)
    nw, nb = m.nw, m.nb
    x = [0.5 * (m.x[nw+nb+1+k, 1] + m.x[nw+1-k, 1]) for k in 0:nw]
    y = [0.5 * (m.y[nw+nb+1+k, 1] + m.y[nw+1-k, 1]) for k in 0:nw]
    s = arclength(x, y)
    nx = zeros(nw + 1); ny = zeros(nw + 1)
    for k in 0:nw
        km = max(k, 1); kp = min(k + 2, nw + 1)
        tx, ty = _unit(x[kp] - x[km], y[kp] - y[km])
        nx[k+1] = -ty; ny[k+1] = tx
    end
    return (x=x, y=y, s=s, nx=nx, ny=ny)
end

"Signed cell areas, (ni, nj)."
function cell_areas(m::CMesh)
    x, y = m.x, m.y
    A = zeros(m.ni, m.nj)
    for j in 1:m.nj, i in 1:m.ni
        dx1 = x[i+1, j+1] - x[i, j]; dy1 = y[i+1, j+1] - y[i, j]
        dx2 = x[i, j+1] - x[i+1, j]; dy2 = y[i, j+1] - y[i+1, j]
        A[i, j] = 0.5 * (dx1 * dy2 - dx2 * dy1)
    end
    return A
end

"""
    mesh_quality(m)

Named tuple: minimum cell area, count of non-positive cells, maximum skew angle deviation
from 90 degrees (degrees) and maximum cell stretching ratio in j.
"""
function mesh_quality(m::CMesh)
    A = cell_areas(m)
    x, y = m.x, m.y
    maxdev = 0.0
    for j in 1:m.nj, i in 1:m.ni
        ex = x[i+1, j] - x[i, j]; ey = y[i+1, j] - y[i, j]
        fx = x[i, j+1] - x[i, j]; fy = y[i, j+1] - y[i, j]
        c = (ex * fx + ey * fy) / (hypot(ex, ey) * hypot(fx, fy))
        maxdev = max(maxdev, abs(90 - acosd(clamp(c, -1, 1))))
    end
    maxstretch = 0.0
    for j in 1:m.nj-1, i in 1:m.ni
        h1 = hypot(x[i, j+1] - x[i, j], y[i, j+1] - y[i, j])
        h2 = hypot(x[i, j+2] - x[i, j+1], y[i, j+2] - y[i, j+1])
        maxstretch = max(maxstretch, h2 / h1, h1 / h2)
    end
    return (min_area=minimum(A), n_bad=count(<=(0), A), max_skew_deg=maxdev, max_stretch=maxstretch)
end

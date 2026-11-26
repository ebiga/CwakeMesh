# Wake centerline from potential flow. ISES/MSES (MSET) start from a potential-flow estimate of the streamlines:
# `potential_wake` traces the dividing streamline leaving the trailing edge in an incompressible panel solution,
# starting along the TE bisector (as the XFoil/MSET wake), for `cmesh(af; wake=...)`.

"Velocities at `(px, py)` induced by a unit-strength source and a unit counterclockwise vortex sheet on the panel
`(xa, ya)`-`(xb, yb)`; `self` for a point on the panel (outer side)."
function _panel_influence(px, py, xa, ya, xb, yb, self::Bool)
    dx = xb - xa; dy = yb - ya; L = hypot(dx, dy); c = dx / L; s = dy / L
    xp = (px - xa) * c + (py - ya) * s; yp = -(px - xa) * s + (py - ya) * c
    lnr, beta = self ? (0.0, float(pi)) :
                (0.5 * log((xp^2 + yp^2) / ((xp - L)^2 + yp^2)), atan(yp, xp - L) - atan(yp, xp))
    us, vs = lnr / 2pi, beta / 2pi            # source, panel frame
    uv, vv = -beta / 2pi, lnr / 2pi           # vortex
    return us * c - vs * s, us * s + vs * c, uv * c - vv * s, uv * s + vv * c
end

"""
    potential_wake(af; alpha_deg=0, wake_length=20, growth=1.1)

Wake centerline for `cmesh(af; wake=...)` from the incompressible potential flow about `af` at `alpha_deg`, as MSET
initializes the MSES streamline grid: a Hess-Smith panel solution (constant source on each panel, one vortex
strength on the whole surface, Kutta condition of equal tangential speeds on the two trailing-edge panels; a blunt
base is closed by a source panel), and the dividing streamline leaving the TE mid-point, first along the bisector of
the two surface tangents, then along the flow, over the arclength `wake_length` with steps growing by `growth` from
the TE panel size. Returns `(x, y)`.
"""
function potential_wake(af::Airfoil; alpha_deg::Real=0.0, wake_length::Real=20.0, growth::Real=1.1)
    xs = reverse(af.x); ys = reverse(af.y)      # lower TE -> LE -> upper TE (clockwise)
    blunt = hypot(xs[end] - xs[1], ys[end] - ys[1]) > 1e-9
    px = copy(xs); py = copy(ys)
    if blunt
        push!(px, xs[1]); push!(py, ys[1])      # base panel, upper corner -> lower corner
    else
        px[end] = px[1]; py[end] = py[1]
    end
    np = length(px) - 1
    nv = blunt ? np - 1 : np                    # panels carrying vorticity (not the base)
    xm = [0.5 * (px[j] + px[j+1]) for j in 1:np]; ym = [0.5 * (py[j] + py[j+1]) for j in 1:np]
    tx = zeros(np); ty = zeros(np)
    for j in 1:np
        L = hypot(px[j+1] - px[j], py[j+1] - py[j]); tx[j] = (px[j+1] - px[j]) / L; ty[j] = (py[j+1] - py[j]) / L
    end
    a = deg2rad(alpha_deg); uinf, vinf = cos(a), sin(a)
    A = zeros(np + 1, np + 1); b = zeros(np + 1)
    for i in 1:np
        nx, ny = -ty[i], tx[i]                  # outward normal
        for j in 1:np
            us, vs, uv, vv = _panel_influence(xm[i], ym[i], px[j], py[j], px[j+1], py[j+1], i == j)
            A[i, j] = us * nx + vs * ny
            j <= nv && (A[i, np+1] += uv * nx + vv * ny)
        end
        b[i] = -(uinf * nx + vinf * ny)
    end
    for i in (1, nv)                            # Kutta: tangential speeds of the two TE panels cancel
        for j in 1:np
            us, vs, uv, vv = _panel_influence(xm[i], ym[i], px[j], py[j], px[j+1], py[j+1], i == j)
            A[np+1, j] += us * tx[i] + vs * ty[i]
            j <= nv && (A[np+1, np+1] += uv * tx[i] + vv * ty[i])
        end
        b[np+1] -= uinf * tx[i] + vinf * ty[i]
    end
    q = A \ b
    function vel(x, y)
        u = uinf; v = vinf
        for j in 1:np
            us, vs, uv, vv = _panel_influence(x, y, px[j], py[j], px[j+1], py[j+1], false)
            u += q[j] * us; v += q[j] * vs
            j <= nv && (u += q[np+1] * uv; v += q[np+1] * vv)
        end
        return u, v
    end
    unit(x, y) = (h = hypot(x, y); (x / h, y / h))
    tux, tuy = unit(xs[end] - xs[end-1], ys[end] - ys[end-1])
    tlx, tly = unit(xs[1] - xs[2], ys[1] - ys[2])
    bx, by = unit(tux + tlx, tuy + tly)
    ds = hypot(xs[2] - xs[1], ys[2] - ys[1])
    wx = [0.5 * (xs[1] + xs[end])]; wy = [0.5 * (ys[1] + ys[end])]
    push!(wx, wx[1] + ds * bx); push!(wy, wy[1] + ds * by)
    s = ds
    while s < wake_length - 1e-12
        ds = min(ds * growth, wake_length - s)
        d1 = unit(vel(wx[end], wy[end])...)
        d2 = unit(vel(wx[end] + ds * d1[1], wy[end] + ds * d1[2])...)
        d = unit(d1[1] + d2[1], d1[2] + d2[2])
        push!(wx, wx[end] + ds * d[1]); push!(wy, wy[end] + ds * d[2])
        s += ds
    end
    return wx, wy
end

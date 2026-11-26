# Cubic splines, following XFoil's spline.f (SPLIND/SEGSPL/SEVAL/DEVAL/D2VAL/CURV/SCALC).
# Parametric splines x(s), y(s) use cumulative chord length s. Doubled points (s_i == s_{i+1}),
# e.g. a sharp leading-edge corner, split the curve into independently splined segments.

"""
    spline_derivs(s, x)

First derivatives dx/ds at the nodes of a cubic spline through (s, x) with the
"zero third derivative" end condition (XFoil SPLIND with XS1 = XS2 = -999).
"""
function spline_derivs(s::AbstractVector{<:Real}, x::AbstractVector{<:Real})
    n = length(s)
    xs = zeros(float(eltype(x)), n)
    n == 1 && return xs
    if n == 2
        xs .= (x[2] - x[1]) / (s[2] - s[1])
        return xs
    end
    a = zeros(n); b = zeros(n); c = zeros(n)
    a[1] = 1.0; c[1] = 1.0
    xs[1] = 2.0 * (x[2] - x[1]) / (s[2] - s[1])
    for i in 2:n-1
        dsm = s[i] - s[i-1]
        dsp = s[i+1] - s[i]
        b[i] = dsp
        a[i] = 2.0 * (dsm + dsp)
        c[i] = dsm
        xs[i] = 3.0 * ((x[i+1] - x[i]) * dsm / dsp + (x[i] - x[i-1]) * dsp / dsm)
    end
    a[n] = 1.0; b[n] = 1.0
    xs[n] = 2.0 * (x[n] - x[n-1]) / (s[n] - s[n-1])
    # Thomas algorithm; sub-diagonal b, diagonal a, super-diagonal c
    for i in 2:n
        m = b[i] / a[i-1]
        a[i] -= m * c[i-1]
        xs[i] -= m * xs[i-1]
    end
    xs[n] /= a[n]
    for i in n-1:-1:1
        xs[i] = (xs[i] - c[i] * xs[i+1]) / a[i]
    end
    return xs
end

"Index ranges of the smooth segments of s, split at doubled points."
function segments(s::AbstractVector{<:Real})
    n = length(s)
    segs = UnitRange{Int}[]
    i0 = 1
    for i in 1:n-1
        if s[i] == s[i+1]
            push!(segs, i0:i)
            i0 = i + 1
        end
    end
    push!(segs, i0:n)
    return segs
end

"Spline derivatives with segment splitting at doubled points (XFoil SEGSPL)."
function segspl(s::AbstractVector{<:Real}, x::AbstractVector{<:Real})
    xs = zeros(float(eltype(x)), length(s))
    for r in segments(s)
        xs[r] = spline_derivs(view(s, r), view(x, r))
    end
    return xs
end

"""
Parametric spline of a planar curve.
Fields: `s` arc length, `x`,`y` coordinates and `xs`,`ys` derivatives wrt `s`.
"""
struct CurveSpline
    s::Vector{Float64}
    x::Vector{Float64}
    y::Vector{Float64}
    xs::Vector{Float64}
    ys::Vector{Float64}
end

function arclength(x::AbstractVector, y::AbstractVector)
    s = zeros(length(x))
    for i in 2:length(x)
        s[i] = s[i-1] + hypot(x[i] - x[i-1], y[i] - y[i-1])
    end
    return s
end

function CurveSpline(x::AbstractVector, y::AbstractVector)
    s = arclength(x, y)
    return CurveSpline(s, collect(float.(x)), collect(float.(y)), segspl(s, x), segspl(s, y))
end

@inline function _interval(s::Vector{Float64}, ss::Real)
    n = length(s)
    i = searchsortedlast(s, ss)
    return clamp(i, 1, n - 1)
end

function _hermite(ss, s, f, fs, i)
    ds = s[i+1] - s[i]
    t = (ss - s[i]) / ds
    cx1 = ds * fs[i] - (f[i+1] - f[i])
    cx2 = ds * fs[i+1] - (f[i+1] - f[i])
    return t, ds, cx1, cx2
end

function seval(ss::Real, s, f, fs)
    i = _interval(s, ss)
    t, _, cx1, cx2 = _hermite(ss, s, f, fs, i)
    return t * f[i+1] + (1 - t) * f[i] + (t - t * t) * ((1 - t) * cx1 - t * cx2)
end

function deval(ss::Real, s, f, fs)
    i = _interval(s, ss)
    t, ds, cx1, cx2 = _hermite(ss, s, f, fs, i)
    return (f[i+1] - f[i] + (1 - 4t + 3t * t) * cx1 + t * (3t - 2) * cx2) / ds
end

function d2val(ss::Real, s, f, fs)
    i = _interval(s, ss)
    t, ds, cx1, cx2 = _hermite(ss, s, f, fs, i)
    return ((6t - 4) * cx1 + (6t - 2) * cx2) / ds^2
end

xval(c::CurveSpline, ss) = seval(ss, c.s, c.x, c.xs)
yval(c::CurveSpline, ss) = seval(ss, c.s, c.y, c.ys)

"Unit-speed-independent signed curvature at arc length `ss`."
function curvature(c::CurveSpline, ss::Real)
    xs = deval(ss, c.s, c.x, c.xs); ys = deval(ss, c.s, c.y, c.ys)
    xss = d2val(ss, c.s, c.x, c.xs); yss = d2val(ss, c.s, c.y, c.ys)
    return (xs * yss - ys * xss) / (xs^2 + ys^2)^1.5
end

"Unit tangent at arc length `ss`."
function tangent(c::CurveSpline, ss::Real)
    xs = deval(ss, c.s, c.x, c.xs); ys = deval(ss, c.s, c.y, c.ys)
    h = hypot(xs, ys)
    return xs / h, ys / h
end

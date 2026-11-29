# FPmesh

Standalone 2-D C-mesh generator for single-element airfoils, extracted from
[FPfoil](https://camaero.ghe.com/enda-bigarella/FPfoil). It has no flow solver and depends only on Julia's
standard library.

* **Airfoil**: plain, labeled (Selig) and Lednicer coordinate files (`read_airfoil`), NACA 4-digit sections
  (`naca4`), LE moved to the origin and chord scaled to 1 (`normalize`), curvature-based repaneling (`panel`, after
  XFoil `PANGEN`; splines after XFoil `spline.f`) with geometric clustering toward the TE (`dste`, `te_ratio`) in
  place of XFoil's artificial TE curvature, and the curvature within one mean panel of the TE ignored (the last
  tabulated points of RAE 2822 make a spike there larger than at the LE).
* **C-mesh** (`cmesh`): hyperbolic (normal) marching from the airfoil and wake line. First-cell height `h0` and
  geometric `growth` are inputs; the layer count follows from `radius` unless `nj` is given. Front smoothing prevents
  folds, nodes relax toward a uniform far-field distribution, and the grid lines fan out around the TE instead of
  converging there. The mesh is orthogonal at the wall and has no negative cells; the far boundary is about 10 %
  inside `radius` because of the front smoothing. The streamwise cell size is continuous through the TE and across the
  grid lines leaving it: the TE panel is about 0.2 mean panel lengths and its neighbours grow geometrically, the first
  wake cell matches it, and the node spacing along each marched front is smoothed around the two TE lines
  (`te_spacing`, from `te_spacing_from` = 0.01 chord off the wall), where the lines leaving the wall and the wake
  converge. On the 121-node RAE 2822 and OAT15A meshes adjacent cells around the TE differ in streamwise length by at
  most 1.39 (before: 94 and 52, with a TE panel about 0.25 times its neighbour).
* **Trailing edge**: a sharp TE has a single TE node and coincident wake lines. A blunt TE keeps its thickness and its
  base is open: the two wake lines leave the TE corners and run parallel to the wake centerline, one TE thickness
  apart (`CMesh.te_gap`, `CMesh.wgap`), down to the outflow plane. If the base is not normal to the wake, the stagger
  of the corners is blended out over `te_close` TE thicknesses.
* **Wake**: straight along +x from the TE mid-point, or any polyline `cmesh(af; wake=(x, y))`. `potential_wake` gives
  the dividing streamline of the incompressible potential flow at an angle of attack (Hess-Smith panel solution with
  a Kutta condition, leaving the TE along the bisector), as MSES's MSET starts its streamline grid.
* **Output**: `write_plot3d` (ASCII 2-D Plot3D); `mesh_quality`, `cell_areas` and `wake_centerline` for checks.

## Run

From the repository root:

```
julia --project=. test/runtests.jl                                        # tests (about 10 s)
julia --project=. bin/cmesh.jl data/rae2822.dat rae2822.x --alpha 2.31    # potential-flow wake at 2.31 deg
julia --project=. bin/cmesh.jl naca0012 naca0012.x --nwake 40 --h0 5e-4   # straight wake
julia --project=. bin/cmesh.jl --help                                     # all options
```

The command line normalizes and repanels the airfoil (`--panels`, default 161), meshes it with the `cmesh` defaults
unless overridden (`--nwake`, `--radius`, `--h0`, `--growth`, `--nj`, ...), prints the mesh size and quality, and
writes the Plot3D file. With `--alpha` the potential-flow wake ends on the outflow plane of the straight wake.

```julia
using FPmesh
af = panel(normalize(read_airfoil("data/rae2822.dat")); n=161)    # or naca4("0012")
m  = cmesh(af; nwake=40, radius=20.0, h0=1e-3, growth=1.15)       # straight wake
w  = potential_wake(af; alpha_deg=2.31, wake_length=19.5)         # ends near the outflow plane x = 0.5 + radius
mw = cmesh(af; nwake=40, radius=20.0, h0=1e-3, growth=1.15, wake=w)
mesh_quality(mw)                  # (min_area, n_bad, max_skew_deg, max_stretch)
write_plot3d("rae2822.x", mw)
```

## Mesh layout

`m.x`, `m.y` hold the `(ni+1) x (nj+1)` nodes; `ni = 2 nw + nb` cells around, `nj` cells outward.

* i runs from the outflow end of the lower wake line (nodes `1..nw+1`), around the airfoil from the lower TE corner
  over the LE to the upper TE corner (nodes `nw+1..nw+nb+1`, the airfoil points as given), and out along the upper wake
  line (nodes `nw+nb+1..ni+1`). j runs from the wall and wake line (j = 1) to the far field (j = nj+1). (i, j) is
  right handed.
* Boundaries: the wall is j = 1 for nodes `nw+1..nw+nb+1`; the far field is j = nj+1 (the C) and the two vertical
  outflow lines i = 1 and i = ni+1.
* Wake cut: lower wake cell i (`1..nw`) faces upper wake cell `ni+1-i`, and node i at j = 1 faces node `ni+2-i`. The
  two are the same point behind a sharp TE and one base thickness apart behind a blunt TE: the open-base strip
  between the two wake lines is not meshed, so a solver has to connect the two sides across the cut.

## Plot3D file

ASCII, 2-D, one block: the block count `1`, the node counts `ni+1 nj+1`, then all x and all y with i running
fastest (`vec(m.x)`, `vec(m.y)`), four values per line in shortest round-trip form (reading them back gives the mesh
exactly). `write_plot3d(path, m; multiblock=false)` or `--single-block` leaves out the block-count line.

## Relation to FPfoil

`src/spline.jl`, `src/airfoil.jl`, `src/mesh.jl` and `potential_wake` are FPfoil's (`main`), with the geometric TE
paneling of `panel` (`dste`, `te_ratio`; `cterat` and `rdste` removed) and the spacing smoothing behind the TE in
`cmesh` (`te_spacing`, `te_spacing_from`) taken from FPfoil commit 5ad9d2b (branch `ar303-validation`), so meshes are
no longer bit-identical to FPfoil `main`. Removed, as they belong to the solver: `cmesh(...; wake_walls)` /
`CMesh.walls` (the near-wake stretch the Euler grid turns into slip walls) and `Airfoil.te_gap` (the boundary-layer
wake gap, always 0). Wake placement on the Euler or viscous flow (`adapt_wake`, `relax_wake`) needs the flow solver
and stays in FPfoil, which keeps its own copy of the mesh generator and does not depend on FPmesh.

The sample coordinates in `data/` are copied from FPfoil's data folder.

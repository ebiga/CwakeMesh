"""
Standalone 2-D C-mesh generator for single-element airfoils (extracted from FPfoil): airfoil import and paneling after
XFoil, hyperbolic-marching C-mesh with a wake cut, wake on the potential-flow dividing streamline, Plot3D output.
"""
module FPmesh

import LinearAlgebra    # dense solve (`\`) of the panel system in `potential_wake`

include("spline.jl")
include("airfoil.jl")
include("mesh.jl")
include("potential_wake.jl")
include("plot3d.jl")
include("unstructured.jl")
include("paraview.jl")
include("cli.jl")

export Airfoil, read_airfoil, naca4, normalize, panel, CurveSpline, find_le
export CMesh, cmesh, mesh_quality, cell_areas, wake_centerline
export potential_wake, write_plot3d, write_unstructured_mesh, write_paraview_vtk

end

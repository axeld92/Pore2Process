# Use the existing pore-face graph and multigrid projection. The duct has
# one periodic direction, so there is exactly one net throughput to retain.
include(joinpath(@__DIR__,"../../adsorption/disordered_refinement/balance.jl"))
using .RefinedFaceProjection: graph_laplacian, hierarchy, project
using LinearAlgebra

function main(dir, target)
    BLAS.set_num_threads(1)
    load(name, T) = reinterpret(T, read(joinpath(dir, name)))
    left, right = load("left.i32", Int32), load("right.i32", Int32)
    axis, raw = load("axis.u8", UInt8), load("unbalanced.f64", Float64)
    coords = reshape(load("coords.i32", Int32), 3, :)
    matrix = graph_laplacian(left, right, size(coords,2))
    levels = hierarchy(matrix, coords)
    flow = project(matrix, levels, left, right, copy(raw), "bubble-frame carrier")
    axial = axis .== 1
    basis = project(matrix, levels, left, right, Float64.(axial), "axial throughput")
    flow .+= (target-sum(flow[axial]))/sum(basis[axial]) .* basis
    write(joinpath(dir, "balanced.f64"), flow)
end

main(ARGS[1], parse(Float64, ARGS[2]))

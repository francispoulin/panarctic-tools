# Exterior net-inflow shift at the seam: run in a warm session with
#   bash session.sh run one 'include("<panarctic-tools>/patches/271-pas-split-exterior-check.jl")'
#   bash session.sh run two 'include("<panarctic-tools>/patches/271-pas-split-exterior-check.jl")'
# Writes session/<name>/exterior_<rank>.txt: for global columns 30–39 on the south (Atlantic) side, own and halo copies of
# the exchanger's depth-mean normal velocity (current, previous), the shift factor Hᵖ⁻¹, and the barotropic V[i, 1].
# Hypothesis: NumericalEarth's `adjust_exterior_transport!` (PR #938) shifts the depth means with a factor computed over
# the rank's own columns only, so halo copies stay unshifted (factor 0) and the Flather fill differs at the seam.

using MPI
using Oceananigans.Architectures: architecture
using Oceananigans.DistributedComputations: Distributed

# The child grid's local values with their offsets, copied to the CPU
function host(f)
    A = Array(parent(f.data))
    o = map(ax -> first(ax) - 1, axes(f.data))
    return (i, j) -> A[i - o[1], j - o[2], 1]
end
in_data(f, i) = i ∈ axes(f.data, 1)

child = ocean.model.child
exchanger = ocean.model.exchanger
arch = architecture(child.grid)
distributed = arch isa Distributed
rank = distributed ? arch.local_rank : 0
comm = distributed ? arch.communicator : nothing
Nx = size(child.grid, 1)
offset = distributed ? something(MPI.Exscan(Nx, +, comm), 0) : 0
offset = rank == 0 ? 0 : offset

dir = joinpath("session", session_name)
mkpath(dir)
open(joinpath(dir, "exterior_$rank.txt"), "w") do io
    println(io, "rank $rank  Nx $Nx  offset $offset  exchanger ", typeof(exchanger).name.name,
            "  sides ", keys(exchanger.depth_means))
    band = exchanger.depth_means.south
    correction = exchanger.exterior_net_inflow
    if isnothing(band) || isnothing(correction)
        println(io, "no depth mean or no exterior net inflow on the south side: ",
                isnothing(band), " ", isnothing(correction))
        return
    end
    current  = host(band.current)
    previous = host(band.previous)
    factor   = host(correction.depth_factors.south)
    weight   = host(correction.face_weights.south)
    V        = host(child.free_surface.barotropic_velocities.V)
    j = first(axes(band.current.data, 2))   # the band holds the boundary face row only (j = 1 on the south side)
    println(io, "band j index $j; columns: global_i  ū_current  ū_previous  factor  weight  V[i,1]")
    for gi in 30:39
        i = gi - offset
        in_data(band.current, i) || continue
        kind = 1 ≤ i ≤ Nx ? "own " : "halo"
        println(io, "  $kind $gi  ", current(i, j), "  ", previous(i, j), "  ", factor(i, j), "  ", weight(i, j),
                "  ", V(i, 1))
    end
end

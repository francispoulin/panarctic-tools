# The reproducer posted on Oceananigans #6291 (14 Dec 2026), unchanged, to confirm that #6741 fixes it too
# (Greg's request on #6291, 23 Dec). z-star box, 2 ranks (split in x) against 1 rank, 10 steps; prints, per rank, the
# largest |Δu| between the two and the hydrostatic pressure below the bottom in the seam column.
#
#   mpiexec -n 2 julia --project=<Oceananigans worktree> mwe_6291.jl
#
# Without a fix (main): rank 1 shows |Δu| ~1e-6 and rank 1's halo pHY′ = 0 (the serial value is -5.5555).
# With a fix: |Δu| = 0 on both ranks and the two pHY′ values agree.

using MPI
MPI.Init()

using Oceananigans
using Oceananigans.DistributedComputations: Distributed, Partition
using Oceananigans.Units
using Printf

rank = MPI.Comm_rank(MPI.COMM_WORLD)
Nx, Ny, Nz = 32, 8, 8
Lx, H = 160kilometers, 1000

function stratified_model(arch)
    z = MutableVerticalDiscretization(range(-H, 0, length = Nz + 1))
    grid = RectilinearGrid(arch; size = (Nx, Ny, Nz), halo = (7, 7, 7), x = (0, Lx), y = (0, Lx / 4), z,
                           topology = (Bounded, Periodic, Bounded))
    model = HydrostaticFreeSurfaceModel(grid; tracers = :b, buoyancy = BuoyancyTracer(), momentum_advection = nothing,
                                        free_surface = SplitExplicitFreeSurface(; substeps = 20),
                                        timestepper = :SplitRungeKutta3, vertical_coordinate = ZStarCoordinate())
    set!(model, b = (x, y, z) -> 1e-2 * (1 + z / H) + 1e-3 * exp(-(x - 0.4Lx)^2 / (Lx / 8)^2))
    for _ in 1:10
        time_step!(model, 1minute)
    end
    return model
end

serial = stratified_model(CPU())
split  = stratified_model(Distributed(CPU(); partition = Partition(x = 2)))

offset = rank * Nx ÷ 2
u₁ = Array(interior(serial.velocities.u))
u₂ = Array(interior(split.velocities.u))
d  = abs.(u₂ .- u₁[offset+1:offset+size(u₂, 1), :, :])
diff, at = findmax(d)

for r in 0:1
    if r == rank
        @printf("rank %d: max |Δu| %.2e of max |u| %.2e at global (i, j, k) = %s\n",
                rank, diff, maximum(abs, u₁), string(Tuple(at) .+ (offset, 0, 0)))
        rank == 1 && @printf("  pHY′ below the bottom at the seam: one rank %.4e, rank 1's halo %.4e\n",
                             serial.pressure.pHY′[Nx ÷ 2, 1, 0], split.pressure.pHY′[0, 1, 0])
    end
    MPI.Barrier(MPI.COMM_WORLD)
end

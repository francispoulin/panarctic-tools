# NumericalEarth #938 (fjp/net-inflow) fix, as a run-time override for a warm session: the exterior net-inflow shift
# (`adjust_exterior_transport!`) also shifts the depth means of the halo columns shared with a neighbouring rank.
#
# Bug: the depth means are sampled over the whole band, seam halos included, but `face_geometry` ran over the rank's own
# columns only, so the shift factor was 0 in the halos and their copies stayed unshifted; the Flather transport (and the
# boundary u, v) on the halo columns then differed from the owner's: 1 vs 2 GPUs differ on the open row at the seam,
# only with the volume control on (confirmed with 271, 2026-12-16). Fix: geometry over `connected_range` (1:N on one
# rank, so a single GPU is unchanged), Q and W summed over the own columns (`interior`), shift applied to every column.
#
#   bash session.sh run <name> 'include("<panarctic-tools>/patches/272-pas-split-exterior-net-inflow-fix.jl")'
# then a config request in the same session (the model is rebuilt, so it picks the methods up).
M = parentmodule(typeof(ocean.model.exchanger))
@eval M begin
    function face_geometry(grid, side, depth_mean, normal_velocity, p)
        dim = boundary_dimension(side)
        N = size(grid, dim)
        face = boundary_index(Face(), side, N)
        cell = boundary_index(Center(), side, N)
        new_field() = band_field(grid, depth_mean_location(side), depth_mean.current.indices)
        area, weight, factor = new_field(), new_field(), new_field()
        # Along the side: own columns and the halo columns shared with a neighbouring rank (1:N on one rank)
        t = 3 - dim
        r = Oceananigans.Grids.connected_range(Oceananigans.Grids.topology(grid, t), size(grid, t),
                                               Oceananigans.Grids.halo_size(grid)[t])
        params = dim == 1 ? KernelParameters((1, length(r)), (face - 1, first(r) - 1)) :
                            KernelParameters((length(r), 1), (first(r) - 1, face - 1))
        launch!(architecture(grid), grid, params, _compute_face_geometry!, area, weight, factor, grid, Val(dim),
                normal_velocity, face, cell, convert(eltype(grid), p))
        return (; area, weight, factor)
    end

    function adjust_exterior_transport!(depth_means, correction::ExteriorNetInflow)
        sides = keys(depth_means)
        areas, weights, factors = correction.face_areas, correction.face_weights, correction.depth_factors
        arch = architecture(correction.grid)
        own(f) = Oceananigans.Fields.interior(f)   # the sums count each column once, on its owner
        Q = all_reduce(+, sum(side -> inflow_sign(side) * sum(own(depth_means[side].current) .* own(areas[side])), sides;
                              init = zero(correction.grid)), arch)
        W = all_reduce(+, sum(side -> sum(own(weights[side])), sides; init = zero(correction.grid)), arch)
        shift = (Q - net_inflow_value(correction.net_inflow)) / W
        for side in sides
            Base.parent(depth_means[side].current) .-= inflow_sign(side) * shift .* Base.parent(factors[side])
        end
        return nothing
    end
end

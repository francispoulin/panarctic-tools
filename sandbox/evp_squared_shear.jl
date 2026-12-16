# ClimaSeaIce 0.7.4 EVP viscosities with the deformation rate Δ built from averaged squares (MITgcm style)
#
# ClimaSeaIce's `_compute_evp_viscosities!` needs ε̇₁₂ at cell centres and ε̇₁₁, ε̇₂₂ at corners, and gets them by
# averaging the neighbouring values (ℑxy of ε̇₁₂, of ε̇₁₁, of ε̇₂₂). Across a linear kinematic feature these change sign,
# so the averages partly cancel: Δ comes out too small there, ζ = P / 2Δ too large, and the ice too stiff exactly
# where it should fail. MITgcm (seaice_calc_viscosities) averages the squares instead: ε̇₁₂² at centres = mean of the
# four corners' ε̇₁₂². This file redefines the kernel so that the averaging is chosen by dispatch on the rheology's
# `pressure_formulation`:
#   ReplacementPressure(), IceStrength()            as ClimaSeaIce 0.7.4 (the same arithmetic as the original kernel)
#   SquaredShear(ReplacementPressure()), …          averaged squares at centres (ε̇₁₂²) and corners (δ², (ε̇₁₁−ε̇₂₂)²);
#                                                   the ice pressure is the wrapped formulation's
# For experiments only (sandbox/mehlmann_benchmark.jl, cases ending in _sq). Checks the ClimaSeaIce version because the
# kernel is a copy of 0.7.4's.

using ClimaSeaIce

pkgversion(ClimaSeaIce) == v"0.7.4" ||
    error("evp_squared_shear.jl copies ClimaSeaIce 0.7.4's viscosity kernel; this is $(pkgversion(ClimaSeaIce))")

@eval ClimaSeaIce.Rheologies begin
    struct SquaredShear{P}
        formulation :: P
    end

    @inline ice_pressure(i, j, k, grid, s::SquaredShear, r, fields) = ice_pressure(i, j, k, grid, s.formulation, r, fields)

    @inline squared_strain_rate_xy(i, j, k, grid, u, v, lbc) = strain_rate_xy(i, j, k, grid, u, v, lbc)^2
    @inline squared_divergence(i, j, k, grid, u, v) = (strain_rate_xx(i, j, k, grid, u, v) + strain_rate_yy(i, j, k, grid, u, v))^2
    @inline squared_tension(i, j, k, grid, u, v) = (strain_rate_xx(i, j, k, grid, u, v) - strain_rate_yy(i, j, k, grid, u, v))^2

    # δ² and s² = (ε̇₁₁ − ε̇₂₂)² + 4ε̇₁₂² at centres and corners: ClimaSeaIce 0.7.4's averaging of values
    @inline function squared_deformations(i, j, k, grid, u, v, lbc, formulation)
        ϵ̇₁₁ᶜᶜᶜ = strain_rate_xx(i, j, k, grid, u, v)
        ϵ̇₂₂ᶜᶜᶜ = strain_rate_yy(i, j, k, grid, u, v)
        ϵ̇₁₂ᶠᶠᶜ = strain_rate_xy(i, j, k, grid, u, v, lbc)
        ϵ̇₁₁ᶠᶠᶜ = ℑxyᶠᶠᵃ(i, j, k, grid, strain_rate_xx, u, v)
        ϵ̇₂₂ᶠᶠᶜ = ℑxyᶠᶠᵃ(i, j, k, grid, strain_rate_yy, u, v)
        ϵ̇₁₂ᶜᶜᶜ = ℑxyᶜᶜᵃ(i, j, k, grid, strain_rate_xy, u, v, lbc)
        δ²ᶜᶜᶜ = (ϵ̇₁₁ᶜᶜᶜ + ϵ̇₂₂ᶜᶜᶜ)^2
        δ²ᶠᶠᶜ = (ϵ̇₁₁ᶠᶠᶜ + ϵ̇₂₂ᶠᶠᶜ)^2
        s²ᶜᶜᶜ = (ϵ̇₁₁ᶜᶜᶜ - ϵ̇₂₂ᶜᶜᶜ)^2 + 4ϵ̇₁₂ᶜᶜᶜ^2
        s²ᶠᶠᶜ = (ϵ̇₁₁ᶠᶠᶜ - ϵ̇₂₂ᶠᶠᶜ)^2 + 4ϵ̇₁₂ᶠᶠᶜ^2
        return δ²ᶜᶜᶜ, s²ᶜᶜᶜ, δ²ᶠᶠᶜ, s²ᶠᶠᶜ
    end

    # Averaging of squares
    @inline function squared_deformations(i, j, k, grid, u, v, lbc, ::SquaredShear)
        ϵ̇₁₁ᶜᶜᶜ = strain_rate_xx(i, j, k, grid, u, v)
        ϵ̇₂₂ᶜᶜᶜ = strain_rate_yy(i, j, k, grid, u, v)
        ϵ̇₁₂ᶠᶠᶜ = strain_rate_xy(i, j, k, grid, u, v, lbc)
        δ²ᶜᶜᶜ = (ϵ̇₁₁ᶜᶜᶜ + ϵ̇₂₂ᶜᶜᶜ)^2
        s²ᶜᶜᶜ = (ϵ̇₁₁ᶜᶜᶜ - ϵ̇₂₂ᶜᶜᶜ)^2 + 4ℑxyᶜᶜᵃ(i, j, k, grid, squared_strain_rate_xy, u, v, lbc)
        δ²ᶠᶠᶜ = ℑxyᶠᶠᵃ(i, j, k, grid, squared_divergence, u, v)
        s²ᶠᶠᶜ = ℑxyᶠᶠᵃ(i, j, k, grid, squared_tension, u, v) + 4ϵ̇₁₂ᶠᶠᶜ^2
        return δ²ᶜᶜᶜ, s²ᶜᶜᶜ, δ²ᶠᶠᶜ, s²ᶠᶠᶜ
    end

    @kernel function _compute_evp_viscosities!(fields, grid, rheology, u, v, lbc)
        i, j = @index(Global, NTuple)
        kᴺ   = size(grid, 3)

        e⁻² = rheology.yield_curve_eccentricity^(-2)
        Δm  = rheology.minimum_plastic_stress
        P   = fields.P

        δ²ᶜᶜᶜ, s²ᶜᶜᶜ, δ²ᶠᶠᶜ, s²ᶠᶠᶜ = squared_deformations(i, j, kᴺ, grid, u, v, lbc, rheology.pressure_formulation)

        Δᶜᶜᶜ = max(sqrt(δ²ᶜᶜᶜ + s²ᶜᶜᶜ * e⁻²), Δm)
        Δᶠᶠᶜ = max(sqrt(δ²ᶠᶠᶜ + s²ᶠᶠᶜ * e⁻²), Δm)
        Pᶜᶜᶜ = @inbounds P[i, j, 1]
        Pᶠᶠᶜ = ℑxyᶠᶠᵃ(i, j, 1, grid, P)

        @inbounds fields.ζᶠᶠᶜ[i, j, 1] = Pᶠᶠᶜ / 2Δᶠᶠᶜ
        @inbounds fields.ζᶜᶜᶜ[i, j, 1] = Pᶜᶜᶜ / 2Δᶜᶜᶜ
        @inbounds fields.Δ[i, j, 1] = Δᶜᶜᶜ
    end
end

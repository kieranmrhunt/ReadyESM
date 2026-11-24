# Source-pinned, data-independent CPU probes for missing sea-ice limits.
module SeaIcePhysicalLimitsTest
using Test, ReadyESM, Oceananigans, ClimaSeaIce
import KernelAbstractions
using KernelAbstractions: @kernel, @index
using Oceananigans.BoundaryConditions: fill_halo_regions!

const R = ClimaSeaIce.Rheologies

@kernel function sample_pressure_force!(pressure, force_x, force_y, grid, rheology, fields)
    i, j = @index(Global, NTuple)
    @inbounds begin
        pressure[i, j] = R.ice_pressure(i, j, 1, grid, rheology.pressure_formulation, rheology, fields)
        force_x[i, j] = R.∂ⱼ_σ₁ⱼ(i, j, 1, grid, rheology, nothing, fields)
        force_y[i, j] = R.∂ⱼ_σ₂ⱼ(i, j, 1, grid, rheology, nothing, fields)
    end
end

@testset "O-009 ice-free and dilute-ice limits" begin
    for FT in (Float32, Float64)
        nx = ny = 16
        side = FT(40_000)
        grid = RectilinearGrid(CPU(), FT; size=(nx, ny, 1),
            extent=(side, side, FT(1)), halo=(3, 3, 1))
        rheology = R.ElastoViscoPlasticRheology(FT)
        auxiliary = R.Auxiliaries(rheology, grid)
        fields = auxiliary.fields
        h = Field{Center, Center, Nothing}(grid)
        A = Field{Center, Center, Nothing}(grid)
        rho = Field{Center, Center, Nothing}(grid)
        u = Field{Face, Center, Nothing}(grid)
        v = Field{Center, Face, Nothing}(grid)
        set!(rho, FT(900))
        output = ntuple(_ -> zeros(FT, nx, ny), 3)
        backend = KernelAbstractions.get_backend(output[1])
        strength_maxima = FT[]
        for concentration in (zero(FT), FT(1e-6), FT(0.95))
            set!(A, concentration)
            # h is area-equivalent thickness; conditional thickness is 1 m.
            set!(h, concentration)
            for f in (h, A, rho)
                fill_halo_regions!(f)
            end
            for (regime, amplitude) in ((:rest, zero(FT)), (:moving, FT(1e-5)))
                set!(u, (x, y) -> amplitude * sin(2pi*x/side) * cos(2pi*y/side))
                set!(v, (x, y) -> amplitude * cos(2pi*x/side) * sin(2pi*y/side))
                fill_halo_regions!(u)
                fill_halo_regions!(v)
                for name in (:σ₁₁, :σ₂₂, :σ₁₂)
                    fill!(getproperty(fields, name), 0)
                end
                auxiliary.kernels._initialize_rhology!(fields, grid,
                    rheology.ice_compressive_strength, rheology.ice_compaction_hardening,
                    h, A, u, v)
                auxiliary.kernels._viscosity_kernel!(fields, grid, rheology, u, v)
                auxiliary.kernels._stresses_kernel!(fields, grid, rheology, u, v,
                    h, A, rho, FT(900))
                for name in (:σ₁₁, :σ₂₂, :σ₁₂)
                    fill_halo_regions!(getproperty(fields, name))
                end
                sample_pressure_force!(backend, (nx, ny))(output..., grid,
                    rheology, fields; ndrange=(nx, ny))
                KernelAbstractions.synchronize(backend)
                strength = Array(interior(fields.P))[:, :, 1]
                raw = Array(interior(fields.Δ))[:, :, 1]
                viscosity = Array(interior(fields.ζᶜᶜᶜ))[:, :, 1]
                pressure, force_x, force_y = output
                @test all(isfinite, strength)
                @test all(isfinite, raw)
                @test all(isfinite, viscosity)
                @test all(isfinite, pressure)
                @test all(isfinite, force_x)
                @test all(isfinite, force_y)
                @test all(>=(zero(FT)), strength)
                @test all(>=(zero(FT)), pressure)
                @test all(pressure .<= strength .* (1 + 32eps(FT)))
                if concentration == 0
                    @test all(iszero, strength)
                    @test all(iszero, pressure)
                    @test all(iszero, force_x)
                    @test all(iszero, force_y)
                elseif regime == :moving
                    @test maximum(strength) > 0
                    @test any(>(zero(FT)), pressure)
                end
                if regime == :rest
                    @test all(iszero, pressure)
                    @test all(iszero, force_x)
                    @test all(iszero, force_y)
                else
                    push!(strength_maxima, maximum(strength))
                end
                println("E003_CASE precision=$FT concentration=$concentration regime=$regime strength=$(maximum(strength)) pressure=$(maximum(pressure))")
            end
        end
        @test issorted(strength_maxima)
    end
end
println("E003_PHYSICAL_LIMITS_PASS")
end # module SeaIcePhysicalLimitsTest

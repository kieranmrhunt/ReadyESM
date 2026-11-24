module SeaIceConsistentPressureTest

using Test
using Oceananigans
using ClimaSeaIce
import KernelAbstractions
using KernelAbstractions: @kernel, @index
using Oceananigans.BoundaryConditions: fill_halo_regions!

const R = ClimaSeaIce.Rheologies

@kernel function pressure_and_force!(pressure, force_x, force_y, grid, rheology, fields)
    i, j = @index(Global, NTuple)
    @inbounds begin
        pressure[i, j] = R.ice_pressure(i, j, 1, grid, rheology.pressure_formulation, rheology, fields)
        force_x[i, j] = R.∂ⱼ_σ₁ⱼ(i, j, 1, grid, rheology, nothing, fields)
        force_y[i, j] = R.∂ⱼ_σ₂ⱼ(i, j, 1, grid, rheology, nothing, fields)
    end
end

device = get(ENV, "READYESM_TEST_DEVICE", "cpu")
device in ("cpu", "gpu") || error("Unknown test device")
if device == "gpu"
    import CUDA
    CUDA.functional() || error("CUDA unavailable")
    CUDA.allowscalar(false)
end
arch = device == "gpu" ? GPU() : CPU()

@testset "Native deforming replacement pressure $device" begin
    for FT in (Float32, Float64)
        for invalid_floor in (zero(FT), -eps(FT), FT(Inf), FT(NaN))
            @test_throws ArgumentError R.ElastoViscoPlasticRheology(FT; minimum_plastic_stress=invalid_floor)
            @test_throws ArgumentError R.ElastoViscoPlasticRheology(
                FT(27500), FT(20), FT(2), invalid_floor, FT(50), FT(300), FT(pi^2),
                R.ReplacementPressure())
        end
        nx, ny = 16, 16
        side = FT(40_000)
        grid = RectilinearGrid(arch, FT; size=(nx, ny, 1), extent=(side, side, FT(1)), halo=(3, 3, 1))
        rheology = R.ElastoViscoPlasticRheology(FT)
        auxiliary = R.Auxiliaries(rheology, grid)
        fields = auxiliary.fields
        h = Field{Center, Center, Nothing}(grid)
        A = Field{Center, Center, Nothing}(grid)
        rho = Field{Center, Center, Nothing}(grid)
        u = Field{Face, Center, Nothing}(grid)
        v = Field{Center, Face, Nothing}(grid)
        set!(h, FT[1 + 0.2cos(2pi*(i-0.5)/nx) + 0.1sin(2pi*(j-0.5)/ny)
                   for i in 1:nx, j in 1:ny, k in 1:1])
        set!(A, FT(0.95))
        set!(rho, FT(900))
        for f in (h, A, rho)
            fill_halo_regions!(f)
        end
        auxiliary.kernels._initialize_rhology!(fields, grid,
            rheology.ice_compressive_strength, rheology.ice_compaction_hardening, h, A, u, v)
        strength = Array(interior(fields.P))[:, :, 1]
        @test minimum(strength) > 0
        @test maximum(strength) > minimum(strength)
        output = ntuple(_ -> Oceananigans.Architectures.on_architecture(arch, zeros(FT, nx, ny)), 3)
        backend = KernelAbstractions.get_backend(output[1])
        for (regime, amplitude) in ((:rest, zero(FT)), (:subthreshold, FT(1e-7)), (:crossing, FT(1e-5)))
            set!(u, (x, y) -> amplitude * sin(2pi*x/side) * cos(2pi*y/side))
            set!(v, (x, y) -> amplitude * cos(2pi*x/side) * sin(2pi*y/side))
            fill_halo_regions!(u)
            fill_halo_regions!(v)
            for name in (:σ₁₁, :σ₂₂, :σ₁₂)
                fill!(getproperty(fields, name), 0)
            end
            auxiliary.kernels._viscosity_kernel!(fields, grid, rheology, u, v)
            auxiliary.kernels._stresses_kernel!(fields, grid, rheology, u, v, h, A, rho, FT(900))
            for name in (:σ₁₁, :σ₂₂, :σ₁₂)
                fill_halo_regions!(getproperty(fields, name))
            end
            pressure_and_force!(backend, (nx, ny))(output..., grid, rheology, fields; ndrange=(nx, ny))
            KernelAbstractions.synchronize(backend)
            raw = Array(interior(fields.Δ))[:, :, 1]
            viscosity = Array(interior(fields.ζᶜᶜᶜ))[:, :, 1]
            pressure, force_x, force_y = map(Array, output)
            floor = rheology.minimum_plastic_stress
            expected = strength .* raw ./ max.(raw, floor)
            @test all(isfinite, raw)
            @test all(isfinite, viscosity)
            @test all(isfinite, pressure)
            @test all(isfinite, force_x)
            @test all(isfinite, force_y)
            if regime == :rest
                @test all(iszero, raw)
                @test all(iszero, pressure)
                @test all(iszero, force_x)
                @test all(iszero, force_y)
            else
                @test any(>(zero(FT)), raw)
                @test any(!iszero, force_x) || any(!iszero, force_y)
            end
            @test all(isapprox.(pressure, expected; rtol=16eps(FT), atol=16eps(FT)*maximum(strength)))
            @test all(isapprox.(pressure, 2 .* viscosity .* raw; rtol=16eps(FT), atol=16eps(FT)*maximum(strength)))
            if regime == :subthreshold
                @test maximum(raw) < floor
                @test maximum(pressure ./ strength) < FT(0.5)
            elseif regime == :crossing
                @test maximum(raw) > floor
                @test any(raw .> floor)
                @test any(raw .< floor)
                @test maximum(pressure ./ strength) ≈ one(FT) rtol=16eps(FT)
            end
            println("O009_DEFORMING_CASE_COMPLETE device=$device precision=$FT regime=$regime max_raw=$(maximum(raw)) max_pressure_ratio=$(maximum(pressure ./ strength))")
        end
    end
end
println("O009_DEFORMING_NATIVE_PASS device=$device")

end # module SeaIceConsistentPressureTest

module ConservativeHumidityFloorTests
using ReadyESM, Test

const R = ReadyESM
const SW = R.SpeedyWeather

@testset "conservative humidity repair preserves small positive layers" begin
    for NF in (Float32, Float64)
        grid = SW.SpectralGrid(; NF, trunc=3, nlayers=3)
        model = SW.PrimitiveWetModel(grid)
        scheme = R.LayerConservativeHumidityHoleFilling(grid)
        humidity = zeros(NF, grid.grid, grid.nlayers)
        tiny = NF === Float32 ? NF(1e-8) : NF(1e-17)
        humidity.data[:, 1] .= tiny
        humidity.data[:, 2] .= NF(2e-4)
        humidity.data[1, 2] = -NF(1e-4)
        humidity.data[:, 3] .= -tiny
        weights = Float64.(Array(scheme.point_weights))
        before = vec(sum(Float64.(Array(humidity.data)) .* reshape(weights, :, 1); dims=1))

        SW.hole_filling!(humidity, scheme, model)
        after = vec(sum(Float64.(Array(humidity.data)) .* reshape(weights, :, 1); dims=1))
        @test all(==(tiny), Array(humidity.data[:, 1]))
        @test all(iszero, Array(humidity.data[:, 3]))
        @test minimum(Array(humidity.data)) >= 0
        @test isapprox(after[2], before[2]; rtol=5e-6, atol=1e-12)

        # A second repair pass sees an all-positive state and must be inert.
        repaired = copy(Array(humidity.data))
        SW.hole_filling!(humidity, scheme, model)
        @test Array(humidity.data) == repaired

        # Weighted products can underflow even while each grid value remains
        # a representable positive subnormal. Such a layer is preserved.
        subnormal = nextfloat(zero(NF))
        humidity.data[:, 1] .= subnormal
        SW.hole_filling!(humidity, scheme, model)
        @test all(==(subnormal), Array(humidity.data[:, 1]))
    end
end

end

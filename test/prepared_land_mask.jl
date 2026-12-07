@testset "Construction and initialization use the same coastal fractions" begin
    SW = ReadyESM.SpeedyWeather
    sg = SW.SpectralGrid(; NF=Float32, trunc=31, Grid=SW.RingGrids.FullGaussianGrid, nlayers=8)
    reference = SW.EarthLandSeaMask(sg)
    SW.load_mask!(reference)
    expected = copy(reference.mask.data)
    @test any(x -> 0 < x < 1, expected)

    source = SW.EarthLandSeaMask(sg)
    fill!(source.mask.data, 1f0)
    mask = ReadyESM._prepare_land_mask(source)
    @test mask.mask.data == expected
    model = SW.PrimitiveWetModel(sg; land_sea_mask=mask, dynamics_only=true)
    for _ in 1:2
        SW.initialize!(model.land_sea_mask, model)
        @test model.land_sea_mask.mask.data == expected
    end
end

module SurfaceRadiationTimingTests

using ReadyESM, Test, Dates
const R = ReadyESM
const O = R.Oceananigans

with(config; kwargs...) = R.ExperimentConfig(; merge(
    (; (key => getfield(config, key) for key in fieldnames(typeof(config)))...), (; kwargs...))...)
include("analytic_coupled_fixture.jl")

values_on_grid(field) = vec(Float64.(Array(O.interior(field))))
skin(earth) = values_on_grid(earth.interfaces.atmosphere_sea_ice_interface.temperature)
fluxes(state) = (values_on_grid(state.ℐꜜˢʷ), values_on_grid(state.ℐꜜˡʷ))

function initialized_case(dir)
    production = R.load_config(joinpath(R.PROJECT_ROOT, "config", "production.yml"); check_input_files=false)
    base = analytic_coupled_test_config(production; output_dir=dir)
    config = with(base; start_date=DateTime(1993, 1, 1), atmosphere_timestep_at_t31_minutes=3.75,
                  duration_days=900 / 86_400)
    earth = R.build_dynamic_esm(config; steps=1).model
    O.TimeSteppers.update_state!(earth)
    return earth
end

@testset "Surface skin uses this update's downward radiation" begin
    mktempdir() do dir
        reference = initialized_case(joinpath(dir, "reference"))
        disturbed = initialized_case(joinpath(dir, "disturbed"))
        ice = reference.sea_ice.model
        fraction = values_on_grid(ice.ice_concentration)
        thickness = values_on_grid(ice.ice_thickness)
        @test fraction == values_on_grid(disturbed.sea_ice.model.ice_concentration)
        @test thickness == values_on_grid(disturbed.sea_ice.model.ice_thickness)
        active = (fraction .>= 0.5) .& (thickness .> 0)
        @test any(active)
        @test skin(reference)[active] == skin(disturbed)[active]

        # Only change the old radiation buffer. A copy at net-flux assembly alone
        # leaves the final radiation correct but the intermediate skin solve wrong.
        ex = disturbed.interfaces.exchanger
        rad = ex.radiation.state
        initial = fluxes(reference.interfaces.exchanger.radiation.state)
        @test fluxes(rad) == initial
        rad.ℐꜜˢʷ .+= 100
        rad.ℐꜜˡʷ .+= 100
        for (changed, old) in zip(fluxes(rad), initial)
            @test all(>(99.9), changed[active] .- old[active])
        end
        O.TimeSteppers.update_state!(reference)
        O.TimeSteppers.update_state!(disturbed)
        expected, actual = skin(reference)[active], skin(disturbed)[active]
        @test all(isfinite, expected) && all(isfinite, actual)
        @test maximum(abs.(actual .- expected)) <= 1e-6
        @test fluxes(rad) == fluxes(reference.interfaces.exchanger.radiation.state)

        # Check both bands before the skin solve, even when one has no effect on
        # ice at this instant (e.g. shortwave at night).
        rad.ℐꜜˢʷ .+= 100
        rad.ℐꜜˡʷ .+= 100
        R.NumericalEarth.EarthSystemModels.interpolate_state!(
            ex.atmosphere, ex.grid, disturbed.atmosphere, disturbed)
        @test fluxes(rad) == fluxes(ex.atmosphere.state)
    end
end

end

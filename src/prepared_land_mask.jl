# Terrarium and the diagnostics need the fractional mask before the atmosphere
# is initialized. RingGrids 0.1.7 accumulates into its output, so loading the
# asset again into that field changes coastal fractions. Hand SpeedyWeather
# the already prepared field using its custom mask interface.
struct _PreparedLandMask{NF, G} <: SpeedyWeather.AbstractLandSeaMask
    mask::G
end

function _prepare_land_mask(source::SpeedyWeather.EarthLandSeaMask{NF, G}) where {NF, G}
    fill!(source.mask.data, zero(NF))
    SpeedyWeather.load_mask!(source)
    return _PreparedLandMask{NF, G}(source.mask)
end

SpeedyWeather.initialize!(::_PreparedLandMask, ::SpeedyWeather.PrimitiveEquation) = nothing

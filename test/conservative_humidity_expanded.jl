module ConservativeHumidityTests
using ReadyESM, Test
const R = ReadyESM
const S = R.SpeedyWeather
struct TestModel <: S.AbstractModel end

device = get(ENV,"READYESM_TEST_DEVICE","cpu")
device in ("cpu","gpu") || error("unknown humidity test device")
if device == "gpu"
    R.CUDA.functional() || error("CUDA unavailable")
    R.CUDA.allowscalar(false)
end
ondevice(x) = device == "gpu" ? R.CUDA.CuArray(x) : copy(x)

function repair(input,weights)
    q=ondevice(input)
    nf,nz=size(input)
    scheme=R.LayerConservativeHumidityHoleFilling(ondevice(weights),ondevice(zeros(eltype(input),nf,nz)),
        ondevice(zeros(eltype(input),1,nz)),ondevice(zeros(eltype(input),1,nz)),
        ondevice(zeros(eltype(input),1,nz)))
    S.hole_filling!((;data=q),scheme,TestModel())
    return Array(q),Array(scheme.layer_scale)
end

@testset "Conservative humidity on $device" begin
    for F in (Float32,Float64)
        weights=F[.125,.25,.375,.25]
        for magnitude in F.((1e-2,1e-5,1e-7,1e-8,1e-12,1e-20))
            input=reshape(magnitude .* F[1,2,3,4,0,1,2,3],4,2)
            result,scale=repair(input,weights)
            @test isequal(result,input)
            @test all(isone,scale)
        end
        # All-positive means can underflow. The scaling must still be one.
        input=fill(nextfloat(zero(F)),4,1)
        result,scale=repair(input,fill(F(.25),4))
        @test all(isone,scale)
        @test isequal(result,input)
        result,scale=repair(zeros(F,4,3),weights)
        @test all(iszero,result) && all(isfinite,scale)

        for magnitude in F.((1e-2,1e-7,1e-8,1e-12,1e-20))
            input=magnitude .* F[1 -4 0; -1 -2 0; 4 -1 0; -1 1 0]
            result,scale=repair(input,weights)
            @test all(isfinite,result) && all(>=(0),result)
            @test all(x->isfinite(x) && 0<=x<=1,scale)
            reference=vec(sum(Float64.(input).*Float64.(weights);dims=1))
            actual=vec(sum(Float64.(result).*Float64.(weights);dims=1))
            absolute_scale=vec(sum(abs.(Float64.(input)).*Float64.(weights);dims=1))
            for k in eachindex(reference)
                @test abs(actual[k]-max(reference[k],0.)) <= 8eps(F)*absolute_scale[k]
            end
            @test all(iszero,result[:,2:3])
            again,_=repair(result,weights)
            @test isequal(result,again)
        end

        # Above the old denominator floor, retain the old algebra exactly.
        input=F[.01 .02; -.001 .03; .03 .04; -.002 .05]
        weighted=input.*weights
        original=sum(weighted;dims=1)
        legacy=max.(input,zero(F))
        positive=sum(legacy.*weights;dims=1)
        legacy .*= max.(original,zero(F))./max.(positive,eps(F))
        result,_=repair(input,weights)
        # CPU sums use the same reduction as the method. GPU reduction order
        # can differ, so compare to a reference using its own captured sums.
        if device=="cpu"
            @test isequal(result,legacy)
        else
            @test result ≈ legacy rtol=8eps(F) atol=0
        end
    end

    # The published failure case: a positive Float32 layer must stay intact.
    for q0 in (1f-7,1f-8)
        input=fill(q0,4,1)
        repaired,_=repair(input,fill(.25f0,4))
        @test repaired==input
        legacy=input.*(q0/eps(Float32))
        @test all(legacy.<repaired)
    end
end
end
println("CONSERVATIVE_HUMIDITY_TEST_PASS")

module ConservativeHumidityExpandedNativeTests
using ReadyESM, Test
using ..ConservativeHumidityTests
const SW = ReadyESM.SpeedyWeather
@testset "Native humidity constructor on cpu" begin
    for F in (Float32, Float64)
        grid = SW.SpectralGrid(; NF=F, trunc=7, nlayers=3, architecture=SW.CPU())
        scheme = ReadyESM.LayerConservativeHumidityHoleFilling(grid)
        weights = Array(scheme.point_weights)
        @test all(>(0), weights)
        @test sum(Float64.(weights)) ≈ 1 rtol=4eps(F)
        input = fill(F(1e-8), grid.npoints, 3)
        input[:, 2] .= 0
        input[1:2:end, 3] .= -F(1e-9)
        q = copy(input)
        SW.hole_filling!((; data=q), scheme, ConservativeHumidityTests.TestModel())
        output = Array(q)
        @test output[:, 1] == input[:, 1]
        @test all(iszero, output[:, 2])
        @test all(>=(0), output)
        original = sum(Float64.(weights) .* Float64.(input[:, 3]))
        result = sum(Float64.(weights) .* Float64.(output[:, 3]))
        scale = sum(Float64.(weights) .* abs.(Float64.(input[:, 3])))
        @test abs(result - original) <= 16eps(F) * scale
        again = copy(output)
        SW.hole_filling!((; data=q), scheme, ConservativeHumidityTests.TestModel())
        @test Array(q) == again
    end
end

@testset "Rounded-mean policy at underflow and cancellation" begin
    for weights in (fill(0.25f0, 4), Float32[0.125, 0.25, 0.375, 0.25])
        input = reshape(nextfloat(0f0) .* Float32[1, -1, -1, -1], 4, 1)
        result, scale = ConservativeHumidityTests.repair(input, weights)
        @test all(isone, scale)
        @test result == max.(input, 0f0)
        before = sum(Float64.(input[:, 1]) .* Float64.(weights))
        after = sum(Float64.(result[:, 1]) .* Float64.(weights))
        @test before < 0 < after
        @test all(iszero, sum(input .* weights; dims=1))
    end
    weights = Float32[0.125, 0.25, 0.375, 0.25]
    input = reshape(Float32[2e-8, -1e-8, 2e-8, -3e-8], 4, 1)
    result, _ = ConservativeHumidityTests.repair(input, weights)
    before = sum(Float64.(input[:, 1]) .* Float64.(weights))
    after = sum(Float64.(result[:, 1]) .* Float64.(weights))
    absolute_scale = sum(abs.(Float64.(input[:, 1])) .* Float64.(weights))
    @test all(>=(0), result)
    @test abs(after - max(before, 0)) <= 8eps(Float32) * absolute_scale
end
println("O002_EXPANDED_CPU_PASS")
end # module ConservativeHumidityExpandedNativeTests

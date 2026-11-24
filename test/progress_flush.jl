using Logging
using ReadyESM
using Test

@testset "W6a line-flushed progress callback" begin
    calls = Ref(0)
    flushed = Ref(false)

    struct _FlushSpyIO <: IO
        buf::IOBuffer
        flushed::Base.RefValue{Bool}
    end
    Base.isopen(io::_FlushSpyIO) = isopen(io.buf)
    Base.write(io::_FlushSpyIO, x::UInt8) = write(io.buf, x)
    Base.unsafe_write(io::_FlushSpyIO, p::Ptr{UInt8}, n::UInt) = unsafe_write(io.buf, p, n)
    function Base.flush(io::_FlushSpyIO)
        io.flushed[] = true
        return nothing
    end

    spy = _FlushSpyIO(IOBuffer(), flushed)
    cb = ReadyESM._FlushingProgressCallback(sim -> begin
        calls[] += 1
        @info "progress tick" sim
    end)

    with_logger(ConsoleLogger(spy)) do
        cb(:mock_sim)
    end

    @test calls[] == 1
    @test flushed[]
    @test occursin("progress tick", String(take!(spy.buf)))

    # Redirected-file flush smoke: verify a single short line is visible on disk immediately
    # before closing the stream (without filling a 32 KiB block buffer).
    path, io = mktemp()
    try
        with_logger(ConsoleLogger(io)) do
            cb(:file_sim)
        end
        @test stat(path).size > 0
        @test occursin("progress tick", read(path, String))
    finally
        close(io)
        rm(path; force = true)
    end
    println("W6A_PROGRESS_FLUSH_UNIT_PASS")
end

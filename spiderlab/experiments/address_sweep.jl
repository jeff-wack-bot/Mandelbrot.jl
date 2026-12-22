# Parameter -> angled internal address (ParameterAddress.jl), tested against the forward
# direction (angle -> parameter):
#   roundtrip: every periodic angle θ < 1/2 with period ≤ PMAX: a random point inside the
#              component of θ (multiplier r e^{2πiα}, r ≤ 0.97) must give the address of θ
#   boundary:  the same with r = 0.999 (slow attraction, long Koebe chains)
#   deep:      families of angles with period up to 40 (BigFloat parameters)
#   grid:      a grid over [-2, 0.5] × [0, 1.25]: how many points are decided
# Usage: julia --project=spiderlab spiderlab/experiments/address_sweep.jl [roundtrip|boundary|deep|grid] [PMAX]
include(joinpath(@__DIR__, "..", "SpiderBench.jl")); using .SpiderBench
include(joinpath(@__DIR__, "..", "ParameterAddress.jl")); using .ParameterAddress
const PA = ParameterAddress
using Mandelbrot, Printf, Random
const M = Mandelbrot
const OUT = joinpath(@__DIR__, "..", "results")
what = isempty(ARGS) ? "roundtrip" : ARGS[1]
PMAX = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 9

sameaddress(a, b) = a !== nothing && b !== nothing && a.addr == b.addr && a.angles == b.angles

# a point of the component with center c0 and period p, with multiplier ρ (internal ray)
function interior_point(c0::Complex{BigFloat}, p, ρ)
    z = zero(c0); c = c0
    for t in 0.1:0.1:1.0
        z, c, ok = PA.interior_newton(z, c, p, t * Complex{BigFloat}(ρ))
        ok || return nothing
    end
    return c
end

function center_of(θ, p)
    r = M.spider_solve(Rational{Int}(θ); feet=BigFloat)
    c, ok = setprecision(() -> PA.nucleus_newton(Complex{BigFloat}(r.c), p), BigFloat, max(128, 3p + 64))
    return c
end

header = "angle,period,r,alpha,c,status,found_period,certified,match,found_angle,chain,time,reason"
function onecase(io, θ, p, r, α; bigc=false)
    c0 = center_of(θ, p)
    c = setprecision(() -> interior_point(c0, p, r * cispi(2α)), BigFloat, precision(real(c0)))
    c === nothing && (println(io, join([θ, p, r, α, "", "nopoint", 0, false, false, "", 0, 0, "\"\""], ",")); return nothing)
    cin = bigc ? c : ComplexF64(c)
    t = @elapsed res = parameter_address(cin)
    match = sameaddress(res.address, AngledInternalAddress(Rational{Int}(θ)))
    println(io, join(Any[θ, p, r, α, "\"$(ComplexF64(c))\"", res.status, res.period, res.certified, match,
                         res.angle === nothing ? "" : res.angle, res.chain, t, "\"$(res.reason)\""], ","))
    flush(io)
    (res.status !== :interior || !res.certified || !match) && println("FAIL ", θ, " ", res)
    return res
end

if what in ("roundtrip", "boundary")
    rng = MersenneTwister(7)
    open(joinpath(OUT, "address_$what.csv"), "w") do io
        println(io, header)
        for p in 2:PMAX
            n = 0; good = 0
            tp = @elapsed for θ in periodic_angles(p)
                r = what == "boundary" ? 0.999 : 0.97 * sqrt(rand(rng))
                res = onecase(io, θ, p, r, rand(rng))
                n += 1
                good += res !== nothing && res.certified && sameaddress(res.address, AngledInternalAddress(Rational{Int}(θ)))
            end
            @printf("p=%2d  %4d angles  %4d certified and equal  %.1fs\n", p, n, good, tp)
        end
    end
elseif what == "deep"
    rng = MersenneTwister(3)
    open(joinpath(OUT, "address_deep.csv"), "w") do io
        println(io, header)
        for fam in (:cusp, :tip, :approx16, :random), p in [10, 12, 16, 20, 24, 32, 40]
            θ = family(fam, p; rng=rng)
            θ > 1 // 2 && (θ = 1 - θ)
            t = @elapsed res = onecase(io, θ, p, 0.9, rand(rng); bigc=true)
            @printf("%-9s p=%2d %-8s certified=%-5s %s  %.1fs\n", fam, p, res === nothing ? "-" : res.status,
                    res !== nothing && res.certified, res === nothing ? "" : res.reason, t)
        end
    end
elseif what == "grid"
    open(joinpath(OUT, "address_grid.csv"), "w") do io
        println(io, "re,im,status,period,certified,angle,address,time,reason")
        counts = Dict{Tuple{Symbol,Bool},Int}()
        T = @elapsed for y in range(0, 1.25; length=51), x in range(-2, 0.5; length=101)
            t = @elapsed res = parameter_address(complex(x, y); pmax=200, maxiter=100_000)
            counts[(res.status, res.certified)] = get(counts, (res.status, res.certified), 0) + 1
            println(io, join(Any[x, y, res.status, res.period, res.certified, res.angle === nothing ? "" : res.angle,
                                 res.address === nothing ? "" : "\"$(join(PA.addressparts(res.address), " "))\"", t,
                                 "\"$(res.reason)\""], ","))
            flush(io)
        end
        println(counts, "  total time ", round(T, digits=1), "s")
    end
end

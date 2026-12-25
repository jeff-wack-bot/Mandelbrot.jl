using Mandelbrot
using Test

@testset "Mandelbrot.jl" begin

    @testset "Kneading Sequences" begin
        @test Mandelbrot.Sequence{Mandelbrot.KneadingSymbol{3}}(KneadingSequence(3 // 5)) == Mandelbrot.Sequence{Mandelbrot.KneadingSymbol{3}}(KneadingSequence(2 // 5))
    end

    @testset "Internal Addresses" begin
        @test Vector(InternalAddress(KneadingSequence(1 // 3))) == [1, 2]
        @test Vector(InternalAddress(KneadingSequence(1 // 7))) == [1, 3]
        @test length(leafvertices(HubbardTree(InternalAddress([1, 2])))) == 2

        H = HubbardTree(InternalAddress([1, 3]))
        @test length(leafvertices(H)) == 3
        @test length(branchvertices(H)) == 1
    end

    @testset "Angle round-trips" begin
        function roundtrip(theta)
            return BinaryExpansion(theta) in Mandelbrot.criticalanglesof(OrientedHubbardTree(AngledInternalAddress(theta)))
        end

        @test roundtrip(19 // 127)
        @test roundtrip(12 // 31)
        @test roundtrip(5 // 31)
        @test roundtrip(2 // 9)
        @test roundtrip(7 // 19)
        @test roundtrip(6 // 7)
        # primitive components in a 1/3-limb whose period is not a multiple of 3n
        # (orientcharacteristic used to find two equal arms here)
        @test roundtrip(103 // 255)
        @test roundtrip(151 // 255)
        @test roundtrip(430 // 1023)
        @test roundtrip(463 // 1023)
        @test roundtrip(197 // 341)
    end

    @testset "Orbit Portraits" begin
        # the examples in Milnor, Periodic orbits, external rays and the Mandelbrot set, §2
        P = OrbitPortrait(3 // 7)
        @test P == OrbitPortrait([[3 // 7, 4 // 7], [6 // 7, 1 // 7], [5 // 7, 2 // 7]])
        @test (P.period, P.valence, P.rayperiod) == (3, 2, 3) && isprimitive(P)
        P = OrbitPortrait(4 // 9)
        @test P == OrbitPortrait([[4 // 9, 5 // 9], [8 // 9, 1 // 9], [7 // 9, 2 // 9]])
        @test (P.period, P.valence, P.rayperiod) == (3, 2, 6) && !isprimitive(P)
        P = OrbitPortrait(12 // 31)
        @test P == OrbitPortrait([[11 // 31, 12 // 31], [22 // 31, 24 // 31], [13 // 31, 17 // 31], [26 // 31, 3 // 31], [21 // 31, 6 // 31]])
        @test characteristicarc(P) == (11 // 31, 12 // 31)
        @test OrbitPortrait(1 // 7) == OrbitPortrait([[1 // 7, 2 // 7, 4 // 7]])
        @test characteristicarc(OrbitPortrait(0 // 1)) == (0 // 1, 1 // 1)
        # both endpoints of the characteristic arc give the same portrait
        @test OrbitPortrait(1 // 5) == OrbitPortrait(4 // 15)
        @test OrbitPortrait(11 // 31)[1] == [11 // 31, 12 // 31]
        # the characteristic arcs are the pairs of Lavaurs' algorithm (periods 2 to 6)
        crosses((a, b), (c, d)) = (a < c < b) != (a < d < b)
        chords = Tuple{Rational{Int}, Rational{Int}}[]
        for k in 2:6
            unpaired = [j // (2^k - 1) for j in 1:(2^k - 2) if orbit(Mandelbrot.double, j // (2^k - 1)).period == k]
            while !isempty(unpaired)
                a = popfirst!(unpaired)
                b = popat!(unpaired, findfirst(b -> !any(ch -> crosses((a, b), ch), chords), unpaired))
                push!(chords, (a, b))
            end
        end
        @test all(ch -> characteristicarc(OrbitPortrait(ch[1])) == ch == characteristicarc(OrbitPortrait(ch[2])), chords)
        @test_throws ArgumentError OrbitPortrait(1 // 6)
        @test_throws ArgumentError OrbitPortrait([[3 // 7, 4 // 7], [1 // 7, 6 // 7]])
        @test_throws ArgumentError OrbitPortrait([[1 // 7, 2 // 7]])
    end

    @testset "Spiders" begin
        function lands(theta, z)
            return isapprox(parameter(theta, 1000), z; atol = 1.0e-12)
        end
        @test lands(1 // 3, -1.0 + 0.0im)
        @test lands(1 // 7, -0.12256116687665362 + 0.7448617666197442im)
        @test lands(2 // 7, -0.12256116687665362 + 0.7448617666197442im)
        @test lands(6 // 7, -0.12256116687665362 - 0.7448617666197442im)
        @test lands(3 // 7, -1.7548776662466927 + 0.0im)
        @test lands(1 // 15, 0.2822713907669139 + 0.5300606175785253im)
        @test lands(7 // 15, -1.9407998065294847 + 0.0im)
        @test lands(12 // 31, -1.2563679300681807 + 0.3803209634727225im)
        @test lands(19 // 127, 0.014895466603687646 + 0.8481487619084165im)
        @test lands(1 // 63, 0.38900684056977125 + 0.21585065087081912im)
        @test lands(1 // 2, -2.0 + 0.0im)
        @test lands(1 // 4, -0.22815549365396182 + 1.1151425080399373im)
        @test lands(1 // 6, 0.0 + 1.0im)
        @test lands(5 // 12, -1.5436890126920764 + 0.0im)
        @test lands(9 // 56, -0.10109636384562216 + 0.9562865108091415im)

        include("testspider.jl")
    end

    include("testdirectory.jl")

end

using Mandelbrot
using Test

@testset "Mandelbrot.jl" begin

    @testset "Kneading Sequences" begin
        @test KneadingSequence(3 // 5) == KneadingSequence(2 // 5)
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

        # Characteristic points whose arms are not all reached by the critical orbit points
        # c_{1+kn}; orientcharacteristic used to pick the same arm twice for these.
        @test roundtrip(103 // 255)
        @test roundtrip(104 // 255)
        @test roundtrip(430 // 1023)
        @test roundtrip(431 // 1023)
        @test roundtrip(463 // 1023)
    end

    @testset "Angles of branch points" begin
        # A ray of angle φ lands at the point whose itinerary is the kneading itinerary of φ,
        # unless the orbit of φ meets θ (then the itinerary has a star where it meets θ/2 or
        # (θ+1)/2). So every other angle allanglesof gives a branch point must have its itinerary,
        # and a branch point with q arms has q distinct angles.
        function anglesland(theta)
            orb = orbit(Mandelbrot.double, theta).items
            for (v, angles) in Mandelbrot.allanglesof(theta)
                length(angles) >= 3 || continue
                allunique(angles) || return false
                for phi in Rational.(angles)
                    phiorbit = orbit(Mandelbrot.double, phi)
                    any(in(orb), phiorbit.items) && continue
                    Mandelbrot.thetaitinerary(theta, phiorbit, 2) == v || return false
                end
            end
            return true
        end
        @test all(anglesland(k // (2^p - 1)) for p in 3:7 for k in 1:(2^p - 2))
        @test anglesland(3 // 11)
        @test anglesland(103 // 255)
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
    end

end

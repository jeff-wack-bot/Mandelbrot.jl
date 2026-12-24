# Infinite sequences and addresses, numerics, certificates and the directory (src/directory.jl).
const MB = Mandelbrot

@testset "Lazy sequences" begin
    S = LazySequence{Int}(n -> n^2, Val(:index))
    @test S[1:4] == [1, 4, 9, 16]
    @test prefix(MB.shift(S), 2) == [4, 9]
    P = LazyBinaryExpansion([0, 1, 1])
    @test isdetermined(P, 3) && !isdetermined(P, 4)
    @test_throws NotDetermined P[4]
    @test knownlength(P, 10) == 3
    @test MB.guessperiodic([1, 2, 3, 2, 3, 2, 3, 2, 3]) == Sequence{Int}([1, 2, 3], 1)
    @test Rational(BinaryExpansion(big(1) // (big(2)^70 - 1))) == big(1) // (big(2)^70 - 1)
end

@testset "Infinite addresses" begin
    # the periodic address code agrees with the original implementation
    for p in 2:8, k in 1:(2^p - 2)
        θ = k // (2^p - 1)
        MB.period(θ) == p || continue
        A = AngledInternalAddress(θ); B = MB.AngledInternalAddress_reference(θ)
        @test A.addr == B.addr && A.angles == B.angles
    end
    A = AngledInternalAddress(1 // 6)
    @test A isa InfiniteAngledInternalAddress
    @test A.addr[1:5] == [1, 3, 5, 7, 9] && A.angles[1:3] == [1 // 3, 1 // 2, 1 // 2]
    @test truncate(A, 2).addr == [1, 3] && truncate(A, 2).angles == [1 // 3]
    @test InternalAddress(KneadingSequence(1 // 4)) isa InfiniteInternalAddress
    # the three angles of the Misiurewicz point of 9/56 have one address; conjugates differ
    @test all(AngledInternalAddress(9 // 56)[k] == AngledInternalAddress(15 // 56)[k] for k in 1:20)
    @test AngledInternalAddress(41 // 56).angles[1] == 2 // 3
    # Thue–Morse: the angle of the Feigenbaum point
    tm = LazyBinaryExpansion(n -> count_ones(n - 1) % 2)
    F = AngledInternalAddress(tm)
    @test F.addr[1:8] == [2^k for k in 0:7] && all(==(1 // 2), F.angles[1:7])
    G = InfiniteAngledInternalAddress(k -> (2^(k - 1), 1 // 2))
    @test isconsistent(G, 10)
    @test !isconsistent(InfiniteAngledInternalAddress(k -> (2^(k - 1), 1 // 3)), 3)
    # Misiurewicz Hubbard trees give back the angles (with the same address)
    for θ in (1 // 6, 1 // 4, 9 // 56, 41 // 56, 1 // 10, 5 // 12, 23 // 112)
        A = AngledInternalAddress(θ)
        for φ in Rational.(criticalanglesof(A))
            B = AngledInternalAddress(φ)
            @test B.kneading == A.kneading && all(B[k] == A[k] for k in 1:20)
        end
    end
end

@testset "Numerics and certificates" begin
    R = advance!(ParameterRay(1 // 7; prec = 128), 12)
    c, ok = nucleus(R.c, 3; prec = 128)
    @test ok && abs(c - (-0.12256116687665362 + 0.7448617666197442im)) < 1e-15
    k = koebe_certify(c, 3)
    @test k.ok && k.err < 1e-30
    c, ok = misiurewicz(advance!(ParameterRay(1 // 6; prec = 128), 24).c, 2, 2; prec = 128)
    @test ok && abs(c - im) < 1e-30
    @test certify_misiurewicz(c, 2, 2).ok
    @test !certify_misiurewicz(c, 1, 2).ok
    @test certify_escape(0.3 + 0im) > 0 && certify_escape(-1.0 + 0im) == 0
    cr, zr, ok = interior_point(complex(big(0.0)), 1, setprecision(() -> cispi(big(2) / 3), BigFloat, 128); prec = 128)
    @test ok && certify_multiplier_point(zr, cr, 1, 1 // 3; prec = 128).ok
end

@testset "Directory: locate" begin
    L = locate(1 // 7)
    @test L.kind == :center && L.certified && L.identity == :certified && L.radius < 1e-30
    @test abs(L.c - (-0.12256116687665362 + 0.7448617666197442im)) < 1e-15
    L = locate(1 // 6)
    @test L.kind == :misiurewicz && L.certified && L.identity == :verified && abs(L.c - im) < 1e-30
    L = locate(AngledInternalAddress(13 // 31))
    @test L.kind == :center && sort(L.angles) == [13 // 31, 18 // 31]
    @test_throws ArgumentError validate(AngledInternalAddress([1, 2, 4, 5], Rational[1 // 2, 1 // 2, 2 // 3]))
    R = root(AngledInternalAddress(1 // 7))
    @test R.kind == :root && R.certified && abs(R.c - (-0.125 + 0.649519052838329im)) < 1e-14
    R = root(3 // 7)
    @test R.certified && abs(R.c + 1.75) < 1e-30
    L = locate(InfiniteAngledInternalAddress(k -> k == 1 ? (1, 1 // 3) : (2k - 1, 1 // 2)))
    @test L.kind == :misiurewicz && abs(L.c - im) < 1e-25
    L = locate(InfiniteAngledInternalAddress(k -> (2^(k - 1), 1 // 2)); digits = 10)
    @test L.kind == :approximate && abs(L.c + 1.4011551890920506) < 1e-9
end

@testset "Directory: identify" begin
    I = identify(0.3 + 0im)
    @test I.kind == :exterior && I.certified
    I = identify(-0.122 + 0.744im)
    @test I.kind == :interior && I.certified && I.address.addr == [1, 3] && I.address.angles == [1 // 3]
    I = identify(complex(big(0.0), big(1.0)))
    @test I.kind == :misiurewicz && 1 // 6 in I.angles
    I = identify(-0.75 + 0im)
    @test I.kind == :boundary && I.certified && I.period == 1
end

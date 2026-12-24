module Mandelbrot

export AngledInternalAddress,
    OrientedHubbardTree,
    leafvertices,
    edgevertices,
    branchvertices,
    EmbeddedHubbardTree,
    parameter,
    orbit,
    characteristicset,
    criticalanglesof

using Arblib
using Printf
using IterTools,
    Primes

include("Sequences.jl")
export Sequence, shift, prepend

include("KneadingSequence.jl")
export BinaryExpansion, KneadingSequence

include("OrbitPortraits.jl")
export OrbitPortrait, characteristicarc, isprimitive

include("InternalAddress.jl")
export InternalAddress

include("InfiniteAddress.jl")
export LazySequence, AbstractSequence, NotDetermined, prefix, isdetermined, knownlength,
    LazyBinaryExpansion, InfiniteInternalAddress, InfiniteAngledInternalAddress, isconsistent

include("Graphs.jl")
include("HubbardTrees.jl")
export HubbardTree

include("orienttrees.jl")
include("dynamicrays.jl")
include("embedtrees.jl")


include("spiderfuncs.jl")
include("spidermap.jl")

include("numerics.jl")
export ParameterRay, advance!, nucleus, misiurewicz, interior_point, exray_out, dynamic_ray,
    angletype, size_estimate, find_attracting_cycle

include("certify/KoebeCertificate.jl")
include("certify/SpiderCertificate.jl")
include("certify/Certificates.jl")
using .KoebeCertificate, .SpiderCertificate, .Certificates
export koebe_certify, certify_identity, certify_escape, certify_misiurewicz, certify_multiplier_point

include("identify.jl")
export parameter_address, AddressResult

include("directory.jl")
export locate, root, Location, validate, identify, Identification

end

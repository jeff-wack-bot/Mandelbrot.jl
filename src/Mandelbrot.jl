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

end

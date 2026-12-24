# Moved into the package: src/certify/SpiderCertificate.jl (Mandelbrot.SpiderCertificate).
# This shim keeps the spiderlab experiments that `include` this file working.
module SpiderCertificate
using Mandelbrot
using Mandelbrot.SpiderCertificate: certify_identity, IdentityResult
export certify_identity, IdentityResult
end

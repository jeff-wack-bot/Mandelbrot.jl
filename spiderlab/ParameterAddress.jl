# Moved into the package: src/identify.jl (Mandelbrot.parameter_address) with the numerics in
# src/numerics.jl. This shim keeps spiderlab/experiments/address_sweep.jl working.
module ParameterAddress
using Mandelbrot
using Mandelbrot: parameter_address, AddressResult, certify_escape, find_attracting_cycle, exray_out,
    chain_to_center, root_angle_candidates, each_root_angle
const escape_certificate = certify_escape
export parameter_address, AddressResult, escape_certificate, find_attracting_cycle,
       exray_out, chain_to_center, root_angle_candidates, each_root_angle
end

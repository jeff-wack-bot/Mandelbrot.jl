# spiderlab — testing, benchmarking and profiling the spider algorithm

A separate Julia environment (it `dev`s the package in `..`) used to produce
[REPORT.md](REPORT.md).

```
julia --project=spiderlab -e 'using Pkg; Pkg.instantiate()'
```

| file | purpose |
|---|---|
| `LegacySpider.jl` | verbatim copy of the spider implementation at upstream `619df42`, wrapped in a module. `LegacySpider.FIX_GETINDEX[] = true` switches on the corrected `Sequence` indexing. |
| `UpgradeSpider.jl` | verbatim copy of `src/spidermap.jl` at `38caca9` (shoulder-first: legs lifted from the shoulder, feet follow the legs, metric refinement), wrapped in a module. `run_new(θ; mod=UpgradeSpider)` runs it. |
| `GroundTruth.jl` | independent reference values: parameter-ray tracing (`exray_in`) + Newton for the nucleus / Misiurewicz point, all in BigFloat. Shares no code with the spider. |
| `SpiderBench.jl` | harness: angle families (`periodic_angles`, `preperiodic_angles`, `family`), runners `run_legacy` / `run_new` (time, bytes, points, iterations), classification against the ground truth, CSV I/O. |
| `analyze.jl` | `summarize(rows, key)` tables. |
| `figures.jl` | renders `figures/*.png` from `results/*.csv`. |
| `experiments/sweep_small.jl` | every periodic angle with period ≤ 10 and every preperiodic angle with denominator ≤ 64, all implementations. |
| `experiments/scaling.jl` | families × period up to 64: legacy, Float64, BigFloat feet, BigFloat feet+legs. |
| `experiments/history_ablation.jl` | error / point-count histories; refinement and pruning ablation. |
| `experiments/certify_soundness*.jl` | adversarial test of `certify`: every wrong nucleus / Misiurewicz point offered as a candidate. |
| `experiments/compare_feetfirst.jl` | feet-first (current) vs shoulder-first: `sweep` (as `sweep_small`, plus the no-refinement ablation), `scaling` (families × period, Float64 and BigFloat feet), `timing`. |
| `experiments/lift_correctness.jl` | per-step check of the lifting: every step of both implementations is compared with one step of the unrefined, unpruned map applied to the same spider with its legs densified (pieces < 1e-3 of their distance to 0). |
| `experiments/profile.jl` | BenchmarkTools + Profile of `spider_map`. |
| `KoebeCertificate.jl` | `koebe_certify(c̃, p)`: proves (Arb ball arithmetic) that c̃ is in a hyperbolic component of exact period p, with a disk inside it and a bound on the distance to its center. Proofs in `writeup/koebe_certificate.tex`. |
| `SpiderCertificate.jl` | `certify_identity(θ, S, c̃, E)`: proves that the certified center is c(θ), from one step of the spider map. |
| `ParameterAddress.jl` | `parameter_address(c)`: the reverse direction. Decides c ∉ M (certified escape) or c in a hyperbolic component (certified attracting cycle), walks to the center along the internal ray with a chain of Koebe disks, guesses a root angle by tracing rays outwards (`exray_out`) and proves it with `certify_identity`; returns the angled internal address. |
| `experiments/koebe_sweep.jl`, `experiments/identity_sweep.jl` | tests of the two certificates. |
| `experiments/address_sweep.jl` | tests of `parameter_address`: `roundtrip` / `boundary` (a random point in every component of period ≤ 10, against the forward direction), `deep` (families up to period 40), `grid`. |

Status classes used everywhere: **ok** (|c − c_ref| ≤ 1e-10·max(1,|c|) and inside the right
component), **inaccurate** (right component, error above 1e-10), **unresolved** (as accurate
as Float64 allows, but the component is smaller than that), **wrong** (another component /
point), **nan**, **exception**.

All runs in REPORT.md were done on a Raspberry Pi 5 (4 × Cortex-A76, 16 GB), Julia 1.13.1,
single-threaded.

# Four-window Pearson determinants and the irrationality measure of ζ(3)

Morley Davidson and Aravind Raja · Numerical supplement

This archive contains the rational data and programs for the bound
μ(ζ(3)) < 4.612066287644. The determinant has windows
(322, 1242, 1587, 6186) / 12800, dimension ratio 12132 / 12800,
and real comparison interval [0, (44319/50000)²].

## Check the published inequality

From the extracted directory run

    python3 verify.py

Python 3.10 or later with its standard library is sufficient. The program
checks the file digests and consistency of the inputs, proves the contour
height condition by rational Bernstein subdivision, checks the two real-axis
guards, and combines the stored directed endpoints by rational arithmetic.
The exact quotient printed by this check is
2195077693811213842809 / 475942355748883155200.

## Regenerate all four numerical inputs

Use Python 3.10+, Node.js 18+, and a C++17 compiler with GMP and MPFR.
The contour code uses IEEE 754 binary64 arithmetic with gradual underflow,
rounding to nearest, and fused contraction disabled. The interval routines
expand the binary endpoints with `nextafter` and use MPFR for elementary
functions. The example commands assume a Unix shell and an ordinary
x86-64 Linux compiler configuration. Run the following in the extracted
directory.

    mkdir -p regenerated
    node work/prime.js three/prime-input.json > regenerated/cubic-prime.json
    c++ -O3 -std=c++17 work/period_covariance.cpp -o regenerated/prime_tail
    regenerated/prime_tail 12800 3600 256 512 12132 3 322 1242 1587 6186 > regenerated/cubic-cov.json
    python3 replay_physical.py > regenerated/cubic-physical.json
    c++ -O3 -std=c++17 -ffp-contract=off three/verify_graph.cpp -lmpfr -lgmp -o regenerated/contour
    regenerated/contour three/witness.txt > regenerated/cubic-spectral.json
    python3 verify.py --compare regenerated

On GNU/Linux installations with the MPFR 6 runtime and without its
development symlink, replace `-lmpfr` by `-l:libmpfr.so.6`. A compatible
MPFR ABI header is supplied. The final command compares the four results
with the archived outputs. It skips the elapsed-seconds field of the prime
program. The contour program also writes subdivision diagnostics to stderr.

## How the files correspond to the paper

| Files | Mathematical quantity |
| --- | --- |
| `three/prime-input.json`, `work/prime.js`, `three/prime.json` | Outer prime integral, finite prime chambers and leading term of the improper integral |
| `work/period_covariance.cpp`, `three/cov.json` | Integrated periodic remainder substituted for the preliminary tail recorded in `prime.json` |
| `replay_physical.py`, `work/decimal_rate.py`, `work/hard_energy.py`, `three/physical.json` | Lower bound for the decay on the real interval and the real parts of the endpoint guards |
| `three/witness.txt`, `three/verify_graph.cpp`, `three/graph_kernel.hpp`, `three/interval.hpp`, `three/mpfr_abi.hpp`, `three/spectral.json` | Contour field, Green energy and the charge contribution to the endpoint guards |
| `verify.py` | Exact combination of these inequalities and comparison with the bound in Theorem 1.1 |

Most lines of `three/witness.txt` specify a rational number by its numerator
and denominator. The final 127 pairs are the coefficients of the contour
density in increasing cosine order. The eight harmonics above the real
endpoint specify the curve. The paper describes the separate Lean
development for the earlier sixteen-slit bound.

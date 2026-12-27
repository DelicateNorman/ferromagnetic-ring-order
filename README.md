# Singlet and triplet minima on a spin-1/2 ferromagnetic cycle

[Note for review](proof.pdf) · [Text](proof.md) · [Recorded run](results.txt)

[Heson, Starr and Thornton, Conjecture 2.1](https://arxiv.org/abs/2307.12773v5) asks about all even lengths. The Hamiltonian is a sum of nearest-neighbor singlet projectors, including the closing bond. The question compares minima at total spins zero and one, not the two magnetic sectors.

The note gives separations through length 20 with integer tests, a proof of the leading energy profile, a heat estimate for the first Fourier pair and a one-sided bound on the splitting. A one-sided variational upper bound does not imply its sign. We have no general proof for even lengths beyond the certified range.

### Rebuild and check

Use a Linux C++17 compiler with OpenMP, Python 3.10+, NumPy, SciPy and python-flint. Tested with NumPy 2.5.5, SciPy 1.18.1 and python-flint 0.9.0. Run from this directory with assertions enabled. The largest blocks use substantial dense workspace; allow several GB of RAM. Thread counts can be reduced.

```
g++ -std=c++17 -Wall -Wextra -O3 -march=native -fopenmp -fPIC -shared gram.cpp -o .gram.so
OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=6 python3 -B ring.py
python3 -B table.py
```

For a quick check, pass e.g. `6 8 10` to ring.py. No arguments means all eight lengths. For each length require its final PASS line and a successful exit. The program builds a trial vector and triangular factors and verifies immediately; no solver-supplied eigenvalue or rounded bound is accepted on trust. The final two printed floating columns of interest are for convenience. The proof tests use integers, with Arb enclosures for the phase and size multipliers. See §§12–16.

The included run records the singlet dimension, numerator and denominator of the trial quotient; each triplet row gives length, momentum, dimension, integer residual and a displayed lower estimate. The table script checks the recorded integer values against both manuscript tables. It does not replace the matrix calculation. It also accepts a path to a fresh complete run log. Rounding of trial vectors or factors can vary by solver and platform; the thresholds in §12, rather than identical run output, are the goal.

### Additional checks

```
OPENBLAS_NUM_THREADS=1 python3 -B direct.py
OPENBLAS_NUM_THREADS=1 python3 -B controls.py
```

The first builds local singlet overlaps on all magnetic words without momentum or bit-complement reduction, checks residuals in the original Hamiltonian and verifies the commutator normalization numerically through length 16. It prints length, the two energies, the raising-operator weight divided by length squared and the single-mode excess. The controls require the compiled library and test two false thresholds and a corrupted factor.

The analytic arguments require expert review. The evidence for the finite inequalities is separate from the large-ring arguments and does not use a fit in inverse length. References in the note point to the source versions used.

[54 selected development records](development.jsonl) include [17 research checks](trace.jsonl), public progress excerpts, draft sections and technical program construction. The section drafts reconstruct the manuscript. These are archival excerpts, not a full transcript. Use the final programs for verification.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers including supervision and computing resources, 50% each. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, mathematical derivation, software, writing and verification. Text and data CC BY 4.0, code Apache-2.0.

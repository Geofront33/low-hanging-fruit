# Computational supplement

**Ruixin Wang, A weighted height bound and a question of Nair and Shorey on odd double factorials**

This supplement verifies the numerical inequalities in Sections 2–5 and the finite exclusions of Sections 6–8. It also enumerates the factorizations in the small range. The local proof and the application of the absolute spectral height theorem are mathematical arguments in the paper.

## Run the checks

Use a POSIX shell, Python 3.10 or later, a 64-bit LP64 build of GCC or Clang with C++17 support, and GMP with its C++ library and headers. No Python packages, network access or lattice reduction are needed to verify the supplied files.

Run these commands from this directory.

```sh
sh verify.sh > run.txt
diff -u expected.txt run.txt
```

Check that both commands exit with status zero. The [reference transcript](expected.txt) records the output from a successful run. The verifier never reads that transcript. The final lines give the numbers of checked leaves and enumerated half sums. Failures in any stage, including a worker process, give a nonzero exit status.

The driver compiles the signed residue test in a temporary directory and removes it on exit. It accepts the environment variables `PYTHON`, `CXX`, `CXXFLAGS`, `GMP_PREFIX` and `JOBS`. The default is four workers for the signed sums. Set `JOBS=1` for a serial run, or choose any integer through 32. The final counts are independent of the worker count. The optional `GMP_PREFIX` should contain `include/gmpxx.h` and the GMP libraries under `lib`.

The reference environment was macOS on Apple silicon with Python 3.13.0, Apple Clang 21.0.0 and GMP 6.3.0. The four-worker run took about two minutes. Timing depends on hardware and compiler settings.

## How the checks fit together

| Manuscript | Files | What is recomputed |
|---|---|---|
| Theorem 1.2 and Sections 2–4, 9.1 | [common.py](common.py), [bounds.py](bounds.py), [spectral.py](spectral.py) | Rational enclosures, 49 polynomial pairs, all 71 prime-power contacts, stability, local margins, tail slope and the constant in (4.4) |
| Sections 5.1–5.2, 5.4–5.6 | [cutoffs.py](cutoffs.py), [heights.py](heights.py) | Small integer inequalities, analytic endpoints, prime sieve, additive size functions, maxima of the weighted heights and the two-term comparison |
| Section 5.7 | [comparison.py](comparison.py) | Two-sided bounds for the local coefficients at multiplicity 12 in Ju's comparison D and Theorem 1.2 |
| Section 6.1 | [congruences.py](congruences.py) | Exact reconstruction of the odd integer from residues and rounded circular distance tests |
| Section 6.2 | [dual.py](dual.py) | Coverage by consecutive odd-index intervals, prime powers, all rows, upward error bounds in units of $2^{-128}$ and ranks modulo $2147483647$ |
| Sections 6.3 and 7.2 | [blocks.py](blocks.py) | Exact searches for the shorter blocks and 1,932 intervals checked with 112-bit residues |
| Section 7.1 | [support.py](support.py) | Coefficients of additive inequalities checked on every permitted double factorial |
| Section 7.3 | [middle.py](middle.py), [signs.cpp](signs.cpp) | Root intervals, both subtrees at each integer cut, all 13,853 leaf bounds and the signed 64-bit residue tests |
| Section 7.4 | [small.py](small.py) | Small smooth blocks, bisection, the two pairs surviving the largest-prime test, and complete factorizations with repetitions allowed |

The order of execution is shown in [verify.sh](verify.sh). The Python checks use explicit exceptions, so optimization cannot disable them. A direct search with moduli $3,5,7$ tests both odd and even lower endpoints and recovers $x=63$ at the upper endpoint $y=32$ for $x<64$. The C++ program uses unsigned 64-bit arithmetic for addition on the circle, GMP for products and division, and an exhaustive self-test on short sign lists. It tests both ends of a closed circular interval and values one unit beyond them. Equality counts as a possible hit.

### The comparison in Section 5.6

Run `python3 -B heights.py` from this directory to reproduce the table. At $A=55079$ the example multiplies the odd integers through $A$ and the primes through $A$ separately. It checks $6\mid P_A$ and $R=P_A>2$, the range in [equation (1.2) of Chim, Nair and Shorey](https://hrj.episciences.org/5117/pdf#page=1). The bit lengths of $A!!$, $P_A^3$ and $P_A^7$ check the size requirement, the cubic comparison and the conditional comparison using Baker's hypothesis. The effective $abc$ threshold is left in symbolic form.

For the two spectral bounds the program keeps the primes $5\le p\le A$ and the rounding convention fixed. With the common denominator $1000\cdot1024$, the only change is from the constant weight $w_1$ to $w_{v_p(A!!)}$. The earlier line marked `coarse` in the output refers to the separate cycle bound (5.4), which includes 3 and uses $2.85$ as a uniform majorant.

The additional check $224810<237166<3\log_2P_A$ places the entire interval left by the fixed weight below the threshold in [Ju's Lemma 5.2](https://hexagonmath.org/pdf/2612.03879v1#page=9).

### The local calculation in Section 5.7

Run `python3 -B comparison.py` from this directory. The script checks that $2221$ is prime and $v_{2221}(55079!!)=12$. It then computes the two coefficients at exactly $m=12$. A hypothetical solution would only give the lower bound $m\ge12$.

The script uses the intervals in [Ju's Table 3, row D](https://hexagonmath.org/pdf/2612.03879v1#page=12) and the intervals from [spectral.py](spectral.py). It integrates both orderings with rational breakpoints and encloses each logarithm from both sides. It also checks the two-layer calculation against the general integration routine. The calculation uses the local expressions entering [Ju's equation (6.1)](https://hexagonmath.org/pdf/2612.03879v1#page=13) before the simplification in (6.2).

This comparison illustrates the effect of the two choices of parameters. The proof and finite searches use only the coefficients derived in Sections 2–4.

## Data formats

All three inputs are ASCII text and can be read as untrusted suggestions. No prime factorization, inverse, asserted rank or asserted nonexistence of a candidate is read from the data.

### Integer multipliers

[dual2.txt](data/dual2.txt) contains 52 consecutive intervals for $k=2$ and [dual3.txt](data/dual3.txt) contains 39 for $k=3$. Each record starts with one line `a b d` followed by exactly $d$ lines, each containing a signed decimal integer $m$. The interval consists of the odd indices from $a$ through $b$. The powers used in Lemma 6.1 are the powers of the first $d$ odd primes in $a!!$.

The full matrix is reconstructed by rounding $mb_i/q_i$ to the nearest integer. Each row must satisfy (6.3), and modular elimination must find a pivot in every column. The interval endpoints are checked from the first required index to the last.

### Binary subdivisions

Each line of [splits.txt](data/splits.txt) has a header `Y U m` and one tree in prefix order. A token `L` is a leaf. A token `i,t` is followed by two trees. The first imposes $v_{p_i}(F)<t$, the second $v_{p_i}(F)\ge t$. Prime indices start at $p_0=3$. For example, `0,30 L L` divides the possible 3-adic valuations into at most 29 and at least 30.

The verifier independently reconstructs the sequence of headers. At each leaf it derives the bounds from (7.2) and (7.3) and passes $U$ and 40 exponents to the C++ checker. All cuts, children and remaining tokens are checked. Every line is assigned to exactly one worker. Each worker reads the full stream and checks its own row count. The 3,599 roots and 10,254 cuts produce 13,853 leaves.

## Optional regeneration

[rebuild.py](rebuild.py) can reconstruct the three inputs using the interval endpoints and search parameters in its source. It reads none of the supplied data. To keep the original distribution intact, use a fresh directory for the outputs. The two multiplier searches require `python-flint`. The reference reconstruction used `python-flint 0.9.0` with FLINT 3.6.0.

```sh
out=$(mktemp -d)
for name in splits dual2 dual3
do
    python3 -B rebuild.py "$name" > "$out/$name.txt" || exit 1
    cmp "data/$name.txt" "$out/$name.txt" || exit 1
done
```

For the split search the program scores a valuation vector by the largest lower bound for $\log_2 Q-U-d-16$ over prefixes. It tries eight thresholds per eligible valuation, giving greater weight to the weaker child. Only the resulting splits enter the verification.

For the multiplier searches, let $M=2^h$ and round the fractions $M(b_i\bmod q_i)/q_i$ to integers $w_i$. For $k=3$ use $h=8d$ and reduce the lattice with rows $M e_i$ for the first $d-1$ coordinates and last row $(w_1,\ldots,w_{d-1},d)$. The last coordinates of the reduced rows divided by $d$ are the multipliers.

For $k=2$ use $h=\lfloor21d/2\rfloor$. Reduce the basis with rows $\lfloor\sqrt d\rfloor e_i+w_i e_d$ for $1\le i<d$ and last row $M e_d$. Take its inverse transpose and multiply the last column by $M$ to obtain a multiplier column. Apply a second reduction to a scaled, truncated approximation of the dual basis, carrying the exact multiplier column through those row operations.

The reference reconstruction produced byte-for-byte copies of the three files. Other versions of LLL may return different bases. A different set of witnesses must pass the original verifier in a separate copy of this directory.

## Attribution

Parts of [bounds.py](bounds.py) and [spectral.py](spectral.py) adapt [Quanxi Ju's verification code](https://github.com/fbhou/abc-cubic-certificate/tree/418a0ec9aee99c337aabee998c940bcd925df7c5). The [MIT notice](LICENSE-Ju.txt) is included. OpenAI Codex assisted in developing the algorithms, writing the programs and carrying out the calculations.

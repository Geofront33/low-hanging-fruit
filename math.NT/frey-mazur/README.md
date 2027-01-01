# A Frey–Mazur bound over ℚ via Arithmetic Tensor Geometry

**Ruixin Wang** · 2027-01-01 · Research preprint · v4

[Paper (PDF)](paper.pdf) · [LaTeX source](src/main.tex) · [Numerical supplement and full source](https://github.com/Geofront33/low-hanging-fruit/releases/download/frey-mazur-v4/Frey-Mazur-v4.zip) · [Release files and checksums](https://github.com/Geofront33/low-hanging-fruit/releases/tag/frey-mazur-v4) · [Hexagon record](https://hexagonmath.org/abs/2612.05154)

## The question and the result

Can one recover the rational isogeny class of an elliptic curve from a single torsion representation? The Frey–Mazur conjecture asks for a bound independent of the two curves. See the [introduction and references](paper.pdf#page=1) for the formulation and previous results.

Theorem A gives the following bound. Let $E,F$ be elliptic curves over $\mathbb{Q}$ and let $p\ge 211$ be prime. Every Galois-equivariant isomorphism $E[p]\to F[p]$ is induced by an isogeny over $\mathbb{Q}$. This includes both square classes of the Weil multiplier.

Theorem B treats descent at smaller primes, including the exceptions at eleven. Corollary C gives strong Serre uniformity over $\mathbb{Q}$ for $p>37$. The [guide on page 7](paper.pdf#page=7) locates the arguments for the three statements.

## How to check the computation

Download the full [verification archive](https://github.com/Geofront33/low-hanging-fruit/releases/download/frey-mazur-v4/Frey-Mazur-v4.zip) (1,923,791,747 bytes) from the release. The automatically generated GitHub source archives omit the large verification inputs.

The SHA-256 digest of `Frey-Mazur-v4.zip` is

```text
e3e949be06b018266a49f22f98b7d0dfe237c34eadc9368282c849c5d870276f
```

Extract the archive and open `Frey-Mazur-v4/README.md`. The guide in `docs/verification.md` connects the finite assertions to their inputs and tests. Four worked examples appear in `docs/examples.md`. With CPython 3.13, Clang and the packages in `requirements.txt` installed as described in the archive, run the following command from `Frey-Mazur-v4/` with a fresh output directory.

```sh
python3 -Bu replay.py ../fm-verify all
```

The full serial verification took 11 hours 52 minutes on the reference machine. The square multiplier at 239 accounts for most of that time. Measurements and separate checks are in `evidence/`. The computations address the finite assertions. The reductions and the external theorems cited in the paper require mathematical review.

## Source and provenance

The paper can be built from [src/main.tex](src/main.tex) with pdfLaTeX. The PDF in this directory was built with Tectonic. Page breaks can differ between engines. The numbered statements and equations agree.

OpenAI Codex (GPT-6) was used extensively in the research, the verification programs and the writing. The manuscript includes a statement on the use of artificial intelligence. The arguments have not been formally verified.

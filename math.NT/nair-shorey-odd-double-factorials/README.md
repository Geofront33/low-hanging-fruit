# A weighted height bound and a question of Nair and Shorey on odd double factorials

**Ruixin Wang** · 2026-12-19 · Research preprint

## Problem

For odd $j\ge 1$, write $j!!=1\cdot3\cdots j$. Nair and Shorey [asked after equation (4) on page 2](https://publi.math.unideb.hu/paper/2192/download/10_5486_PMD_2018_7582.pdf#page=2) whether their example gives every solution of

$$n!!=a_1!!\cdots a_t!!,\qquad n>a_1\ge\cdots\ge a_t\ge3,\quad t\ge2,\quad n-a_1\ge4,$$

where all indices are odd. The number of factors is unrestricted and repetitions are allowed.

The gap condition matters. When $n-a_1=2$, taking $n=3^r$, $a_1=n-2$ and $r$ further indices equal to $3$ gives a solution for every $r\ge2$.

## Result

[Theorem 1.1](paper.pdf#page=1) proves that the only solution in the stated range is

$$27!!=23!!\,(5!!)^2\,3!!.$$

Nair and Shorey exhibited this identity. The result here is its uniqueness.

## Method

Cancelling $a_1!!$ leaves a block of consecutive odd integers whose product is divisible by $a_2!!$. In a two-term block $x(x+2)$, this gives a lower bound for the exponent of each odd prime up to $a_2$. [Theorem 1.2](paper.pdf#page=2) bounds the height of pairs at distance two or four, giving less weight to primes of high multiplicity.

For example, at $a_2=55079$ the size of $55079!!$ forces $\log_2(x+2)>197001$. Using the same weight for every prime in the sum gives the upper bound $224810$. Retaining the multiplicities lowers it to $196052$, excluding this case. [Section 5.6](paper.pdf#page=14) gives the calculation, and [heights.py](verification/heights.py) checks it with integers.

For a longer block we visit the even-numbered positions in increasing order and the odd-numbered positions in decreasing order, starting with position zero. The steps around this cycle have size two or four. Summing the pair estimates gives $a_2<60000$ after the bounds in Section 5. Congruences and full-rank integer matrices then exclude the remaining candidates apart from the stated solution.

### Relation to Ju's method

Both arguments use a degree-twelve cyclic cover, two orderings, the same metric and auxiliary Padé approximants. Ju already uses multiplicities in [equations (6.1) and (6.2)](https://hexagonmath.org/pdf/2612.03879v1#page=13). [Section 1.3](paper.pdf#page=3) explains the differences. Write $a+b=c$, $H=\log c$ and $R=\operatorname{rad}(abc)$.

| Feature | Ju's large-height comparison D | Theorem 1.2 |
| --- | --- | --- |
| Goal | Exclude a counterexample to $c<R^3$ at large height for general coprime triples | Bound $\log_2 c$ for odd $b\ge101$ and $a=2$ or $4$ |
| Stability | [Lemma 5.2](https://hexagonmath.org/pdf/2612.03879v1#page=9) uses $H\ge64\log 2$ and $H\ge3\log R$ | [Lemma 2.2](paper.pdf#page=5) counts prime powers directly for $H>134\log 2$. The additive constant covers smaller heights. |
| Local calculation | Up to three layers at the main mark and four auxiliary marks | Up to two layers at the main mark and 48 auxiliary marks |
| Frequencies | Frobenius congruences between frequencies give extra local gains | Each frequency is estimated separately and the full scalar contact cost is retained |

At $a_2=55079$ the entire interval left by the fixed weight lies below $3\log_2 R$. Ju's stated stability lemma therefore does not apply directly to that interval.

[Section 5.7](paper.pdf#page=14) compares the coefficient of $\log p$ at $p=2221$ and multiplicity twelve. Ju's parameters give $1.3249<\kappa_{12}<1.3250$ and ours give $0.2101<\kappa_{12}<0.2102$. These intervals compare the specified local formulas at one multiplicity. For every $m\ge12$, Theorem 1.2 uses $w_m\le0.212$. The [comparison script](verification/comparison.py) reproduces both intervals.

## Verification

From this problem directory, run the following command with Python 3.10 or later, a C++17 compiler on an LP64 platform, and GMP with its C++ interface.

```sh
sh verification/verify.sh
```

The [computational supplement](verification/README.md) describes the input certificates, rounding rules and checks for each section. The verifier checks the numerical inequalities and finite searches offline. It does not read the [reference transcript](verification/expected.txt). The application of the spectral height inequality and the local arguments are proved in the text. This paper has no accompanying Lean formalization.

To check the supplied [file hashes](verification/SHA256SUMS), run `(cd verification && shasum -a 256 -c SHA256SUMS)` or use `sha256sum -c SHA256SUMS` inside that directory.

To rebuild the [LaTeX source](paper.tex) separately from the archived PDF, run the following commands in the same directory with Tectonic.

```sh
mkdir -p build
tectonic --outdir build paper.tex
```

## References

- S. G. Nair and T. N. Shorey, [On products from blocks of consecutive odd integers](https://doi.org/10.5486/PMD.2018.7582) (2018). The question follows equation (4). Their numerical estimates assume [Baker's explicit inequality for $R>2$](https://hrj.episciences.org/5117/pdf#page=1).
- OpenAI, [Absolute spectral height inequalities on the projective line](https://github.com/openai/math/blob/b114a055eff859a44125453ac48797b1e16702db/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L16161-L16480). Sections 2–4 use Theorem 10.2 and Lemma 10.3 of the December 14 edition. The main results of that preprint are outside the [scope of the accompanying Lean release](https://github.com/openai/math/blob/b114a055eff859a44125453ac48797b1e16702db/lean/docs/385.md#scope).
- Q. Ju, [The inequality $c<\operatorname{rad}(abc)^3$ for all $abc$-triples](https://hexagonmath.org/pdf/2612.03879v1). Sections 2–5 of that preprint describe the cyclic cover and auxiliary marks.
- OpenAI, [The $abc$ conjecture, Theorem A](https://github.com/openai/math/blob/b114a055eff859a44125453ac48797b1e16702db/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L123-L137). Section 5.3 gives the finiteness argument observed by Nair and Shorey. The uniqueness proof uses Theorem 1.2 independently of this argument, Baker's hypothesis and Ju's cubic bound.

## Acknowledgments

OpenAI Codex was used extensively in developing and checking the mathematical argument, writing the verification programs, running the computations and preparing the manuscript. Code adapted from [Quanxi Ju's repository](https://github.com/fbhou/abc-cubic-certificate/tree/418a0ec9aee99c337aabee998c940bcd925df7c5) is identified in the source files. The supplement includes the [original MIT notice](verification/LICENSE-Ju.txt).

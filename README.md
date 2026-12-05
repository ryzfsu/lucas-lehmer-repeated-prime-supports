# A complete classification of repeated prime supports in Lucas and Lehmer sequences

Ruiyi Zhang

DOI: [10.5281/zenodo.24876769](https://doi.org/10.5281/zenodo.24876769)

[Paper](main.pdf) · [LaTeX source](source/) · [Supplementary calculation](supplement/finite_check.py) · [Transcript](supplement/finite_check.txt)

## Main theorem

Let $`\alpha,\beta`$ be the roots of $`X^2-PX+Q`$ with $`P,Q\in\mathbb{Q}`$, $`Q\ne0`$, and $`\alpha/\beta`$ of
infinite order; the polynomial may split over $`\mathbb{Q}`$. Put $`u_n=(\alpha^n-\beta^n)/(\alpha-\beta)`$,
$`v_n=\alpha^n+\beta^n`$,


```math
w_n=\frac{v_n^2}{Q^n},\qquad \delta_n=1-\frac{w_n}{4}=-\frac{(P^2-4Q)\,u_n^2}{4Q^n},
```


and let the support $`D_n=\mathrm{rad}(|\mathrm{num}(\delta_n)|)`$ be the product of the distinct
primes dividing the reduced numerator of $`\delta_n`$. The fiber of $`n`$ is the set of positive indices $`m`$
with $`D_m=D_n`$. Put $`w=w_1`$; the admissible values of $`w`$ are the rationals outside $`\{0,1,2,3,4\}`$.

**Theorem 1.1.** For all $`i,j\ge1`$ one has $`D_{\gcd(i,j)}=\gcd(D_i,D_j)`$. Every fiber has a least
member $`g`$ dividing all its members. If $`i<j`$ and $`D_i=D_j`$, then $`j\le13`$.

At any positive index $`g`$, write $`w_g=A/B`$ in lowest terms with $`A>0`$ and signed $`B`$. The complete list
of $`k>1`$ with $`D_{gk}=D_g`$ is:

| $`k`$ | Condition for $`D_{gk}=D_g`$ |
| --- | --- |
| 2 | $`A\in\{1,2,4\}`$ |
| 3 | $`\lvert A-B\rvert\in\{3^e,\ 2\cdot3^e : e\ge0\}`$ |
| 4 | $`A/B=4/3`$ |
| 5 | $`\lvert A^2-3AB+B^2\rvert\in\{1,5\}`$ |
| 7 | $`A/B\in\{1/2,\ 1/5,\ 3/2,\ 5/3,\ 13/4,\ 14/9\}`$ |
| 9 | $`A/B=5/2`$ |
| 13 | $`A/B=1/2`$ |

All fibers of size at least three, listed by the original invariant $`w`$ (radicals follow the order of
the parameters in each row):

| $`w`$ | Indices | Radical |
| --- | --- | --- |
| $`1/2`$ | $`1,2,3,5,7,13`$ | $`7`$ |
| $`-1,\ 1/3,\ 1/4,\ 2/5,\ 2/3`$ | $`1,2,3,5`$ | $`5,\ 11,\ 15,\ 3,\ 5`$ |
| $`4/3`$ | $`1,2,3,4`$ | $`2`$ |
| $`3/2`$ | $`1,3,5,7`$ | $`5`$ |
| $`5/2`$ | $`1,3,5,9`$ | $`3`$ |
| $`3/2,\ 5/2`$ | $`2,4,6,10`$ | $`15,\ 15`$ |
| $`w\in\mathcal{T}`$ | $`1,2,3`$ | $`D_1`$ |
| $`4/11`$ | $`1,2,5`$ | $`10`$ |
| $`11/29,\ 29/11`$ | $`1,3,5`$ | $`105,\ 15`$ |
| $`1/5`$ | $`1,2,7`$ | $`19`$ |
| $`5/3,\ 13/4`$ | $`1,3,7`$ | $`7,\ 3`$ |

Here $`\mathcal{T}`$ consists of the admissible reduced $`A/B=w_1`$ passing the rows $`k=2`$ and $`k=3`$, with
$`-1,1/4,1/3,2/5,1/2,2/3,4/3`$ deleted; its radical is $`\mathrm{rad}(|A-4B|/\gcd(|A-4B|,4))`$. In
particular the roots of $`X^2-X+(1+3^e)`$, $`e\ge2`$, give exact triples at $`1,2,3`$ with infinitely many
distinct radicals. The maximum fiber size is $`6`$, attained only at $`w=1/2`$, and $`13`$ is the sharp bound
on the last repeated index.

For fibers with one or two members, $`g`$ is the least member exactly when $`D_{g/r}\ne D_g`$ for every
prime $`r\mid g`$; at a least index the fiber consists of $`g`$ and the $`gk`$ for which $`k>1`$ passes at $`g`$,
and for $`g>13`$ it consists of $`g`$ alone.

The proof uses the primitive-divisor theorem of Bilu, Hanrot and Voutier and Voutier's 1995 finite
table; these published results are cited, not reproved. There is no Lean formalization of this paper.
The companion paper *Repeated prime supports along powers of quadratic numbers*
([DOI 10.5281/zenodo.24872784](https://doi.org/10.5281/zenodo.24872784)) is formalized in Lean 4.

## Supplementary calculation

`supplement/finite_check.py` (Python 3.9 or later, standard library only) checks the witness and
multiplicity tables, the finite enumerations in the proof, and examples of the multiplier criteria.
From the repository root run

```sh
sha256sum --check --strict SHA256SUMS
python3 supplement/finite_check.py
```

Its standard output matches `supplement/finite_check.txt` from line 4 on (transcript made with
Python 3.12.3). The paper builds from `source/main.tex` with `latexmk -pdf` and the bibliography
`source/references.bib`. [License](LICENSE.md)

## Citation

Ruiyi Zhang, *A complete classification of repeated prime supports in Lucas and Lehmer sequences*,
preprint, Zenodo, 2026. https://doi.org/10.5281/zenodo.24876769 [CITATION.cff](CITATION.cff)

```bibtex
@misc{zhang2026lucaslehmersupports,
  author = {Zhang, Ruiyi},
  title  = {A complete classification of repeated prime supports in {Lucas} and {Lehmer} sequences},
  year      = {2026},
  publisher = {Zenodo},
  note      = {Preprint},
  doi       = {10.5281/zenodo.24876769},
  url       = {https://doi.org/10.5281/zenodo.24876769}
}
```

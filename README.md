# A finite automaton for the Hankel determinants modulo 9 of 3-Mahler products

**Guo-Niu Han**, December 25, 2026

**Status: draft (December 2026).** The proofs have not yet been fully checked by the
author; this will be done before journal submission. The results and proofs were
first written with the help of the AI assistant Claude (see the section "Use of AI"
of the paper).

## Abstract

Let ρ ∈ Z[x] with ρ(0) = 1, let G(x) = ∏_{k≥0} ρ(x^{3^k}), and let f be one of the
series G, (G−1)/x and xG. Modulo 3 we have G² = 1/ρ. Hence, if ρ is not a square
modulo 3, the Hankel determinant H_n(f) is prime to 3 exactly when n is the degree
of the denominator of a convergent of an ultimately periodic continued fraction over
F_3(z). The other integers n form the *gaps*.

We show that at the two ends of a gap H_n(f) has 3-adic valuation 1 if and only if a
certain integer Λ_j, computed from a lift of the convergent denominator, is not
divisible by 9. Along each residue class of j modulo the period, the residues of Λ_j
modulo 9 form a 3-automatic sequence, given by an explicit automaton built from the
Frobenius map and the functional equation G(x) = ρ(x)G(x³).

Consequently, for a given ρ, a finite computation, which depends only on ρ modulo 9,
decides whether H_n(f) has 3-adic valuation 1 at every gap after the first
convergent. When this holds, H_n(f) ≠ 0 for every n ≥ 1 if f = G, and for every
n ≥ 2 if f = xG. As applications we give polynomials of arbitrarily large degree with
this property, and the complete answer for the classes of ρ modulo 9 of small degree.

## Files

| file | content |
|---|---|
| [`m4mod9.pdf`](m4mod9.pdf) | the paper (13 pages) |
| [`m4mod9.tex`](m4mod9.tex) | its LaTeX source (standalone: standard packages, bibliography included) |
| [`m4certificate.sage`](m4certificate.sage) | the program used in the proofs (standalone SageMath script) |
| [`m4certificate.out`](m4certificate.out) | output of `sage m4certificate.sage` |
| [`m4certificate_tables.out`](m4certificate_tables.out) | output of `sage m4certificate.sage tables` |

## The program

All computations are exact, over F_3[z] and Z/9Z. No floating point or random choice
is used. The script was tested with SageMath 10.10.

```
sage m4certificate.sage                   # the examples (a few seconds)
sage m4certificate.sage tables cpus=12    # Theorem 6.1 (about 3 minutes with 12 processes)
```

For a given ρ and a given series f, the program

1. computes the continued fraction over F_3, and proves its period by finding the same
   complete quotient twice;
2. computes the first integers Λ_j modulo 9 from their definition; if one of them is 0,
   the law below is false (Theorem 1.1);
3. otherwise builds the automaton of Theorem 1.2 (three matrices M_0, M_1, M_2 over
   Z/9Z, a vector V_0, and the linear forms φ_c), reduces it as in Remark 4.5, and runs
   through its finitely many states.

The *law* is formula (1.5) of the paper: for every n from the degree of the first
convergent on, the 3-adic valuation of H_n(f) is 1 if n is a gap, and 0 otherwise. It
implies that these H_n(f) are not zero. The program checks every identity that it uses
with an `assert`.

### `sage m4certificate.sage`: the examples

| result of the paper | ρ | f | Λ_j modulo 9 at the gaps |
|---|---|---|---|
| Corollary 1.3 | 1 + x² + x³ | xG | 6 or 3, by an automaton with two states |
| Example 5.3 | 1 + x − 2x² + x³ + x⁴ − 2x⁵ | G | 6, 3 (constant on each gap class) |
| Example 5.4 | 1 − 3x − 2x² − 2x³ | (G−1)/x | 3, 6, 3, 6 (constant on each gap class) |
| Example 5.5 | 1 − 2x + x² + x³ + 3x⁵ | (G−1)/x | always 3 or 6 |

In the program and its output, a polynomial is given by the list of its coefficients,
from the constant term on: `[1,0,1,1]` is 1 + x² + x³. The output ends with

```
all the examples are certified
```

### `sage m4certificate.sage tables`: Theorem 6.1

Theorem 6.1 gives all the polynomials ρ modulo 9 of small degree for which the law
holds. The program goes through all of them and checks that the list of the theorem is
exact.

| part | f | degree of ρ modulo 9 | classes modulo 9 tested | classes with the law |
|---|---|---|---|---|
| (i) | G | at most 4 | 4212 | 0 |
| (ii) | (G−1)/x | at most 3 | 594 | 24 |
| (iii) | xG | at most 4 | 5832 | 324 |
| (iv) | G | at most 5 | 32076 | 612 |

The classes tested are those with gaps after the first convergent and with all partial
quotients, except possibly the first, of degree at most 3. For the other classes no
computation of Λ_j is needed: without gaps the determinants are prime to 3, and with a
partial quotient of degree at least 4 the law is false (Theorem 1.1).

The output has one line for each class of ρ modulo 3. For instance

```
  [1,0,1,1,0]: [2] ([1,2]) 54 of 81
```

means that for ρ ≡ 1 + x² + x³ modulo 3 the partial quotients have the degrees 2, then
1, 2 repeated, and that the law holds for 54 of the 81 classes modulo 9 above ρ. The
output ends with

```
Theorem 6.1 is certified
```

## License and citation

The program `m4certificate.sage` is released under the MIT License (see
[`LICENSE`](LICENSE)). The paper (`m4mod9.tex`, `m4mod9.pdf`) is not covered by this
license: © 2026 Guo-Niu Han, all rights reserved.

If you use the program, please cite the paper: G.-N. Han, *A finite automaton for the
Hankel determinants modulo 9 of 3-Mahler products*, preprint, 2026.

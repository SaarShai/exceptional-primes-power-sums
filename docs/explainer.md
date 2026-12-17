# Exceptional primes in polynomial power sums

> **Status.** The paper is submitted to arXiv and not yet peer reviewed. Two AI systems reviewed it; no human expert has yet. AI models helped find proofs, draft the text and write the verification scripts. The author, Saar Shai, takes full responsibility.

## The setting

Let $\mathbb{F}_q$ be a finite field. In $\mathbb{F}_q[t]$, the primes are the monic irreducible polynomials. For integers $k>0$ and $d\ge 0$, add up $a^k$ over all monic $a$ of degree $d$:

```math
S_d(-k)=\sum_{a\ \mathrm{monic},\ \deg a=d} a^k .
```

For fixed $k$, these sums are the coefficients of the Goss zeta polynomial $\zeta(-k,X)$. The last non-zero one is the *leading power sum* $\overline{S}(k)$.

A prime $P$ is *exceptional* for $k$ when $P$ divides $\overline{S}(k)$ and $k<q^{\deg P}-1$; then $k$ is exceptional too. Böckle and Thakur (J. Théor. Nombres Bordeaux, 2017) stated hypotheses about such primes. For prime $q$, they linked them to $p$-ranks of Jacobians of Carlitz cyclotomic covers. This paper proves some of these hypotheses, refutes some printed statements, and names what remains open.

**Example.** For $q=3$ and $k=13$, which is $111$ in base 3:

```math
\overline{S}(13)=\sum_{\theta\in\mathbb{F}_3}(t+\theta)^{13}=-(t^3-t)(t^3-t+1)(t^3-t-1).
```

Both cubic factors are exceptional for 13, because $13<3^3-1$. Here $t^3-t=[1]$, where the bracket $[n]=t^{q^n}-t$ is the product of all monic primes of degree dividing $n$. This is the case $q=m=3$ of Theorem 1.1(b), computed directly; the paper does not print it.

## What the paper proves

- **Hypothesis 6.3 (Theorem 1.1).** For a prime power $q>2$, $m\ge q$ and $k_m=1+q+\dots+q^{m-1}$, some prime of degree $m$ divides $\overline{S}(k_m)$ and is exceptional for $k_m$. The case $m=q$ is due to Böckle and Thakur. The paper also proves their conjectured bracket factorization for $q=3$, and extends it to all odd primes $q$.
- **Sharp deletion (Theorem 1.2).** For the same $q$ and $m$, let $b=\lfloor m/q\rfloor$. To delete a digit, change one base-$`q`$ digit 1 of $k_m$ to 0. One prime of degree $m$ divides $\overline{S}(k_I)$ for every exponent $k_I$ made by deleting at most $b-1$ digits. Deleting the top $b$ digits defeats every prime of degree $m$. So the maximum is exactly $\lfloor m/q\rfloor-1$ deletions.
- **Hypothesis 6.1(1) for $q=3$ (Theorem 1.3).** Let the units and leading base-3 digits of $k$ equal 1, with the leading digit at position $N$ (counting from 0). Then $k$ is exceptional if and only if it has at least three digits 1. The "only if" half follows from results of Böckle and Thakur. For exceptional $k$, the prime factors of $\overline{S}(k)$ that occur exactly once and have degree above $N$ have total degree above $3^N/4$.
- **Digit criterion (Theorem 1.4).** The regular factor $R(k)$ is a product of powers of $t^{q^j}-t^{q^i}$. Böckle and Thakur proved that it divides $\overline{S}(k)$ for optimum $k$ (every $k$, if $q$ is prime). For any $q$ and optimum $k$, $\overline{S}(k)/R(k)$ is a non-zero constant exactly when two digit sums satisfy $\min(A,B)\le q-1$. The new part is the converse direction. This gives Hypothesis 6.1(3) for every prime $q$, and a corrected Hypothesis 6.1(4) for $q=4$.
- **Prime $q$ (Theorems 1.5 and 1.6).** A local folding rule gives a lower bound for how often each prime divides $\overline{S}(k)/R(k)$. It also says exactly when a prime divides more often. This gives a replacement for Hypothesis 6.1(2). A bracket-ratio theorem proves a strengthened Hypothesis 6.1(0). If $\overline{S}(k)/R(k)$ is not constant, two primes of one degree divide $\overline{S}(k)$ to different powers.
- **Counterexamples (Proposition 1.8).** Explicit exponents refute, as printed, Hypothesis 6.1(4), the missing-prime clause of Hypothesis 6.1(2), and the last clause of Hypothesis 6.4. The paper proves the total-count clause of Hypothesis 6.4 (Corollary 6.1). It counts the brackets in the largest bracket divisor, comparing exponents from the top index down.

![Base-3 digits of k = 1 + 3 + ... + 3^11. One degree-12 prime survives any three deletions; deleting the top four defeats all.](figure.svg)

Theorem 1.2 for $q=3$ and $m=12$, with the prime $P=t^{12}+t^4+t+1$ of Example 4.6.

## A printed statement, corrected

Remark 2.6 of the paper credits a full-digit identity and its proof idea to Böckle and Thakur. As printed, the first assertion of their Corollary 5.10 has no optimality condition. Without one it can fail, for example at $q=9$, $k=273$ and $k'=6105$. It holds for optimum $k$, the only case the paper uses.

## What remains open

Two parts of the hypotheses remain open:

- **The support clause of Hypothesis 6.4.** Let $q=3$, and let $k$ have base-3 digits 0 or 1, at least three 1s, and top 1 at position $k_d$. Then $R(k)=1$. The clause says that the largest bracket divisor of $\overline{S}(k)/R(k)$, in the order above, has no $[i]$ with $i>k_d/2$.
- **Hypothesis 6.1(1) for primes $q>3$.** Exhaustive tests for $q=5$ ($k<3125$), $q=7$ ($k<2401$) and $q=11$ ($k<363$) found no counterexample among 2,236 cases. They lie outside the verification script and are not a proof.

Section 7 of the paper lists further open questions.

## How to check it yourself

From the repository's top folder, run (standard Python 3 only):

```bash
python3 verify/audit_verify.py
```

Keep assertions on: do not use `-O`. A successful run ends with:

```
ALL INDEPENDENT E18 VERIFICATIONS PASSED!
```

The script checks the 11 and 46 witness polynomials and the exact integer tests of Proposition 4.4. It checks the counterexample certificates C2 and C3 at all primes of degrees 1, 2, 3 and 5, and C4 on a sample. It does not check the proofs, the Example 4.6 counts, the 2,236 tests, or the remarks after Theorem 1.3.

## Read the paper

[Read the paper (PDF)](../paper/paper.pdf).

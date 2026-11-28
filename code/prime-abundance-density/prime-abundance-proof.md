# How often do the reciprocals of the prime factors of a number add up to more than one?

Take each different prime factor once. For 30 the sum is 1/2 + 1/3 + 1/5 = 31/30, so 30 counts. For 42 it is 1/2 + 1/3 + 1/7 = 41/42, so 42 falls below the threshold. Write δ for the limiting proportion of positive integers that count. This property matters to Erdős problem 307 because a proposed pair has reciprocal sums that multiply to one. Clearing denominators and reducing modulo any prime in a nonempty set shows that its sum cannot equal one. Exactly one member of such a pair must therefore have a sum above one.

**Result.** The proportion lies between **0.0420198917450 and 0.0420199211519**, rounded outward. In percent, both endpoints round to **4.20199%**. The exact rational certificate has width less than 0.000000029407. The interval printed in the earlier paper has width 0.00021, over 7,100 times as large.

In his October 18, 2026 preprint, Vico Bonfioli asked for a tighter enclosure in open question (iii) of his study of Erdős problem 307. Proposition 6.5 prints an interval from 0.04202 to 0.04223. Bonfioli established the density calculation and supplied the earlier numerical bounds. The new upper bound is itself below the printed lower endpoint of 0.04202. The earlier program displays numbers rounded to the nearest five decimal places. At this precision an endpoint can round inward. At the paper’s original cutoff and grid size, the finite lower estimate after its stated safety allowance is about 0.042019446177. Printing that value to five places gives 0.04202. The new certificate retains exact fractions until the final outward rounding. Erdős problem 307 itself asks whether two finite sets of primes can have reciprocal sums whose product is exactly one, and remains open. [Pinned paper, Proposition 6.5 and open question (iii)](https://github.com/ElVec1o/erdos307/blob/36c3b7979a77e003fcf47016e41f2f7133495415/paper/erdos307.pdf) · [Earlier verification code](https://github.com/ElVec1o/erdos307/blob/36c3b7979a77e003fcf47016e41f2f7133495415/code/delta_cert.py)

## Mathematical certificate

**1. Replace divisibility by independent draws.** For each prime p, let Xₚ be 1 with probability 1/p and 0 otherwise, independently. For any finite list, the Chinese remainder theorem gives exactly these limiting frequencies for divisibility by the listed primes. The average contribution from primes greater than y, for integers up to any x, is at most Σ_{p > y} 1/p². Indeed at most floor(x/p) integers contribute the term 1/p. The same tail bound holds in expectation in the independent model and tends to zero.

The model has no atom at 1. In fact every subset of the primes up to y gives a distinct sum of reciprocals. To distinguish two subsets, multiply both sums by the product of the primes and reduce modulo a prime in their difference. Thus the largest single probability for the finite sum is at most ∏_{p ≤ y}(1−1/p). Adding an independent tail cannot increase this maximum. The product tends to zero because its reciprocal is at least Σ_{n ≤ y} 1/n by expansion of the finite Euler product. The finite models therefore give the claimed identity δ = Pr(Σ Xₚ/p > 1). More explicitly, shift the threshold by ±η, apply Markov’s inequality to the tails, take y to infinity, and then take η to zero. This also proves the existence of the density. [Erdős and Wintner](https://combinatorica.hu/~p_erdos/1939-01.pdf) · [Bonfioli, Proposition 6.5](https://github.com/ElVec1o/erdos307/blob/36c3b7979a77e003fcf47016e41f2f7133495415/paper/erdos307.pdf)

**2. Bound the finite sum on an integer grid.** Use a prime cutoff P and grid denominator R. For primes p ≤ P, form the random sums V₋ = Σ floor(R/p)Xₚ and V₊ = Σ ceil(R/p)Xₚ. The finite contribution multiplied by R is always between these sums. For either one, H(k) denotes Pr(V ≥ k), with H(k) = 1 for k ≤ 0. Adding a prime of integer weight s changes H(k) to

    H(k) + (H(k − s) − H(k))/p.

The program keeps lower approximations in integer units of 1/Q, where Q = 2⁶⁰. It updates indices in descending order, so each right-hand side uses the previous row. For a difference d between two entries it adds floor(d × floor(2⁶⁴/p) / 2⁶⁴). This rounds downward by less than 1 + Q/2⁶⁴ < 2 units. Each exact update is a weighted average, so the existing maximum error carries forward without amplification.

**3. Group primes that have the same integer weight.** Suppose m primes give the same s. Let C be the count selected. The preceding recursion, now with shift one, gives lower integer bounds tⱼ for Q Pr(C ≥ j), with error at most 2m. Truncate at J. Use a random count on 0,…,J with survival probabilities tⱼ/Q for 1 ≤ j ≤ J. Its tails are no greater than the exact tails. Their maximum difference in Q units is at most 2m + t[J+1]. Indeed the missing tails above J are at most the true tail at J+1. Applying this count to a probability row amounts to averaging the values H(k−js), which are nondecreasing in j. Summation by parts bounds the error of this average by the maximum tail difference, because the total variation of those values is at most one. The integer implementation rounds the average downward once. The program adds these error bounds over the groups and prints the total in its output header. The ungrouped reference program provides a second implementation.

**4. Bound the contribution of every larger prime.** Set T = Σ_{p > P} Xₚ/p. Write B for a rational upper bound on P E[T] = P Σ_{p > P} 1/p². The checker sums up to a multiple K of 210, rounding each term upward on a grid of denominator 10¹⁴. Beyond K, every prime belongs to one of the 48 residue classes coprime to 210. Grouping each consecutive block of 210 integers and using an integral upper bound for the decreasing sequence gives

    Σ_{p > K} 1/p² ≤ 48/K² + 48/(210 K).

Let z = 7B/4 < 1. For 0 ≤ u ≤ 1, convexity gives exp(u)−1 ≤ (e−1)u < 7u/4. Independence, 1+v ≤ exp(v), and exp(z) ≤ 1/(1−z) give E[exp(PT)] ≤ 1/(1−z). For any x > 0, Markov’s inequality on PT and on exp(PT)−1 now gives

    Pr(PT ≥ x) ≤ min(1, B/x, [z/(1−z)] / [(1+x/256)²⁵⁶−1]).

The last denominator is a rational lower bound on exp(x)−1. The checker rounds the resulting probability upward to units of 2⁻⁵⁶. The entire computation of these bounds uses integer and rational arithmetic.

**5. Combine the two calculations.** The lower bound is the computed lower value of Pr(V₋ ≥ R+1). This strict threshold suffices even when the larger primes contribute nothing. For the upper bound, count all V₊ ≥ R. For V₊ < R, let d = R−V₊. Bucket the positive deficits according to j = floor(16Pd/R). In bucket j the remaining primes must contribute PT ≥ j/16. The finite and infinite parts are independent, so multiply the bucket probability bound by the corresponding tail bound. Each bucket mass is a difference of finite survival probabilities. Add the grid’s full error once to the upper endpoint of that difference. For j ≥ 768, use the single bound on Pr(PT ≥ 48). Adding all these rational upper bounds covers every case.

## Reproduction

With Python 3 and a C compiler that supports 128-bit integers, extract the certificate archive and run `python3 replay.py`. It recomputes the finite grid, compares every stored entry, and checks the exact fractions. Run `python3 replay.py --independent` to include the second upper-bound calculation. The default build uses the system compiler. The CC environment variable can select another compiler.

The main calculation uses P = 4,000,000, R = 16,000,000, and 283,146 primes. Its total allowance for finite-grid arithmetic is 571,484 units of 2⁻⁶⁰. These are the exact computed bounds.

| Quantity | Exact rational value |
|---|---|
| Lower bound | 48445636814150087 / 1152921504606846976 |
| Upper bound | 3490878473478526914968523919371363 / 83076749736557242056487941267521536 |

Two complete runs produced identical integer grids. At P = 30,000 and R = 1,000,000, all 3,208 reported entries from the grouped and single-prime algorithms agreed within their combined error allowance. Direct enumeration of all subsets of small prime sets separately tested the direction and size of the rounding error.

The second calculation gives the separate upper bound **0.042019932749**, rounded upward. It uses ordinary integer division with upward rounding. It conditions on all 262,144 subsets of the 18 primes up to 61, using their exact probabilities. For the primes from 67 through 2,000,000 it uses one update per prime. The grid denominator is 12,000,000. Its array stores thresholds only up to one fifth of that grid.

For a threshold above the end of this array, the true contribution of the middle primes must exceed 6/35 if their rounded-up sum reaches one fifth. This follows because rounding each jump upward multiplies it by at most 1 + 2,000,000/12,000,000 = 7/6. The checker verifies 61 Σ_{p>61} 1/p² < 1/4 by summing up to 61,000 and using the integral bound beyond. For the exponential moment at λ = 183, convexity on [0,3] and e³−1 < 20 give a log moment at most 5. The probability above the end of the array is therefore at most exp(5−183 × 6/35) < (3/8)²⁶.

For the remaining primes, P = 2,000,000. The checker bounds P Σ_{p>P} 1/p² by 1/10 using counts of primes in consecutive blocks, then the 5,760 residue classes coprime to 30,030 beyond the last block. Consequently E[exp(PT)−1] ≤ 1/4. At each integer deficit d it bounds Pr(RT ≥ d) by Markov’s inequality, using both PT and exp(PT)−1. If b₀ = 1 and b_d are the successive upper bounds, it multiplies the finite upper survival at R−d by b_{d−1}−b_d. It adds b_last for the unbounded tail. All these weights are nonnegative. This is the expectation under a discrete upper bound for the rounded-up tail. This calculation shares neither the grouped probability table nor its rounding routine with the main certificate.

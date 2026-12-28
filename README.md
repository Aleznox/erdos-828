# Erdős #828 — census of φ(n) | n+a for shifts 101 ≤ a ≤ 1000, n ≤ 10^10

**Claim.** The complete list of pairs (a, n) with 101 ≤ a ≤ 1000,
2 ≤ n ≤ 10^10 and φ(n) dividing n+a has **17,213 hits**
(6,796 distinct n; every a in 101..1000 occurs; largest hit
n = 9,979,437,735 at a = 729). The list is `hits_a101-1000_n1e10.txt`
(lines "a n", sorted by n then a), sha256
`02fbc3d0fa0285407fd0041c35fc7ec14ef848351ad21e9941ad682a793565b0`.
Checkpoint counts (hits with n ≤ X): 15,532 at 10^6; 16,025 at 10^7;
16,370 at 10^8; 16,742 at 10^9; 17,213 at 10^10. (n = 1, where φ(1)=1
divides everything, is excluded as trivial; small n with tiny φ(n)
contribute many shifts each — 6,096 hits have n > 1000 and 1,681 have
n > 10^6.) This is a finite census only: it says nothing about
infinitude for any shift, which is the open problem.

## Credit / prior work

The published frontier was in the shift direction a ≤ 100: David Balsa
(VERIFIED 24 Dec 2026, erdosproblemaday.com/submission/c0h32c) listed
all 1,591 hits with 1 ≤ a ≤ 100, n ≤ 10^9, and rolottr (PARTIAL,
reviewed 25 Dec 2026, erdosproblemaday.com/submission/23sbm9,
github.com/rolottr/erdos-828-totient-shift-census-1e11) extended that
to n ≤ 10^11 (1,743 hits). No census with a > 100 was found in the
submission pages or in GitHub repositories as of 26 Dec 2026. This
package extends the shift range tenfold (a ≤ 1000) at n ≤ 10^10.
Rows a = 1, 2, 3 are OEIS A203966, A207667, A392283 and are not new.

## Method and controls

Segmented totient sieve in C (`census828.c`, OpenMP optional): for each
segment, φ is initialised to n and reduced by each prime p ≤ sqrt(N)
dividing n; then a₀ = φ(n) − (n mod φ(n)) (or φ(n) if the remainder is
0) is the smallest positive shift, and all a = a₀ + k·φ(n) ≤ 1000 are
recorded. Runtime at N = 10^10: 1m57s on 4 cores.

Positive controls, reproduced exactly by the same program:
- N = 10^9, a ≤ 100: **1,591 hits**, matching David Balsa's VERIFIED
  census c0h32c, including 7 / 12 / 14 hits for a = 1 / 2 / 3.
- N = 10^10, a ≤ 100: 1,679 hits, consistent with rolottr's 1,743 at
  N = 10^11 (88 new hits in (10^9, 10^10] of their 152 in (10^9, 10^11]).
- An independent Python totient sieve to 10^7 reproduces the hit list
  in that range exactly (see verifier).

## Verify

    python3 verify_erdos828.py        # ~12 s, standard library only

This checks the file hash, re-verifies every hit by factorising n,
runs a negative control (perturbed shifts are rejected), and checks
completeness to 10^7 with an independent Python sieve. Completeness to
10^10 is by rerunning the C sieve (~2 min):

    gcc -O3 -fopenmp -o census828 census828.c -lm
    ./census828 10000000000 1000 > hits.txt
    awk '$1>100 && $2>1' hits.txt | sha256sum   # must match the hash above

## Authorship

Prepared by Aleznox with AI assistance (Claude, Anthropic), declared
as such. Code under MIT license (see LICENSE).

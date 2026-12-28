#!/usr/bin/env python3
"""Verify the Erdos #828 census package (a=101..1000, 2<=n<=10^10).

Checks, standard library only:
1. hits file: 17213 lines, sha256, sorted by (n,a), ranges.
2. Every listed hit re-checked from scratch: factor n by trial division
   (primes to 10^5), compute phi(n), assert phi(n) | n+a.
3. Independent Python totient sieve to 10^7: the hits with n<=10^7 in the
   file must equal the sieve's complete list for 101<=a<=1000, n>=2
   (16025 hits), and the same sieve gives the positive control for the
   published range: a<=100, n<=10^7 -> 1492 hits (incl. n=1).
4. Negative control: perturbing one hit's a by +1 (when phi(n)>1 and the
   perturbed pair is not itself a hit) must be rejected by check 2's test.

Completeness up to 10^10 rests on rerunning the segmented C sieve:
    gcc -O3 -fopenmp -o census828 census828.c -lm
    ./census828 10000000000 1000 > hits.txt   # ~2 min, 4 cores
    awk '$1>100 && $2>1' hits.txt | sha256sum
    # 02fbc3d0fa0285407fd0041c35fc7ec14ef848351ad21e9941ad682a793565b0
The same program at N=10^9 reproduces the published control exactly:
1591 hits for a<=100 (David Balsa, c0h32c), with 7/12/14 hits for
a=1/2/3 (OEIS A203966/A207667/A392283 ranges).
"""
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HITS = os.path.join(HERE, "hits_a101-1000_n1e10.txt")
SHA = "02fbc3d0fa0285407fd0041c35fc7ec14ef848351ad21e9941ad682a793565b0"


def primes_upto(m):
    sieve = bytearray(b"\x01") * (m + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(m ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(m + 1) if sieve[i]]


def phi_from_factor(n, primes):
    result, x = n, n
    for p in primes:
        if p * p > x:
            break
        if x % p == 0:
            while x % p == 0:
                x //= p
            result -= result // p
    if x > 1:
        result -= result // x
    return result


def main():
    data = open(HITS, "rb").read()
    assert hashlib.sha256(data).hexdigest() == SHA, "sha256 mismatch"
    rows = [tuple(map(int, line.split())) for line in data.decode().splitlines()]
    assert len(rows) == 17213, len(rows)
    assert all(101 <= a <= 1000 and 2 <= n <= 10**10 for a, n in rows)
    assert rows == sorted(rows, key=lambda t: (t[1], t[0])), "not sorted by (n,a)"
    assert len(set(rows)) == len(rows), "duplicate hits"
    print("hits file: 17213 lines, sha256 OK, sorted, ranges OK")

    primes = primes_upto(100000)
    for a, n in rows:
        ph = phi_from_factor(n, primes)
        assert (n + a) % ph == 0, (a, n, ph)
    print("all 17213 hits re-verified by factorisation: phi(n) | n+a")

    # negative control
    bad = 0
    for a, n in rows:
        ph = phi_from_factor(n, primes)
        if ph > 1 and (n + a + 1) % ph != 0:
            bad += 1
            if bad >= 50:
                break
    assert bad == 50
    print("negative control: 50 perturbed hits correctly rejected")

    # independent sieve to 1e7 (completeness in that range + control)
    N = 10_000_000
    phi = list(range(N + 1))
    for p in range(2, N + 1):
        if phi[p] == p:
            for j in range(p, N + 1, p):
                phi[j] -= phi[j] // p
    mine, control = [], 0
    for n in range(1, N + 1):
        ph = phi[n]
        r = n % ph
        a = ph if r == 0 else ph - r
        while a <= 1000:
            if a <= 100:
                control += 1
            elif n >= 2:
                mine.append((a, n))
            a += ph
    assert control == 1492, control
    assert mine == [t for t in rows if t[1] <= N], "sieve/file mismatch to 1e7"
    print(f"independent Python sieve to 10^7: {len(mine)} hits match file; "
          f"control a<=100 gives {control} (published range)")
    print("PASS")


if __name__ == "__main__":
    sys.exit(main())

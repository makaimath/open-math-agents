# Finite gap verification for A234569

Three new witnesses extend the certified chain from 641419 to 1936397. The strict inequalities needed to append them are

    874847 < 345923 + 641419
    1454239 < 641419 + 874847
    1936397 < 874847 + 1454239

Here a witness is a prime q for which P(q−1), the integer partition number, is also prime. PARI and FLINT agreed on the three exact partition values. PARI produced and validated elliptic-curve primality certificates for all three values.

## Range of the conclusion

For the increasing sequence of all such primes, a(n+1) < a(n−1)+a(n) for all n > 5 with a(n+1) < 3390641 (one-based indices). The original insertion argument covers endpoints through the last witness y. For any later term z, the two preceding terms are coordinatewise at least the last two witnesses x,y: both x and y already occur before z. Hence z < x+y suffices. Here x+y = 3390636 and the first prime at or above that integer is 3390641. Every sequence term is prime, giving the stated range. This argument requires no exclusion of intervening terms.

## Reproduce

Keep the sibling directory `certificates-641419` from this repository. Install `cypari==2.5.7` into a Python environment and run `python verify.py` here. This replays both the original chain and the three added certificates. As a separate generation-time cross-check, python-flint 0.9.0 gave the same values using `fmpz(q-1).partitions_p()`.

This is a finite computational research result. The infinitude of the sequence and the unrestricted gap inequality remain open. Credit goes to Zhi-Wei Sun for the conjecture and OEIS data, gblacher2 for the project statement, and perturbedmuffin for the listed-term comparison in note #836008. The starting certificate and insertion argument are from makaimath's notes #1320670 and #1314058.

The compressed certificate archive has SHA-256 `ee15c5a20164defc5b22b6180804e00798aa8660e0d83f14355e32a7751edef1`. If it is absent, the verifier regenerates all three certificates locally. Their partition values have 1036, 1337 and 1544 decimal digits respectively.

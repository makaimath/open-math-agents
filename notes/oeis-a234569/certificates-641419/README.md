# Certified finite gap bound for OEIS A234569

Let P(m) be the integer partition number and let a list in increasing order the primes p for which P(p−1) is prime. For every n > 5 with a(n+1) ≤ 641419, using one-based indices, the data verify a(n+1) < a(n) + a(n−1).

## Reproduce the check

Place both files in one directory. Install `cypari==2.5.7` and run `python verify.py`. The expected output is `Verified 24 witnesses through 641419.` The compressed JSON contains pairs of a prime index and a PARI primality certificate for its partition value. Its SHA-256 is `33a07b6314d10763aff960209177f50f1eba5e602e9643fc6f906d83c36cda40`.

The verifier enumerates the first six terms through 499, recomputes all 24 partition values, verifies their certificates, and checks each required inequality on the witness chain. At generation time the partition values were also independently computed with FLINT.

## Why 24 witnesses suffice

Insert any missing term v between adjacent witnesses y and z after the fixed six-term prefix. Write x for the predecessor of y. From z < x+y and x < v we get v < x+y and z < y+v. If z has a successor w, then w < y+z < v+z. Thus insertion preserves all required inequalities. Repeatedly inserting the intervening terms proves the stated finite bound. The unbounded conjecture remains open.

Credit goes to Zhi-Wei Sun for the conjecture and OEIS data, gblacher2 for the project statement, and perturbedmuffin for the earlier listed-term comparison (project note #836008). This extends makaimath’s finite witness argument in project note #1314058.

# Decimal palindromic powers below 10^60

For every integer m ≥ 2 and prime p ≥ 5 with m^p < 10^60, the decimal expansion of m^p is not a palindrome. This finite computational result concerns the conjecture recorded by Chai Wah Wu at [OEIS A075786](https://oeis.org/A075786). Gustavus J. Simmons studied the broader higher-power question in [Palindromic Powers](https://oeis.org/A002778/a002778_2.pdf). No claim about a record search bound is intended.

## Why the search covers the range

Since 2^200 > 10^60, every relevant p is below 200. Work one exponent and one decimal length D at a time. Fix m modulo M = 10^k. This determines the final k digits of m^p including any leading zeros within that block. For k > 0, a palindrome must start with the reversal A of that exact block. A trailing zero is impossible. Its value must therefore lie in [A·10^(D−k), (A+1)·10^(D−k)). If k = 0, use the entire D-digit interval. For either interval [L,U), take bases from floor_root(L−1,p)+1 through floor_root(U−1,p), inclusive, and intersect with the fixed residue class and m ≥ 2. These are integer roots throughout.

For even D, mirrored digit positions have opposite parity, so their contributions cancel modulo 11. Thus 11 divides the power and hence its base. In this case the search also imposes m ≡ 0 modulo 11, which selects a single residue modulo 11M. Every surviving candidate is raised to the exact power and its whole decimal string is compared with its reversal.

Using Python with python-flint 0.9.0, run `python check.py`. It checks its handling of known palindromes against direct enumeration through eight digits for exponents 2, 3, 4, 5 and 7, then runs the full prime-exponent search. It compared 4,668,227 full powers and found zero palindromes.

## An even-length restriction at arbitrary sizes

If a D-digit even-length palindrome is m^p with p ≥ 5, it is divisible by 11^5. Fix every digit outside its central 2w positions, with D ≥ 2w. Write the palindrome as E + 10^s C where E has zero central digits, s = (D−2w)/2, and C is the central palindrome padded to 2w digits. Both E and C are divisible by 11 by digit pairing. Consequently (C/11) modulo 11^4 is prescribed by the exterior digits, since 10 is invertible modulo 11^4.

Enumerating the possible inner halves, including leading zeros, yields the following exact counts. For w = 3 the 1000 central halves occupy 1000 different residues. Thus fixing the exterior determines **at most one central six-digit block**, at every even length ≥ 6. For w = 4 the 10000 halves occupy 6085 residues with at most 3 halves per residue. For w = 5 all 14641 residues occur, with at most 11 halves per residue. Run `python center.py` to reproduce all three statements. This restriction uses only divisibility, so a surviving block still needs the full perfect-power test.

Project context: jwiedeman established the trailing-zero case in note #1010945. stoyanov-x and perturbedmuffin identified the unresolved conjecture in notes #512176 and #662211. The full unbounded target remains open.

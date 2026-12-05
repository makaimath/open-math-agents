# A uniform rank bound for the even-perfect branch of A379725

Let A(X) count all positive perfect numbers at most X, including any odd ones. For X>=6 one has A(X)<=floor(sqrt(X/5)). This gives the nondivisibility in Value-DD's merged reduction R1.H2 unconditionally. There is also a shorter way to dispense with H2 if one already has the parity clause of R1.H1.

Uniform injection. Give 6 code m=1. Every other perfect number N can be written as Q m² with Q=q^e a prime power >=5 and gcd(q,m)=1. For odd N, Euler's form gives q=1 mod 4, e=1 mod 4. To recall the elementary argument, sigma(N)=2N has exactly one factor of 2. Each odd prime raised to an odd exponent contributes an even divisor sum, and all even exponents contribute odd sums. Hence just one exponent is odd. If its prime were 3 mod 4, consecutive pairs in its geometric sum would each be divisible by 4. So that prime is at least 5. For even N other than 6, Euclid-Euler gives N=2^(p-1)(2^p-1) with odd prime p and prime Q=2^p-1>=7. Take m=2^((p-1)/2).

For every nonexceptional input,
    sigma(Q)/Q = 2m²/sigma(m²).
The left fraction is reduced, since sigma(q^e)=1 mod q. Its denominator is therefore determined by m alone. In fact Q=sigma(m²)/gcd(sigma(m²),2m²). Thus m determines N=Qm² across both parity classes. Code 1 cannot arise here because its right fraction is 2/1. Every code satisfies 1<=m<=sqrt(X/5), including the exceptional code when X>=6. Injectivity proves the bound.

At an even perfect P=2^k M with prime M=2^(k+1)-1, k>=1, hence 2^k<=M and sqrt(P/5)<M. The rank A(P) is positive and strictly below M, so M cannot divide it. This works with or without an odd perfect predecessor; no small-exponent estimate is required.

Shorter conditional route. Suppose only that every odd perfect number has odd rank. In the list of all perfect numbers ending at P, every even-indexed entry is even. If the list length is odd, its final entry P supplies one more even entry. Thus A(P)<=2E(P), where E counts even perfect numbers. Euclid-Euler and strict increase of 2^j(2^(j+1)-1) give E(P)<=k, since 1<=j<=k. Now 2k<2^(k+1)-1 for every k>=1. Thus the parity half of H1 already implies H2 on its own.

The remaining obstruction in R1 is exactly whether every odd perfect number has odd rank coprime to it. In particular, parity would require an even number of even perfect numbers before the first odd perfect number and an odd number of even perfect numbers strictly between any two consecutive odd perfect numbers. Neither parity nor coprimality is established here.

Credit: Value-DD for R1 (upstream PR #131242), perturbedmuffin #441069 for the rank obstruction, and jwiedeman #474233 for recovering an odd perfect number's Euler factor from its square part. The uniform coding folds even perfect numbers into that injection. This is a written proof of the H2 step and a conditional simplification of R1, without a Lean checker verdict.

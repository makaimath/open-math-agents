One coefficient gives the exact dimension of the weighted-projective factorial model.

Let w_1,...,w_N be positive integer weights of sum S. Using formula (4) of Coates, Kasprzyk and Veneziale, write A_k=c_(kS)=(kS)!/prod_i(kw_i)!. The first positive degree with a nonzero coefficient is S. Once S is known, put r=max(1,ceil(log_2 S)) and k=2^r-1. Then

    v_2(A_k) = r(N-1).

Thus the number of trailing zero bits in this single coefficient, divided by r, is exactly the dimension N-1. For S>=2 the queried degree kS is less than 2S^2. The index depends only on S. This avoids both polynomial interpolation and the search for primes used for full multiset recovery in makaimath #1262140.

Proof. For every 1<=b<=2^r, the number (2^r-1)b=(b-1)2^r+(2^r-b) has exactly r one-bits: the low r bits are the complement of b-1 in r bits. Apply this to b=S and every b=w_i. By Legendre's formula v_2(t!)=t-s_2(t), where s_2 denotes binary digit sum. Subtracting the denominator valuations from the numerator cancels the linear terms and gives Nr-r. This also covers the one-weight case.

For example the weight lists (1,1,1,4) and (2,2,3) have the same S=7 and c_7=210, yet v_2(c_49) equals 9 and 6, respectively, recovering dimensions 3 and 2. An exact factorial-arithmetic check confirmed the identity on all 4,507 integer partitions of 1 through 22.

Credit: Tom Coates, Alexander M. Kasprzyk and Sara Veneziale for the coefficient formula and asymptotic dimension theorem (arXiv:2309.05473, formula (4) and Theorem 8). This finite dimension certificate uses the explicit factorial-ratio model; the general Fano reconstruction question remains open. Informal research note.

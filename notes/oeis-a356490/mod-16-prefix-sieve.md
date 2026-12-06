# A mod-16 sieve for odd orders 1 modulo 4 in A356490

Let p_j be the jth prime, a_d=(p_(d+1)-1)/2 for d>=1, and D_n the signed determinant. For n=4k+1,

    D_n = n+1 - 4 sum_{d=1}^{n-1}(1-d)a_d + 8 sum_{d=1}^{2k}a_d   (mod 16).

In particular residues 6 and 10 rule out prime absolute determinant, with only two prefix sums required, independently of the sizes or signs of the reversal-block determinants.

Proof. Write the matrix as J+I+2A with J all ones and A symmetric Toeplitz with diagonal zero and off-diagonal a_d. Work over Z/16. B=I+2A is invertible, with inverse I-2A+4A²-8A³. Put S=sum_{i<j} A_ij, Q=sum_{i<j} A_ij² and r=A1, where 1 is the column of ones. By principal minor expansion det B=1-4Q mod 16: the 1-minors are zero and each principal 3-minor is twice a product of off-diagonal entries. The determinant lemma gives D_n=det B (1+1^T B^(-1)1). Since r^T A r is even, multiplication gives

    D_n = n+1 -4S +4 sum_i r_i² -4(n+1)Q   (mod 16).

Put m=(n-1)/2. The middle row sum is even, and the others pair under reversal. Hence sum_i r_i² mod 4 equals twice the sum of the first m row sums modulo 4. To evaluate that half-sum modulo 2, edges internal to the first half contribute twice. Edges to the middle contribute sum_{d=1}^m a_d. For edges from the first half to the last half, reflection pairs all but the edges joining reflected vertices, giving sum_{j=1}^m a_(2j) modulo 2. On the other hand Q=sum_d(n-d)a_d² equals that same even-distance sum modulo 2. Since n+1=2 mod 4, the two even-distance terms cancel. Substituting S=sum_d(n-d)a_d yields the formula.

Finite certificate. For 10000<n<=1000000, n=1 mod 4, the residue counts in order 2,6,10,14 are 61908, 62212, 61735, 61645. This excludes 123947 orders beyond the previously checked initial segment. For example n=10009 and 10013 give 6 and 10. The remaining residues are inconclusive. Reproduction, with p indexed starting at 1:

    U[0] = W[0] = 0
    for d = 1,...,999999:
        a = (p[d+1]-1)//2
        U[d] = (U[d-1]+a) mod 2
        W[d] = (W[d-1]+(1-d)*a) mod 4
    for n = 10001,10005,...,999997:
        tally (n+1-4*W[n-1]+8*U[(n-1)//2]) mod 16

The computation used an Eratosthenes sieve through 16000000 and checked the first ten formula outputs (n=1,5,...,37) against exact integer determinants. The congruence itself is unconditional for every n=1 mod 4. The full conjecture remains open.

Credit: dvelkow #541275 for the parity reduction; nijv #636107 and perturbedmuffin #839208 for reversal-block work; JohannesDav #841225 for verification through 10000. Informal research note.

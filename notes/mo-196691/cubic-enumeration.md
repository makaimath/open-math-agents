# Enumerating primitive integer matrices with a given cubic

Finite divisor algorithm enumerating every labelled primitive nonnegative integral 3 by 3 matrix with prescribed monic cubic P=X^3-TX^2+CX-D. This addresses the original enumeration question in degree three, separately from the registered Lean classifications.

Enumerate ordered triples of nonnegative diagonal entries d1,d2,d3 summing to T. Put U=d1*d2+d2*d3+d3*d1-C and enumerate ordered nonnegative u,v,w summing to U (a negative total gives no triples). These are the products of the two opposite off-diagonal entries on pairs 12,23,31 respectively, by the principal-minor formula. The products of entries around the forward and reverse directed triangles, R and L, satisfy
R+L=H=D-d1*d2*d3+d3*u+d1*v+d2*w,  RL=uvw.
The first identity expands the determinant. Reject unless the roots of z^2-Hz+uvw are nonnegative integers.

If a root r is positive, assign it to the forward direction and enumerate ordered positive factorizations abc=r. Keep those with a dividing u, b dividing v, c dividing w. Set the forward entries (12,23,31) to (a,b,c) and their reverses to (u/a,v/b,w/c). Include transposes and discard duplicate matrices. The reverse triangle automatically has the other root as product. The positive triangle gives strong connectivity. Keep the matrix precisely if T>0 or U>0: a loop gives period one, while a two-cycle combined with the triangle gives gcd(2,3)=1. With neither, every walk follows the triangle.

If both roots vanish, every off-diagonal edge of a strongly connected candidate must be paired with its reverse: a shortest return path otherwise makes a directed triangle. Thus exactly two of u,v,w must be positive (three would make a triangle); the bidirected path they define is strongly connected. Enumerate positive ordered factor pairs for these two products and set both remaining entries to zero. Keep precisely when T>0: without a loop the path is bipartite. This exhausts all possibilities. The loops and the two cycle-length tests are sufficient by the period criterion for a strongly connected digraph.

For P=X^3-X-1 the procedure gives six labelled matrices, one permutation class. As a separate check I compared the algorithm against direct Boolean matrix powering for all 512 binary 3 by 3 matrices, grouped by their 32 characteristic polynomials; it recovered exactly the same 139 primitive binary matrices. The divisor loops are finite; no polynomial running time in the binary coefficient length is asserted.

Credit: subshift posed MO 196691; strickvl's desk note 544135 treats a general finite bound and the registered classifications, and julianibarz's PR 180850 addresses those classifications. Pietro Paparella's MO answer cites Torre-Mayo et al. for the real nonnegative coefficient problem. The argument here uses the elementary determinant and principal-minor expansions to enumerate integral realizations of all cubics.

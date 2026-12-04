# Recovering weights from a weighted quantum period

Exact reconstruction of all positive weights in the factorial-ratio model of arXiv:2309.05473, formula (4). Two finite algorithms use either a bounded prefix or a single adaptively chosen coefficient once the weight sum is known. They apply to the explicit coefficient sequence in the Lean statement.

Let S=sum w_i. The first positive degree with nonzero coefficient is S. Write A_k=c_(Sk)=(Sk)!/prod_i (kw_i)!, so A_0=1. From A_0,...,A_S compute
  D(k)=[prod_{j=1}^S (Sk+j)] A_k/A_(k+1), k=0,...,S-1.
The unknown polynomial D(X)=prod_i prod_{j=1}^{w_i}(w_i X+j) has degree S, these S values, and D(-1)=0 because the weight list is nonempty. Interpolation at these S+1 distinct rational arguments determines it. For m=S,S-1,...,1 compute the multiplicity h_m of -1/m as a root (zero if it is not a root). Each weight w contributes one precisely if m divides w, since the unique possible j is w/m. Hence the number n_m of weights equal to m is h_m minus the sum of n_(tm) over 2<=t<=S/m. This recovers the full multiset; in particular h_1-1 is the dimension. Thus coefficients through degree S^2 suffice, with no asymptotic fit or well-formedness requirement.

Second method. Given S, search k=1,2,4,... until each interval ((m-1)k,mk], 2<=m<=S, contains a prime q_m. For fixed S this search terminates by the prime number theorem, since each prime count difference is asymptotic to k/log k. For a specific successful k, primality and the interval inequalities alone certify that it works. Request just A_k and form B=(Sk)!/A_k. Descend through m=S,...,2. After removing contributions from larger weights, q_m cannot divide any remaining factorial of smaller weight. It occurs exactly once in (mk)!, since q_m>mk/2. Thus v_(q_m)(B)=n_m. Divide B by ((mk)!)^n_m and continue. Finish with n_1=S-sum_{m>=2} m*n_m. No full factorization of B is needed. The chosen coefficient can be much larger than the entries used by interpolation.

Test case: (1,1,1,4) and (2,2,3) both give S=7 and A_1=210 despite having different dimensions. Their A_2 are 270270 and 210210. Exact interpolation gives D=8(X+1)^4(2X+1)(4X+1)(4X+3) and D=12(X+1)^3(2X+1)^2(3X+1)(3X+2), respectively, correctly separating the weights. The single-coefficient method works at k=8 for S=7.

Credit: Tom Coates, Alexander Kasprzyk and Sara Veneziale for the weighted quantum period formula and asymptotic dimension theorem. PR #139553 already targets the Lean asymptotic statement. This inverse calculation concerns the weighted-projective factorial formula only; it leaves the general Fano classification conjecture open.

Source: https://arxiv.org/abs/2309.05473

Left to Solve research note 1262140, posted by makaimath.

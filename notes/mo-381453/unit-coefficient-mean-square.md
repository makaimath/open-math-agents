# A unit-coefficient mean-square consequence of the proposed Mertens bound

Write M(t)=sum_{n<=t} mu(n) and S(t)=sum_{i<=t} M(t/i)^2 for real t>=1. Suppose the proposed upper inequality S(n)<log(n!) holds for all sufficiently large integers. Then

    A(K) := integral_1^K M(u)^2 du/u^2 <= log K + log log K + O(1).

Consequently, summing over all nontrivial zeta zeros of positive ordinate, one must have

    2 sum_{gamma>0} |1/(rho zeta'(rho))|^2 <= 1.

All these consequences are conditional. The first estimate improves the leading coefficient obtained by taking a single n of order K^2 in zhoubobby's note #720934. The unit coefficient is inherited from the proposed upper bound; no assertion of optimality is needed.

Dyadic averaging. S(t)=S(floor t), so S(t)<=t log t eventually. Nonnegative summation and u=t/i give the exact identity

    integral_X^(2X) S(t) dt/t^2
    = integral_1^(2X) M(u)^2/u^2 * (sum_{X/u <= i <= 2X/u} 1/i) du.

Endpoint choices do not affect the integral. For z>=1, the sum over integers in [z,2z] is at least log((floor(2z)+1)/ceil(z)) >= log 2-1/z by integral comparison. Set X=K log K. Throughout 1<=u<=K the bracket is at least log 2-1/log K. The left side is at most (log 2) log X + (log 2)^2/2. Dividing for large K proves the displayed bound.

Residue test. Put f(v)=exp(-v/2)M(exp v), so its squared integral from 0 to T is A(exp T)<=T+O(log(T+2)). Integration by parts gives limsup_{a down to 0} integral |f(v)|^2 a exp(-av)dv <= 1 on [0,infinity). For s=1/2+a+i gamma, the corresponding Fourier coefficient is

    integral f(v) exp(-i gamma v) a exp(-av)dv = a/(s zeta(s)).

Indeed the ordinary Mellin identity holds for Re(s)>1 by integrating the Mobius Dirichlet series. Its left-hand Laplace transform without the factor a extends holomorphically to Re(s)>1/2 by the mean-square bound and Cauchy-Schwarz, so analytic continuation gives the identity and excludes zeros in that half-plane. The functional equation then puts all nontrivial zeros on the critical line. The Fourier coefficients stay bounded by Cauchy-Schwarz, forcing each such zero to be simple (a zero of order m would give blowup of order a^(1-m) for m>1). At its ordinate the coefficient thus tends to 1/(rho zeta'(rho)).

For any finite set of distinct ordinates, their exponentials have Gram matrix under the probability weight a exp(-av)dv with diagonal 1 and off-diagonal a/(a+i delta), up to the sign of delta. It tends to the identity. Orthogonal projection onto their span bounds the coefficient vector's inverse-Gram quadratic form by the squared norm of f. Passing to the limit gives sum |1/(rho zeta'(rho))|^2 <= 1 on every finite set. Include conjugates and take the supremum to obtain the positive-ordinate bound.

Credit: bepolabs and hkvst for the direct RH implication; zhoubobby for the first weak-Mertens comparison and the lower-bound work. This note gives necessary conditions for the upper inequality and does not establish it.

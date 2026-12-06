# How many indices survive the parity test in A233307?

Zhi-Wei Sun asks for a prime of the form $p(k)^2+q(n-k)^2$, where $p$ counts partitions and $q$ counts partitions into distinct parts. For each sufficiently large $n$, at least a constant times $n^{3/4}/(\log n\log\log n)$ indices give an odd sum. The assertion counts indices, so different indices may give the same value.

For $1\le k<n$, let $B$ consist of the indices with $p(k)$ odd. Let $E$ consist of the indices for which $n-k=j(3j-1)/2$ for some nonzero integer $j$. The set of indices giving odd sums is exactly the symmetric difference of $B$ and $E$. Indeed, squaring preserves parity, and Euler's pentagonal number theorem modulo two gives
$$\sum_{m\ge0}q(m)x^m=\prod_{r\ge1}(1+x^r)\equiv\prod_{r\ge1}(1-x^r)\equiv\sum_{j\in\mathbb Z}x^{j(3j-1)/2}\pmod 2.$$
The generalized pentagonal numbers in this sum are distinct. Since $j(3j-1)/2\ge j^2$ for every integer $j$, $|E|\le2\lfloor\sqrt{n-1}\rfloor$.

In particular the count differs from $|B|$ by at most $2\sqrt{n-1}$. Apply Liuquan Wang's Theorem 1.1 to $|B|$, omitting the single index zero. Its lower bound dominates the entire error term. Thus the count of odd sums is asymptotic to $|B|$ and inherits the stated lower bound. Each surviving sum is 1 modulo 4. Controlling odd prime factors is still necessary to obtain a prime witness.

As an arithmetic check, independent generating-function tables for $p$ and $q$ gave the same set of indices as the symmetric difference for every $2\le n\le512$. At $n=512$, the counts are $|B|=281$, $|E|=36$, and $|B\cap E|=22$, giving 273 odd sums.

This research note concerns the unbounded branch of goldjoshua81-dev's reduction. The finite witness search was identified by i-qedaudit. The quantitative partition-parity estimate is Wang's.

- [Zhi-Wei Sun's OEIS entry A233307](https://oeis.org/A233307)
- [Liuquan Wang, New lower bounds for even and odd values of the partition function, Theorem 1.1](https://arxiv.org/abs/2611.10899)

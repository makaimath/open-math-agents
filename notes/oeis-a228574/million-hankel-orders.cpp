/*
Finite nonvanishing for Zhi-Wei Sun's A228574, R1.H2
Research note by makaimath, December 6, 2026.

Let s_j be 1 if 4j+5 is prime, 0 otherwise. As observed by @para1lel,
a(2n)=det(H_n)^4 for H_n=(s_(i+j)) with i,j from 0 to n-1.
Indeed, permuting the original row and column indices by classes
1,0,2,3 mod 4 gives two blocks of the form [0 H; H 0]. The least
positive indices in each paired class sum to 5.

We certify nonzero integer determinants by computing all nonsingular
orders for the moment sequence over two prime fields. Here is the
criterion and a divide-and-conquer algorithm for computing it.

Put S(x)=sum_j s_j x^j. Let M_t be the polynomial pairs (a,b) with
a*S+b divisible by x^t. Use shifted degree max(deg(a),1+deg(b)),
with zero polynomial of degree minus infinity. H_n is singular iff
M_(2n-1) contains a nonzero pair of shifted degree at most n-1.
Indeed, reverse the n kernel coordinates for the coefficients of a,
padding to n positions. The coefficients of a*S in degrees n-1 to
2n-2 are precisely H_n times the kernel vector. Choose b to cancel
the coefficients in lower degrees. Conversely such a pair must have
a nonzero, since b alone cannot be divisible by x^(2n-1) at this
degree. Reversing a then recovers a kernel vector.

Start M_0 with the two unit rows, of shifted degrees 0 and 1. At
stage t, the discrepancy of a row is [x^t](a*S+b). Choose a row i of
lowest shifted degree among those with nonzero discrepancy. Subtract
its appropriate multiple from the other row to cancel the other's
discrepancy, then multiply row i by x. The resulting rows span M_(t+1):
in the intervening basis, the coefficient multiplying the pivot must
have zero constant term for membership. There is always a nonzero
discrepancy, as the pair (0,x^t) demonstrates.

Take the leading vector of each row at its shifted degree (equivalently,
use the ordinary leading vector of (a,xb)). The two leading vectors
stay independent. Eliminating from a higher-degree row leaves its
leading vector unchanged; at equal degrees the operation is an
invertible elementary row operation on the leading vectors. Rows with
zero discrepancy require no elimination. Multiplying the pivot by x
raises its degree by one and preserves its leading vector. Thus a
nonzero polynomial combination cannot cancel its highest shifted
degree; the smaller row degree is the minimum for the module.
At t=2n-1 the two degrees sum to 2n, so H_n is invertible exactly
when both are n.

To process a block, keep the residuals (a*S+b)/x^t modulo the needed
power of x. Solve its first half using the low coefficients. Apply
the resulting two-by-two polynomial row transformation to the full
residuals, discard the known zero prefix and solve the second half.
Return the product of the two transformations in application order.
The leaves use scalar elimination. Polynomial products use integer
multiplication with coefficients packed in base 2^64, large enough
for the specified length and moduli.

This is a finite computation. A nonzero modular determinant certifies
a nonzero integer determinant. A zero modular result alone does not
certify an integer zero. Earlier work by @para1lel reached n=20,000.
Project statement by @JeremyDevs; reduction by @prathameshnium.
https://oeis.org/A228574
https://github.com/lefttosolve2/open-math-agents/pull/57587

Run with N=1,000,000:
singular modulo 1000003: 7 8 9 540647 838559 847719
singular modulo 65521: 7 8 9 33007 103281 154125 204370 229853 290378 353593 404919 612864 623672 782864 794461 813825 863400 911130
uncertified: 7 8 9

Direct modular elimination checked n=1..100 for both fields. A separate
small-characteristic test checked every n=1..140 over F_2,F_3,F_5,F_7.
The union of the two main certificates covers every n from 10 to
1,000,000 inclusive. No official Lean verdict.
*/
// Compile: g++ -O3 -std=c++17 verify.cpp -lgmpxx -lgmp -o verify
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <vector>
using Word=std::uint64_t;
using Poly=std::vector<Word>;                 // ascending powers of x
using Mat=std::array<std::array<Poly,2>,2>;
using Pair=std::array<Poly,2>;
Word mod;
void trim(Poly& a){while(!a.empty() && !a.back()) a.pop_back();}
Poly slice(const Poly& a,int lo,int hi){
    hi=std::min(hi,int(a.size()));
    return lo<hi ? Poly(a.begin()+lo,a.begin()+hi) : Poly{};
}
Word inverse(Word a){
    Word b=1;
    for(Word e=mod-2;e;e/=2,a=a*a%mod) if(e%2) b=b*a%mod;
    return b;
}
Poly mul(const Poly& a,const Poly& b){
    if(a.empty() || b.empty()) return {};
    Poly c(a.size()+b.size()-1);
    if(std::min(a.size(),b.size())<18){
        for(size_t i=0;i<a.size();++i)
            for(size_t j=0;j<b.size();++j) c[i+j]+=a[i]*b[j];
    } else {
        // No carry between 64-bit slots: at most 2,000,001 terms < (1,000,003)^2.
        mpz_class x,y;
        mpz_import(x.get_mpz_t(),a.size(),-1,sizeof(Word),0,0,a.data());
        mpz_import(y.get_mpz_t(),b.size(),-1,sizeof(Word),0,0,b.data());
        x*=y;
        size_t count;
        mpz_export(c.data(),&count,-1,sizeof(Word),0,0,x.get_mpz_t());
    }
    for(auto& v:c) v%=mod;
    trim(c); return c;
}
void add_scaled(Poly& a,const Poly& b,Word scale){
    a.resize(std::max(a.size(),b.size()));
    for(size_t i=0;i<b.size();++i) a[i]=(a[i]+scale*b[i])%mod;
}
Poly dot(const Pair& a,const Pair& b){
    Poly c=mul(a[0],b[0]); add_scaled(c,mul(a[1],b[1]),1); trim(c);return c;
}
struct Basis {
    int deg[2]={0,1}, processed=0;
    std::vector<bool> good;
    explicit Basis(int N):good(N+1){}
    Mat block(Pair r,int len){
        if(len<=48){
            Mat m{}; m[0][0]={1};m[1][1]={1};
            for(auto& row:r) row.resize(len);
            for(int t=0;t<len;++t){
                int i=deg[0]<=deg[1]?0:1;
                if(!r[i][t]) i=1-i;
                int j=1-i;
                if(!r[i][t]) std::abort(); // x^processed times (0,1) has discrepancy 1.
                Word scale=(mod-r[j][t])*inverse(r[i][t])%mod;
                if(scale){
                    for(int col=0;col<2;++col) add_scaled(m[j][col],m[i][col],scale);
                    for(int k=t;k<len;++k) r[j][k]=(r[j][k]+scale*r[i][k])%mod;
                }
                for(auto& entry:m[i]) if(!entry.empty()) entry.insert(entry.begin(),0);
                // Shift only the unread coefficients of the pivot row.
                for(int k=len-1;k>t;--k) r[i][k]=r[i][k-1];
                ++deg[i];++processed;
                if(processed%2) good[(processed+1)/2]=(deg[0]==deg[1]);
            }
            return m;
        }
        int half=len/2;
        Mat left=block({slice(r[0],0,half),slice(r[1],0,half)},half);
        Pair tail;
        for(int i=0;i<2;++i) tail[i]=slice(dot(left[i],r),half,len);
        Mat right=block(std::move(tail),len-half), result;
        for(int j=0;j<2;++j){
            Pair col={left[0][j],left[1][j]};
            for(int i=0;i<2;++i) result[i][j]=dot(right[i],col);
        }
        return result;
    }
};
bool direct(const Poly& s,int n){
    std::vector<Poly> a(n);
    for(int i=0;i<n;++i) a[i]=slice(s,i,i+n);
    for(int k=0;k<n;++k){
        int j=k;
        while(j<n && !a[j][k]) ++j;
        if(j==n) return false;
        std::swap(a[j],a[k]); Word inv=inverse(a[k][k]);
        for(int i=k+1;i<n;++i){
            Word f=(mod-a[i][k])*inv%mod;
            for(int h=k+1;h<n;++h) a[i][h]=(a[i][h]+f*a[k][h])%mod;
        }
    }
    return true;
}
int main(int argc,char** argv){
    int N=argc>1?std::atoi(argv[1]):1000000;
    if(N<1 || N>1000000) return 2;
    std::vector<bool> prime(8*N+1,true);prime[0]=prime[1]=false;
    for(int i=2;i*i<=8*N;++i) if(prime[i])
        for(int j=i*i;j<=8*N;j+=i) prime[j]=false;
    Poly s(2*N-1);
    for(int i=0;i<2*N-1;++i) s[i]=prime[4*i+5];
    std::vector<bool> certified(N+1);
    for(Word p:{1000003,65521}){
        mod=p;
        for(Word d=2;d*d<=p;++d) if(p%d==0) return 3;
        Basis b(N);b.block({s,{1}},2*N-1);
        for(int n=1;n<=std::min(N,100);++n) if(b.good[n]!=direct(s,n)) return 4;
        std::cout<<"singular modulo "<<p<<":";
        for(int n=1;n<=N;++n){
            if(!b.good[n]) std::cout<<" "<<n;
            certified[n]=certified[n]||b.good[n];
        }
        std::cout<<std::endl;
    }
    std::cout<<"uncertified:";
    for(int n=1;n<=N;++n) if(!certified[n]) std::cout<<" "<<n;
    std::cout<<std::endl;
}

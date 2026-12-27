// Integer residual for a proposed lower triangular complex Cholesky factor.
#include <cstdint>
#include <cstdlib>
#include <algorithm>
#include <vector>

using I = std::int64_t;
using B = std::int32_t;
extern "C" I residual(int n, const B *x, const B *y, const I *a, const I *b) {
    if (n<1 || n>6000) return -1;
    for (int i=0; i<n; ++i) {
        I sum=0;
        for (int j=0; j<n; ++j) {
            I u=x[i*n+j], v=y[i*n+j];
            if (j>i && (u || v)) return -1;
            if (std::abs(u)>(1LL<<28) || std::abs(v)>(1LL<<28)) return -1;
            sum+=u*u+v*v;
            if (sum>(1LL<<54)) return -1;
        }
    }
    std::vector<I> errors(n*n);
    #pragma omp parallel for schedule(dynamic,8)
    for(int i=0; i<n; ++i) {
        auto u=x+i*n, v=y+i*n;
        for (int j=0; j<=i; ++j) {
            auto p=x+j*n, q=y+j*n;
            I r=0, s=0;
            #pragma omp simd reduction(+:r,s)
            for (int k=0;k<=j;++k) {
                r+=I(u[k])*p[k]+I(v[k])*q[k];
                s+=I(v[k])*p[k]-I(u[k])*q[k];
            }
            I e=std::abs(a[i*n+j]-r)+std::abs(b[i*n+j]-s);
            errors[i*n+j]=errors[j*n+i]=e;
        }
    }
    I mx=0;
    for(int i=0;i<n;++i) {
        I sum=0;
        for(int j=0;j<n;++j) {
            sum+=errors[i*n+j];
            if(sum>(1LL<<55)) return -1;
        }
        mx=std::max(mx,sum);
    }
    return mx;
}

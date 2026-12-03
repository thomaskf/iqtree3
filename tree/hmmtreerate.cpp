//
//  hmmtreerate.cpp
//  tree
//
//  HMM over (tree, rate class), minimum run length L of the trees.
//  State (j, d, c): tree j, position d in the run (d = L-1 is free), rate c.
//

#include "hmmtreerate.h"
#include <cmath>
#include <cstring>
#include <vector>


namespace {

struct TrDim {
    int k, m, D, S;
    int st(int j, int d, int c) const { return (j * D + d) * m + c; }
};

// scaled emissions of site s
void siteEmis(const TrDim& z, const double* lnE, int s, double* E, double& mx) {
    int km = z.k * z.m;
    const double* e = lnE + (size_t)s * km;
    mx = e[0];
    for (int q = 1; q < km; q++)
        if (e[q] > mx) mx = e[q];
    for (int q = 0; q < km; q++)
        E[q] = exp(e[q] - mx);
}

// incoming mass before the rate transition
void preRate(const TrDim& z, const double* a, const double* A, double* u) {
    int k = z.k, m = z.m, D = z.D;
    for (int j = 0; j < k; j++)
        for (int c = 0; c < m; c++) {
            double x = 0.0;
            for (int i = 0; i < k; i++)
                if (D == 1 || i != j)
                    x += a[z.st(i, D - 1, c)] * A[i * k + j];
            u[z.st(j, 0, c)] = x;
            for (int d = 1; d < D; d++) {
                double y = a[z.st(j, d - 1, c)];
                if (d == D - 1)
                    y += a[z.st(j, D - 1, c)] * A[j * k + j];
                u[z.st(j, d, c)] = y;
            }
        }
}

// forward step from a (site t-1) to a2 (site t); returns the scaling constant
double fwdStep(const TrDim& z, const double* a, const double* A, const double* B, const double* E,
               double* u, double* a2) {
    int m = z.m;
    preRate(z, a, A, u);
    double s = 0.0;
    for (int j = 0; j < z.k; j++)
        for (int d = 0; d < z.D; d++)
            for (int c2 = 0; c2 < m; c2++) {
                double x = 0.0;
                for (int c = 0; c < m; c++)
                    x += u[z.st(j, d, c)] * B[c * m + c2];
                x *= E[j * m + c2];
                a2[z.st(j, d, c2)] = x;
                s += x;
            }
    for (int q = 0; q < z.S; q++)
        a2[q] /= s;
    return s;
}

// initial forward values (free states only); returns the scaling constant
double fwdInit(const TrDim& z, const double* p, const double* E, double* a) {
    double s = 0.0;
    memset(a, 0, sizeof(double) * z.S);
    for (int j = 0; j < z.k; j++)
        for (int c = 0; c < z.m; c++) {
            a[z.st(j, z.D - 1, c)] = p[j * z.m + c] * E[j * z.m + c];
            s += a[z.st(j, z.D - 1, c)];
        }
    for (int q = 0; q < z.S; q++)
        a[q] /= s;
    return s;
}

}

double hmmTrLike(int n, int k, int m, int L, const double* lnE, const double* A, const double* B,
                 const double* p) {
    TrDim z = {k, m, L, k * L * m};
    std::vector<double> a(z.S), a2(z.S), u(z.S), E(k * m);
    double mx;
    siteEmis(z, lnE, 0, E.data(), mx);
    double ll = log(fwdInit(z, p, E.data(), a.data())) + mx;
    for (int t = 1; t < n; t++) {
        siteEmis(z, lnE, t, E.data(), mx);
        ll += log(fwdStep(z, a.data(), A, B, E.data(), u.data(), a2.data())) + mx;
        a.swap(a2);
    }
    return ll;
}

double hmmTrEstep(int n, int k, int m, int L, const double* lnE, const double* A, const double* B,
                  const double* p, double* gamma, double* cntT, double* cntR) {
    TrDim z = {k, m, L, k * L * m};
    int S = z.S, D = L, km = k * m;
    // forward values kept every CKP sites (about sqrt(n))
    int CKP = (int)ceil(sqrt((double)n));
    if (CKP < 64) CKP = 64;
    if (CKP > n) CKP = n;
    int nck = (n + CKP - 1) / CKP;
    std::vector<double> ck((size_t)nck * S), cs(n), buf((size_t)CKP * S);
    std::vector<double> a(S), a2(S), u(S), v(S), y(S), b(S, 1.0), b0(S), E(km);
    double mx, ll = 0.0;

    // forward pass, keeping the checkpoints
    siteEmis(z, lnE, 0, E.data(), mx);
    cs[0] = fwdInit(z, p, E.data(), a.data());
    ll += log(cs[0]) + mx;
    memcpy(ck.data(), a.data(), sizeof(double) * S);
    for (int t = 1; t < n; t++) {
        siteEmis(z, lnE, t, E.data(), mx);
        cs[t] = fwdStep(z, a.data(), A, B, E.data(), u.data(), a2.data());
        ll += log(cs[t]) + mx;
        a.swap(a2);
        if (t % CKP == 0)
            memcpy(ck.data() + (size_t)(t / CKP) * S, a.data(), sizeof(double) * S);
    }

    // backward pass by segments
    memset(cntT, 0, sizeof(double) * k * k);
    memset(cntR, 0, sizeof(double) * m * m);
    for (int g = nck - 1; g >= 0; g--) {
        int t0 = g * CKP;
        int t1 = (t0 + CKP < n ? t0 + CKP : n) - 1;
        memcpy(buf.data(), ck.data() + (size_t)g * S, sizeof(double) * S);
        for (int t = t0 + 1; t <= t1; t++) {
            siteEmis(z, lnE, t, E.data(), mx);
            fwdStep(z, buf.data() + (size_t)(t - 1 - t0) * S, A, B, E.data(), u.data(), buf.data() + (size_t)(t - t0) * S);
        }
        for (int t = t1; t >= t0; t--) {
            const double* at = buf.data() + (size_t)(t - t0) * S;
            if (t < n - 1) {
                // b holds the backward values of site t+1
                double ct = cs[t + 1];
                siteEmis(z, lnE, t + 1, E.data(), mx);
                for (int j = 0; j < k; j++)
                    for (int d = 0; d < D; d++)
                        for (int c = 0; c < m; c++)
                            v[z.st(j, d, c)] = E[j * m + c] * b[z.st(j, d, c)];
                for (int j = 0; j < k; j++)
                    for (int d = 0; d < D; d++)
                        for (int c = 0; c < m; c++) {
                            double x = 0.0;
                            for (int c2 = 0; c2 < m; c2++)
                                x += B[c * m + c2] * v[z.st(j, d, c2)];
                            y[z.st(j, d, c)] = x;
                        }
                // expected rate transitions
                preRate(z, at, A, u.data());
                for (int j = 0; j < k; j++)
                    for (int d = 0; d < D; d++)
                        for (int c = 0; c < m; c++)
                            for (int c2 = 0; c2 < m; c2++)
                                cntR[c * m + c2] += u[z.st(j, d, c)] * B[c * m + c2] * v[z.st(j, d, c2)] / ct;
                // expected tree transitions (from free states) and backward values of site t
                for (int j = 0; j < k; j++)
                    for (int c = 0; c < m; c++) {
                        double af = at[z.st(j, D - 1, c)];
                        double bf = 0.0;
                        for (int i = 0; i < k; i++) {
                            double to = (i == j && D > 1) ? y[z.st(j, D - 1, c)] : y[z.st(i, 0, c)];
                            cntT[j * k + i] += af * A[j * k + i] * to / ct;
                            bf += A[j * k + i] * to;
                        }
                        for (int d = 0; d < D - 1; d++)
                            b0[z.st(j, d, c)] = y[z.st(j, d + 1, c)] / ct;
                        b0[z.st(j, D - 1, c)] = bf / ct;
                    }
                b.swap(b0);
            }
            for (int j = 0; j < k; j++)
                for (int c = 0; c < m; c++) {
                    double x = 0.0;
                    for (int d = 0; d < D; d++)
                        x += at[z.st(j, d, c)] * b[z.st(j, d, c)];
                    gamma[(size_t)t * km + j * m + c] = x;
                }
        }
    }
    return ll;
}

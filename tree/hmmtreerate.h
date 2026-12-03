//
//  hmmtreerate.h
//  tree
//
//  HMM over (tree, rate class) with a minimum run length on the tree chain
//

#ifndef hmmtreerate_h
#define hmmtreerate_h

// E-step of the tree x rate HMM
// n sites, k trees, m rate classes, minimum run length L of the tree chain
// lnE[s*k*m + j*m + c] : log-likelihood of site s (forward order) under tree j and rate class c
// A (k x k) : tree transitions, B (m x m) : rate transitions, p (k*m) : initial probabilities
// output: gamma (n x k*m) posteriors, cntT (k x k) and cntR (m x m) expected transition counts
// return: log-likelihood
double hmmTrEstep(int n, int k, int m, int L, const double* lnE, const double* A, const double* B,
                  const double* p, double* gamma, double* cntT, double* cntR);

// log-likelihood only (forward pass)
double hmmTrLike(int n, int k, int m, int L, const double* lnE, const double* A, const double* B,
                 const double* p);

#endif

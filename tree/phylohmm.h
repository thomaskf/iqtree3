//
//  phylohmm.h
//  tree
//
//  Created by Thomas Wong on 02/02/23.
//

#ifndef phylohmm_h
#define phylohmm_h

#define MIN_PROB 1e-10

#include "model/modelhmm.h"
#include "utils/optimization.h"

// using namespace std;

// compute the log of dotproduct of the logorithm arrays
inline double logDotProd(double* ln_x, double* ln_y, int n) {
    double max;
    size_t max_i;
    size_t i;
    double v;
    double ans;
    ASSERT(n >= 0);

    // find the max
    max = ln_x[0] + ln_y[0];
    max_i = 0;
    for (i = 1; i < static_cast<size_t>(n); i++) {
        v = ln_x[i] + ln_y[i];
        if (max < v) {
            max = v;
            max_i = i;
        }
    }
    // compute the dotproduct
    ans = 0.0;
    for (i = 0; i < max_i; i++) {
        ans += exp(ln_x[i] + ln_y[i] - max);
    }
    ans += 1.0;
    for (i = max_i+1; i < static_cast<size_t>(n); i++) {
        ans += exp(ln_x[i] + ln_y[i] - max);
    }
    return log(ans) + max;
}

class ModelHmm;
class ModelHmmGm;

/**
 HMM phylo model base class
 */
class PhyloHmm {
public:
    
    // constructor
    PhyloHmm();
    PhyloHmm(int n_site, int n_cat);
    
    //destructor
    ~PhyloHmm();
    
    // prerequisite for the following three functions:
    //     array site_like_cat has to be updated

    // compute backward log-likelihood
    double computeBackLike(bool showInterRst = false);

    // path with max log-likelihood
    double computeMaxPath();

    // optimize probabilities using EM algorithm
    double optimizeProbEM();
    
    // optimize the parameters, including the probability array and the transition matrix
    double optimizeParameters(double gradient_epsilon);

    // show the assignment of the categories along the sites
    // cat_assign_method:
    //  0 - the categories along sites is assigned according to the path with maximum probability (default)
    //  1 - the categories along sites is assigned according to the max posterior probability
    void showSiteCatMaxLike(ostream& out, bool show_assignment = true, int cat_assign_method = 0, int* numSiteCat = nullptr);
    
    // number of sites
    int nsite;
    
    // number of categories
    int ncat;
    
    // transition model
    ModelHmm* modelHmm;
    
    // Parameter: cat probability
    // prob[i] : probability of a site with cat i
    double* prob;
    // sum_i(prob[i]) = 1.0

    // Parameter: log values of cat probability
    // prob[i] : probability of a site with cat i
    double* prob_log;

    // log-likelihood values for each cat on every site
    // site_like_cat[i*ncat+j] = likelihood of site (nsite-i) for cat j
    double* site_like_cat;

    // assignment of categories along the sites with maximum likelihood value
    int* site_categories;

    // backward log-likelihood
    double backLogLike;
    
    // path log-likelihood
    double pathLogLike;

    // working array for computation of backward probabilities
    double* work_arr;

    // working array for computation of the assignment of category with maximum likelihood value
    // for each cat on every site, the category for next site with the max likelihood value
    int* next_cat;
    
    // log-likelihood values for each cat on every site
    // site_like_cat_fwd[i*ncat+j] = likelihood of site i for cat j
    double* site_like_cat_fwd;

    // backward array
    double* bwd_array;
    
    // forward array
    double* fwd_array;
    
    // marginal probabilities
    double* marginal_prob;
    
    // marginal transition probabilities
    double* marginal_tran;

    // compute backward log-likelihood
    // and all the intermediate results are saved in bwd_array array
    double computeBackLikeArray();

    // compute forward log-likelihood
    // and all the intermediate results are saved in fwd_array array
    double computeFwdLikeArray();

    // show the array site_like_cat
    // void showSiteLikeCat();
    
    // show the array TransiteLog
    // void showTransiteLog();

    // verify the backLikeArray and FwdLikeArray
    // void checkEachSiteBackFwdLikeArray();
    
    // compute the marginal probabilities for each site
    void computeMarginalProb(ostream* out = nullptr);

    // compute the marginal probabilities for transitions between every pair of sites
    void computeMarginalTransitProb();

    // tree x rate model (-hmm_rate), minimum run length (-hmm_min_len)

    // number of rate classes and minimum run length of the trees
    int nrate, minlen;

    // transition model of the rate classes
    ModelHmm* modelRate;

    // initial probabilities of the (tree, rate) states, prob_tr[j*nrate+c]
    double* prob_tr;

    // site_lh_tr[s*ncat*nrate + j*nrate + c]: site s, tree j, rate c
    double* site_lh_tr;

    // marginal probabilities, same layout
    double* marginal_prob_tr;

    // expected numbers of tree and rate transitions
    DoubleVector cnt_tree, cnt_rate;

    // rate class along the sites with max posterior probability
    int* site_rate_cat;

    bool isTreeRate() { return nrate > 1 || minlen > 1; }

    // set up the tree x rate model
    void initTreeRate(int n_rate, int min_len);

    // log-likelihood of the tree x rate model
    double computeTreeRateLike();

    // E-step; returns the log-likelihood
    double estepTreeRate();

    // initial probabilities from the marginal probabilities of the first site
    void setProbTreeRate();
    
private:

    // compute the log values of prob
    void computeLogProb();

    // transition probabilities of the trees and the rate classes
    void getTransitTreeRate(DoubleVector& A, DoubleVector& B);
};
#endif

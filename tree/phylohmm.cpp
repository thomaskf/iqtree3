//
//  phylohmm.h
//  tree
//
//  Created by Thomas Wong on 02/02/23.
//

#include "phylohmm.h"
#include "hmmtreerate.h"
#include "model/modelhmmgm.h"

PhyloHmm::PhyloHmm() {
    nsite = ncat = 0;
    prob = nullptr;
    prob_log = nullptr;
    site_like_cat = nullptr;
    site_categories = nullptr;
    work_arr = nullptr;
    next_cat = nullptr;
    bwd_array = nullptr;
    fwd_array = nullptr;
    marginal_prob = nullptr;
    marginal_tran = nullptr;
    nrate = minlen = 1;
    modelRate = nullptr;
    prob_tr = site_lh_tr = marginal_prob_tr = nullptr;
    site_rate_cat = nullptr;
}

PhyloHmm::PhyloHmm(int n_site, int n_cat) {
    
    nsite = n_site;
    ncat = n_cat;
    nrate = minlen = 1;
    modelRate = nullptr;
    prob_tr = site_lh_tr = marginal_prob_tr = nullptr;
    site_rate_cat = nullptr;
    
    // allocate memory for the arrays
    size_t prob_size = get_safe_upper_limit(ncat);
    size_t site_like_cat_size = get_safe_upper_limit(nsite) * ncat;
    size_t site_transition_size = get_safe_upper_limit(nsite-1) * ncat * ncat;
    
    prob = aligned_alloc<double>(prob_size);
    prob_log = aligned_alloc<double>(prob_size);
    site_like_cat = aligned_alloc<double>(site_like_cat_size);
    site_categories = aligned_alloc<int>(get_safe_upper_limit(nsite));
    work_arr = aligned_alloc<double>(prob_size * 2);
    next_cat = aligned_alloc<int>(site_like_cat_size);
    
    // allocate memory for the backward and forward algorithm
    site_like_cat_fwd = aligned_alloc<double>(site_like_cat_size);
    bwd_array = aligned_alloc<double>(site_like_cat_size);
    fwd_array = aligned_alloc<double>(site_like_cat_size);

    // allocate memory for the marginal probabilities
    marginal_prob = aligned_alloc<double>(site_like_cat_size);
    marginal_tran = aligned_alloc<double>(site_transition_size);

    // the probabilities are initialized as equally distributed
    double init_prob_value = 1.0/((double)ncat);
    for (size_t i = 0; i < ncat; i++)
        prob[i] = init_prob_value;
    computeLogProb();
}

PhyloHmm::~PhyloHmm() {
    aligned_free(prob);
    aligned_free(prob_log);
    aligned_free(site_like_cat);
    aligned_free(site_categories);
    aligned_free(work_arr);
    aligned_free(next_cat);
    
    aligned_free(site_like_cat_fwd);
    aligned_free(bwd_array);
    aligned_free(fwd_array);
    aligned_free(marginal_prob);
    aligned_free(marginal_tran);
    if (prob_tr) {
        aligned_free(prob_tr);
        aligned_free(site_lh_tr);
        aligned_free(marginal_prob_tr);
        aligned_free(site_rate_cat);
    }
    
    delete(modelHmm);
    if (modelRate)
        delete(modelRate);
}

// compute backward log-likelihood
// prerequisite: array site_like_cat has been updated (i.e. computeLogLikelihoodSiteTree() has been invoked)
// note: site_like_cat[i * ntree + j] : log-likelihood of site nsite-i-1 and tree j
double PhyloHmm::computeBackLike(bool showInterRst) {
    if (isTreeRate())
        return computeTreeRateLike();
    int showlines = 5;
    size_t pre_k = 0;
    size_t k;
    size_t i,j;
    double* pre_work;
    double* work;
    double* site_lh_arr;
    double* transit_arr;
    site_lh_arr = site_like_cat;
    memcpy(work_arr, site_lh_arr, sizeof(double) * ncat);
    pre_work = work_arr;
    for (i = 1; i < nsite; i++) {
        k = (pre_k + 1) % 2;
        work = work_arr + k * ncat;
        site_lh_arr += ncat;
        transit_arr = modelHmm->getTransitLog(nsite-static_cast<int>(i));
        for (j = 0; j < ncat; j++) {
            work[j] = logDotProd(transit_arr, pre_work, ncat) + site_lh_arr[j];
            transit_arr += ncat;
        }
        pre_k = k;
        pre_work = work;
        // show the intermediate results
        if (showInterRst && i <= showlines) {
            for (j = 0; j < ncat; j++) {
                if (j > 0)
                    cout << "\t";
                cout << work[j];
            }
            cout << endl;
        }
    }
    return logDotProd(prob_log, pre_work, ncat);
}

// path with max log-likelihood
double PhyloHmm::computeMaxPath() {
    if (isTreeRate()) {
        // tree x rate model: tree and rate class with max posterior probability
        estepTreeRate();
        for (int s = 0; s < nsite; s++) {
            double* mp = marginal_prob_tr + (size_t)s * ncat * nrate;
            int bj = 0, bc = 0;
            double bt = -1.0, br = -1.0;
            for (int j = 0; j < ncat; j++) {
                double x = 0.0;
                for (int c = 0; c < nrate; c++)
                    x += mp[j * nrate + c];
                if (x > bt) { bt = x; bj = j; }
            }
            for (int c = 0; c < nrate; c++) {
                double x = 0.0;
                for (int j = 0; j < ncat; j++)
                    x += mp[j * nrate + c];
                if (x > br) { br = x; bc = c; }
            }
            site_categories[s] = bj;
            site_rate_cat[s] = bc;
        }
        pathLogLike = 0.0;
        return pathLogLike;
    }
    size_t pre_k = 0;
    size_t i,j,k,l;
    double* pre_work;
    double* work;
    double* site_lh_arr;
    double* transit_arr;
    int* next_cat_arr;
    double v;
    site_lh_arr = site_like_cat;
    memcpy(work_arr, site_lh_arr, sizeof(double) * ncat);
    pre_work = work_arr;
    
    for (i = 1; i < nsite; i++) {
        k = (pre_k + 1) % 2;
        work = work_arr + k * ncat;
        site_lh_arr += ncat;
        // T(s) governs the site pair (s-1,s); here the current site is nsite-i-1
        transit_arr = modelHmm->getTransitLog(nsite-static_cast<int>(i));
        next_cat_arr = next_cat + (nsite - i - 1) * ncat;
        for (j = 0; j < ncat; j++) {
            work[j] = transit_arr[0] + pre_work[0];
            next_cat_arr[j] = 0;
            for (l = 1; l < ncat; l++) {
                v = transit_arr[l] + pre_work[l];
                if (work[j] < v) {
                    work[j] = v;
                    next_cat_arr[j] = (int) l;
                }
            }
            work[j] += site_lh_arr[j];
            transit_arr += ncat;
        }
        pre_k = k;
        pre_work = work;
    }
    
    // get the start with the max likelihood
    double max_log_like = prob_log[0] + pre_work[0];
    int max_cat = 0;
    for (j = 1; j < ncat; j++) {
        v = prob_log[j] + pre_work[j];
        if (max_log_like < v) {
            max_log_like = v;
            max_cat = (int) j;
        }
    }
    pathLogLike = max_log_like;
    
    // show the max log likelihood
    // cout << "The path with maximum log likelihood: " << pathLogLike << endl;

    // get the assignment of the categories along sites with maximum likelihood
    site_categories[0] = max_cat;
    for (i = 0; i < nsite - 1; i++) {
        max_cat = next_cat[(i * ncat) + max_cat];
        site_categories[i+1] = max_cat;
    }
    
    pathLogLike = max_log_like;

    if (verbose_mode >= VB_DEBUG) {
        // rescore the Viterbi path from site_categories; must equal pathLogLike
        size_t last = static_cast<size_t>(nsite - 1);
        double rescore = prob_log[site_categories[0]] + site_like_cat[last * ncat + site_categories[0]];
        for (i = 1; i < nsite; i++) {
            transit_arr = modelHmm->getTransitLog(static_cast<int>(i));
            rescore += transit_arr[site_categories[i-1] * ncat + site_categories[i]];
            rescore += site_like_cat[(last - i) * ncat + site_categories[i]];
        }
        double diff = fabs(rescore - pathLogLike);
        cout << "[HMM CHECK] Viterbi rescore = " << rescore << ", pathLogLike = " << pathLogLike
             << ", diff = " << diff << endl;
        if (diff > 1e-6 * (fabs(pathLogLike) + 1.0))
            cout << "[HMM CHECK] FAILED: Viterbi path does not rescore to pathLogLike" << endl;
        ASSERT(diff <= 1e-6 * (fabs(pathLogLike) + 1.0));
    }

    return max_log_like;
}

// optimize probabilities using EM algorithm
double PhyloHmm::optimizeProbEM() {
    if (isTreeRate()) {
        estepTreeRate();
        setProbTreeRate();
        return computeTreeRateLike();
    }
    size_t pre_k = 0;
    size_t k;
    size_t i,j;
    double* pre_work;
    double* work;
    double* site_lh_arr;
    double* transit_arr;
    site_lh_arr = site_like_cat;
    memcpy(work_arr, site_lh_arr, sizeof(double) * ncat);
    pre_work = work_arr;
    for (i = 1; i < nsite; i++) {
        k = pre_k ^ 1;
        work = work_arr + k * ncat;
        site_lh_arr += ncat;
        transit_arr = modelHmm->getTransitLog(nsite-static_cast<int>(i));
        for (j = 0; j < ncat; j++) {
            work[j] = logDotProd(transit_arr, pre_work, ncat) + site_lh_arr[j];
            transit_arr += ncat;
        }
        pre_k = k;
        pre_work = work;
    }
    
    k = pre_k ^ 1;
    work = work_arr + k * ncat;
    // compute the max among prob_log[0]+work[0],prob_log[1]+work[1],...
    for (j = 0; j < ncat; j++) {
        work[j] = prob_log[j] + pre_work[j];
    }
    double max = work[0];
    int max_j = 0;
    for (j = 1; j < ncat; j++) {
        if (max < work[j]) {
            max = work[j];
            max_j = (int) j;
        }
    }
    // exp(prob_log[i] + work[i] - max)
    for (j = 0; j < max_j; j++) {
        work[j] = exp(work[j] - max);
    }
    work[max_j] = 1.0;
    for (j = max_j+1; j < ncat; j++) {
        work[j] = exp(work[j] - max);
    }
    // compute the sum of them
    double sum_like = 0.0;
    for (j = 0; j < ncat; j++) {
        sum_like += work[j];
    }
    // set the new value of prob[i] = pre_work[i] / sum_like
    sum_like = 1.0 / sum_like;
    for (j = 0; j < ncat; j++) {
        prob[j] = work[j] * sum_like;
    }
    // the minimum value of prob cannot be lower than MIN_PROB
    bool exist_too_low_prob = false;
    for (j = 0; j < ncat; j++) {
        if (prob[j] < MIN_PROB) {
            prob[j] = MIN_PROB;
            exist_too_low_prob = true;
        }
    }
    if (exist_too_low_prob) {
        // compute the sum of them
        sum_like = 0.0;
        for (j = 0; j < ncat; j++) {
            sum_like += prob[j];
        }
        // set the new value of prob[i] = pre_work[i] / sum_like
        sum_like = 1.0 / sum_like;
        for (j = 0; j < ncat; j++) {
            prob[j] = prob[j] * sum_like;
        }
    }
    computeLogProb();
    
    return logDotProd(prob_log, pre_work, ncat);
}

// optimize the parameters, including the transition matrix and the probability array
double PhyloHmm::optimizeParameters(double gradient_epsilon) {
    // optimize the transition matrix
    
    double score;
    if (isTreeRate()) {
        // one EM step for the tree and rate transitions and the initial probabilities
        estepTreeRate();
        modelHmm->setTransitFromCounts(cnt_tree.data());
        if (nrate > 1)
            modelRate->setTransitFromCounts(cnt_rate.data());
        setProbTreeRate();
        return computeTreeRateLike();
    }
    score = modelHmm->optimizeParameters(gradient_epsilon);
    if (verbose_mode >= VB_MED) {
        cout << "after optimizing the transition matrix, HMM likelihood = " << score << endl;
        /*
        cout << "   modelHmm->tranSameCat : " << scientific << modelHmm->tranSameCat << endl;
        cout << "   1 - modelHmm->tranSameCat : " << scientific << 1.0 - modelHmm->tranSameCat << endl;
         */
    }
    // optimize the probability array
    score = optimizeProbEM();
    if (verbose_mode >= VB_MED) {
        cout << "after optimizing the probability array, HMM likelihood = " << score << endl;
        /*
        cout << "   probability array :";
        for (size_t i = 0; i < ncat; i++) {
            cout << " " << scientific << prob[i];
        }
        cout << endl;
        */
    }
    return score;
}

// show the assignment of the categories along the sites
// cat_assign_method:
//  0 - the categories along sites is assigned according to the path with maximum probability (default)
//  1 - the categories along sites is assigned according to the max posterior probability
void PhyloHmm::showSiteCatMaxLike(ostream& out, bool show_assignment, int cat_assign_method, int* numSiteCat) {
    int i,j;
    int* numSites; // number of sites for each category
    double* rateSites; // ratio of sites for each category
    int pre_max_cat;
    int pre_site;

    numSites = new int[nsite];
    memset(numSites, 0, sizeof(int) * nsite);
    rateSites = new double[nsite];

    if (show_assignment) {
        if (cat_assign_method == 0 && !isTreeRate())
            out << "The assignment of categories along sites according to the path with maximum probability." << endl;
        else
            out << "The assignment of categories along sites according to maximum posterior probability." << endl;
        out << "Sites\tCategory" << endl;
    }
    
    if (cat_assign_method == 0) {
        // the categories is assigned according to the path with maximum probability
        computeMaxPath();
        for (i=0; i<nsite; i++)
            numSites[site_categories[i]]++;
        if (show_assignment) {
            pre_max_cat = site_categories[0];
            pre_site = 0;
            for (i=1; i<nsite; i++) {
                if (site_categories[i] != pre_max_cat) {
                    out << "[" << pre_site + 1 << "," << i << "]\t" << pre_max_cat+1 << endl;
                    pre_max_cat = site_categories[i];
                    pre_site = i;
                }
            }
        }
    } else {
        // the categories along sites is assigned according to the max posterior probability
        computeMarginalProb();
        pre_max_cat = -1;
        pre_site = -1;
        double* mprob = marginal_prob;
        for (i=0; i<nsite; i++) {
            int cur_max_cat = 0;
            double cur_max_prob = mprob[0];
            for (j=1; j<ncat; j++) {
                if (mprob[j] > cur_max_prob) {
                    cur_max_cat = j;
                    cur_max_prob = mprob[j];
                }
            }
            if (cur_max_cat != pre_max_cat) {
                if (pre_site >= 0 && show_assignment)
                    out << "[" << pre_site + 1 << "," << i << "]\t" << pre_max_cat+1 << endl;
                pre_max_cat = cur_max_cat;
                pre_site = i;
            }
            mprob += ncat;
            numSites[pre_max_cat]++;
        }
    }
    if (show_assignment)
        out << "[" << pre_site + 1 << "," << i << "]\t" << pre_max_cat+1 << endl;
    
    for (i=0; i<ncat; i++)
        rateSites[i] = (double) numSites[i] / nsite;
    
    // show the statistics
    out << "Number of sites for each category:";
    for (i=0; i<ncat; i++)
        out << " " << numSites[i];
    out << endl;
    
    out << "Ratio of sites for each category:";
    for (i=0; i<ncat; i++)
        out << " " << fixed << setprecision(5) << rateSites[i];
    out << endl << endl;

    if (isTreeRate()) {
        out << "The trees along sites are assigned by max posterior probability (summed over the rate classes)." << endl;
        if (nrate > 1) {
            // rate classes along the sites
            if (cat_assign_method != 0)
                computeMaxPath();
            int* nr = new int[nrate];
            memset(nr, 0, sizeof(int) * nrate);
            out << endl << "The assignment of rate classes along sites according to maximum posterior probability." << endl;
            out << "Sites\tRateClass" << endl;
            int ps = 0;
            for (i = 0; i < nsite; i++) {
                nr[site_rate_cat[i]]++;
                if (i == nsite - 1 || site_rate_cat[i+1] != site_rate_cat[i]) {
                    out << "[" << ps + 1 << "," << i + 1 << "]\t" << site_rate_cat[i] + 1 << endl;
                    ps = i + 1;
                }
            }
            out << "Number of sites for each rate class:";
            for (i = 0; i < nrate; i++)
                out << " " << nr[i];
            out << endl;
            delete[] nr;
        }
    } else if (cat_assign_method == 0) {
        // show the max log likelihood
        out << "The path with maximum log likelihood: " << fixed << setprecision(5) << pathLogLike << endl;
    }
    
    // copy numSites to numSiteCat if numSiteCat is not nullptr
    if (numSiteCat)
        memcpy(numSiteCat, numSites, sizeof(int) * ncat);

    delete[] numSites;
    delete[] rateSites;
}

// compute the log values of prob
void PhyloHmm::computeLogProb() {
    size_t i;
    for (i = 0; i < ncat; i++) {
        prob_log[i] = log(prob[i]);
    }
}

// compute backward log-likelihood
// prerequisite: array site_like_cat has been updated (i.e. computeLogLikelihoodSiteTree() has been invoked)
// and save all the intermediate results to the bwd_array array
double PhyloHmm::computeBackLikeArray() {
    // pre_k is never used
    // size_t pre_k = 0;
    size_t k;
    double* pre_work;
    double* work;
    double* site_lh_arr;
    double* transit_arr;
    double score;
    site_lh_arr = site_like_cat;
    work = bwd_array + (nsite - 1) * ncat;
    memcpy(work, site_lh_arr, sizeof(double) * ncat);
    for (int i = nsite - 1; i >= 1; i--) {
        pre_work = work;
        work = bwd_array + (i - 1) * ncat;
        transit_arr = modelHmm->getTransitLog(static_cast<int>(i));
        site_lh_arr += ncat;
        for (size_t j = 0; j < ncat; j++) {
            work[j] = logDotProd(transit_arr, pre_work, ncat) + site_lh_arr[j];
            transit_arr += ncat;
        }
    }
    score = logDotProd(prob_log, work, ncat);
    return score;
}

// compute forward log-likelihood
// and save all the intermediate results to the fwd_array array
double PhyloHmm::computeFwdLikeArray() {
    double* pre_work;
    double* work;
    double* site_lh_arr;
    double* transit_arr;
    double* acc = new double[ncat];
    double* col = new double[ncat];
    double score;
    site_lh_arr = site_like_cat + (nsite-1) * ncat;
    work = fwd_array;
    memcpy(work, prob_log, sizeof(double) * ncat);
    for (int i = 1; i < nsite; i++) {
        pre_work = work;
        work += ncat;
        transit_arr = modelHmm->getTransitLog(static_cast<int>(i));
        for (size_t l = 0; l < ncat; l++)
            acc[l] = pre_work[l] + site_lh_arr[l];
        // transitLog[l*ncat+j] : cat l at site i-1 -> cat j at site i
        for (size_t j = 0; j < ncat; j++) {
            for (size_t l = 0; l < ncat; l++)
                col[l] = transit_arr[l * ncat + j];
            work[j] = logDotProd(col, acc, ncat);
        }
        site_lh_arr -= ncat;
    }
    score = logDotProd(site_lh_arr, work, ncat);
    delete[] acc;
    delete[] col;
    return score;
}

// verify the backLikeArray and FwdLikeArray
/* void PhyloHmm::checkEachSiteBackFwdLikeArray() {
    double score;
    double* f_array = fwd_array;
    double* b_array = bwd_array;
    for (int i=0; i<nsite; i++) {
        score = logDotProd(f_array, b_array, ncat);
        cout << i+1 << "\t" << score << endl;
        f_array += ncat;
        b_array += ncat;
    }
}*/

// compute the marginal probabilities for each site
void PhyloHmm::computeMarginalProb(ostream* out) {
    double score;
    double min_score = 0.0;
    double max_score = 0.0;
    double* f_array = fwd_array;
    double* b_array = bwd_array;
    double* mprob = marginal_prob;
    int i;

    if (isTreeRate()) {
        estepTreeRate();
        if (out == nullptr)
            return;
        int nq = ncat * nrate;
        *out << "# Marginal probabilities of (tree, rate class)" << endl << "Site";
        for (int j = 0; j < ncat; j++)
            for (int c = 0; c < nrate; c++)
                *out << "\tT" << j+1 << "_R" << c+1;
        *out << endl;
        for (i = 0; i < nsite; i++) {
            *out << i+1;
            for (int q = 0; q < nq; q++)
                *out << "\t" << marginal_prob_tr[(size_t)i * nq + q];
            *out << endl;
        }
        return;
    }
    
    // the backward and forward arrays are independent
    #pragma omp parallel sections num_threads(2) if (omp_get_max_threads() > 1)
    {
        #pragma omp section
        computeBackLikeArray();
        #pragma omp section
        computeFwdLikeArray();
    }

    if (out != nullptr) {
        *out << "# Marginal probabilities" << endl;
        *out << "Site";
        for (i=0; i<ncat; i++) {
            *out << "\tCat_" << i+1;
        }
        *out << endl;
    }
    for (i=0; i<nsite; i++) {
        if (out != nullptr)
            *out << i+1;
        score = logDotProd(f_array, b_array, ncat);
        for (size_t j=0; j<ncat; j++) {
            mprob[j] = exp(f_array[j]+b_array[j]-score);
            if (out != nullptr)
                *out << "\t" << mprob[j];
        }
        if (out != nullptr)
            *out << endl;
        f_array += ncat;
        b_array += ncat;
        mprob += ncat;
        if (i == 0 || score < min_score) min_score = score;
        if (i == 0 || score > max_score) max_score = score;
    }

    if (verbose_mode >= VB_DEBUG) {
        // logDotProd(fwd[t],bwd[t]) must be site-independent and equal the backward log-likelihood
        double back_like = computeBackLike();
        double spread = max_score - min_score;
        double dev = max(fabs(max_score - back_like), fabs(min_score - back_like));
        cout << "[HMM CHECK] fwd.bwd spread = " << spread << ", |fwd.bwd - backLike| = " << dev
             << " (backLike = " << back_like << ")" << endl;
        if (spread > 1e-6 || dev > 1e-6)
            cout << "[HMM CHECK] FAILED: fwd.bwd is not constant / differs from computeBackLike()" << endl;
        ASSERT(spread <= 1e-6 && dev <= 1e-6);
    }
}

// compute the marginal probabilities for transitions between every pair of sites
void PhyloHmm::computeMarginalTransitProb() {
    double score; // , sum;
    double* f_array = fwd_array;
    double* b_array = bwd_array + ncat;
    double* catlike_array = site_like_cat + (ncat * (nsite - 1));
    double* t_array;
    double* mprob = marginal_tran;
    double* t1 = new double[ncat * ncat];
    double* t2 = new double[ncat * ncat];
    int sq_ncat = ncat * ncat;
    int k;
    
    // the backward and forward arrays are independent
    #pragma omp parallel sections num_threads(2) if (omp_get_max_threads() > 1)
    {
        #pragma omp section
        computeBackLikeArray();
        #pragma omp section
        computeFwdLikeArray();
    }

    // cout << "Marginal transition probabilities:" << endl;
    for (int i=1; i<=nsite-1; i++) {
        // cout << "(" << i << "," << i+1 << ")";
        t_array = modelHmm->getTransitLog(static_cast<int>(i));
        k = 0;
        for (size_t j1=0; j1<ncat; j1++) {
            for (int j2=0; j2<ncat; j2++) {
                t1[k] = f_array[j1] + catlike_array[j1];
                t2[k] = b_array[j2] + t_array[k];
                k++;
            }
        }
        score = logDotProd(t1, t2, sq_ncat);
        // cout << "[" << score << "]";
        // sum = 0.0;
        for (k=0; k<sq_ncat; k++) {
            mprob[k] = exp(t1[k] + t2[k] - score);
            // NHANLT: sum is never used since the line " cout << " {" << sum << "}" << endl;" was commented
            // sum += mprob[k];
            // cout << " " << mprob[k];
        }
        // cout << " {" << sum << "}" << endl;
        f_array += ncat;
        b_array += ncat;
        catlike_array -= ncat;
        mprob += ncat * ncat;
    }
    delete[] t1;
    delete[] t2;
}

/* void PhyloHmm::showSiteLikeCat() {
    int k = 0;
    cout << "Array site_like_cat :" << endl;
    for (int i=0; i<nsite; i++) {
        cout << nsite - i;
        for (int j=0; j<ncat; j++) {
            cout << "\t" << site_like_cat[k++];
        }
        cout << endl;
    }
}*/

/* void PhyloHmm::showTransiteLog() {
    double* transit_arr = modelHmm->getTransitLog(1);
    int k = 0;
    cout << "Array TransiteLog :" << endl;
    for (int i=0; i<ncat; i++) {
        for (int j=0; j<ncat; j++) {
            if (j>0)
                cout << "\t";
            cout << transit_arr[k++];
        }
        cout << endl;
    }
}*/



//--------------------------------------------
// tree x rate model
//--------------------------------------------

// set up the tree x rate model
void PhyloHmm::initTreeRate(int n_rate, int min_len) {
    nrate = n_rate;
    minlen = min_len;
    size_t nq = (size_t)ncat * nrate;
    prob_tr = aligned_alloc<double>(get_safe_upper_limit(nq));
    site_lh_tr = aligned_alloc<double>(get_safe_upper_limit(nsite) * nq);
    marginal_prob_tr = aligned_alloc<double>(get_safe_upper_limit(nsite) * nq);
    site_rate_cat = aligned_alloc<int>(get_safe_upper_limit(nsite));
    for (size_t q = 0; q < nq; q++)
        prob_tr[q] = 1.0 / (double)nq;
    cnt_tree.assign(ncat * ncat, 0.0);
    cnt_rate.assign(nrate * nrate, 0.0);
    if (nrate > 1) {
        // general transition matrix of the rate classes, starting at 0.99 to stay
        modelRate = new ModelHmmGm(nrate);
        modelRate->useMinStran = false;
        modelRate->initialize_transitLog();
        modelRate->setPhyloHmm(this);
        DoubleVector init(nrate * nrate, 0.01 / (nrate - 1));
        for (int c = 0; c < nrate; c++)
            init[c * nrate + c] = 0.99;
        modelRate->setTransitFromCounts(init.data());
    }
}

// transition probabilities of the trees and the rate classes
void PhyloHmm::getTransitTreeRate(DoubleVector& A, DoubleVector& B) {
    double* la = modelHmm->getTransitLog(0);
    A.resize(ncat * ncat);
    for (int i = 0; i < ncat * ncat; i++)
        A[i] = exp(la[i]);
    B.assign(1, 1.0);
    if (nrate > 1) {
        double* lb = modelRate->getTransitLog(0);
        B.resize(nrate * nrate);
        for (int i = 0; i < nrate * nrate; i++)
            B[i] = exp(lb[i]);
    }
}

// log-likelihood of the tree x rate model
double PhyloHmm::computeTreeRateLike() {
    DoubleVector A, B;
    getTransitTreeRate(A, B);
    return hmmTrLike(nsite, ncat, nrate, minlen, site_lh_tr, A.data(), B.data(), prob_tr);
}

// E-step of the tree x rate model
double PhyloHmm::estepTreeRate() {
    DoubleVector A, B;
    getTransitTreeRate(A, B);
    double ll = hmmTrEstep(nsite, ncat, nrate, minlen, site_lh_tr, A.data(), B.data(), prob_tr,
                           marginal_prob_tr, cnt_tree.data(), cnt_rate.data());
    // marginal probabilities of the trees
    for (size_t s = 0; s < (size_t)nsite; s++)
        for (int j = 0; j < ncat; j++) {
            double x = 0.0;
            for (int c = 0; c < nrate; c++)
                x += marginal_prob_tr[(s * ncat + j) * nrate + c];
            marginal_prob[s * ncat + j] = x;
        }
    return ll;
}

// initial probabilities from the marginal probabilities of the first site
void PhyloHmm::setProbTreeRate() {
    int nq = ncat * nrate;
    double sum = 0.0;
    for (int q = 0; q < nq; q++) {
        prob_tr[q] = max(marginal_prob_tr[q], MIN_PROB);
        sum += prob_tr[q];
    }
    for (int q = 0; q < nq; q++)
        prob_tr[q] /= sum;
    for (int j = 0; j < ncat; j++) {
        prob[j] = 0.0;
        for (int c = 0; c < nrate; c++)
            prob[j] += prob_tr[j * nrate + c];
    }
    computeLogProb();
}

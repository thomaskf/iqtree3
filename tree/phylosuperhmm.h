//
//  phylosuperhmm.h
//
//  Created by Thomas Wong on 5/12/24.
//

#ifndef phylosuperhmm_h
#define phylosuperhmm_h

#include <stdio.h>
#include "phylosupertree.h"
#include "iqtreemixhmm.h"

class PhyloSuperHmm : public PhyloSuperTree
{
public:
    
    /**
     constructor
     */
    PhyloSuperHmm();
    
    /**
     constructor
     */
    PhyloSuperHmm(SuperAlignment *alignment, Params &params);
    
    /**
     destructor
     */
    ~PhyloSuperHmm() override;
    
    /**
     @return true if this is a mixture of trees, default: false
     */
    virtual bool isTreeMix() override { return true; }
    
    /**
     set minimum branch length
     */
    virtual void setMinBranchLen(Params& params);
    
    void initSettings(Params &params) override;
    
    virtual void initializeModel(Params &params, string model_name, ModelsBlock *models_block);
    
    /**
     * Generate the initial tree (usually used for model parameter estimation)
     */
    void computeInitialTree(LikelihoodKernel kernel, istream* in) override;
    
    void setRootNode(const char *my_root, bool multi_taxa) override;
    
    virtual void setParams(Params* params);

    // show the assignment of the categories along sites with max likelihood
    // cat_assign_method:
    //  0 - the categories along sites is assigned according to the path with maximum probability (default)
    //  1 - the categories along sites is assigned according to the max posterior probability
    void printResults(string prefix, string ext, int cat_assign_method);
    
    // get number of trees
    int getNumTrees();
    
    /**
        set checkpoint object
        @param checkpoint
    */
    virtual void setCheckpoint(Checkpoint *checkpoint);

    virtual void startCheckpoint();
    
    virtual void saveCheckpoint();
    
    virtual void restoreCheckpoint();

//    virtual ModelFactory* getModelFactory();
//
//    virtual ModelSubst* getModel();

//    virtual RateHeterogeneity* getRate();

    /**
     * save branch lengths into a vector
     */
    void saveBranchLengths(DoubleVector &lenvec, int startid, PhyloNode *node, PhyloNode *dad);

    /**
     * restore branch lengths from a vector previously called with saveBranchLengths
     */
    void restoreBranchLengths(DoubleVector &lenvec, int startid, PhyloNode *node, PhyloNode *dad);
    
    void saveModelCheckpoint();

    void restoreModelCheckpoint();

    /**
        test the best number of threads
    */
    virtual int testNumThreads();

    /**
        compute the weighted average of branch lengths over partitions
    */
    virtual void computeBranchLengths();

    /**
     * Return the tree string contining taxon names and branch lengths
     * @return
     */
    virtual string getTreeString();

    virtual void printResultTree(string suffix);
    
    // optimize the parameters with the branch lengths shared across partitions (-q or -p)
    double optimizeLinkedBrlen(bool write_info, double logl_epsilon);

    // optimize the shared branch lengths of all trees
    void optimizeSharedBranches();

    // optimize the rate of each partition (-p)
    void optimizePartRates();

    // normalize the partition rates to mean 1 (-p)
    void normalizePartRates();

    // whether the branch lengths are shared across partitions (-q or -p)
    bool isBrlenLinked;

    // +TR with -q or -p: the shared branches with the same split across the trees
    struct SharedBranch { int tree; PhyloNode *node1, *node2; };
    vector<vector<SharedBranch> > branch_groups;

    // build the branch groups and set each group to its average length (+TR)
    void initBranchGroups();

    // optimize the length of each branch group (+TR)
    void optimizeBranchGroups(double logl_epsilon);

    // number of shared branch length parameters
    int getNSharedBranches();

    // whether the MAST model is used instead of HMM-MAST
    bool isMast() { return params->treemix_optimize_methods == "mast"; }

    // a set of phylosupertrees
    vector<PhyloSuperTree*> superTreeSet;
};

#endif

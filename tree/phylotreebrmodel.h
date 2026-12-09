//
//  phylotreebrmodel.h
//  tree
//
//  Created by Thomas Wong on 28/01/25.
//

#ifndef phylotreebrmodel_h
#define phylotreebrmodel_h

#include "iqtree.h"
#include "model/modelbranch.h"

class PhyloTreeBranchModel : public IQTree
{
public:
    
    /**
     * default constructor
     */
    PhyloTreeBranchModel();

    /**
     * Constructor with given alignment
     * @param alignment
     */
    PhyloTreeBranchModel(Alignment *aln);
    
    /**
     * default destructor
     */
    ~PhyloTreeBranchModel();

    virtual void initializeModel(Params &params, string model_name, ModelsBlock *models_block);

    /**
     *      return the associated substitution model
     */

    virtual ModelSubst *getModel() {
        return br_models;
    }

    virtual ModelSubst* getModel(int hal_id);

    virtual ModelFactory *getModelFactory() {
        return model_factory;
    }

    virtual ModelFactory* getModelFactory(int hal_id);
    
    /**
        obtain the root frequency vector
    */
    virtual void getRootFrequency(double *state_freq);

    /*
     * check how many different branch models from the tree
     */
    int numBranchModels(Node *node = NULL, Node *dad = NULL);
    
    /*
     * obtain the user input model parameters
     */
    void getUserInputModelParams(vector<string> &modelparams, Node *node = NULL, Node *dad = NULL);

    /**
        @return true as this is a branch model (i.e. each branch has different substitution model)
     */
    virtual bool isBranchModel() { return true; }

    /**
        @return number of branch models, default: 1
    */
    virtual int getNumBrModel();

    // exclude NNI on edges incident to the root-neighbour node, else NNI relocates the root off the clade boundary
    virtual void getNNIBranches(SplitIntMap &tabuSplits, SplitIntMap &candidateSplitHash, Branches &nonNNIBranches, Branches &outBranches, Node *dad = nullptr, Node *node = nullptr);
    virtual void getStableBranches(SplitIntMap &candSplits, double supportValue, Branches &outBranches, Node *dad = nullptr, Node *node = nullptr);
    virtual void filterNNIBranches(vector<NNIMove> &appliedNNIs, Branches &outBranches);

    virtual void computeTipPartialLikelihood();

    virtual double computeLikelihood(double *pattern_lh = NULL, bool save_log_value = true);
    
    virtual void computePtnInvar();

    virtual string optimizeModelParameters(bool printInfo, double logl_epsilon);

    int getNParameters();

    string buildBranchModelConstraintNewick();

    void applyConstraintGrouping(MTree &constraint);

    // zero every branchmodel_id so a constraint applies to a clean slate
    void resetBranchModelIds(Node *node = NULL, Node *dad = NULL);

    // IQTREE_DUMP_BRANCH_IDS=1 / -v: print every edge's branchmodel_id
    void dumpBranchModelIds(const char *where);
    
        /**
     model factories
     */
    vector<ModelFactory*> model_facts;
    
    /**
     corresponding branch model
     */
    ModelBranch* br_models;
    
    // has the model been initialized
    bool model_initialized;
    
private:
    // original site rate model
    vector<RateHeterogeneity*> orig_site_rate_models;
    // original sub model
    ModelSubst* orig_sub_model;
};

#endif /* phylotreebrmodel_h */

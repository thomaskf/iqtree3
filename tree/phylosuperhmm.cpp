//
//  phylosuperhmm.cpp
//
//  Created by Thomas Wong on 5/12/24.
//

#include "phylosuperhmm.h"
#include "phylosupertreeplen.h"

// the k-th trees of all partitions with shared branch lengths (-q or -p)
class PhyloSuperTreePlenHmm : public PhyloSuperTreePlen
{
public:
    PhyloSuperTreePlenHmm(SuperAlignment *alignment, int partition_type) : PhyloSuperTreePlen(alignment, partition_type, false) {}

    // the partition trees keep their own buffers
    virtual void initializeAllPartialLh() override;

    // set the length of a branch and return the log-likelihood
    double computeBranchLh(PhyloNode *node1, PhyloNode *node2, double len) {
        current_it = (PhyloNeighbor*) node1->findNeighbor(node2);
        current_it_back = (PhyloNeighbor*) node2->findNeighbor(node1);
        return -computeFunction(len);
    }

    // clear the partial likelihoods of the partition trees affected by a branch
    void clearBranch(PhyloNode *node1, PhyloNode *node2) {
        SuperNeighbor *nei1 = (SuperNeighbor*) node1->findNeighbor(node2);
        SuperNeighbor *nei2 = (SuperNeighbor*) node2->findNeighbor(node1);
        for (int part = 0; part < size(); part++) {
            PhyloNeighbor *nei1_part = nei1->link_neighbors[part];
            PhyloNeighbor *nei2_part = nei2->link_neighbors[part];
            if (nei1_part && nei2_part) {
                ((PhyloNode*)nei1_part->node)->clearReversePartialLh((PhyloNode*)nei2_part->node);
                ((PhyloNode*)nei2_part->node)->clearReversePartialLh((PhyloNode*)nei1_part->node);
            }
            part_info[part].cur_score = 0.0;
        }
    }
};

// get the trees inside the infile
void getTreesInFile(char* infile, vector<string>& treestrs) {
    ifstream fin;
    string aline;
    string tree_str = "";
    size_t i;
    fin.open(infile);
    while (getline(fin,aline)) {
        for (i=0; i<aline.length(); i++) {
            if (aline[i] >= '!' && aline[i] <= '~') {
                tree_str.append(1, aline[i]);
                if (aline[i] == ';') {
                    treestrs.push_back(tree_str);
                    tree_str = "";
                }
            }
        }
    }
    fin.close();
    if (tree_str.length() > 0)
        treestrs.push_back(tree_str);
}

// get number of trees inside the infile
int getNumTreesInFile(char* infile) {
    ifstream fin;
    string aline;
    size_t i;
    int ntree = 0;
    fin.open(infile);
    while (getline(fin,aline)) {
        for (i=0; i<aline.length(); i++) {
            if (aline[i] == ';') {
                ntree++;
            }
        }
    }
    fin.close();
    return ntree;
}

/**
    constructor
*/
PhyloSuperHmm::PhyloSuperHmm() : PhyloSuperTree() {
    isBrlenLinked = false;
}

/**
 constructor
 */
PhyloSuperHmm::PhyloSuperHmm(SuperAlignment *alignment, Params &params) : PhyloSuperTree(alignment,false,false) {
    ASSERT(strlen(params.user_file) > 0);
    int ntree = getNumTreesInFile(params.user_file);
    int npart = alignment->partitions.size();
    size_t i, j;
    
    // Create a set of IQTreeMixHmm
    for (i = 0; i < npart; i++) {
        push_back(new IQTreeMixHmm(params, alignment->partitions[i]));
    }

    isBrlenLinked = (params.partition_type == BRLEN_FIX || params.partition_type == BRLEN_SCALE);
    for (i = 0; i < npart && isBrlenLinked; i++) {
        ((IQTreeMixHmm*) at(i))->isBrlenLinked = true;
        part_info[i].part_rate = 1.0;
    }

    for (i = 0; i < ntree; i++) {
        PhyloSuperTree* stree;
        if (isBrlenLinked)
            stree = new PhyloSuperTreePlenHmm(alignment, params.partition_type);
        else
            stree = new PhyloSuperTree(alignment, false, false);
        for (j = 0; j < npart; j++) {
            IQTreeMixHmm* mtreeHmm = (IQTreeMixHmm*) at(j);
            stree->push_back(mtreeHmm->at(i));
            stree->part_info[j].part_rate = 1.0;
        }
        superTreeSet.push_back(stree);
    }
}

void PhyloSuperTreePlenHmm::initializeAllPartialLh() {
    if (!central_partial_lh)
        central_partial_lh = aligned_alloc<double>(1);
}

/**
 destructor
 */
PhyloSuperHmm::~PhyloSuperHmm() {
    model_factory = nullptr;
    model = nullptr;
    site_rate = nullptr;
    for (reverse_iterator it = rbegin(); it != rend(); it++) {
        delete (*it);
    }
    clear();
}

/**
    set minimum branch length
*/
void PhyloSuperHmm::setMinBranchLen(Params& params) {
    
    if (params.min_branch_length <= 0.0) {
        params.min_branch_length = MAST_MIN_BRANCH_LEN;
    }
    cout << setprecision(7) << "Minimum branch length is set to " << params.min_branch_length << endl;
}

void PhyloSuperHmm::initSettings(Params &params) {
    IQTree::initSettings(params);
    // setLikelihoodKernel(params.SSE);
    // setNumThreads(params.num_threads);
    int ntree = superTreeSet.size();
    int npart = size();
    size_t i, j;
    for (i = 0; i < ntree; i++) {
        superTreeSet[i]->IQTree::initSettings(params);
    }
    for (i = 0; i < npart; i++) {
        IQTreeMixHmm* treeMixHmm = (IQTreeMixHmm*) at(i);
        treeMixHmm->initSettings(params);
    }
}

void PhyloSuperHmm::initializeModel(Params &params, string model_name, ModelsBlock *models_block) {
    if (params.treemix_optimize_methods != "hmm" && params.treemix_optimize_methods != "mast") {
        outError("Tree mixture model on partitioned alignment only supports HMM-MAST (-hmmster) and MAST");
    }
    if (params.treemix_optimize_methods == "mast" && (params.link_alpha || params.link_model))
        outError("--link-alpha and --link-model are not supported for MAST on partitioned alignment");
    if (isBrlenLinked && (params.fixed_branch_length == BRLEN_FIX || params.link_alpha || params.link_model))
        outError("-blfix, --link-alpha and --link-model are not supported for tree mixture with -q or -p");
    int npart = size();
    size_t i;
    IQTree::initializeModel(params, model_name, models_block);
    if (model_name == "")
        model_name = params.model_name;
    for (i = 0; i < npart; i++) {
        IQTreeMixHmm* treeMixHmm = (IQTreeMixHmm*) at(i);
        treeMixHmm->initializeModel(params, model_name, models_block);
        if (isBrlenLinked && treeMixHmm->aln->seq_type == SEQ_CODON)
            outError("Codon data is not supported for tree mixture with -q or -p");
    }
    // re-link the trees
    for (i = 0; i < superTreeSet.size(); i++) {
        if (superTreeSet[i]->rooted)
            superTreeSet[i]->convertToUnrooted();
        superTreeSet[i]->PhyloSuperTree::linkTrees();
        if (isBrlenLinked)
            ((PhyloSuperTreePlen*)superTreeSet[i])->mapBranchLen();
    }
    if (isBrlenLinked && ((IQTreeMixHmm*) at(0))->isEdgeLenRestrict)
        initBranchGroups();
}

/**
 * Generate the initial tree (usually used for model parameter estimation)
 */
void PhyloSuperHmm::computeInitialTree(LikelihoodKernel kernel, istream* in) {
    if(!params->user_file) {
        outError("Tree mixture model on partitioned alignment must have input trees");
    }
    ifstream fin;
    fin.open(params->user_file);
    for (int i = 0; i < superTreeSet.size(); i++) {
        superTreeSet[i]->computeInitialTree(kernel, &fin);
        superTreeSet[i]->mapTrees();
    }
    fin.close();
    // compute the initial tree individually.
    int npart = size();
    for (int i = 0; i < npart; i++) {
        stringstream ss;
        IQTreeMixHmm* tmixhmm = (IQTreeMixHmm*) at(i);
        for (int j = 0; j < tmixhmm->size(); j++)
            tmixhmm->at(j)->printTree(ss, WT_NEWLINE);
        ss.seekg(ios_base::beg);
        tmixhmm->computeInitialTree(kernel, &ss);
    }
    // re-link the trees
    for (int i = 0; i < superTreeSet.size(); i++)
        superTreeSet[i]->PhyloSuperTree::linkTrees();
    if (isBrlenLinked) {
        // the shared branch lengths start from the weighted averages
        isBrlenLinked = false;
        computeBranchLengths();
        isBrlenLinked = true;
        for (int i = 0; i < superTreeSet.size(); i++)
            ((PhyloSuperTreePlen*)superTreeSet[i])->mapBranchLen();
    }
}

void PhyloSuperHmm::setRootNode(const char *my_root, bool multi_taxa) {
    for (int i = 0; i < superTreeSet.size(); i++)
        superTreeSet[i]->setRootNode(my_root, multi_taxa);
}

// show the assignment of the categories along sites with max likelihood
// cat_assign_method:
//  0 - the categories along sites is assigned according to the path with maximum probability (default)
//  1 - the categories along sites is assigned according to the max posterior probability
void PhyloSuperHmm::printResults(string prefix, string ext, int cat_assign_method) {
    if (size() == 0)
        return;
    
    iterator it = begin();
    int ntree = ((IQTreeMixHmm*)(*it))->size();
    int* numSiteCat = new int[ntree];
    int* numSiteCatTot = new int[ntree];
    int numSiteSum = 0;
    int k;
    memset(numSiteCatTot, 0, sizeof(int)*ntree);
    for (iterator it = begin(); it != end(); it++) {
        string name = (*it)->aln->name;
        replace_if(name.begin(), name.end(), [](char c) { return c == '/' || c == '\\' || c == ':'; }, '_'); // no path in file name
        string filename = prefix + "." + name + ext;
        ((IQTreeMixHmm*)(*it))->printResults(filename.c_str(), cat_assign_method, numSiteCat);
        for (k = 0; k < ntree; k++)
            numSiteCatTot[k] += numSiteCat[k];
    }
    for (k = 0; k < ntree; k++)
        numSiteSum += numSiteCatTot[k];
    
    // print out overall percentage of sites over the trees
    cout << "Overall percentage of sites over the trees:";
    for (k = 0; k < ntree; k++)
        cout << " " << (double) numSiteCatTot[k] / numSiteSum;
    cout << endl;
    
    delete[] numSiteCat;
    delete[] numSiteCatTot;
}

// get number of trees
int PhyloSuperHmm::getNumTrees() {
    return superTreeSet.size();
}

/**
    set checkpoint object
    @param checkpoint
*/
void PhyloSuperHmm::setCheckpoint(Checkpoint *checkpoint) {
    size_t i;
    int ntree = superTreeSet.size();
    int npart = size();
    IQTree::setCheckpoint(checkpoint);
    for (i=0; i<ntree; i++) {
        superTreeSet[i]->IQTree::setCheckpoint(checkpoint);
    }
    for (i=0; i<npart; i++) {
        IQTreeMixHmm* treemixhmm = (IQTreeMixHmm*) at(i);
        treemixhmm->setCheckpoint(checkpoint);
    }
}

void PhyloSuperHmm::startCheckpoint() {
    checkpoint->startStruct("PhyloSuperHmm" + convertIntToString(getNumTrees()));
}

void PhyloSuperHmm::saveCheckpoint() {
    size_t i,j;
    int ntree = superTreeSet.size();
    int npart = size();
    startCheckpoint();
    // save the trees
    for (i=0; i<ntree; i++) {
        checkpoint->startStruct("Tree" + convertIntToString(i+1));
        superTreeSet[i]->saveCheckpoint();
        checkpoint->endStruct();
    }
    // save the tree weights
    for (i=0; i<npart; i++) {
        IQTreeMixHmm* treemixhmm = (IQTreeMixHmm*) at(i);
        checkpoint->startStruct("Part" + convertIntToString(i+1));
        CKP_ARRAY_SAVE(ntree, &(treemixhmm->weights[0]));
        checkpoint->endStruct();
    }
    endCheckpoint();
}

void PhyloSuperHmm::restoreCheckpoint() {
    size_t i,j;
    int ntree = superTreeSet.size();
    int npart = size();
    startCheckpoint();
    // load the trees
    for (i=0; i<ntree; i++) {
        checkpoint->startStruct("Tree" + convertIntToString(i+1));
        if (isBrlenLinked && !getModelFactory() && checkpoint->hasKeyPrefix(""))
            outError("Resuming tree mixture with -q or -p is not supported. Please rerun with -redo");
        superTreeSet[i]->restoreCheckpoint();
        checkpoint->endStruct();
    }
    // save the tree weights
    for (i=0; i<npart; i++) {
        IQTreeMixHmm* treemixhmm = (IQTreeMixHmm*) at(i);
        checkpoint->startStruct("Part" + convertIntToString(i+1));
        if (CKP_ARRAY_RESTORE(ntree, &(treemixhmm->weights[0]))) {
            for (j = 0; j < ntree; j++) {
                treemixhmm->weight_logs[j] = log(treemixhmm->weights[j]);
            }
        }
        checkpoint->endStruct();
    }
    endCheckpoint();
    clearAllPartialLH();
}

void PhyloSuperHmm::setParams(Params* params) {
    int ntree = superTreeSet.size();
    int npart = size();
    IQTree::setParams(params);
    size_t i;
    for (i=0; i<ntree; i++)
        superTreeSet[i]->IQTree::setParams(params);
    for (i=0; i<npart; i++)
        at(i)->setParams(params);
}

/**
 * save branch lengths into a vector
 */
void PhyloSuperHmm::saveBranchLengths(DoubleVector &lenvec, int startid, PhyloNode *node, PhyloNode *dad) {
    ASSERT(getNMixlen() == 1); // supertree and treemixlen not allowed together
    int totalBranchNum = branchNum * getNMixlen();
    int ntree = superTreeSet.size();
    int npart = size();
    size_t i, j;
    for (i = 0; i < ntree; i++) {
        for (j = 0; j < npart; j++) {
            totalBranchNum += superTreeSet[i]->at(j)->branchNum * superTreeSet[i]->at(j)->getNMixlen();
        }
    }
    lenvec.resize(startid + totalBranchNum);

    PhyloTree::saveBranchLengths(lenvec, startid);
    startid += branchNum * getNMixlen();
    for (i = 0; i < ntree; i++) {
        for (j = 0; j < npart; j++) {
            superTreeSet[i]->at(j)->saveBranchLengths(lenvec, startid);
            startid += superTreeSet[i]->at(j)->branchNum * superTreeSet[i]->at(j)->getNMixlen();
        }
    }
}

/**
 * restore branch lengths from a vector previously called with saveBranchLengths
 */
void PhyloSuperHmm::restoreBranchLengths(DoubleVector &lenvec, int startid, PhyloNode *node, PhyloNode *dad) {
    int ntree = superTreeSet.size();
    int npart = size();
    size_t i, j;
    PhyloTree::restoreBranchLengths(lenvec, startid);
    startid += branchNum * getNMixlen();
    for (i = 0; i < ntree; i++) {
        for (j = 0; j < npart; j++) {
            superTreeSet[i]->at(j)->restoreBranchLengths(lenvec, startid);
            startid += superTreeSet[i]->at(j)->branchNum * superTreeSet[i]->at(j)->getNMixlen();
        }
    }
}

//ModelFactory* PhyloSuperHmm::getModelFactory() {
//    return ((IQTreeMixHmm*)at(0))->getModelFactory();
//}
//
//ModelSubst* PhyloSuperHmm::getModel() {
//    return ((IQTreeMixHmm*)at(0))->getModel();
//}
//
//RateHeterogeneity* PhyloSuperHmm::getRate() {
//    return ((IQTreeMixHmm*)at(0))->getRate();
//}

/**
    test the best number of threads
*/
int PhyloSuperHmm::testNumThreads() {
    int bestNThres = min((int)size(), countPhysicalCPUCores());
    setNumThreads(bestNThres);
    return bestNThres;
}

void PhyloSuperHmm::saveModelCheckpoint() {
    // save the models
    size_t i;
    int npart = size();
    startCheckpoint();
    for (i=0; i<npart; i++) {
        IQTreeMixHmm* treemixhmm = (IQTreeMixHmm*) at(i);
        checkpoint->startStruct("Part" + convertIntToString(i+1));
        treemixhmm->saveModelCheckpoint();
        checkpoint->endStruct();
    }
    endCheckpoint();
}

void PhyloSuperHmm::restoreModelCheckpoint() {
    // restore the models
    size_t i;
    int npart = size();
    startCheckpoint();
    for (i=0; i<npart; i++) {
        IQTreeMixHmm* treemixhmm = (IQTreeMixHmm*) at(i);
        checkpoint->startStruct("Part" + convertIntToString(i+1));
        treemixhmm->restoreModelCheckpoint();
        checkpoint->endStruct();
    }
    endCheckpoint();
}

/**
    compute the weighted average of branch lengths over the weighted tree of partitions
*/
void PhyloSuperHmm::computeBranchLengths() {
    if (isBrlenLinked)
        return;
    if (verbose_mode >= VB_DEBUG)
        cout << "Assigning branch lengths for full tree with weighted average..." << endl;
    
    int part = 0, i, k;
    int ntree = superTreeSet.size();
    
    for (k = 0; k < ntree; k++) {
        iterator it;
        NodeVector nodes1, nodes2;
        superTreeSet[k]->getBranches(nodes1, nodes2);
        vector<SuperNeighbor*> neighbors1;
        vector<SuperNeighbor*> neighbors2;
        IntVector occurence;
        occurence.resize(nodes1.size(), 0);
        for (i = 0; i < nodes1.size(); i++) {
            neighbors1.push_back((SuperNeighbor*)nodes1[i]->findNeighbor(nodes2[i]) );
            neighbors2.push_back((SuperNeighbor*)nodes2[i]->findNeighbor(nodes1[i]) );
            neighbors1.back()->length = 0.0;
        }
        for (it = superTreeSet[k]->begin(), part = 0; it != superTreeSet[k]->end(); it++, part++) {
            IntVector brfreq;
            brfreq.resize((*it)->branchNum, 0);
            for (i = 0; i < nodes1.size(); i++) {
                PhyloNeighbor *nei1 = neighbors1[i]->link_neighbors[part];
                if (!nei1) continue;
                brfreq[nei1->id]++;
            }
            double treeweight = ((IQTreeMix*)at(part))->weights[k];
            double inv_weight = 1.0 / treeweight;
            for (i = 0; i < nodes1.size(); i++) {
                PhyloNeighbor *nei1 = neighbors1[i]->link_neighbors[part];
                if (!nei1) continue;
                if ((*it)->aln->seq_type == SEQ_CODON && rescale_codon_brlen) {
                    // rescale branch length by 3
                    neighbors1[i]->length += (nei1->length) * (*it)->aln->getNSite() / brfreq[nei1->id] * treeweight;
                    occurence[i] += (*it)->aln->getNSite()*3*treeweight;
                } else {
                    neighbors1[i]->length += (nei1->length) * (*it)->aln->getNSite() / brfreq[nei1->id] * treeweight;
                    occurence[i] += (*it)->aln->getNSite()*treeweight;
                }
                //cout << neighbors1[i]->id << "  " << nodes1[i]->id << nodes1[i]->name <<"," << nodes2[i]->id << nodes2[i]->name <<": " << (nei1->length) / brfreq[nei1->id] << endl;
            }
            //cout << endl;
        }
        for (i = 0; i < nodes1.size(); i++) {
            if (occurence[i])
                neighbors1[i]->length /= occurence[i];
            neighbors2[i]->length = neighbors1[i]->length;
        }
    }
}



string PhyloSuperHmm::getTreeString() {
    stringstream tree_stream;
    size_t i;
    int ntree = superTreeSet.size();
    for (i=0; i<ntree; i++) {
        tree_stream << superTreeSet[i]->getTreeString() << endl;
    }
    return tree_stream.str();
}

void PhyloSuperHmm::printResultTree(string suffix) {
    if (MPIHelper::getInstance().isWorker()) {
        return;
    }
    if (params->suppress_output_flags & OUT_TREEFILE)
        return;
    
    int ntree = superTreeSet.size();
    int npart = size();
    size_t i, j;

    // print out the main trees
    string main_tree_file_name = params->out_prefix;
    main_tree_file_name += ".treefile";
    if (suffix.compare("") != 0) {
        main_tree_file_name += "." + suffix;
    }
    try {
        ofstream out;
        out.exceptions(ios::failbit | ios::badbit);
        out.open(main_tree_file_name);
        for (i = 0; i < ntree; i++) {
            superTreeSet[i]->printTree(out, WT_BR_LEN | WT_BR_LEN_FIXED_WIDTH | WT_SORT_TAXA | WT_NEWLINE);
        }
        out.close();
    } catch (ios::failure) {
        outError(ERR_WRITE_OUTPUT, main_tree_file_name);
    }

    // print out the part trees
    string part_tree_file_name = params->out_prefix;
    part_tree_file_name += ".parttrees";
    if (suffix.compare("") != 0) {
        part_tree_file_name += "." + suffix;
    }
    try {
        ofstream out;
        out.exceptions(ios::failbit | ios::badbit);
        out.open(part_tree_file_name);
        for (i = 0; i < npart; i++) {
            out << "#part:" << at(i)->aln->name << endl;
            IQTreeMix* treemix = (IQTreeMix*) at(i);
            treemix->setRootNode(params->root, true);
            for (j = 0; j < ntree; j++) {
                treemix->at(j)->printTree(out, WT_BR_LEN | WT_BR_LEN_FIXED_WIDTH | WT_SORT_TAXA | WT_NEWLINE);
            }
        }
        out.close();
    } catch (ios::failure) {
        outError(ERR_WRITE_OUTPUT, part_tree_file_name);
    }
    if (verbose_mode >= VB_MED)
        cout << "Partition trees printed to " << part_tree_file_name << endl;
}

// the rate of a partition shared by all its trees (-p)
class HmmPartRate : public Optimization {
public:
    IQTreeMixHmm *tree;
    double rate;
    virtual double computeFunction(double value) override {
        for (size_t t = 0; t < tree->size(); t++)
            tree->at(t)->scaleLength(value / rate);
        tree->clearAllPartialLH();
        rate = value;
        return -tree->computeLikelihood();
    }
};

void PhyloSuperHmm::optimizePartRates() {
    int npart = size();
    double nsites = getAlnNSite();
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) if(num_threads > 1)
    #endif
    for (int i = 0; i < npart; i++) {
        HmmPartRate opt;
        opt.tree = (IQTreeMixHmm*) at(i);
        opt.tree->objFun = isMast() ? 1 : 0;
        opt.rate = part_info[i].part_rate;
        double min_rate = min(1.0 / at(i)->getAlnNSite(), opt.rate);
        double max_rate = max(nsites / at(i)->getAlnNSite(), opt.rate);
        double negative_lh, ferror;
        double x = opt.minimizeOneDimen(min_rate, opt.rate, max_rate, params->min_branch_length, &negative_lh, &ferror);
        opt.computeFunction(x);
        part_info[i].part_rate = x;
    }
    normalizePartRates();
}

void PhyloSuperHmm::normalizePartRates() {
    int npart = size();
    double nsites = getAlnNSite();
    double sum = 0.0;
    for (int i = 0; i < npart; i++)
        sum += part_info[i].part_rate * at(i)->getAlnNSite();
    sum /= nsites;
    for (int i = 0; i < npart; i++)
        part_info[i].part_rate /= sum;
    for (int t = 0; t < superTreeSet.size(); t++) {
        superTreeSet[t]->scaleLength(sum);
        // keep the shared lengths within the bound
        NodeVector nodes1, nodes2;
        superTreeSet[t]->getBranches(nodes1, nodes2);
        for (int i = 0; i < nodes1.size(); i++)
            if (nodes1[i]->findNeighbor(nodes2[i])->length > params->max_branch_length) {
                nodes1[i]->findNeighbor(nodes2[i])->length = params->max_branch_length;
                nodes2[i]->findNeighbor(nodes1[i])->length = params->max_branch_length;
            }
        for (int i = 0; i < npart; i++)
            superTreeSet[t]->part_info[i].part_rate = part_info[i].part_rate;
        ((PhyloSuperTreePlen*)superTreeSet[t])->mapBranchLen();
    }
    for (int i = 0; i < npart; i++)
        at(i)->clearAllPartialLH();
}

void PhyloSuperHmm::optimizeSharedBranches() {
    int npart = size();
    int ntree = superTreeSet.size();
    int i, t;
    // the posterior probabilities of the trees along the sites
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) if(num_threads > 1)
    #endif
    for (i = 0; i < npart; i++) {
        IQTreeMixHmm* tree = (IQTreeMixHmm*) at(i);
        tree->objFun = isMast() ? 1 : 0;
        double* pattern_mix_lh = new double[tree->ntree * tree->nptn];
        tree->computeFreqArray(pattern_mix_lh);
        delete[] pattern_mix_lh;
    }
    vector<vector<PhyloTree*> > rate_trees(ntree, vector<PhyloTree*>(npart));
    for (t = 0; t < ntree; t++)
        for (i = 0; i < npart; i++) {
            PhyloTree* ptree = ((IQTreeMixHmm*) at(i))->at(t);
            rate_trees[t][i] = ptree->getRate()->getTree();
            ptree->getRate()->setTree(ptree);
        }
    if (branch_groups.empty())
        for (t = 0; t < ntree; t++)
            superTreeSet[t]->optimizeAllBranches();
    else
        optimizeBranchGroups(params->modelEps);
    for (t = ntree - 1; t >= 0; t--)
        for (i = 0; i < npart; i++)
            ((IQTreeMixHmm*) at(i))->at(t)->getRate()->setTree(rate_trees[t][i]);
    for (i = 0; i < npart; i++)
        at(i)->clearAllPartialLH();
}

double PhyloSuperHmm::optimizeLinkedBrlen(bool write_info, double logl_epsilon) {
    int npart = size();
    int ntree = superTreeSet.size();
    bool fixed_rates = (params->partition_type == BRLEN_FIX);
    double score = 0.0, prev_score = -DBL_MAX, mast_score = 0.0;
    for (int step = 0; step < params->num_param_iterations; step++) {
        // the parameters of each partition, except the branch lengths
        score = mast_score = 0.0;
        #ifdef _OPENMP
        #pragma omp parallel for reduction(+: score, mast_score) schedule(dynamic) if(num_threads > 1)
        #endif
        for (int i = 0; i < npart; i++) {
            IQTreeMixHmm* tree = (IQTreeMixHmm*) at(i);
            tree->brlen_scale = 1.0;
            tree->optimizeModelParameters(false, logl_epsilon);
            score += isMast() ? tree->getCurScore() : tree->backLogLike;
            mast_score += tree->getCurScore();
        }
        // the scaling by the linked RHAS model
        for (int i = 0; i < npart; i++)
            if (!fixed_rates)
                part_info[i].part_rate *= ((IQTreeMixHmm*) at(i))->brlen_scale;
        for (int t = 0; t < ntree; t++) {
            for (int i = 0; i < npart; i++)
                superTreeSet[t]->part_info[i].part_rate = part_info[i].part_rate;
            ((PhyloSuperTreePlen*)superTreeSet[t])->mapBranchLen();
        }
        if (write_info)
            cout << step+1 << ". " << (isMast() ? "MAST" : "HMM") << " log-likelihood with shared branch lengths: " << score << endl;
        if (score < prev_score + logl_epsilon || step == params->num_param_iterations - 1)
            break;
        prev_score = score;
        // several passes of the shared branch lengths and the partition rates
        double pass_score = score;
        for (int pass = 0; pass < 10; pass++) {
            optimizeSharedBranches();
            if (!fixed_rates)
                optimizePartRates();
            double new_score = 0.0;
            #ifdef _OPENMP
            #pragma omp parallel for reduction(+: new_score) schedule(dynamic) if(num_threads > 1)
            #endif
            for (int i = 0; i < npart; i++)
                new_score += at(i)->computeLikelihood();
            if (new_score < pass_score + logl_epsilon)
                break;
            pass_score = new_score;
        }
    }
    if (!fixed_rates)
        normalizePartRates();
    return mast_score;
}

// the shared length of a branch group across the trees (+TR)
class HmmBranchGroup : public Optimization {
public:
    vector<PhyloSuperTreePlenHmm*> trees;
    vector<PhyloNode*> node1, node2;
    virtual double computeFunction(double value) override {
        double lh = 0.0;
        for (size_t j = 0; j < trees.size(); j++)
            lh += trees[j]->computeBranchLh(node1[j], node2[j], value);
        return -lh;
    }
};

void PhyloSuperHmm::initBranchGroups() {
    map<string,int> split_id;
    branch_groups.clear();
    for (int t = 0; t < superTreeSet.size(); t++) {
        NodeVector nodes1, nodes2;
        superTreeSet[t]->getBranches(nodes1, nodes2);
        superTreeSet[t]->buildNodeSplit();
        for (int i = 0; i < nodes1.size(); i++) {
            Split sp(*superTreeSet[t]->getSplit(nodes2[i], nodes1[i]));
            if (sp.containTaxon(0))
                sp.invert();
            string key;
            for (int x = 0; x < sp.getNTaxa(); x++)
                key += sp.containTaxon(x) ? '1' : '0';
            if (split_id.find(key) == split_id.end()) {
                split_id[key] = branch_groups.size();
                branch_groups.push_back(vector<SharedBranch>());
            }
            SharedBranch b = {t, (PhyloNode*) nodes1[i], (PhyloNode*) nodes2[i]};
            branch_groups[split_id[key]].push_back(b);
        }
    }
    // set each group to its average length
    for (int g = 0; g < branch_groups.size(); g++) {
        double len = 0.0;
        for (int j = 0; j < branch_groups[g].size(); j++)
            len += branch_groups[g][j].node1->findNeighbor(branch_groups[g][j].node2)->length;
        len /= branch_groups[g].size();
        for (int j = 0; j < branch_groups[g].size(); j++) {
            branch_groups[g][j].node1->findNeighbor(branch_groups[g][j].node2)->length = len;
            branch_groups[g][j].node2->findNeighbor(branch_groups[g][j].node1)->length = len;
        }
    }
    for (int t = 0; t < superTreeSet.size(); t++)
        ((PhyloSuperTreePlen*)superTreeSet[t])->mapBranchLen();
    cout << "Number of shared branch groups (+TR): " << branch_groups.size() << endl;
}

void PhyloSuperHmm::optimizeBranchGroups(double logl_epsilon) {
    double score, prev_score = -DBL_MAX;
    for (int step = 0; step < 3; step++) {
        for (int g = 0; g < branch_groups.size(); g++) {
            HmmBranchGroup opt;
            for (int j = 0; j < branch_groups[g].size(); j++) {
                opt.trees.push_back((PhyloSuperTreePlenHmm*) superTreeSet[branch_groups[g][j].tree]);
                opt.node1.push_back(branch_groups[g][j].node1);
                opt.node2.push_back(branch_groups[g][j].node2);
                opt.trees[j]->clearBranch(opt.node1[j], opt.node2[j]);
            }
            double len = opt.node1[0]->findNeighbor(opt.node2[0])->length;
            double negative_lh, ferror;
            len = opt.minimizeOneDimen(params->min_branch_length, len, params->max_branch_length, params->min_branch_length, &negative_lh, &ferror);
            opt.computeFunction(len);
            for (int j = 0; j < opt.trees.size(); j++)
                opt.trees[j]->clearBranch(opt.node1[j], opt.node2[j]);
        }
        score = 0.0;
        for (int t = 0; t < superTreeSet.size(); t++)
            score += superTreeSet[t]->computeLikelihood();
        if (score < prev_score + logl_epsilon)
            break;
        prev_score = score;
    }
}

int PhyloSuperHmm::getNSharedBranches() {
    if (!branch_groups.empty())
        return branch_groups.size();
    int n = 0;
    for (int t = 0; t < superTreeSet.size(); t++)
        n += superTreeSet[t]->branchNum;
    return n;
}

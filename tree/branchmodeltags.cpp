#include "branchmodeltags.h"
#include "node.h"

#include <map>
#include <set>
#include <utility>

// Smallest branch=/clade= tag set that the Newick reader reconstructs exactly.
// Reader semantics (MTree::parseFile + MTree::assignBranchModelid): tags are
// applied inner-first, branch=M sets only its own edge, clade=N assigns N to
// every edge below that is still 0, and an untagged edge stays 0. So clade=N is
// usable over a mixed subtree as long as no edge below it needs id 0, which no
// tag can give it.

using namespace std;

// per-thread: printTree() fills these, and several threads may print the same
// tree concurrently via copyTree() inside an OpenMP region.
static thread_local map<Neighbor*,int> branch_tag;
static thread_local map<Neighbor*,int> clade_tag;

namespace {

struct SubtreeIds {
    set<int> ids;       // non-zero ids strictly below the edge
    bool has_zero;      // some edge strictly below needs id 0
    SubtreeIds() : has_zero(false) {}
};

struct TagPlan {
    int cost;
    bool put_branch;
    int clade;          // -1 = none
};

typedef pair<Neighbor*,int> TagKey;

// One bottom-up pass: ids and 0-presence strictly below every edge.
void collectSubtreeIds(Node *node, Node *dad, map<Neighbor*,SubtreeIds> &below) {
    FOR_NEIGHBOR_IT(node, dad, it) {
        Neighbor *e = *it;
        collectSubtreeIds(e->node, node, below);
        SubtreeIds &mine = below[e];
        FOR_NEIGHBOR_IT(e->node, node, it2) {
            if ((*it2)->branchmodel_id == 0)
                mine.has_zero = true;
            else
                mine.ids.insert((*it2)->branchmodel_id);
            SubtreeIds &sub = below[*it2];
            mine.ids.insert(sub.ids.begin(), sub.ids.end());
            if (sub.has_zero)
                mine.has_zero = true;
        }
    }
}

TagPlan planTagEdge(Node *parent, Neighbor *e, int inherited_id,
                    map<TagKey,TagPlan> &memo, map<Neighbor*,SubtreeIds> &below);

// cost of labelling every child edge of `node`, given the inherited id
int planTagChildren(Node *node, Node *dad, int inherited_id,
                    map<TagKey,TagPlan> &memo, map<Neighbor*,SubtreeIds> &below) {
    int sum = 0;
    FOR_NEIGHBOR_IT(node, dad, it)
        sum += planTagEdge(node, *it, inherited_id, memo, below).cost;
    return sum;
}

// `inherited_id` is the id the nearest enclosing clade= gives to every edge no
// deeper tag sets; 0 means nothing encloses it, so untagged edges stay 0.
TagPlan planTagEdge(Node *parent, Neighbor *e, int inherited_id,
                    map<TagKey,TagPlan> &memo, map<Neighbor*,SubtreeIds> &below) {
    TagKey key(e, inherited_id);
    map<TagKey,TagPlan>::iterator found = memo.find(key);
    if (found != memo.end())
        return found->second;
    Node *child = e->node;
    TagPlan plan;
    plan.put_branch = (e->branchmodel_id != inherited_id);
    plan.clade = -1;
    plan.cost = plan.put_branch ? 1 : 0;
    if (child->isLeaf()) {           // clade= is refused on a leaf edge
        memo[key] = plan;
        return plan;
    }
    SubtreeIds &sub = below[e];
    int best = planTagChildren(child, parent, inherited_id, memo, below);
    if (!sub.has_zero) {
        for (set<int>::iterator it = sub.ids.begin(); it != sub.ids.end(); it++) {
            if (*it == inherited_id)
                continue;        // same effect as the enclosing clade=
            int cand = 1 + planTagChildren(child, parent, *it, memo, below);
            if (cand < best) {
                best = cand;
                plan.clade = *it;
            }
        }
    }
    plan.cost += best;
    memo[key] = plan;
    return plan;
}

void applyTagPlan(Node *parent, Neighbor *e, int inherited_id,
                  map<TagKey,TagPlan> &memo, map<Neighbor*,SubtreeIds> &below) {
    TagPlan plan = planTagEdge(parent, e, inherited_id, memo, below);
    Node *child = e->node;
    Neighbor *back = child->findNeighbor(parent);
    if (plan.put_branch) {
        branch_tag[e] = e->branchmodel_id;
        branch_tag[back] = e->branchmodel_id;
    }
    if (plan.clade >= 0) {
        clade_tag[e] = plan.clade;
        clade_tag[back] = plan.clade;
    }
    if (child->isLeaf())
        return;
    int inherited_id_below = (plan.clade >= 0) ? plan.clade : inherited_id;
    FOR_NEIGHBOR_IT(child, parent, it)
        applyTagPlan(child, *it, inherited_id_below, memo, below);
}

} // namespace

void planBranchModelTags(Node *node, Node *dad) {
    branch_tag.clear();
    clade_tag.clear();
    if (node == NULL || node->isLeaf())
        return;
    map<TagKey,TagPlan> memo;
    map<Neighbor*,SubtreeIds> below;
    collectSubtreeIds(node, dad, below);
    FOR_NEIGHBOR_IT(node, dad, it)
        applyTagPlan(node, *it, 0, memo, below);
}

void printBranchModelTag(std::ostream &out, Neighbor *nei) {
    map<Neighbor*,int>::iterator bit = branch_tag.find(nei);
    map<Neighbor*,int>::iterator cit = clade_tag.find(nei);
    if (bit == branch_tag.end() && cit == clade_tag.end())
        return;
    out << "[&";
    if (bit != branch_tag.end()) {
        out << "branch=" << bit->second;
        if (cit != clade_tag.end())
            out << ",";
    }
    if (cit != clade_tag.end())
        out << "clade=" << cit->second;
    out << "]";
}

#ifndef BRANCHMODELTAGS_H
#define BRANCHMODELTAGS_H

#include <iostream>

class Node;
class Neighbor;

/**
    Plan the smallest set of branch=/clade= tags that lets the Newick reader
    rebuild every edge's branchmodel_id exactly, for the subtree below `node`
    walking away from `dad`. Clears any previous plan.
 */
void planBranchModelTags(Node *node, Node *dad);

/**
    Print the planned tag for one edge, or nothing if it needs none.
 */
void printBranchModelTag(std::ostream &out, Neighbor *nei);

#endif

#ifndef HELPER_H
#define HELPER_H

#include <stddef.h>
#include "graph.h"

// Retrieves all edges from the graph and returns the count via outCount parameter
Edge *getEdges(size_t *outCount);
// Constructs adjacency list by inserting the given edges into the graph structure
void addEdges(adjList *graph, const Edge *edges, size_t count);

// Counts the number of edges connected to a given node
size_t degree(adjList *graph, int node);
// Sums the weights of all edges within a specific community
size_t internalEdges(adjList *graph, unsigned short int community);
// Calculates the total weight of edges from a node to members of a community
size_t computeKi_in(adjList *graph, int nodeIdx, unsigned short int community);
// Computes the sum of all edge weights incident to nodes in a community
size_t communityWeight(adjList *graph, unsigned short int community);
// Reassigns community IDs to eliminate gaps after community merges or removals
void renumberCommunities(adjList *graph);
// Calculates the total sum of all edge weights in the graph
size_t totalEdgeWeight(adjList *graph);
// Updates the graph's community count based on current node assignments
void refreshCommunityCount(adjList *graph);
// Deallocates all memory used by the adjacency list structure
void freeAdjList(adjList *graph);
// Outputs the community ID assigned to each node in the graph
void printCommunityAssignments(adjList *graph);

// Returns the highest community label currently assigned in the graph
unsigned short maxCommunityLabel(adjList *graph);

// Populates outPairs with aggregated community-community edge weights; returns the edge count or SIZE_MAX on failure
size_t gatherCommunityPairs(adjList *graph, CommEdge **outPairs);

// Returns the nodes with the most edges in the graph, multiple nodes if there's a tie
size_t nodesWithMostEdges(adjList *graph, int **outNodes);

/**
 * @brief Compares two edge structures to determine their relative order for sorting.
 *
 * This function serves as a comparator callback for qsort(), evaluating the relationship
 * between two edge pointers by examining their properties and returning a value indicating
 * whether the first edge should be ordered before, after, or equal to the second edge.
 *
 * @param p1 Pointer to the first edge structure to compare
 * @param p2 Pointer to the second edge structure to compare
 *
 * @return int Negative value if p1 < p2, zero if p1 == p2, positive value if p1 > p2
 */
int cmpEdge(const void *p1, const void *p2);

// Computes the ratio of internal community edge weight to the weight of edges leaving the community.
// Returns the internal weight if the community has no outgoing edges.
double communityDensity(adjList *graph, unsigned short community);
// Assigns the highest-degree node and its neighbors to that node’s community, returning the label and reporting density before/after joining.
unsigned short assignHighestDegreeCommunity(adjList *graph, double *outBeforeDensity, double *outAfterDensity);

// for personalAlg
unsigned short findBestCommunity(adjList *graph, int nodeIdx, unsigned short maxLabel);

// for personalAlg
size_t countCommunityMembers(adjList *graph, unsigned short community);

#endif

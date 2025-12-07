#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include "helper.h"
#define VERTICES 34

double modularity(adjList *graph, size_t edgeCount)
{
    if (edgeCount == 0)
        return 0.0;

    // find max label and mark which labels exist
    unsigned short maxLabel = 0;
    for (int i = 0; i < graph->n; i++)
        if (graph->communities[i] > maxLabel)
            maxLabel = graph->communities[i];

    char *seen = calloc(maxLabel + 1, 1);
    size_t *community_degrees = calloc(maxLabel + 1, sizeof(size_t));

    for (int i = 0; i < graph->n; i++)
    {
        unsigned short c = graph->communities[i];
        seen[c] = 1;
        community_degrees[c] += degree(graph, i + 1);
    }

    double Q = 0.0;
    for (unsigned short c = 1; c <= maxLabel; c++)
    {
        if (!seen[c])
            continue; // skip unused labels
        size_t internal_edge_count = internalEdges(graph, c);
        size_t in_degree = community_degrees[c];

        double e_c = (double)internal_edge_count / edgeCount;
        double a_c = (double)in_degree / (2.0 * edgeCount);
        Q += e_c - (a_c * a_c);
    }

    free(seen);
    free(community_degrees);
    return Q;
}

double delta_Q(adjList *graph, int nodeN, unsigned short int target_community, size_t edgeCount)
{
    if (edgeCount == 0)
        return 0.0;

    int nodeIdx = nodeN - 1;
    unsigned short int old_community = graph->communities[nodeIdx];
    if (old_community == target_community)
        return 0.0;

    double m = (double)edgeCount;
    double ki = (double)degree(graph, nodeN);

    // Temporarily remove node from its community.
    graph->communities[nodeIdx] = 0;

    // Compute gains for target community.
    double ki_in_target = (double)computeKi_in(graph, nodeIdx, target_community);
    double tot_target = (double)communityWeight(graph, target_community);

    // Compute gains for old community.
    double ki_in_old = (double)computeKi_in(graph, nodeIdx, old_community);
    double tot_old = (double)communityWeight(graph, old_community);

    // Restore old community.
    graph->communities[nodeIdx] = old_community;

    // ΔQ = (ki_in_target - ki_in_old) / m + ki * (Σ_tot_old - Σ_tot_target) / (2m^2)
    double term1 = (ki_in_target - ki_in_old) / m;
    double term2 = (ki * (tot_old - tot_target)) / (2.0 * m * m);
    return term1 + term2;
}

void phase1(adjList *graph, size_t edgeCount)
{
    int improved;
    do
    {
        improved = 0;
        for (int i = 0; i < graph->n; i++)
        {
            unsigned short int best_community = graph->communities[i];
            double best_deltaQ = 0.0;

            // Check neighboring communities
            node *cur = graph->list[i]->next;
            while (cur)
            {
                unsigned short int neigh_comm = graph->communities[cur->v - 1];
                double dQ = delta_Q(graph, i + 1, neigh_comm, edgeCount);
                if (dQ > best_deltaQ)
                {
                    best_deltaQ = dQ;
                    best_community = neigh_comm;
                }
                cur = cur->next;
            }

            if (best_community != graph->communities[i])
            {
                graph->communities[i] = best_community;
                improved = 1;
            }
        }
    } while (improved);

    renumberCommunities(graph);
}

/**
 * @param outNodeToSuper Pointer to store the mapping from original node indices to their
 *                       community indices (NULL if mapping is not needed). The caller must
 *                       free this allocation when done.
 *
 * @return Pointer to the new aggregated adjacency list, or NULL if memory allocation fails
 *         or if the graph has no valid communities (all labels are 0).
 *         The caller must free the returned adjacency list using the appropriate cleanup function.
 *
 * @note All edges are treated as undirected; edges are normalized so that a < b.
 * @note Nodes with community label 0 are excluded from the aggregated graph.
 */
adjList *aggregatedGraph(adjList *graph, unsigned short **outNodeToSuper)
{
    // map old community labels to compact 1..k indices
    unsigned short maxLabel = 0;
    for (int i = 0; i < graph->n; ++i)
        if (graph->communities[i] > maxLabel)
            maxLabel = graph->communities[i];

    unsigned short *map = calloc((size_t)maxLabel + 1, sizeof(unsigned short));
    if (!map)
        return NULL;

    unsigned short k = 0;
    for (int i = 0; i < graph->n; ++i)
    {
        unsigned short lbl = graph->communities[i];
        if (lbl == 0)
            continue;
        if (map[lbl] == 0)
            map[lbl] = ++k;
    }

    if (k == 0)
    {
        free(map);
        return NULL;
    }

    // collect edges between communities
    size_t cap = 128;
    size_t count = 0;
    CommEdge *pairs = calloc(cap, sizeof(CommEdge));
    if (!pairs)
    {
        free(map);
        return NULL;
    }

    unsigned short *nodeToSuper = NULL;
    if (outNodeToSuper)
    {
        nodeToSuper = calloc((size_t)graph->n, sizeof(unsigned short));
        if (!nodeToSuper)
        {
            free(map);
            free(pairs);
            return NULL;
        }
    }

    for (int u = 0; u < graph->n; ++u)
    {
        unsigned short cu = map[graph->communities[u]];
        if (cu == 0)
            continue;

        if (nodeToSuper)
            nodeToSuper[u] = cu;

        node *cur = graph->list[u]->next;
        while (cur)
        {
            int v = cur->v - 1;
            if (v < 0 || v >= graph->n)
            {
                cur = cur->next;
                continue;
            }

            unsigned short cv = map[graph->communities[v]];
            if (cv == 0)
            {
                cur = cur->next;
                continue;
            }

            if (u > v)
            {
                cur = cur->next;
                continue;
            }

            unsigned short a = cu;
            unsigned short b = cv;
            if (a > b)
            {
                unsigned short tmp = a;
                a = b;
                b = tmp;
            }

            if (count == cap)
            {
                cap *= 2;
                CommEdge *tmp = realloc(pairs, cap * sizeof(CommEdge));
                if (!tmp)
                {
                    free(map);
                    free(pairs);
                    return NULL;
                }
                pairs = tmp;
            }

            pairs[count++] = (CommEdge){a, b, cur->weight};
            cur = cur->next;
        }
    }

    // sort edges to aggregate weights
    if (count > 1)
        qsort(pairs, count, sizeof(CommEdge), cmpEdge);

    adjList *newGraph = createAdjList(k);
    if (!newGraph)
    {
        free(map);
        free(pairs);
        return NULL;
    }

    for (unsigned short i = 1; i <= k; ++i)
        newGraph->communities[i - 1] = i;
    newGraph->communityCount = k;

    // aggregate edges with the same endpoints
    size_t idx = 0;
    while (idx < count)
    {
        size_t total_weight = pairs[idx].weight;
        size_t j = idx + 1;
        while (j < count && pairs[j].a == pairs[idx].a && pairs[j].b == pairs[idx].b)
        {
            total_weight += pairs[j].weight;
            ++j;
        }

        addWeightedEdge(newGraph, (int)pairs[idx].a, (int)pairs[idx].b, total_weight);
        idx = j;
    }

    if (outNodeToSuper)
        *outNodeToSuper = nodeToSuper;
    else
        free(nodeToSuper);
    free(map);
    free(pairs);
    return newGraph;
}

/**
 * Executes the coarsening phase of the Louvain algorithm by iteratively aggregating
 * the graph based on communities found in phase1, until modularity improvement falls
 * below a threshold. The function:
 * 1. Runs phase1 optimization on the initial graph
 * 2. Builds a hierarchy of aggregated graphs, each representing communities as nodes
 * 3. Stops when modularity gain becomes negligible (< minDelta)
 * 4. Unrolls the hierarchy to map final community assignments back to original nodes
 * 5. Applies phase1 once more on the original graph with refined communities
 *
 * Return:
 * Returns the final modularity value of the partitioned graph. Returns 0.0 if the
 * input graph is NULL or if memory allocation fails during processing.
 *
 * Note:
 * This function modifies the community assignments in the input graph structure.
 * It manages memory for intermediate graph levels and frees all temporary structures
 * before returning, except for communities stored in the original graph.
 */
double phase2(adjList *graph, size_t edgeCount)
{
    if (!graph)
        return 0.0;

    const double minDelta = 1e-5;
    phase1(graph, edgeCount);
    refreshCommunityCount(graph);
    double currentMod = modularity(graph, edgeCount);

    adjList *current = graph;
    size_t currentEdgeCount = edgeCount;

    LevelMap *levels = NULL;
    size_t levelCount = 0;
    size_t levelCap = 0;

    while (1)
    {
        unsigned short *nodeToSuper = NULL;
        adjList *aggregated = aggregatedGraph(current, &nodeToSuper);
        if (!aggregated)
        {
            free(nodeToSuper);
            break;
        }

        if (levelCount == levelCap)
        {
            size_t newCap = levelCap ? levelCap * 2 : 4;
            LevelMap *tmp = realloc(levels, newCap * sizeof(LevelMap));
            if (!tmp)
            {
                free(nodeToSuper);
                freeAdjList(aggregated);
                break;
            }
            levels = tmp;
            levelCap = newCap;
        }

        levels[levelCount++] = (LevelMap){nodeToSuper, current->n};

        if (current != graph)
            freeAdjList(current);
        current = aggregated;
        currentEdgeCount = totalEdgeWeight(current);

        phase1(current, currentEdgeCount);
        refreshCommunityCount(current);
        double aggregatedMod = modularity(current, currentEdgeCount);

        if (aggregatedMod - currentMod < minDelta)
        {
            currentMod = aggregatedMod;
            break;
        }

        currentMod = aggregatedMod;
    }

    if (levelCount == 0)
    {
        if (current != graph)
            freeAdjList(current);
        free(levels);
        refreshCommunityCount(graph);
        return modularity(graph, edgeCount);
    }

    unsigned short *upperComm = NULL;
    if (current != graph)
    {
        upperComm = malloc(current->n * sizeof(unsigned short));
        if (upperComm)
            memcpy(upperComm, current->communities, current->n * sizeof(unsigned short));
    }

    size_t remaining = levelCount;
    while (remaining > 0)
    {
        LevelMap *mapInfo = &levels[--remaining];
        if (!upperComm)
        {
            free(mapInfo->nodeToSuper);
            continue;
        }

        unsigned short *lowerComm = malloc(mapInfo->nodeCount * sizeof(unsigned short));
        if (!lowerComm)
        {
            free(mapInfo->nodeToSuper);
            free(upperComm);
            upperComm = NULL;
            continue;
        }

        for (size_t i = 0; i < mapInfo->nodeCount; ++i)
        {
            unsigned short target = mapInfo->nodeToSuper[i];
            lowerComm[i] = target ? upperComm[target - 1] : 0;
        }

        free(mapInfo->nodeToSuper);
        free(upperComm);
        upperComm = lowerComm;
    }

    if (upperComm)
    {
        memcpy(graph->communities, upperComm, graph->n * sizeof(unsigned short));
        free(upperComm);
    }

    phase1(graph, edgeCount);
    refreshCommunityCount(graph);
    double finalMod = modularity(graph, edgeCount);

    if (current != graph)
        freeAdjList(current);
    free(levels);
    return finalMod;
}

/**
 * This function iteratively merges communities in the graph to maximize modularity.
 * It evaluates all pairs of communities connected by edges, calculating the potential
 * modularity gain from merging each pair. The pair that yields the highest positive
 * gain is merged in each iteration. The process continues until no further positive
 * modularity gains can be achieved.
 *
 * @param graph Pointer to the adjacency list representation of the graph.
 * @param edgeCount Total number of edges in the graph.
 *
 * @return The final modularity value after completing the Fast Greedy algorithm.
 *         Returns 0.0 if the input graph is NULL or if there are no edges.
 */
double fastGreedy(adjList *graph, size_t edgeCount)
{
    if (!graph || edgeCount == 0)
        return 0.0;

    unsigned short *bestAssignment = malloc(graph->n * sizeof(unsigned short));
    if (bestAssignment)
        memcpy(bestAssignment, graph->communities, graph->n * sizeof(unsigned short));

    double bestMod = modularity(graph, edgeCount);
    double currentMod = bestMod;

    while (1)
    {
        unsigned short maxLabel = maxCommunityLabel(graph);
        if (maxLabel < 2)
            break;

        size_t *communityDegrees = calloc((size_t)maxLabel + 1, sizeof(size_t));
        if (!communityDegrees)
            break;

        for (int i = 0; i < graph->n; ++i)
        {
            unsigned short label = graph->communities[i];
            if (label > 0 && label <= maxLabel)
                communityDegrees[label] += graph->degrees[i];
        }

        CommEdge *pairs = NULL;
        size_t pairCount = gatherCommunityPairs(graph, &pairs);
        if (pairCount == SIZE_MAX)
        {
            free(communityDegrees);
            break;
        }

        if (pairCount == 0)
        {
            free(pairs);
            free(communityDegrees);
            break;
        }

        double bestDelta = 0.0;
        size_t bestIdx = SIZE_MAX;
        double normalization = 2.0 * edgeCount;
        for (size_t i = 0; i < pairCount; ++i)
        {
            unsigned short a = pairs[i].a;
            unsigned short b = pairs[i].b;
            double eij = (double)pairs[i].weight / normalization;
            double ai = (double)communityDegrees[a] / normalization;
            double aj = (double)communityDegrees[b] / normalization;
            double delta = 2.0 * (eij - ai * aj);
            if (delta > bestDelta)
            {
                bestDelta = delta;
                bestIdx = i;
            }
        }

        if (bestIdx == SIZE_MAX || bestDelta <= 0.0)
        {
            free(pairs);
            free(communityDegrees);
            break;
        }

        unsigned short keep = pairs[bestIdx].a;
        unsigned short absorb = pairs[bestIdx].b;
        for (int i = 0; i < graph->n; ++i)
        {
            if (graph->communities[i] == absorb)
                graph->communities[i] = keep;
        }

        renumberCommunities(graph);
        refreshCommunityCount(graph);
        currentMod = modularity(graph, edgeCount);
        if (bestAssignment && currentMod > bestMod)
        {
            bestMod = currentMod;
            memcpy(bestAssignment, graph->communities, graph->n * sizeof(unsigned short));
        }

        free(pairs);
        free(communityDegrees);
    }

    if (bestAssignment)
    {
        memcpy(graph->communities, bestAssignment, graph->n * sizeof(unsigned short));
        free(bestAssignment);
        refreshCommunityCount(graph);
        return bestMod;
    }

    refreshCommunityCount(graph);
    return currentMod;
}

/**
 * Helper: Find the best community for a node based on connection weights.
 * Returns the community label with the most edge weight to the node.
 */
static unsigned short findBestCommunity(adjList *graph, int nodeIdx, unsigned short maxLabel)
{
    size_t *commWeights = calloc((size_t)maxLabel + 1, sizeof(size_t));
    if (!commWeights)
        return 1;

    node *cur = graph->list[nodeIdx]->next;
    while (cur)
    {
        int neighborIdx = cur->v - 1;
        if (neighborIdx >= 0 && neighborIdx < graph->n)
        {
            unsigned short neighborComm = graph->communities[neighborIdx];
            if (neighborComm > 0 && neighborComm <= maxLabel)
                commWeights[neighborComm] += cur->weight;
        }
        cur = cur->next;
    }

    unsigned short bestComm = 1;
    size_t bestWeight = 0;
    for (unsigned short c = 1; c <= maxLabel; ++c)
    {
        if (commWeights[c] > bestWeight)
        {
            bestWeight = commWeights[c];
            bestComm = c;
        }
    }

    free(commWeights);
    return bestComm;
}

/**
 * Helper: Count members in a community
 */
static size_t countCommunityMembers(adjList *graph, unsigned short community)
{
    size_t count = 0;
    for (int i = 0; i < graph->n; ++i)
        if (graph->communities[i] == community)
            count++;
    return count;
}

/**
 * Personal algorithm for community detection based on degree-ordered node processing.
 *
 * This algorithm works by:
 * 1. Selecting the top K highest-degree nodes as community seeds (K = targetCommunityCount)
 * 2. Each seed forms a community with its direct neighbors
 * 3. Remaining unassigned nodes are assigned to their best-connected community
 * 4. Local refinement using modularity optimization
 * 5. Optional: merge small communities if they exist
 *
 * @param graph Pointer to the adjacency list representation of the graph.
 * @param edgeCount Total number of edges in the graph.
 */
void personalAlg(adjList *graph, size_t edgeCount)
{
    if (!graph || edgeCount == 0)
        return;

    // Target parameters - can be adjusted
    const size_t targetCommunityCount = 2;
    const size_t minCommunitySize = 2; // Communities smaller than this get merged

    // Create array of node indices sorted by degree (descending)
    int *nodesByDegree = malloc(graph->n * sizeof(int));
    if (!nodesByDegree)
        return;

    for (int i = 0; i < graph->n; ++i)
        nodesByDegree[i] = i;

    // Sort nodes by degree descending
    for (int i = 0; i < graph->n - 1; ++i)
    {
        for (int j = 0; j < graph->n - i - 1; ++j)
        {
            if (graph->degrees[nodesByDegree[j]] < graph->degrees[nodesByDegree[j + 1]])
            {
                int temp = nodesByDegree[j];
                nodesByDegree[j] = nodesByDegree[j + 1];
                nodesByDegree[j + 1] = temp;
            }
        }
    }

    // Reset all communities
    for (int i = 0; i < graph->n; ++i)
        graph->communities[i] = 0;

    printf("\n=== Personal Algorithm (Degree-Based Community Detection) ===\n\n");
    printf("Parameters: targetCommunities=%zu, minCommunitySize=%zu\n\n",
           targetCommunityCount, minCommunitySize);

    // Phase 1: Select top K highest-degree nodes as seeds
    printf("--- Phase 1: Select Seed Nodes ---\n\n");

    unsigned short nextCommunityLabel = 1;
    size_t seedsCreated = 0;

    for (int rank = 0; rank < graph->n && seedsCreated < targetCommunityCount; ++rank)
    {
        int nodeIdx = nodesByDegree[rank];

        // Skip if this node is already assigned (neighbor of a previous seed)
        if (graph->communities[nodeIdx] != 0)
            continue;

        // Create new community with this node as seed
        unsigned short currentLabel = nextCommunityLabel++;
        graph->communities[nodeIdx] = currentLabel;

        printf("Seed %zu: Node %d (degree %zu) -> Community %hu\n",
               seedsCreated + 1, nodeIdx + 1, graph->degrees[nodeIdx], currentLabel);

        // Assign all unassigned neighbors to this community
        node *cur = graph->list[nodeIdx]->next;
        int neighborsAdded = 0;
        while (cur)
        {
            int neighborIdx = cur->v - 1;
            if (neighborIdx >= 0 && neighborIdx < graph->n)
            {
                if (graph->communities[neighborIdx] == 0)
                {
                    graph->communities[neighborIdx] = currentLabel;
                    neighborsAdded++;
                }
            }
            cur = cur->next;
        }

        double density = communityDensity(graph, currentLabel);
        size_t memberCount = countCommunityMembers(graph, currentLabel);
        printf("  Added %d neighbors, Community size: %zu, Density: %.4f\n\n",
               neighborsAdded, memberCount, density);

        seedsCreated++;
    }

    // Phase 2: Assign remaining unassigned nodes to best-connected community
    printf("--- Phase 2: Assign Remaining Nodes ---\n\n");

    unsigned short currentMaxLabel = maxCommunityLabel(graph);
    int reassignedCount = 0;

    // Keep assigning until all nodes are in a community
    int changed;
    do
    {
        changed = 0;
        for (int i = 0; i < graph->n; ++i)
        {
            if (graph->communities[i] != 0)
                continue;

            // Find best-connected community
            size_t *commWeights = calloc((size_t)currentMaxLabel + 1, sizeof(size_t));
            if (!commWeights)
                continue;

            node *cur = graph->list[i]->next;
            while (cur)
            {
                int neighborIdx = cur->v - 1;
                if (neighborIdx >= 0 && neighborIdx < graph->n)
                {
                    unsigned short neighborComm = graph->communities[neighborIdx];
                    if (neighborComm > 0 && neighborComm <= currentMaxLabel)
                        commWeights[neighborComm] += cur->weight;
                }
                cur = cur->next;
            }

            unsigned short bestComm = 0;
            size_t bestWeight = 0;
            for (unsigned short c = 1; c <= currentMaxLabel; ++c)
            {
                if (commWeights[c] > bestWeight)
                {
                    bestWeight = commWeights[c];
                    bestComm = c;
                }
            }

            free(commWeights);

            if (bestComm > 0)
            {
                graph->communities[i] = bestComm;
                reassignedCount++;
                changed = 1;
            }
        }
    } while (changed);

    // Check for any still-unassigned nodes (disconnected components)
    for (int i = 0; i < graph->n; ++i)
    {
        if (graph->communities[i] == 0)
        {
            // Assign to community 1 as fallback
            graph->communities[i] = 1;
            reassignedCount++;
        }
    }

    printf("Assigned %d nodes to communities based on connections.\n", reassignedCount);

    renumberCommunities(graph);
    refreshCommunityCount(graph);

    // Print intermediate state
    printf("\nAfter initial assignment:\n");
    currentMaxLabel = maxCommunityLabel(graph);
    for (unsigned short c = 1; c <= currentMaxLabel; ++c)
    {
        size_t memberCount = countCommunityMembers(graph, c);
        double density = communityDensity(graph, c);
        if (memberCount > 0)
            printf("  Community %hu: %zu members, density = %.4f\n", c, memberCount, density);
    }
    printf("  Modularity: %.5f\n\n", modularity(graph, edgeCount));

    // Phase 3: Local refinement - try moving nodes to improve modularity
    printf("--- Phase 3: Local Refinement (Modularity Optimization) ---\n\n");

    double prevMod = modularity(graph, edgeCount);
    int refinementIterations = 0;
    const int maxRefinementIterations = 20;

    while (refinementIterations < maxRefinementIterations)
    {
        int moved = 0;
        currentMaxLabel = maxCommunityLabel(graph);

        for (int i = 0; i < graph->n; ++i)
        {
            unsigned short oldComm = graph->communities[i];
            double bestDelta = 0.0;
            unsigned short bestComm = oldComm;

            // Try moving to each neighboring community
            node *cur = graph->list[i]->next;
            while (cur)
            {
                int neighborIdx = cur->v - 1;
                if (neighborIdx >= 0 && neighborIdx < graph->n)
                {
                    unsigned short neighborComm = graph->communities[neighborIdx];
                    if (neighborComm != oldComm)
                    {
                        double dQ = delta_Q(graph, i + 1, neighborComm, edgeCount);
                        if (dQ > bestDelta)
                        {
                            bestDelta = dQ;
                            bestComm = neighborComm;
                        }
                    }
                }
                cur = cur->next;
            }

            if (bestComm != oldComm)
            {
                graph->communities[i] = bestComm;
                moved++;
            }
        }

        if (moved == 0)
            break;

        renumberCommunities(graph);
        refreshCommunityCount(graph);

        double newMod = modularity(graph, edgeCount);
        printf("Iteration %d: moved %d nodes, modularity %.5f -> %.5f\n",
               refinementIterations + 1, moved, prevMod, newMod);

        if (newMod <= prevMod + 1e-6)
        {
            // No significant improvement, stop
            break;
        }

        prevMod = newMod;
        refinementIterations++;
    }

    if (refinementIterations == 0)
        printf("No refinement moves improved modularity.\n");

    // Phase 4: Merge small communities (if any)
    printf("\n--- Phase 4: Merge Small Communities ---\n\n");

    renumberCommunities(graph);
    refreshCommunityCount(graph);
    currentMaxLabel = maxCommunityLabel(graph);

    int totalMerges = 0;
    int mergesMade;
    do
    {
        mergesMade = 0;
        currentMaxLabel = maxCommunityLabel(graph);

        // Only merge if we have more than target communities
        if (graph->communityCount <= targetCommunityCount)
            break;

        for (unsigned short c = 1; c <= currentMaxLabel; ++c)
        {
            size_t memberCount = countCommunityMembers(graph, c);
            if (memberCount == 0)
                continue;

            // Only merge if community is too small
            if (memberCount < minCommunitySize)
            {
                // Find best community to merge into
                size_t *interCommWeights = calloc((size_t)currentMaxLabel + 1, sizeof(size_t));
                if (!interCommWeights)
                    continue;

                for (int i = 0; i < graph->n; ++i)
                {
                    if (graph->communities[i] != c)
                        continue;

                    node *cur = graph->list[i]->next;
                    while (cur)
                    {
                        int neighborIdx = cur->v - 1;
                        if (neighborIdx >= 0 && neighborIdx < graph->n)
                        {
                            unsigned short neighborComm = graph->communities[neighborIdx];
                            if (neighborComm != c && neighborComm > 0)
                                interCommWeights[neighborComm] += cur->weight;
                        }
                        cur = cur->next;
                    }
                }

                unsigned short bestTarget = 0;
                size_t bestWeight = 0;
                for (unsigned short t = 1; t <= currentMaxLabel; ++t)
                {
                    if (t != c && interCommWeights[t] > bestWeight)
                    {
                        bestWeight = interCommWeights[t];
                        bestTarget = t;
                    }
                }

                free(interCommWeights);

                if (bestTarget > 0)
                {
                    double density = communityDensity(graph, c);
                    printf("Merging Community %hu (%zu members, density=%.4f) -> Community %hu\n",
                           c, memberCount, density, bestTarget);

                    for (int i = 0; i < graph->n; ++i)
                    {
                        if (graph->communities[i] == c)
                            graph->communities[i] = bestTarget;
                    }

                    mergesMade++;
                    totalMerges++;
                    renumberCommunities(graph);
                    refreshCommunityCount(graph);
                    break;
                }
            }
        }
    } while (mergesMade > 0);

    if (totalMerges > 0)
        printf("\nTotal merges performed: %d\n", totalMerges);
    else
        printf("No small communities to merge.\n");

    // Renumber communities to eliminate gaps
    renumberCommunities(graph);
    refreshCommunityCount(graph);

    // Calculate final metrics
    double finalMod = modularity(graph, edgeCount);

    printf("\n=== Algorithm Complete ===\n");
    printf("Final Modularity: %.5f\n", finalMod);
    printf("Final Community Count: %zu\n\n", graph->communityCount);

    // Print density for each community
    unsigned short maxLabel = maxCommunityLabel(graph);
    printf("Community Densities:\n");
    for (unsigned short c = 1; c <= maxLabel; ++c)
    {
        double density = communityDensity(graph, c);
        size_t memberCount = 0;
        for (int i = 0; i < graph->n; ++i)
            if (graph->communities[i] == c)
                memberCount++;
        if (memberCount > 0)
            printf("  Community %hu: %zu members, density = %.4f\n", c, memberCount, density);
    }
    printf("\n");

    printCommunityAssignments(graph);

    free(nodesByDegree);
}

int main()
{
    // Graph initialization
    size_t edgeCount = 0;
    Edge *edges = getEdges(&edgeCount);
    adjList *graph = createAdjList(VERTICES);
    addEdges(graph, edges, edgeCount);

    // Menu
    int choice;
    do
    {
        printf("1) Show data\n");
        printf("2) Run Phase 1 of Louvain Method\n");
        printf("3) Run Phase 2 of Louvain Method\n");
        printf("4) Run Fast Greedy Louvain Method\n");
        printf("5) Run Personal Algorithm (high-degree seed)\n");
        printf("0) Exit\n> ");
        if (scanf("%d", &choice) != 1)
            break;
        if (choice == 1)
        {
            refreshCommunityCount(graph);
            printf("\nCurrent Modularity: %.5f, Community Count: %lld\n\n", modularity(graph, edgeCount), graph->communityCount);
            printf("\nEdge Count: %zu\n\n", edgeCount);
            printf("Graph data:\n");
            printAdjList(graph, VERTICES);
            printCommunityAssignments(graph);
        }
        else if (choice == 2)
        {
            phase1(graph, edgeCount);
            refreshCommunityCount(graph);
            printf("\nPhase 1 completed.\n");
            printf("Current Modularity: %.5f, Community Count: %lld\n\n", modularity(graph, edgeCount), graph->communityCount);
            printf("Graph data:\n");
            printAdjList(graph, VERTICES);
            printCommunityAssignments(graph);
        }
        else if (choice == 3)
        {
            double finalMod = phase2(graph, edgeCount);
            refreshCommunityCount(graph);
            printf("\nPhase 2 completed.\n");
            printf("Current Modularity: %.5f, Community Count: %lld\n\n", finalMod, graph->communityCount);
            // printf("Graph data:\n");
            // printAdjList(graph, VERTICES);
            printCommunityAssignments(graph);
        }
        else if (choice == 4)
        {
            double finalMod = fastGreedy(graph, edgeCount);
            refreshCommunityCount(graph);
            printf("\nFast Greedy completed.\n");
            printf("Current Modularity: %.5f, Community Count: %lld\n\n", finalMod, graph->communityCount);
            printCommunityAssignments(graph);
        }
        else if (choice == 5)
        {
            personalAlg(graph, edgeCount);
        }
    } while (choice != 0);

    // Free
    free(edges);
    return 0;
}
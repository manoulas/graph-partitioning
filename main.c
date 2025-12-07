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
    } while (choice != 0);

    // Free
    free(edges);
    return 0;
}
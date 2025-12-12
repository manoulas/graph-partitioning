#include "helper.h"

#include <stdio.h>
#include <stdlib.h>
#include <limits.h>

Edge *getEdges(size_t *outCount)
{
    FILE *file = fopen("data.txt", "r");
    if (!file)
        return NULL;

    size_t capacity = 32;
    size_t count = 0;
    Edge *edges = malloc(capacity * sizeof(Edge));
    if (!edges)
    {
        fclose(file);
        return NULL;
    }

    while (fscanf(file, "%d %d", &edges[count].src, &edges[count].dest) == 2)
    {
        count++;
        if (count == capacity)
        {
            capacity *= 2;
            Edge *tmp = realloc(edges, capacity * sizeof(Edge));
            if (!tmp)
            {
                free(edges);
                fclose(file);
                return NULL;
            }
            edges = tmp;
        }
    }

    fclose(file);
    *outCount = count;
    return edges;
}

void addEdges(adjList *graph, const Edge *edges, size_t count)
{
    for (size_t i = 0; i < count; ++i)
        addEdge(graph, edges[i].src, edges[i].dest);
}

int cmpEdge(const void *p1, const void *p2)
{
    const CommEdge *left = p1;
    const CommEdge *right = p2;
    if (left->a != right->a)
        return (int)left->a - (int)right->a;
    return (int)left->b - (int)right->b;
}

size_t degree(adjList *graph, int node)
{
    return graph->degrees[node - 1];
}

size_t internalEdges(adjList *graph, unsigned short int community)
{
    size_t internalEdgeCount = 0;
    for (int i = 0; i < graph->n; i++)
    {
        if (graph->communities[i] != community)
            continue;

        node *cur = graph->list[i]->next;
        while (cur != NULL)
        {
            if (graph->communities[cur->v - 1] == community)
                internalEdgeCount++;
            cur = cur->next;
        }
    }
    return internalEdgeCount / 2; // each edge counted twice
}

size_t computeKi_in(adjList *graph, int nodeIdx, unsigned short int community)
{
    size_t count = 0;
    node *cur = graph->list[nodeIdx]->next;
    while (cur)
    {
        if (graph->communities[cur->v - 1] == community)
            count += cur->weight;
        cur = cur->next;
    }
    return count;
}

size_t communityWeight(adjList *graph, unsigned short int community)
{
    size_t weight = 0;
    for (int i = 0; i < graph->n; i++)
        if (graph->communities[i] == community)
            weight += degree(graph, i + 1);
    return weight;
}

void renumberCommunities(adjList *graph)
{
    if (!graph)
        return;

    unsigned short maxLabel = 0;
    for (int i = 0; i < graph->n; ++i)
        if (graph->communities[i] > maxLabel)
            maxLabel = graph->communities[i];

    if (maxLabel == 0)
    {
        graph->communityCount = 0;
        return;
    }

    unsigned short *map = calloc((size_t)maxLabel + 1, sizeof(unsigned short));
    if (!map)
        return;

    unsigned short nextLabel = 0;
    for (int i = 0; i < graph->n; ++i)
    {
        unsigned short old = graph->communities[i];
        if (old == 0)
            continue;
        if (map[old] == 0)
            map[old] = ++nextLabel;
        graph->communities[i] = map[old];
    }

    graph->communityCount = nextLabel;
    free(map);
}

size_t totalEdgeWeight(adjList *graph)
{
    if (!graph)
        return 0;
    size_t total = 0;
    for (int i = 0; i < graph->n; ++i)
        total += graph->degrees[i];
    return total / 2;
}

void freeAdjList(adjList *graph)
{
    if (!graph)
        return;
    for (int i = 0; i < graph->n; ++i)
    {
        node *cur = graph->list[i];
        while (cur)
        {
            node *next = cur->next;
            free(cur);
            cur = next;
        }
    }
    free(graph->list);
    free(graph->degrees);
    free(graph->communities);
    free(graph);
}

void refreshCommunityCount(adjList *graph)
{
    char *seen = calloc(graph->n + 1, 1);
    size_t cnt = 0;
    for (int i = 0; i < graph->n; i++)
    {
        unsigned short c = graph->communities[i];
        if (!seen[c])
        {
            seen[c] = 1;
            cnt++;
        }
    }
    graph->communityCount = cnt;
    free(seen);
}

void printCommunityAssignments(adjList *graph)
{
    if (!graph)
        return;

    unsigned short maxLabel = 0;
    for (int i = 0; i < graph->n; ++i)
        if (graph->communities[i] > maxLabel)
            maxLabel = graph->communities[i];

    if (maxLabel == 0)
    {
        printf("Community assignments:\n  (no communities yet)\n\n");
        return;
    }

    size_t *counts = calloc(maxLabel + 1, sizeof(size_t));
    size_t *next = calloc(maxLabel + 1, sizeof(size_t));
    int **members = calloc(maxLabel + 1, sizeof(int *));
    if (!counts || !next || !members)
    {
        free(counts);
        free(next);
        free(members);
        return;
    }

    for (int i = 0; i < graph->n; ++i)
    {
        unsigned short c = graph->communities[i];
        if (c == 0)
            continue;
        counts[c]++;
    }

    for (unsigned short c = 1; c <= maxLabel; ++c)
        if (counts[c])
            members[c] = calloc(counts[c], sizeof(int));

    for (int i = 0; i < graph->n; ++i)
    {
        unsigned short c = graph->communities[i];
        if (c == 0 || !members[c])
            continue;
        members[c][next[c]++] = i + 1;
    }

    printf("Community assignments:\n");
    for (unsigned short c = 1; c <= maxLabel; ++c)
    {
        if (counts[c] == 0)
            continue;
        printf("  Community %hu: ", c);
        for (size_t j = 0; j < counts[c]; ++j)
            printf("%s%d", j ? ", " : "", members[c][j]);
        printf("\n");
    }
    printf("\n");

    for (unsigned short c = 1; c <= maxLabel; ++c)
        free(members[c]);
    free(members);
    free(next);
    free(counts);
}

unsigned short maxCommunityLabel(adjList *graph)
{
    unsigned short maxLabel = 0;
    for (int i = 0; i < graph->n; ++i)
        if (graph->communities[i] > maxLabel)
            maxLabel = graph->communities[i];
    return maxLabel;
}

size_t gatherCommunityPairs(adjList *graph, CommEdge **outPairs)
{
    if (!graph || !graph->list)
        return SIZE_MAX;

    size_t cap = 128;
    size_t idx = 0;
    CommEdge *pairs = calloc(cap, sizeof(CommEdge));
    if (!pairs)
        return SIZE_MAX;

    for (int u = 0; u < graph->n; ++u)
    {
        unsigned short cu = graph->communities[u];
        if (cu == 0)
            continue;

        node *cur = graph->list[u]->next;
        while (cur)
        {
            unsigned short cv = graph->communities[cur->v - 1];
            if (cv == 0 || cu == cv || cu > cv)
            {
                cur = cur->next;
                continue;
            }

            if (idx == cap)
            {
                size_t newCap = cap * 2;
                CommEdge *tmp = realloc(pairs, newCap * sizeof(CommEdge));
                if (!tmp)
                {
                    free(pairs);
                    return SIZE_MAX;
                }
                pairs = tmp;
                cap = newCap;
            }

            pairs[idx++] = (CommEdge){cu, cv, cur->weight};
            cur = cur->next;
        }
    }

    if (idx == 0)
    {
        *outPairs = pairs;
        return 0;
    }

    qsort(pairs, idx, sizeof(CommEdge), cmpEdge);
    size_t merged = 0;
    for (size_t i = 0; i < idx;)
    {
        size_t totalWeight = pairs[i].weight;
        size_t j = i + 1;
        while (j < idx && pairs[j].a == pairs[i].a && pairs[j].b == pairs[i].b)
        {
            totalWeight += pairs[j].weight;
            ++j;
        }

        pairs[merged++] = (CommEdge){pairs[i].a, pairs[i].b, totalWeight};
        i = j;
    }

    *outPairs = pairs;
    return merged;
}

// for personalAlg
size_t nodesWithMostEdges(adjList *graph, int **outNodes)
{
    if (!graph || !graph->degrees || !outNodes)
        return 0;

    size_t maxDegree = 0;
    for (int i = 0; i < graph->n; ++i)
    {
        if (graph->degrees[i] > maxDegree)
            maxDegree = graph->degrees[i];
    }

    size_t count = 0;
    for (int i = 0; i < graph->n; ++i)
        if (graph->degrees[i] == maxDegree)
            ++count;

    if (count == 0)
    {
        *outNodes = NULL;
        return 0;
    }

    int *nodes = malloc(count * sizeof(int));
    if (!nodes)
        return 0;

    size_t idx = 0;
    for (int i = 0; i < graph->n; ++i)
    {
        if (graph->degrees[i] == maxDegree)
            nodes[idx++] = i + 1;
    }

    *outNodes = nodes;
    return count; // number of nodes with the highest degree
}

// for personalAlg
double communityDensity(adjList *graph, unsigned short community)
{
    if (!graph || !graph->list || !graph->communities || community == 0)
        return 0.0;

    size_t internal = 0;
    size_t external = 0;
    for (int i = 0; i < graph->n; ++i)
    {
        if (graph->communities[i] != community)
            continue;

        node *cur = graph->list[i]->next;
        while (cur)
        {
            int neighborIdx = cur->v - 1;
            if (neighborIdx < 0 || neighborIdx >= graph->n)
            {
                cur = cur->next;
                continue;
            }

            if (graph->communities[neighborIdx] == community)
                internal += cur->weight;
            else
                external += cur->weight;

            cur = cur->next;
        }
    }

    internal /= 2; // each internal edge appears twice in the adjacency lists
    return external == 0 ? (double)internal : (double)internal / (double)external;
}

// for personalAlg
unsigned short assignHighestDegreeCommunity(adjList *graph, double *outBeforeDensity, double *outAfterDensity)
{
    if (!graph || !graph->communities)
        return 0;

    int *topNodes = NULL;
    size_t topCount = nodesWithMostEdges(graph, &topNodes);
    if (topCount == 0)
    {
        free(topNodes);
        return 0;
    }

    int hub = topNodes[0];
    free(topNodes);

    if (hub < 1 || hub > graph->n)
        return 0;

    unsigned short targetCommunity = graph->communities[hub - 1];
    if (targetCommunity == 0)
        return 0;

    double before = communityDensity(graph, targetCommunity);
    graph->communities[hub - 1] = targetCommunity;

    node *cur = graph->list[hub - 1]->next;
    while (cur)
    {
        int idx = cur->v - 1;
        if (idx >= 0 && idx < graph->n)
            graph->communities[idx] = targetCommunity;
        cur = cur->next;
    }

    double after = communityDensity(graph, targetCommunity);
    if (outBeforeDensity)
        *outBeforeDensity = before;
    if (outAfterDensity)
        *outAfterDensity = after;

    return targetCommunity;
}

// for personalAlg
unsigned short findBestCommunity(adjList *graph, int nodeIdx, unsigned short maxLabel)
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

// for personalAlg
size_t countCommunityMembers(adjList *graph, unsigned short community)
{
    size_t count = 0;
    for (int i = 0; i < graph->n; ++i)
        if (graph->communities[i] == community)
            count++;
    return count;
}
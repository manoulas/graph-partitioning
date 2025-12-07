#include "graph.h"
#include <stdio.h>
#include <stdlib.h>

node *createNode(int v)
{
    node *newNode = (node *)malloc(sizeof(node));
    newNode->v = v;
    newNode->weight = 0;
    newNode->next = NULL;
    return newNode;
}

adjList *createAdjList(int n)
{
    adjList *newAdjList = (adjList *)malloc(sizeof(adjList));
    newAdjList->n = n;
    newAdjList->list = (node **)malloc(n * sizeof(node *));
    newAdjList->degrees = (size_t *)calloc(n, sizeof(size_t));
    newAdjList->communities = (unsigned short int *)calloc(n, sizeof(unsigned short int)); // all init to 0
    newAdjList->communityCount = n;

    for (int i = 0; i < n; i++)
    {
        newAdjList->list[i] = createNode(i + 1);
        newAdjList->communities[i] = i + 1;
    }
    return newAdjList;
}

void addEdge(adjList *graph, int s, int d)
{
    addWeightedEdge(graph, s, d, 1);
}

static void addNeighbor(node *head, int neighbor, size_t weight)
{
    node *cur = head->next;
    while (cur)
    {
        if (cur->v == neighbor)
        {
            cur->weight += weight;
            return;
        }
        cur = cur->next;
    }

    node *entry = createNode(neighbor);
    entry->weight = weight;
    entry->next = head->next;
    head->next = entry;
}

void addWeightedEdge(adjList *graph, int s, int d, size_t weight)
{
    if (weight == 0)
        return;

    node *src = graph->list[s - 1];
    addNeighbor(src, d, weight);
    graph->degrees[s - 1] += weight;

    if (s == d)
    {
        graph->degrees[s - 1] += weight;
        return;
    }

    node *dst = graph->list[d - 1];
    addNeighbor(dst, s, weight);
    graph->degrees[d - 1] += weight;
}
void printAdjList(adjList *graph, int n)
{
    for (int i = 0; i < n; i++)
    {
        node *cur = graph->list[i];
        printf("%d(w=%zu,c=%hu)", cur->v, cur->weight, graph->communities[i]);
        while (cur->next != NULL)
        {
            cur = cur->next;
            printf(" -> %d(w=%zu,c=%hu)", cur->v, cur->weight, graph->communities[cur->v - 1]);
        }
        printf("\n");
    }
}
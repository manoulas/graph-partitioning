#ifndef GRAPH_H
#define GRAPH_H
#include <stddef.h>

typedef struct node
{
	int v;
	size_t weight;
	struct node *next;
} node;

typedef struct adjList
{
	int n;
	struct node **list;
	size_t *degrees;
	unsigned short int *communities;
	size_t communityCount;
} adjList;

typedef struct
{
	int src;
	int dest;
} Edge;

typedef struct
{
	unsigned short a;
	unsigned short b;
	size_t weight;
} CommEdge;

/**
 * @struct LevelMap
 * @brief Maps each node to its corresponding supernode at a specific hierarchy level.
 *
 * This structure maintains a level-based node hierarchy by storing a direct index mapping
 * from each individual node to its parent supernode, along with tracking the total count
 * of nodes at this level to enable bounds checking and iteration.
 *
 * @member nodeToSuper Pointer to array of unsigned shorts, where nodeToSuper[i] contains
 *                     the index of the supernode that node i belongs to at this level.
 * @member nodeCount   Total number of nodes at this hierarchy level.
 */
typedef struct
{
	unsigned short *nodeToSuper;
	size_t nodeCount;
} LevelMap;

// Creates a new node with the given vertex value and initializes its adjacency list.
// Returns a pointer to the newly allocated node structure.
node *createNode(int v);

// Allocates memory for an adjacency list representation of a graph with n vertices.
// Initializes all vertex entries to NULL, preparing the graph structure for edge additions.
adjList *createAdjList(int n);

// Adds an unweighted edge between source vertex s and destination vertex d.
// Creates a new node for d in s's adjacency list, maintaining a linked list of neighbors.
void addEdge(adjList *graph, int s, int d);

// Adds a weighted edge between source vertex s and destination vertex d with specified weight.
// Inserts a new weighted node into s's adjacency list, allowing representation of weighted graphs.
void addWeightedEdge(adjList *graph, int s, int d, size_t weight);

// Traverses and prints the entire adjacency list representation for all n vertices in the graph.
// Displays each vertex and its connected neighbors, showing the complete graph structure.
void printAdjList(adjList *graph, int n);

#endif
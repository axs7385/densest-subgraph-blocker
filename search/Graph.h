#ifndef GRAPH_H
#define GRAPH_H
#include <vector>
#include <string>
struct Graph
{
    // Graph implementation details
    int numVertices;
    int numEdges;
    std::vector<int> degree;
    std::vector<std::vector<int>> adjList;
    std::vector<int> originalVertex;
    Graph();
    Graph(int n);
    // dimacs2 format init
    void initFromDimacs2(const std::string &filepath);
    void reduce(int lowerBound);
    void reduceEdge(int lowerBound);
    void reduceNei(double lowerBound);
};

#endif

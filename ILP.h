#ifndef ILP_H
#define ILP_H
#include <ilcplex/ilocplex.h>
#include <vector>
#include <cassert>
#include <cmath>
#include <iostream>
#include "Graph.h"
class BlockerILP
{
public:
    IloEnv env;
    IloModel model;
    IloCplex cplex;
    IloBoolVarArray x;   // x_i=1 if edge i is interdicted
    IloNumVarArray u, v; // the weight for an edge in both directions
public:
    BlockerILP(const Graph &g, double tau);
    ~BlockerILP();
    int solve(double timeLimit);
    int getObjectiveValue();
    void printBoundInfo();
    std::vector<int> getInterdictedEdges();
    std::vector<int> getMaxmumWeightNodes(const Graph &g);
    double getUpperBound();
    double getLowerBound();
    double getGap();
};
#endif
#include "ILP.h"

BlockerILP::BlockerILP(const Graph &g, double tau) : env(), model(env), cplex(model)
{
    cplex.setParam(IloCplex::Threads, 4);
    int n = g.numVertices;
    int m = g.numEdges;                   // undirected edges
    x = IloBoolVarArray(env, m);          // x_i=1 if edge i is interdicted
    u = IloNumVarArray(env, m, 0.0, 1.0); // the weight for an edge in one direction
    v = IloNumVarArray(env, m, 0.0, 1.0); // the weight for an edge in
    // std::cerr<<n<<' '<<std::endl;
    for (int i = 0; i < m; ++i)
    {
        model.add(u[i] + v[i] >= 1 - x[i]); // u_ij + u_ji >= 1 - x_e
    }
    // std::cerr<<"done 1"<<std::endl;
    IloExprArray node_balance(env, n);
    for (int i = 0; i < n; ++i)
    {
        node_balance[i] = IloExpr(env);
    }
    int cnt = 0;
    for (int i = 0; i < n; ++i)
    {
        for (int j : g.adjList[i])
        {
            if (i < j) // to ensure each undirected edge is considered once
            {
                // std::cerr<<i<<' '<<j<<' '<<cnt<<std::endl;
                node_balance[i] += u[cnt];
                node_balance[j] += v[cnt];
                cnt++;
            }
        }
    }
    // std::cerr<<"done 2"<<std::endl;
    for (int i = 0; i < n; ++i)
    {
        model.add(node_balance[i] <= tau); // z_i <= sum of weights of incident edges
        node_balance[i].end();
    }
    model.add(IloMinimize(env, IloSum(x))); // minimize the maximum node weight
    std::cerr << "ILP build done" << std::endl;
}

BlockerILP::~BlockerILP()
{
    env.end();
}

// 求解器求解
int BlockerILP::solve(double timeLimit = 60.0)
{
    int solved = 0;

    // 设置时间限制
    cplex.setParam(IloCplex::Param::TimeLimit, timeLimit);

    cplex.solve();
    IloAlgorithm::Status status = cplex.getStatus();

    // 无论是否找到最优解，都可以获取当前信息
    if (status == IloAlgorithm::Optimal)
    {
        solved = 1;
        std::cout << "Optimal solution found!" << std::endl;
    }
    else if (status == IloAlgorithm::Feasible)
    {
        solved = 2; // 找到可行解（可能超时）
        std::cout << "Feasible solution found (time limit reached or other limit)." << std::endl;
    }
    else
    {
        solved = 0;
        std::cerr << "ILP not solved, status: " << status << std::endl;
    }

    // 获取并输出上下界信息
    printBoundInfo();

    return solved;
}

// 新增：打印上下界信息的函数
void BlockerILP::printBoundInfo()
{
    try
    {
        // 获取当前最佳目标值（上界 - 对于最小化问题）
        double bestObj = cplex.getObjValue();
        std::cout << "Current best objective (upper bound): " << bestObj << std::endl;

        // 获取最佳下界
        double bestBound = cplex.getBestObjValue();
        std::cout << "Best bound (lower bound): " << bestBound << std::endl;

        // 计算绝对间隙
        double absGap = bestObj - bestBound;
        std::cout << "Absolute gap: " << absGap << std::endl;

        // 获取相对间隙
        double relGap = cplex.getMIPRelativeGap();
        std::cout << "Relative gap: " << relGap * 100 << "%" << std::endl;

        IloInt exploredNodes = cplex.getNnodes(); // 已探索的节点数
        std::cout << "Explored nodes: " << exploredNodes << std::endl;
    }
    catch (IloException &e)
    {
        std::cerr << "Error getting bound info: " << e.getMessage() << std::endl;
    }
}

int BlockerILP::getObjectiveValue()
{
    return round(cplex.getObjValue());
}

std::vector<int> BlockerILP::getInterdictedEdges()
{
    std::vector<int> interdictedEdges;
    int m = x.getSize();
    for (int i = 0; i < m; ++i)
    {
        if (cplex.getValue(x[i]) > 0.5)
        {
            interdictedEdges.push_back(i);
        }
    }
    return interdictedEdges;
}

std::vector<int> BlockerILP::getMaxmumWeightNodes(const Graph &g)
{
    std::vector<int> maxWeightNodes;
    double val = cplex.getObjValue();
    int n = g.numVertices;
    int m = g.numEdges;
    std::vector<double> node_weights(n, 0.0);
    int cnt = 0;
    for (int i = 0; i < n; ++i)
    {
        for (int j : g.adjList[i])
        {
            if (i < j) // to ensure each undirected edge is considered once
            {
                node_weights[i] += cplex.getValue(u[cnt]);
                node_weights[j] += cplex.getValue(v[cnt]);
                cnt++;
            }
        }
    }
    for (int i = 0; i < n; ++i)
    {
        if (node_weights[i] > val - 1e-6)
        {
            maxWeightNodes.push_back(i);
        }
    }
    return maxWeightNodes;
}

// 实现获取上下界的函数
double BlockerILP::getUpperBound()
{
    try
    {
        if (cplex.isPrimalFeasible())
        {
            return cplex.getObjValue();
        }
        return IloInfinity; // 如果没有可行解，返回无穷大
    }
    catch (IloException &e)
    {
        return IloInfinity;
    }
}

double BlockerILP::getLowerBound()
{
    try
    {
        return cplex.getBestObjValue();
    }
    catch (IloException &e)
    {
        return -IloInfinity; // 对于最小化问题，下界可能是负无穷
    }
}

double BlockerILP::getGap()
{
    try
    {
        return cplex.getMIPRelativeGap();
    }
    catch (IloException &e)
    {
        return 1.0;
    }
}
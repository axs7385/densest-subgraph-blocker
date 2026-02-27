#include "Graph.h"
#include "ILP.h"
#include "Timer.h"
const double eps = 1e-9;
void printUsage(const char *programName)
{
    std::cout << "Usage: " << programName << " [options]\n";
    std::cout << "Options:\n";
    std::cout << "  -i, --input <file>     Input graph file (DIMACS format)\n";
    std::cout << "  -o, --output <file>    Output file for results (optional)\n";
    std::cout << "  -t, --tau <value>      Tau parameter (default: 2.0)\n";
    std::cout << "  -T, --time <seconds>   Time limit for ILP solver in seconds (default: 60)\n";
    std::cout << "  -h, --help             Show this help message\n";
    std::cout << "\n";
    std::cout << "Example:\n";
    std::cout << "  " << programName << " -i graph.dimacs -t 3.5 -T 120 -o results.txt\n";
}
int main(int argc, char **argv)
{
    std::clock_t bgt = clock();
    std::string inputFile;
    std::string outputFile;
    double tau = 2.0;
    double timeLimit = 60.0;
    bool hasInput = false;
    std::vector<int> record_nm;
    Timer total_timer;
    // 解析命令行参数
    for (int i = 1; i < argc; i++)
    {
        if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0)
        {
            printUsage(argv[0]);
            return 0;
        }
        else if (strcmp(argv[i], "-i") == 0 || strcmp(argv[i], "--input") == 0)
        {
            if (i + 1 < argc)
            {
                inputFile = argv[++i];
                hasInput = true;
            }
            else
            {
                std::cerr << "Error: -i option requires a file argument\n";
                return 1;
            }
        }
        else if (strcmp(argv[i], "-o") == 0 || strcmp(argv[i], "--output") == 0)
        {
            if (i + 1 < argc)
            {
                outputFile = argv[++i];
            }
            else
            {
                std::cerr << "Error: -o option requires a file argument\n";
                return 1;
            }
        }
        else if (strcmp(argv[i], "-t") == 0 || strcmp(argv[i], "--tau") == 0)
        {
            if (i + 1 < argc)
            {
                tau = atof(argv[++i]);
            }
            else
            {
                std::cerr << "Error: -t option requires a value\n";
                return 1;
            }
        }
        else if (strcmp(argv[i], "-T") == 0 || strcmp(argv[i], "--time") == 0)
        {
            if (i + 1 < argc)
            {
                timeLimit = atof(argv[++i]);
            }
            else
            {
                std::cerr << "Error: -T option requires a value\n";
                return 1;
            }
        }
        else
        {
            std::cerr << "Error: Unknown option: " << argv[i] << "\n";
            printUsage(argv[0]);
            return 1;
        }
    }

    // 检查必要参数
    if (!hasInput)
    {
        std::cerr << "Error: Input file is required\n";
        printUsage(argv[0]);
        return 1;
    }
    Graph g;
    try
    {
        g.initFromDimacs2(inputFile.c_str());
    }
    catch (const std::exception &e)
    {
        std::cerr << "Error reading input file: " << e.what() << "\n";
        return 1;
    }
    record_nm.push_back(g.numVertices);
    record_nm.push_back(g.numEdges);

    g.reduce(int(tau + eps));
    // printf("Vertices: %d\n", g.numVertices);
    // printf("Edges: %d\n", g.numEdges);
    record_nm.push_back(g.numVertices);
    record_nm.push_back(g.numEdges);
    // for (int i = 0; i < g.numVertices; ++i) {
    //     printf("Vertex %d: Degree %d, Neighbors:", i + 1, g.degree[i]);
    //     for (int neighbor : g.adjList[i]) {
    //         printf(" %d", neighbor + 1);
    //     }
    //     printf("\n");
    // }
    // if (int(tau + eps) != int(tau + 0.5 + eps))
    //     g.reduceEdge(int(tau + eps));
    double reduced_wall_time=total_timer.getWallSeconds();
    // printf("Vertices: %d\n", g.numVertices);
    // printf("Edges: %d\n", g.numEdges);
    record_nm.push_back(g.numVertices);
    record_nm.push_back(g.numEdges);

    // if (abs(round(tau)-tau)>eps)
    //     g.reduceNei(tau);
    record_nm.push_back(g.numVertices);
    record_nm.push_back(g.numEdges);
    // for (int x:record_nm)
    //     std::cerr<<x<<' ';
    // std::cerr<<std::endl;
    // return 0;
    if (g.numVertices <= 0)
    {
        if (!outputFile.empty())
        {
            std::ofstream outFile(outputFile);
            if (outFile.is_open())
            {
                outFile << inputFile << ' ' << tau << ' ';
                for (int x : record_nm)
                    outFile << x << ' ';
                outFile << (clock() - bgt) / (double)CLOCKS_PER_SEC << ' ';
            }
            else
            {
                std::cerr << "Warning: Could not open output file: " << outputFile << "\n";
            }
        }
    }
    BlockerILP ILP(g, tau);
    printf("Build finished");
    // 求解ILP，接受异常
    int success = ILP.solve(timeLimit);
    std::stringstream result;
    if (success == 1)
    {
        result << "1 " << ILP.getObjectiveValue() << "\n";
    }
    else if (success == 2)
    {
        // 获取上下界信息
        double upperBound = ILP.getUpperBound();
        double lowerBound = ILP.getLowerBound();
        double gap = ILP.getGap();
        result << "2 " << upperBound << ' ' << lowerBound << ' ' << gap * 100 << "\n";
    }
    else
    {
        result << "0\n";
    }
    if (!outputFile.empty())
    {
        std::ofstream outFile(outputFile);
        if (outFile.is_open())
        {
            outFile << inputFile << ' ' << tau << ' ';
            for (int x : record_nm)
                outFile << x << ' ';
            // outFile << (clock() - bgt) / (double)CLOCKS_PER_SEC << ' ';
            double total_wall_time = total_timer.getWallSeconds();
            double total_cpu_time = total_timer.getCPUSeconds();
            outFile << total_wall_time<<' '<<total_cpu_time<<' '<<reduced_wall_time<<' ';
            outFile << result.str();
            outFile.close();
            std::cout << "Results written to: " << outputFile << "\n";
        }
        else
        {
            std::cerr << "Warning: Could not open output file: " << outputFile << "\n";
        }
    }
    return 0;
}
#include<bits/stdc++.h>
#include "Graph.h"
const double eps = 1e-9;
void printUsage(const char *programName)
{
    std::cout << "Usage: " << programName << " [options]\n";
    std::cout << "Options:\n";
    std::cout << "  -i, --input <file>     Input graph file (DIMACS format)\n";
    std::cout << "  -o, --output <file>    Output file for results (optional)\n";
    std::cout << "  -h, --help             Show this help message\n";
    std::cout << "\n";
    std::cout << "Example:\n";
    std::cout << "  " << programName << " -i graph.dimacs -o results.txt\n";
}
int main(int argc, char **argv)
{
    std::clock_t bgt = clock();
    std::string inputFile;
    std::string outputFile;
    bool hasInput = false;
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
    std::ofstream outFile(outputFile);
    int K=100;
    for (int i=0;i<=20*K;++i)
    {
        int x=g.numVertices;
        g.reduceNei((double)i/(double)K);
        outFile<<g.numVertices<<' '<<g.numEdges<<' ';
        // outFile<<g.numVertices<<(x==g.numVertices?" ":"!");
        if (i%K==0)
            outFile<<std::endl;
    }
    return 0;
}
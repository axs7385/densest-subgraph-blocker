#include "Graph.h"
#include <fstream>
#include <map>
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <string>
#include <queue>
Graph::Graph() = default;
Graph::Graph(int n) : numVertices(n), degree(n, 0), adjList(n), numEdges(0) {}
void Graph::initFromDimacs2(const std::string &filepath)
{
	// Implementation for reading a graph in DIMACS2 format
	// This is a placeholder; actual file reading code would go here.
	std::ifstream infile;
	char buf[1024];
	char tmps1[1024], tmps2[1024];
	std::vector<std::pair<unsigned, unsigned>> epairs;
	std::vector<unsigned> nodes;
	infile.open(filepath, std::ios::in);
	if (!infile.is_open())
	{
		fprintf(stderr, "can not find file %s\n", filepath.data());
		exit(1);
	}
	int from, to;
	infile.getline(buf, 1024);
	// BUG:buff can be potentially empty string
	while (buf[0] != 'p')
		infile.getline(buf, 1024);
	int n, m;
	sscanf(buf, "%s %s %d %d", tmps1, tmps2, &n, &m);
	int lno = 1;
	while (infile.getline(buf, 1024))
	{
		if (strlen(buf) == 0)
			continue;
		if (buf[0] != 'e')
		{
			fprintf(stderr, "ERROR in line %d\n", lno);
			continue;
		}
		sscanf(buf, "%s %d %d", tmps1, &from, &to);
		if (from != to)
		{
			epairs.push_back(std::make_pair(from, to));
			epairs.push_back(std::make_pair(to, from));
			nodes.push_back(from);
			nodes.push_back(to);
		}
		lno++;
	}
	sort(nodes.begin(), nodes.end());
	nodes.erase(unique(nodes.begin(), nodes.end()), nodes.end());

	sort(epairs.begin(), epairs.end());
	epairs.erase(unique(epairs.begin(), epairs.end()), epairs.end());

	unsigned contn = 1;
	std::map<unsigned, unsigned> idmp;
	for (unsigned i = 0; i < nodes.size(); i++)
	{
		idmp[nodes[i]] = i;
		if (nodes[i] != i)
		{
			contn = 0;
		}
	}
	if (contn == 0)
		printf("Node ids are not preserved! \n");

	n = nodes.size();
	m = epairs.size();
	printf("n = %d, (undirected) m = %d\n", n, m / 2);

	// initialize graph
	numVertices = n;
	numEdges = m / 2;
	degree.resize(n, 0);
	adjList.resize(n);
	for (unsigned i = 0; i < epairs.size(); i++)
	{
		unsigned u = idmp[epairs[i].first];
		unsigned v = idmp[epairs[i].second];
		adjList[u].push_back(v);
		degree[u]++;
	}
}
void Graph::reduce(int tau)
{
	// Implementation for reducing the graph based on a lower bound
	// This is a placeholder; actual reduction code would go here.
	std::vector<bool> toRemove(numVertices, false);
	std::queue<int> q;
	for (int i = 0; i < numVertices; ++i)
	{
		if (degree[i] <= tau)
		{
			q.push(i);
		}
	}
	// Further logic to actually remove the vertices and update the graph
	int deletedCount = 0;
	while (!q.empty())
	{
		int v = q.front();
		q.pop();
		toRemove[v] = true;
		deletedCount++;
		for (int neighbor : adjList[v])
		{
			if (!toRemove[neighbor] && degree[neighbor] > tau)
			{
				degree[neighbor]--;
				if (degree[neighbor] <= tau)
				{
					q.push(neighbor);
				}
			}
		}
	}
	// Rebuild the graph without the removed vertices
	if (deletedCount > 0)
	{
		std::vector<std::vector<int>> newAdjList;
		std::vector<int> newDegree;
		std::vector<int> oldToNew(numVertices, -1);
		int newIndex = 0;
		for (int i = 0; i < numVertices; ++i)
		{
			if (!toRemove[i])
			{
				oldToNew[i] = newIndex++;
				newAdjList.push_back(std::vector<int>());
			}
		}
		numEdges = 0;
		for (int i = 0; i < numVertices; ++i)
		{
			if (!toRemove[i])
			{
				for (int neighbor : adjList[i])
				{
					if (!toRemove[neighbor])
					{
						newAdjList[oldToNew[i]].push_back(oldToNew[neighbor]);
					}
				}
				int degree = newAdjList[oldToNew[i]].size();
				newDegree.push_back(degree);
				numEdges += degree;
			}
		}
		adjList = newAdjList;
		degree = newDegree;
		numVertices = newIndex;
		numEdges /= 2; // since the graph is undirected
	}
}

void Graph::reduceEdge(int tau)
{
	// Implementation for reducing the graph based on a lower bound
	// This is a placeholder; actual reduction code would go here.
	std::vector<bool> toRemove(numVertices, false);
	std::queue<int> q;
	for (int i = 0; i < numVertices; ++i)
	{
		if (degree[i] <= tau)
		{
			q.push(i);
		}
		if (degree[i] == tau + 1)
		{
			for (int neighbor : adjList[i])
				if (degree[neighbor] == tau + 1)
				{
					q.push(i);
					break;
				}
		}
	}
	// Further logic to actually remove the vertices and update the graph
	int deletedCount = 0;
	while (!q.empty())
	{
		int v = q.front();
		q.pop();
		if (toRemove[v])
			continue;
		toRemove[v] = true;
		deletedCount++;
		for (int neighbor : adjList[v])
		{
			if (!toRemove[neighbor] && degree[neighbor] > tau)
			{
				degree[neighbor]--;
				if (degree[neighbor] <= tau)
				{
					q.push(neighbor);
				}
				if (degree[neighbor] == tau + 1)
				{
					for (int neighbor_2 : adjList[neighbor])
					{
						if (degree[neighbor_2] == tau + 1)
						{
							q.push(neighbor);
							q.push(neighbor_2);
							break;
						}
					}
				}
			}
		}
	}
	// Rebuild the graph without the removed vertices
	if (deletedCount > 0)
	{
		std::vector<std::vector<int>> newAdjList;
		std::vector<int> newDegree;
		std::vector<int> oldToNew(numVertices, -1);
		int newIndex = 0;
		for (int i = 0; i < numVertices; ++i)
		{
			if (!toRemove[i])
			{
				oldToNew[i] = newIndex++;
				newAdjList.push_back(std::vector<int>());
			}
		}
		numEdges = 0;
		for (int i = 0; i < numVertices; ++i)
		{
			if (!toRemove[i])
			{
				for (int neighbor : adjList[i])
				{
					if (!toRemove[neighbor])
					{
						newAdjList[oldToNew[i]].push_back(oldToNew[neighbor]);
					}
				}
				int degree = newAdjList[oldToNew[i]].size();
				newDegree.push_back(degree);
				numEdges += degree;
			}
		}
		adjList = newAdjList;
		degree = newDegree;
		numVertices = newIndex;
		numEdges /= 2; // since the graph is undirected
	}
}
void Graph::reduceNei(double _tau)
{
	// Implementation for reducing the graph based on a lower bound
	// This is a placeholder; actual reduction code would go here.
	std::vector<bool> toRemove(numVertices, false);
	std::vector<bool> inque(numVertices,false);
	std::vector<int> cnt(numVertices,0);
	std::queue<int> q;
	double eps=1e-9;
	int tau=(int)(_tau+eps);
	for (int i = 0; i < numVertices; ++i)
	{
		if (degree[i] <= tau && !inque[i])
		{
			q.push(i);
			inque[i]=1;
		}
		if (degree[i] == tau + 1)
		{
			for (int neighbor : adjList[i])
			{
				++cnt[neighbor];
				if (!inque[neighbor] && degree[neighbor]-cnt[neighbor]*(_tau-tau) < _tau+eps)
				{
					q.push(neighbor);
					inque[neighbor]=1;
				}
			}
		}
	}
	// Further logic to actually remove the vertices and update the graph
	int deletedCount = 0;
	while (!q.empty())
	{
		int v = q.front();
		q.pop();
		if (toRemove[v])
			continue;
		toRemove[v] = true;
		deletedCount++;
		if (degree[v]==tau+1)
		{
			for (int neighbor : adjList[v])
				--cnt[neighbor];
		}
		for (int neighbor : adjList[v])
		{
			if (!toRemove[neighbor] && degree[neighbor] > tau)
			{
				degree[neighbor]--;
				if (degree[neighbor] <= tau && !inque[neighbor])
				{
					q.push(neighbor);
					inque[neighbor]=1;
					for (int neighbor_2 : adjList[neighbor])
						--cnt[neighbor_2];
				}
				if (!inque[neighbor] && degree[neighbor]-cnt[neighbor]*(_tau-tau) < _tau+eps)
				{
					q.push(neighbor);
					inque[neighbor]=1;
				}
				if (degree[neighbor] == tau + 1)
				{
					for (int neighbor_2 : adjList[neighbor])
					{
						++cnt[neighbor_2];
						if (!inque[neighbor_2] && degree[neighbor_2]-cnt[neighbor_2]*(_tau-tau) < _tau+eps)
						{
							q.push(neighbor);
							inque[neighbor]=1;
						}
					}
				}
			}
		}
	}
	// Rebuild the graph without the removed vertices
	if (deletedCount > 0)
	{
		std::vector<std::vector<int>> newAdjList;
		std::vector<int> newDegree;
		std::vector<int> oldToNew(numVertices, -1);
		int newIndex = 0;
		for (int i = 0; i < numVertices; ++i)
		{
			if (!toRemove[i])
			{
				oldToNew[i] = newIndex++;
				newAdjList.push_back(std::vector<int>());
			}
		}
		numEdges = 0;
		for (int i = 0; i < numVertices; ++i)
		{
			if (!toRemove[i])
			{
				for (int neighbor : adjList[i])
				{
					if (!toRemove[neighbor])
					{
						newAdjList[oldToNew[i]].push_back(oldToNew[neighbor]);
					}
				}
				int degree = newAdjList[oldToNew[i]].size();
				newDegree.push_back(degree);
				numEdges += degree;
			}
		}
		adjList = newAdjList;
		degree = newDegree;
		numVertices = newIndex;
		numEdges /= 2; // since the graph is undirected
	}
}
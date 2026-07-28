#include "Graph.h"
#include <fstream>
#include <map>
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <string>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
Graph::Graph() = default;
Graph::Graph(int n) : numVertices(n), degree(n, 0), adjList(n), originalVertex(n), numEdges(0)
{
	for (int i = 0; i < n; ++i)
		originalVertex[i] = i;
}
void Graph::initFromDimacs2(const std::string &filepath)
{
	std::ifstream infile(filepath);
	if (!infile)
		throw std::runtime_error("cannot open DIMACS file: " + filepath);
	int declaredVertices = -1;
	int declaredEdges = -1;
	std::vector<std::pair<int, int>> rawEdges;
	std::string line;
	int lineNumber = 0;
	while (std::getline(infile, line))
	{
		++lineNumber;
		const std::size_t first = line.find_first_not_of(" \t\r");
		if (first == std::string::npos || line[first] == 'c')
			continue;
		std::istringstream input(line.substr(first));
		char kind = '\0';
		input >> kind;
		if (kind == 'p')
		{
			std::string format;
			if (declaredVertices >= 0 || !(input >> format >> declaredVertices >> declaredEdges) ||
				declaredVertices < 0 || declaredEdges < 0)
				throw std::runtime_error("invalid DIMACS header at line " + std::to_string(lineNumber));
		}
		else if (kind == 'e')
		{
			int from = 0, to = 0;
			if (declaredVertices < 0 || !(input >> from >> to) || from == to)
				throw std::runtime_error("invalid DIMACS edge at line " + std::to_string(lineNumber));
			rawEdges.emplace_back(from, to);
		}
		else
			throw std::runtime_error("unsupported DIMACS record at line " + std::to_string(lineNumber));
	}
	if (declaredVertices < 0)
		throw std::runtime_error("DIMACS file has no problem line: " + filepath);
	if (static_cast<int>(rawEdges.size()) != declaredEdges)
		throw std::runtime_error("DIMACS edge count does not match the header: " + filepath);

	bool oneBased = true, zeroBased = true;
	std::vector<int> labels;
	labels.reserve(rawEdges.size() * 2);
	for (const auto &[from, to] : rawEdges)
	{
		oneBased = oneBased && from >= 1 && from <= declaredVertices && to >= 1 && to <= declaredVertices;
		zeroBased = zeroBased && from >= 0 && from < declaredVertices && to >= 0 && to < declaredVertices;
		labels.push_back(from);
		labels.push_back(to);
	}
	std::map<int, int> remap;
	if (!oneBased && !zeroBased)
	{
		std::sort(labels.begin(), labels.end());
		labels.erase(std::unique(labels.begin(), labels.end()), labels.end());
		if (static_cast<int>(labels.size()) > declaredVertices)
			throw std::runtime_error("DIMACS uses more vertex labels than declared: " + filepath);
		for (std::size_t i = 0; i < labels.size(); ++i)
			remap[labels[i]] = static_cast<int>(i);
	}
	std::set<std::pair<int, int>> edges;
	for (const auto &[from, to] : rawEdges)
	{
		int u = oneBased ? from - 1 : (zeroBased ? from : remap.at(from));
		int v = oneBased ? to - 1 : (zeroBased ? to : remap.at(to));
		if (u > v)
			std::swap(u, v);
		if (!edges.emplace(u, v).second)
			throw std::runtime_error("parallel DIMACS edge is unsupported: " + filepath);
	}
	numVertices = declaredVertices;
	numEdges = static_cast<int>(edges.size());
	degree.assign(numVertices, 0);
	adjList.assign(numVertices, {});
	originalVertex.resize(numVertices);
	for (int i = 0; i < numVertices; ++i)
		originalVertex[i] = i;
	for (const auto &[u, v] : edges)
	{
		adjList[u].push_back(v);
		adjList[v].push_back(u);
		++degree[u];
		++degree[v];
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
		std::vector<int> newOriginalVertex;
		std::vector<int> oldToNew(numVertices, -1);
		int newIndex = 0;
		for (int i = 0; i < numVertices; ++i)
		{
			if (!toRemove[i])
			{
				oldToNew[i] = newIndex++;
					newAdjList.push_back(std::vector<int>());
					newOriginalVertex.push_back(originalVertex[i]);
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
		originalVertex = newOriginalVertex;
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
		std::vector<int> newOriginalVertex;
		std::vector<int> oldToNew(numVertices, -1);
		int newIndex = 0;
		for (int i = 0; i < numVertices; ++i)
		{
			if (!toRemove[i])
			{
				oldToNew[i] = newIndex++;
					newAdjList.push_back(std::vector<int>());
					newOriginalVertex.push_back(originalVertex[i]);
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
		originalVertex = newOriginalVertex;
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
								q.push(neighbor_2);
								inque[neighbor_2]=1;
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
		std::vector<int> newOriginalVertex;
		std::vector<int> oldToNew(numVertices, -1);
		int newIndex = 0;
		for (int i = 0; i < numVertices; ++i)
		{
			if (!toRemove[i])
			{
				oldToNew[i] = newIndex++;
					newAdjList.push_back(std::vector<int>());
					newOriginalVertex.push_back(originalVertex[i]);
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
		originalVertex = newOriginalVertex;
		numVertices = newIndex;
		numEdges /= 2; // since the graph is undirected
	}
}

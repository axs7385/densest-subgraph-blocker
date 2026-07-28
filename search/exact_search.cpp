#include "Graph.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include <sys/resource.h>

namespace {

using Clock = std::chrono::steady_clock;

struct Rational {
  std::int64_t num = 0;
  std::int64_t den = 1;
};

std::int64_t checkedInt64(const __int128 value, const char *context) {
  if (value < std::numeric_limits<std::int64_t>::min() ||
      value > std::numeric_limits<std::int64_t>::max()) {
    throw std::range_error(std::string(context) + " exceeds the exact 64-bit capacity domain");
  }
  return static_cast<std::int64_t>(value);
}

Rational parseRational(const std::string &text) {
  if (text.empty() || text[0] == '-') {
    throw std::invalid_argument("tau must be a nonnegative decimal");
  }
  const auto slash = text.find('/');
  std::int64_t num = 0;
  std::int64_t den = 1;
  if (slash != std::string::npos) {
    num = std::stoll(text.substr(0, slash));
    den = std::stoll(text.substr(slash + 1));
  } else {
    const auto dot = text.find('.');
    const std::string whole = dot == std::string::npos ? text : text.substr(0, dot);
    const std::string frac = dot == std::string::npos ? "" : text.substr(dot + 1);
    den = 1;
    for (std::size_t i = 0; i < frac.size(); ++i) {
      den = checkedInt64(static_cast<__int128>(den) * 10, "tau denominator");
    }
    num = checkedInt64(static_cast<__int128>(std::stoll(whole.empty() ? "0" : whole)) * den,
                       "tau numerator");
    if (!frac.empty()) {
      num = checkedInt64(static_cast<__int128>(num) + std::stoll(frac), "tau numerator");
    }
  }
  if (den <= 0) {
    throw std::invalid_argument("tau denominator must be positive");
  }
  const auto g = std::gcd(num, den);
  return {num / g, den / g};
}

double asDouble(const Rational &r) {
  return static_cast<double>(r.num) / static_cast<double>(r.den);
}

struct SimpleGraph {
  int n = 0;
  std::vector<std::pair<int, int>> edges;
  std::vector<std::vector<int>> incident;
  std::vector<int> originalVertex;
  std::vector<std::uint64_t> edgeKey;
};

void validateExactCapacityDomain(const SimpleGraph &graph, const Rational &tau) {
  if (tau.num < 0 || tau.den <= 0) {
    throw std::invalid_argument("tau must be a nonnegative rational");
  }
  if (tau.num / tau.den > std::numeric_limits<int>::max() - 2LL) {
    throw std::range_error("tau integral part is too large for exact preprocessing");
  }
  const __int128 totalSource =
      static_cast<__int128>(tau.den) * static_cast<__int128>(graph.edges.size());
  if (totalSource >= std::numeric_limits<std::int64_t>::max()) {
    throw std::range_error("tau denominator and graph size exceed the exact max-flow domain");
  }
}

int scaledCeiling(const std::int64_t value, const std::int64_t denominator) {
  const __int128 quotient =
      (static_cast<__int128>(value) + denominator - 1) / denominator;
  if (quotient > std::numeric_limits<int>::max()) {
    throw std::range_error("scaled lower bound exceeds int range");
  }
  return static_cast<int>(quotient);
}

std::int64_t densityFloor(const Rational &tau, const int vertices) {
  return checkedInt64(static_cast<__int128>(tau.num) * vertices / tau.den,
                      "density floor");
}

std::uint64_t originalEdgeKey(int u, int v) {
  if (u > v) {
    std::swap(u, v);
  }
  return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(u)) << 32U) |
         static_cast<std::uint32_t>(v);
}

SimpleGraph fromLegacyGraph(const Graph &g) {
  SimpleGraph result;
  result.n = g.numVertices;
  result.incident.assign(result.n, {});
  result.originalVertex = g.originalVertex;
  if (result.originalVertex.size() != static_cast<std::size_t>(result.n)) {
    result.originalVertex.resize(result.n);
    std::iota(result.originalVertex.begin(), result.originalVertex.end(), 0);
  }
  for (int u = 0; u < result.n; ++u) {
    for (const int v : g.adjList[u]) {
      if (u < v) {
        const int id = static_cast<int>(result.edges.size());
        result.edges.emplace_back(u, v);
        result.edgeKey.push_back(originalEdgeKey(result.originalVertex[u], result.originalVertex[v]));
        result.incident[u].push_back(id);
        result.incident[v].push_back(id);
      }
    }
  }
  return result;
}

SimpleGraph compactGraph(const SimpleGraph &g, const std::vector<unsigned char> &activeVertex,
                         const std::vector<unsigned char> &activeEdge) {
  std::vector<int> map(g.n, -1);
  int next = 0;
  for (int u = 0; u < g.n; ++u) {
    if (activeVertex[u]) {
      map[u] = next++;
    }
  }
  SimpleGraph result;
  result.n = next;
  result.incident.assign(next, {});
  result.originalVertex.reserve(next);
  for (int u = 0; u < g.n; ++u) {
    if (activeVertex[u]) {
      result.originalVertex.push_back(g.originalVertex[u]);
    }
  }
  for (std::size_t id = 0; id < g.edges.size(); ++id) {
    if (!activeEdge[id]) {
      continue;
    }
    const auto [u, v] = g.edges[id];
    if (!activeVertex[u] || !activeVertex[v]) {
      continue;
    }
    const int newId = static_cast<int>(result.edges.size());
    result.edges.emplace_back(map[u], map[v]);
    result.edgeKey.push_back(g.edgeKey[id]);
    result.incident[map[u]].push_back(newId);
    result.incident[map[v]].push_back(newId);
  }
  return result;
}

std::uint64_t graphHash(const SimpleGraph &g) {
  std::uint64_t hash = 1469598103934665603ULL;
  const auto mix = [&](const std::uint64_t value, std::uint64_t &state) {
    state ^= value;
    state *= 1099511628211ULL;
  };
  mix(static_cast<std::uint64_t>(g.n), hash);
  mix(static_cast<std::uint64_t>(g.edges.size()), hash);
  for (const auto &[u, v] : g.edges) {
    mix(static_cast<std::uint64_t>(u), hash);
    mix(static_cast<std::uint64_t>(v), hash);
  }
  return hash;
}

struct LegacyPreResult {
  SimpleGraph graph;
  int nDegree = 0;
  int mDegree = 0;
  int nPair = 0;
  int mPair = 0;
};

LegacyPreResult legacyPreprocessGraph(Graph g, const Rational &tau) {
  const int integral = static_cast<int>(tau.num / tau.den);
  g.reduce(integral);
  LegacyPreResult result;
  result.nDegree = g.numVertices;
  result.mDegree = g.numEdges;
  const __int128 twiceRemainder = static_cast<__int128>(2) * (tau.num % tau.den);
  if (twiceRemainder >= tau.den) {
    g.reduceEdge(integral);
  }
  result.nPair = g.numVertices;
  result.mPair = g.numEdges;
  if (tau.num % tau.den != 0) {
    g.reduceNei(asDouble(tau));
  }
  result.graph = fromLegacyGraph(g);
  return result;
}

Graph toLegacyGraph(const SimpleGraph &graph) {
  Graph legacy(graph.n);
  legacy.numEdges = static_cast<int>(graph.edges.size());
  legacy.degree.assign(graph.n, 0);
  legacy.adjList.assign(graph.n, {});
  legacy.originalVertex = graph.originalVertex;
  if (legacy.originalVertex.size() != static_cast<std::size_t>(graph.n)) {
    legacy.originalVertex.resize(graph.n);
    std::iota(legacy.originalVertex.begin(), legacy.originalVertex.end(), 0);
  }
  for (const auto &[u, v] : graph.edges) {
    legacy.adjList[u].push_back(v);
    legacy.adjList[v].push_back(u);
    ++legacy.degree[u];
    ++legacy.degree[v];
  }
  return legacy;
}

SimpleGraph formalPreprocess(const SimpleGraph &g, const Rational &tau) {
  const int integral = static_cast<int>(tau.num / tau.den);
  const std::int64_t fractional = tau.num - static_cast<std::int64_t>(integral) * tau.den;
  std::vector<unsigned char> activeVertex(g.n, 1);
  std::vector<unsigned char> activeEdge(g.edges.size(), 1);
  std::vector<unsigned char> low(g.n, 0);
  std::vector<int> degree(g.n, 0);
  std::vector<int> lowCount(g.n, 0);
  std::vector<unsigned char> queued(g.n, 0);
  std::queue<int> queue;

  for (int u = 0; u < g.n; ++u) {
    degree[u] = static_cast<int>(g.incident[u].size());
    low[u] = degree[u] <= integral + 1;
  }
  for (const auto &[u, v] : g.edges) {
    if (low[v]) {
      ++lowCount[u];
    }
    if (low[u]) {
      ++lowCount[v];
    }
  }
  const auto reducible = [&](const int u) {
    return activeVertex[u] &&
           static_cast<__int128>(fractional) * lowCount[u] >=
               static_cast<__int128>(tau.den) * degree[u] - tau.num;
  };
  const auto enqueue = [&](const int u) {
    if (activeVertex[u] && !queued[u] && reducible(u)) {
      queue.push(u);
      queued[u] = 1;
    }
  };
  for (int u = 0; u < g.n; ++u) {
    enqueue(u);
  }

  std::vector<unsigned char> inCluster(g.n, 0);
  std::vector<int> removedDegree(g.n, 0);
  std::vector<int> affected;
  std::vector<int> becameLow;
  while (!queue.empty()) {
    const int center = queue.front();
    queue.pop();
    queued[center] = 0;
    if (!reducible(center)) {
      continue;
    }
    std::vector<int> cluster{center};
    inCluster[center] = 1;
    for (const int id : g.incident[center]) {
      if (!activeEdge[id]) {
        continue;
      }
      const auto [a, b] = g.edges[id];
      const int v = a == center ? b : a;
      if (activeVertex[v] && low[v] && !inCluster[v]) {
        inCluster[v] = 1;
        cluster.push_back(v);
      }
    }

    affected.clear();
    for (const int u : cluster) {
      activeVertex[u] = 0;
    }
    for (const int u : cluster) {
      for (const int id : g.incident[u]) {
        if (!activeEdge[id]) {
          continue;
        }
        const auto [a, b] = g.edges[id];
        const int v = a == u ? b : a;
        activeEdge[id] = 0;
        if (activeVertex[v]) {
          if (removedDegree[v]++ == 0) {
            affected.push_back(v);
          }
          if (low[u]) {
            --lowCount[v];
          }
        }
      }
    }
    becameLow.clear();
    for (const int v : affected) {
      const int oldDegree = degree[v];
      degree[v] -= removedDegree[v];
      removedDegree[v] = 0;
      if (oldDegree > integral + 1 && degree[v] <= integral + 1) {
        low[v] = 1;
        becameLow.push_back(v);
      }
    }
    for (const int v : becameLow) {
      for (const int id : g.incident[v]) {
        if (!activeEdge[id]) {
          continue;
        }
        const auto [a, b] = g.edges[id];
        const int w = a == v ? b : a;
        if (activeVertex[w]) {
          ++lowCount[w];
          enqueue(w);
        }
      }
    }
    for (const int v : affected) {
      enqueue(v);
    }
    for (const int u : cluster) {
      inCluster[u] = 0;
    }
  }
  return compactGraph(g, activeVertex, activeEdge);
}

class Deadline {
 public:
  Deadline(const Clock::time_point start, const double seconds)
      : end_(start + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(seconds))) {}

  bool expired() const {
    return (cancel_ != nullptr && cancel_->load(std::memory_order_relaxed)) || Clock::now() >= end_;
  }

  Deadline withCancellation(const std::atomic<bool> &cancel) const {
    return Deadline(end_, &cancel);
  }

 private:
  Deadline(const Clock::time_point end, const std::atomic<bool> *cancel)
      : end_(end), cancel_(cancel) {}

  Clock::time_point end_;
  const std::atomic<bool> *cancel_ = nullptr;
};

class Dinic {
 public:
  struct Arc {
    int to;
    int reverse;
    std::int64_t capacity;
  };

  Dinic(const int n, const Deadline &deadline) : graph_(n), level_(n), next_(n), deadline_(deadline) {}

  void addArc(const int from, const int to, const std::int64_t capacity) {
    Arc forward{to, static_cast<int>(graph_[to].size()), capacity};
    Arc reverse{from, static_cast<int>(graph_[from].size()), 0};
    graph_[from].push_back(forward);
    graph_[to].push_back(reverse);
  }

  std::pair<std::int64_t, bool> maxFlow(const int source, const int sink) {
    std::int64_t flow = 0;
    while (buildLevels(source, sink)) {
      std::fill(next_.begin(), next_.end(), 0);
      while (true) {
        const std::int64_t sent = send(source, sink, std::numeric_limits<std::int64_t>::max() / 4);
        if (timedOut_) {
          return {flow, false};
        }
        if (sent == 0) {
          break;
        }
        flow += sent;
      }
    }
    return {flow, !timedOut_};
  }

  std::pair<std::vector<unsigned char>, bool> reachable(const int source) const {
    std::vector<unsigned char> seen(graph_.size(), 0);
    std::queue<int> queue;
    queue.push(source);
    seen[source] = 1;
    std::uint64_t checks = 0;
    while (!queue.empty()) {
      if ((++checks & 8191U) == 0U && deadline_.expired()) {
        return {std::move(seen), false};
      }
      const int u = queue.front();
      queue.pop();
      for (const Arc &arc : graph_[u]) {
        if (arc.capacity > 0 && !seen[arc.to]) {
          seen[arc.to] = 1;
          queue.push(arc.to);
        }
      }
    }
    return {std::move(seen), true};
  }

 private:
  bool checkTime() {
    if ((++checks_ & 8191U) == 0U && deadline_.expired()) {
      timedOut_ = true;
    }
    return timedOut_;
  }

  bool buildLevels(const int source, const int sink) {
    std::fill(level_.begin(), level_.end(), -1);
    std::queue<int> queue;
    queue.push(source);
    level_[source] = 0;
    while (!queue.empty() && !timedOut_) {
      const int u = queue.front();
      queue.pop();
      for (const Arc &arc : graph_[u]) {
        if (arc.capacity > 0 && level_[arc.to] < 0) {
          level_[arc.to] = level_[u] + 1;
          queue.push(arc.to);
        }
      }
      checkTime();
    }
    return !timedOut_ && level_[sink] >= 0;
  }

  std::int64_t send(const int u, const int sink, const std::int64_t limit) {
    if (u == sink) {
      return limit;
    }
    if (checkTime()) {
      return 0;
    }
    for (int &i = next_[u]; i < static_cast<int>(graph_[u].size()); ++i) {
      Arc &arc = graph_[u][i];
      if (arc.capacity <= 0 || level_[arc.to] != level_[u] + 1) {
        continue;
      }
      const std::int64_t sent = send(arc.to, sink, std::min(limit, arc.capacity));
      if (sent > 0) {
        arc.capacity -= sent;
        graph_[arc.to][arc.reverse].capacity += sent;
        return sent;
      }
      if (timedOut_) {
        return 0;
      }
    }
    return 0;
  }

  std::vector<std::vector<Arc>> graph_;
  std::vector<int> level_;
  std::vector<int> next_;
  const Deadline &deadline_;
  std::uint64_t checks_ = 0;
  bool timedOut_ = false;
};

struct OracleResult {
  bool completed = false;
  std::int64_t excessScaled = 0;
  int vertexCount = 0;
  std::vector<int> internalEdges;
};

struct SearchStats {
  std::uint64_t nodes = 0;
  std::uint64_t minCuts = 0;
  std::uint64_t lowerBoundPrunes = 0;
  std::uint64_t generatedBranches = 0;
  std::uint64_t budgetRounds = 0;
  int maxDepth = 0;
  double minCutSeconds = 0.0;
  double incumbentSeconds = 0.0;
};

class PseudoforestLayer {
 public:
  explicit PseudoforestLayer(const int n) : parent_(n), vertices_(n, 1), edges_(n, 0) {
    std::iota(parent_.begin(), parent_.end(), 0);
  }

  bool add(const int u, const int v) {
    int a = find(u);
    int b = find(v);
    if (a == b) {
      if (edges_[a] + 1 > vertices_[a]) {
        return false;
      }
      ++edges_[a];
      return true;
    }
    if (edges_[a] + edges_[b] + 1 > vertices_[a] + vertices_[b]) {
      return false;
    }
    if (vertices_[a] < vertices_[b]) {
      std::swap(a, b);
    }
    parent_[b] = a;
    vertices_[a] += vertices_[b];
    edges_[a] += edges_[b] + 1;
    return true;
  }

 private:
  int find(const int u) {
    if (parent_[u] != u) {
      parent_[u] = find(parent_[u]);
    }
    return parent_[u];
  }

  std::vector<int> parent_;
  std::vector<int> vertices_;
  std::vector<int> edges_;
};

class BoundedForestLayer {
 public:
  BoundedForestLayer(const int n, const int componentLimit)
      : parent_(n), size_(n, 1), componentLimit_(componentLimit) {
    std::iota(parent_.begin(), parent_.end(), 0);
  }

  bool add(const int u, const int v) {
    int a = find(u);
    int b = find(v);
    if (a == b || size_[a] + size_[b] > componentLimit_) {
      return false;
    }
    if (size_[a] < size_[b]) {
      std::swap(a, b);
    }
    parent_[b] = a;
    size_[a] += size_[b];
    return true;
  }

 private:
  int find(const int u) {
    if (parent_[u] != u) {
      parent_[u] = find(parent_[u]);
    }
    return parent_[u];
  }

  std::vector<int> parent_;
  std::vector<int> size_;
  int componentLimit_;
};

std::vector<int> feasibleIncumbent(const SimpleGraph &graph, const Rational &tau,
                                   const Deadline &deadline) {
  const int integral = static_cast<int>(tau.num / tau.den);
  const std::int64_t fractional = tau.num - static_cast<std::int64_t>(integral) * tau.den;
  const bool hasFractionalLayer = static_cast<__int128>(fractional) * 2 >= tau.den;
  const std::int64_t componentLimit64 =
      hasFractionalLayer ? tau.den / (tau.den - fractional) : 0;
  if (componentLimit64 > std::numeric_limits<int>::max()) {
    throw std::range_error("fractional component limit exceeds int range");
  }
  const int componentLimit = static_cast<int>(componentLimit64);
  std::vector<int> degree(graph.n, 0);
  for (const auto &[u, v] : graph.edges) {
    ++degree[u];
    ++degree[v];
  }
  std::vector<int> base(graph.edges.size());
  std::iota(base.begin(), base.end(), 0);
  const int randomTrials = graph.edges.size() < 1000     ? 2048
                           : graph.edges.size() < 100000 ? 64
                           : graph.edges.size() < 500000 ? 12
                                                        : 4;
  std::vector<unsigned char> bestKept(graph.edges.size(), 0);
  int bestCount = 0;
  const auto consider = [&](const std::vector<int> &order) {
    if (deadline.expired()) {
      return false;
    }
    std::vector<unsigned char> candidate(graph.edges.size(), 0);
    std::vector<PseudoforestLayer> integralLayers;
    integralLayers.reserve(integral);
    for (int i = 0; i < integral; ++i) {
      integralLayers.emplace_back(graph.n);
    }
    int count = 0;
    for (std::size_t position = 0; position < order.size(); ++position) {
      if ((position & 16383U) == 0U && deadline.expired()) {
        return false;
      }
      const int id = order[position];
      const auto [u, v] = graph.edges[id];
      for (auto &layer : integralLayers) {
        if (layer.add(u, v)) {
          candidate[id] = 1;
          ++count;
          break;
        }
      }
    }
    if (hasFractionalLayer) {
      BoundedForestLayer layer(graph.n, componentLimit);
      for (std::size_t position = 0; position < order.size(); ++position) {
        if ((position & 16383U) == 0U && deadline.expired()) {
          return false;
        }
        const int id = order[position];
        if (candidate[id]) {
          continue;
        }
        const auto [u, v] = graph.edges[id];
        if (layer.add(u, v)) {
          candidate[id] = 1;
          ++count;
        }
      }
    }
    if (count > bestCount) {
      bestCount = count;
      bestKept.swap(candidate);
    }
    return true;
  };

  if (consider(base)) {
    std::vector<int> order(base.rbegin(), base.rend());
    consider(order);
    if (!deadline.expired()) {
      order = base;
      std::stable_sort(order.begin(), order.end(), [&](const int left, const int right) {
        const auto [lu, lv] = graph.edges[left];
        const auto [ru, rv] = graph.edges[right];
        const int leftScore = degree[lu] + degree[lv];
        const int rightScore = degree[ru] + degree[rv];
        return leftScore != rightScore ? leftScore > rightScore : left < right;
      });
      if (consider(order)) {
        std::reverse(order.begin(), order.end());
        consider(order);
      }
    }
  }

  std::mt19937_64 generator(0xBDED2026ULL);
  for (int trial = 0; trial < randomTrials && !deadline.expired(); ++trial) {
    std::vector<int> order = base;
    bool complete = true;
    for (std::size_t i = order.size(); i > 1; --i) {
      if ((i & 65535U) == 0U && deadline.expired()) {
        complete = false;
        break;
      }
      std::uniform_int_distribution<std::size_t> distribution(0, i - 1);
      std::swap(order[i - 1], order[distribution(generator)]);
    }
    if (!complete || !consider(order)) {
      break;
    }
  }

  std::vector<int> deleted;
  for (std::size_t id = 0; id < graph.edges.size(); ++id) {
    if (!bestKept[id]) {
      deleted.push_back(static_cast<int>(id));
    }
  }
  return deleted;
}

OracleResult maximumExcess(const SimpleGraph &g, const std::vector<unsigned char> &active,
                           const Rational &tau, const Deadline &deadline, SearchStats &stats) {
  const auto begin = Clock::now();
  ++stats.minCuts;
  if (deadline.expired()) {
    return {};
  }
  int activeCount = 0;
  std::vector<int> edgeNode(g.edges.size(), -1);
  for (std::size_t id = 0; id < g.edges.size(); ++id) {
    if ((id & 65535U) == 0U && deadline.expired()) {
      stats.minCutSeconds += std::chrono::duration<double>(Clock::now() - begin).count();
      return {};
    }
    if (active[id]) {
      edgeNode[id] = activeCount++;
    }
  }
  const int edgeBase = 0;
  const int vertexBase = activeCount;
  const int source = vertexBase + g.n;
  const int sink = source + 1;
  Dinic flow(sink + 1, deadline);
  const std::int64_t positiveWeight = checkedInt64(
      static_cast<__int128>(tau.den) * activeCount, "maximum-excess source capacity");
  const std::int64_t infinity = checkedInt64(
      static_cast<__int128>(positiveWeight) + 1, "maximum-excess infinite capacity");
  for (std::size_t id = 0; id < g.edges.size(); ++id) {
    if ((id & 65535U) == 0U && deadline.expired()) {
      stats.minCutSeconds += std::chrono::duration<double>(Clock::now() - begin).count();
      return {};
    }
    if (!active[id]) {
      continue;
    }
    const int node = edgeBase + edgeNode[id];
    const auto [u, v] = g.edges[id];
    flow.addArc(source, node, tau.den);
    flow.addArc(node, vertexBase + u, infinity);
    flow.addArc(node, vertexBase + v, infinity);
  }
  for (int u = 0; u < g.n; ++u) {
    flow.addArc(vertexBase + u, sink, tau.num);
  }
  const auto [value, completed] = flow.maxFlow(source, sink);
  stats.minCutSeconds += std::chrono::duration<double>(Clock::now() - begin).count();
  if (!completed) {
    return {};
  }
  OracleResult result;
  result.completed = true;
  result.excessScaled = positiveWeight - value;
  if (result.excessScaled <= 0) {
    result.excessScaled = 0;
    return result;
  }
  auto [side, reachableCompleted] = flow.reachable(source);
  if (!reachableCompleted) {
    return {};
  }
  std::vector<unsigned char> selected(g.n, 0);
  for (int u = 0; u < g.n; ++u) {
    selected[u] = side[vertexBase + u];
    result.vertexCount += selected[u] != 0;
  }
  for (std::size_t id = 0; id < g.edges.size(); ++id) {
    if (!active[id]) {
      continue;
    }
    const auto [u, v] = g.edges[id];
    if (selected[u] && selected[v]) {
      result.internalEdges.push_back(static_cast<int>(id));
    }
  }
  return result;
}

enum class SearchOutcome { success, fail, timeout };

void accumulateStats(SearchStats &target, const SearchStats &source) {
  target.nodes += source.nodes;
  target.minCuts += source.minCuts;
  target.lowerBoundPrunes += source.lowerBoundPrunes;
  target.generatedBranches += source.generatedBranches;
  target.budgetRounds += source.budgetRounds;
  target.maxDepth = std::max(target.maxDepth, source.maxDepth);
  target.minCutSeconds += source.minCutSeconds;
  target.incumbentSeconds += source.incumbentSeconds;
}

SearchOutcome decisionSearch(const SimpleGraph &g, std::vector<unsigned char> &active,
                             const Rational &tau, const int budget, const int depth,
                             const Deadline &deadline, SearchStats &stats,
                             std::vector<int> &solution) {
  if (deadline.expired()) {
    return SearchOutcome::timeout;
  }
  ++stats.nodes;
  stats.maxDepth = std::max(stats.maxDepth, depth);
  const OracleResult oracle = maximumExcess(g, active, tau, deadline, stats);
  if (!oracle.completed) {
    return SearchOutcome::timeout;
  }
  if (oracle.excessScaled == 0) {
    return SearchOutcome::success;
  }
  const int lowerBound = scaledCeiling(oracle.excessScaled, tau.den);
  if (lowerBound > budget) {
    ++stats.lowerBoundPrunes;
    return SearchOutcome::fail;
  }
  const std::int64_t deficit64 = static_cast<std::int64_t>(oracle.internalEdges.size()) -
                                 densityFloor(tau, oracle.vertexCount);
  if (deficit64 <= 0 || deficit64 > std::numeric_limits<int>::max()) {
    throw std::logic_error("invalid maximum-excess deficit");
  }
  const int deficit = static_cast<int>(deficit64);
  if (deficit != lowerBound || deficit > budget) {
    throw std::logic_error("inconsistent maximum-excess certificate");
  }
  const int count = static_cast<int>(oracle.internalEdges.size());
  const auto explore = [&](const std::vector<int> &chosen) {
    for (const int id : chosen) {
      active[id] = 0;
    }
    ++stats.generatedBranches;
    const SearchOutcome outcome = decisionSearch(g, active, tau, budget - deficit, depth + 1,
                                                 deadline, stats, solution);
    for (const int id : chosen) {
      active[id] = 1;
    }
    if (outcome == SearchOutcome::success) {
      solution.insert(solution.end(), chosen.begin(), chosen.end());
    }
    return outcome;
  };

  std::vector<int> selectedDegree(g.n, 0);
  for (const int id : oracle.internalEdges) {
    const auto [u, v] = g.edges[id];
    ++selectedDegree[u];
    ++selectedDegree[v];
  }
  std::vector<int> heuristic = oracle.internalEdges;
  std::stable_sort(heuristic.begin(), heuristic.end(), [&](const int left, const int right) {
    const auto [lu, lv] = g.edges[left];
    const auto [ru, rv] = g.edges[right];
    const int leftScore = selectedDegree[lu] + selectedDegree[lv];
    const int rightScore = selectedDegree[ru] + selectedDegree[rv];
    return leftScore != rightScore ? leftScore > rightScore : left < right;
  });
  heuristic.resize(deficit);
  std::sort(heuristic.begin(), heuristic.end());
  const SearchOutcome heuristicOutcome = explore(heuristic);
  if (heuristicOutcome != SearchOutcome::fail) {
    return heuristicOutcome;
  }

  std::vector<int> positions(deficit);
  std::iota(positions.begin(), positions.end(), 0);
  while (true) {
    if (deadline.expired()) {
      return SearchOutcome::timeout;
    }
    std::vector<int> chosen;
    chosen.reserve(deficit);
    for (const int position : positions) {
      chosen.push_back(oracle.internalEdges[position]);
    }
    if (chosen != heuristic) {
      const SearchOutcome outcome = explore(chosen);
      if (outcome != SearchOutcome::fail) {
        return outcome;
      }
    }
    int pivot = deficit - 1;
    while (pivot >= 0 && positions[pivot] == count - deficit + pivot) {
      --pivot;
    }
    if (pivot < 0) {
      break;
    }
    ++positions[pivot];
    for (int i = pivot + 1; i < deficit; ++i) {
      positions[i] = positions[i - 1] + 1;
    }
  }
  return SearchOutcome::fail;
}

class RootCombinationGenerator {
 public:
  RootCombinationGenerator(const std::vector<int> &edges, const int choose,
                           std::vector<int> heuristic)
      : edges_(edges), choose_(choose), heuristic_(std::move(heuristic)), positions_(choose) {
    std::iota(positions_.begin(), positions_.end(), 0);
  }

  bool next(std::vector<int> &chosen) {
    std::lock_guard<std::mutex> guard(mutex_);
    if (!heuristicReturned_) {
      chosen = heuristic_;
      heuristicReturned_ = true;
      return true;
    }
    while (!done_) {
      chosen.clear();
      chosen.reserve(choose_);
      for (const int position : positions_) {
        chosen.push_back(edges_[position]);
      }
      advance();
      if (chosen != heuristic_) {
        return true;
      }
    }
    return false;
  }

 private:
  void advance() {
    int pivot = choose_ - 1;
    const int count = static_cast<int>(edges_.size());
    while (pivot >= 0 && positions_[pivot] == count - choose_ + pivot) {
      --pivot;
    }
    if (pivot < 0) {
      done_ = true;
      return;
    }
    ++positions_[pivot];
    for (int i = pivot + 1; i < choose_; ++i) {
      positions_[i] = positions_[i - 1] + 1;
    }
  }

  const std::vector<int> &edges_;
  int choose_;
  std::vector<int> heuristic_;
  std::vector<int> positions_;
  bool heuristicReturned_ = false;
  bool done_ = false;
  std::mutex mutex_;
};

SearchOutcome parallelRootSearch(const SimpleGraph &g, const Rational &tau, const int budget,
                                 const int threadCount, const Deadline &deadline,
                                 SearchStats &stats, std::vector<int> &solution) {
  if (threadCount <= 1) {
    std::vector<unsigned char> active(g.edges.size(), 1);
    return decisionSearch(g, active, tau, budget, 0, deadline, stats, solution);
  }
  if (deadline.expired()) {
    return SearchOutcome::timeout;
  }
  ++stats.nodes;
  std::vector<unsigned char> rootActive(g.edges.size(), 1);
  const OracleResult oracle = maximumExcess(g, rootActive, tau, deadline, stats);
  if (!oracle.completed) {
    return SearchOutcome::timeout;
  }
  if (oracle.excessScaled == 0) {
    return SearchOutcome::success;
  }
  const int lowerBound = scaledCeiling(oracle.excessScaled, tau.den);
  if (lowerBound > budget) {
    ++stats.lowerBoundPrunes;
    return SearchOutcome::fail;
  }
  const std::int64_t deficit64 = static_cast<std::int64_t>(oracle.internalEdges.size()) -
                                 densityFloor(tau, oracle.vertexCount);
  if (deficit64 <= 0 || deficit64 > std::numeric_limits<int>::max()) {
    throw std::logic_error("invalid root maximum-excess deficit");
  }
  const int deficit = static_cast<int>(deficit64);
  if (deficit != lowerBound || deficit > budget) {
    throw std::logic_error("inconsistent root maximum-excess certificate");
  }
  std::vector<int> selectedDegree(g.n, 0);
  for (const int id : oracle.internalEdges) {
    const auto [u, v] = g.edges[id];
    ++selectedDegree[u];
    ++selectedDegree[v];
  }
  std::vector<int> heuristic = oracle.internalEdges;
  std::stable_sort(heuristic.begin(), heuristic.end(), [&](const int left, const int right) {
    const auto [lu, lv] = g.edges[left];
    const auto [ru, rv] = g.edges[right];
    const int leftScore = selectedDegree[lu] + selectedDegree[lv];
    const int rightScore = selectedDegree[ru] + selectedDegree[rv];
    return leftScore != rightScore ? leftScore > rightScore : left < right;
  });
  heuristic.resize(deficit);
  std::sort(heuristic.begin(), heuristic.end());
  RootCombinationGenerator generator(oracle.internalEdges, deficit, std::move(heuristic));

  std::atomic<bool> stop{false};
  std::atomic<bool> timedOut{false};
  std::atomic<bool> found{false};
  std::mutex resultMutex;
  std::exception_ptr workerError;
  std::vector<std::thread> workers;
  workers.reserve(threadCount);
  for (int worker = 0; worker < threadCount; ++worker) {
    workers.emplace_back([&]() {
      SearchStats localStats;
      std::vector<unsigned char> active(g.edges.size(), 1);
      const Deadline workerDeadline = deadline.withCancellation(stop);
      try {
        std::vector<int> chosen;
        while (!stop.load(std::memory_order_relaxed) && generator.next(chosen)) {
          for (const int id : chosen) {
            active[id] = 0;
          }
          ++localStats.generatedBranches;
          std::vector<int> localSolution;
          const SearchOutcome outcome = decisionSearch(g, active, tau, budget - deficit, 1,
                                                       workerDeadline, localStats, localSolution);
          for (const int id : chosen) {
            active[id] = 1;
          }
          if (outcome == SearchOutcome::success) {
            localSolution.insert(localSolution.end(), chosen.begin(), chosen.end());
            {
              std::lock_guard<std::mutex> guard(resultMutex);
              if (!found.load()) {
                solution = std::move(localSolution);
                found.store(true);
              }
            }
            stop.store(true);
            break;
          }
          if (outcome == SearchOutcome::timeout) {
            timedOut.store(true);
            stop.store(true);
            break;
          }
        }
      } catch (...) {
        {
          std::lock_guard<std::mutex> guard(resultMutex);
          if (!workerError) {
            workerError = std::current_exception();
          }
        }
        stop.store(true);
      }
      std::lock_guard<std::mutex> guard(resultMutex);
      accumulateStats(stats, localStats);
    });
  }
  for (auto &worker : workers) {
    worker.join();
  }
  if (workerError) {
    std::rethrow_exception(workerError);
  }
  if (found.load()) {
    return SearchOutcome::success;
  }
  if (timedOut.load() || deadline.expired()) {
    return SearchOutcome::timeout;
  }
  return SearchOutcome::fail;
}

struct SearchResult {
  std::string status = "error";
  int lowerBound = 0;
  int upperBound = 0;
  int solutionSize = -1;
  bool verified = false;
  bool rootOracleCompleted = false;
  std::int64_t rootExcessScaled = -1;
  int rootVertexCount = -1;
  int rootEdgeCount = -1;
  int rootDeficit = -1;
  std::vector<int> deletedEdges;
  SearchStats stats;
};

OracleResult verifyLiftedSolution(const SimpleGraph &original, const SimpleGraph &reduced,
                                  const std::vector<int> &deletedEdges, const Rational &tau,
                                  const Deadline &deadline, SearchStats &stats) {
  std::unordered_map<std::uint64_t, int> originalEdge;
  originalEdge.reserve(original.edges.size() * 2 + 1);
  for (std::size_t id = 0; id < original.edgeKey.size(); ++id) {
    if (!originalEdge.emplace(original.edgeKey[id], static_cast<int>(id)).second) {
      throw std::logic_error("input is not a simple graph");
    }
  }
  std::vector<unsigned char> active(original.edges.size(), 1);
  for (const int id : deletedEdges) {
    if (id < 0 || id >= static_cast<int>(reduced.edgeKey.size())) {
      throw std::logic_error("solution contains an invalid reduced edge id");
    }
    const auto iterator = originalEdge.find(reduced.edgeKey[id]);
    if (iterator == originalEdge.end()) {
      throw std::logic_error("cannot lift a reduced edge to the original graph");
    }
    active[iterator->second] = 0;
  }
  return maximumExcess(original, active, tau, deadline, stats);
}

SearchResult optimize(const SimpleGraph &g, const SimpleGraph &original, const Rational &tau,
                      const Deadline &deadline, const int threads) {
  SearchResult result;
  result.upperBound = static_cast<int>(g.edges.size());
  if (original.edges.empty()) {
    result.status = "optimal";
    result.upperBound = 0;
    result.solutionSize = 0;
    result.verified = true;
    return result;
  }
  std::vector<unsigned char> active(g.edges.size(), 1);
  const OracleResult root = maximumExcess(g, active, tau, deadline, result.stats);
  if (!root.completed) {
    result.status = "timeout";
    return result;
  }
  result.rootOracleCompleted = true;
  result.rootExcessScaled = root.excessScaled;
  result.rootVertexCount = root.vertexCount;
  result.rootEdgeCount = static_cast<int>(root.internalEdges.size());
  if (root.excessScaled == 0) {
    result.upperBound = 0;
    result.solutionSize = 0;
    const OracleResult check =
        verifyLiftedSolution(original, g, result.deletedEdges, tau, deadline, result.stats);
    if (!check.completed) {
      result.status = "timeout";
      return result;
    }
    if (check.excessScaled != 0) {
      throw std::logic_error("preprocessing did not preserve feasibility on the original graph");
    }
    result.status = "optimal";
    result.verified = true;
    return result;
  }
  const std::int64_t rootDeficit64 =
      static_cast<std::int64_t>(result.rootEdgeCount) - densityFloor(tau, result.rootVertexCount);
  if (rootDeficit64 <= 0 || rootDeficit64 > std::numeric_limits<int>::max()) {
    throw std::logic_error("invalid root deficit");
  }
  result.rootDeficit = static_cast<int>(rootDeficit64);
  result.lowerBound = scaledCeiling(root.excessScaled, tau.den);
  const auto incumbentStart = Clock::now();
  const std::vector<int> incumbent = feasibleIncumbent(g, tau, deadline);
  result.stats.incumbentSeconds =
      std::chrono::duration<double>(Clock::now() - incumbentStart).count();
  result.upperBound = static_cast<int>(incumbent.size());
  result.deletedEdges = incumbent;
  const OracleResult incumbentCheck =
      verifyLiftedSolution(original, g, incumbent, tau, deadline, result.stats);
  if (!incumbentCheck.completed) {
    result.status = "timeout";
    return result;
  }
  if (incumbentCheck.excessScaled != 0) {
    throw std::logic_error("constructed incumbent is infeasible");
  }
  if (result.lowerBound == result.upperBound) {
    result.status = "optimal";
    result.solutionSize = result.upperBound;
    result.verified = true;
    return result;
  }
  for (int budget = result.lowerBound; budget < result.upperBound; ++budget) {
    if (deadline.expired()) {
      result.status = "timeout";
      return result;
    }
    ++result.stats.budgetRounds;
    std::vector<int> solution;
    const SearchOutcome outcome =
        parallelRootSearch(g, tau, budget, threads, deadline, result.stats, solution);
    if (outcome == SearchOutcome::timeout) {
      result.status = "timeout";
      return result;
    }
    if (outcome == SearchOutcome::fail) {
      result.lowerBound = budget + 1;
      continue;
    }
    result.lowerBound = budget;
    result.upperBound = budget;
    result.solutionSize = static_cast<int>(solution.size());
    result.deletedEdges = solution;
    const OracleResult check =
        verifyLiftedSolution(original, g, solution, tau, deadline, result.stats);
    if (!check.completed) {
      result.status = "timeout";
      return result;
    }
    if (check.excessScaled != 0 || result.solutionSize != budget) {
      throw std::logic_error("search solution failed independent verification on the original graph");
    }
    result.status = "optimal";
    result.verified = true;
    return result;
  }
  result.status = "optimal";
  result.lowerBound = result.upperBound;
  result.solutionSize = result.upperBound;
  result.deletedEdges = incumbent;
  result.verified = true;
  return result;
}

double secondsSince(const Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}

long peakRssKilobytes() {
  rusage usage{};
  return getrusage(RUSAGE_SELF, &usage) == 0 ? usage.ru_maxrss : -1;
}

struct Options {
  std::string input;
  std::string tauText;
  std::string output;
  std::string coreOutput;
  std::string preMode = "formal";
  double timeLimit = 600.0;
  bool comparePre = false;
  bool selfTest = false;
  int threads = 4;
};

Options parseOptions(const int argc, char **argv) {
  Options options;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    const auto value = [&]() -> std::string {
      if (i + 1 >= argc) {
        throw std::invalid_argument("missing value after " + arg);
      }
      return argv[++i];
    };
    if (arg == "-i" || arg == "--input") {
      options.input = value();
    } else if (arg == "-t" || arg == "--tau") {
      options.tauText = value();
    } else if (arg == "-T" || arg == "--time") {
      options.timeLimit = std::stod(value());
    } else if (arg == "-o" || arg == "--output") {
      options.output = value();
    } else if (arg == "--pre") {
      options.preMode = value();
    } else if (arg == "--emit-core") {
      options.coreOutput = value();
    } else if (arg == "--compare-pre") {
      options.comparePre = true;
    } else if (arg == "--self-test") {
      options.selfTest = true;
    } else if (arg == "--threads") {
      options.threads = std::stoi(value());
    } else {
      throw std::invalid_argument("unknown argument: " + arg);
    }
  }
  if (!options.selfTest && (options.input.empty() || options.tauText.empty())) {
    throw std::invalid_argument("--input and --tau are required");
  }
  if (options.preMode != "legacy" && options.preMode != "formal" && options.preMode != "none") {
    throw std::invalid_argument("--pre must be legacy, formal, or none");
  }
  if (options.threads <= 0) {
    throw std::invalid_argument("--threads must be positive");
  }
  return options;
}

SimpleGraph graphFromMask(const int n, const std::uint64_t mask) {
  SimpleGraph graph;
  graph.n = n;
  graph.incident.assign(n, {});
  graph.originalVertex.resize(n);
  std::iota(graph.originalVertex.begin(), graph.originalVertex.end(), 0);
  int position = 0;
  for (int u = 0; u < n; ++u) {
    for (int v = u + 1; v < n; ++v, ++position) {
      if ((mask >> position) & 1ULL) {
        const int id = static_cast<int>(graph.edges.size());
        graph.edges.emplace_back(u, v);
        graph.edgeKey.push_back(originalEdgeKey(u, v));
        graph.incident[u].push_back(id);
        graph.incident[v].push_back(id);
      }
    }
  }
  return graph;
}

bool feasibleByEnumeration(const SimpleGraph &graph, const std::vector<unsigned char> &active,
                           const Rational &tau) {
  for (std::uint64_t set = 1; set < (1ULL << graph.n); ++set) {
    int vertices = 0;
    for (int u = 0; u < graph.n; ++u) {
      vertices += (set >> u) & 1ULL;
    }
    int edges = 0;
    for (std::size_t id = 0; id < graph.edges.size(); ++id) {
      if (!active[id]) {
        continue;
      }
      const auto [u, v] = graph.edges[id];
      edges += ((set >> u) & 1ULL) && ((set >> v) & 1ULL);
    }
    if (static_cast<__int128>(tau.den) * edges >
        static_cast<__int128>(tau.num) * vertices) {
      return false;
    }
  }
  return true;
}

int bruteForceOptimum(const SimpleGraph &graph, const Rational &tau) {
  const std::uint64_t states = 1ULL << graph.edges.size();
  for (int deleted = 0; deleted <= static_cast<int>(graph.edges.size()); ++deleted) {
    for (std::uint64_t mask = 0; mask < states; ++mask) {
      if (__builtin_popcountll(mask) != deleted) {
        continue;
      }
      std::vector<unsigned char> active(graph.edges.size(), 1);
      for (std::size_t id = 0; id < graph.edges.size(); ++id) {
        if ((mask >> id) & 1ULL) {
          active[id] = 0;
        }
      }
      if (feasibleByEnumeration(graph, active, tau)) {
        return deleted;
      }
    }
  }
  throw std::logic_error("brute-force optimum not found");
}

int runSelfTest() {
  const std::vector<Rational> thresholds = {
      {0, 1}, {1, 3}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {1, 1}, {5, 4}};
  std::uint64_t tested = 0;
  for (int n = 1; n <= 5; ++n) {
    const int possibleEdges = n * (n - 1) / 2;
    for (std::uint64_t mask = 0; mask < (1ULL << possibleEdges); ++mask) {
      const SimpleGraph graph = graphFromMask(n, mask);
      for (const Rational tau : thresholds) {
        const int expected = bruteForceOptimum(graph, tau);
        const SimpleGraph reduced = formalPreprocess(graph, tau);
        const Deadline deadline(Clock::now(), 60.0);
        const SearchResult actual = optimize(reduced, graph, tau, deadline, 1);
        if (actual.status != "optimal" || !actual.verified || actual.solutionSize != expected) {
          std::cerr << "self-test mismatch n=" << n << " mask=" << mask << " tau=" << tau.num
                    << '/' << tau.den << " expected=" << expected << " status=" << actual.status
                    << " actual=" << actual.solutionSize << " verified=" << actual.verified << '\n';
          return 2;
        }
        const SimpleGraph legacy = legacyPreprocessGraph(toLegacyGraph(graph), tau).graph;
        const Deadline legacyDeadline(Clock::now(), 60.0);
        const SearchResult legacyActual = optimize(legacy, graph, tau, legacyDeadline, 1);
        if (legacyActual.status != "optimal" || !legacyActual.verified ||
            legacyActual.solutionSize != expected) {
          std::cerr << "legacy PRE mismatch n=" << n << " mask=" << mask << " tau="
                    << tau.num << '/' << tau.den << " expected=" << expected
                    << " status=" << legacyActual.status << " actual=" << legacyActual.solutionSize
                    << " verified=" << legacyActual.verified << '\n';
          return 2;
        }
        if (n <= 4) {
          const Deadline parallelDeadline(Clock::now(), 60.0);
          const SearchResult parallelActual = optimize(reduced, graph, tau, parallelDeadline, 4);
          if (parallelActual.status != "optimal" || !parallelActual.verified ||
              parallelActual.solutionSize != expected) {
            std::cerr << "parallel search mismatch n=" << n << " mask=" << mask << " tau="
                      << tau.num << '/' << tau.den << " expected=" << expected
                      << " status=" << parallelActual.status
                      << " actual=" << parallelActual.solutionSize
                      << " verified=" << parallelActual.verified << '\n';
            return 2;
          }
        }
        ++tested;
      }
    }
  }
  std::cout << "self-test passed " << tested << " graph-threshold combinations\n";
  return 0;
}

void writeText(const std::string &path, const std::string &text) {
  if (path.empty()) {
    std::cout << text;
    return;
  }
  std::ofstream output(path);
  if (!output) {
    throw std::runtime_error("cannot open output file: " + path);
  }
  output << text;
}

void writeDimacs(const SimpleGraph &graph, const std::string &path) {
  std::ofstream output(path);
  if (!output) {
    throw std::runtime_error("cannot open core output file: " + path);
  }
  output << "p edge " << graph.n << ' ' << graph.edges.size() << '\n';
  for (const auto &[u, v] : graph.edges) {
    output << "e " << u + 1 << ' ' << v + 1 << '\n';
  }
}

}  // namespace

int main(int argc, char **argv) {
  try {
    const auto totalStart = Clock::now();
    const Options options = parseOptions(argc, argv);
    if (options.selfTest) {
      return runSelfTest();
    }
    const Rational tau = parseRational(options.tauText);

    Graph originalLegacy;
    originalLegacy.initFromDimacs2(options.input);
    const SimpleGraph original = fromLegacyGraph(originalLegacy);
    validateExactCapacityDomain(original, tau);
    const int n0 = original.n;
    const int m0 = static_cast<int>(original.edges.size());

    const auto preStart = Clock::now();
    LegacyPreResult legacy;
    SimpleGraph formal;
    if (options.comparePre || options.preMode == "legacy") {
      legacy = legacyPreprocessGraph(std::move(originalLegacy), tau);
    }
    if (options.comparePre || options.preMode == "formal") {
      formal = formalPreprocess(original, tau);
    }
    const double preSeconds = secondsSince(preStart);

    if (options.comparePre) {
      std::ostringstream line;
      line << "input,tau,n0,m0,legacy_n,legacy_m,formal_n,formal_m,legacy_hash,formal_hash,equal,seconds\n";
      line << options.input << ',' << options.tauText << ',' << n0 << ',' << m0 << ','
           << legacy.graph.n << ',' << legacy.graph.edges.size() << ',' << formal.n << ','
           << formal.edges.size() << ',' << graphHash(legacy.graph) << ',' << graphHash(formal)
           << ',' << (legacy.graph.n == formal.n && legacy.graph.edges == formal.edges) << ','
           << std::fixed << std::setprecision(6) << secondsSince(totalStart) << '\n';
      writeText(options.output, line.str());
      return 0;
    }

    const SimpleGraph *reducedPointer = &original;
    if (options.preMode == "legacy") {
      reducedPointer = &legacy.graph;
    } else if (options.preMode == "formal") {
      reducedPointer = &formal;
    }
    const SimpleGraph &reduced = *reducedPointer;
    if (!options.coreOutput.empty()) {
      writeDimacs(reduced, options.coreOutput);
      std::ostringstream metadata;
      metadata << "input,tau,pre_mode,n0,m0,nprime,mprime,pre_seconds,graph_hash,core_path\n";
      metadata << options.input << ',' << options.tauText << ',' << options.preMode << ',' << n0
               << ',' << m0 << ',' << reduced.n << ',' << reduced.edges.size() << ',' << std::fixed
               << std::setprecision(6) << preSeconds << ',' << graphHash(reduced) << ','
               << options.coreOutput << '\n';
      writeText(options.output, metadata.str());
      return 0;
    }
    const auto backendStart = Clock::now();
    const Deadline deadline(backendStart, options.timeLimit);
    const SearchResult result = optimize(reduced, original, tau, deadline, options.threads);
    const double backendSeconds = secondsSince(backendStart);
    const double totalSeconds = secondsSince(totalStart);
    const double gap = result.upperBound == 0
                           ? 0.0
                           : static_cast<double>(result.upperBound - result.lowerBound) /
                                 static_cast<double>(std::abs(result.upperBound));

    std::ostringstream line;
    line << "input,tau,pre_mode,threads,n0,m0,n_degree,m_degree,n_pair,m_pair,nprime,mprime,"
            "pre_seconds,backend_seconds,total_seconds,peak_rss_kb,status,lb,ub,gap,solution_size,verified,root_oracle_completed,"
            "nodes,mincuts,mincut_seconds,incumbent_seconds,budget_rounds,max_depth,lb_prunes,branches,"
            "root_excess_num,root_excess_den,root_s_vertices,root_s_edges,root_q,graph_hash\n";
    line << options.input << ',' << options.tauText << ',' << options.preMode << ','
         << options.threads << ',' << n0 << ','
         << m0 << ',' << legacy.nDegree << ',' << legacy.mDegree << ',' << legacy.nPair << ','
         << legacy.mPair << ',' << reduced.n << ',' << reduced.edges.size() << ',' << std::fixed
         << std::setprecision(6) << preSeconds << ',' << backendSeconds << ',' << totalSeconds << ','
         << peakRssKilobytes() << ','
         << result.status << ',' << result.lowerBound << ',' << result.upperBound << ',' << gap << ','
         << result.solutionSize << ',' << result.verified << ',' << result.rootOracleCompleted << ','
         << result.stats.nodes << ','
         << result.stats.minCuts << ',' << result.stats.minCutSeconds << ','
         << result.stats.incumbentSeconds << ',' << result.stats.budgetRounds << ','
         << result.stats.maxDepth << ','
         << result.stats.lowerBoundPrunes << ',' << result.stats.generatedBranches << ','
         << result.rootExcessScaled << ',' << tau.den << ',' << result.rootVertexCount << ','
         << result.rootEdgeCount << ',' << result.rootDeficit << ',' << graphHash(reduced) << '\n';
    writeText(options.output, line.str());
    return result.status == "error" || (result.status == "optimal" && !result.verified) ? 2 : 0;
  } catch (const std::exception &error) {
    std::cerr << "error: " << error.what() << '\n';
    return 2;
  }
}

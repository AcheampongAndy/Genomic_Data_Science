#!/usr/bin/env python3
"""Reconstruct a string using an Eulerian walk. Independent practice example."""

from collections import Counter, defaultdict
from importlib import import_module


debruijn = import_module("04_debruijn_graph").debruijn


def eulerian_walk(edges):
    if not edges:
        return []
    incoming, outgoing = Counter(), Counter()
    adjacency = defaultdict(list)
    for a, b in edges:
        adjacency[a].append(b)
        outgoing[a] += 1
        incoming[b] += 1
    nodes = set(incoming) | set(outgoing)
    delta = {v: outgoing[v] - incoming[v] for v in nodes}
    starts = [v for v in nodes if delta[v] == 1]
    ends = [v for v in nodes if delta[v] == -1]
    if any(abs(d) > 1 for d in delta.values()) or len(starts) != len(ends) or len(starts) > 1:
        raise ValueError("Graph has no Eulerian trail")
    start = starts[0] if starts else min(outgoing)
    for v in adjacency:
        adjacency[v].sort(reverse=True)
    stack, route = [start], []
    while stack:
        v = stack[-1]
        if adjacency[v]:
            stack.append(adjacency[v].pop())
        else:
            route.append(stack.pop())
    route.reverse()
    if Counter(zip(route, route[1:])) != Counter(edges):
        raise ValueError("Graph is disconnected or has no Eulerian trail")
    return route


def spell(route):
    return route[0] + "".join(node[-1] for node in route[1:]) if route else ""


if __name__ == "__main__":
    seq, k = "TACGACGTT", 3
    words = [seq[i:i + k] for i in range(len(seq) - k + 1)]
    nodes, edges = debruijn(words)
    route = eulerian_walk(edges)
    result = spell(route)
    assert Counter(words) == Counter(result[i:i + k] for i in range(len(result) - k + 1))
    print("Walk:", " -> ".join(route))
    print("Reconstruction:", result)

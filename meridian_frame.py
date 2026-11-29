#!/usr/bin/env python3
"""
This script builds a frame ready for minflate.py where one branch consists of a single normal arc corresponding to the meridian of a knot. 
Such material triangulations prove very useful. 
"""

import argparse
import sys
from collections import deque

import regina

from meridian_arc import check_cusp, loop_arcs, test_arc, is_s3


###structure of a vertex linking normal arc###

def link_vertex(trg, l, j):
    #this helper function finds the correct vertex end of an edge l, end j in the context of the triangulation
    e = trg.edge(l)
    m = trg.edgeMapping(l)
    return (e.index(), 0 if m[0] == j else 1)


def build_arcs(tri):
    #returns the arcs in the format for minflate.py
    arcs = {}
    for trg in tri.triangles():
        for j in range(3):
            k1, k2 = [x for x in range(3) if x != j]
            # edge {j,k1} is opposite k2, edge {j,k2} is opposite k1
            arcs[(trg.index(), j)] = {k1: link_vertex(trg, k2, j),
                                      k2: link_vertex(trg, k1, j)}
    return arcs


def adjacency(arcs):
    #ensures arcs of frame build the oriented frame
    adj = {}
    for aid, ends in arcs.items():
        (k1, v1), (k2, v2) = ends.items()
        adj.setdefault(v1, []).append((v2, aid, k1, k2))
        adj.setdefault(v2, []).append((v1, aid, k2, k1))
    return adj


def half_edge(t, face, v, a):
    trg = t.triangle(face)
    tm = t.triangleMapping(face)
    j = [i for i in range(3) if tm[i] == v][0]
    k = [i for i in range(3) if tm[i] == a][0]
    return (trg.index(), j, k)


def rotation(tri, p):
    #checks that the orientation of the two branches are right handed
    e_idx, end = p
    edge = tri.edge(e_idx)
    emb = edge.embedding(0)
    t = emb.tetrahedron()
    vs = emb.vertices()
    v, a = (vs[0], vs[1]) if end == 0 else (vs[1], vs[0])
    x, y = [z for z in range(4) if z not in (v, a)]
    start = (t.index(), v, a, x)        # corner, entered through face opp. x
    # The walk turns from arc (va-vy) to arc (va-vx).  With the thumb pointing
    # into the cusp (towards v), that turn is anticlockwise iff the link
    # triangle (a, y, x) is anticlockwise, i.e. iff
    # orientation(t) * sign(v, a, y, x) == -1.
    ccw = t.orientation() * regina.Perm4(v, a, y, x).sign() == -1
    order = []
    cur = start
    while True:
        ti, v, a, x = cur
        t = tri.tetrahedron(ti)
        y = [z for z in range(4) if z not in (v, a, x)][0]
        order.append(half_edge(t, y, v, a))   # leave through face opp. y
        t2 = t.adjacentTetrahedron(y)
        g = t.adjacentGluing(y)
        cur = (t2.index(), g[v], g[a], g[y])
        if cur == start:
            return order if ccw else order[::-1]
        if len(order) > 4 * tri.size() * 6:
            raise RuntimeError("rotation walk did not close up")


def _sides(tri, arcs, merid, reverse=False):
    m_id = (merid["triangle"], merid["corner"])
    ends = arcs[m_id]
    p = next(iter(ends.values()))
    assert all(q == p for q in ends.values()), "meridian arc is not a loop"
    k_out, k_in = ends.keys()
    if reverse:
        k_out, k_in = k_in, k_out
    h_out = (m_id[0], m_id[1], k_out)
    h_in = (m_id[0], m_id[1], k_in)
    rot = rotation(tri, p)
    i = rot.index(h_out)
    r = rot[i:] + rot[:i]
    j = r.index(h_in)
    return m_id, p, set(r[1:j]), set(r[j + 1:])


def _ends_steps(arcs, p, side_L, side_R):
    def other_of(h):
        aid, j, k = h
        return [z for z in range(3) if z not in (j, k)][0]
    starts, targets = [], {}
    for h in side_L:
        aid, j, k = h
        o = other_of(h)
        q = arcs[(aid, j)][o]
        if q != p:
            starts.append((q, ((aid, j), k, o)))
    for h in side_R:
        aid, j, k = h
        o = other_of(h)
        q = arcs[(aid, j)][o]
        if q != p:
            targets.setdefault(q, []).append(((aid, j), o, k))
    return starts, targets


def _loop_candidates(arcs, m_id, p, side_L, side_R):
    out = []
    for aid, e in arcs.items():
        if aid == m_id or any(q != p for q in e.values()):
            continue
        ka, kb = e.keys()
        ha, hb = (aid[0], aid[1], ka), (aid[0], aid[1], kb)
        if ha in side_L and hb in side_R:
            out.append([(aid, ka, kb)])
        if hb in side_L and ha in side_R:
            out.append([(aid, kb, ka)])
    return out


def second_branches(tri, merid, max_len, reverse=False, limit=500):
    #always builds a frame with a single degree 4 branch point. Starts at the edge end of loop
    arcs = build_arcs(tri)
    adj = adjacency(arcs)
    m_id, p, side_L, side_R = _sides(tri, arcs, merid, reverse)
    paths = _loop_candidates(arcs, m_id, p, side_L, side_R) if max_len >= 1 else []
    starts, targets = _ends_steps(arcs, p, side_L, side_R)

    def dfs(q, path, seen):
        if len(paths) >= limit:
            return
        if len(path) + 1 <= max_len:
            for last in targets.get(q, []):
                paths.append(path + [last])
        if len(path) + 2 > max_len:
            return
        for nb, aid, kf, kt in adj[q]:
            if nb == p or nb in seen:
                continue
            seen.add(nb)
            dfs(nb, path + [(aid, kf, kt)], seen)
            seen.discard(nb)

    for q, first in starts:
        dfs(q, [first], {p, q})
    paths.sort(key=len)
    return p, paths[:limit]


def shortest_second_branch(tri, merid, reverse=False):
    #merid: dict from meridian_arc.loop_arcs.

    #Returns (p, path) where path is a list of (arc_id, k_from, k_to) from p
    #back to p, or (p, None) if no crossing loop exists.
    
    arcs = build_arcs(tri)
    adj = adjacency(arcs)
    m_id, p, side_L, side_R = _sides(tri, arcs, merid, reverse)

    loops = _loop_candidates(arcs, m_id, p, side_L, side_R)
    if loops:
        return p, loops[0]

    # BFS in link graph minus p, from left neighbours to right neighbours
    starts, targets = _ends_steps(arcs, p, side_L, side_R)
    first = {}
    for q, step in starts:
        first.setdefault(q, step)
    parent = {q: None for q in first}
    queue = deque(first)
    while queue:
        q = queue.popleft()
        if q in targets:
            found = q
            path = []
            while parent[q] is not None:
                prev, step = parent[q]
                path.append(step)
                q = prev
            path.reverse()
            return p, [first[q]] + path + [targets[found][0]]
        for nb, aid, kf, kt in adj[q]:
            if nb == p or nb in parent:
                continue
            parent[nb] = (q, (aid, kf, kt))
            queue.append(nb)
    return p, None



def name_arc(tri, aid, k_from, k_to, side):
    #returns the arcs in minflate.py's format [tet, face, vertex] 
    trg = tri.triangle(aid[0])
    j = aid[1]
    for i in range(trg.degree()):
        emb = trg.embedding(i)
        t = emb.tetrahedron()
        perm = emb.vertices()
        v, a, b, w = perm[j], perm[k_from], perm[k_to], emb.face()
        s = t.orientation() * regina.Perm4(v, a, b, w).sign()
        if s == side:
            return [t.index(), w, v]
    raise RuntimeError("no embedding matches the requested side")



def arc_record(tri, name):
    #turn a [tet,face,vertex] into a record
    i, face, v = name
    t = tri.tetrahedron(i)
    trg = t.triangle(face)
    tm = t.triangleMapping(face)
    j = [k for k in range(3) if tm[k] == v][0]
    for a in loop_arcs(tri):
        if a["triangle"] == trg.index() and a["corner"] == j:
            return a
    raise ValueError(f"{name} is not a loop arc of any vertex link")


def branch1_candidates(tri, vertex=0, meridian=None, test=None,
                       require_meridian=True):
    #loop used for meridian_frame
    if meridian is not None:
        return [arc_record(tri, meridian)]
    loops = loop_arcs(tri, vertex)
    if not require_meridian or (test is None and tri.countVertices() > 1):
        return loops                          # several vertices: no test
    return [a for a in loops if test_arc(tri, a, test or is_s3)[0]]


def meridian_frame(tri, side=-1, vertex=0, meridian=None, test=None,
                   require_meridian=True):
    #finds a merdian frame
    #returns None if no meridian loop exists in the triangulation
    #returns a dict with the branches and edge information re crossings
    tri.orient()
    check_cusp(tri, vertex)
    best = None
    for m in branch1_candidates(tri, vertex, meridian, test, require_meridian):
        p, path = shortest_second_branch(tri, m)
        if path is not None and (best is None or len(path) < len(best[2])):
            best = (m, p, path)
    if best is None:
        return None
    m, p, path = best
    b1_arcs, b2_arcs = frame_arclist(tri, m, path, side)
    return dict(edge=p[0], end=p[1], branch1=b1_arcs, branch2=b2_arcs,
                meridian=m)


def link_vertices_of(tri, vertex):
    out = []
    for e in tri.edges():
        for end in (0, 1):
            if e.vertex(end).index() == vertex:
                out.append((e.index(), end))
    return out


def cycles_through(arcs, adj, p, max_len, limit=5000):
    #finder for meridan candidates
    found = []

    def finish(steps):
        a0, kf0, _ = steps[0]
        an, _, ktn = steps[-1]
        verts = {arcs[a][kt] for a, _, kt in steps[:-1]}
        found.append(dict(steps=steps, verts=verts,
                          arcset={a for a, _, _ in steps},
                          out=(a0[0], a0[1], kf0), inn=(an[0], an[1], ktn)))

    def dfs(q, steps, seen):
        if len(found) >= limit or len(steps) >= max_len:
            return
        for nb, aid, kf, kt in adj[q]:
            if any(aid == a for a, _, _ in steps):
                continue
            if nb == p:
                finish(steps + [(aid, kf, kt)])
            elif nb not in seen:
                seen.add(nb)
                dfs(nb, steps + [(aid, kf, kt)], seen)
                seen.discard(nb)

    for nb, aid, kf, kt in adj.get(p, []):
        if nb == p:
            finish([(aid, kf, kt)])                 # a loop arc at p
        else:
            dfs(nb, [(aid, kf, kt)], {nb})
    return found


def frame_arclist(tri, merid, path, side, reverse=False):
    m_id = (merid["triangle"], merid["corner"])
    ka, kb = build_arcs(tri)[m_id].keys()
    if reverse:
        ka, kb = kb, ka
    branch1 = [name_arc(tri, m_id, ka, kb, side)]
    branch2 = [name_arc(tri, aid, kf, kt, side) for aid, kf, kt in path]
    return branch1, branch2


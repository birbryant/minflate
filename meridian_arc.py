#!/usr/bin/env python3

import argparse
import sys

import regina


def loop_arcs(tri, vertex=None):
    E = regina.Edge3.edgeNumber
    seen = set()
    arcs = []
    for t in tri.tetrahedra():
        for v in range(4):
            if vertex is not None and t.vertex(v).index() != vertex:
                continue
            others = [x for x in range(4) if x != v]
            for w in others:
                a, b = [x for x in others if x != w]
                ea, eb = E[v][a], E[v][b]
                if t.edge(ea).index() != t.edge(eb).index():
                    continue
                end_a = 0 if t.edgeMapping(ea)[0] == v else 1
                end_b = 0 if t.edgeMapping(eb)[0] == v else 1
                if end_a != end_b:
                    continue
                trg = t.triangle(w)
                tm = t.triangleMapping(w)
                corner = [j for j in range(3) if tm[j] == v][0]
                key = (trg.index(), corner)
                if key in seen:
                    continue
                seen.add(key)
                arcs.append(dict(tet=t.index(), v=v, a=a, b=b, w=w,
                                 edge=t.edge(ea).index(), end=end_a,
                                 triangle=trg.index(), corner=corner))
    return arcs


#fills along arc to check if S3=>meridian

def fill_along_arc(tri, arc, swap=False):
    T = regina.Triangulation3(tri)          # deep copy
    A = T.tetrahedron(arc["tet"])
    v, a, b, w = arc["v"], arc["a"], arc["b"], arc["w"]
    if swap:
        a, b = b, a

    B = A.adjacentTetrahedron(w)
    if B is None:
        return None
    g = A.adjacentGluing(w)                  # A's vertices -> B's vertices
    fb = g[w]
    A.unjoin(w)

    N = T.newTetrahedron()
    # Fold: face 0 {1,2,3} onto face 1 {0,2,3} by swapping 0 <-> 1.
    N.join(0, N, regina.Perm4(1, 0, 2, 3))
    # Free face 3 {0,1,2} -> A's face w:   0->a, 1->b, 2->v, 3->w.
    N.join(3, A, regina.Perm4(a, b, v, w))
    # Free face 2 {0,1,3} -> B's face fb:  0->g[a], 1->g[b], 3->g[v], 2->fb.
    N.join(2, B, regina.Perm4(g[a], g[b], fb, g[v]))
    return T


def is_s3(T):
    if T.isIdeal() or not T.isClosed():
        return False, #filled triangulation is not closed (a cusp survived)
    return (True, "S^3") if T.isSphere() else (False, "closed, not S^3")


def test_arc(tri, arc, test=is_s3):
    for swap in (False, True):
        T = fill_along_arc(tri, arc, swap)
        if T is None:
            return False, "face is on the boundary"
        if not T.isValid():
            continue
        if tri.isOrientable() and not T.isOrientable():
            continue
        r = test(T)
        return r if isinstance(r, tuple) else (bool(r), "custom test")
    return False, "no valid orientable filling"


##used in meridian frame to check if the frame can be built from the returned loop##


def check_cusp(tri, vertex=0):
    if not tri.isValid():
        sys.exit("Triangulation is invalid.")
    if vertex >= tri.countVertices():
        sys.exit(f"No vertex {vertex}; the triangulation has "
                 f"{tri.countVertices()} vertices.")
    v = tri.vertex(vertex)
    if not v.isIdeal() or v.linkType() != regina.Vertex3.TORUS:
        sys.exit(f"Vertex {vertex} is not an ideal vertex with torus link.")


def check_one_cusp(tri):
    if tri.countVertices() != 1:
        sys.exit("Expected one ideal vertex; use --vertex and a custom test.")
    check_cusp(tri, 0)

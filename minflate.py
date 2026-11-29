"""
minflate.py -- inflation of a one-cusped ideal triangulation along a
two-branch frame, rewritten for Regina 7.  Built step by step.

!!!!This inflates in place. Make a copy of your triangulation before inflating!!!!

Conventions
-----------
The triangulation is oriented (tri.orient()) before anything else.

Frame must be oriented around the branchpoint in a right hand rule with thumb towards cusp:

     ^B2
     |
     |   B1
---->x----->
     |
     |
     v

* A frame is [[arc, ...,arc], [arc, ..., arc]] (like from meridian_frame);
* An arc is [i, a, b]: the normal arc in face a (the face bcd opposite
  vertex a) of tetrahedron Delta_i, cutting off the corner at vertex b.
  The name is chosen by the right-hand rule (thumb to the ideal vertex,
  fingers curl from the direction of travel into Delta_i), so (c, d) is the
  ordering of the two remaining vertices with
      orientation(Delta_i) * sign(b, c, d, a) == -1.

Step 1 (band tetrahedra): for each arc [i, a, b] with Delta_i(bcd) glued to
  Delta_j(b'c'd'), unglue that face and add a new tetrahedron I with
      I(023) -> Delta_i(bcd)      (0->b, 2->c, 3->d)
      I(123) -> Delta_j(b'c'd')   (1->b', 2->c', 3->d')
Step 2 (chains): within each branch,
      I_k(013) -> I_{k+1}(012)    (0->0, 1->1, 3->2)
Step 3 (branch pyramid): two tetrahedra P1, P2, see add_pyramid().
Step 4 (crossings): one tetrahedron per crossing, see add_crossing().
Step 5 (branch-point crossing): at most one, see find_branch_crossing() and
  add_branch_crossing().  A branch-point crossing tetrahedron is a band
  tetrahedron added late, for an arc in a pyramid face; for two patterns the
  pyramid is first retriangulated (retriangulate_pyramid()).
find_crossings() handles the non-branch-point edges and still lists the
branch-point edge in `skipped` (so meridian_frame keeps preferring frames
without a branch-point crossing); inflate() handles it via
find_branch_crossing().
"""

import regina

def arc_cd(tri, arc):
    i, a, b = arc
    t = tri.tetrahedron(i)
    c, d = [x for x in range(4) if x not in (a, b)]
    if t.orientation() * regina.Perm4(b, c, d, a).sign() != -1:
        c, d = d, c
    return c, d


def link_vertex(t, corner, other):
    e = regina.Edge3.edgeNumber[corner][other]
    m = t.edgeMapping(e)
    return (t.edge(e).index(), 0 if m[0] == corner else 1)


def arc_ends(tri, arc):
    #determines orientation of arc
    i, a, b = arc
    t = tri.tetrahedron(i)
    c, d = arc_cd(tri, arc)
    return link_vertex(t, b, c), link_vertex(t, b, d)


def check_chains(tri, branches):
    #each band must be closed head to tail. This restricts to degree 4 branchpoints
    problems = []
    for n, br in enumerate(branches):
        ends = [arc_ends(tri, arc) for arc in br]
        for k in range(len(br)):
            if ends[k][1] != ends[(k + 1) % len(br)][0]:
                problems.append(f"branch {n}: arc {br[k]} ends at {ends[k][1]}"
                                f" but next arc starts at {ends[(k+1) % len(br)][0]}")
    starts = {arc_ends(tri, br[0])[0] for br in branches}
    if len(starts) != 1:
        problems.append(f"branches do not start at a common branch point: {starts}")
    return problems

def add_band(tri, arc):
    #helper function that returns a new band tetrahedron that was glued at arc
    i, a, b = arc
    Di = tri.tetrahedron(i)
    c, d = arc_cd(tri, arc)
    Dj = Di.adjacentSimplex(a)
    if Dj is None:
        raise ValueError(f"face {a} of tetrahedron {i} is a boundary face")
    g = Di.adjacentGluing(a)               # Delta_i vertices -> Delta_j vertices
    Di.unjoin(a)

    I = tri.newTetrahedron()
    # I(023) -> Delta_i(bcd): 0->b, 2->c, 3->d, and so 1->a (face 1 -> face a)
    I.join(1, Di, regina.Perm4(b, a, c, d))
    # I(123) -> Delta_j(b'c'd'): 1->b', 2->c', 3->d', and so 0->a'
    I.join(0, Dj, regina.Perm4(g[a], g[b], g[c], g[d]))
    return I


def add_bands(tri, branches):
    #actual builder of bands
    bands = []
    for br in branches:
        chain = [add_band(tri, arc) for arc in br]
        for k in range(len(chain) - 1):
            # I_k(013) -> I_{k+1}(012): 0->0, 1->1, 3->2 (and 2->3)
            chain[k].join(2, chain[k + 1], regina.Perm4(0, 1, 3, 2))
        bands.append(chain)
    return bands

def add_pyramid(tri, bands):
    """Glues in the pyramid at the branch crossing (JR)
    The gluings are not the same as those found in (JR) but are equiv.

        P1(013)        -> P2(023)       0->0, 1->2, 3->3
        first B1 (012) -> P1(123)       0->1, 1->2, 2->3
        last  B1 (013) -> P2(103)       0->1, 1->0, 3->3
        first B2 (012) -> P2(123)       0->1, 1->2, 2->3
        last  B2 (013) -> P1(023)       0->0, 1->2, 3->3
    Free faces afterwards: P1 face 3 and P2 face 3 (the boundary torus).
    A one-arc branch uses the same band for its first and last tetrahedron.
    """
    B1, B2 = bands
    P1 = tri.newTetrahedron()
    P2 = tri.newTetrahedron()
    P1.join(2, P2, regina.Perm4(0, 2, 1, 3))       # 013 -> 023
    B1[0].join(3, P1, regina.Perm4(1, 2, 3, 0))    # 012 -> 123
    B1[-1].join(2, P2, regina.Perm4(1, 0, 2, 3))   # 013 -> 103
    B2[0].join(3, P2, regina.Perm4(1, 2, 3, 0))    # 012 -> 123
    B2[-1].join(2, P1, regina.Perm4(0, 2, 1, 3))   # 013 -> 023
    return P1, P2


#############crossing detector###################

def arc_info(tri, arc):
    #expounds on the information stored in an arc
    i, a, b = arc
    t = tri.tetrahedron(i)
    c, d = arc_cd(tri, arc)
    trg = t.triangle(a)
    tm = t.triangleMapping(a)               # triangle vertex -> tet vertex
    inv = {tm[k]: k for k in range(3)}
    return dict(triangle=trg.index(), corner=inv[b], k_start=inv[c],
                k_end=inv[d], named=(i, a))


def face_stacks(tri, branches):
    #determines what edges have multiple frame arcs in the same face
    #the order in which they found remove the ambiguity of the inflation 
    #triangulation found in (JR)

    stacks, infos = {}, {}
    for n, br in enumerate(branches):
        for k, arc in enumerate(br):
            inf = arc_info(tri, arc)
            infos[(n, k)] = inf
            trg = tri.triangle(inf["triangle"])
            emb = trg.embedding(0)
            X = (emb.tetrahedron().index(), emb.face())
            st = stacks.setdefault(inf["triangle"], (X, []))[1]
            if inf["named"] == X:
                st.insert(0, (n, k))
            else:
                st.append((n, k))
    return stacks, infos


def sweep(tri, e_idx):
    #walk around edge end for crossing analysis
    emb = tri.edge(e_idx).embedding(0)
    t = emb.tetrahedron()
    p = emb.vertices()
    p0, p1, x, y = p[0], p[1], p[2], p[3]
    if t.orientation() * regina.Perm4(p0, p1, y, x).sign() != 1:
        x, y = y, x
    start = (t.index(), p0, p1, x, y)
    slices = []
    cur = start
    while True:
        ti, p0, p1, x, y = cur
        t = tri.tetrahedron(ti)
        exit_face = y                         # the face containing p0, p1, x
        tm = t.triangleMapping(exit_face)
        inv = {tm[k]: k for k in range(3)}
        slices.append(((ti, exit_face), t.triangle(exit_face).index(),
                       inv[p0], inv[p1]))
        t2 = t.adjacentTetrahedron(exit_face)
        g = t.adjacentGluing(exit_face)
        # entered through the face containing g[x]: that becomes the new y
        cur = (t2.index(), g[p0], g[p1], g[y], g[x])
        if cur == start:
            return slices
        if len(slices) > 6 * tri.size():
            raise RuntimeError(f"sweep around edge {e_idx} did not close up")


def edge_ends(tri, e_idx, stacks, infos):
    #finds the edge ends in prep for crossing analysis
    ends = []
    for cw_side, trg, jt, jh in sweep(tri, e_idx):
        if trg not in stacks:
            continue
        X, refs = stacks[trg]
        order = refs if cw_side == X else refs[::-1]
        for ref in order:
            inf = infos[ref]
            if inf["corner"] == jh:
                ud, other = "u", jt
            elif inf["corner"] == jt:
                ud, other = "d", jh
            else:
                continue
            if other == inf["k_end"]:
                ends.append((ref, ud, "in"))
            elif other == inf["k_start"]:
                ends.append((ref, ud, "out"))
    return ends


def branch_point(tri, branches):
    #the edge with the branchpoint can be determined by the frame. 
    #If frame is not ordered correctly this breaks
    return arc_ends(tri, branches[0][0])[0]


def find_crossings(tri, branches):
    #finds the crossings as dicts of edge and word around the edge

    #returns the edges with crossings and the edges with branch crossings
    #as separate outputs
    
    stacks, infos = face_stacks(tri, branches)
    bp_edge, bp_end = branch_point(tri, branches)
    bp_ud = "u" if bp_end == 1 else "d"
    crossings, skipped = [], []
    for e in tri.edges():
        ei = e.index()
        ends = edge_ends(tri, ei, stacks, infos)
        if ei == bp_edge:
            far = [x for x in ends if x[1] != bp_ud]
            if far:
                skipped.append(f"edge {ei}: branch-point edge with {len(far)} "
                               f"arc ends at its other end (separate analysis)")
            continue
        n_up = sum(1 for _, ud, _ in ends if ud == "u")
        if len(ends) in (0, 2):
            continue
        if len(ends) != 4 or n_up != 2:
            skipped.append(f"edge {ei}: unexpected arc ends {ends}")
            continue
        ups = [k for k, (_, ud, _) in enumerate(ends) if ud == "u"]
        if (ups[1] - ups[0]) % 4 in (1, 3):
            continue                                    # u u d d: no crossing
        def pick(ud, io):
            return [k for k, (_, a, b) in enumerate(ends) if a == ud and b == io][0]
        oi, oo, ui, uo = pick("u", "in"), pick("u", "out"), pick("d", "in"), pick("d", "out")
        cyc = [(k - oi) % 4 for k in (oi, ui, oo, uo)]
        hand = "right" if cyc == [0, 1, 2, 3] else "left"
        cr = dict(edge=ei, hand=hand,
                  over_in=ends[oi][0], over_out=ends[oo][0],
                  under_in=ends[ui][0], under_out=ends[uo][0])
        for a, b in (("over_in", "over_out"), ("under_in", "under_out")):
            (n1, k1), (n2, k2) = cr[a], cr[b]
            if n1 != n2 or k2 != k1 + 1:
                skipped.append(f"edge {ei}: {a}/{b} not consecutive in a "
                               f"branch: {cr[a]}, {cr[b]}")
        crossings.append(cr)
    return crossings, skipped


def add_crossing(tri, bands, cr):
    #adds crossing tetrahedra for edge crossings (not branch crossings JR)
    def band(ref):
        n, k = ref
        return bands[n][k]
    Di, Di1 = band(cr["over_in"]), band(cr["over_out"])
    Dj, Dj1 = band(cr["under_in"]), band(cr["under_out"])
    for A, B in ((Di, Di1), (Dj, Dj1)):
        if A.adjacentSimplex(2) is not B or A.adjacentFace(2) != 3:
            raise RuntimeError(f"edge {cr['edge']}: expected chain gluing "
                               f"{A.index()}(013)-{B.index()}(012) is missing")
    Di.unjoin(2)
    Dj.unjoin(2)

    C = tri.newTetrahedron()
    C.join(3, Di, regina.Perm4(0, 1, 3, 2))        # 012 -> Di(013)
    C.join(2, Di1, regina.Perm4(0, 1, 3, 2))       # 013 -> Di1(012)
    if cr["hand"] == "right":
        C.join(1, Dj1, regina.Perm4(2, 3, 1, 0))   # 023 -> Dj1(210)
        C.join(0, Dj, regina.Perm4(2, 3, 1, 0))    # 123 -> Dj(310)
    else:
        C.join(1, Dj, regina.Perm4(3, 2, 0, 1))    # 023 -> Dj(301)
        C.join(0, Dj1, regina.Perm4(3, 2, 0, 1))   # 123 -> Dj1(201)
    return C


# ------------------------------------------ branch-point crossings --
#
# On the branch-point edge, oriented so its head is the branch point, the
# counterclockwise list of arc ends has 4 u's (the branch ends) and, if a
# strand passes the far end, 2 d's: d_i (arriving) and d_{i+1} (leaving).
# The list is rotated so it starts at the u where branch 1 leaves the branch
# point.  Codes: u, i = d_i, o = d_{i+1}.  d's adjacent: no crossing.
# Every crossing: C(012) -> d_i(013), C(013) -> d_{i+1}(012), and C is the
# band tetrahedron of a late arc [tet, face, corner] in the inflation
# (direction by the same right-hand rule as frame arcs).
#   B1first = first band of branch 1, B1last = last (same if one arc),
#   B2first, B2last likewise; P1, P2 the pyramid; after retriangulation the
#   same tetrahedra serve as P'1, P'2.

BRANCH_PATTERNS = {
    # type I
    "uiuouu": ("typeI", ("B2first", 3, 2)),
    "uouiuu": ("typeI", ("P2", 0, 3)),
    "uuiuou": ("typeI", ("B1last", 2, 3)),
    "uuouiu": ("typeI", ("P2", 2, 3)),
    "uuuiuo": ("typeI", ("B2last", 2, 3)),
    "uuuoui": ("typeI", ("P1", 1, 3)),
    "uouuui": ("typeI", ("B1first", 3, 2)),
    "uiuuuo": ("typeI", ("P1", 0, 3)),
    # type II
    "uiuuou": ("typeII", ("P2", 1, 3)),
    "uouuiu": ("typeII", ("P1", 2, 3)),
    # retriangulate the pyramid, then a late arc in P'1(123)-P'2(103)
    "uuiuuo": ("retriangulate", ("P1", 0, 3)),
    "uuouui": ("retriangulate", ("P2", 2, 3)),
}


def find_branch_crossing(tri, branches):
    """Classify the branch-point edge (on the ORIGINAL triangulation).

    Returns None if no strand passes the far end of the branch-point edge,
    else dict(edge, pattern, kind, arc, d_i, d_i1, ends) with kind one of
    'none' (d's adjacent), 'typeI', 'typeII', 'retriangulate', or
    'unexpected' (then see 'note').  d_i, d_i1 are refs (branch, position).
    """
    stacks, infos = face_stacks(tri, branches)
    bp_edge, bp_end = branch_point(tri, branches)
    ends = edge_ends(tri, bp_edge, stacks, infos)
    if bp_end == 0:
        # branch point at Regina's tail: look from the other end instead --
        # swap up/down and reverse the counterclockwise order
        ends = [(ref, "d" if ud == "u" else "u", io) for ref, ud, io in ends][::-1]
    far = [x for x in ends if x[1] == "d"]
    if not far:
        return None
    out = dict(edge=bp_edge, ends=ends, pattern=None, arc=None,
               d_i=None, d_i1=None)
    ups = [x for x in ends if x[1] == "u"]
    if len(ends) != 6 or len(ups) != 4 or len(far) != 2:
        out.update(kind="unexpected", note=f"{len(ups)} u and {len(far)} d ends")
        return out
    start = [k for k, (ref, ud, io) in enumerate(ends)
             if ud == "u" and ref == (0, 0) and io == "out"]
    if len(start) != 1:
        out.update(kind="unexpected", note="branch 1's outgoing end not found once")
        return out
    rot = ends[start[0]:] + ends[:start[0]]
    code = "".join("u" if ud == "u" else ("i" if io == "in" else "o")
                   for ref, ud, io in rot)
    out["pattern"] = code
    di = [ref for ref, ud, io in rot if ud == "d" and io == "in"]
    do = [ref for ref, ud, io in rot if ud == "d" and io == "out"]
    if len(di) != 1 or len(do) != 1:
        out.update(kind="unexpected", note="d ends are not one in and one out")
        return out
    out["d_i"], out["d_i1"] = di[0], do[0]
    (n1, k1), (n2, k2) = di[0], do[0]
    if n1 != n2 or k2 != k1 + 1:
        out.update(kind="unexpected",
                   note=f"d_i {di[0]} and d_i+1 {do[0]} not consecutive in a branch")
        return out
    p = [k for k, ch in enumerate(code) if ch != "u"]
    if (p[1] - p[0]) % 6 in (1, 5):
        out["kind"] = "none"
        return out
    if code not in BRANCH_PATTERNS:
        out.update(kind="unexpected", note=f"pattern {code} not in table")
        return out
    out["kind"], out["arc"] = BRANCH_PATTERNS[code]
    return out


def retriangulate_pyramid(tri, bands, pyr):
    """Replace P1, P2 by P'1, P'2 (reusing the same two tetrahedra).

        P'1(023) -> B2last(013)     P'1(013) -> B1last(103)
        P'1(123) -> P'2(103)
        P'2(023) -> B1first(102)    P'2(123) -> B2first(012)
    Free faces afterwards: P'1(012), P'2(012).  P'1(02) is the same edge as
    P1(02) (both are B2last's edge 01), so the meridian edge is unchanged.
    """
    B1, B2 = bands
    P1, P2 = pyr
    for P in (P1, P2):
        for f in range(4):
            if P.adjacentSimplex(f) is not None:
                P.unjoin(f)
    P1.join(1, B2[-1], regina.Perm4(0, 2, 1, 3))   # 023 -> B2last(013)
    P1.join(2, B1[-1], regina.Perm4(1, 0, 2, 3))   # 013 -> B1last(103)
    P1.join(0, P2, regina.Perm4(2, 1, 0, 3))       # 123 -> P'2(103)
    P2.join(1, B1[0], regina.Perm4(1, 3, 0, 2))    # 023 -> B1first(102)
    P2.join(0, B2[0], regina.Perm4(3, 0, 1, 2))    # 123 -> B2first(012)
    return P1, P2


def _late_cd(tri, t, a, b):
    c, d = [x for x in range(4) if x not in (a, b)]
    o = t.orientation() * tri.tetrahedron(0).orientation()
    if o * regina.Perm4(b, c, d, a).sign() != -1:
        c, d = d, c
    return c, d


def add_branch_crossing(tri, bands, pyr, bcr):
    #last step is to add branch crossings (JR)
    if bcr["kind"] == "retriangulate":
        pyr = retriangulate_pyramid(tri, bands, pyr)
    B1, B2 = bands
    P1, P2 = pyr
    name, a, b = bcr["arc"]
    X = dict(B1first=B1[0], B1last=B1[-1], B2first=B2[0], B2last=B2[-1],
             P1=P1, P2=P2)[name]
    (n, k), (n1, k1) = bcr["d_i"], bcr["d_i1"]
    Di, Di1 = bands[n][k], bands[n1][k1]
    if Di.adjacentSimplex(2) is not Di1 or Di.adjacentFace(2) != 3:
        raise RuntimeError(f"expected chain gluing {Di.index()}(013)-"
                           f"{Di1.index()}(012) is missing")
    Y = X.adjacentSimplex(a)
    if Y is None:
        raise RuntimeError(f"late arc {bcr['arc']}: face {a} of "
                           f"{X.index()} is a boundary face")
    c, d = _late_cd(tri, X, a, b)
    Di.unjoin(2)
    g = X.adjacentGluing(a)
    X.unjoin(a)
    C = tri.newTetrahedron()
    C.join(1, X, regina.Perm4(b, a, c, d))                 # 023 -> X(bcd)
    C.join(0, Y, regina.Perm4(g[a], g[b], g[c], g[d]))     # 123 -> Y(b'c'd')
    C.join(3, Di, regina.Perm4(0, 1, 3, 2))                # 012 -> d_i(013)
    C.join(2, Di1, regina.Perm4(0, 1, 3, 2))               # 013 -> d_i+1(012)
    return C

################inflation method#####################

def inflate(tri, frame, force=False):
    ######THIS INFLATES IN PLACE#######
    #make a copy of your triangulation before inflating

    #returns the band tetrahedra, pyramid tetrahedra, and crossing tetrahedra as lists
    tri.orient()
    problems = check_chains(tri, frame)
    if problems:
        raise ValueError("frame does not close up:\n  " + "\n  ".join(problems))
    # the crossing analysis reads the ORIGINAL triangles, so do it first
    cross, skipped = find_crossings(tri, frame)
    bcr = find_branch_crossing(tri, frame)
    if bcr is not None and bcr["kind"] != "unexpected":
        bp_edge = bcr["edge"]
        skipped = [s for s in skipped if not s.startswith(f"edge {bp_edge}: branch-point")]
    if skipped and not force:
        raise NotImplementedError("not analysed:\n  " + "\n  ".join(skipped))
    bands = add_bands(tri, frame)
    pyr = add_pyramid(tri, bands)
    cts = [add_crossing(tri, bands, cr) for cr in cross]
    if bcr is not None and bcr["kind"] in ("typeI", "typeII", "retriangulate"):
        cts.append(add_branch_crossing(tri, bands, pyr, bcr))
    return bands, pyr, cts

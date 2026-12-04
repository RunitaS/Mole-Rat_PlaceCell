# -*- coding: utf-8 -*-
"""
Place-field shape from the bins of each field (the 'bin_coords' column of the
'PlaceFields' sheet written by PlaceCellChar_FieldDetect_Main_v3.py, e.g.
'0-2;0-3;1-2' = bins (x=0, y=2), (x=0, y=3), (x=1, y=2)).

Each 2-D field is measured with calipers on the centres of its bins. The width
of a field along an axis is the distance between the centres of its two
outermost bins along that axis plus one bin, so a straight row of n bins is
n bins long and 1 bin wide:

  - max width   : widest extent over all axes (the axis with the most bins);
                  the distance between the two farthest bin centres + 1 bin
  - min width   : narrowest extent over all axes (the axis with the fewest
                  bins); for a convex outline this is always measured across
                  one of its edges, so it is found on the convex hull of the
                  bin centres (a single row of bins: 1 bin)
  - axis angles : orientation of the max- and min-width axes (deg, 0-180,
                  counter-clockwise from the +x bin axis), and the acute angle
                  between them (0-90). The two axes need not be perpendicular,
                  e.g. a 3 x 3 square field: max width along the diagonal, min
                  width along a side, 45 deg apart.
  - width ratio : max width / min width (1 = round/square, > 1 = elongated)
  - mean width  : (max width + min width) / 2

Widths are given in bins and in cm (bins x bin side, bin side =
sqrt(area_cm2 / n_bins)).

Circular-track fields ('bin_coords' are 1-D angular bins, e.g. '25;26;27')
have no 2-D shape themselves; their shape columns are left blank (NaN) unless
2-D bins are passed to add_field_shape (`shape_coords`). The caller
(ArenaSessionType_StatsComparison_v21) gets those from a linearized 2-D map of
the ring: column = angular bin counted from a cut (linearization_cut: the
theta = 0 seam, moved one bin at a time until it does not pass through a
field), row = radial bin, so each field becomes one 2-D bin set in the same
'x-y' form as the other arenas.

field_width_lines gives the two widths as line segments for plotting: the max
width between the two farthest bin centres, the min width between the two
closest parallel lines enclosing the field (one through the narrowest
convex-hull edge, one through the hull vertex farthest from it), drawn through
that vertex; each is extended by half a bin at both ends so that it is exactly
as long as the width. The min-width line can end outside the field's bins
(where the parallel lines touch the field at points that do not face each
other), so the two parallel lines are returned too.

Elongation along the field's curved centre line (field_elongation,
ELONGATION_COLUMNS; 3 Dec 2026), from the field's bins only (no firing rates),
bins as squares (bin b spans b .. b + 1). A straight line cannot follow an
arc-shaped field (along the wall of the round arena, or a C-shaped field), so
the max length is measured along a curve that stays inside the field:
  - ends        : the two field points farthest apart along paths inside the
                  field (geodesic diameter), on a grid of ELONG_SUBDIV x
                  ELONG_SUBDIV sub-pixels per bin, 8-connected (bins touching
                  only at a corner stay connected, as in field detection)
  - centre line : the path between the two ends that keeps furthest from the
                  field's edges (each step costs length / distance-to-edge **
                  ELONG_CENTRE_POWER), smoothed along its length (Gaussian,
                  ELONG_SMOOTH_BINS bins; the ends stay fixed)
  - max length  : the length of the centre line (fld_cmax_len_*)
  - min length  : at 1/4, 1/2 and 3/4 of the centre line's length, the
                  cross-section perpendicular to it: only the continuous piece
                  of field that the cross-section passes through at the centre
                  line (it stops at the first gap); the mean of the three
                  (fld_cmin_len_*)
  - ratio       : max length / min length (fld_elongation_ratio)
Every line stays inside the field. For a straight field the centre line is a
straight line; the ratio is > 1 for round fields too (a disc: 1.10, a square
bin: 1.5, both measured along the diagonal / diameter; an n x 1 row of bins:
~n).
"""

from copy import copy

import numpy as np
import pandas as pd
import openpyxl
from scipy.spatial import ConvexHull

# Columns added to the 'PlaceFields' sheet, in order.
SHAPE_COLUMNS = [
    'fld_max_width_bins', 'fld_min_width_bins',
    'fld_max_width_cm',   'fld_min_width_cm',
    'fld_max_axis_deg',   'fld_min_axis_deg',   'fld_axis_angle_deg',
    'fld_width_ratio',
    'fld_mean_width_bins', 'fld_mean_width_cm',
]

# Elongation along the curved centre line (field_elongation), added to the
# 'PlaceFields' sheet after SHAPE_COLUMNS. Kept in a separate list so that
# scripts that read SHAPE_COLUMNS from an older _FldShp.xlsx still find all of
# theirs. fld_cline_straightness = straight distance between the centre line's
# ends / its length (1 = straight, lower = curved; information only).
ELONGATION_COLUMNS = [
    'fld_cmax_len_bins', 'fld_cmax_len_cm', 'fld_cline_straightness',
    'fld_cmin_q1_len_bins', 'fld_cmin_mid_len_bins', 'fld_cmin_q3_len_bins',
    'fld_cmin_len_bins', 'fld_cmin_len_cm',
    'fld_elongation_ratio',
]
ALL_SHAPE_COLUMNS = SHAPE_COLUMNS + ELONGATION_COLUMNS

# field_elongation settings (see the module docstring).
ELONG_SUBDIV        = 10          # sub-pixels per bin side for the centre line
ELONG_CENTRE_POWER  = 2.0         # step cost = length / distance-to-edge ** this
ELONG_SMOOTH_BINS   = 1.0         # Gaussian sigma (bins) along the centre line
ELONG_KNIGHT_MOVES  = True        # sub-pixel paths also take knight moves (less direction bias)
ELONG_FRACTIONS     = (0.25, 0.5, 0.75)   # cross-sections at these fractions of its length


def _parse_bins(bin_coords):
    """(n, 2) float array of 'x-y' bin indices, or None if `bin_coords` is
    blank or not 2-D (circular-track fields list single angular bins)."""
    if not isinstance(bin_coords, str) or '-' not in bin_coords:
        return None
    return np.array([[float(v) for v in tok.split('-')]
                     for tok in bin_coords.split(';') if tok.strip()])


def _axis_deg(v) -> float:
    return float(np.degrees(np.arctan2(v[1], v[0])) % 180.0)


def _calipers(pts: np.ndarray) -> dict:
    """Max- and min-width calipers of >= 2 unique bin centres `pts` (n, 2):
    max_width / min_width (centre-to-centre, without the extra bin),
    max_dir / min_dir (axis vectors), and the segments they are measured on,
    max_seg / min_seg ((2, 2) arrays of bin-centre coordinates): the two
    farthest bin centres, and the perpendicular from the hull vertex farthest
    from the narrowest hull edge to that edge's line."""
    # Max width: the two farthest bin centres.
    d = pts[:, None, :] - pts[None, :, :]
    dist = np.hypot(d[..., 0], d[..., 1])
    i, j = np.unravel_index(np.argmax(dist), dist.shape)
    max_dir = d[i, j]

    # Min width: narrowest projection, measured across each convex-hull edge.
    centred = pts - pts.mean(axis=0)
    if np.linalg.matrix_rank(centred, tol=1e-9) < 2:   # all bins in one line
        min_w, min_dir = 0.0, np.array([-max_dir[1], max_dir[0]])
        mid = 0.5 * (pts[i] + pts[j])
        min_seg = np.array([mid, mid])
    else:
        hull = pts[ConvexHull(pts).vertices]
        edges = np.roll(hull, -1, axis=0) - hull
        normals = np.column_stack([-edges[:, 1], edges[:, 0]])
        normals /= np.hypot(normals[:, 0], normals[:, 1])[:, None]
        proj = hull @ normals.T                  # (n_vertices, n_edges)
        widths = proj.max(axis=0) - proj.min(axis=0)
        k = int(np.argmin(widths))
        min_w, min_dir = widths[k], normals[k]
        # The edge lies on one extreme of the projection; the caliper runs from
        # the vertex on the other extreme, perpendicular, to the edge's line.
        p_k = proj[:, k]
        far = hull[np.argmax(np.abs(p_k - p_k[k]))]
        min_seg = np.array([far, far - (far @ min_dir - p_k[k]) * min_dir])
    return dict(max_width=dist[i, j], max_dir=max_dir, max_seg=np.array([pts[i], pts[j]]),
                min_width=min_w, min_dir=min_dir, min_seg=min_seg)


def field_shape(bin_coords) -> dict:
    """Shape of one field (widths in bins, see module docstring). All values
    NaN if the field has no 2-D bins."""
    out = dict.fromkeys(['max_width', 'min_width', 'max_axis_deg', 'min_axis_deg',
                         'axis_angle_deg'], np.nan)
    pts = _parse_bins(bin_coords)
    if pts is None or not len(pts):
        return out
    pts = np.unique(pts, axis=0)
    if len(pts) == 1:
        out.update(max_width=1.0, min_width=1.0)
        return out

    c = _calipers(pts)
    out['max_width'] = c['max_width'] + 1.0
    out['max_axis_deg'] = _axis_deg(c['max_dir'])
    out['min_width'] = c['min_width'] + 1.0
    out['min_axis_deg'] = _axis_deg(c['min_dir'])

    between = abs(out['max_axis_deg'] - out['min_axis_deg']) % 180.0
    out['axis_angle_deg'] = min(between, 180.0 - between)
    return out


def _extend(seg: np.ndarray, direction: np.ndarray) -> np.ndarray:
    """`seg` lengthened by half a bin at each end along `direction` (the +1 bin
    of the widths: from bin edge to bin edge instead of centre to centre)."""
    u = direction / np.hypot(*direction)
    s = seg.astype(float)
    if (s[1] - s[0]) @ u < 0:
        u = -u
    return np.array([s[0] - 0.5 * u, s[1] + 0.5 * u])


def field_width_lines(bin_coords) -> dict | None:
    """The max- and min-width lines of one 2-D field, for plotting, as arrays of
    (x, y) in bin units (bin b spans b .. b + 1, centre b + 0.5):
      'max'          (2, 2) between the two farthest bin centres
      'min'          (2, 2) across the narrowest direction, through the hull
                     vertex farthest from the narrowest hull edge
      'min_calipers' (2, 2, 2) the two parallel lines, perpendicular to 'min',
                     that enclose the field (the min width is their distance;
                     'min' runs from one to the other), as long as the field's
                     extent along them; None for a single-bin field
    'max' and 'min' are each as long as the field_shape width of that axis (bin
    edge to bin edge, i.e. half a bin past the outermost bin centres). None if
    the field has no 2-D bins."""
    pts = _parse_bins(bin_coords)
    if pts is None or not len(pts):
        return None
    pts = np.unique(pts, axis=0) + 0.5
    if len(pts) == 1:
        p = pts[0]
        return {'max': np.array([p - [0.5, 0], p + [0.5, 0]]),
                'min': np.array([p - [0, 0.5], p + [0, 0.5]]), 'min_calipers': None}
    c = _calipers(pts)
    n = c['min_dir'] / np.hypot(*c['min_dir'])     # across the min width
    t = np.array([n[1], -n[0]])                     # along the calipers
    p_lo, p_hi = (pts @ n).min() - 0.5, (pts @ n).max() + 0.5
    t_lo, t_hi = (pts @ t).min() - 0.5, (pts @ t).max() + 0.5
    t0 = c['min_seg'][0] @ t
    return {'max': _extend(c['max_seg'], c['max_dir']),
            'min': np.array([t0 * t + p_lo * n, t0 * t + p_hi * n]),
            'min_calipers': np.array([[t_lo * t + p * n, t_hi * t + p * n] for p in (p_lo, p_hi)])}


def _line_pieces(sq: np.ndarray, p: np.ndarray, u: np.ndarray) -> np.ndarray:
    """Pieces of the line p + t * u (u: unit vector) that lie inside the union
    of the closed unit squares with lower-left corners `sq` (n, 2): a (k, 2)
    array of [t_in, t_out], sorted, with touching / overlapping pieces merged
    (squares that share only a corner stay one piece)."""
    u = np.where(np.abs(u) < 1e-12, 0.0, np.asarray(u, dtype=float))
    lo = sq - p                               # square edges relative to p
    hi = lo + 1.0
    par = u == 0.0                            # line parallel to that axis
    inside = (lo <= 0.0) & (hi >= 0.0)        # p within the square's slab on that axis
    with np.errstate(divide='ignore', invalid='ignore'):
        t1, t2 = lo / u, hi / u
    t_min = np.where(par, np.where(inside, -np.inf, np.inf), np.minimum(t1, t2))
    t_max = np.where(par, np.where(inside, np.inf, -np.inf), np.maximum(t1, t2))
    t_in, t_out = t_min.max(axis=1), t_max.min(axis=1)
    hit = t_in <= t_out + 1e-9
    iv = np.column_stack([t_in[hit], t_out[hit]])
    if not len(iv):
        return iv
    iv = iv[np.argsort(iv[:, 0])]
    merged = [iv[0].copy()]
    for a, b in iv[1:]:
        if a <= merged[-1][1] + 1e-9:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append(np.array([a, b]))
    return np.array(merged)


def _piece_at(pieces: np.ndarray, t: float = 0.0):
    """The piece of `pieces` (_line_pieces) that contains t, else the nearest
    one; None if there are no pieces."""
    if not len(pieces):
        return None
    dist = np.maximum(pieces[:, 0] - t, 0.0) + np.maximum(t - pieces[:, 1], 0.0)
    return pieces[int(np.argmin(dist))]


def _field_raster(sq: np.ndarray, s: int) -> tuple:
    """Mask of the field on a grid of s x s sub-pixels per bin (with an empty
    one-pixel border) and the bin-unit coordinates of pixel (0, 0)'s centre."""
    sq = np.round(sq).astype(int)
    o = sq.min(axis=0)
    ext = sq.max(axis=0) - o + 1
    mask = np.zeros((ext[0] * s + 2, ext[1] * s + 2), dtype=bool)
    for bx, by in sq - o:
        mask[1 + bx * s:1 + (bx + 1) * s, 1 + by * s:1 + (by + 1) * s] = True
    return mask, o - 0.5 / s


# Steps of the sub-pixel graph: the 8 neighbours, and with ELONG_KNIGHT_MOVES
# also the 8 knight moves (less direction bias in path lengths: max error ~3 %
# instead of ~8 %); a knight move is allowed only if both pixels it passes
# between are in the field. (step, pixels it passes between)
_STEPS_8 = [((1, 0), ()), ((0, 1), ()), ((1, 1), ()), ((1, -1), ())]
_STEPS_KNIGHT = [((1, 2), ((0, 1), (1, 1))), ((2, 1), ((1, 0), (1, 1))),
                 ((1, -2), ((0, -1), (1, -1))), ((2, -1), ((1, 0), (1, -1)))]


def _pixel_graph(mask: np.ndarray, node_cost: np.ndarray) -> tuple:
    """Sparse undirected graph of the True pixels of `mask` (8 neighbours,
    + knight moves with ELONG_KNIGHT_MOVES; nodes in np.argwhere order); edge
    weight = step length (pixels) x the mean node_cost of its two ends.
    Returns (graph, pixel indices (n, 2))."""
    from scipy.sparse import coo_matrix
    ij = np.argwhere(mask)
    idx = np.full(mask.shape, -1, dtype=np.int64)
    idx[ij[:, 0], ij[:, 1]] = np.arange(len(ij))
    rows, cols, w = [], [], []
    steps = _STEPS_8 + (_STEPS_KNIGHT if ELONG_KNIGHT_MOVES else [])
    for (di, dj), between in steps:
        b = ij + (di, dj)
        ok = ((b[:, 0] < mask.shape[0]) & (b[:, 1] >= 0) & (b[:, 1] < mask.shape[1]))
        a, b = ij[ok], b[ok]
        ok = mask[b[:, 0], b[:, 1]]
        for bi, bj in between:
            ok &= mask[a[:, 0] + bi, np.clip(a[:, 1] + bj, 0, mask.shape[1] - 1)]
        ia, ib = idx[a[ok, 0], a[ok, 1]], idx[b[ok, 0], b[ok, 1]]
        rows.append(ia)
        cols.append(ib)
        w.append(np.hypot(di, dj) * 0.5 * (node_cost[ia] + node_cost[ib]))
    n = len(ij)
    g = coo_matrix((np.concatenate(w), (np.concatenate(rows), np.concatenate(cols))),
                   shape=(n, n)).tocsr()
    return g, ij


def _resample(xy: np.ndarray, step: float) -> np.ndarray:
    """Polyline `xy` resampled at equal arc-length steps (ends kept)."""
    cl = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(xy, axis=0).T))])
    if cl[-1] <= 0:
        return xy[:1]
    s = np.linspace(0.0, cl[-1], max(2, int(np.ceil(cl[-1] / step)) + 1))
    return np.column_stack([np.interp(s, cl, xy[:, 0]), np.interp(s, cl, xy[:, 1])])


def _smooth_fixed_ends(xy: np.ndarray, sigma_pts: float) -> np.ndarray:
    """Gaussian smoothing of a polyline along its length, ends fixed (the
    path is extended by point reflection through each end before filtering)."""
    from scipy.ndimage import gaussian_filter1d
    if len(xy) < 3 or sigma_pts <= 0:
        return xy
    m = min(len(xy) - 1, int(np.ceil(4 * sigma_pts)))
    head = 2 * xy[0] - xy[m:0:-1]
    tail = 2 * xy[-1] - xy[-2:-m - 2:-1]
    sm = gaussian_filter1d(np.vstack([head, xy, tail]), sigma_pts, axis=0, mode='nearest')
    return sm[m:m + len(xy)]


def _arc_point(xy: np.ndarray, cl: np.ndarray, s: float) -> np.ndarray:
    return np.array([np.interp(s, cl, xy[:, 0]), np.interp(s, cl, xy[:, 1])])


def _tangent(xy: np.ndarray, cl: np.ndarray, s: float, h: float = 0.5) -> np.ndarray:
    """Unit tangent of the polyline at arc length s (over +-h bins)."""
    d = _arc_point(xy, cl, min(cl[-1], s + h)) - _arc_point(xy, cl, max(0.0, s - h))
    return d / max(np.hypot(*d), 1e-12)


def field_elongation(bin_coords) -> dict:
    """Elongation of one field along its curved centre line, from the field's
    bins alone (firing rates are not used); see the module docstring. Bin b
    spans b .. b + 1 (as in field_width_lines); lengths in bins.

    Keys: path ((k, 2) centre line, from one end of the field to the other),
    max_len (its length), straightness (end-to-end distance / max_len),
    orth_lens (3,) and orth_segs (3 x (2, 2)) the cross-sections at
    ELONG_FRACTIONS of the centre line, min_len (their mean), ratio (max_len /
    min_len), n_pieces (separate pieces of the field; the centre line runs
    through the largest). All NaN / None if the field has no 2-D bins."""
    from scipy.ndimage import distance_transform_edt
    from scipy.sparse.csgraph import connected_components, dijkstra
    nan = np.nan
    k_fr = len(ELONG_FRACTIONS)
    out = dict(path=None, max_len=nan, straightness=nan, orth_lens=np.full(k_fr, nan),
               orth_segs=[None] * k_fr, min_len=nan, ratio=nan, n_pieces=0)
    sq = _parse_bins(bin_coords)
    if sq is None or not len(sq):
        return out
    sq = np.unique(sq, axis=0)
    s = int(ELONG_SUBDIV)

    # Field on a sub-pixel grid; the largest 8-connected piece.
    mask, origin = _field_raster(sq, s)
    g_len, ij = _pixel_graph(mask, np.ones(int(mask.sum())))
    n_pieces, labels = connected_components(g_len, directed=False)
    if n_pieces > 1:
        keep = labels == np.argmax(np.bincount(labels))
        mask = np.zeros_like(mask)
        mask[ij[keep, 0], ij[keep, 1]] = True
        g_len, ij = _pixel_graph(mask, np.ones(int(mask.sum())))
    out['n_pieces'] = int(n_pieces)

    # Ends: geodesic diameter (farthest pair along paths inside the field), by
    # repeated farthest-point sweeps from the most interior pixel.
    dt = distance_transform_edt(mask)[ij[:, 0], ij[:, 1]]          # pixels to the edge
    a = int(np.argmax(dijkstra(g_len, directed=False, indices=int(np.argmax(dt)))))
    d_a = dijkstra(g_len, directed=False, indices=a)
    b = int(np.argmax(d_a))
    best = d_a[b]
    for _ in range(5):
        d_b = dijkstra(g_len, directed=False, indices=b)
        c = int(np.argmax(d_b))
        if d_b[c] <= best + 1e-9:
            break
        a, b, best = b, c, d_b[c]

    # Centre line: cheapest path a -> b when each step costs length / dt ** p.
    g_mid, _ = _pixel_graph(mask, 1.0 / dt ** ELONG_CENTRE_POWER)
    _, pred = dijkstra(g_mid, directed=False, indices=a, return_predecessors=True)
    nodes = [b]
    while nodes[-1] != a:
        nodes.append(int(pred[nodes[-1]]))
    xy = origin + ij[nodes[::-1]] / s                               # bin units, a -> b
    xy = _smooth_fixed_ends(_resample(xy, 1.0 / s), ELONG_SMOOTH_BINS * s)

    # Extend each end along its tangent to the field's edge (the ends are
    # sub-pixel centres, ~half a sub-pixel inside the edge; at most 1.5 sub-pixels).
    cl = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(xy, axis=0).T))])
    if cl[-1] > 0:
        for end, sign in ((0, -1.0), (-1, 1.0)):
            cl = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(xy, axis=0).T))])
            u = sign * _tangent(xy, cl, cl[end])
            piece = _piece_at(_line_pieces(sq, xy[end], u))
            if piece is not None and piece[1] > 0:
                ext = xy[end] + min(piece[1], 1.5 / s) * u
                xy = np.vstack([ext, xy]) if end == 0 else np.vstack([xy, ext])
        cl = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(xy, axis=0).T))])
    max_len = float(cl[-1])
    out.update(path=xy, max_len=max_len,
               straightness=float(np.hypot(*(xy[-1] - xy[0])) / max_len) if max_len > 0 else nan)
    if max_len <= 0:
        return out

    # Cross-sections perpendicular to the centre line: the piece of field that
    # the cross-section passes through at the centre line.
    lens, segs = [], []
    for f in ELONG_FRACTIONS:
        p = _arc_point(xy, cl, f * max_len)
        t = _tangent(xy, cl, f * max_len)
        n = np.array([-t[1], t[0]])
        piece = _piece_at(_line_pieces(sq, p, n))
        if piece is None:
            lens.append(0.0)
            segs.append(None)
        else:
            lens.append(float(piece[1] - piece[0]))
            segs.append(np.array([p + piece[0] * n, p + piece[1] * n]))
    min_len = float(np.mean(lens))
    out.update(orth_lens=np.array(lens), orth_segs=segs, min_len=min_len,
               ratio=max_len / min_len if min_len > 0 else nan)
    return out


def linearization_cut(field_bins, n_theta: int, start: int = 0) -> int:
    """Where to cut a ring of `n_theta` angular bins to unroll it into a line:
    the bin the line starts at. The cut lies between bins c - 1 and c; it
    starts at `start` (0 = the theta = 0 seam) and moves one bin forward
    until no field holds both c - 1 and c, so no field is split between the
    two ends of the line. `field_bins`: one list of angular bin indices per
    field. ValueError if every possible cut passes through a field (a single
    field around the whole ring)."""
    inside = [set(int(b) % n_theta for b in bins) for bins in field_bins]
    for step in range(n_theta):
        c = (start + step) % n_theta
        if not any((c - 1) % n_theta in s and c in s for s in inside):
            return c
    raise ValueError('every cut of the ring passes through a place field')


def linearized_column(bins, cut: int, n_theta: int) -> np.ndarray:
    """Column on the unrolled ring (0 .. n_theta - 1) of angular bins `bins`,
    for a cut at bin `cut` (linearization_cut)."""
    return (np.asarray(bins, dtype=int) - cut) % n_theta


def add_field_shape(fields: pd.DataFrame, shape_coords: pd.Series = None,
                    shape_bin_cm: pd.Series = None) -> pd.DataFrame:
    """Copy of the 'PlaceFields' dataframe with the SHAPE_COLUMNS and the
    ELONGATION_COLUMNS (field_elongation) added.

    `shape_coords` (optional, same index as `fields`): 2-D 'x-y;...' bins that
    replace 'bin_coords' for the shape wherever they are not NaN (Circle
    fields on the linearized map); `shape_bin_cm`: the bin side (cm) of those
    rows, replacing sqrt(area_cm2 / n_bins), which for a Circle field is the
    area of an angular bin, not of a 2-D bin."""
    fields = fields.copy()
    coords = fields['bin_coords']
    if shape_coords is not None:
        shape_coords = shape_coords.reindex(fields.index)
        coords = shape_coords.where(shape_coords.notna(), coords)
    shp = pd.DataFrame([field_shape(b) for b in coords], index=fields.index)
    bin_cm = np.sqrt(pd.to_numeric(fields['area_cm2'], errors='coerce')
                     / pd.to_numeric(fields['n_bins'], errors='coerce'))
    if shape_bin_cm is not None:
        shape_bin_cm = pd.to_numeric(shape_bin_cm.reindex(fields.index), errors='coerce')
        bin_cm = shape_bin_cm.where(shape_bin_cm.notna(), bin_cm)

    fields['fld_max_width_bins']  = shp['max_width']
    fields['fld_min_width_bins']  = shp['min_width']
    fields['fld_max_width_cm']    = shp['max_width'] * bin_cm
    fields['fld_min_width_cm']    = shp['min_width'] * bin_cm
    fields['fld_max_axis_deg']    = shp['max_axis_deg']
    fields['fld_min_axis_deg']    = shp['min_axis_deg']
    fields['fld_axis_angle_deg']  = shp['axis_angle_deg']
    fields['fld_width_ratio']     = shp['max_width'] / shp['min_width']
    fields['fld_mean_width_bins'] = (shp['max_width'] + shp['min_width']) / 2
    fields['fld_mean_width_cm']   = fields['fld_mean_width_bins'] * bin_cm

    # Elongation along the curved centre line (ELONGATION_COLUMNS), same bins.
    el = [field_elongation(b) for b in coords]
    fields['fld_cmax_len_bins']      = [e['max_len'] for e in el]
    fields['fld_cmax_len_cm']        = fields['fld_cmax_len_bins'] * bin_cm
    fields['fld_cline_straightness'] = [e['straightness'] for e in el]
    for i, name in enumerate(['q1', 'mid', 'q3']):
        fields[f'fld_cmin_{name}_len_bins'] = [e['orth_lens'][i] for e in el]
    fields['fld_cmin_len_bins']     = [e['min_len'] for e in el]
    fields['fld_cmin_len_cm']       = fields['fld_cmin_len_bins'] * bin_cm
    fields['fld_elongation_ratio']  = [e['ratio'] for e in el]
    return fields


def _cell_value(v):
    """Workbook value of one dataframe cell: None for NaN / None, numbers
    rounded to 4 decimals, booleans and text unchanged."""
    if v is None or (isinstance(v, float) and np.isnan(v)) or v is pd.NA:
        return None
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, float, np.integer, np.floating)):
        return round(float(v), 4)
    return str(v)


def save_shape_columns(in_path: str, out_path: str, fields: pd.DataFrame,
                       sheet: str = 'PlaceFields', columns: list = None):
    """Write a copy of workbook `in_path` to `out_path` with the `columns`
    (default SHAPE_COLUMNS) of `fields` (same rows, same order as `sheet`)
    written into `sheet` -- into the first empty columns after the existing
    ones, or over columns of the same name if they already exist. Other
    sheets are copied unchanged. `in_path` itself is not modified."""
    columns = SHAPE_COLUMNS if columns is None else columns
    wb = openpyxl.load_workbook(in_path)
    ws = wb[sheet]
    if ws.max_row - 1 != len(fields):
        raise ValueError(f"'{sheet}' has {ws.max_row - 1} data rows, "
                         f'but {len(fields)} field rows were computed')

    header = [c.value for c in ws[1]]
    while header and header[-1] is None:
        header.pop()
    col_of = {name: i + 1 for i, name in enumerate(header) if name is not None}
    next_col = len(header) + 1
    for name in columns:
        if name not in col_of:
            col_of[name] = next_col
            next_col += 1
        col = col_of[name]
        head = ws.cell(row=1, column=col, value=name)
        head.font = copy(ws.cell(row=1, column=1).font)
        for r, v in enumerate(fields[name].tolist(), start=2):
            ws.cell(row=r, column=col, value=_cell_value(v))
    wb.save(out_path)

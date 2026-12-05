"""Plan a route from the Sun to a black hole with a fixed number of stops at stars along the way.

Candidates are stars within `corridor_pc` of the straight Sun→BH line, between the two ends. The route never
backtracks: each stop is further along the line than the last. With the candidates sorted by distance along the
line, the best route through exactly `stops` of them is found exactly by dynamic programming (O(stops · n²)).

Objectives:
  "notable"  (default) first find the smallest possible longest leg L. Then, among routes whose legs are all
             at most (1 + slack) · L, pick the one whose stops are most notable: lowest total "stop cost", where a
             star's cost is its absolute magnitude, minus `name_bonus` if it has a name or Bayer/Flamsteed
             designation. A small cost per unit length (`length_weight`, per pc) breaks ties toward shorter routes.
  "minimax"  minimise the longest leg, then (within `slack`) the total length. Evenly spaced, but the stops are
             mostly anonymous dwarfs.
  "shortest" minimise the total length. In a dense corridor this is nearly the straight-line distance whichever
             stars are chosen, so the stops tend to bunch up and the legs are very uneven.
"""

import numpy as np
import pandas as pd

BH_KEYS = {"Gaia BH21": "bh21", "Gaia BH27": "bh27"}


def _best_path(W, allowed, stops, combine):
    """Best path 0 → (exactly `stops` intermediate nodes) → last node, using only allowed edges.

    W[i, j] is the cost of the edge i → j (it may include a cost for arriving at j). combine is np.add (sum of
    costs) or np.maximum (largest cost). Returns (value, list of node indices).
    """
    n = len(W)
    E = np.where(allowed, W, np.inf)
    cost = E[0].copy()                    # best value of a path Sun → node j with 1 stop (j itself)
    back = []
    for _ in range(stops - 1):
        M = combine(cost[:, None], E)     # M[i, j]: path ending at i, then one more leg to j
        arg = M.argmin(axis=0)
        back.append(arg)
        cost = M[arg, np.arange(n)]
    final = combine(cost, E[:, -1])
    final[[0, -1]] = np.inf               # the last stop must be a candidate star
    last = int(np.argmin(final))
    if not np.isfinite(final[last]):
        raise ValueError("no route: too few candidates, or legs too long")
    path = [last]
    for arg in reversed(back):
        path.append(int(arg[path[-1]]))
    return float(final[last]), [0] + path[::-1] + [n - 1]


def plan_route(stars, bh_name, stops=5, corridor_pc=10.0, objective="notable", slack=0.10,
               name_bonus=3.0, length_weight=0.01):
    """Return a DataFrame of the stops in order (index = row labels in `stars`), with columns
    stop (1..stops), leg_pc (length of the leg arriving at this stop), and attributes total_pc, legs_pc
    (all stops + 1 legs, the last one arriving at the black hole), straight_pc, min_longest_pc and n_candidates.

    `stars` is the neighbourhood catalogue (needs x/y/z_gal, dist_pc, abs_mag, name and the t_/r_perp_ columns).
    """
    key = BH_KEYS[bh_name]
    bh = stars[stars["name"] == bh_name].iloc[0]
    t, r = stars[f"t_{key}_pc"], stars[f"r_perp_{key}_pc"]
    cand = stars[(r < corridor_pc) & (t > 0) & (t < bh["dist_pc"]) & stars["abs_mag"].notna()
                 & ~stars["name"].isin(["Sun", bh_name])].sort_values(f"t_{key}_pc")

    xyz = ["x_gal", "y_gal", "z_gal"]
    P = np.vstack([[0.0, 0.0, 0.0], cand[xyz].to_numpy(float), bh[xyz].to_numpy(float)])
    T = np.concatenate([[0.0], cand[f"t_{key}_pc"].to_numpy(float), [bh["dist_pc"]]])
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    forward = T[None, :] > T[:, None]

    longest, _ = _best_path(D, forward, stops, np.maximum)
    within = forward & (D <= longest * (1 + slack) + 1e-9)
    if objective == "notable":
        stop_cost = (cand["abs_mag"] - name_bonus * cand["name"].notna()).to_numpy(float)
        arrive = np.concatenate([[0.0], stop_cost, [0.0]])
        _, path = _best_path(arrive[None, :] + length_weight * D, within, stops, np.add)
    elif objective == "minimax":
        _, path = _best_path(D, within, stops, np.add)
    elif objective == "shortest":
        _, path = _best_path(D, forward, stops, np.add)
    else:
        raise ValueError(f"unknown objective {objective!r}")

    legs = [D[a, b] for a, b in zip(path, path[1:])]
    route = pd.DataFrame({"stop": np.arange(1, stops + 1), "leg_pc": legs[:-1]},
                         index=cand.index[[p - 1 for p in path[1:-1]]])
    route.attrs.update(total_pc=float(sum(legs)), legs_pc=[float(x) for x in legs], min_longest_pc=longest,
                       n_candidates=len(cand), straight_pc=float(bh["dist_pc"]))
    return route

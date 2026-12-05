"""Pick a subset of ../neighborhood/neighborhood_stars.csv for the 3D map.

Keeps stars within --max-ly of the Sun that are any of:
  - luminous: the N most intrinsically bright (lowest abs_mag)
  - bright:   brighter than --landmark-mag in our sky (Hipparcos V where known, else the catalogue mag),
              i.e. the stars that make up the constellation figures
  - near:     closer than --near-ly and with a name or Bayer/Flamsteed designation (α Cen, Sirius, 61 Cyg, ...)
plus the Sun and the two black holes, which are always kept (BH21, at 650 ly, may lie beyond --max-ly).

It also plans a route from the Sun to each black hole with --stops stops (see routes.py) and adds the stops,
wherever they are. Stars that are in the subset only as route stops have in_base_map = False, so the map can
hide them when routes are switched off.

Writes:
  stars.csv  the subset, with only the columns the map needs, and a `reasons` column
  ../docs/stars.js  the same rows as `const STARS = [...]`, for the map page docs/index.html. (A script, so the
             page also works when opened as a local file: browsers block fetch() of a local CSV from file://.)

Usage: micromamba run -n gaia-bh21 python make_subset.py [-n 100] [--max-ly 500] ...
"""

import argparse
import json
from pathlib import Path

import pandas as pd

from routes import BH_KEYS, plan_route

HERE = Path(__file__).resolve().parent
FULL_CSV = HERE.parent / "neighborhood" / "neighborhood_stars.csv"
SITE_DIR = HERE.parent / "docs"          # served by GitHub Pages
LY_PER_PC = 3.261563777

READ_DTYPES = {"hip": "Int64", "hd": "Int64", "gaia_dr4_source_id": "Int64",
               "name": str, "proper_name": str, "bayer": str, "flamsteed": str}
ID_COLUMNS = ["hip", "hd", "gaia_dr4_source_id"]
SPECIAL_NAMES = ["Sun", "Gaia BH21", "Gaia BH27"]
COLUMNS = ["name", "proper_name", "bayer", "flamsteed", "object_type", "hip", "hd", "gaia_dr4_source_id",
           "sptype", "dist_pc", "x_gal", "y_gal", "z_gal", "mag", "mag_band", "vmag", "abs_mag", "bp_rp",
           "reasons", "in_base_map", "route_bh21_stop", "route_bh27_stop", "note"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-n", type=int, default=100, help="number of most-luminous stars (default 100)")
    ap.add_argument("--max-ly", type=float, default=500, help="map radius in light years (default 500)")
    ap.add_argument("--landmark-mag", type=float, default=2.5,
                    help="also keep stars brighter than this apparent magnitude (default 2.5)")
    ap.add_argument("--near-ly", type=float, default=20,
                    help="also keep named or designated stars closer than this, in ly (default 20)")
    ap.add_argument("--stops", type=int, default=5, help="stops on each route (default 5)")
    ap.add_argument("--corridor-ly", type=float, default=30,
                    help="route stops must lie within this distance of the straight Sun-BH line (default 30 ly)")
    ap.add_argument("--route-objective", choices=["notable", "minimax", "shortest"], default="notable",
                    help="notable: evenly spaced legs, preferring bright and named stars (default); "
                         "minimax: shortest longest leg, then shortest total; shortest: shortest total. "
                         "See routes.py")
    ap.add_argument("--leg-slack", type=float, default=0.10,
                    help="notable/minimax: allow legs up to (1 + slack) x the smallest possible longest leg "
                         "(default 0.10)")
    ap.add_argument("--name-bonus", type=float, default=3.0,
                    help="notable: count a named star as this many magnitudes brighter (default 3)")
    ap.add_argument("--input", type=Path, default=FULL_CSV)
    args = ap.parse_args()

    stars = pd.read_csv(args.input, dtype=READ_DTYPES)
    is_special = stars["name"].isin(SPECIAL_NAMES)
    special = stars[is_special].copy()
    missing = set(SPECIAL_NAMES) - set(special["name"])
    if missing:
        raise SystemExit(f"special rows missing from {args.input}: {missing}")

    ly = stars["dist_pc"] * LY_PER_PC
    pool = stars[~is_special & (ly <= args.max_ly)].dropna(subset=["abs_mag"])
    ly = ly[pool.index]
    app_mag = pool["vmag"].fillna(pool["mag"])
    designated = pool[["proper_name", "bayer", "flamsteed"]].notna().any(axis=1)

    luminous = pool.index.isin(pool.nsmallest(args.n, "abs_mag").index)
    bright = (app_mag < args.landmark_mag).to_numpy()
    near = ((ly < args.near_ly) & designated).to_numpy()
    keep = luminous | bright | near
    context = pool[keep].copy()

    reasons = []
    for lum, bri, nea in zip(luminous[keep], bright[keep], near[keep]):
        r = []
        if lum:
            r.append(f"one of the {args.n} most luminous stars within {args.max_ly:g} ly")
        if bri:
            r.append(f"brighter than magnitude {args.landmark_mag:g} in our sky")
        if nea:
            r.append(f"within {args.near_ly:g} ly of the Sun")
        reasons.append("; ".join(r))
    context["reasons"] = reasons
    special["reasons"] = ""
    subset = pd.concat([special, context])
    subset["in_base_map"] = True

    routes = {}
    for bh_name, key in BH_KEYS.items():
        route = plan_route(stars, bh_name, stops=args.stops, corridor_pc=args.corridor_ly / LY_PER_PC,
                           objective=args.route_objective, slack=args.leg_slack, name_bonus=args.name_bonus)
        col = f"route_{key}_stop"
        new = route.index.difference(subset.index)
        added = stars.loc[new].assign(in_base_map=False, reasons="")
        subset = pd.concat([subset, added])
        subset[col] = pd.Series(route["stop"], dtype="Int64").reindex(subset.index)
        for idx, stop in route["stop"].items():
            text = f"stop {stop} of {args.stops} on the route to {bh_name}"
            old = subset.at[idx, "reasons"]
            subset.at[idx, "reasons"] = f"{old}; {text}" if old else text
        routes[key] = dict(target=bh_name, legs_ly=[round(x * LY_PER_PC, 2) for x in route.attrs["legs_pc"]],
                           total_ly=round(route.attrs["total_pc"] * LY_PER_PC, 2),
                           straight_ly=round(route.attrs["straight_pc"] * LY_PER_PC, 2),
                           min_longest_ly=round(route.attrs["min_longest_pc"] * LY_PER_PC, 2),
                           n_candidates=route.attrs["n_candidates"])
        legs = routes[key]["legs_ly"]
        print(f"Route to {bh_name}: {args.stops} stops from {route.attrs['n_candidates']} candidates within "
              f"{args.corridor_ly:g} ly of the line; {routes[key]['total_ly']:.0f} ly "
              f"(straight line {routes[key]['straight_ly']:.0f} ly); legs {', '.join(f'{x:.0f}' for x in legs)} ly")
        for idx in route.index:
            s = stars.loc[idx]
            label = s["name"] if pd.notna(s["name"]) else (f"HIP {s['hip']}" if pd.notna(s["hip"])
                                                             else f"Gaia DR4 {s['gaia_dr4_source_id']}")
            print(f"  {route.at[idx, 'stop']}. {label} ({s['sptype'] if pd.notna(s['sptype']) else '?'}, "
                  f"abs mag {s['abs_mag']:.1f}, {s['dist_pc'] * LY_PER_PC:.0f} ly from the Sun)")

    subset = subset[COLUMNS]
    for col in ID_COLUMNS + ["route_bh21_stop", "route_bh27_stop"]:
        subset[col] = subset[col].astype("Int64")
    subset["in_base_map"] = subset["in_base_map"].astype(bool)
    subset.to_csv(HERE / "stars.csv", index=False, float_format="%.6g")

    records = []
    for row in subset.itertuples(index=False):
        rec = {}
        for col, val in zip(COLUMNS, row):
            if pd.isna(val) or val == "":
                continue
            if col == "in_base_map":
                val = bool(val)
            elif col in ID_COLUMNS or col.startswith("route_"):
                # IDs as strings: JS numbers can't hold 19-digit Gaia IDs
                val = int(val) if col.startswith("route_") else str(int(val))
            elif isinstance(val, float):
                val = round(val, 4)
            rec[col] = val
        records.append(rec)
    config = dict(max_ly=args.max_ly, n_luminous=args.n, landmark_mag=args.landmark_mag, near_ly=args.near_ly,
                  stops=args.stops, corridor_ly=args.corridor_ly, route_objective=args.route_objective,
                  leg_slack=args.leg_slack, name_bonus=args.name_bonus)
    js = ("// Generated by make_subset.py from neighborhood/neighborhood_stars.csv. Do not edit.\n"
          f"const LY_PER_PC = {LY_PER_PC};\n"
          f"const SUBSET = {json.dumps(config)};\n"
          f"const ROUTES = {json.dumps(routes)};\n"
          "const STARS = [\n" + ",\n".join(json.dumps(r, ensure_ascii=False) for r in records) + "\n];\n")
    (SITE_DIR / "stars.js").write_text(js, encoding="utf-8")

    print(f"Wrote {len(subset)} rows to stars.csv and ../docs/stars.js: the Sun, 2 black holes, {len(context)} stars "
          f"within {args.max_ly:g} ly ({luminous.sum()} luminous, {bright.sum()} bright in our sky, "
          f"{near.sum()} near; they overlap), and {(~subset['in_base_map']).sum()} more route stops")
    print(f"  {context['name'].notna().sum()} of the {len(context)} stars have a name or designation")


if __name__ == "__main__":
    main()

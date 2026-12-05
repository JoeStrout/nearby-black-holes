"""Fetch Hipparcos stars that might lie within ~210 pc, with their Gaia DR4 counterparts.

All of these tables are hosted in the Gaia Archive:
    public.hipparcos_newreduction       van Leeuwen (2007) astrometry, Hp, B-V
    public.hipparcos                    original catalogue: V, spectral type, HD number, CCDM
    gaiadr3.hipparcos2_best_neighbour   HIP -> Gaia DR3 source_id (the DR4 IDs are mostly the same)
    gaiadr4.gaia_source                 DR4 astrometry and photometry for that source_id

We keep any star whose Hipparcos parallax is within 3 sigma of the sphere, so that stars
Gaia places inside the sphere aren't lost. build_catalog.py decides which distance to trust.

Writes hipparcos_raw.csv.

Usage:  micromamba run -n gaia-bh21 python fetch_hipparcos.py [--rmax 210]
"""
import argparse
from pathlib import Path

import pyvo

from gaia_tap import TAP_URL, run_job

HERE = Path(__file__).resolve().parent


def hip_query(rmax):
    plx_min = 1000.0 / rmax
    return f"""
SELECT h.hip, h.ra AS hip_ra, h.dec AS hip_dec, h.plx AS hip_plx, h.e_plx AS hip_e_plx,
  h.pm_ra AS hip_pmra, h.pm_de AS hip_pmdec, h.hp_mag, h.b_v AS hip_b_v, h.v_i AS hip_v_i,
  o.vmag, o.sptype, o.hd, o.ccdm, o.multflag
FROM public.hipparcos_newreduction AS h
JOIN public.hipparcos AS o ON o.hip = h.hip
WHERE h.plx + 3*h.e_plx > {plx_min:.6f}
"""


XMATCH_QUERY = """
SELECT original_ext_source_id AS hip, source_id AS dr3_source_id,
  angular_distance AS xm_dist_arcsec
FROM gaiadr3.hipparcos2_best_neighbour
"""


def dr4_query(source_ids):
    ids = ", ".join(str(int(s)) for s in source_ids)
    return f"""
SELECT source_id AS dr4_source_id, parallax AS dr4_parallax,
  parallax_over_error AS dr4_poe, phot_g_mean_mag AS dr4_g, ruwe AS dr4_ruwe
FROM gaiadr4.gaia_source WHERE source_id IN ({ids})
"""


def main():
    import pandas as pd

    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--rmax", type=float, default=210.0, help="sphere radius, pc")
    args = p.parse_args()
    svc = pyvo.dal.TAPService(TAP_URL)

    hip = run_job(svc, hip_query(args.rmax)).to_pandas()
    print(f"{len(hip)} Hipparcos stars could be within {args.rmax:g} pc")
    xm = run_job(svc, XMATCH_QUERY).to_pandas()
    print(f"{len(xm)} rows in the HIP -> Gaia DR3 cross-match")
    # Keep 19-digit source IDs as (nullable) integers: a float64 column would round them
    xm["dr3_source_id"] = xm["dr3_source_id"].astype("Int64")
    hip = hip.merge(xm, on="hip", how="left")

    ids = hip["dr3_source_id"].dropna().astype("int64").unique()
    parts = []
    for i in range(0, len(ids), 2000):
        parts.append(run_job(svc, dr4_query(ids[i:i + 2000])).to_pandas())
        print(f"  DR4 rows for {min(i + 2000, len(ids))}/{len(ids)} matched stars", flush=True)
    dr4 = pd.concat(parts, ignore_index=True)
    dr4["dr4_source_id"] = dr4["dr4_source_id"].astype("Int64")
    # DR4 kept the DR3 source_id for nearly all of these bright stars; any that changed show up
    # here with no DR4 row and are treated as Hipparcos-only in build_catalog.py
    hip = hip.merge(dr4, left_on="dr3_source_id", right_on="dr4_source_id", how="left")

    out = HERE / "hipparcos_raw.csv"
    hip.to_csv(out, index=False)
    print(f"Saved {len(hip)} rows to {out.name} "
          f"({hip['dr4_source_id'].notna().sum()} with a Gaia DR4 row)")


if __name__ == "__main__":
    main()

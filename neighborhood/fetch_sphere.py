"""Fetch every reasonably luminous Gaia DR4 star within ~210 pc of the Sun.

This is a broad first download. We pick the final selection (whole-sphere and route-corridor
magnitude limits) locally, in build_catalog.py.

Selection:
    parallax > 1000 / RMAX             (distance < RMAX pc)
    parallax_over_error > MIN_POE      (good distances)
    M_G = G + 5 log10(parallax/100) < MAX_ABS_G

Bright stars (G < ~13) almost never have spurious parallaxes, and the absolute-magnitude cut
means every star kept has G < MAX_ABS_G + 5 log10(RMAX/10) ≈ 14.6. That avoids the junk
parallaxes from faint sources. Gaia lacks or mismeasures the very brightest stars (G < ~3);
build_catalog.py adds those from Hipparcos.

Writes sphere_gaia_raw.csv (catalogue columns only) and sphere_query.adql.

Usage:  micromamba run -n gaia-bh21 python fetch_sphere.py [--rmax 210] [--max-abs-g 8]
"""
import argparse
from pathlib import Path

from gaia_tap import STAR_COLUMNS, fetch_by_pixel

HERE = Path(__file__).resolve().parent


def build_query(rmax, max_abs_g, min_poe, sid_range=None):
    cut = (f"parallax > {1000.0 / rmax:.6f} AND parallax_over_error > {min_poe} "
           f"AND parallax < POWER(10, ({max_abs_g} + 10 - phot_g_mean_mag) / 5.0)")
    # (that is M_G < max_abs_g, written without LOG10: the database doesn't skip the
    # logarithm for negative parallaxes even when another condition excludes them)
    if sid_range is not None:
        cut = f"source_id >= {sid_range[0]} AND source_id < {sid_range[1]} AND " + cut
    return f"SELECT {STAR_COLUMNS}\nFROM gaiadr4.gaia_source\nWHERE {cut}\n"


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--rmax", type=float, default=210.0, help="sphere radius, pc")
    p.add_argument("--max-abs-g", type=float, default=8.0, help="faintest absolute G magnitude")
    p.add_argument("--min-poe", type=float, default=10.0, help="minimum parallax_over_error")
    args = p.parse_args()

    (HERE / "sphere_query.adql").write_text(build_query(args.rmax, args.max_abs_g, args.min_poe))
    print("Querying the Gaia Archive one HEALPix pixel at a time...", flush=True)
    t = fetch_by_pixel(lambda r: build_query(args.rmax, args.max_abs_g, args.min_poe, r))
    out = HERE / "sphere_gaia_raw.csv"
    t.to_pandas().to_csv(out, index=False)
    print(f"Saved {len(t)} rows to {out.name}")


if __name__ == "__main__":
    main()

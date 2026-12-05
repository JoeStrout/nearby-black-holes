"""Fetch Gaia DR4 stars in a cylinder running from the Sun to Gaia BH21.

The cylinder's axis is the line from the Sun to BH21. Each star's distance is
taken as 1000/parallax (pc). A star is kept if:
    0 < t < T_MAX              (t = distance along the axis toward BH21)
    r_perp < RADIUS            (r_perp = distance from the axis)
    parallax_over_error > MIN_POE

Writes:
    gaia_raw.csv          everything the archive returned (catalogue columns only)
    stars_sun_to_bh21.csv the same rows plus derived columns and a quality flag

Usage:  micromamba run -n gaia-bh21 python fetch_gaia.py [--radius 25] [--tmax 225]
"""
import argparse
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TAP_URL = "https://gea.esac.esa.int/tap-server/tap"

# BH21, from gaiadr4.bh_two_body_orbit (ICRS, epoch J2017.5)
BH21_SOURCE_ID = 4967649197068254080
BH21_RA, BH21_DEC = 32.148160428093256, -37.37584652952993
BH21_DIST_PC = 1000.0 / 5.019  # bias-corrected parallax from Mazeh et al. 2026

COLUMNS = """source_id, ra, dec, parallax, parallax_error, parallax_over_error,
  tentative_parallax_bias, pmra, pmra_error, pmdec, pmdec_error,
  radial_velocity, radial_velocity_error,
  phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
  ruwe, astrometric_excess_noise, ipd_frac_multi_peak, visibility_periods_used,
  unreliable_astrometry, astrometry_origin, l, b,
  teff, logg, distance_gspphot"""


def unit_vector(ra_deg, dec_deg):
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def min_parallax(radius, tmax):
    """Distances go out to sqrt(tmax^2 + radius^2), which sets the parallax floor."""
    return 1000.0 / np.hypot(tmax, radius)


def build_query(radius, tmax, min_poe, sid_range=None):
    """ADQL for the cylinder, optionally restricted to sid_lo <= source_id < sid_hi."""
    ux, uy, uz = (float(v) for v in unit_vector(BH21_RA, BH21_DEC))
    cth = (f"COS(RADIANS(dec))*COS(RADIANS(ra))*({ux!r}) "
           f"+ COS(RADIANS(dec))*SIN(RADIANS(ra))*({uy!r}) "
           f"+ SIN(RADIANS(dec))*({uz!r})")
    cut = f"parallax > {min_parallax(radius, tmax):.6f} AND parallax_over_error > {min_poe}"
    if sid_range is not None:
        cut = f"source_id >= {sid_range[0]} AND source_id < {sid_range[1]} AND " + cut
    return f"""
SELECT * FROM (
  SELECT {COLUMNS},
    1000.0/parallax AS d, {cth} AS cth
  FROM gaiadr4.gaia_source
  WHERE {cut}
) AS s
WHERE s.cth > 0 AND s.d*s.cth < {tmax}
  AND s.d*s.d*(1 - s.cth*s.cth) < {radius * radius}
"""


class JobTimedOut(Exception):
    """The archive aborted the job at its execution-time limit (60 s for anonymous users)."""


def run_job(svc, query):
    """Run one async TAP job, retrying around dropped connections."""
    import time
    import pyvo

    job = svc.submit_job(query, maxrec=10_000_000)
    job.run()
    # Poll the phase ourselves: pyvo's job.wait() gives up on phases it doesn't expect.
    start = time.time()
    phase = None
    while phase not in ("COMPLETED", "ERROR", "ABORTED"):
        if time.time() - start > 1800:
            raise TimeoutError(f"Gaia Archive job still {phase} after 30 min: {job.url}")
        time.sleep(3)
        try:
            phase = job.phase
        except pyvo.dal.DALServiceError:
            pass  # transient network error; poll again
    if phase != "COMPLETED":
        msg = ""
        try:
            job.raise_if_error()
        except pyvo.dal.DALQueryError as e:
            msg = str(e)
        if "execution time" in msg or "canceling statement" in msg:
            raise JobTimedOut(msg)
        raise RuntimeError(f"Job {job.url} ended {phase}: {msg}")
    for attempt in range(5):
        try:
            table = job.fetch_result().to_table()
            break
        except pyvo.dal.DALServiceError:
            if attempt == 4:
                raise
            time.sleep(10)
    try:
        job.delete()
    except pyvo.dal.DALServiceError:
        pass  # the archive will expire the job by itself
    return table


# A source_id encodes the source's HEALPix level-12 (nested) pixel: pixel = source_id // 2**35.
# The table is stored in source_id order, so a source_id range only reads that part of the sky.
SID_PER_L12_PIXEL = 2 ** 35


def healpix_sid_range(level, pixel):
    """source_id range [lo, hi) covering one nested HEALPix pixel at the given level."""
    n12 = 4 ** (12 - level)  # level-12 pixels per pixel at this level
    return pixel * n12 * SID_PER_L12_PIXEL, (pixel + 1) * n12 * SID_PER_L12_PIXEL


def fetch(radius, tmax, min_poe, level=1):
    """Fetch the cylinder one HEALPix pixel at a time, splitting any pixel that times out.

    Starts at HEALPix level 1 (48 pixels). A pixel that hits the archive's time limit
    is replaced by its four children at the next level.
    """
    import pyvo
    from astropy.table import vstack

    svc = pyvo.dal.TAPService(TAP_URL)
    pending = [(level, pix) for pix in range(12 * 4 ** level)]
    tables = []
    n_done = 0
    while pending:
        lev, pix = pending.pop(0)
        try:
            t = run_job(svc, build_query(radius, tmax, min_poe, healpix_sid_range(lev, pix)))
        except JobTimedOut:
            if lev >= 12:
                raise
            print(f"  level {lev} pixel {pix}: timed out, splitting into 4")
            pending[:0] = [(lev + 1, 4 * pix + k) for k in range(4)]
            continue
        n_done += 1
        print(f"  level {lev} pixel {pix}: {len(t)} rows  ({len(pending)} left)")
        if len(t):
            tables.append(t)
    return vstack(tables)


def add_derived(df):
    """Add distances, Cartesian coordinates and a quality flag."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    df["dist_pc"] = 1000.0 / df["parallax"]
    u_bh = unit_vector(BH21_RA, BH21_DEC)
    xyz = unit_vector(df["ra"].to_numpy(), df["dec"].to_numpy()) * df["dist_pc"].to_numpy()
    # ICRS Cartesian, Sun at origin (pc)
    df["x_icrs"], df["y_icrs"], df["z_icrs"] = xyz
    # Coordinates along and across the Sun->BH21 axis
    t = u_bh @ xyz
    df["t_pc"] = t
    df["r_perp_pc"] = np.sqrt(np.maximum(df["dist_pc"] ** 2 - t ** 2, 0.0))
    # Heliocentric Galactic Cartesian (X toward the Galactic centre, Z toward the north Galactic pole), pc
    c = SkyCoord(l=df["l"].to_numpy() * u.deg, b=df["b"].to_numpy() * u.deg,
                 distance=df["dist_pc"].to_numpy() * u.pc, frame="galactic")
    cart = c.cartesian
    df["x_gal"], df["y_gal"], df["z_gal"] = cart.x.value, cart.y.value, cart.z.value
    # Absolute G magnitude (no extinction correction; extinction is small this close and at high |b|)
    df["abs_g"] = df["phot_g_mean_mag"] + 5 * np.log10(df["parallax"] / 100.0)
    # Simple quality cut: well-measured parallax and a good single-star fit
    df["good"] = ((df["parallax_over_error"] > 10)
                  & (df["ruwe"] < 1.4)
                  & (~df["unreliable_astrometry"].astype(bool)))
    df["is_bh21"] = df["source_id"] == BH21_SOURCE_ID
    return df


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--radius", type=float, default=25.0, help="cylinder radius, pc")
    p.add_argument("--tmax", type=float, default=225.0, help="cylinder length, pc")
    p.add_argument("--min-poe", type=float, default=5.0, help="minimum parallax_over_error")
    p.add_argument("--refetch", action="store_true", help="ignore the cached gaia_raw.csv")
    args = p.parse_args()

    import pandas as pd

    raw_path = HERE / "gaia_raw.csv"
    # Save the query as it would be run unsliced, for reference
    query = build_query(args.radius, args.tmax, args.min_poe)
    (HERE / "query.adql").write_text(query.strip() + "\n")

    if raw_path.exists() and not args.refetch:
        print(f"Using cached {raw_path.name}; pass --refetch to query again")
        df = pd.read_csv(raw_path)
    else:
        print("Querying the Gaia Archive one HEALPix pixel at a time...")
        df = fetch(args.radius, args.tmax, args.min_poe).to_pandas()
        df = df.drop(columns=["d", "cth"])
        df.to_csv(raw_path, index=False)
        print(f"Saved {len(df)} rows to {raw_path.name}")

    df = add_derived(df)
    out = HERE / "stars_sun_to_bh21.csv"
    df.to_csv(out, index=False, float_format="%.10g")
    print(f"Wrote {len(df)} rows ({int(df['good'].sum())} flagged good) to {out.name}")
    print(f"BH21 present: {bool(df['is_bh21'].any())}")


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    main()

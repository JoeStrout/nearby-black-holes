"""Helpers for querying the Gaia Archive TAP service within its limits.

Anonymous jobs are aborted after 60 s of run time, and a cut on parallax does not
use an index, so a big query scans the whole table. These helpers run a query one HEALPix
sky pixel at a time, as a source_id range, which only reads that part of the table.
They also retry around dropped connections from the proxy.
"""
import time

import numpy as np

TAP_URL = "https://gea.esac.esa.int/tap-server/tap"

# A source_id encodes the source's HEALPix level-12 (nested) pixel: pixel = source_id // 2**35.
# The table is stored in source_id order.
SID_PER_L12_PIXEL = 2 ** 35

# Columns we usually want from gaiadr4.gaia_source
STAR_COLUMNS = """source_id, ra, dec, parallax, parallax_error, parallax_over_error,
  tentative_parallax_bias, pmra, pmra_error, pmdec, pmdec_error,
  radial_velocity, radial_velocity_error,
  phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
  ruwe, astrometric_excess_noise, ipd_frac_multi_peak, visibility_periods_used,
  unreliable_astrometry, astrometry_origin, l, b,
  teff, logg, distance_gspphot"""


def unit_vector(ra_deg, dec_deg):
    """Unit vector(s) in ICRS Cartesian coordinates; shape (3,) or (3, N)."""
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def healpix_sid_range(level, pixel):
    """source_id range [lo, hi) covering one nested HEALPix pixel at the given level."""
    n12 = 4 ** (12 - level)  # level-12 pixels per pixel at this level
    return pixel * n12 * SID_PER_L12_PIXEL, (pixel + 1) * n12 * SID_PER_L12_PIXEL


class JobTimedOut(Exception):
    """The archive aborted the job at its execution-time limit."""


def run_job(svc, query):
    """Run one async TAP job and return an astropy Table, retrying around dropped connections."""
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
        except Exception:  # dropped or truncated download (DALServiceError, ProtocolError, ...)
            if attempt == 4:
                raise
            time.sleep(10)
    try:
        job.delete()
    except pyvo.dal.DALServiceError:
        pass  # the archive will expire the job by itself
    return table


def fetch_by_pixel(build_query, level=1, verbose=True):
    """Run build_query((sid_lo, sid_hi)) once per HEALPix pixel and stack the results.

    Starts with every pixel at `level` (48 pixels at level 1). A pixel that hits the
    time limit is replaced by its four children at the next level.
    """
    import pyvo
    from astropy.table import vstack

    svc = pyvo.dal.TAPService(TAP_URL)
    pending = [(level, pix) for pix in range(12 * 4 ** level)]
    tables = []
    while pending:
        lev, pix = pending.pop(0)
        try:
            t = run_job(svc, build_query(healpix_sid_range(lev, pix)))
        except JobTimedOut:
            if lev >= 12:
                raise
            if verbose:
                print(f"  level {lev} pixel {pix}: timed out, splitting into 4", flush=True)
            pending[:0] = [(lev + 1, 4 * pix + k) for k in range(4)]
            continue
        if verbose:
            print(f"  level {lev} pixel {pix}: {len(t)} rows  ({len(pending)} left)", flush=True)
        if len(t):
            tables.append(t)
    return vstack(tables)

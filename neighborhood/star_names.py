"""Attach star names to the neighbourhood catalogue.

Sources (downloaded once into name_sources/, ~0.7 MB):
  - IAU Catalog of Star Names (WGSN), maintained by E. Mamajek: official proper names, with HIP and HD numbers.
    https://www.pas.rochester.edu/~emamajek/WGSN/IAU-CSN.txt
  - Yale Bright Star Catalogue, 5th ed. (Hoffleit & Warren 1991): Bayer and Flamsteed designations for every star
    to V = 6.5, matched by HD number.  http://tdc-www.harvard.edu/catalogs/bsc5.dat.gz

Adds columns proper_name, bayer (e.g. "α CMa", "θ¹ Eri"), flamsteed (e.g. "61 Cyg"), and fills `name` with
the best of: the existing name (Sun, black holes) > proper name > Bayer > Flamsteed.

Run standalone to update neighborhood_stars.csv in place:
  micromamba run -n gaia-bh21 python star_names.py
"""

import gzip
import re
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
SOURCE_DIR = HERE / "name_sources"
IAU_URL = "https://www.pas.rochester.edu/~emamajek/WGSN/IAU-CSN.txt"
BSC_URL = "http://tdc-www.harvard.edu/catalogs/bsc5.dat.gz"
CATALOG = HERE / "neighborhood_stars.csv"
ID_DTYPES = {"hip": "Int64", "hd": "Int64", "gaia_dr4_source_id": "Int64"}

GREEK = {"Alp": "α", "Bet": "β", "Gam": "γ", "Del": "δ", "Eps": "ε", "Zet": "ζ", "Eta": "η", "The": "θ",
         "Iot": "ι", "Kap": "κ", "Lam": "λ", "Mu": "μ", "Nu": "ν", "Xi": "ξ", "Omi": "ο", "Pi": "π",
         "Rho": "ρ", "Sig": "σ", "Tau": "τ", "Ups": "υ", "Phi": "φ", "Chi": "χ", "Psi": "ψ", "Ome": "ω"}
SUPERSCRIPT = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
NAME_COLUMNS = ["proper_name", "bayer", "flamsteed"]


def _source(url):
    SOURCE_DIR.mkdir(exist_ok=True)
    path = SOURCE_DIR / url.rsplit("/", 1)[1]
    if not path.exists():
        print(f"Downloading {url}")
        urllib.request.urlretrieve(url, path)
    return path


def _int_or_na(s):
    s = s.strip()
    return int(s) if s.isdigit() else pd.NA


def iau_names():
    """IAU proper names: DataFrame of proper_name, hip, hd (one row per named star)."""
    rows = []
    for line in _source(IAU_URL).read_text(encoding="utf-8").splitlines():
        if not line.strip() or line[0] in "#$":
            continue
        tok = line.split()
        # Columns after the free-text ones are fixed: ... HIP HD RA Dec Date [Notes].
        i = next(k for k, t in enumerate(tok) if re.fullmatch(r"\d{4}-\d\d-\d\d", t))
        rows.append(dict(proper_name=line[:18].strip(), hip=_int_or_na(tok[i - 4]), hd=_int_or_na(tok[i - 3])))
    return pd.DataFrame(rows).astype({"hip": "Int64", "hd": "Int64"})


def bsc_designations():
    """Bayer / Flamsteed designations from the Bright Star Catalogue: DataFrame of hd, bayer, flamsteed."""
    rows = []
    with gzip.open(_source(BSC_URL), "rt", encoding="latin-1") as f:
        for line in f:
            hd = _int_or_na(line[25:31])
            flam, letter, index, con = line[4:7].strip(), line[7:10].strip(), line[10].strip(), line[11:14].strip()
            if hd is pd.NA or not con:
                continue
            bayer = None
            if letter in GREEK:
                bayer = f"{GREEK[letter]}{index.translate(SUPERSCRIPT)} {con}"
            elif letter:  # rare Latin-letter Bayer designations, e.g. "A Car"
                bayer = f"{letter} {con}"
            rows.append(dict(hd=hd, bayer=bayer, flamsteed=f"{flam} {con}" if flam else None))
    df = pd.DataFrame(rows).astype({"hd": "Int64"})
    return df.dropna(subset=["bayer", "flamsteed"], how="all").drop_duplicates("hd")


def attach_names(stars):
    """Return a copy of stars with proper_name, bayer, flamsteed and an updated name column."""
    out = stars.drop(columns=[c for c in NAME_COLUMNS if c in stars.columns])
    iau = iau_names()

    # Proper names: by HIP first, then by HD for stars without a HIP match.
    by_hip = iau.dropna(subset=["hip"]).drop_duplicates("hip")[["hip", "proper_name"]]
    out = out.merge(by_hip, on="hip", how="left")
    by_hd = iau.dropna(subset=["hd"]).drop_duplicates("hd").set_index("hd")["proper_name"]
    missing = out["proper_name"].isna() & out["hd"].notna()
    out.loc[missing, "proper_name"] = out.loc[missing, "hd"].map(by_hd)

    out = out.merge(bsc_designations(), on="hd", how="left")
    for col in ID_DTYPES:
        if col in out.columns:
            out[col] = out[col].astype("Int64")

    out["name"] = (out["name"].fillna(out["proper_name"]).fillna(out["bayer"]).fillna(out["flamsteed"]))
    return out


def main():
    stars = pd.read_csv(CATALOG, dtype=ID_DTYPES, keep_default_na=True)
    n_before = len(stars)
    named = attach_names(stars)
    assert len(named) == n_before, "a name source matched one star more than once"
    # Keep the name columns right after `name`.
    cols = list(named.columns)
    for c in NAME_COLUMNS:
        cols.remove(c)
    i = cols.index("name") + 1
    named = named[cols[:i] + NAME_COLUMNS + cols[i:]]
    named.to_csv(CATALOG, index=False, float_format="%.7g")
    print(f"{named['proper_name'].notna().sum()} proper names, {named['bayer'].notna().sum()} Bayer and "
          f"{named['flamsteed'].notna().sum()} Flamsteed designations; {named['name'].notna().sum()} of "
          f"{len(named)} rows now have a name. Wrote {CATALOG.name}")


if __name__ == "__main__":
    main()

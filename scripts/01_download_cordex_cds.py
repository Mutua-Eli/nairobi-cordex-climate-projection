"""Download CORDEX AFR-44 daily data for a box around Nairobi from the Copernicus CDS.

Two regional models (RCA4, REMO) driven by MPI-ESM-LR, historical and RCP8.5,
about 420 MB in total. Needs a free CDS account, the dataset licence accepted on
the CDS website, and an API key in ~/.cdsapirc:
https://cds.climate.copernicus.eu/how-to-api

    python scripts/01_download_cordex_cds.py --dry-run   # list the requests only
    python scripts/01_download_cordex_cds.py             # download what is missing
"""

from __future__ import annotations

import argparse
import os
import shutil
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATASET = "projections-cordex-domains-single-levels"

VARIABLES = {
    "mean_precipitation_flux": "pr",
    "2m_air_temperature": "tas",
    "maximum_2m_temperature_in_the_last_24_hours": "tasmax",
    "minimum_2m_temperature_in_the_last_24_hours": "tasmin",
}
MODELS = {
    "RCA4_MPI": ("mpi_m_mpi_esm_lr", "smhi_rca4", "MPI-M-MPI-ESM-LR", "SMHI-RCA4"),
    "REMO_MPI": ("mpi_m_mpi_esm_lr", "mpi_csc_remo2009", "MPI-M-MPI-ESM-LR", "MPI-CSC-REMO2009"),
}
EXPERIMENTS = {
    "historical": ("historical", 1951, 2005),
    "rcp_8_5": ("rcp85", 2006, 2100),
}
AREA = [0.5, 35.5, -3.0, 38.0]  # north, west, south, east
MEMBER = "r1i1p1"


def build_requests() -> list[tuple[str, dict]]:
    """File stem and CDS request for every model, experiment and variable."""
    requests = []
    for gcm_id, rcm_id, gcm, rcm in MODELS.values():
        for exp_id, (exp, first, last) in EXPERIMENTS.items():
            for var_id, var in VARIABLES.items():
                stem = f"{var}_AFR-44_{gcm}_{exp}_{MEMBER}_{rcm}_v1_day_{first}0101-{last}1231"
                requests.append(
                    (
                        stem,
                        {
                            "domain": "africa",
                            "experiment": exp_id,
                            "horizontal_resolution": "0_44_degree_x_0_44_degree",
                            "temporal_resolution": "daily_mean",
                            "variable": var_id,
                            "gcm_model": gcm_id,
                            "rcm_model": rcm_id,
                            "ensemble_member": MEMBER,
                            "year": [str(y) for y in range(first, last + 1)],
                            "month": [f"{m:02d}" for m in range(1, 13)],
                            "area": AREA,
                        },
                    )
                )
    return requests


def unpack(download: Path, stem: str, out: Path) -> None:
    """Store a finished download, which the CDS delivers as NetCDF or as a zip of NetCDFs."""
    if not zipfile.is_zipfile(download):
        download.rename(out / f"{stem}.nc")
        return
    with zipfile.ZipFile(download) as archive:
        members = sorted(n for n in archive.namelist() if n.endswith(".nc"))
        for i, name in enumerate(members, start=1):
            suffix = "" if len(members) == 1 else f"_part{i:02d}"
            with archive.open(name) as src, open(out / f"{stem}{suffix}.nc", "wb") as dst:
                shutil.copyfileobj(src, dst)
    download.unlink()


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    default = Path(os.environ.get("CORDEX_RAW", ROOT / "data" / "raw"))
    parser.add_argument("--out", type=Path, default=default, help="target folder")
    parser.add_argument("--dry-run", action="store_true", help="list the requests and stop")
    args = parser.parse_args()

    missing = [(s, r) for s, r in build_requests() if not list(args.out.glob(s + "*.nc"))]
    print(f"{len(missing)} of {len(build_requests())} files missing in {args.out}")
    if args.dry_run:
        for stem, _ in missing:
            print("  ", stem + ".nc")
        return 0
    if not missing:
        return 0

    import cdsapi  # imported late so that --dry-run works without it

    args.out.mkdir(parents=True, exist_ok=True)
    client = cdsapi.Client()
    failed = []
    for stem, request in missing:
        print("Requesting", stem)
        tmp = args.out / f"_download_{stem}"
        try:
            client.retrieve(DATASET, request).download(str(tmp))
            unpack(tmp, stem, args.out)
        except Exception as error:  # keep going: the other files are independent
            print("  FAILED:", error)
            failed.append(stem)
    if failed:
        print("Failed requests (rebuild them in the CDS web form to see why):", *failed, sep="\n  ")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())

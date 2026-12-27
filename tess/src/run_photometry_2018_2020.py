#!/usr/bin/env python3
"""Run the Phase 2 difference-photometry pipeline on the 2018-2020 matches.

SN 2020ftl (Sector 23) is on silicon and was already analysed by
Fausnaugh et al. 2023 and posted on MIT TessTransients. We still run our
pipeline as an independent check.

SN 2018htt (Sector 4) is not run: the TESScut stamp shows the target
pixel is in the zero-filled region beyond the science CCD edge, and
tess-point does not place it on Sector 4 silicon.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_photometry as rp

ROOT = Path(__file__).resolve().parents[1]


def main():
    cat = pd.read_csv(ROOT / "data" / "snia_catalog_2018_2020.csv").set_index("iau_name")
    rows = []
    for name, sectors in {"SN 2020ftl": [23]}.items():
        results = rp.run_target(name, sectors, cat.loc[name])
        for r in results:
            if r is None:
                rows.append({"name": name, "sector": None, "error": "cutout missing"})
                continue
            if "error" in r:
                rows.append({"name": name, "sector": r["sector"], "error": r["error"]})
                continue
            vet = rp.vet_early(r, cat.loc[name])
            rp.save_lightcurves(r)
            p1, p2 = rp.plot_target(r, cat.loc[name])
            fit = r.get("fit")
            row = {
                "name": name, "sector": r["sector"], "camera": r["camera"], "ccd": r["ccd"],
                "sn_type": cat.loc[name].sn_type,
                "dist_mpc": cat.loc[name].dist_mpc, "dist_mod": cat.loc[name].dist_mod,
                "av_mw": cat.loc[name].av_mw, "disc_mjd": cat.loc[name].disc_mjd,
                "sector_start": r["sector_start"], "sector_end": r["sector_end"],
                "n_cadences": r["n_cadences"], "n_good": r["n_good"],
                "n_quality_bad": r["n_quality_bad"], "n_scattered": r["n_scattered"],
                "n_align_stars": r["n_align_stars"],
                "ref_note": r["refnote"], "t_ref": r["t_ref"],
                "star_delta": r["star_delta"], "star_delta_sig": r["star_delta_sig"],
                "n_star_cal": len(r["star_table"]), "flux_scale": r["scale"],
                "rise_detected": r["rise_detected"], "rise_note": r["rise_note"],
                "fit_t_fl": fit["t_fl"] if fit else np.nan,
                "fit_t_fl_err": fit["t_fl_err"] if fit else np.nan,
                "fit_alpha": fit["alpha"] if fit else np.nan,
                "fit_alpha_err": fit["alpha_err"] if fit else np.nan,
                "fit_A": fit["A"] if fit else np.nan,
                "fit_range": f"{fit['fit_start']:.2f}-{fit['fit_end']:.2f}" if fit else "",
                "plot_lc": p1, "plot_stamps": p2,
                "literature": "Fausnaugh et al. 2023 (ApJ 956, 108), Appendix D false-positive companion candidate; MIT TessTransients sector 23",
            }
            for h in rp.BIN_HOURS:
                st = r["stats"][h]
                row[f"base_offset_{h}h"] = st["offset"]
                row[f"base_sigma_mad_{h}h"] = st["sigma_mad"]
                row[f"base_sigma_rms_{h}h"] = st["sigma_rms"]
                row[f"base_sigma_emp_{h}h"] = st["sigma_emp"]
                row[f"base_n_{h}h"] = st["n"]
                row[f"base_range_{h}h"] = f"{st['start']:.3f}-{st['end']:.3f}"
            row.update(vet)
            rows.append(row)
            print("saved", name, r["sector"], flush=True)
    rows.append({
        "name": "SN 2018htt", "sector": 4, "camera": 2, "ccd": 3,
        "sn_type": "SN Ia", "dist_mpc": float(cat.loc["SN 2018htt"].dist_mpc),
        "dist_mod": float(cat.loc["SN 2018htt"].dist_mod),
        "av_mw": float(cat.loc["SN 2018htt"].av_mw),
        "disc_mjd": float(cat.loc["SN 2018htt"].disc_mjd),
        "error": "off science silicon: target pixel column ~20 of the 41 px cutout lies in the zero-filled region (science columns end at cutout column 12); tess-point does not list sector 4",
        "literature": "not found in Fausnaugh et al. 2021, Fausnaugh et al. 2023 sample, or MIT TessTransients sector 4",
    })
    df = pd.DataFrame(rows)
    out = ROOT / "results" / "photometry_summary_2018_2020.csv"
    df.to_csv(out, index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()

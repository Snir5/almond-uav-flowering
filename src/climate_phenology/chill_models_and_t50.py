"""Chilling models and bloom timing (paper 3.5, Fig. 9b and Table S7).

1. From the station 10-min temperature (config.STATION_DIR/<season>.csv, available on request), hourly means are
   accumulated from 15 October of the previous year to a common 28 February cut-off with three chilling models:
   Chill Hours (0 to 7.2 C), Utah Chill Units and Chill Portions (Dynamic Model, Fishman et al., 1987).
   Without the station files the distributed values in data/climate_seasonal.csv are used
   (columns CP_15Oct_28Feb, Chill_Hours_15Oct_28Feb, Utah_CU_15Oct_28Feb).
2. From the cultivar-season t50 table (config.T50_CSV, derived from the growers' phenology survey, available on request):
   t50 against GDD 1 Jan to 28 Feb and against Chill Portions (n = 10 cultivar-seasons), and each chilling model against
   the season t50 of cultivars 53 and UEF (mean of the two where both were scored, rounded to 0.1 d; n = 4 seasons).
All n = 4 associations are descriptive only.
Output: OUTPUT_ROOT/climate/chill_models_and_t50.json
"""
import csv
import json
import math
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config  # noqa: E402

SEASONS = list(config.SEASONS)


def load_hourly(path):
    """10-min station export (Hebrew headers; temperature in the 4th column) -> sorted hourly means."""
    buckets = {}
    for r in csv.reader(open(path, encoding="utf-8-sig")):
        if len(r) < 4 or not r[1]:
            continue
        try:
            dt = datetime.strptime(r[1].strip(), "%d/%m/%Y %H:%M")
            t = float(r[3])
        except ValueError:
            continue
        buckets.setdefault(dt.replace(minute=0), []).append(t)
    return sorted((k, float(np.mean(v))) for k, v in buckets.items())


def chill_hours(hrs):
    return sum(1 for _, t in hrs if 0.0 <= t <= 7.2)


def utah_units(hrs):
    def cu(t):
        if t <= 1.4: return 0.0
        if t <= 2.4: return 0.5
        if t <= 9.1: return 1.0
        if t <= 12.4: return 0.5
        if t <= 15.9: return 0.0
        if t <= 18.0: return -0.5
        return -1.0
    return sum(cu(t) for _, t in hrs)


def chill_portions(hrs):
    """Dynamic Model (Fishman et al., 1987), hourly, standard constants."""
    e0, e1, a0, a1, slp, tetmlt = 4153.5, 12888.8, 139500.0, 2.567e18, 1.6, 277.0
    aa = a0 / a1; ee = e1 - e0; inter = 0.0; cp = 0.0
    for _, t in hrs:
        tk = t + 273.0
        sr = math.exp(slp * tetmlt * (tk - tetmlt) / tk); xi = sr / (1 + sr)
        xs = aa * math.exp(ee / tk); ak1 = a1 * math.exp(-e1 / tk)
        x = xs - (xs - inter) * math.exp(-ak1)
        if x >= 1.0:
            delt = x * xi; inter = x - delt; cp += delt
        else:
            inter = x
    return cp


def chill_table():
    rows = []
    if all((config.STATION_DIR / f"{y}.csv").exists() for y in SEASONS):
        for y in SEASONS:
            hrs = [(d, t) for d, t in load_hourly(config.STATION_DIR / f"{y}.csv")
                   if datetime(y - 1, 10, 15) <= d <= datetime(y, 2, 28, 23, 0)]
            rows.append({"season": y, "CP": round(chill_portions(hrs), 2), "CH": chill_hours(hrs),
                         "Utah": utah_units(hrs)})
        source = "station"
    else:
        cs = pd.read_csv(config.DATA_ROOT / "climate_seasonal.csv")
        for r in cs.itertuples():
            rows.append({"season": int(r.season), "CP": float(r.CP_15Oct_28Feb), "CH": int(r.Chill_Hours_15Oct_28Feb),
                         "Utah": float(r.Utah_CU_15Oct_28Feb)})
        source = "data/climate_seasonal.csv"
    return pd.DataFrame(rows), source


def r_p(x, y):
    r, p = stats.pearsonr(np.asarray(x, float), np.asarray(y, float))
    return {"r": round(float(r), 3), "p": round(float(p), 3), "n": len(x)}


def main():
    chill, source = chill_table()
    out = {"chill_models_15Oct_28Feb": chill.to_dict("records"), "chill_source": source}
    if Path(config.T50_CSV).exists():
        tc = pd.read_csv(config.T50_CSV, dtype={"cultivar": str})
        out["t50_vs_GDD_JanFeb"] = r_p(tc.GDD_JanFeb, tc.t50_doy)
        out["t50_vs_Chill_Portions"] = r_p(tc.Chill_Portions, tc.t50_doy)
        sub = tc[tc.cultivar.isin(["53", "UEF"])]
        season_t50 = sub.groupby("year").t50_doy.mean().round(1)
        m = chill.set_index("season").loc[season_t50.index]
        out["season_t50_53_UEF"] = {int(k): float(v) for k, v in season_t50.items()}
        out["chill_model_vs_season_t50"] = {k: r_p(m[k], season_t50.values) for k in ("CP", "Utah", "CH")}
    else:
        out["note"] = f"t50 table not found at {config.T50_CSV}; only the chilling models were computed."
    path = config.out_dir("climate") / "chill_models_and_t50.json"
    json.dump(out, open(path, "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()

"""
assign_cultivar.py. Cultivar and planting row (Row_2023) for every tree zone of the extraction master (paper 2.6.3).
Cultivar is a property of the planting row; the documented row labels (orchard planting records) are read from
RESTRICTED_ROOT/cultivar_row_labels.csv (Tree_ID, cultivar, Row_2023); every row holds a single cultivar.
Rule A (used): a zone without a label gets the row whose centre line (in the row-normal
coordinate b = Y + 0.2332 X, the row tilt of the orchard grid) is nearest, if it lies within
2.0 m of it and that row is already labelled; it then takes that row's cultivar.
Rule B (NOT used, reported only): rows south of row 34 are not labelled anywhere; the
six-row planting pattern (53, UEF, UEF, 54, UEF, UEF) would imply a cultivar, but that is an
extrapolation, so those zones are left without a cultivar and excluded from cultivar analyses.
Writes OUTPUT_ROOT/tree_zones/cultivar_assignment.csv and .json.
"""
import os, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config
import numpy as np, pandas as pd
OUT = str(config.out_dir("tree_zones"))
d = pd.read_excel(config.OUTPUT_ROOT / "ebi" / "ref2024" / "Master_Trees_Time_Series_Plot1_ref2024.xlsx")
bk = pd.read_csv(config.RESTRICTED_ROOT / "cultivar_row_labels.csv")
bk["Zone_Value"] = bk.Tree_ID.str[5:].astype(int); bk["cultivar"] = bk.cultivar.astype(str)
m = d.merge(bk[["Zone_Value", "cultivar", "Row_2023"]], on="Zone_Value", how="left")
m["b"] = m.y_local + 0.2332 * m.x_local
row_cult = bk.groupby("Row_2023").cultivar.agg(lambda s: s.mode().iloc[0])
lab = m[m.Row_2023.notna()]
# row centres: robust linear fit b = a + s*row over labelled rows 35-76
g = lab.groupby("Row_2023").b.median()
fit = np.polyfit(g.index[(g.index >= 35) & (g.index <= 76)], g[(g.index >= 35) & (g.index <= 76)], 1)
centre = {r: (g[r] if r in g.index and lab.Row_2023.eq(r).sum() >= 10 else np.polyval(fit, r)) for r in range(20, 90)}
rule = pd.Series("backup", index=m.index); rule[m.Row_2023.isna()] = "none"
patt = {1: "53", 4: "54"}
ruleB = []
for i in m.index[m.Row_2023.isna()]:
    bb = m.at[i, "b"]
    r = min(centre, key=lambda k: abs(centre[k] - bb)); dist = abs(centre[r] - bb)
    if r in row_cult.index and dist <= 2.0:
        m.at[i, "Row_2023"] = r; m.at[i, "cultivar"] = row_cult[r]; rule[i] = "A_labelled_row"
    else:
        ruleB.append(dict(Zone_Value=int(m.at[i, "Zone_Value"]), nearest_row=r, dist_m=round(dist, 2),
                          pattern_cultivar=patt.get(r % 6, "UEF")))
m["cultivar_rule"] = rule
m = m.drop(columns="b")
m.to_csv(f"{OUT}/cultivar_assignment.csv", index=False,
         columns=["Zone_Value", "Tree_ID", "Row_2023", "cultivar", "cultivar_rule"])
rb = pd.DataFrame(ruleB); rb.to_csv(f"{OUT}/cultivar_unassigned.csv", index=False)
summ = {"zones": len(m), "from_backup": int((rule == "backup").sum()),
        "ruleA_assigned": int((rule == "A_labelled_row").sum()),
        "ruleA_by_cultivar": m[rule == "A_labelled_row"].cultivar.value_counts().to_dict(),
        "unassigned": len(rb),
        "unassigned_rows": rb.nearest_row.value_counts().sort_index().to_dict() if len(rb) else {},
        "unassigned_pattern_cultivar_if_extrapolated": rb.pattern_cultivar.value_counts().to_dict() if len(rb) else {},
        "row_fit_spacing_m": round(float(fit[0]), 3)}
json.dump(summ, open(f"{OUT}/cultivar_assignment.json", "w"), indent=1, default=int)
print(json.dumps(summ, indent=1, default=int))

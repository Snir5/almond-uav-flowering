"""Compare the recomputed statistics with the values printed in the paper (Tables 7 and 8, Sections 3.2 to 3.5,
Supplementary Tables S5 and S7). A value passes when it equals the printed value at the printed precision.
Run after src/analysis/paper_stats.py and src/analysis/rtk_stats_from_distances.py (and, if the restricted inputs are
available, figS5_survey_2021.py, growers_survey_vs_ebi.py, reference_year_stability.py).
Usage: python tests/verify_paper_numbers.py"""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

OUT = config.OUTPUT_ROOT
S = json.load(open(OUT / "stats" / "paper_stats.json"))
checks = []  # (where, key or callable, printed value, decimals)
Y = (2021, 2022, 2023, 2024)
T7 = {2021: ((0.496, .062), (.608, .062), (.718, .063), .106, .086, .062, .659, 1312.6),
      2022: ((.506, .071), (.604, .057), (.618, .051), .082, .050, .066, .365, 388.7),
      2023: ((.547, .048), (.507, .042), (.595, .049), .053, .025, .047, .226, 195.9),
      2024: ((.552, .051), (.550, .030), (.541, .038), .047, .004, .046, .008, 5.3)}
for y, (u, c53, c54, osd, bsd, wsd, eta, F) in T7.items():
    for c, (m, sd) in zip(("UEF", "53", "54"), (u, c53, c54)):
        checks += [(f"Table 7 {y} {c} mean", f"T7_mean_{c}_{y}", m, 3), (f"Table 7 {y} {c} SD", f"T7_SD_{c}_{y}", sd, 3)]
    checks += [(f"Table 7 {y} orchard SD", f"T7_orchard_SD_{y}", osd, 3), (f"Table 7 {y} between SD", f"T7_between_SD_{y}", bsd, 3),
               (f"Table 7 {y} within SD", f"T7_within_SD_{y}", wsd, 3), (f"Table 7 {y} eta2", f"T7_eta2_{y}", eta, 3), (f"Table 7 {y} F", f"T7_F_{y}", F, 1)]
for y, raw, res in zip(Y, (.118, .144, .348, .195), (.33, .27, .34, .19)):
    checks += [(f"Table 8 {y} raw Moran", f"T8_moran_raw_{y}", raw, 3), (f"Table 8 {y} p", f"T8_moran_raw_p_{y}", .001, 3),
               (f"Table 8 {y} residual Moran", f"T8_moran_resid_{y}", res, 2), (f"Table 8 {y} residual p", f"T8_moran_resid_p_{y}", .001, 3)]
checks += [("2.2 trees analysed", "n_trees_any_season", 1363, 0), ("2.2 UEF n", "n_trees_UEF", 909, 0), ("2.2 cultivar 53 n", "n_trees_53", 215, 0),
           ("2.2 cultivar 54 n", "n_trees_54", 239, 0), ("2.6.3 zones in plot", "n_zones", 1376, 0), ("3.2 zones without canopy", "n_zones_no_canopy_any_season", 13, 0),
           ("3.3 split-plot n", "splitplot_n_complete", 1331, 0), ("3.3 split-plot cultivar F", "splitplot_between_F", 573.7, 1),
           ("3.3 split-plot season F", "splitplot_within_F", 16.2, 1), ("3.3 split-plot interaction F", "splitplot_interaction_F", 613.4, 1),
           ("3.3 split-plot interaction eta2", "splitplot_interaction_eta2", .246, 3), ("3.3 paired t 2021-22", "paired_t_2021_2022", 5.86, 2),
           ("3.3 paired t 2022-23", "paired_t_2022_2023", -3.30, 2), ("3.3 paired t 2023-24", "paired_t_2023_2024", -0.49, 2),
           ("3.3 paired p 2023-24", "paired_t_p_2023_2024", .62, 2), ("3.3 rho 2021-22", "spearman_2021_2022", .78, 2),
           ("3.3 rho 2022-23", "spearman_2022_2023", .15, 2), ("3.3 rho 2023-24", "spearman_2023_2024", .16, 2),
           ("3.3 bright tail 54 2021 (%)", "bright065_54_2021", 93, 0), ("3.3 bright tail 53 2021 (%)", "bright065_53_2021", 24, 0),
           ("3.3 NGRDI share 2021 (%)", lambda s: 100 * s["NGRDI_eta2_2021"], 7.0, 1), ("3.3 NGRDI share 2024 (%)", lambda s: 100 * s["NGRDI_eta2_2024"], 35.2, 1),
           ("3.3 EBI share 2021 (%)", lambda s: 100 * s["T7_eta2_2021"], 65.9, 1), ("3.3 EBI share 2024 (%)", lambda s: 100 * s["T7_eta2_2024"], 0.8, 1),
           ("3.5 r CP cultivar 54", "r_cultivar_mean_vs_CP_54", .19, 2), ("3.5 r CP UEF", "r_cultivar_mean_vs_CP_UEF", -.43, 2),
           ("3.5 r CP cultivar 53", "r_cultivar_mean_vs_CP_53", .22, 2), ("3.5 orchard-mean range", "orchard_mean_range", .011, 3)]
for y, m in zip(Y, (.552, .541, .549, .550)): checks.append((f"Table S5/S7 {y} orchard mean", f"T7_orchard_mean_{y}", m, 3))
for y, m, e, mo in zip(Y, (.521, .379, .554, .550), (.659, .369, .226, .008), (.330, .265, .335, .193)):
    checks += [(f"Table S5 {y} within-season mean", f"S5_within_matched_mean_{y}", m, 3), (f"Table S5 {y} within-season eta2", f"S5_within_matched_eta2_{y}", e, 3),
               (f"Table S5 {y} within-season Moran", f"S5_within_matched_moran_resid_{y}", mo, 3), (f"Table S5 {y} 2024-ref Moran", f"T8_moran_resid_{y}", (.331, .265, .335, .193)[Y.index(y)], 3)]
for k, v in (("CP_1Nov_acq", -.84), ("CP_15Oct_28Feb", -.93), ("Late_chill_JanFeb", -.79), ("GDD_Feb", .44), ("GDD_JanFeb", .92), ("Chill_Hours_15Oct_28Feb", -.66),
             ("Utah_CU_15Oct_28Feb", -.89), ("DTR_Feb", .49), ("Heat_Feb", .40), ("Rain_Feb", .59), ("MaxDry_Feb", .52), ("HighWind_Feb", .29)):
    checks.append((f"Table S7 r {k}", f"S7_r_{k}", v, 2))
rtk_f = OUT / "rtk" / "rtk_stats_from_distances.json"
if rtk_f.exists():
    rt = json.load(open(rtk_f)); r8, r3 = rt["match_8m"], rt["match_3m"]
    checks += [("3.2 RTK matched", lambda s: r8["n_matched"], 161, 0), ("3.2 RTK RMSE", lambda s: r8["rmse_m"], 1.26, 2),
               ("3.2 RTK CI low", lambda s: r8["rmse_ci95_m"][0], .90, 2), ("3.2 RTK CI high", lambda s: r8["rmse_ci95_m"][1], 1.63, 2),
               ("3.2 RTK median", lambda s: r8["median_m"], .61, 2), ("3.2 RTK max", lambda s: r8["max_m"], 6.84, 2),
               ("3.2 RTK 3 m matched", lambda s: r3["n_matched"], 157, 0), ("3.2 RTK 3 m RMSE", lambda s: r3["rmse_m"], .84, 2),
               ("3.2 RTK 3 m CI low", lambda s: r3["rmse_ci95_m"][0], .75, 2), ("3.2 RTK 3 m CI high", lambda s: r3["rmse_ci95_m"][1], .93, 2)]
for name, (key, printed, dec) in {"figS5": ("figS5_survey_2021.json", -0.80, 2), "growers": ("growers_survey_vs_ebi.json", 0.10, 2)}.items():
    f = OUT / "stats" / key
    if f.exists():
        checks.append((f"3.5 {name} r", lambda s, f=f: json.load(open(f))["r"], printed, dec))
n_fail = 0
for where, key, printed, dec in checks:
    v = key(S) if callable(key) else S[key]
    ok = round(float(v), dec) == round(float(printed), dec) if dec else round(float(v)) == round(float(printed))
    n_fail += not ok
    print(f"{'OK  ' if ok else 'DIFF'} {where:42s} printed {printed!s:>8}  recomputed {v}")
print(f"\n{len(checks) - n_fail} of {len(checks)} values match the paper at printed precision; {n_fail} differ.")

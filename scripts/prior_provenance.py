"""Count which prior ranges rest on a value read in a source and which are author estimates; write docs/PRIORS.md.
A row counts as 'checked' only when its origin tag says a value from a paper (read method FULL or ABSTRACT) lies inside the
range; this shows the range is not contradicted, NOT that the range was derived from data. Everything else is an assumption."""
import json
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]; P = ROOT / "data" / "priors"
det = pd.read_csv(P / "detergents.csv"); beta = pd.read_csv(P / "beta_classes.csv")
mem = pd.read_csv(P / "membrane_priors.csv"); asy = pd.read_csv(P / "assay_priors.csv")
chk_path = P / "sourced_checks.csv"
chk = pd.read_csv(chk_path) if chk_path.exists() else pd.DataFrame(columns=["parameter", "detergent", "value", "unit", "conditions", "source", "read_method", "quote"])
tagged = lambda s: s.astype(str).str.contains("FULL-read|ABSTRACT-read|read FULL|read ABSTRACT", regex=True)
n_det_groups = 9    # CMC, salt slope, CMC temperature slope, Rsat, Rsol, aggregation number, resistance exponent rho, C_denature, steric
rows = [("detergent parameters (per-detergent ranges)", len(det) * n_det_groups, int(tagged(det.origin).sum()), "CMC only"),
        ("mixing interaction beta (per class pair)", len(beta), int(tagged(beta.origin).sum()), "quoted second-hand"),
        ("membrane / capsid / sink parameters", len(mem), int(tagged(mem.origin).sum()), ""),
        ("assay assumptions (sinks, densities, red-cell lipid)", len(asy), int(tagged(asy.origin).sum()), "")]
# CMC checks read later in open full text: add detergents whose read value lies inside the range and were not already tagged
idmap = {"SDS": "sds", "CHAPS": "chaps", "Triton X-100": "triton", "Tween 20 (PS20)": "tween20", "Tween 80 (PS80)": "tween80"}
already = set(det[tagged(det.origin)].id)
new_in = {idmap[r.detergent] for _, r in chk.iterrows() if r.parameter == "CMC" and str(r.within_assumed_range) == "True" and r.detergent in idmap} - already
rows[0] = (rows[0][0], rows[0][1], rows[0][2] + len(new_in), "CMC only (origin-tagged + newly checked: %s)" % ", ".join(sorted(new_in)))
tot = sum(r[1] for r in rows); chk_n = sum(r[2] for r in rows)
lines = ["# PRIORS: what is sourced and what is an author estimate", "",
         "Every parameter range the Monte Carlo draws from is an **author-estimated prior range** unless a row below says a value from a paper lies inside it.",
         "A range 'checked' against a paper is not contradicted by it; it was still chosen by the author, not derived from data. These are assumptions, not literature ranges.", "",
         "| group | ranges | carry a note that a paper value lies inside (older notes, not all re-verified) | note |", "|---|---|---|---|"]
for g, n, k, note in rows: lines.append(f"| {g} | {n} | {k} | {note} |")
chk_cmc = chk[chk.parameter == "CMC"]
shaky = chk_cmc[(chk_cmc.conditions.astype(str) + " " + chk_cmc.note.astype(str)).str.contains("order of text")]
circ = chk_cmc[chk_cmc.note.astype(str).str.contains("equals the assumed range")]
inside = chk_cmc[chk_cmc.within_assumed_range.astype(str) == "True"]
solid = sorted(set(inside.drop(shaky.index).drop(circ.index, errors="ignore").detergent))
outside = chk_cmc[chk_cmc.within_assumed_range.astype(str) == "False"]
out_txt = ", ".join(f"{r.detergent} {r.value} mM" for _, r in outside.iterrows())
CLAIM = (f"{len(solid)} of {tot} ranges ({' and '.join(solid)} CMC) contain a value we read in an open paper; a third (Triton X-100 CMC) contains one only under an uncertain passage assignment; "
         f"{len(outside)} other paper values lie outside the assumed ranges ({out_txt}). The remaining ranges are assumptions; {chk_n} carry an older, not re-verified origin note.")
lines += [f"| **total** | **{tot}** | **{chk_n}** | |", "", f"**What the checks table below supports:** {CLAIM}", ""]
if len(chk):
    lines += ["## Values read in open full text (Europe PMC open-access only) and compared with the ranges", "", "Read method for all rows: UNVERIFIED-FULL (open-access XML via Europe PMC, read by a sub-agent; the author did not re-read each passage; licence text not checked). Three CMC values (Triton X-100 0.16 mM, Tween 20 0.030 mM, Tween 80 0.022 mM) lie **outside** the assumed ranges; the ranges were not changed in this pass. Not found by Europe PMC open-access queries: Rsat/Rsol effective ratios (any detergent), beta for SDS/Triton and Triton/Tween, hemolysis HC50 for Triton or SDS, CMC for NP-40, digitonin, sarkosyl, deoxycholate (a different paper was already tagged), octyl glucoside.", "",
              "| parameter | detergent | value | unit | conditions | source | inside assumed range? | note |", "|---|---|---|---|---|---|---|---|"]
    for _, r in chk.iterrows():
        lines.append(f"| {r.parameter} | {r.detergent} | {r.value} | {r.unit} | {r.conditions} | {r.source} | {r.within_assumed_range} | {r.note} |")
    lines.append("")
lines += ["## Other hard-coded or assumed numbers", "", "`data/priors/assay_priors.csv` holds the matrix sink ranges, the red-cell lipid load and the density conversions. The serum sink was chosen near the serum rows it is then fitted to (circular).", ""]
(ROOT / "docs" / "PRIORS.md").write_text("\n".join(lines), encoding="utf8")
json.dump({"total_ranges": tot, "ranges_with_older_origin_note": chk_n, "ranges_with_verified_paper_value_inside": len(solid), "ranges_with_uncertain_paper_value_inside": int(shaky.detergent.nunique()), "paper_values_outside": int(len(outside)), "claim": CLAIM, "checks_in_sourced_checks_csv": int(len(chk))}, open(ROOT / "results" / "prior_provenance.json", "w"), indent=1)
print(tot, chk_n, len(chk))

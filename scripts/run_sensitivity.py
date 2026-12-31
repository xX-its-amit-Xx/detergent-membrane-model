"""Global sensitivity (Sobol first-order and total indices) of the success margin min(lysis, preservation),
for the best single detergent and the best mixtures from the Monte Carlo search. Uses ALL prior-range
parameters of the detergents in the mixture plus the membrane parameters, varied together."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from detmem.params import DET_IDS, param_labels
from detmem.sensitivity import model_fn_factory, sobol_indices, spearman_scan

scen = sys.argv[1] if len(sys.argv) > 1 else "influenza_25C"
T = {"influenza_25C": 25.0, "influenza_4C": 4.0, "influenza_37C": 37.0}[scen]
s = pd.read_csv(ROOT / "results" / "work" / f"search_{scen}.csv")
s = s[s.param_set == "prior"]
picks = {}
single = s[s.n_components == 1].sort_values("p_success", ascending=False).iloc[0]
picks["best single"] = single
picks["best mixture (prior MC)"] = s[s.n_components > 1].sort_values("p_success", ascending=False).iloc[0]
picks["best worst-case margin"] = s.sort_values("margin_p10", ascending=False).iloc[0]
out = []
for tag, r in picks.items():
    frac = np.array([r["f_" + d] for d in DET_IDS]); used = [d for d in DET_IDS if r["f_" + d] > 0]
    ids = used
    f = model_fn_factory(ids, frac[[DET_IDS.index(d) for d in ids]], r.total_mM, T, 0.15,
                         lambda res: np.minimum(res["host_lysis"], res["preserve_enveloped"]))
    d = len(param_labels(ids))
    S1, ST, var = sobol_indices(f, d, n_base=1024, seed=7)
    rho = spearman_scan(f, d, n=4000)
    labs = param_labels(ids)
    for l, a, b, c in zip(labs, S1, ST, rho):
        out.append({"case": tag, "mixture": r.mixture, "total_mM": r.total_mM, "parameter": l, "S1": a, "ST": b, "spearman": c, "output_variance": var})
    print(tag, r.mixture, r.total_mM, "d=", d, flush=True)
df = pd.DataFrame(out)
df.round(4).to_csv(ROOT / "results" / "work" / f"sobol_{scen}.csv", index=False)
def fam(p): return p.split("[")[0]
g = df.assign(family=df.parameter.map(fam)).groupby(["case", "family"])[["S1", "ST"]].sum().reset_index()
g.round(3).to_csv(ROOT / "results" / "tables" / f"sobol_family_{scen}.csv", index=False)
print(g.sort_values(["case", "ST"], ascending=[True, False]).groupby("case").head(6).to_string())

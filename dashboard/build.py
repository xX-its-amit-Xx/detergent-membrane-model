"""Build dashboard/index.html (self-contained; works from file:// and Cloudflare Pages). All numbers come from results/.
Also runs the crawler check (unresolved / unreachable / dead-end terms must all be 0). python dashboard/build.py"""
import json, re, shutil, sys, datetime
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from glossary import T
OUT = ROOT / "dashboard"; R = ROOT / "results"; TB = R / "tables"
(OUT / "figures").mkdir(exist_ok=True)
for f in (R / "figures").glob("*.png"):
    try:   # dashboard copies are palette-quantised to cut page weight; results/figures keeps the originals
        from PIL import Image
        Image.open(f).convert("RGB").quantize(colors=96, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE).save(OUT / "figures" / f.name, optimize=True)
    except Exception:
        shutil.copy(f, OUT / "figures" / f.name)
UPDATED = datetime.date.today().isoformat()

hl = json.load(open(R / "headline_fresh_draws.json"))   # model-level only; held-out numbers come from headline_robustness.json (same as headline.json)
rv = pd.read_csv(R / "work" / "revalidated_winners.csv")   # regenerable intermediate (gitignored); only class labels reach the page
v1 = pd.read_csv(TB / "V1_welch_calibration.csv"); v2 = pd.read_csv(TB / "V2_patterson_holdout.csv"); v3 = pd.read_csv(TB / "V3_hemolysis_onset.csv")
sob = pd.read_csv(TB / "sobol_family_influenza_25C.csv")
u1 = pd.read_csv(TB / "U1_sds_nonionic_rescue.csv"); u2 = pd.read_csv(TB / "U2_lipid_load_optimum.csv"); u3 = pd.read_csv(TB / "U3_kappa_ratio.csv")
grid = json.load(open(R / "explorer_grid.json"))
def _q(x): return [_q(i) for i in x] if isinstance(x, list) else int(round(x * 100))
for _s in grid['data']:
    for _T in grid['data'][_s]: grid['data'][_s][_T] = _q(grid['data'][_s][_T])   # percent integers: smaller page; JS divides by 100
rb = json.load(open(R / "headline_robustness.json")); ci = json.load(open(R / "calibration_informativeness.json"))
pp = json.load(open(R / "prior_provenance.json"))
r1 = pd.read_csv(TB / "R1_headline_prior_sensitivity.csv"); v1b = pd.read_csv(TB / "V1b_calibration_informativeness.csv")
v2b = pd.read_csv(TB / "V2b_patterson_leave_one_detergent_out.csv")
RI, RH = rb["influenza_25C"], rb["hiv_vs_wholecell_25C"]

def best(sc, ps): return hl[f"{sc}|{ps}"]
b_flu = best("influenza_25C", "calibrated"); b_flu_p = best("influenza_25C", "prior"); b_hiv = best("hiv_vs_wholecell_25C", "prior")
b_cap = best("capsid_only_25C", "calibrated"); b_n1 = best("no_enrichment_nu1_25C", "calibrated")
pct = lambda x: f"{100*x:.0f} %"
PRIORLINE = f"only {pp['ranges_with_verified_paper_value_inside']} of {pp['total_ranges']} ranges contain a value we read in a paper without caveat, and {pp['paper_values_outside']} paper values lie outside"

def link(text):
    def sub(m):
        k = m.group(1)
        if k not in T: return m.group(0)
        lab = m.group(2) or T[k][0]
        return f'<a class="t" href="#t-{k}" data-t="{k}">{lab}</a>'
    return re.sub(r"\[\[(\w+)(?:\|([^\]]+))?\]\]", sub, text)


# ------------------------------------------------------------------ auto-link short forms to glossary cards
ACR = {"SDS": "sds", "HIV": "hiv", "SARS": "sars", "SARS-CoV-2": "sars", "MDCK": "mdck", "PMC": "pmc", "PMC7587104": "pmc", "AAV": "aav", "CHAPS": "chaps", "CSV": "csv", "NCBI": "ncbi",
       "PNAS": "pnas", "OSF": "osf", "HC50": "hc50", "HSV": "hsv", "VSV": "vsv", "DRM": "drm", "C10": "c10", "DOI": "doi", "PRIOR": "priors", "PRIOR-estimate": "priors", "COVID": "sars", "FULL": "readmethod",
       "ABSTRACT": "readmethod", "SUMMARY": "readmethod", "NOT READ": "readmethod", "HELD-BACK": "heldback"}
_pat = re.compile(r"(?<![\w/.-])((?:docs/)?(?:README|HELD-BACK|FINDINGS|METHODS|TEACH|PRIORS|DATA)\.md|NOT READ|" + "|".join(sorted((re.escape(k) for k in ACR if k != "NOT READ"), key=len, reverse=True)) + r")(?![\w-]|\.\w)")
def _sub(m):
    x = m.group(1); k = "files" if x.endswith(".md") else ACR[x]
    if x == "HELD-BACK": k = "heldback"
    return f'<a class="t" href="#t-{k}" data-t="{k}">{x}</a>'
def autolink(h):
    parts = re.split(r"(<script.*?</script>|<style.*?</style>|<a\b.*?</a>|<h3>.*?</h3>|<[^>]+>)", h, flags=re.S)
    return "".join(p if p.startswith("<") else _pat.sub(_sub, p) for p in parts)

# ------------------------------------------------------------------ audience views
VIEWS = {
"generalist": f"""<h2>Can a soap pop open a cell but leave a virus whole?</h2>
<p>Labs use detergents, the molecules in soap, to burst open cells. A virus wrapped in a fatty coat (an [[envelope]]) is made from the cell's own fat, so what dissolves one tends to dissolve the other.</p>
<p>We built a physics model of how [[detergent]] molecules sort themselves between water, droplets and membranes. We used it to search 180,000 candidate mixtures of ten common detergents for any that burst the cell but spare the virus.</p>
<p><b>Result, conditional on numbers we had to assume:</b></p>
<ul><li><b>Influenza-like virus:</b> a typical good candidate works in about {pct(RI['median_candidate_untouched'])} of simulated "what if the unknown numbers were these" draws; the best in about {pct(RI['same_candidate_on_untouched_half'])}.</li>
<li><b>HIV-like virus</b> (its coat differs more from its host): about {pct(RH['median_candidate_untouched'])} to {pct(RH['same_candidate_on_untouched_half'])}.</li>
<li><b>A virus with no fatty coat:</b> 100 %, which is built into the model.</li></ul>
<details class="card"><summary>How firm is that?</summary><p>Change the assumed numbers and the influenza figure swings between {pct(RI['sensitivity_range_best_of_candidates'][0])} and {pct(RI['sensitivity_range_best_of_candidates'][1])}. Drop one assumption (that the viral protein lattice makes the coat stiffer) and it falls to near zero.</p><p>The public data we calibrated on cannot tell these apart, so this is a map of what matters, not a finding about real detergents. Nothing was tested on a real sample.</p></details>
<p class="mut">Built from public data only; no experiment of ours; not a recipe.</p>""",
"scientist": f"""<h2>A two-sided mechanistic model of detergent mixtures: host lysis vs envelope and capsid integrity</h2>
<p><b>Model.</b> Corrin-Harkins [[cmc]], multicomponent [[regsol|regular-solution]] mixed micelles (Holland-Rubingh) in equilibrium with a lipid [[sink]], a [[lichtenberg|three-stage]] membrane response (permeabilisation + solubilisation vs [[rsat]]/[[rsol]]), resistance [[kappa]] from lipidome cholesterol and sphingomyelin with a melting-order temperature term, monomer-driven [[capsid]] unfolding.</p>
<p><b>Inference.</b> [[montecarlo|Monte Carlo]] over author-estimated prior ranges ({PRIORLINE}); rejection-[[abc]] calibration on 16 SARS-CoV-2 points (Welch 2020; {ci["n_predicted_at_cap7"]} saturated, {ci["n_points_with_shape_information"]} with shape information); 4 Patterson 2020 points that replicate the calibration conditions (not independent); [[sobol]] sensitivity; [[pareto]] search over 180,875 candidates.</p>
<p><b>Result.</b> Influenza vs MDCK apical lipidome, 25 C, prior draws, selected on {RI['selection_draws']} and re-scored on {RI['untouched_draws']} untouched: relaxed success (lysis &ge;0.8, preservation &ge;0.6) in {pct(RI['median_candidate_untouched'])} (median of {RI['n_candidates']} candidates) to {pct(RI['same_candidate_on_untouched_half'])} (best) of draws. Across range changes the best runs {pct(RI['sensitivity_range_best_of_candidates'][0])}-{pct(RI['sensitivity_range_best_of_candidates'][1])}, and near zero with nu_env = 1.</p>
<p><b>Controls.</b> Paired mixture-minus-single difference {100*RI['paired_diff_mixture_minus_single'][0]:+.1f} points [{100*RI['paired_diff_mixture_minus_single'][1]:+.1f}, {100*RI['paired_diff_mixture_minus_single'][2]:+.1f}]. The null control (envelope = host, nu = 1) gives {pct(b_n1['best_fresh_p_relaxed'])} by arithmetic. Dominant variance: detergent sink, order-melting temperature, lattice stiffness nu.</p>
<p class="mut">Limits: calibration cannot constrain selectivity; selectivity never validated; host lysis not calibrated (red-cell onset off several-fold); equilibrium only; Tween 'steric' factor tuned post hoc; no experiment by us.</p>""",
"engineer": f"""<h2>A seeded, tested, vectorised library: <code>make all</code></h2>
<p>NumPy/SciPy only. <code>evaluate()</code> solves mixed-micelle + sink mass balance for a batch (about 6,000 mixture-draw pairs/s on one core). Results are CSV files; the sliders in this page read a precomputed grid. Cookbook: 5 runnable scripts.</p>
<p>Unit tests: Rubingh binary against an independent root-finder, Clint ideal limit, mass balance, Sobol on the Ishigami function, unit conversion, determinism.</p>
<p><b>Gotchas</b></p>
<ul><li>The search winner's score is optimistic: we select on one half of the draws, score on an untouched half, and report the median candidate.</li>
<li>Parameters are independent draws, so correlations (e.g. Rsat with CMC) are ignored.</li>
<li>Calibrated draws number 300, so the calibrated front is noisier than the prior one.</li></ul>""",
}

# ------------------------------------------------------------------ AI hypotheses
HYP = [
("A two-colour reporter pair measures kappa in an afternoon", "Joins: our finding that the envelope-to-host resistance ratio is the quantity everything hinges on ([[kappa]]) + dye-leakage assays of [[permeab|leakage]] from liposomes. Make liposomes with the envelope's [[lipidome]] (one dye) and the host's (another dye), mix in one tube, titrate a [[detergent]], read both dyes. The ratio of half-leak concentrations is kappa, per detergent, without any cells.", "Two liposome batches (cholesterol 45 vs 52 mol %), calcein and sulforhodamine, plate reader, 6 detergents x 12 concentrations x 3 temperatures. If the ratio is under 1.2 at 37 C, selectivity is hopeless for that virus.", "Needs two dyes with no cross-talk and per-detergent calibration; nobody was asked to measure a ratio rather than an absolute number."),
("Cold lysis then warm rescue", "Joins: ordering melts with temperature ([[ordered]], T_ord is a top-ranked sensitivity) + the finding that the envelope/host ratio is largest in the cold (table U3). Lyse at 4 C when the envelope is most resistant, then warm to quench by dilution.", "Run the same detergent series at 4, 15, 25 C against a virus stock and cells; read titre and lysis. Predicted gain is small (kappa ratio 2.1 vs 1.5 for Triton) so a flat result is informative too.", "Time (cold handling), and most protocols fix a temperature for convenience."),
("Use the sink on purpose", "Joins: sink dominates the variance ([[sink]]) + the algebra of the linear sink (the detergent needed scales with the lipid present; algebra, not a number to use). Normalise the cell number before lysis so the amount per cell, not the bulk concentration, is what is controlled. Untested; not advice.", "Titrate detergent at fixed ratio across a 30-fold range of cell density; the model predicts the same outcome at fixed ratio.", "Cell density is rarely treated as a formulation variable."),
("SDS made gentle by a nonionic partner", "Joins: [[beta]] synergy lowers the free SDS monomer ([[mixedmicelle]]) + the [[capsid]] is driven by monomers. Table U1 shows the direction in the model (the size rests on two unsourced priors).", "Stability of a model capsid (thermal-shift or mass photometry) in SDS, Triton and the mixture at matched total detergent.", "SDS is usually avoided for intact particles and nobody tests mixtures with the monomer picture in mind."),
("Exploit slow kinetics (the Tween puzzle)", "Joins: the model's failure on Tween 20 (equilibrium predicts inactivation, measurement sees none; [[steric]]) + large-head detergents' slow flip-flop. If Tween opens host membranes slowly but spares an envelope within minutes, a time window exists that equilibrium cannot show.", "Time-course (1-60 min) of Tween 20/80 on cells vs virus, with a dye-leakage readout for both.", "Kinetics need many time points; equilibrium models hide it."),
("Hypotonic swelling to lower the host's resistance only", "Joins: stretched membranes need less detergent to saturate (not read; physical expectation) + virions cannot swell. Idea only: lower the host's resistance by osmotic stretch before a mild detergent step. Untested; not advice.", "Lysis vs osmolarity at fixed low detergent, with and without virus; read both.", "Combines two lysis ideas that are usually used alone."),
("Learn kappa from lipidomes with published detergent-resistance data", "Joins: [[lipidome|lipidomes]] (public, thousands of samples) + detergent-resistant-membrane yields in published experiments. A regression from lipid composition to resistance would replace our guessed a_chol and a_sm.", "Collect DRM yield tables with lipidomes in the same cells; fit; cross-validate by cell line.", "Needs paired composition-and-resistance data that nobody has assembled."),
("Machine-learned beta for the missing mixed-micelle pairs", "Joins: most [[beta]] pairs have no number; a 2026 paper (read in part) predicts mixed-micelle synergy from structure. Fill the model's beta table from predictions with uncertainty.", "Compare predicted with tensiometry on 10 pairs we use; propagate.", "Compute is cheap; collecting the training set is the tedious part."),
("Sentinel envelopes: virus-like particles as the dipstick", "Joins: a non-infectious particle with a real envelope + the question of how much detergent the real virus tolerates. Spike lysates with harmless particles carrying a fluorescent reporter and read the window per lot.", "Particle leakage vs detergent in an actual lysate, compared with infectivity of a safe virus.", "Requires a standard particle; the field uses ad hoc controls."),
("Digitonin as a deliberate decoy", "Joins: digitonin binds cholesterol ([[digitonin]]) and the envelope has more of it than the host. Used first, it would strip the envelope; used last in a cocktail it adds nothing. The inverse idea: spare the virus by adding a cholesterol-binding decoy (cyclodextrin) that competes for digitonin.", "Digitonin with and without cyclodextrin on liposomes of both compositions.", "Decoys are usually designed for drugs, not detergents."),
]

# ------------------------------------------------------------------ tables as html
def df_html(df, cols=None, fmt=None):
    cols = cols or list(df.columns)
    h = "<table><tr>" + "".join(f"<th>{c}</th>" for c in cols) + "</tr>"
    for _, r in df.iterrows():
        h += "<tr>" + "".join(f"<td>{r[c]:.3g}</td>" if isinstance(r[c], float) else f"<td>{r[c]}</td>" for c in cols) + "</tr>"
    return '<div class="tw">' + h + "</table></div>"

rvt = rv[rv.n_components > 0].sort_values(["scenario", "param_set", "fresh_p_relaxed"], ascending=[True, True, False]).groupby(["scenario", "param_set"]).head(2)
CLS = {"triton": "octylphenol nonionic", "np40": "octylphenol nonionic", "tween20": "polysorbate nonionic", "tween80": "polysorbate nonionic", "chaps": "zwitterionic", "doc": "bile salt", "sds": "anionic", "sarkosyl": "anionic", "og": "glycoside", "digitonin": "steroidal glycoside"}
def cls_label(m):
    parts = sorted({CLS[x.split(" ")[0]] for x in m.split(" + ")}); n = len(m.split(" + "))
    return ("single: " if n == 1 else f"{n}-component: ") + " + ".join(parts)
rvt = rvt.assign(mixture=rvt.mixture.map(cls_label))
rvt = rvt[["scenario", "param_set", "mixture", "n_components", "search_p_relaxed", "fresh_p_relaxed", "fresh_relaxed_lo", "fresh_relaxed_hi", "fresh_p_success", "fresh_lysis_mean", "fresh_keep_mean"]]
rvt.columns = ["scenario", "draws", "candidate class", "components", "P(relaxed) in search", "P(relaxed) fresh", "lo", "hi", "P(strict) fresh", "lysis mean", "keep mean"]
REVAL = df_html(rvt.round(3))
V1T = df_html(v1[["id", "detergent", "conc_mM", "matrix", "observed_log10_reduction", "observed_is_lower_bound", "prior_pred_median", "calibrated_pred_median", "calibrated_p10", "calibrated_p90"]])
V2T = df_html(v2); V3T = df_html(v3.round(3)); V2BT = df_html(v2b); V1BT = df_html(v1b)
r1s = r1.copy(); r1s["scenario"] = r1s.scenario.str.replace("_25C", ""); R1T = df_html(r1s.round(3))
u1s = u1[u1.dose_level == "low"][["sds_share_with_octylphenol_nonionic", "capsid_integrity", "host_lysis", "env_integrity"]].copy()
u1s.insert(0, "candidate", u1s.sds_share_with_octylphenol_nonionic.map({"100%": "anionic detergent alone", "50%": "anionic + octylphenol nonionic, equal parts", "25%": "anionic + octylphenol nonionic, mostly nonionic"}))
u1s = u1s.drop(columns="sds_share_with_octylphenol_nonionic")
U1T = df_html(u1s.round(2)); U2T = ""
kr = u3[u3.detergent.isin(["triton", "np40", "tween20", "chaps", "sds", "digitonin", "og", "doc"])].pivot(index="detergent", columns="T_C", values="kappa_env_over_host").reset_index()
kr.columns = ["detergent"] + [f"{c} C" for c in kr.columns[1:]]
U3T = df_html(kr)

DATA_TABLE = """<div class="tw"><table><tr><th>Where</th><th>What</th><th>Terms</th><th>Fetched?</th></tr>
<tr><td>PubMed Central via Europe PMC / NCBI</td><td>11 open papers (inactivation tables, lipidomes, AAV and hemolysis)</td><td>open-access flag; licence text not seen</td><td>yes, FULL read, numbers cited</td></tr>
<tr><td>Welch 2020 J Clin Microbiol, PMC7587104</td><td>Table 4, 16 rows</td><td>open access</td><td>yes, re-checked by us</td></tr>
<tr><td>Gerl 2012 J Cell Biol; Brugger 2006 PNAS</td><td>influenza and HIV-1 lipidomes vs host</td><td>open access</td><td>yes</td></tr>
<tr><td>Lichtenberg 2013 Biophys J review</td><td>the three-stage model</td><td>blocked full text (publisher stub)</td><td>abstract only</td></tr>
<tr><td>Schuck 2003, le Maire 2000, Holland-Rubingh 1983</td><td>detergent resistance, protein-detergent, mixed micelles</td><td>paywalled</td><td>not opened; wall respected</td></tr>
<tr><td>Zenodo, Figshare, bioRxiv, Dryad, OSF, Hugging Face, Kaggle, GitHub</td><td>any deposited detergent dataset</td><td>open</td><td>not searched (unsearched, not negative)</td></tr></table></div>"""
SEARCHED = """<ul><li>Rsat/Rsol for cholesterol/sphingomyelin vesicles: <b>not found by</b> Europe PMC open-access queries (0 hits).</li>
<li>Hemolysis HC50 tables for Tween, deoxycholate, CHAPS, octyl glucoside, digitonin: <b>not found by</b> Europe PMC open-access queries with 4+ terms.</li>
<li>HIV, influenza, HSV, VSV detergent log-reduction: <b>not found by</b> the queries run (one multi-pathogen query was refused by a fetch filter and not retried).</li>
<li>Non-enveloped virus detergent resistance (polio, adenovirus, parvovirus, norovirus): <b>not found by</b> title/abstract queries; only AAV and adenovirus lysis papers (yield, no capsid-integrity assay).</li>
<li>Corrin-Harkins slopes, HLB, Tween/NP-40/sarkosyl/digitonin CMC: <b>not found by</b> open-access abstract queries.</li></ul>"""

ASSUME = f"""<div class="tw"><table><tr><th>Assumption</th><th>Ours</th><th>Alternatives and what happens</th></tr>
<tr><td>Parameter ranges</td><td>author-estimated ({PRIORLINE}; [[priors]])</td><td>swapping to measured values changes the numbers; Sobol shows which ones matter most</td></tr>
<tr><td>Success thresholds</td><td>strict 0.9/0.8, relaxed 0.8/0.6</td><td>strict gives {pct(b_flu['best_fresh_p_strict'])} for the best influenza candidate vs {pct(b_flu['best_fresh_p_relaxed'])} relaxed; the Pareto front does not depend on them</td></tr>
<tr><td>Envelope vs host</td><td>influenza vs MDCK apical; HIV-1 vs MT-4 whole cell (upper bound); SARS-CoV-2 calibration points predicted with the influenza-virion envelope</td><td>HIV-like enrichment raises the best success to about {pct(RH['same_candidate_on_untouched_half'])}; no enrichment and no lattice gives {pct(b_n1['best_fresh_p_relaxed'])} by arithmetic; with the lattice term only, {pct(best('no_enrichment_25C','calibrated')['best_fresh_p_relaxed'])}-{pct(best('no_enrichment_25C','prior')['best_fresh_p_relaxed'])}</td></tr>
<tr><td>Lattice stiffness nu_env (0.8-2)</td><td>unsourced</td><td>fixing it at 1 drops the influenza best candidate to {pct(r1[(r1.scenario=='influenza_25C')&r1.variant.str.startswith('no protein')]['best_of_candidates_(optimistic)'].iloc[0])}; 1-3 raises it to {pct(r1[(r1.scenario=='influenza_25C')&r1.variant.str.startswith('stiffer')]['best_of_candidates_(optimistic)'].iloc[0])}</td></tr>
<tr><td>Equilibrium</td><td>no time dimension</td><td>Tween 20 mismatch needed a post-hoc [[steric]] factor</td></tr>
<tr><td>Capsid by monomer</td><td>nonionics safe by construction</td><td>capsids with exposed hydrophobic pockets might not be</td></tr>
<tr><td>Sink</td><td>host lipid-equivalents, 20-fold range (a design variable, so its range is arbitrary)</td><td>the detergent needed scales with the sink because the model is linear in it; this is algebra, not data</td></tr></table></div>"""

CSS = """:root{--bg:#0f1419;--fg:#e6e9ee;--mut:#98a2b3;--ac:#5ec8a0;--warn:#f2b84b;--card:#171e27;--line:#263040}
*{box-sizing:border-box;min-width:0}html,body{overflow-x:hidden;max-width:100vw}body{margin:0;background:var(--bg);color:var(--fg);font:16px/1.55 system-ui,Segoe UI,sans-serif}
header,main{max-width:1000px;margin:auto;padding:0 18px}header{padding-top:26px}h1{font-size:1.7rem;margin:.2em 0}h2{font-size:1.25rem;margin:1.5em 0 .4em}
nav{position:sticky;top:0;background:#0f1419ee;padding:8px 18px;border-bottom:1px solid var(--line);z-index:5;overflow-x:auto;white-space:nowrap}a{color:var(--ac)}nav a{color:var(--mut);margin-right:6px;padding:12px 8px;text-decoration:none;font-size:.95rem;display:inline-block}
.mut{color:var(--mut);font-size:.9rem}.card{overflow-wrap:anywhere;background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px;margin:10px 0}
details.card summary{cursor:pointer;font-weight:600}a.t{color:var(--ac);border-bottom:1px dotted var(--ac);text-decoration:none;cursor:help;padding:9px 3px;margin:-9px 0;display:inline}
.tabs button{background:var(--card);color:var(--fg);border:1px solid var(--line);min-height:44px;padding:8px 16px;margin-bottom:6px;border-radius:20px;margin-right:6px;cursor:pointer}.tabs button.on{background:var(--ac);color:#04251a}
.tw{overflow-x:auto;-webkit-overflow-scrolling:touch;max-width:100%;margin:6px 0;background:linear-gradient(90deg,var(--card) 30%,#0000),linear-gradient(90deg,#0000,var(--card) 70%) 100% 0,radial-gradient(farthest-side at 0 50%,#5ec8a066,#0000),radial-gradient(farthest-side at 100% 50%,#5ec8a066,#0000) 100% 0;background-repeat:no-repeat;background-size:40px 100%,40px 100%,14px 100%,14px 100%;background-attachment:local,local,scroll,scroll}table{border-collapse:collapse;font-size:.9rem;min-width:100%;width:max-content}td,th{border-bottom:1px solid var(--line);padding:6px 8px;text-align:left;vertical-align:top}
.big{font-size:2rem;font-weight:700;color:var(--ac)}.row{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(210px,100%),1fr));gap:10px}
img{max-width:100%;border-radius:8px;background:#fff}.warn{border-color:var(--warn)}.ai{border-color:#8b7cf6}
#pop{position:fixed;left:0;right:0;bottom:0;max-height:55vh;overflow:auto;background:#1c2634;border-top:2px solid var(--ac);padding:14px 18px;display:none;z-index:9}
#pop .x{float:right;cursor:pointer;color:var(--mut)}select,input[type=range]{width:100%;background:var(--card);color:var(--fg);border:1px solid var(--line);padding:11px 8px;min-height:44px;border-radius:6px;font-size:1rem}
.bar{height:14px;border-radius:7px;background:#263040;position:relative;margin:2px 0 8px}.bar i{position:absolute;left:0;top:0;bottom:0;border-radius:7px}.bar b{position:absolute;top:0;bottom:0;background:#ffffff55}
.ctl{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:10px}figure{margin:10px 0;overflow-x:auto}figcaption{padding-top:4px}details.card summary{padding:8px 0}#pop .x{padding:8px 4px;font-size:1rem}@media(max-width:600px){h1{font-size:1.35rem}figure img{min-width:640px}#curve svg{min-width:360px}.mut{font-size:.95rem}}"""

JS = r"""const G=__GRID__;const TERMS=__TERMS__;const SOB=__SOB__;const $=s=>document.querySelector(s);
function show(v){document.querySelectorAll('.view').forEach(e=>e.hidden=e.id!=='v-'+v);document.querySelectorAll('.tabs button[data-v]').forEach(b=>b.classList.toggle('on',b.dataset.v===v));}
document.querySelectorAll('.tabs button[data-v]').forEach(b=>b.onclick=()=>show(b.dataset.v));show('generalist');
document.addEventListener('click',e=>{const a=e.target.closest('a.t');if(a){e.preventDefault();const k=a.dataset.t;const p=$('#pop');p.innerHTML='<span class=x onclick="this.parentNode.style.display=\'none\'">close x</span><h3>'+TERMS[k][0]+'</h3><p>'+TERMS[k][1]+'</p>';p.style.display='block';}});
// explorer
const ids=G.det_ids;const selA=$('#dA'),selB=$('#dB');ids.forEach(i=>{selA.add(new Option(i,i));selB.add(new Option(i,i));});selA.value='triton';selB.value='tween20';
function pairIdx(a,b){for(let p=0;p<G.pairs.length;p++){if(G.pairs[p][0]===a&&G.pairs[p][1]===b)return[p,false];if(G.pairs[p][0]===b&&G.pairs[p][1]===a)return[p,true];}return null;}
function look(set,T,a,b,rt,ci){let pi=pairIdx(a,b);let flip=false;if(a===b){pi=pairIdx(a,ids.find(x=>x!==a));flip=pi[1];pi=[pi[0],false];rt=flip?1:0;}else{flip=pi[1];}
 const r=flip?1-rt:rt;const d=G.data[set][T][pi[0]];const rp=r*(G.ratios.length-1);const r0=Math.min(Math.floor(rp),G.ratios.length-2),fr=rp-r0;
 const c0=Math.min(Math.floor(ci),G.conc_mM.length-2),fc=ci-c0;const out=[];for(let f=0;f<6;f++){let v=0;[[r0,1-fr],[r0+1,fr]].forEach(([ri,wr])=>[[c0,1-fc],[c0+1,fc]].forEach(([cj,wc])=>{v+=d[ri][cj][f]*wr*wc}));out.push(v/100);}return out;}
function bar(lbl,v,lo,hi,col){return '<div>'+lbl+' <b>'+(100*v).toFixed(0)+' %</b>'+(lo!=null?' <span class=mut>(10-90%: '+(100*lo).toFixed(0)+'-'+(100*hi).toFixed(0)+')</span>':'')+'</div><div class=bar><i style="width:'+100*v+'%;background:'+col+'"></i>'+(lo!=null?'<b style="left:'+100*lo+'%;width:'+100*(hi-lo)+'%"></b>':'')+'</div>';}
function upd(){const a=selA.value,b=selB.value,rt=+$('#rt').value/100,ci=+$('#cc').value,T=$('#tt').value,set=$('#ps').value;const c=G.conc_mM;const cv=Math.exp(Math.log(c[0])+(Math.log(c[c.length-1])-Math.log(c[0]))*ci/(c.length-1));
 $('#rtv').textContent=(a===b?'single':Math.round((1-rt)*100)+' % '+a+' / '+Math.round(rt*100)+' % '+b);$('#ccv').textContent=cv.toFixed(1)+' mM total';
 const v=look(set,T,a,b,rt,ci);$('#out').innerHTML=bar('Host cell lysis',v[1],v[0],v[2],'#5ec8a0')+bar('Envelope intact',v[3],null,null,'#f2b84b')+bar('Capsid intact',v[4],null,null,'#7aa2f7')+bar('Preserved = min(envelope, capsid)',v[5],null,null,'#bb9af7');
 const ok=v[1]>=0.8&&v[5]>=0.6;$('#verdict').innerHTML=ok?'<b style="color:#5ec8a0">Inside the relaxed target</b> (lysis &ge; 0.8 and preserved &ge; 0.6) at the median.':'Outside the relaxed target (lysis &ge; 0.8 and preserved &ge; 0.6) at the median.';
 const W=560,H=190;let s='<svg viewBox="0 0 '+W+' '+(H+30)+'" width="100%">';const n=c.length;const pts=(f)=>Array.from({length:n},(_,i)=>{const w=look(set,T,a,b,rt,i);return(30+i/(n-1)*(W-40))+','+(H-w[f]*(H-10)+4)}).join(' ');
 s+='<polyline fill=none stroke="#5ec8a0" stroke-width=2 points="'+pts(1)+'"/><polyline fill=none stroke="#f2b84b" stroke-width=2 points="'+pts(3)+'"/><polyline fill=none stroke="#bb9af7" stroke-width=2 stroke-dasharray=4 points="'+pts(5)+'"/>';
 const x=30+ci/(n-1)*(W-40);s+='<line x1='+x+' x2='+x+' y1=4 y2='+H+' stroke=#fff stroke-dasharray=3 /><text x=30 y='+(H+24)+' fill="#98a2b3" font-size=18>total detergent, log scale. green host lysis, orange envelope, dashed purple preserved</text></svg>';$('#curve').innerHTML=s;}
['dA','dB','rt','cc','tt','ps'].forEach(i=>$('#'+i).oninput=upd);upd();
// sobol bars
(function(){const cases=[...new Set(SOB.map(r=>r.case))];let h='';cases.forEach(cs=>{h+='<h4>'+cs+'</h4>';SOB.filter(r=>r.case===cs).sort((a,b)=>b.ST-a.ST).slice(0,8).forEach(r=>{h+='<div>'+r.family+' <span class=mut>total '+r.ST.toFixed(2)+' / first-order '+r.S1.toFixed(2)+'</span></div><div class=bar><i style="width:'+Math.min(100,100*Math.max(r.ST,0))+'%;background:#5ec8a0"></i><i style="width:'+Math.min(100,100*Math.max(r.S1,0))+'%;background:#7aa2f7"></i></div>';});});$('#sobol').innerHTML=h;})();
"""

fig = lambda f, cap: f'<figure><a href="figures/{f}" target="_blank" rel="noopener"><img src="figures/{f}" alt="{cap}"></a><figcaption class="mut">{cap} (tap to open full size; swipe sideways on a phone)</figcaption></figure>'
sob_rows = sob[["case", "family", "S1", "ST"]].to_dict("records")
n_rel = lambda sc, ps: pct(best(sc, ps)["best_fresh_p_relaxed"])

views_html = "".join(f'<div class="view" id="v-{k}" hidden>{v}</div>' for k, v in VIEWS.items())
hyp_html = "".join(f'<details class="card"><summary>{i+1}. {t}</summary><p><b>Synthesis trail.</b> {s}</p><p><b>Test.</b> {tst}</p><p><b>Why not tried.</b> {why}</p></details>' for i, (t, s, tst, why) in enumerate(HYP))
glossary_html = "".join(f'<section class="card" id="t-{k}"><h3>{t}</h3><p>{b}</p></section>' for k, (t, b) in sorted(T.items()))

CALTXT = f"""<ul><li>[[calibration]] on 16 [[welch]] points by [[abc]]. The Triton, NP-40 and SDS points are matched after calibration, but that match is weak evidence.</li>
<li><b>{ci["n_predicted_at_cap7"]} of 16</b> points are predicted at the assay cap (and still at a looser cap of 12 log10: the model saturates to total kill).</li>
<li><b>{ci["n_observed_ge_5.5"]}</b> observed values are lower bounds of 5.5 log10 or more; only <b>{ci["n_points_with_shape_information"]}</b> points carry shape information.</li>
<li>The 3 serum rows (different times) share <b>one</b> model prediction because the model has no time. The serum rows are under-predicted.</li>
<li>The parameters that create any envelope/host window keep <b>76-96 %</b> of their prior width, so calibration cannot constrain selectivity.</li>
<li>Tween 20 at 0.5 % was <b>wrong before</b> calibration and needed a post-hoc [[steric]] factor, so Tween is fitted, not predicted.</li></ul>"""
page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>detergent-membrane-model: can a soap open the cell and spare the virus?</title><style>{CSS}</style></head><body>
<nav><a href="#top">Overview</a><a href="#guess">Guess first</a><a href="#explore">Explorer</a><a href="#front">Search</a><a href="#valid">Validation</a><a href="#sens">Sensitivity</a><a href="#data">Where the data is</a><a href="#ai">AI hypotheses</a><a href="#terms">Terms</a></nav>
<header id="top"><div class="mut">Built from public data only. Not affiliated with or endorsed by any employer; no proprietary data or code is included. Model-based; nothing here was measured by us. Last updated {UPDATED}.</div>
<h1>Can a detergent open the host cell and spare the virus?</h1>
<div class="row"><div class="card warn"><div class="big">{pct(RI['median_candidate_untouched'])}-{pct(RI['same_candidate_on_untouched_half'])}</div><b>Influenza-like envelope.</b> Typical-to-best candidate: share of simulated draws reaching the target ([[psuccess]]).</div>
<div class="card"><div class="big">{pct(RH['median_candidate_untouched'])}-{pct(RH['same_candidate_on_untouched_half'])}</div><b>HIV-like envelope.</b> Same measure; an upper bound.</div></div>
{fig('G1_headline.png','Headline from results/headline_robustness.json: the share of untouched simulated draws that reach lysis 0.8 and preservation 0.6; whiskers show the range when the assumed parameter ranges change')}
<div class="card warn"><b>Read every percentage as</b> a share of simulated parameter draws under assumptions, not as the probability that a real mixture works.</div>
<h2>Why this page exists</h2>
<div class="row"><div class="card"><b>Why</b><br>Labs must open cells to reach what is inside while keeping a virus (its [[envelope]] and [[capsid]]) intact.</div>
<div class="card"><b>Big question</b><br>Is there any detergent mixture and amount where the host's [[membrane]] fails and the viral [[envelope]] and [[capsid]] do not?</div>
<div class="card"><b>Hidden curriculum</b><br>The envelope is made from the host's own membrane, so the only levers are small composition differences ([[cholesterol]], [[sm]]), temperature, and the [[sink]].</div>
<div class="card"><b>Where the data is</b><br>One public inactivation table ([[welch]]) plus author-estimated [[priors]]. <a href="#data">Full table below.</a></div></div>
<details class="card"><summary>How firm are the model's numbers?</summary><p>The model's numbers are author-estimated ([[priors]]; {PRIORLINE}), then calibrated on one public inactivation table ([[welch]]) that cannot constrain selectivity.</p><p>The influenza figure moves between {pct(RI['sensitivity_range_best_of_candidates'][0])} and {pct(RI['sensitivity_range_best_of_candidates'][1])} when the assumed ranges change, and is about 0 without the assumed lattice term. The HIV-like figure ({pct(RH['sensitivity_range_best_of_candidates'][0])}-{pct(RH['sensitivity_range_best_of_candidates'][1])} across range changes) rests on a larger cholesterol and sphingomyelin gap.</p></details>
<details class="card"><summary>Sanity checks (true by construction, not findings)</summary><p>A virus with no envelope survives 100 % of the time because the model caps nonionic free monomer so it cannot hurt a [[capsid]].</p><p>A null control with an envelope identical to the host scores 0 % by arithmetic (lysis and preservation then sum to one).</p></details>
<div class="card warn"><b>Not a recipe.</b> Mixture compositions and totals in the result files are artefacts of unsourced priors and grid edges. This page shows ranks, directions and sensitivities, not a formulation. See HELD-BACK.md.</div>
<h2>Read it your way</h2>
<div class="tabs"><button data-v="generalist">Generalist</button><button data-v="scientist">Scientist</button><button data-v="engineer">Engineer</button></div></header>
<main><div class="card">{views_html}</div>

<h2 id="guess">Guess first</h2><div class="card warn"><p><b>Observation.</b> In the model, Triton X-100 alone reaches about the same trade-off as the best 3-way mixture, and adding SDS (a strong protein-unfolder) to a nonionic <i>rescues</i> the capsid even though SDS alone destroys it: table U1 has the numbers (their size rests on two unsourced priors; the direction is the result).</p>
<p><b>Your guess:</b> why does adding a second detergent protect the protein shell?</p>
<details><summary>Reveal the mechanism</summary><p>{link("A capsid unfolds when SDS <i>monomers</i> bind it cooperatively. SDS and Triton mix in one [[mixedmicelle]], and since their heads fit together ([[beta]] about -2 to -5) SDS prefers the micelle: the free SDS [[monomer]] falls several-fold. Less free SDS, less unfolding.")}</p><p>{link("Same principle as why a soap bubble is more stable with two surfactants: mixing relieves charge repulsion. It also protects the envelope much less (still lysed), so it does not solve the problem, it moves the trade-off.")}</p><p>Surprise: you might have expected the mixture to be as harsh as its harshest part. It is not; what matters is the free concentration, not the total.</p></details>
{fig('F5_mixed_micelle.png','Mixed CMC for SDS + Triton X-100: negative beta pulls mixed micelles in below the ideal line')}</div>

<h2 id="explore">Explore: slide a mixture</h2><div class="card"><div class="ctl">
<div>Detergent A<select id="dA"></select></div><div>Detergent B<select id="dB"></select></div>
<div>Temperature<select id="tt"><option value="4">4 C</option><option value="25" selected>25 C</option><option value="37">37 C</option></select></div>
<div>Parameter draws<select id="ps"><option value="calibrated">calibrated on Welch 2020</option><option value="prior">author-estimated ranges (prior)</option></select></div></div>
<p>Mix A to B: <b id="rtv"></b></p><input id="rt" type="range" min="0" max="100" value="30">
<p>Total detergent: <b id="ccv"></b></p><input id="cc" type="range" min="0" max="19" step="0.1" value="9">
<div id="out"></div><div id="verdict"></div><div id="curve"></div>
<p class="mut">Median of 48 Monte Carlo draws per grid point; bars show the 10th-90th percentile of lysis. Pairs and singles only; temperature at 4/25/37 C; 0.15 M salt; influenza vs MDCK lipids. Interpolated between grid points. <b>Illustrative model coordinates, not a formulation:</b> where the curves peak is an artefact of unsourced priors and the grid edge.</p></div>

<h2 id="front">What the search found</h2>
<div class="card"><p>{link("Each candidate was scored over many [[montecarlo|Monte Carlo]] draws; the red line is the [[pareto]] front. Success is judged on host [[lysis]] and on keeping the [[envelope]] and [[capsid]].")}</p>{fig('F1_pareto_influenza_25C.png','Every Monte Carlo candidate: mean host lysis vs mean preservation. Red = Pareto front; grey lines = single detergents as concentration rises')}
{fig('F3_window.png','Concentration sweeps with 10-90 % bands: the host (green) and the envelope (orange) fall to the same detergent level; SDS destroys the capsid')}
<details><summary>Winners re-measured on fresh draws (winner's curse)</summary>{REVAL}<p class="mut">Search P is the value from the 96 draws used to pick; fresh is measured on 300 prior or 204 calibrated draws not used in the search. The winner is still the best of 11-12 candidates on those draws, so read it with the median candidate in the next table.</p><p class="mut">Wilson intervals only describe Monte Carlo noise over a prior and shrink with more draws. See [[winner]]. Source: results/tables/revalidated_winners.csv (compositions and totals are withheld here: artefacts of the priors).</p></details>
<details class="card" open><summary>How conditional is the headline? Same candidates, changed assumptions</summary>{fig('G2_conditionality.png','Best candidate under each changed assumption (n = 500 untouched draws each); the red bar is the run with the protein-lattice term removed')}<p class="mut">Candidates were chosen on one half of 1,000 prior draws; every number here is on the untouched half. "fixed candidate" = the baseline winner; "best of candidates" is optimistic.</p><p class="mut">Paired mixture-minus-single difference (influenza-like): {100*RI['paired_diff_mixture_minus_single'][0]:+.1f} points, 95 % interval {100*RI['paired_diff_mixture_minus_single'][1]:+.1f} to {100*RI['paired_diff_mixture_minus_single'][2]:+.1f}; HIV-like {100*RH['paired_diff_mixture_minus_single'][0]:+.1f} [{100*RH['paired_diff_mixture_minus_single'][1]:+.1f}, {100*RH['paired_diff_mixture_minus_single'][2]:+.1f}]. This is a statement about the assumed mixing-synergy ranges.</p><details><summary>Table behind the figure</summary>{R1T}<p class="mut">Source: results/tables/R1_headline_prior_sensitivity.csv.</p></details></details>
<details><summary>Scenario comparison</summary>{fig('F2_scenarios.png','Pareto fronts by scenario (calibrated draws)')}</details>
<details><summary>Why does a window exist at all? Three stages ([[lichtenberg]])</summary>{fig('F4_three_stage.png','Triton X-100 damage vs detergent:lipid ratio at three lipid loads: the curves coincide in ratio, not concentration')}</details></div>

<h2>Analyses nobody asked for</h2>
<details class="card" open><summary>Envelope-to-host resistance ratio (kappa) by detergent and temperature</summary>{U3T}{fig('F6_kappa_ratio.png','Envelope/host kappa ratio vs temperature; digitonin below 1 because it binds cholesterol')}<p class="mut">Mid-range parameters, influenza vs MDCK; includes the envelope lattice term nu (mid 1.26), which is why even SDS shows 1.3.</p></details>
<details class="card"><summary>Optimum detergent amount scales with the sink</summary><p class="mut">Triton X-100 alone, mid-range parameters: the best amount of detergent rises in proportion to host lipid because the model is linear in the sink (algebra, not data). Not a ratio to use.</p>{fig('G6_lipid_load.png','Best min(lysis, keep) score at six host-lipid loads (n = 6 grid points); the score is nearly flat, so the loads differ little')}</details>
<details class="card"><summary>SDS plus a nonionic partner (table behind the puzzle)</summary>{fig('G5_sds_partner.png','Low dose, mid-range parameters (3 candidates): capsid, host lysis and envelope scores; direction only')}{U1T}<p class="mut">One arbitrary total amount, mid-range parameters; direction only. The size of the rescue depends on two unsourced priors (SDS unfolding midpoint, ionic/nonionic synergy).</p></details>
<details class="card"><summary>Assumption ledger</summary>{ASSUME}</details>

<h2 id="valid">Validation: what the model got right, and wrong</h2><div class="card">
<p><b>Short version:</b> the model was matched to virus kill, but that match cannot test whether it separates host from virus.</p>
{fig('G3_calibration_cap.png','Observed vs calibrated model log10 reduction for the 16 calibration points; red model bars sit at the assay cap')}
{fig('V_validation.png','Left: predicted vs observed log10 reduction (prior grey, calibrated teal, observed black). Right: classification of the 4 Patterson points (a replicate of calibration conditions, not independent)')}
{fig('G4_leave_one_out.png','Fraction of draws classifying each Patterson point correctly, with and without that detergent in the calibration')}
<details class="card" open><summary>Why the calibration is weak</summary>{link(CALTXT)}</details>
<details class="card"><summary>The Patterson points are a replicate, not a hold-out</summary><p>{link("The Patterson 2020 points are a <b>replicate of the calibration conditions</b>, not an independent [[holdout]]: same four detergents, same virus, same concentration and time. A trivial rule (\"everything is inactivated\") scores 3 of 4.")}</p><p>{link("Refitting without each detergent in turn (leave-one-detergent-out) leaves Triton, NP-40 and SDS at 100 % (as the prior nearly does) and Tween 20 at 7 %.")}</p></details>
<details class="card"><summary>Selectivity was never validated</summary><p>{link("The Welch data measure virus kill only, SARS-CoV-2 is predicted with the influenza-virion envelope composition, and host lysis is not calibrated.")}</p><p>{link("At like endpoints (model 10 % lysis vs first detectable lysis) the [[hemolysis]] check is about 2-3x too high for Triton (the SDS comparison rests on unverified units and is not quoted). A host side that needs too much detergent biases every success fraction.")}</p></details>
<details><summary>Calibration table</summary>{V1T}</details><details><summary>Which points are informative?</summary>{V1BT}</details><details><summary>Patterson replicate table</summary>{V2T}</details><details><summary>Leave-one-detergent-out replacement</summary>{V2BT}</details><details><summary>Hemolysis onset check (like endpoints)</summary>{V3T}<p class="mut">The SDS row is not a finding: the cited paper's units were not verified, so its ratios may be a unit slip.</p></details></div>

<h2 id="sens">What the answer depends on ([[sobol]])</h2><div class="card"><div id="sobol"></div>{fig('F7_sobol.png','Sobol indices by parameter family (three cases)')}<p class="mut">Grouped by parameter family; sums of indices over a family may exceed 1. Measure these first: the envelope lattice term and the temperature where ordering melts.</p><p class="mut">Host lipid load tops the index, but it is how much material the user chooses to lyse and its 20-fold range is arbitrary, so that bar reflects prior width, not a discovery.</p><p class="mut">The rankings are unreliable until a known inconsistency (kappa exponent, see docs/FINDINGS.md) is fixed and the model re-run; read them as sensitivity directions only.</p></div>

<h2 id="data">Where the data is (and where we looked)</h2><div class="card">{DATA_TABLE}<h4>Places searched that returned nothing</h4>{SEARCHED}</div>

<h2 id="ai">AI-generated hypotheses (not facts; nothing here is cited as established)</h2>
<p class="mut">Everything above is computed or cited. This section is model-generated: each card shows which real pieces it joins, a test, and why it has probably not been done.</p><div class="ai">{hyp_html}</div>

<h2 id="terms">Terms (every term above opens one of these)</h2>{glossary_html}
<p class="mut">Code and docs: README.md, docs/METHODS.md, docs/TEACH.md, DATA.md, HELD-BACK.md.</p></main>
<div id="pop"></div><script>{JS.replace('__GRID__', json.dumps(grid, separators=(',', ':'))).replace('__TERMS__', json.dumps({k: [t, autolink(link(b))] for k, (t, b) in T.items()})).replace('__SOB__', json.dumps(sob_rows))}</script></body></html>"""
page = autolink(link(page))
(OUT / "index.html").write_text(page, encoding="utf-8")

# ------------------------------------------------------------------ crawler
refs = {k: set() for k in T}; bad = []
for k, (_, body) in T.items():
    for m in re.finditer(r"\[\[(\w+)(?:\|[^\]]+)?\]\]", body):
        (refs[k].add(m.group(1)) if m.group(1) in T else bad.append((k, m.group(1))))
    refs[k] |= set(re.findall(r'href="#t-(\w+)"', autolink(link(body)))) - {k}   # short forms linked automatically inside card bodies
# unresolved terms in the visible page text (links to nonexistent anchors)
page_refs = set(re.findall(r'href="#t-(\w+)"', page.replace(link(glossary_html) if False else "", "")))
pagebad = [k for k in page_refs if k not in T]
prose = re.sub(r'<section class="card" id="t-.*?</section>', "", page, flags=re.S)
reach = set(re.findall(r'href="#t-(\w+)"', prose)); fr = list(reach)
while fr:
    k = fr.pop()
    for r_ in refs.get(k, ()):
        if r_ not in reach: reach.add(r_); fr.append(r_)
unreach = [k for k in T if k not in reach]
dead = [k for k in T if not refs[k]]
left = len(re.findall(r"\[\[[a-z_]+(?:\||\]\])", page))
print(f"terms={len(T)} unresolved={len(bad)+len(pagebad)+left} unreachable={len(unreach)} dead_end={len(dead)} {dead} {unreach}")
sys.exit(0 if not (bad or pagebad or left or unreach or dead) else 1)

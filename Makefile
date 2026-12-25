# one command reproduces every number: make all   (roughly 20-30 min on one core, not timed end to end; no downloads needed)
all: test validate search sensitivity analyze robustness provenance grid figures dashboard
test:        ; python -m pytest -q tests
validate:    ; python scripts/run_validation.py
search:      ; python scripts/run_search.py
sensitivity: ; python scripts/run_sensitivity.py influenza_25C
analyze:     ; python scripts/analyze.py
robustness:  ; python scripts/run_headline_robustness.py
provenance:  ; python scripts/prior_provenance.py
grid:        ; python scripts/build_explorer_grid.py
figures:     ; python scripts/make_figures.py; python scripts/make_dashboard_figures.py
dashboard:   ; python dashboard/build.py
cookbook:    ; for f in cookbook/0*.py; do python $$f || exit 1; done

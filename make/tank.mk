# -----------------------------------------------------------------------------
# tank.mk - Step 5 with the real tank of 15 January 1919 (#15)
#
#   run-tank    the tank in TANK_DIR (scripts/prepare_tank_case.sh), 600 s:
#               TANK_GEOMETRY=wedge (radial spreading) or slice (2D, as in
#               Step 5), MOLASSES_MU=low|central|high or a thin variant
#               (jan-sharp-exp2, jan-sharp-est, jul-bs78, jul-andrade, see
#               scripts/set_step.sh); TANK_DY1 is the first
#               cell at the bottom (default 0.05 m), TANK_REFINE_X divides
#               the cells along x
#   readme-tank fronts (at 0.1 m) and depth profiles of the tank runs
#               README_TANK_DIRS (finished runs only), the 600 s runs of the
#               README with the default first cell
#   readme-tank-thin  the same for README_THIN_DIRS, the seven 600 s wedges
#               from 3.7 to 200 Pa s
#   escape      boundary distance d_min(t_r) of a runner against the fronts
#               of ESCAPE_DIRS: escape needs d > d_min (#16, post/escape.py)
#   readme-escape  escape of README_THIN_DIRS to docs/escape/summary.json and
#               docs/media/escape-{curve,runner}.svg (finished runs only)
#   prior       front speeds of PRIOR_DIRS against the 35 mph of the accounts
#               and the radii of the wedges against Sharp et al. (2016) and
#               Ward (2017) (post/prior_work.py)
#   readme-prior  prior of README_PRIOR_DIRS (the seven wedges and the slice)
#               to docs/prior/summary.json and
#               docs/media/{front-speed-tank,radius-prior-work}.svg
#   run-tank-collapse  dense reruns of 0-30 s, written every 0.02 s, of the
#               wedges of COLLAPSE_VARIANTS (central, jan-sharp-exp2) for the
#               clip of the collapse (#13); make the NAS symlinks first
#   anim-collapse  side view of the collapse of COLLAPSE_DIRS, 0-10 s: frames,
#               an mp4 in real time and one at half speed, and a GIF, in
#               COLLAPSE_OUT, named COLLAPSE_NAME (it overrides a --name in
#               COLLAPSE_ARGS) (post/collapse.py; host: uv, ffmpeg)
#   readme-collapse  anim-collapse + its GIF to docs/media/collapse-tank.gif
#
# Example: make run-tank MOLASSES_MU=high TANK_DIR=case-tank-wedge-high-dy50-600s
#          make run-tank TANK_GEOMETRY=slice
# -----------------------------------------------------------------------------

TANK_GEOMETRY ?= wedge
TANK_DIR      ?= case-tank-$(TANK_GEOMETRY)-$(MOLASSES_MU)
TANK_DY1      ?=
TANK_REFINE_X ?=
GROUND        ?=

README_TANK_DIRS ?= case-tank-slice-central-dy50-600s case-tank-wedge-low-dy50-600s \
	case-tank-wedge-central-dy50-600s case-tank-wedge-high-dy50-600s
README_TANK_T    := 30 120 300 600
README_TANK_ARGS := --require-finished --front-at $(README_TANK_T) --huppert \
	--plot docs/media/fronts-tank.svg --front-depth 0.1 \
	--profiles docs/media/profiles-tank.svg --profile-times $(README_TANK_T)
README_THIN_DIRS ?= $(foreach v,jan-sharp-exp2 jan-sharp-est jul-andrade jul-bs78 low central high,\
	case-tank-wedge-$(v)-dy50-600s)
README_THIN_ARGS := --require-finished --front-at $(README_TANK_T) \
	--plot docs/media/fronts-tank-thin.svg --front-depth 0.1 \
	--profiles docs/media/profiles-tank-thin.svg --profile-times $(README_TANK_T)

ESCAPE_DIRS ?= $(README_THIN_DIRS)
ESCAPE_ARGS ?=
README_ESCAPE_ARGS := --require-finished --json docs/escape/summary.json \
	--curve docs/media/escape-curve.svg --runner docs/media/escape-runner.svg
README_PRIOR_DIRS ?= $(README_THIN_DIRS) case-tank-slice-central-dy50-600s
PRIOR_DIRS ?= $(README_PRIOR_DIRS)
PRIOR_ARGS ?=
README_PRIOR_ARGS := --require-finished --json docs/prior/summary.json \
	--speed docs/media/front-speed-tank.svg --radius docs/media/radius-prior-work.svg
COLLAPSE_VARIANTS ?= central jan-sharp-exp2
COLLAPSE_DIRS     ?= $(foreach v,$(COLLAPSE_VARIANTS),case-tank-wedge-$(v)-dy50-anim30)
COLLAPSE_ARGS     ?= --t-max 10 --speed 1 --speed 0.5
COLLAPSE_OUT      ?= $(firstword $(COLLAPSE_DIRS))/postProcessing/collapse
COLLAPSE_NAME     ?= collapse
README_COLLAPSE_GIF := docs/media/collapse-tank.gif

.PHONY: run-tank readme-tank readme-tank-thin escape readme-escape prior readme-prior \
	run-tank-collapse anim-collapse readme-collapse

run-tank: $(SOLVER_BIN) ## Step 5 with the real tank in TANK_DIR (TANK_GEOMETRY=wedge|slice, MOLASSES_MU)
	TANK_DY1=$(TANK_DY1) TANK_REFINE_X=$(TANK_REFINE_X) END_TIME=$(END_TIME) WRITE_INTERVAL=$(WRITE_INTERVAL) \
		GROUND=$(GROUND) GROUND_T=$(GROUND_T) \
		bash scripts/prepare_tank_case.sh $(TANK_DIR) $(TANK_GEOMETRY) $(MOLASSES_MU)
	$(MAKE) --no-print-directory CASE_DIR=$(TANK_DIR) $(TANK_DIR)/0/.stamp
	bash scripts/clean.sh $(TANK_DIR)
	rm -f $(TANK_DIR)/0/C $(TANK_DIR)/0/C.gz
	$(call foam,$(call centres_cmd,$(TANK_DIR)))
	$(call foam,cd $(TANK_DIR) && $(SOLVER_NAME) 2>&1 | tee log.$(SOLVER_NAME).step5)

readme-tank: ## Plot fronts and depth profiles of README_TANK_DIRS to docs/media/*-tank.svg (finished runs only)
	$(MAKE) --no-print-directory metrics METRICS_DIRS="$(README_TANK_DIRS)" METRICS_ARGS="$(README_TANK_ARGS)"

readme-tank-thin: ## Plot fronts and depth profiles of README_THIN_DIRS to docs/media/*-tank-thin.svg (finished runs only)
	$(MAKE) --no-print-directory metrics METRICS_DIRS="$(README_THIN_DIRS)" METRICS_ARGS="$(README_THIN_ARGS)"

escape: ## Boundary distance d_min(t_r) of a runner against the fronts of ESCAPE_DIRS (#16; host: uv)
	@for d in $(ESCAPE_DIRS); do test -f $$d/0/.stamp || { echo "Error: $$d has no results" >&2; exit 1; }; done
	$(foreach d,$(ESCAPE_DIRS),$(call need_centres,$(d)))
	uv run python -m post.escape $(ESCAPE_DIRS) $(ESCAPE_ARGS)

readme-escape: ## d_min of README_THIN_DIRS to docs/escape/summary.json and docs/media/escape-*.svg (finished runs only)
	$(MAKE) --no-print-directory escape ESCAPE_DIRS="$(README_THIN_DIRS)" ESCAPE_ARGS="$(README_ESCAPE_ARGS)"

prior: ## Front speeds and radii of PRIOR_DIRS against the 35 mph and the prior work (host: uv)
	@for d in $(PRIOR_DIRS); do test -f $$d/0/.stamp || { echo "Error: $$d has no results" >&2; exit 1; }; done
	$(foreach d,$(PRIOR_DIRS),$(call need_centres,$(d)))
	uv run python -m post.prior_work $(PRIOR_DIRS) $(PRIOR_ARGS)

readme-prior: ## prior of README_PRIOR_DIRS to docs/prior/summary.json and docs/media/{front-speed-tank,radius-prior-work}.svg (finished runs only)
	$(MAKE) --no-print-directory prior PRIOR_DIRS="$(README_PRIOR_DIRS)" PRIOR_ARGS="$(README_PRIOR_ARGS)"

run-tank-collapse: ## Dense 0-30 s reruns (every 0.02 s) of the wedges of COLLAPSE_VARIANTS for the collapse clip (#13)
	$(foreach v,$(COLLAPSE_VARIANTS),$(MAKE) --no-print-directory run-tank TANK_GEOMETRY=wedge MOLASSES_MU=$(v) \
		TANK_DIR=case-tank-wedge-$(v)-dy50-anim30 TANK_DY1=0.05 END_TIME=30 WRITE_INTERVAL=0.02 &&) true

anim-collapse: ## Side view of the collapse of COLLAPSE_DIRS: frames, mp4s (1x, 0.5x) and GIF in COLLAPSE_OUT (host: uv, ffmpeg)
	@for d in $(COLLAPSE_DIRS); do test -f $$d/0/.stamp || { echo "Error: $$d has no results; run 'make run-tank-collapse' first" >&2; exit 1; }; done
	$(foreach d,$(COLLAPSE_DIRS),$(call need_centres,$(d)))
	uv run python -m post.collapse $(COLLAPSE_DIRS) --out $(COLLAPSE_OUT) $(COLLAPSE_ARGS) --name $(COLLAPSE_NAME)

readme-collapse: anim-collapse ## Copy the GIF of the collapse to docs/media/collapse-tank.gif for the README
	mkdir -p docs/media
	install -m 644 $(COLLAPSE_OUT)/$(COLLAPSE_NAME).gif $(README_COLLAPSE_GIF)

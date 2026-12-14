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

.PHONY: run-tank readme-tank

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

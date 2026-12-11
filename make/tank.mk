# -----------------------------------------------------------------------------
# tank.mk - Step 5 with the real tank of 15 January 1919 (#15)
#
#   run-tank    the tank in TANK_DIR (scripts/prepare_tank_case.sh), 600 s:
#               TANK_GEOMETRY=wedge (radial spreading) or slice (2D, as in
#               Step 5), MOLASSES_MU=low|central|high; TANK_DY1 is the first
#               cell at the bottom, TANK_REFINE_X divides the cells along x
#
# Example: make run-tank MOLASSES_MU=high
#          make run-tank TANK_GEOMETRY=slice
# -----------------------------------------------------------------------------

TANK_GEOMETRY ?= wedge
TANK_DIR      ?= case-tank-$(TANK_GEOMETRY)-$(MOLASSES_MU)
TANK_DY1      ?=
TANK_REFINE_X ?=
GROUND        ?=

.PHONY: run-tank

run-tank: $(SOLVER_BIN) ## Step 5 with the real tank in TANK_DIR (TANK_GEOMETRY=wedge|slice, MOLASSES_MU)
	TANK_DY1=$(TANK_DY1) TANK_REFINE_X=$(TANK_REFINE_X) END_TIME=$(END_TIME) WRITE_INTERVAL=$(WRITE_INTERVAL) \
		GROUND=$(GROUND) GROUND_T=$(GROUND_T) \
		bash scripts/prepare_tank_case.sh $(TANK_DIR) $(TANK_GEOMETRY) $(MOLASSES_MU)
	$(MAKE) --no-print-directory CASE_DIR=$(TANK_DIR) $(TANK_DIR)/0/.stamp
	bash scripts/clean.sh $(TANK_DIR)
	rm -f $(TANK_DIR)/0/C $(TANK_DIR)/0/C.gz
	$(call foam,$(call centres_cmd,$(TANK_DIR)))
	$(call foam,cd $(TANK_DIR) && $(SOLVER_NAME) 2>&1 | tee log.$(SOLVER_NAME).step5)

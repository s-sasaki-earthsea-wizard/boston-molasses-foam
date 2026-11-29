# -----------------------------------------------------------------------------
# verify.mk - verification cases of the heat exchange with the ground
#
#   run-rest    a flat molasses layer at rest on granite (bottom at the
#               contact temperature), scripts/prepare_rest_case.sh, in
#               REST_DIR with the first cell REST_DY1
#   rest-study  run-rest for each first cell of REST_DY1S, in
#               case-rest-dy<REST_DY1>
#   rest-check  compare the rest layers of REST_DIRS with the erfc solution
#               and the 1D column on the same cells (python -m post.rest_layer)
#   readme-rest rest-check of the rest-study runs, written to
#               docs/verification/rest-layer.json and docs/media/rest-layer.svg
#
# Example: make run-rest REST_DY1=5e-4 REST_DIR=case-rest-fine
#          make rest-study readme-rest
# -----------------------------------------------------------------------------

REST_DIR   ?= case-rest
REST_DY1   ?= 1e-3
REST_DY1S  ?= 5e-4 1e-3 2e-3 5e-2
REST_DIRS  ?= $(foreach dy,$(REST_DY1S),case-rest-dy$(dy))
REST_ARGS  ?=
GROUND_T   ?=

REST_JSON  := docs/verification/rest-layer.json
REST_PLOT  := docs/media/rest-layer.svg

.PHONY: run-rest rest-study rest-check readme-rest

run-rest: $(SOLVER_BIN) ## Flat molasses layer at rest on granite in REST_DIR (REST_DY1, MOLASSES_MU, GROUND_T)
	REST_DY1=$(REST_DY1) END_TIME=$(END_TIME) WRITE_INTERVAL=$(WRITE_INTERVAL) GROUND_T=$(GROUND_T) \
		bash scripts/prepare_rest_case.sh $(REST_DIR) $(MOLASSES_MU)
	$(MAKE) --no-print-directory CASE_DIR=$(REST_DIR) $(REST_DIR)/0/.stamp
	bash scripts/clean.sh $(REST_DIR)
	rm -f $(REST_DIR)/0/C $(REST_DIR)/0/C.gz
	$(call foam,$(call centres_cmd,$(REST_DIR)))
	$(call foam,cd $(REST_DIR) && $(SOLVER_NAME) 2>&1 | tee log.$(SOLVER_NAME))

rest-study: ## run-rest for each first cell of REST_DY1S (default 0.5, 1, 2 and 50 mm)
	$(foreach dy,$(REST_DY1S),$(MAKE) --no-print-directory run-rest REST_DIR=case-rest-dy$(dy) REST_DY1=$(dy) &&) true

rest-check: ## Compare the rest layers of REST_DIRS with erfc and the 1D column
	uv run python -m post.rest_layer $(REST_DIRS) $(REST_ARGS)

readme-rest: ## Write the rest-study comparison to docs/verification/rest-layer.json and docs/media/rest-layer.svg
	uv run python -m post.rest_layer $(foreach dy,$(REST_DY1S),case-rest-dy$(dy)) \
		--json $(REST_JSON) --plot $(REST_PLOT)

# -----------------------------------------------------------------------------
# cooling.mk - the 1D cooling column of #9 (host: uv; no OpenFOAM)
#
#   cooling-runs  run every scenario of cooling/scenario.py (both days, six
#                 layer thicknesses, the paths and one-at-a-time changes) and
#                 write the summary to COOLING_SUMMARY and the figures
#                 docs/media/cooling-*.svg; the revision written into both is
#                 the last commit of cooling/, marked -dirty if cooling/ has
#                 changes that are not committed
#   cooling-anim  the heat maps of both days over 12 h (#12): frames, mp4 and
#                 GIF into COOLING_ANIM_DIR (python -m cooling.animate; needs
#                 ffmpeg). To keep the frames on another disk, make it a symlink
#   readme-cooling-gif  cooling-anim + copy the GIF to docs/media for the README
#   readme-viscosity    the viscosity sources against the seven variants of the
#                 runs to VISCOSITY_FIGURE (python -m cooling.viscosity_sources);
#                 the revision is that of cooling-runs
#
# Example: make cooling-runs COOLING_JOBS=4
#          make cooling-anim COOLING_ANIM_ARGS='--thickness 0.02'
#          make cooling-anim COOLING_ANIM_ARGS='--at 18:40 00:40'   # stills only
# -----------------------------------------------------------------------------

COOLING_JOBS     ?= $(shell nproc 2>/dev/null || echo 1)
COOLING_SUMMARY  := docs/cooling/summary.json
COOLING_FIGURES  := docs/media
COOLING_REVISION  = $(shell git log -1 --format=%h -- cooling)$(if $(shell git status --porcelain -- cooling),-dirty)

COOLING_ANIM_DIR  ?= anim-cooling
COOLING_ANIM_ARGS ?=
COOLING_GIF       := docs/media/cooling-heatmap.gif
VISCOSITY_FIGURE  := docs/media/viscosity-sources.svg

.PHONY: cooling-runs cooling-anim readme-cooling-gif readme-viscosity

cooling-runs: ## Run the cooling-column scenarios (#9): summary to docs/cooling, figures to docs/media
	uv run python -m cooling.scenario --json $(COOLING_SUMMARY) --figures $(COOLING_FIGURES) \
		--revision $(COOLING_REVISION) --jobs $(COOLING_JOBS)

cooling-anim: ## Heat maps of the cooling column over 12 h (#12): frames, mp4 and GIF into COOLING_ANIM_DIR
	uv run python -m cooling.animate --out $(COOLING_ANIM_DIR) --revision $(COOLING_REVISION) $(COOLING_ANIM_ARGS)

readme-cooling-gif: cooling-anim ## Copy the GIF of cooling-anim to docs/media for the README
	mkdir -p docs/media
	cp $(COOLING_ANIM_DIR)/cooling-heatmap.gif $(COOLING_GIF)

readme-viscosity: ## Plot the viscosity sources against the variants of the runs to docs/media/viscosity-sources.svg
	uv run python -m cooling.viscosity_sources --out $(VISCOSITY_FIGURE) --revision $(COOLING_REVISION)

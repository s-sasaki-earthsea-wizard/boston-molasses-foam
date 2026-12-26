# -----------------------------------------------------------------------------
# talk.mk - figures and clips of the talk (lt-slides/), with Japanese labels
#
#   talk-fonts   TTFs of the deck into lt-slides/.cache/fonts (the figures draw
#                with them); runs lt-slides/scripts/subset-fonts.sh
#   talk-figures front speed of README_PRIOR_DIRS against the 35 mph, and the
#                drag on a leg, to TALK_FIG_DIR (finished runs only)
#                (post/talk_figures.py)
#   anim-spread  the tank seen from above, 0-600 s, by viscosity (clip B of
#                #13): the wedges SPREAD_ROUND as discs, the slices
#                SPREAD_STRAIGHT as strips; frames, mp4 and GIF in SPREAD_OUT
#                (post/spread.py; host: uv, ffmpeg)
#   talk-spread  anim-spread + its GIF to TALK_FIG_DIR/spread.gif
#
# The slices at 3.7 and 200 Pa s are run with
#   make run-tank TANK_GEOMETRY=slice MOLASSES_MU=jan-sharp-exp2 \
#       TANK_DIR=case-tank-slice-jan-sharp-exp2-dy50-600s    (and high)
# -----------------------------------------------------------------------------

TALK_FIG_DIR    := lt-slides/slides-jp/assets/figures
TALK_FONT       := lt-slides/.cache/fonts/ZenMaruGothic-Bold.ttf
SPREAD_VARIANTS ?= jan-sharp-exp2 central high
SPREAD_ROUND    ?= $(foreach v,$(SPREAD_VARIANTS),case-tank-wedge-$(v)-dy50-600s)
SPREAD_STRAIGHT ?= $(foreach v,$(SPREAD_VARIANTS),case-tank-slice-$(v)-dy50-600s)
SPREAD_OUT      ?= $(firstword $(SPREAD_ROUND))/postProcessing/spread
SPREAD_ARGS     ?=

.PHONY: talk-fonts talk-figures anim-spread talk-spread

talk-fonts: ## Fetch the fonts of the slides and subset them (lt-slides/scripts/subset-fonts.sh)
	$(MAKE) --no-print-directory -C lt-slides fonts

$(TALK_FONT):
	$(MAKE) --no-print-directory talk-fonts

talk-figures: $(TALK_FONT) ## Japanese figures of the slides to lt-slides/slides-jp/assets/figures (finished runs only)
	@for d in $(README_PRIOR_DIRS); do test -f $$d/0/.stamp || { echo "Error: $$d has no results" >&2; exit 1; }; done
	$(foreach d,$(README_PRIOR_DIRS),$(call need_centres,$(d)))
	uv run python -m post.talk_figures speed $(README_PRIOR_DIRS) --out $(TALK_FIG_DIR)/front-speed.svg
	uv run python -m post.talk_figures leg --out $(TALK_FIG_DIR)/leg-drag.svg

anim-spread: $(TALK_FONT) ## The tank from above, 0-600 s, by viscosity: frames, mp4 and GIF in SPREAD_OUT (host: uv, ffmpeg)
	@for d in $(SPREAD_ROUND) $(SPREAD_STRAIGHT); do test -f $$d/0/.stamp || { echo "Error: $$d has no results" >&2; exit 1; }; done
	$(foreach d,$(SPREAD_ROUND) $(SPREAD_STRAIGHT),$(call need_centres,$(d)))
	uv run python -m post.spread --round $(SPREAD_ROUND) --straight $(SPREAD_STRAIGHT) --out $(SPREAD_OUT) $(SPREAD_ARGS)

talk-spread: anim-spread ## Copy the GIF of the view from above to lt-slides/slides-jp/assets/figures/spread.gif
	install -m 644 $(SPREAD_OUT)/spread.gif $(TALK_FIG_DIR)/spread.gif

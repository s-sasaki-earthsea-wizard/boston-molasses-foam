# -----------------------------------------------------------------------------
# talk.mk - figures of the talk (lt-slides/), with Japanese labels
#
#   talk-fonts   TTFs of the deck into lt-slides/.cache/fonts (the figures draw
#                with them); runs lt-slides/scripts/subset-fonts.sh
#   talk-figures front speed of README_PRIOR_DIRS against the 35 mph, and the
#                drag on a leg, to TALK_FIG_DIR (finished runs only)
#                (post/talk_figures.py)
# -----------------------------------------------------------------------------

TALK_FIG_DIR    := lt-slides/slides-jp/assets/figures
TALK_FONT       := lt-slides/.cache/fonts/ZenMaruGothic-Bold.ttf

.PHONY: talk-fonts talk-figures

talk-fonts: ## Fetch the fonts of the slides and subset them (lt-slides/scripts/subset-fonts.sh)
	$(MAKE) --no-print-directory -C lt-slides fonts

$(TALK_FONT):
	$(MAKE) --no-print-directory talk-fonts

talk-figures: $(TALK_FONT) ## Japanese figures of the slides to lt-slides/slides-jp/assets/figures (finished runs only)
	@for d in $(README_PRIOR_DIRS); do test -f $$d/0/.stamp || { echo "Error: $$d has no results" >&2; exit 1; }; done
	$(foreach d,$(README_PRIOR_DIRS),$(call need_centres,$(d)))
	uv run python -m post.talk_figures speed $(README_PRIOR_DIRS) --out $(TALK_FIG_DIR)/front-speed.svg
	uv run python -m post.talk_figures leg --out $(TALK_FIG_DIR)/leg-drag.svg

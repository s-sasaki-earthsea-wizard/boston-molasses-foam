# Slides of the talk: the molasses flood, checked by computation

The slides of a talk at the VRChat physics meetup (物理学集会) on 23 January 2027, about 30 minutes, on the dam break of the Boston molasses tank.
They are a [reveal.js](https://revealjs.com/) deck in Japanese, written as Markdown in `slides-jp/index.html`, and still a draft.

## Usage

Run these in `lt-slides/`.

| Target               | What it does                                                                                          |
| -------------------- | ----------------------------------------------------------------------------------------------------- |
| `make serve`         | Serve `slides-jp/` at <http://localhost:8000> (`PORT=` and `HOST=` on the command line)               |
| `make fonts`         | Subset the web fonts to the characters of `slides-jp/index.html`; run it after editing the slides     |
| `make pdf`           | Export the deck to `slides-jp/slides-jp.pdf` with decktape (not versioned)                            |
| `make update-reveal` | Vendor reveal.js again from its npm release (see the comment at the top of `scripts/update-reveal.sh`) |

KaTeX is loaded from jsDelivr, so the math needs the network.
The rules for writing the slides (size, chapters, parts, math in Markdown, the check of the fit) are in [CLAUDE.md](CLAUDE.md).

## Figures and numbers

- `slides-jp/assets/results` is a symlink to [`docs/media`](../docs/media) of this repository.
  The slides show the figures and animations of the README as committed, so a `make readme-*` target that redraws one changes the slides as well.
  It is not called `media`, as the `.gitignore` here ignores `media` and `docs`.
- `slides-jp/assets/figures/front-speed.svg`, `leg-drag.svg` and `spread.gif` are drawn for the slides, with Japanese labels, from the same runs.
  `make talk-figures` and `make talk-spread` in the root of the repository write them (`post/talk_figures.py`, `post/spread.py`).
- `slides-jp/assets/images/molasses-flood-tank-scale.png` is a photo from Wikimedia Commons by Jacione, under CC BY-SA 4.0 (see [NOTICE](NOTICE)).
  It is the original file; keep it uncropped and unedited, as sharing an adapted version would fall under the same license.
- `slides-jp/assets/figures/setup.svg`, the schematic of Steps 1–5, is a copy of `images/overview/setup.svg` of the wiki at commit `1c73a347bb9dc2310499c80af99c9d7507ca8523`.
  No slide uses it at the moment.
- The numbers come from the README at `fbc221b65e87c040bf3e08f1a5572143ffc721d9` and the Overview-in-Japanese page of the wiki; the appendix slide 「数字と図の版」 says which.
  The two slices at 3.7 and 200 Pa·s were run for the view from above and are used there only.

## Origin and license

This directory comes from [lt-slide-template](https://github.com/s-sasaki-earthsea-wizard/lt-slide-template) at commit `811d0cffb8994fed0600fe9b8f001eb8bf34d4ed`, without its history.
The parts from the template are under the Apache License 2.0 ([LICENSE](LICENSE)).
The text of the slides and the figures of the talk are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
reveal.js, the fonts and the photo keep their own licenses, and the other images in `slides-jp/assets/images` are not covered by any of these.
See [NOTICE](NOTICE), [License](../README.md#license) for the rest of this repository, and [Data credits](../README.md#data-credits) for the data the figures draw on.

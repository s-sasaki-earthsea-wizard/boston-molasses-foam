# -----------------------------------------------------------------------------
# zenodo.mk - the dataset of the runs on Zenodo (#28)
#
# The description of the dataset is in zenodo/$(ZENODO_DATASET)/; packaging and
# upload are done by zenodo-dataset-publisher, which uv fetches at the tag
# ZENODO_VERSION (host: uv; no installation):
# https://github.com/s-sasaki-earthsea-wizard/zenodo-dataset-publisher
#
#   zenodo-list     count the files of each archive
#   zenodo-package  build the archives in ZENODO_OUT
#   zenodo-verify   read the package back and check every checksum
#   zenodo-draft    create or update the draft on ZENODO_ENV (sandbox/production)
#   zenodo-status   compare the draft with the package
#   zenodo-publish  publish the draft; needs CONFIRM and SUMS_SHA256
#
# ZENODO_ROOT holds the case-* directories or symlinks; they are only read.
# ZENODO_OUT needs about 30 GB: make dist a symlink to a large disk first,
# or set ZENODO_OUT.
# -----------------------------------------------------------------------------

ZENODO_VERSION ?= v0.2.0
ZENODO_DATASET ?= boston-molasses-foam-v1
ZENODO_ROOT    ?= .
ZENODO_OUT     ?= dist/zenodo/$(ZENODO_DATASET)
ZENODO_ENV     ?= sandbox
ZENODO_ARGS    ?=
CONFIRM        ?=
SUMS_SHA256    ?=

ZENODO_TOOL    = uvx --from git+https://github.com/s-sasaki-earthsea-wizard/zenodo-dataset-publisher@$(ZENODO_VERSION) zenodo-dataset
ZENODO_CONFIG  = --config "zenodo/$(ZENODO_DATASET)/dataset.toml"

.PHONY: zenodo-list zenodo-package zenodo-verify zenodo-draft zenodo-status zenodo-publish

zenodo-list: ## Count the files of each archive of the Zenodo dataset (host: uv)
	$(ZENODO_TOOL) list $(ZENODO_CONFIG) --root "$(ZENODO_ROOT)"

zenodo-package: ## Build the Zenodo archives in ZENODO_OUT, ~30 GB (ZENODO_ARGS=--resume keeps finished ones)
	$(ZENODO_TOOL) build $(ZENODO_CONFIG) --root "$(ZENODO_ROOT)" --out-dir "$(ZENODO_OUT)" $(ZENODO_ARGS)

zenodo-verify: ## Read the Zenodo package back and check every checksum
	$(ZENODO_TOOL) verify --out-dir "$(ZENODO_OUT)"

zenodo-draft: ## Create or update the draft on ZENODO_ENV (default sandbox); publishes nothing
	$(ZENODO_TOOL) draft $(ZENODO_CONFIG) --out-dir "$(ZENODO_OUT)" --env $(ZENODO_ENV)

zenodo-status: ## Compare the draft on ZENODO_ENV with the package
	$(ZENODO_TOOL) status $(ZENODO_CONFIG) --out-dir "$(ZENODO_OUT)" --env $(ZENODO_ENV)

zenodo-publish: ## Publish the draft (CONFIRM=<id> SUMS_SHA256=<sha256>); a DOI cannot be undone
	$(ZENODO_TOOL) publish $(ZENODO_CONFIG) --out-dir "$(ZENODO_OUT)" --env $(ZENODO_ENV) \
		--confirm "$(CONFIRM)" --sums-sha256 "$(SUMS_SHA256)"

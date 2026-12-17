.PHONY: download-human reproduce-human verify-human train-human discover-human
export PYTHONPATH := $(CURDIR)
export MPLBACKEND := Agg
export MPLCONFIGDIR ?= $(CURDIR)/artifacts/.matplotlib
export XDG_CACHE_HOME ?= $(CURDIR)/artifacts/.cache
PYTHON := $(CURDIR)/.venv/bin/python
RAW := $(CURDIR)/raw_data/human
OUT ?= $(CURDIR)/artifacts/human_deepm6aseq
REF := $(CURDIR)/results/human_deepm6aseq

download-human:
	"$(PYTHON)" -m src.human.download "$(RAW)"

reproduce-human: download-human
	"$(PYTHON)" -m src.human.replay "$(OUT)"

verify-human:
	"$(PYTHON)" -m src.human.verify "$(OUT)" "$(REF)"

train-human: download-human
	"$(PYTHON)" -m src.human.replay "$(OUT)-training" --train

discover-human: download-human
	"$(PYTHON)" -m src.human.download "$(RAW)" --discovery
	"$(PYTHON)" -m src.human.replay "$(OUT)-discovery" --discover

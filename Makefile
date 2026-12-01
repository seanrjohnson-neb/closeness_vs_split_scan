# Hornung & Terrapon closeness vs. domainator split-event scanning: the whole benchmark.
#
# Normally run through the container (see README.md):
#     apptainer run hornung_benchmark.sif <out-dir> [target ...] [VAR=value ...]
# which calls this Makefile with OUT=<out-dir> and DATA=<repo>/data/hdf.
#
#   make all        everything below, in order (~9 h on a 10-core desktop)
#   make smoke      a few-minute end-to-end check on two small networks
#
#   make sweeps     exact Rust closeness sweeps of the 7 networks (inputs to the analysis)
#   make bench      timings: domainator (Python), domainatoredux, Rust closeness (~30 min)
#   make baselines  scipy and networkx closeness timings (~2.5 h)
#   make validate   Rust vs scipy vs networkx closeness agreement
#   make analyze    information-content analysis
#   make scaling    synthetic size series, spanning-tree file sizes (~5.5 h)
#   make parity     complete split-event lists, domainator vs domainatoredux, every network
#   make figures    all figures and summary tables
#
# Outputs: $(OUT)/results, $(OUT)/figures, $(OUT)/logs, $(OUT)/system.json.
# Scratch (copies of the inputs, synthetic networks, tool outputs; ~10 GB): $(WORK).
# Timed targets must not overlap: never use -j, and keep the machine otherwise idle.
# make cannot handle spaces in target paths: OUT and WORK must not contain spaces (the
# container's runner cds into the output folder and passes OUT=. to get around this).

SHELL       := /bin/bash
CODE        := $(patsubst %/,%,$(dir $(abspath $(lastword $(MAKEFILE_LIST)))))
OUT         ?= run
DATA        ?= $(CODE)/data/hdf
WORK        ?= $(OUT)/work
PY          ?= python3 -I
CLOSENESS   ?= closeness_sweep
DUX         ?= domainatoredux
NETS        ?= GH55 GH68 PL26 GH54 GH45 GH19 GH51
REPEATS     ?= 3
SCALING_NETWORKS ?=
GML_DIR     ?=

R           := $(OUT)/results
F           := $(OUT)/figures
S           := $(CODE)/scripts
export HB_OUT  := $(abspath $(OUT))
export HB_WORK := $(abspath $(WORK))
export HB_DATA := $(abspath $(DATA))
export HB_NETS := $(NETS)
# numba (domainator) and matplotlib need writable caches; the container image is read-only.
export NUMBA_CACHE_DIR ?= $(abspath $(WORK))/cache/numba
export MPLCONFIGDIR    ?= $(abspath $(WORK))/cache/matplotlib
# No timed Python path calls BLAS/OpenMP, but their idle worker threads spin and inflate the
# measured CPU time (not the wall time). Rust tools (rayon) and numba are unaffected.
export OMP_NUM_THREADS      := 1
export OPENBLAS_NUM_THREADS := 1
export MKL_NUM_THREADS      := 1
GRID_MAX    := 180
base         = $(shell $(PY) $(S)/cfg.py $(1) base_cutoff)

# Python baselines: --sample K = K evenly spaced thresholds; --sources S = BFS from S
# random nodes per threshold, scaled by n/S (omitted = all thresholds / all sources).
SCIPY_ARGS_GH45 := --sample 10
SCIPY_ARGS_GH19 := --sample 10 --sources 500
SCIPY_ARGS_GH51 := --sample 10 --sources 500
NX_ARGS_PL26 := --sample 10
NX_ARGS_GH68 := --sample 10 --sources 200
NX_ARGS_GH54 := --sample 10 --sources 200
NX_ARGS_GH45 := --sample 10 --sources 200
NX_ARGS_GH19 := --sample 10 --sources 50 --max-edges 8e6
NX_ARGS_GH51 := --sample 10 --sources 50 --max-edges 8e6
ifdef SMOKE
scipy_args = --sample 3
nx_args    = --sample 2 --sources 20
else
scipy_args = $(SCIPY_ARGS_$(1))
nx_args    = $(NX_ARGS_$(1))
endif

.PHONY: all smoke system work warmup sweeps bench baselines scipy networkx validate analyze \
        scaling parity figures hdf-from-gml
.DELETE_ON_ERROR:

all: system sweeps bench baselines validate analyze scaling parity figures

smoke:
	$(MAKE) -f $(CODE)/Makefile all SMOKE=1 NETS="GH55 PL26" REPEATS=1 \
	    SCALING_NETWORKS="A_n2500 B_n5000 C_k250"

# --- run record and inputs ---------------------------------------------------------------
system: $(OUT)/system.json
$(OUT)/system.json:
	mkdir -p $(R) $(F) $(OUT)/logs && $(PY) $(S)/system_info.py > /dev/null && echo "wrote $@"

work: $(NETS:%=$(WORK)/%.hdf)
# DATA is used only inside this (quoted) recipe, so it may contain spaces; make targets may not.
$(WORK)/%.hdf:
	mkdir -p $(WORK) && cp "$(DATA)/$*.hdf" $@

# Compile domainator's numba kernels into NUMBA_CACHE_DIR before anything is timed.
warmup: $(WORK)/.warm
$(WORK)/.warm: $(WORK)/GH55.hdf
	mkdir -p $(WORK)/warmup && domainator matrix_report -i $< --html_out $(WORK)/warmup/mr.html \
	    --json_out $(WORK)/warmup/mr.json > /dev/null && \
	domainator build_ssn -i $< --threshold 0 --html_out $(WORK)/warmup/ssn.html > /dev/null && touch $@

# --- exact closeness sweeps (inputs to the analysis) -------------------------------------
sweeps: $(NETS:%=$(R)/closeness/%.tsv)
$(R)/closeness/%.tsv: $(WORK)/%.hdf
	mkdir -p $(@D) && $(CLOSENESS) -i $< -o $@ --min $(call base,$*) --max $(GRID_MAX) \
	    --json-out $(@:.tsv=.json)

# --- timings ------------------------------------------------------------------------------
bench: $(R)/timing_runs.tsv
$(R)/timing_runs.tsv: $(NETS:%=$(WORK)/%.hdf) $(WORK)/.warm $(OUT)/system.json
	set -o pipefail && $(PY) $(S)/bench_timing.py --work $(WORK) --networks $(NETS) \
	    --closeness-bin $(CLOSENESS) --domainatoredux $(DUX) --repeats $(REPEATS) \
	    --out $@ 2>&1 | tee $(OUT)/logs/bench.log

baselines: scipy networkx
scipy: $(NETS:%=$(R)/closeness_scipy/%.tsv)
$(R)/closeness_scipy/%.tsv: $(WORK)/%.hdf
	mkdir -p $(@D) && set -o pipefail && $(PY) $(S)/closeness_scipy.py $< -o $@ \
	    --min $(call base,$*) --max $(GRID_MAX) $(call scipy_args,$*) 2>&1 | tee $(@:.tsv=.log)
networkx: $(NETS:%=$(R)/closeness_networkx/%.tsv)
$(R)/closeness_networkx/%.tsv: $(WORK)/%.hdf
	mkdir -p $(@D) && set -o pipefail && $(PY) $(S)/closeness_networkx.py $< -o $@ \
	    --min $(call base,$*) --max $(GRID_MAX) $(call nx_args,$*) 2>&1 | tee $(@:.tsv=.log)

# --- checks and analysis -----------------------------------------------------------------
validate: $(R)/validation.tsv
$(R)/validation.tsv: $(NETS:%=$(R)/closeness/%.tsv) $(NETS:%=$(R)/closeness_scipy/%.tsv) \
                     $(NETS:%=$(R)/closeness_networkx/%.tsv)
	$(PY) $(S)/validate.py

analyze: $(R)/information_summary.tsv
$(R)/information_summary.tsv: $(NETS:%=$(R)/closeness/%.tsv) $(NETS:%=$(WORK)/%.hdf)
	$(PY) $(S)/analyze_information.py --work $(WORK)

# Synthetic networks are generated into $(WORK)/synth (up to 240M edges each; not kept).
scaling: $(R)/scaling/networks.tsv
# GH51 is the score reference for the synthetic networks; NETS are measured for file_sizes.tsv
$(R)/scaling/networks.tsv: $(sort $(WORK)/GH51.hdf $(NETS:%=$(WORK)/%.hdf)) $(WORK)/.warm $(OUT)/system.json
	mkdir -p $(@D) && set -o pipefail && $(PY) $(S)/bench_scaling.py --work $(WORK)/synth \
	    --closeness-bin $(CLOSENESS) --domainatoredux $(DUX) \
	    $(if $(SCALING_NETWORKS),--networks $(SCALING_NETWORKS)) 2>&1 | tee $(OUT)/logs/scaling.log

# matrix_report lists only the strongest 500 split events by default; compare complete lists.
parity: $(R)/split_event_parity.tsv
$(R)/split_event_parity.tsv: $(NETS:%=$(WORK)/%.hdf) $(R)/scaling/networks.tsv
	set -o pipefail && $(PY) $(S)/check_split_event_parity.py --work $(WORK) \
	    --domainatoredux $(DUX) 2>&1 | tee $(OUT)/logs/parity.log

figures: $(R)/information_summary.tsv $(R)/timing_runs.tsv $(R)/validation.tsv $(R)/scaling/networks.tsv
	$(PY) $(S)/summarize_timing.py
	$(PY) $(S)/plot_timing.py
	$(PY) $(S)/plot_comparison.py
	$(PY) $(S)/plot_scaling.py

# --- regenerate the HDF inputs from the authors' GML networks (not part of `all`) --------
hdf-from-gml: $(NETS:%=$(OUT)/hdf/%.hdf)
$(OUT)/hdf/%.hdf:
	@test -n "$(GML_DIR)" || { echo "set GML_DIR to the folder holding the authors' GML files"; exit 2; }
	mkdir -p $(@D) && $(PY) $(S)/gml_to_hdf.py "$(GML_DIR)/$$($(PY) $(S)/cfg.py $* gml)" -o $@ \
	    --zero-evalue-score $$($(PY) $(S)/cfg.py zero_evalue_score)

"""Paths of the WRF-Chem column comparison scripts.

Every path is taken from, in this order:
  1. the environment variable named below;
  2. the same key in validation/wrfchem-column/config.json, if that file exists (it is ignored by git: copy
     config.example.json and edit it);
  3. the default below.
A path without a default must be set before a script that needs it runs; the script then stops with a message
naming the variable.

  key                    environment variable      default / meaning
  data                   EQWEFIC_DATA              /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic
                                                   EqWeFiC's data directory on the Illinois Campus Cluster: the
                                                   instrumented WRF-Chem build and its run directory
                                                   (chem170_full/), replay_column.py (chem170_full/), the MOSAIC
                                                   dumps (dumps/chem170_full_mosaic/) and the WRF-Chem build image
                                                   (apptainer/wrf-chem-build.sif).
  wrf_run                WRFCHEM_COLUMN_RUN        (none) the WRF-Chem run that jobs/wrf_span.sh writes: dumps/ (the
                                                   per-call esm_dump_<process>_<call>.json files) and the one-minute
                                                   history wrfout_d01_1997-06-20_12:00:00.
  forcing                WRFCHEM_COLUMN_FORCING    (optional) one compressed file holding only the dump variables
                                                   multistep/stepdata.py reads (examples/chem-column's
                                                   extract_forcing.py writes it); when set, it replaces dumps/.
  cases                  WRFCHEM_COLUMN_CASES      (none) the directory that holds the cases (the analysis scripts
                                                   name a case by its directory name there).
  runs                   WRFCHEM_COLUMN_RUNS       the cases directory: where stand-alone run outputs of the
                                                   tolerance and drift studies were written.
  run_plan               RUN_PLAN                  (none) EarthSciIntegrator's run_plan binary
                                                   (rust: cargo build --release -p earthsci-integrator
                                                   --example run_plan).
  astem_tape             WRF_ASTEM_TAPE            (none) a WRF-Chem ASTEM tape (ESM_ASTEM_TAPE), only for the
                                                   non-volatile and per-gas test generators in model_edits/.
"""
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]          # the EqWeFiC checkout this directory is in
TOOLS = REPO / "tools"          # EqWeFiC's tools/ (esm_dump.py, fill_emissions_tests.py, esm_compact_json.py)

_ENV = {"data": "EQWEFIC_DATA", "wrf_run": "WRFCHEM_COLUMN_RUN", "cases": "WRFCHEM_COLUMN_CASES",
        "runs": "WRFCHEM_COLUMN_RUNS", "run_plan": "RUN_PLAN", "astem_tape": "WRF_ASTEM_TAPE",
        "forcing": "WRFCHEM_COLUMN_FORCING"}
_DEFAULT = {"data": "/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic"}
_FILE = HERE / "config.json"
_CFG = json.loads(_FILE.read_text()) if _FILE.exists() else {}

WRFOUT_NAME = "wrfout_d01_1997-06-20_12:00:00"


def get(key):
    """The path for `key`, or a SystemExit naming the variable to set."""
    v = os.environ.get(_ENV[key]) or _CFG.get(key)
    if not v and key == "runs":
        return get("cases")
    v = v or _DEFAULT.get(key)
    if not v:
        raise SystemExit(f"set {_ENV[key]} (or '{key}' in {_FILE}); see {HERE / 'wrfchem_paths.py'}")
    return str(v)


def get_optional(key):
    """The path for `key`, or None when it is not set (no default)."""
    return os.environ.get(_ENV[key]) or _CFG.get(key) or _DEFAULT.get(key)


def data():
    return get("data")


def dumps():
    return os.path.join(get("wrf_run"), "dumps")


def wrfout():
    return os.path.join(get("wrf_run"), WRFOUT_NAME)


def case(name):
    """A case directory: `name` itself if it is a path that exists, else <cases>/<name>."""
    return name if os.path.isdir(name) else os.path.join(get("cases"), name)


def runs(*parts):
    return os.path.join(get("runs"), *parts)

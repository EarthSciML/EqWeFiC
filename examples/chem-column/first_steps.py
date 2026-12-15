#!/usr/bin/env python3
"""The run config of chemistry steps 1 and 2: the case's run config without vertical mixing and dry deposition.

  first_steps.py <run config> <out run config>

WRF-Chem calls dry_dep_driver, which mixes the column (vertmx, gases and particles) and applies dry deposition at the
ground with dry_dep_driver's epsilc floors around it, only from the third chemistry step (chem_driver.F: ktau > 2).
This moves the nodes that do that work (the floor maps `mix_floor`, the gas-mixing leaf `gas_mix` and the
particle-mixing leaf `particle_mix`) into an `every` node whose first firing lies far beyond the run, so they
never run. They stay in the schedule so that the plan reads the same parameters as the case's plan; the driver
does not send the dry-deposition inputs at steps 1 and 2, which WRF-Chem does not have there.
"""
import json
import sys

NEVER = 1.0e12  # s: the every node's period and first firing time, far beyond a 60 s step
DRY_DEP = {"mix_floor", "gas_mix", "particle_mix"}


def is_dry_dep(node):
    return node.get("map") in DRY_DEP or node.get("leaf") in DRY_DEP


def main():
    src, out = sys.argv[1], sys.argv[2]
    rc = json.load(open(src))
    seq = rc["schedule"]["sequence"]
    idx = [i for i, n in enumerate(seq) if is_dry_dep(n)]
    if not idx or idx != list(range(idx[0], idx[-1] + 1)):
        raise SystemExit(f"{src}: expected one contiguous run of {sorted(DRY_DEP)} nodes, found positions {idx}")
    moved = seq[idx[0]:idx[-1] + 1]
    never = {"id": "dry_dep_driver_from_step_3", "every": {"sequence": moved}, "period": NEVER, "phase": NEVER}
    rc["schedule"]["sequence"] = seq[:idx[0]] + [never] + seq[idx[-1] + 1:]
    rc["description"] = (rc.get("description", "") + " Steps 1 and 2: vertical mixing and dry deposition never run "
                         "(WRF-Chem calls dry_dep_driver from ktau 3).").strip()
    json.dump(rc, open(out, "w"), indent=1)
    print(f"{out}: {len(moved)} nodes in a never-firing every node:",
          ", ".join(n.get("id") or n.get("leaf") or n.get("map") for n in moved))


if __name__ == "__main__":
    main()

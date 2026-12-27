"""Run a sample of the grid's columns one by one through the column's plan, and measure each.

  run_sample.py <case> <plan> <requests.jsonl> <out dir> [--repeat 2] [--limit N] [--profile] -- <run_plan command>

One `run_plan --serve` process serves the requests in order, <repeat> times over; <out dir>/costs.json has each
request's seconds and its user-mode instructions, counted by the processor in the server's process only (Linux
perf events), for each round. The first request is served once before that and not counted, since it includes what
the runner sets up on first use. --profile then runs each column in a process of its own with ESI_PROFILE and
keeps its counts (steps, iterations, factorizations) as <out dir>/profile_<column>.json. The times in those files
include the first use; for the split of the time, profile_all.json is one process that serves the first request and
then all columns, and profile_first.json one that serves the first request only: their difference is the columns.
Set ESD_ROOT as for any run of the plan. A column that fails does not stop the others; the exit status then is not 0.
"""
import argparse
import ctypes
import json
import os
from pathlib import Path
import struct
import subprocess
import time


class Instructions:
    """User-mode instructions of a process and the threads it starts from here on."""

    def __init__(self, pid):
        # struct perf_event_attr, version 0 of 64 bytes: hardware event 1 is retired instructions
        inherit, exclude_kernel, exclude_hv = 1 << 1, 1 << 5, 1 << 6
        attr = struct.pack("IIQQQQQIIQ", 0, 64, 1, 0, 0, 0, inherit | exclude_kernel | exclude_hv, 0, 0, 0)
        self.fd = ctypes.CDLL(None, use_errno=True).syscall(298, attr, pid, -1, -1, 0)
        if self.fd < 0:
            print(f"no instruction counts: {os.strerror(ctypes.get_errno())}", flush=True)

    def read(self):
        return struct.unpack("Q", os.read(self.fd, 8))[0] if self.fd >= 0 else 0


class Server:
    def __init__(self, command, plan, arrays, cwd, log, env=None):
        self.p = subprocess.Popen([*command, "--serve", "--array-parameters", ",".join(arrays), str(plan)], cwd=cwd,
                                  stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log, text=True,
                                  env={**os.environ, **(env or {})})

    def ask(self, request):
        self.p.stdin.write(json.dumps(request) + "\n")
        self.p.stdin.flush()
        answer = self.p.stdout.readline()
        if not answer:
            raise SystemExit(f"the runner ended with {self.p.wait()}")
        return json.loads(answer)

    def close(self):
        self.p.stdin.close()
        return self.p.wait()


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for n in ("case", "plan", "requests", "out"):
        p.add_argument(n, type=Path)
    p.add_argument("--repeat", type=int, default=2)
    p.add_argument("--limit", type=int)
    p.add_argument("--profile", action="store_true")
    p.add_argument("command", nargs="+")
    a = p.parse_args()
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    requests = [json.loads(line) for line in a.requests.open()][:a.limit]
    names = [r["json"][4:-5] for r in requests]
    operators = json.loads((a.plan / "plan.json").read_text())["operators"].values()
    states = {s for o in operators for s in o.get("writes", [])}
    arrays = sorted(k for k, v in requests[0]["values"].items() if isinstance(v, list) and k not in states)
    cwd = a.case / "couplings"
    with open(out / "serve.log", "w") as log:
        s = Server(a.command, a.plan.resolve(), arrays, cwd, log)
        # loading ends before the first answer; the counter then covers only what is served
        first = s.ask({**requests[0], "json": str(out / "first.json")})
        print("first request:", first, flush=True)
        counter = Instructions(s.p.pid)
        rounds = []
        for k in range(a.repeat):
            row = []
            for name, r in zip(names, requests):
                n0, t0 = counter.read(), time.perf_counter()
                answer = s.ask({"values": r["values"], **({"json": str(out / r["json"])} if k == 0 else {})})
                row.append({"seconds": time.perf_counter() - t0, "instructions": counter.read() - n0, **answer})
                print(k, name, row[-1], flush=True)
            rounds.append(row)
        s.close()
    cpu = next(x.split(":", 1)[1].strip() for x in open("/proc/cpuinfo") if x.startswith("model name"))
    (out / "costs.json").write_text(json.dumps({"processor": cpu, "columns": names, "rounds": rounds}, indent=1) + "\n")
    if a.profile:
        with open(out / "profile.log", "w") as log:
            served = {**{name: [r] for name, r in zip(names, requests)},
                      "first": requests[:1], "all": requests[:1] + requests}
            for name, rs in served.items():
                s = Server(a.command, a.plan.resolve(), arrays, cwd, log,
                           {"ESI_PROFILE": "1", "ESI_PROFILE_JSON": str(out / f"profile_{name}.json")})
                for r in rs:
                    s.ask({"values": r["values"]})
                s.close()
    failed = [n for k, n in enumerate(names) if not all(r[k]["ok"] for r in rounds)]
    if failed:
        raise SystemExit(f"{len(failed)} of {len(names)} columns failed: {' '.join(failed)}")


if __name__ == "__main__":
    main()

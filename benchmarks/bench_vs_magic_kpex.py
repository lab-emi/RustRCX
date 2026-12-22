#!/usr/bin/env python3
"""Black-box comparison of RustRCX with Magic and KPEX on foundry GDSII cells.

Magic and KPEX run only as external programs on the same GDSII files. Every tool gets
the same treatment on every case: one untimed warm-up run, then `--reps` timed runs, each
in a new empty directory so that no tool can reuse files of an earlier run (KPEX would
otherwise cache its LVS database). A tool stops early when its timed runs have used up
`--budget` seconds, but never before the first one. The receipt holds the median, every
single time, and the peak memory of the largest run.

Programs and PDKs are searched in this order:

  rustrcx  --rustrcx, $RUSTRCX_BIN, $CARGO_TARGET_DIR, .work/target/RustRCX, target
  magic    --magic, $MAGIC_BIN, PATH, ~/bin
  kpex     --kpex, $KPEX_BIN, PATH, ~/tools/klayout-pex/*
  PDKs     $RUSTEDA_IHP_ROOT, $RUSTEDA_SKY130_ROOT, $RUSTEDA_GF180_ROOT (one PDK each),
           $PDK_ROOT/<pdk>, ~/pdks

Anything missing stops the script with exit code 2 before the first run. A failed RustRCX
run gives exit code 1. The receipt goes to a scratch file unless `--out` names another, so
to refresh the published numbers pass

  --out benchmarks/results.json --out docs/benchmarks/results.json
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import platform
import re
import shutil
import signal
import statistics
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Any, Callable, NamedTuple

MODULE = Path(__file__).resolve().parents[1]
# Build outputs live next to the suite when RustRCX is its submodule.
SUITE = MODULE.parents[1] if (MODULE.parents[1] / "modules" / MODULE.name).is_dir() else None


class SetupError(RuntimeError):
    """A program, PDK or input file is missing."""


class Pdk(NamedTuple):
    env: str
    # The copy the published numbers used, and any other copy, below the home directory.
    pinned: str
    others: str


PDKS = {
    "ihp-sg13g2": Pdk(
        "RUSTEDA_IHP_ROOT",
        "pdks/ihp-open-pdk/3c3e3277d1e97fb9b4255e20ad86fec1d8a89f078f609274e917d1c5babb35b4"
        "/root/ihp-sg13g2",
        "pdks/ihp-open-pdk/*/root/ihp-sg13g2",
    ),
    "sky130A": Pdk(
        "RUSTEDA_SKY130_ROOT",
        "pdks/sky130/3f30905e77ada11356a5098441448049bb2084ef83d9dcb23642006b5acd1ec2"
        "/root/ciel/sky130/versions/e7a6777d157a9d94c7ac757457b9e4309e9e9000/sky130A",
        "pdks/sky130/*/root/ciel/sky130/versions/*/sky130A",
    ),
    "gf180mcuD": Pdk(
        "RUSTEDA_GF180_ROOT",
        "pdks/gf180mcu/ed7228f6a47790ce8d9f717d59513a0ae86a2c4e5d35bf605875e4b799dc0c09"
        "/root/share/pdk/gf180mcuD",
        "pdks/gf180mcu/*/root/share/pdk/gf180mcuD",
    ),
}

IHP_CELLS = "libs.ref/sg13g2_stdcell/gds/sg13g2_stdcell.gds"
SKY_CELLS = "libs.ref/sky130_fd_sc_hd/gds/sky130_fd_sc_hd.gds"
GF_CELLS = "libs.ref/gf180mcu_fd_sc_mcu7t5v0/gds/gf180mcu_fd_sc_mcu7t5v0.gds"


class Case(NamedTuple):
    name: str
    pdk: str
    gds: str
    cell: str
    substrate: frozenset[str]
    solve_3d: bool = False


IHP_SUB = frozenset({"VSS", "VSUBS", "GND"})
SKY_SUB = frozenset({"VGND", "VNB", "VSS", "VSUBS", "GND"})
GF_SUB = frozenset({"VSS", "VNW", "VPW", "VSUBS", "GND"})

CASES = [
    Case("ihp_sg13g2_inv_1", "ihp-sg13g2", IHP_CELLS, "sg13g2_inv_1", IHP_SUB, solve_3d=True),
    Case("ihp_sg13g2_nand2_1", "ihp-sg13g2", IHP_CELLS, "sg13g2_nand2_1", IHP_SUB, solve_3d=True),
    Case("ihp_sg13g2_dfrbp_1", "ihp-sg13g2", IHP_CELLS, "sg13g2_dfrbp_1", IHP_SUB),
    Case("sky130A_inv_1", "sky130A", SKY_CELLS, "sky130_fd_sc_hd__inv_1", SKY_SUB, solve_3d=True),
    Case("sky130A_dfxtp_1", "sky130A", SKY_CELLS, "sky130_fd_sc_hd__dfxtp_1", SKY_SUB),
    Case("gf180mcuD_inv_1", "gf180mcuD", GF_CELLS, "gf180mcu_fd_sc_mcu7t5v0__inv_1", GF_SUB,
         solve_3d=True),
    Case("ihp_sg13g2_rfcmim", "ihp-sg13g2", "libs.tech/palace/workflow/rfcmim_30x15x10_full.gds",
         "rfcmim", IHP_SUB),
    Case("ihp_sg13g2_sram_64x22", "ihp-sg13g2",
         "libs.ref/sg13g2_sram/gds/RM_IHPSG13_2P_64x22_c2.gds", "RM_IHPSG13_2P_64x22_c2", IHP_SUB),
]


# --------------------------------------------------------------- discovery


def find_program(name: str, named: str | None, env: str, places: list[Path]) -> Path:
    named = named or os.environ.get(env)
    if named:
        places = [Path(named).expanduser()]
    for place in places:
        if place.is_file() and os.access(place, os.X_OK):
            return place.absolute()
    searched = ", ".join(map(str, places)) or "PATH"
    raise SetupError(f"no `{name}` program found ({searched}); pass --{name} or set ${env}")


def find_rustrcx(named: str | None) -> Path:
    targets = [os.environ.get("CARGO_TARGET_DIR"), SUITE and SUITE / ".work/target/RustRCX",
               MODULE / "target"]
    places = [Path(t) / "release/rustrcx" for t in targets if t]
    return find_program("rustrcx", named, "RUSTRCX_BIN", places)


def find_external(name: str, named: str | None, env: str, below_home: str) -> Path:
    on_path = shutil.which(name)
    places = ([Path(on_path)] if on_path else []) + sorted(Path.home().glob(below_home))
    return find_program(name, named, env, places)


def find_pdk(name: str) -> Path:
    pdk = PDKS[name]
    if os.environ.get(pdk.env):
        places = [Path(os.environ[pdk.env]).expanduser()]
    else:
        shared = os.environ.get("PDK_ROOT")
        places = [Path(shared).expanduser() / name] if shared else []
        places += [Path.home() / pdk.pinned, *sorted(Path.home().glob(pdk.others))]
    for place in places:
        if (place / "libs.ref").is_dir():
            return place
    raise SetupError(f"no {name} PDK found; set ${pdk.env} or $PDK_ROOT")


def version_of(program: Path) -> str | None:
    res = subprocess.run([str(program), "--version"], capture_output=True, text=True, check=False)
    text = (res.stdout or res.stderr).strip()
    return text.splitlines()[0] if res.returncode == 0 and text else None


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


# ------------------------------------------------------------------ timing


class Run(NamedTuple):
    wall_ms: float
    peak_rss_mib: float
    stdout: str
    # Why the run failed, or None.
    error: str | None


def run_once(cmd: list[str], cwd: Path, env: dict[str, str], script: str, limit_s: float) -> Run:
    """Run one program to its end or to the time limit. Memory includes its child processes."""
    expired = threading.Event()

    def stop(pid: int) -> None:
        expired.set()
        try:
            os.killpg(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass

    with tempfile.TemporaryFile() as stdin, tempfile.TemporaryFile() as out, \
            tempfile.TemporaryFile() as err:
        stdin.write(script.encode())
        stdin.seek(0)
        start = time.perf_counter()
        proc = subprocess.Popen(cmd, cwd=cwd, env=env, stdin=stdin, stdout=out, stderr=err,
                                start_new_session=True)
        timer = threading.Timer(limit_s, stop, (proc.pid,))
        timer.start()
        _, status, usage = os.wait4(proc.pid, 0)
        wall_ms = (time.perf_counter() - start) * 1000.0
        timer.cancel()
        proc.returncode = os.waitstatus_to_exitcode(status)
        out.seek(0)
        err.seek(0)
        stdout, stderr = (f.read().decode(errors="replace") for f in (out, err))
    error = None
    if expired.is_set():
        error = f"no result within {limit_s:g} s"
    elif proc.returncode != 0:
        tail = "\n".join((stderr.strip() or stdout.strip()).splitlines()[-8:])
        error = f"exit code {proc.returncode}: {tail[-1500:]}"
    # Peak memory is in bytes on macOS and in KiB on Linux.
    unit = 1024.0**2 if sys.platform == "darwin" else 1024.0
    return Run(wall_ms, usage.ru_maxrss / unit, stdout, error)


class Method(NamedTuple):
    reps: int
    budget_s: float
    limit_s: float


def measure(
    start: Callable[[Path], tuple[list[str], dict[str, str], str]],
    netlist: Callable[[Path], Path | None],
    substrate: frozenset[str],
    method: Method,
    work: Path,
) -> tuple[dict[str, Any], list[Run]]:
    """One warm-up and the timed runs of one tool, each in its own directory."""
    timed: list[Run] = []
    spice = None
    for i in range(method.reps + 1):
        cwd = work / f"run{i}"
        cwd.mkdir(parents=True)
        cmd, env, script = start(cwd)
        run = run_once(cmd, cwd, {**os.environ, **env}, script, method.limit_s)
        written = netlist(cwd)
        if run.error is None and (written is None or not written.is_file()):
            run = run._replace(error="exit code 0, but no netlist was written")
        if run.error is not None:
            stage = "warm-up" if i == 0 else f"timed run {i}"
            return {"ok": False, "error": run.error, "failed_in": stage}, timed
        spice = parse_spice_summary(written, substrate)
        shutil.rmtree(cwd)
        if i > 0:
            timed.append(run)
            if sum(r.wall_ms for r in timed) >= method.budget_s * 1000.0:
                break
    return {
        "ok": True,
        "wall_ms": round(statistics.median(r.wall_ms for r in timed), 2),
        "wall_ms_runs": [round(r.wall_ms, 2) for r in timed],
        "peak_rss_mib": round(max(r.peak_rss_mib for r in timed), 2),
        "spice": spice,
    }, timed


# ---------------------------------------------------------------- netlists

SPICE_SCALE = {
    "a": 1e-18, "f": 1e-15, "p": 1e-12, "n": 1e-9, "u": 1e-6, "m": 1e-3,
    "k": 1e3, "meg": 1e6, "g": 1e9,
}


def parse_spice_val(token: str) -> float:
    m = re.match(r"^([+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?)(meg|[afpnumkg])?.*$",
                 token.strip().lower())
    if not m:
        return 0.0
    return float(m.group(1)) * SPICE_SCALE.get(m.group(2), 1.0)


def canonical_net(node: str) -> str:
    """Collapse distributed RC suffix (`Y_3`, `Y.$1.Metal1`, `Y.P0.nSD`, `Y/1`) to base net."""
    n = node.strip().split(".", 1)[0].split("/", 1)[0]
    # Strip RustRCX `_12` numeric node suffix while keeping real net names like `n0` intact.
    m = re.match(r"^(.+?)_\d+$", n)
    return m.group(1) if m else n


def parse_spice_summary(spice_path: Path, sub_names: frozenset[str]) -> dict[str, Any]:
    lines: list[str] = []
    for raw in spice_path.read_text(errors="replace").splitlines():
        s = raw.strip()
        if not s or s.startswith("*"):
            continue
        if s.startswith("+") and lines:
            lines[-1] += " " + s[1:].strip()
        else:
            lines.append(s)

    mos_count = mim_count = res_count = cap_count = 0
    total_r_ohm = total_cap_ff = ground_cap_ff = coupling_cap_ff = 0.0
    pair_caps_ff: dict[str, float] = {}
    net_total_ff: dict[str, float] = {}

    for line in lines:
        if line.startswith("."):
            continue
        toks = line.split()
        if len(toks) < 4:
            continue
        head = toks[0].lower()
        if head.startswith("c"):
            na, nb = canonical_net(toks[1]), canonical_net(toks[2])
            c_ff = parse_spice_val(toks[3]) * 1e15
            if c_ff <= 0.0:
                continue
            cap_count += 1
            total_cap_ff += c_ff
            a_sub = na.upper() in sub_names
            b_sub = nb.upper() in sub_names
            if a_sub or b_sub:
                ground_cap_ff += c_ff
                other = nb if a_sub else na
                if other.upper() not in sub_names:
                    net_total_ff[other] = net_total_ff.get(other, 0.0) + c_ff
            elif na != nb:
                coupling_cap_ff += c_ff
                net_total_ff[na] = net_total_ff.get(na, 0.0) + c_ff
                net_total_ff[nb] = net_total_ff.get(nb, 0.0) + c_ff
            if na != nb:
                k = "<->".join(sorted([na, nb]))
                pair_caps_ff[k] = pair_caps_ff.get(k, 0.0) + c_ff
        elif head.startswith("r"):
            r_ohm = parse_spice_val(toks[3])
            if r_ohm > 0.0:
                res_count += 1
                total_r_ohm += r_ohm
        elif head.startswith(("m", "x")):
            low = line.lower()
            if "cmim" in low or "mim" in low:
                mim_count += 1
            elif any(k in low for k in ("nmos", "pmos", "nfet", "pfet")):
                mos_count += 1

    top_nets = sorted(net_total_ff.items(), key=lambda kv: (-kv[1], kv[0]))[:16]
    top_pairs = sorted(pair_caps_ff.items(), key=lambda kv: (-kv[1], kv[0]))[:16]
    return {
        "mosfets": mos_count,
        "mims": mim_count,
        "res_elements": res_count,
        "cap_elements": cap_count,
        "total_r_ohm": round(total_r_ohm, 3),
        "total_cap_ff": round(total_cap_ff, 4),
        "ground_cap_ff": round(ground_cap_ff, 4),
        "coupling_cap_ff": round(coupling_cap_ff, 4),
        "net_count_in_spice": len(net_total_ff),
        "pair_count_in_spice": len(pair_caps_ff),
        "net_total_ff": {k: round(v, 4) for k, v in top_nets},
        "pair_caps_ff": {k: round(v, 4) for k, v in top_pairs},
    }


# ------------------------------------------------------------------- tools


def bench_rustrcx(
    binary: Path, gds: Path, case: Case, extra: list[str], method: Method, work: Path
) -> dict[str, Any]:
    cmd = [str(binary), "extract-gds", str(gds), "--cell", case.cell, "--pdk", case.pdk,
           "--mode", "rcc", "--out-spice", "out.spice", "--json", *extra]
    out, runs = measure(lambda cwd: (cmd, {}, ""), lambda cwd: cwd / "out.spice",
                        case.substrate, method, work)
    if not out["ok"]:
        return out
    reports = [json.loads(r.stdout) for r in runs]
    report = reports[-1]
    check = report.get("admittance_check")
    out.update({
        "internal_ms": round(statistics.median(r["elapsed_ms"] for r in reports), 2),
        "device": report["device"]["selected"],
        "nets": report["nets"],
        "shapes": report["shapes"],
        "mosfets": report["mosfets"],
        "c_gnd_ff": round(report["total_ground_ff"], 4),
        "c_coup_ff": round(report["total_coupling_ff"], 4),
        "r_tot_ohm": round(report["total_resistance_ohm"], 3),
    })
    if check:
        out["admittance_max_rel_err"] = check.get("max_relative_error")
    return out


def bench_magic(
    binary: Path, gds: Path, case: Case, pdk: Path, method: Method, work: Path
) -> dict[str, Any]:
    script = "\n".join([
        f"gds read {gds}", f"load {case.cell}", "extract all", "ext2sim labels on", "ext2sim",
        "ext2spice lvs", "ext2spice cthresh 0", "ext2spice -o out.spice", "quit -noprompt", "",
    ])
    cmd = [str(binary), "-dnull", "-noconsole", "-rcfile", str(magicrc_of(pdk))]
    env = {"PDK_ROOT": str(pdk.parent), "PDK": pdk.name}
    return measure(lambda cwd: (cmd, env, script), lambda cwd: cwd / "out.spice",
                   case.substrate, method, work)[0]


def bench_kpex(
    binary: Path, gds: Path, case: Case, pdk: Path, method: Method, work: Path
) -> dict[str, Any]:
    cmd = [str(binary), "extract", "--pdk", case.pdk, "--gds", str(gds), "--cell", case.cell,
           "--2.5D", "--mode", "RC", "--coupling", "coupled", "--out-dir", ".",
           "--tool-version-checks", "off"]
    env = {"PDK_ROOT": str(pdk.parent), "PDK": pdk.name}
    return measure(lambda cwd: (cmd, env, ""),
                   lambda cwd: next(cwd.rglob("*_k25d_pex_netlist.spice"), None),
                   case.substrate, method, work)[0]


def magicrc_of(pdk: Path) -> Path:
    return pdk / f"libs.tech/magic/{pdk.name}.magicrc"


# -------------------------------------------------------------------- main


def host_facts() -> dict[str, Any]:
    def sysctl(key: str) -> str | None:
        if not shutil.which("sysctl"):
            return None
        res = subprocess.run(["sysctl", "-n", key], capture_output=True, text=True, check=False)
        return res.stdout.strip() or None

    memory = sysctl("hw.memsize")
    mac = platform.mac_ver()[0]
    return {
        "cpu": sysctl("machdep.cpu.brand_string") or platform.machine(),
        "logical_cores": os.cpu_count(),
        "ram_gib": int(memory) // 1024**3 if memory else None,
        "os": f"macOS {mac}" if mac else platform.platform(),
        "load_average_1min": round(os.getloadavg()[0], 2),
    }


def describe(result: dict[str, Any], base_ms: float | None = None) -> str:
    if not result["ok"]:
        return f"FAILED ({result['error'].splitlines()[0][:60]})"
    text = f"{result['wall_ms']:.1f} ms, {result['peak_rss_mib']:.1f} MiB"
    return text + (f" ({result['wall_ms'] / base_ms:.1f}x)" if base_ms else "")


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--rustrcx", metavar="PATH", help="release binary to measure")
    parser.add_argument("--magic", metavar="PATH", help="Magic program")
    parser.add_argument("--kpex", metavar="PATH", help="KPEX program")
    parser.add_argument("--tools", default="rustrcx,magic,kpex", metavar="LIST",
                        help="tools to run (default: %(default)s)")
    parser.add_argument("--cases", metavar="LIST",
                        help="cases to run (default: all): " + ", ".join(c.name for c in CASES))
    parser.add_argument("--reps", type=int, default=5, help="timed runs (default: %(default)s)")
    parser.add_argument("--budget", type=float, default=60.0, metavar="S",
                        help="time per tool and case after which no run starts "
                             "(default: %(default)g s)")
    parser.add_argument("--timeout", type=float, default=90.0, metavar="S",
                        help="limit for one run of any tool (default: %(default)g s)")
    parser.add_argument("--out", type=Path, action="append", metavar="PATH",
                        help="receipt file, repeatable (default: a scratch file)")
    args = parser.parse_args()

    tools = [t.strip() for t in args.tools.split(",") if t.strip()]
    wanted = [c.strip() for c in args.cases.split(",") if c.strip()] if args.cases else None
    unknown = (set(tools) - {"rustrcx", "magic", "kpex"}) | (
        set(wanted or []) - {c.name for c in CASES})
    if unknown:
        parser.error(f"unknown tool or case: {', '.join(sorted(unknown))}")
    if not tools or args.reps < 1:
        parser.error("at least one tool and one timed run are needed")
    cases = [c for c in CASES if wanted is None or c.name in wanted]

    programs = {}
    if "rustrcx" in tools:
        programs["rustrcx"] = find_rustrcx(args.rustrcx)
    if "magic" in tools:
        programs["magic"] = find_external("magic", args.magic, "MAGIC_BIN", "bin/magic")
    if "kpex" in tools:
        programs["kpex"] = find_external("kpex", args.kpex, "KPEX_BIN",
                                         "tools/klayout-pex/*/root/venv/bin/kpex")
    roots = {name: find_pdk(name) for name in sorted({c.pdk for c in cases})}
    for case in cases:
        needed = [roots[case.pdk] / case.gds]
        if "magic" in tools:
            needed.append(magicrc_of(roots[case.pdk]))
        for path in needed:
            if not path.is_file():
                raise SetupError(f"{case.name} needs {path}, which does not exist")

    now = datetime.date.today().isoformat()
    scratch = SUITE / ".work/bench-runs" if SUITE else MODULE / "target/bench-runs"
    outputs = args.out or [scratch / f"rustrcx-vs-magic-kpex-{now}.json"]
    method = Method(args.reps, args.budget, args.timeout)
    results: dict[str, Any] = {
        "schema": "rustrcx.benchmark.v2",
        "date": now,
        "host": host_facts(),
        "tools": {name: {"version": version_of(path)} for name, path in programs.items()},
        "method": {
            "warm_up_runs": 1,
            "timed_runs": args.reps,
            "budget_s": args.budget,
            "timeout_s": args.timeout,
            "wall_ms": "median of the timed runs",
            "peak_rss_mib": "largest of the timed runs, child processes included",
        },
        "cases": [],
    }
    if "rustrcx" in programs:
        results["tools"]["rustrcx"]["sha256"] = sha256_file(programs["rustrcx"])

    failed = False
    with tempfile.TemporaryDirectory(prefix="rustrcx_bench_") as tmp:
        for case in cases:
            print(f"{case.name} ({case.pdk} / {case.cell})", flush=True)
            pdk = roots[case.pdk]
            gds = pdk / case.gds
            work = Path(tmp) / case.name
            entry: dict[str, Any] = {"name": case.name, "pdk": case.pdk, "cell": case.cell,
                                     "gds": case.gds, "gds_sha256": sha256_file(gds)}
            if "rustrcx" in programs:
                sweep = ["--check-frequency-range", "1e6,1e10"] if case.solve_3d else []
                variants = {"rustrcx_25d_rcc": [], "rustrcx_25d_ticer": ["--reduce", "ticer", *sweep]}
                if case.solve_3d:
                    variants["rustrcx_3d_fd"] = ["--engine", "3d-fd"]
                    variants["rustrcx_3d_bem"] = ["--engine", "3d-bem"]
                for key, extra in variants.items():
                    entry[key] = bench_rustrcx(programs["rustrcx"], gds, case, extra, method,
                                               work / key)
                    failed |= not entry[key]["ok"]
                    print(f"  {key:18} {describe(entry[key])}", flush=True)
            base_ms = entry.get("rustrcx_25d_rcc", {}).get("wall_ms")
            if "magic" in programs:
                entry["magic"] = bench_magic(programs["magic"], gds, case, pdk, method,
                                             work / "magic")
                print(f"  {'magic':18} {describe(entry['magic'], base_ms)}", flush=True)
            if "kpex" in programs:
                entry["kpex_25d"] = bench_kpex(programs["kpex"], gds, case, pdk, method,
                                               work / "kpex")
                print(f"  {'kpex_25d':18} {describe(entry['kpex_25d'], base_ms)}", flush=True)
            results["cases"].append(entry)

    text = json.dumps(results, indent=2) + "\n"
    for path in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        print(f"wrote {path}", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SetupError as err:
        print(f"error: {err}", file=sys.stderr)
        sys.exit(2)

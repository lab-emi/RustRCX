#!/usr/bin/env python3
"""Head-to-head black-box benchmark suite: RustRCX vs Magic 8.3.703 vs KPEX 0.10.0.

Strictly invokes Magic and KPEX as external black-box CLI executables over standard
foundry GDSII inputs and SPICE outputs. Writes reproducible JSON receipts.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
RUSTRCX_BIN = REPO_ROOT / "modules/RustRCX/target/release/rustrcx"
RUSTLAYOUT_BIN = REPO_ROOT / "modules/RustLayout/target/release/rustlayout"
MAGIC_BIN = Path("/Users/cgao/bin/magic")
KPEX_BIN = Path(
    "/Users/cgao/tools/klayout-pex/"
    "4b08dc555885773c5338173940d92dc869470df8137ed3af435ad88aeaa8dc15/root/venv/bin/kpex"
)

IHP_ROOT = Path(
    "/Users/cgao/pdks/ihp-open-pdk/"
    "3c3e3277d1e97fb9b4255e20ad86fec1d8a89f078f609274e917d1c5babb35b4/root/ihp-sg13g2"
)
SKY_ROOT = Path(
    "/Users/cgao/pdks/sky130/"
    "3f30905e77ada11356a5098441448049bb2084ef83d9dcb23642006b5acd1ec2/root/ciel/sky130/"
    "versions/e7a6777d157a9d94c7ac757457b9e4309e9e9000/sky130A"
)
GF_ROOT = Path(
    "/Users/cgao/pdks/gf180mcu/"
    "ed7228f6a47790ce8d9f717d59513a0ae86a2c4e5d35bf605875e4b799dc0c09/root/share/pdk/gf180mcuD"
)

SPICE_SCALE = {
    "a": 1e-18,
    "f": 1e-15,
    "p": 1e-12,
    "n": 1e-9,
    "u": 1e-6,
    "m": 1e-3,
    "k": 1e3,
    "meg": 1e6,
    "g": 1e9,
}


def parse_spice_val(token: str) -> float:
    t = token.strip().lower()
    m = re.match(r"^([+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?)(meg|[afpnumkg])?.*$", t)
    if not m:
        return 0.0
    val = float(m.group(1))
    unit = m.group(2)
    if unit:
        val *= SPICE_SCALE[unit]
    return val


def canonical_net(node: str) -> str:
    """Collapse distributed RC suffix (`Y_3`, `Y.$1.Metal1`, `Y.P0.nSD`, `Y/1`) to base net."""
    n = node.strip()
    if "." in n:
        n = n.split(".", 1)[0]
    if "/" in n:
        n = n.split("/", 1)[0]
    # Strip RustRCX `_12` numeric node suffix while keeping real net names like `n0` intact.
    m = re.match(r"^(.+?)_\d+$", n)
    if m:
        n = m.group(1)
    return n


def parse_spice_summary(spice_path: Path, sub_names: set[str]) -> dict[str, Any]:
    if not spice_path.exists():
        return {"error": f"missing {spice_path}"}
    lines: list[str] = []
    for raw in spice_path.read_text(errors="replace").splitlines():
        s = raw.strip()
        if not s or s.startswith("*"):
            continue
        if s.startswith("+") and lines:
            lines[-1] += " " + s[1:].strip()
        else:
            lines.append(s)

    mos_count = 0
    mim_count = 0
    res_count = 0
    cap_count = 0
    total_r_ohm = 0.0
    total_cap_ff = 0.0
    ground_cap_ff = 0.0
    coupling_cap_ff = 0.0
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
        elif head.startswith("m") or head.startswith("x"):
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


def run_timed(
    cmd: list[str],
    cwd: Path | None = None,
    env: dict[str, str] | None = None,
    stdin_text: str | None = None,
    timeout: int = 180,
) -> dict[str, Any]:
    wrapped = ["/usr/bin/time", "-l", *cmd]
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            wrapped,
            cwd=cwd,
            env=env,
            input=stdin_text,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
    except subprocess.TimeoutExpired:
        return {
            "ok": False,
            "timeout": True,
            "wall_ms": round((time.perf_counter() - t0) * 1000.0, 2),
            "peak_rss_mib": 0.0,
        }
    wall_ms = (time.perf_counter() - t0) * 1000.0
    rss_bytes = 0
    m = re.search(r"(\d+)\s+maximum resident set size", proc.stderr)
    if m:
        rss_bytes = int(m.group(1))
    return {
        "ok": proc.returncode == 0,
        "returncode": proc.returncode,
        "wall_ms": round(wall_ms, 2),
        "peak_rss_mib": round(rss_bytes / (1024.0 * 1024.0), 2),
        "stdout": proc.stdout,
        "stderr_tail": "\n".join(proc.stderr.splitlines()[-12:]),
    }


def bench_rustrcx(
    gds: Path,
    cell: str | None,
    pdk: str,
    engine: str,
    mode: str,
    work_dir: Path,
    reduce_mode: str = "none",
    check_freq: str | None = None,
    sub_names: set[str] | None = None,
) -> dict[str, Any]:
    out_spice = work_dir / f"rcx_{engine}_{mode}_{reduce_mode}.spice"
    cmd = [
        str(RUSTRCX_BIN),
        "extract-gds",
        str(gds),
        "--pdk",
        pdk,
        "--engine",
        engine,
        "--mode",
        mode,
        "--reduce",
        reduce_mode,
        "--out-spice",
        str(out_spice),
        "--json",
    ]
    if cell:
        cmd.extend(["--cell", cell])
    if check_freq:
        cmd.extend(["--check-frequency-range", check_freq])
    res = run_timed(cmd)
    out: dict[str, Any] = {
        "ok": res["ok"],
        "wall_ms": res["wall_ms"],
        "peak_rss_mib": res["peak_rss_mib"],
    }
    if res["ok"]:
        try:
            report = json.loads(res["stdout"])
            out["internal_ms"] = round(report.get("elapsed_ms", 0.0), 2)
            out["nets"] = report.get("nets")
            out["shapes"] = report.get("shapes")
            out["devices"] = report.get("devices")
            out["c_gnd_ff"] = round(report.get("total_ground_ff", 0.0), 4)
            out["c_coup_ff"] = round(report.get("total_coupling_ff", 0.0), 4)
            out["r_tot_ohm"] = round(report.get("total_resistance_ohm", 0.0), 3)
            if "admittance_check" in report and report["admittance_check"]:
                out["admittance_max_rel_err"] = report["admittance_check"].get(
                    "max_relative_error"
                )
        except json.JSONDecodeError:
            pass
        out["spice"] = parse_spice_summary(out_spice, sub_names or {"VSS", "VGND", "VSUBS", "GND"})
    else:
        out["stderr_tail"] = res.get("stderr_tail", "")
    return out


def bench_magic(
    gds: Path,
    cell: str,
    magicrc: Path,
    pdk_root: Path,
    work_dir: Path,
    sub_names: set[str],
) -> dict[str, Any]:
    mdir = work_dir / "magic"
    mdir.mkdir(parents=True, exist_ok=True)
    out_spice = mdir / f"{cell}.spice"
    env = os.environ.copy()
    env["PDK_ROOT"] = str(pdk_root.parent)
    env["PDK"] = pdk_root.name
    tcl = "\n".join(
        [
            f"gds read {gds}",
            f"load {cell}",
            "extract all",
            "ext2sim labels on",
            "ext2sim",
            "ext2spice lvs",
            "ext2spice cthresh 0",
            f"ext2spice -o {out_spice}",
            "quit -noprompt",
            "",
        ]
    )
    res = run_timed(
        [str(MAGIC_BIN), "-dnull", "-noconsole", "-rcfile", str(magicrc)],
        cwd=mdir,
        env=env,
        stdin_text=tcl,
        timeout=180,
    )
    out: dict[str, Any] = {
        "ok": res["ok"] and out_spice.exists(),
        "wall_ms": res["wall_ms"],
        "peak_rss_mib": res["peak_rss_mib"],
    }
    if out["ok"]:
        out["spice"] = parse_spice_summary(out_spice, sub_names)
    else:
        out["stderr_tail"] = res.get("stderr_tail", "")
    return out


def bench_kpex(
    gds: Path,
    cell: str,
    pdk: str,
    pdk_root: Path,
    work_dir: Path,
    sub_names: set[str],
    timeout: int = 180,
) -> dict[str, Any]:
    kdir = work_dir / "kpex"
    kdir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["PDK_ROOT"] = str(pdk_root.parent)
    env["PDK"] = pdk_root.name
    cmd = [
        str(KPEX_BIN),
        "extract",
        "--pdk",
        pdk,
        "--gds",
        str(gds),
        "--cell",
        cell,
        "--2.5D",
        "--mode",
        "RC",
        "--coupling",
        "coupled",
        "--out-dir",
        str(kdir),
        "--tool-version-checks",
        "off",
    ]
    res = run_timed(cmd, env=env, timeout=timeout)
    out: dict[str, Any] = {
        "ok": res["ok"],
        "wall_ms": res["wall_ms"],
        "peak_rss_mib": res["peak_rss_mib"],
    }
    if res.get("timeout"):
        out["timeout"] = True
        return out
    # Locate written k25d SPICE netlist
    spice_files = list(kdir.rglob("*_k25d_pex_netlist.spice"))
    if spice_files:
        out["spice"] = parse_spice_summary(spice_files[0], sub_names)
    else:
        out["ok"] = False
        out["stderr_tail"] = res.get("stderr_tail", "")
    return out


def main() -> int:
    cases = [
        {
            "name": "ihp_sg13g2_inv_1",
            "pdk": "ihp-sg13g2",
            "pdk_root": IHP_ROOT,
            "magicrc": IHP_ROOT / "libs.tech/magic/ihp-sg13g2.magicrc",
            "gds": IHP_ROOT / "libs.ref/sg13g2_stdcell/gds/sg13g2_stdcell.gds",
            "cell": "sg13g2_inv_1",
            "sub_names": {"VSS", "VSUBS", "GND"},
            "run_3d": True,
            "run_kpex": True,
            "run_magic": True,
        },
        {
            "name": "ihp_sg13g2_nand2_1",
            "pdk": "ihp-sg13g2",
            "pdk_root": IHP_ROOT,
            "magicrc": IHP_ROOT / "libs.tech/magic/ihp-sg13g2.magicrc",
            "gds": IHP_ROOT / "libs.ref/sg13g2_stdcell/gds/sg13g2_stdcell.gds",
            "cell": "sg13g2_nand2_1",
            "sub_names": {"VSS", "VSUBS", "GND"},
            "run_3d": True,
            "run_kpex": True,
            "run_magic": True,
        },
        {
            "name": "ihp_sg13g2_dfrbp_1",
            "pdk": "ihp-sg13g2",
            "pdk_root": IHP_ROOT,
            "magicrc": IHP_ROOT / "libs.tech/magic/ihp-sg13g2.magicrc",
            "gds": IHP_ROOT / "libs.ref/sg13g2_stdcell/gds/sg13g2_stdcell.gds",
            "cell": "sg13g2_dfrbp_1",
            "sub_names": {"VSS", "VSUBS", "GND"},
            "run_3d": False,
            "run_kpex": True,
            "run_magic": True,
        },
        {
            "name": "sky130A_inv_1",
            "pdk": "sky130A",
            "pdk_root": SKY_ROOT,
            "magicrc": SKY_ROOT / "libs.tech/magic/sky130A.magicrc",
            "gds": SKY_ROOT / "libs.ref/sky130_fd_sc_hd/gds/sky130_fd_sc_hd.gds",
            "cell": "sky130_fd_sc_hd__inv_1",
            "sub_names": {"VGND", "VNB", "VSS", "VSUBS", "GND"},
            "run_3d": True,
            "run_kpex": True,
            "run_magic": True,
        },
        {
            "name": "sky130A_dfxtp_1",
            "pdk": "sky130A",
            "pdk_root": SKY_ROOT,
            "magicrc": SKY_ROOT / "libs.tech/magic/sky130A.magicrc",
            "gds": SKY_ROOT / "libs.ref/sky130_fd_sc_hd/gds/sky130_fd_sc_hd.gds",
            "cell": "sky130_fd_sc_hd__dfxtp_1",
            "sub_names": {"VGND", "VNB", "VSS", "VSUBS", "GND"},
            "run_3d": False,
            "run_kpex": True,
            "run_magic": True,
        },
        {
            "name": "gf180mcuD_inv_1",
            "pdk": "gf180mcuD",
            "pdk_root": GF_ROOT,
            "magicrc": GF_ROOT / "libs.tech/magic/gf180mcuD.magicrc",
            "gds": GF_ROOT / "libs.ref/gf180mcu_fd_sc_mcu7t5v0/gds/gf180mcu_fd_sc_mcu7t5v0.gds",
            "cell": "gf180mcu_fd_sc_mcu7t5v0__inv_1",
            "sub_names": {"VSS", "VNW", "VPW", "VSUBS", "GND"},
            "run_3d": True,
            "run_kpex": True,
            "run_magic": True,
        },
        {
            "name": "ihp_sg13g2_rfcmim",
            "pdk": "ihp-sg13g2",
            "pdk_root": IHP_ROOT,
            "magicrc": IHP_ROOT / "libs.tech/magic/ihp-sg13g2.magicrc",
            "gds": IHP_ROOT / "libs.tech/palace/workflow/rfcmim_30x15x10_full.gds",
            "cell": "rfcmim",
            "sub_names": {"VSS", "VSUBS", "GND"},
            "run_3d": False,
            "run_kpex": False,
            "run_magic": True,
        },
        {
            "name": "ihp_sg13g2_sram_64x22",
            "pdk": "ihp-sg13g2",
            "pdk_root": IHP_ROOT,
            "magicrc": IHP_ROOT / "libs.tech/magic/ihp-sg13g2.magicrc",
            "gds": IHP_ROOT / "libs.ref/sg13g2_sram/gds/RM_IHPSG13_2P_64x22_c2.gds",
            "cell": "RM_IHPSG13_2P_64x22_c2",
            "sub_names": {"VSS", "VSUBS", "GND"},
            "run_3d": False,
            "run_kpex": True,
            "run_magic": True,
            "timeout": 90,
        },
    ]

    results: dict[str, Any] = {
        "schema": "rustrcx.benchmark.v1",
        "host": os.uname().machine,
        "cpu_count": os.cpu_count(),
        "cases": [],
    }

    # Warm up binary executable caches once (avoids macOS first-exec verification skew on case 0).
    for exe, flag in [(RUSTRCX_BIN, "--version"), (MAGIC_BIN, "--version")]:
        if exe.exists():
            subprocess.run([str(exe), flag], capture_output=True, check=False)

    with tempfile.TemporaryDirectory(prefix="rustrcx_bench_") as tmp:
        tmp_path = Path(tmp)
        for c in cases:
            print(f"\n=== Benchmarking {c['name']} ({c['pdk']} / {c['cell']}) ===", flush=True)
            cdir = tmp_path / c["name"]
            cdir.mkdir(parents=True, exist_ok=True)
            entry: dict[str, Any] = {
                "name": c["name"],
                "pdk": c["pdk"],
                "cell": c["cell"],
                "gds": str(c["gds"]),
            }

            entry["rustrcx_25d_rcc"] = bench_rustrcx(
                c["gds"], c["cell"], c["pdk"], "2.5d", "rcc", cdir, sub_names=c["sub_names"]
            )
            entry["rustrcx_25d_ticer"] = bench_rustrcx(
                c["gds"],
                c["cell"],
                c["pdk"],
                "2.5d",
                "rcc",
                cdir,
                reduce_mode="ticer",
                check_freq="1e6,1e10" if c["run_3d"] else None,
                sub_names=c["sub_names"],
            )
            if c["run_3d"]:
                entry["rustrcx_3d_fd"] = bench_rustrcx(
                    c["gds"], c["cell"], c["pdk"], "3d-fd", "rcc", cdir, sub_names=c["sub_names"]
                )
                entry["rustrcx_3d_bem"] = bench_rustrcx(
                    c["gds"], c["cell"], c["pdk"], "3d-bem", "rcc", cdir, sub_names=c["sub_names"]
                )
            if c["run_magic"] and c["magicrc"].exists():
                entry["magic"] = bench_magic(
                    c["gds"], c["cell"], c["magicrc"], c["pdk_root"], cdir, c["sub_names"]
                )
            if c["run_kpex"]:
                entry["kpex_25d"] = bench_kpex(
                    c["gds"],
                    c["cell"],
                    c["pdk"],
                    c["pdk_root"],
                    cdir,
                    c["sub_names"],
                    timeout=c.get("timeout", 120),
                )

            rcx_ms = entry["rustrcx_25d_rcc"]["wall_ms"]
            mag_ms = entry.get("magic", {}).get("wall_ms")
            kpx_ms = entry.get("kpex_25d", {}).get("wall_ms")
            print(
                f"  RustRCX 2.5D: {rcx_ms:7.1f} ms ({entry['rustrcx_25d_rcc']['peak_rss_mib']:5.1f} MiB) | "
                f"Magic: {mag_ms if mag_ms else 'N/A'} ms | "
                f"KPEX 2.5D: {kpx_ms if kpx_ms else 'N/A'} ms"
                + (" [TIMEOUT]" if entry.get("kpex_25d", {}).get("timeout") else ""),
                flush=True,
            )
            results["cases"].append(entry)

    out_json = REPO_ROOT / "modules/RustRCX/benchmarks/results.json"
    out_json.write_text(json.dumps(results, indent=2) + "\n")
    print(f"\nWrote receipt to {out_json}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

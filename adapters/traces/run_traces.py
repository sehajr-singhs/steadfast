"""Time-series traces of a few recorded EMT runs, for the site's disturbance-decay figures.

  python adapters/traces/run_traces.py        (needs the SIL and EMT3 hosts built: adapters/openibr/sil/build.sh,
                                               adapters/emt3/build.sh)

Each case names a run that is already in a published result file (adapters/openibr/sil/sil_closed.json or
adapters/emt3/emt3_closed_<arch>.json) by its inputs. The run is repeated with the host's own 1 kHz trace switched on
(SIL_TRACE / EMT_TRACE), and the rerun's summary is compared with the recorded one (slip, ride-through, max swing).
A trace is written as adapters/traces/<name>.json with the inputs, the recorded and rerun summaries, whether they match,
and the columns. Nothing here sets a number in a figure: the figures read these files.
"""
import csv, json, os, pathlib, subprocess, sys, tempfile

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
SIL = REPO / "adapters" / "openibr" / "sil"
EMT = REPO / "adapters" / "emt3"
sys.path.insert(0, str(SIL)); sys.path.insert(0, str(EMT))
import run_sil      # noqa: E402  (BASE env and the exe path, unchanged)
import run_emt3     # noqa: E402

# (name, kind, source file, selector over the recorded run, what the case shows)
CASES = [
    ("sil_scr5_guarded", "sil", "sil_closed.json",
     dict(SCR=5.0, VF=0.0, TF=0.3, mode="guarded"), "OpenIBR firmware, guard admits a proved setting"),
    ("sil_scr5_tuner", "sil", "sil_closed.json",
     dict(SCR=5.0, VF=0.0, TF=0.3, mode="tuner"), "OpenIBR firmware, unguarded tuner"),
    ("emt3_droop_scr3_steadfast", "emt", "emt3_closed_droop.json",
     dict(SCR=3.0, event_name="sag 0.05 pu 40 ms", t_req=0.15, policy="steadfast"), "droop, guard"),
    ("emt3_droop_scr3_tuner", "emt", "emt3_closed_droop.json",
     dict(SCR=3.0, event_name="sag 0.05 pu 40 ms", t_req=0.15, policy="tuner"), "droop, unguarded tuner"),
    ("emt3_droop_scr1p5_oracle", "emt", "emt3_closed_droop.json",
     dict(SCR=1.5, event_name="ZVRT 0 pu 150 ms", t_req=0.15, policy="oracle"), "droop, guard admitted then slipped"),
]


def pick(rec_file, sel):
    runs = json.load(open(rec_file, encoding="utf-8"))["runs"]
    hit = [r for r in runs if all(r.get(k) == v for k, v in sel.items())]
    assert len(hit) == 1, (rec_file, sel, len(hit))
    return hit[0]


def read_csv(p):
    with open(p, newline="") as f:
        rows = list(csv.reader(f))
    head, body = rows[0], [r for r in rows[1:] if len(r) == len(rows[0])]
    return {h: [float(r[i]) for r in body] for i, h in enumerate(head)}


def run_sil_traced(rec):
    cfg = dict(HARNESS_SCR=rec["SCR"], HARNESS_VF=rec["VF"], HARNESS_TF=rec["TF"], SIL_MODE=rec["mode"],
               SIL_SEED=int(rec["seed"]))
    with tempfile.TemporaryDirectory() as td:
        cfg["SIL_TRACE"] = str(pathlib.Path(td) / "tr.csv")
        out = run_sil.run_one(cfg)
        cols = read_csv(cfg["SIL_TRACE"])
    del cfg["SIL_TRACE"]
    keep = {"t": "t", "fRotor": "f_hz", "angle": "angle_rad", "vmag": "vpcc_pu", "H": "H", "D": "D"}
    return cfg, out, {v: cols[k] for k, v in keep.items()}, rec["T0"], rec["T0"] + rec["TF"]


def run_emt_traced(rec):
    cfg = dict(rec["cfg"])
    with tempfile.TemporaryDirectory() as td:
        cfg["trace"] = str(pathlib.Path(td) / "tr.csv")
        out = run_emt3.run_one(cfg)
        cols = read_csv(cfg["trace"])
    del cfg["trace"]; out["cfg"] = cfg
    keep = {"t": "t", "f_inv": "f_hz", "f_g": "f_grid_hz", "ang": "angle_rad", "vpcc": "vpcc_pu", "p": "p_pu",
            "H": "H", "D": "D", "P_cmd": "P_cmd"}
    return cfg, out, {v: cols[k] for k, v in keep.items()}, rec["T0"], rec["t_clr"]


def main():
    index = []
    for name, kind, src, sel, what in CASES:
        rec_file = (SIL if kind == "sil" else EMT) / src
        rec = pick(rec_file, sel)
        cfg, out, cols, t0, t_clr = (run_sil_traced if kind == "sil" else run_emt_traced)(rec)
        keys = ["slipped", "ride_through", "max_swing_deg"]
        recd = {k: rec["emt"][k] for k in keys}; rer = {k: out["emt"][k] for k in keys}
        match = recd == rer
        # keep 1 s before the fault to the end of the run, every sample of the 1 kHz trace
        i0 = next(i for i, t in enumerate(cols["t"]) if t >= t0 - 1.0)
        cols = {k: v[i0:] for k, v in cols.items()}
        dec = rec["used"] if kind == "sil" else rec["decision"]
        d = dict(name=name, kind=kind, what=what, source=str(rec_file.relative_to(REPO)).replace("\\", "/"),
                 selector=sel, cfg=cfg, t_fault=t0, t_clear=t_clr, decision=dec,
                 recorded=recd, rerun=rer, rerun_matches_recorded=match,
                 host="adapters/openibr/sil/sil_host.c" if kind == "sil" else "adapters/emt3/emt3_host.c",
                 columns=cols)
        (HERE / f"{name}.json").write_text(json.dumps(d, separators=(",", ":")), encoding="utf-8")
        index.append(dict(name=name, source=d["source"], selector=sel, recorded=recd, rerun=rer, match=match))
        print(f"{name}: recorded {recd} rerun {rer} match={match}")
    (HERE / "index.json").write_text(json.dumps(index, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()

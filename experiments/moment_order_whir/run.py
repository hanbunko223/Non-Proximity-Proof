"""Compare exact Moment-WHIR orders on SIFT1M or 8-bit GIST1M."""

import argparse
import datetime
import os
from pathlib import Path
import sys


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("dataset", choices=("sift", "gist"))
    cli.add_argument("--order", choices=("both", "base", "center"), default="center")
    cli.add_argument(
        "--variant", choices=("compact", "original"), default="compact",
        help="compact reuses signed gaps and groups lookup inverses",
    )
    cli.add_argument("--workers", type=int, default=8)
    cli.add_argument(
        "--smoke", action="store_true", help="one verified query per order"
    )
    cli.add_argument(
        "--panel",
        choices=("primary", "second", "both"),
        default="primary",
        help="second and both are GIST only",
    )
    cli.add_argument("--reps", type=int, default=4, help="passes including the first")
    cli.add_argument(
        "--slots",
        type=int,
        choices=(32768, 65536, 131072),
        help="override the default profile for both orders",
    )
    cli.add_argument(
        "--tests",
        action="store_true",
        help="also run mutation, frame and capacity tests",
    )
    cli.add_argument(
        "--counts",
        action="store_true",
        help="also check native intervals on all queries",
    )
    cli.add_argument(
        "--data-dir", type=Path, help="directory for the original HDF5 downloads"
    )
    a = cli.parse_args()
    if not __debug__:
        cli.error("Run Python without -O")
    if not 1 <= a.workers <= 256 or a.reps < 1:
        cli.error("Specify 1–256 workers and a positive repetition count")
    compact = a.variant == "compact"
    if compact and a.slots == 32768:
        cli.error("Use 65536 or 131072 slots for compact, or --variant original")
    if a.dataset == "sift" and a.panel != "primary":
        cli.error("SIFT has one panel")
    if a.dataset == "gist" and (
        a.slots == 32768 or (a.slots == 65536 and a.order != "center")
    ):
        cli.error("Use at least 131072 slots for GIST base and 65536 for center")
    if sys.byteorder != "little" or sys.maxsize < 2**32:
        cli.error("Use little-endian 64-bit Python")
    if sys.platform == "win32":
        import psutil
    data_dir = (
        a.data_dir.resolve()
        if a.data_dir
        else Path(__file__).resolve().parents[2] / "data"
    )
    os.environ["RAYON_NUM_THREADS"] = str(a.workers)
    import bench, prepare, inputs, check_cover

    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")
    t = prepare.CLOCK()
    inputs.setup(a.dataset, data_dir)
    print(
        f"Data and reference checks completed in {prepare.CLOCK()-t:.2f} s", flush=True
    )
    orders = ["base", "center"] if a.order == "both" else [a.order]
    panels = ["primary", "second"] if a.panel == "both" else [a.panel]
    labels = {}
    summaries = []
    for order in orders:
        slots = a.slots or (
            (65536 if compact else 32768)
            if a.dataset == "sift"
            else (131072 if order == "base" else 65536)
        )
        lg = slots.bit_length() - 1
        print(
            f"Preparing {a.dataset} / {a.variant} / {order} / {slots} slots / {a.workers} workers",
            flush=True,
        )
        prepare.prepare(a.dataset, order, lg, compact)
        _, root, _ = prepare.mode(a.dataset, order, lg, compact)
        for panel in panels:
            tag = f"{stamp}-{panel}"
            output = root / tag
            print("Run directory", output, flush=True)
            result = bench.run(
                a.dataset, order, lg, tag, 1 if a.smoke else a.reps, panel, a.smoke, compact
            )
            for idx in result["ids"]:
                packet = (output / f"q{idx}.pub").read_bytes()
                # Only the ordered registration digest may differ across arms.
                statement = packet[:32] + packet[64:]
                assert labels.setdefault(idx, statement) == statement
            if a.tests and panel == panels[0]:
                bench.tests(a.dataset, order, lg, tag, compact)
            if a.counts and panel == panels[0]:
                check_cover.check(a.dataset, order, data_dir, output)
            stats = result["all"]
            summary = dict(
                order=order,
                variant=a.variant,
                whir_elements=result["service"]["whir_elements"],
                audit_gaps=result["service"]["audit_gaps"],
                workers=a.workers,
                panel=panel,
                slots=slots,
                verified=result["verified"],
                mean_intervals=stats["avg_intervals"],
                mean_ms=stats["avg_s"] * 1000,
                median_ms=stats["med_s"] * 1000,
                verify_ms=stats["avg_verify_s"] * 1000,
                proof_bytes=stats["proof"],
                peak_bytes=result["peak_bytes"],
                detail=str((output / "summary.json").relative_to(prepare.HERE)),
            )
            summaries.append(summary)
            noun = "proof" if summary["verified"] == 1 else "proofs"
            print(
                f"Verified {summary['verified']} {noun}, {summary['mean_ms']:.2f} ms mean prover, "
                f"{summary['verify_ms']:.2f} ms mean verifier, {summary['proof_bytes']/1024:.0f} KiB proof.",
                flush=True,
            )
    dest = prepare.HERE / "results" / f"{a.dataset}-{stamp}.json"
    prepare.save(dest, summaries)
    print("Comparison", dest)


if __name__ == "__main__":
    main()

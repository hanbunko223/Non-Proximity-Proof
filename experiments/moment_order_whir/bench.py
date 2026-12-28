"""Fixed top-100 panel. Separate resident workers for proving and verification."""

from prepare import (
    mode,
    prover,
    sha,
    save,
    read,
    HERE,
    ROOT,
    GIST,
    CLOCK,
    cargo,
    executable,
    WORKERS,
    WINDOWS,
)
import os, sys, subprocess, struct, hashlib, json, statistics, shutil
import numpy as np


def desired(dataset, w, config, tag):
    gist = dataset == "gist"
    dim = config["dim"]
    key = bytes.fromhex(config["answer_root"] + config["key_sha256"])
    ids = read(
        HERE / "gist_protocol.json" if gist else ROOT / "data/top100/protocol.json"
    )["source_query_ids"]
    if tag == "second":
        assert gist
        second = read(HERE / "second_panel.json")
        remaining = [i for i in range(1000) if i not in ids]
        ids = (
            np.random.default_rng(second["seed"])
            .choice(remaining, 10, replace=False)
            .tolist()
        )
        assert ids == second["source_query_ids"]
    if gist:
        assert (
            sha(GIST / "queries.u8")
            == read(HERE / "gist_protocol.json")["query_sha256"]
        )
        queries = np.memmap(GIST / "queries.u8", "u1", "r", shape=(1000, 960))
        truth = np.memmap(GIST / "truth.u32", "<u4", "r", shape=(1000, 100))
        ref = np.memmap(GIST / "truth_d2.u32", "<u4", "r", shape=(1000, 100))
        x = np.memmap(w / "original.bin", "u1", "r", shape=(1000000, 960))
        assert int((queries.astype("i8") ** 2).sum(1).max()) <= 2**21
    out = {}
    for i in ids:
        if gist:
            q = queries[i]
            assert np.array_equal(
                np.square(x[truth[i]].astype("i8") - q).sum(1), ref[i]
            )
            prefix = key + (q ^ 128).tobytes() + struct.pack("<I", 100)
            packet = prefix + b"".join(
                struct.pack("<I", int(j)) + (x[j] ^ 128).tobytes()
                for j in sorted(truth[i])
            )
        else:
            packet = key + (ROOT / f"data/top100/q{i}.pub").read_bytes()[64:]
        assert len(packet) == 68 + dim + 100 * (4 + dim)
        out[i] = (packet, list(memoryview(packet)[64 : 64 + dim].cast("b")))
    return out


def start(cmd):
    p = subprocess.Popen(
        cmd,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding="utf-8",
    )
    line = p.stdout.readline()
    if not line:
        raise RuntimeError(p.stderr.read())
    ready = json.loads(line)
    assert ready["ready"]
    return p, ready


def finish(proc):
    if WINDOWS:
        import psutil

        peak = psutil.Process(proc.pid).memory_info().peak_wset
        proc.stdin.close()
        proc.wait()
    else:
        proc.stdin.close()
        _, stat, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(stat)
        peak = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    st = proc.stderr.read().strip()
    assert proc.returncode == 0, st
    return int(peak), st


def request(proc, req):
    line = json.dumps(req, separators=(",", ":"))
    t = CLOCK()
    print(line, file=proc.stdin, flush=True)
    msg = proc.stdout.readline()
    wall = CLOCK() - t
    if not msg:
        proc.stdin.close()
        proc.wait()
        raise RuntimeError(proc.stderr.read())
    result = json.loads(msg)
    assert result["accepted"], result
    return result, wall


def run(dataset, order, lg, tag, reps, panel, smoke, compact=False):
    w, r, features = mode(dataset, order, lg, compact)
    meta = read(r / "prepare.json")
    exe = prover(w, lg, compact)
    kernel = executable(w.parent / "kernel")
    vk = w / "art/vk"
    assert (
        sha(vk) == meta["key_sha256"]
        and sha(exe) == meta["binary_sha256"]
        and sha(kernel) == meta["kernel_sha256"]
    )
    out = r / tag
    expected = desired(dataset, w, meta, panel)
    if smoke:
        expected = dict(list(expected.items())[:1])
    out.mkdir()
    for i, (packet, q) in expected.items():
        (out / f"q{i}.pub").write_bytes(packet)
    p, ready = start([exe, "service", w.relative_to(HERE), w.relative_to(HERE), kernel])
    assert ready["workers"] == WORKERS and ready["interval_slots"] == 1 << lg
    assert ready["compact"] == compact
    assert ready["whir_elements"] == 1 << (lg + (5 if compact else 6))
    print("ready", ready, flush=True)
    records = []
    with (out / "prover.jsonl").open("x") as f:
        for rep in range(reps):
            for i, (packet, q) in expected.items():
                fname = f"q{i}-{rep}.bin"
                path = out / fname
                x, s = request(p, {"Q": q, "Path": str(path)})
                data = path.read_bytes()
                assert (
                    data[: len(packet)] == packet
                    and len(data) == x["bytes"] == len(packet) + x["proof_bytes"]
                )
                x.update(
                    id=i,
                    rep=rep,
                    filename=fname,
                    response_s=s,
                    sha256=hashlib.sha256(data).hexdigest(),
                )
                print(json.dumps(x), file=f, flush=True)
                print(i, rep, x["intervals"], round(s, 4), x["payload"], flush=True)
                records.append(x)
    peak, err = finish(p)
    assert err.startswith("kernel_maxrss "), err
    mem = dict(prover_peak=peak, kernel_peak=int(err.split()[1]))
    assert len(set(x["sha256"] for x in records)) == len(records)
    save(out / "startup.json", dict(service=ready, bytes=mem))
    v, vready = start([exe, "resident", vk])
    with (out / "verifier.jsonl").open("x") as f:
        for x in records:
            packet = out / x["filename"]
            assert (
                sha(packet) == x["sha256"]
                and packet.read_bytes()[: len(expected[x["id"]][0])]
                == expected[x["id"]][0]
            )
            verdict, seconds = request(v, str(packet))
            x["verify_s"] = seconds
            print(
                json.dumps(
                    dict(
                        filename=x["filename"],
                        sha256=x["sha256"],
                        accepted=verdict["accepted"],
                        verify_s=seconds,
                    )
                ),
                file=f,
                flush=True,
            )
    mem["verifier_peak"], error = finish(v)
    assert not error, error
    # Confirm the separate one-shot verifier binds the trusted public tuple too.
    x = records[0]
    subprocess.run(
        [exe, "verify-expected", vk, out / x["filename"], out / ("q%d.pub" % x["id"])],
        check=True,
    )

    def stats(rows):
        t = [x["response_s"] for x in rows]
        mean = statistics.mean
        val = lambda key: mean(x[key] for x in rows)
        phases = {k: mean(x["times"][k] for x in rows) for k in rows[0]["times"]}
        phases["residual"] = mean(t) - sum(phases.values())
        return dict(
            count=len(t),
            avg_s=mean(t),
            med_s=statistics.median(t),
            min_s=min(t),
            max_s=max(t),
            avg_verify_s=val("verify_s"),
            avg_intervals=val("intervals"),
            max_intervals=max(x["intervals"] for x in rows),
            proof=val("proof_bytes"),
            packet=val("bytes"),
            avg_payload=val("payload"),
            times_s=phases,
        )

    summ = dict(
        run=out.name,
        panel=panel,
        ids=list(expected),
        prep=meta,
        service=ready,
        verifier=vready,
        peak_bytes=mem,
        verified=len(records),
        all=stats(records),
        first=stats([x for x in records if not x["rep"]]),
    )
    if reps > 1:
        summ["warm"] = stats([x for x in records if x["rep"]])
    save(out / "summary.json", summ)
    return summ


def tests(dataset, order, lg, tag, compact=False):
    w, r, features = mode(dataset, order, lg, compact)
    p = r / tag
    rec = json.loads((p / "prover.jsonl").read_text().splitlines()[0])
    cargo(
        w,
        features,
        "test",
        PANEL_FIXTURE=str(p / rec["filename"]),
        TEST_VK=str(w / "art/vk"),
    )
    for name in ("geometry", "rejections"):
        shutil.move(HERE / f"results/{name}.json", p / f"{name}.json")

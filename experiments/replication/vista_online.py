"""Isolate upstream VISTA query audit P3/P4. Construction roots are trusted here."""

from pathlib import Path
import json, time, subprocess, os, statistics, hashlib, resource, shutil, sys

root = Path(__file__).resolve().parents[2]
os.chdir(root)
base = root / ".local/deps"
up = base / "vista/rust_plonky2"
folder = root / "results/replication/vista"
work = folder / "audit"
folder.mkdir(parents=True, exist_ok=True)
source = up / "examples/sift_e2e.rs"
s = source.read_text()
# Leave compile(), witnesses, emit(), check_p3() and all P4 checks intact.
# Generate keys only for online circuits. Read the two VKs for the online verifier.
s = (
    s[: s.index("let mut shapes =")]
    + "let mut shapes=vec![(3,0),(4,0)];\n"
    + s[s.index("    shapes.dedup();") :]
)
i = s.index("    let (alpha, beta)", s.index("fn verify(root"))
s = (
    s[:i]
    + """    let mut keys = BTreeMap::new();
    for (r, n) in [(3,0),(4,0)] {
        keys.insert((r, n), read_key(root, r, n)?);
    }
    ensure!(index_digest(s, &p.roots)==p.index);
    let build_verify: Option<f64>=None; // offline roots pinned separately
"""
    + s[s.index("    let mut query_seconds", i) :]
)
s = s.replace(
    "ACCEPTED {} raw records", "QUERY-ONLY VERIFICATION WITH TRUSTED ROOTS FOR {} raw records"
)
s = s.replace(
    "    let data = a.b.build::<C>();",
    """    let gates=a.b.num_gates();
    let data = a.b.build::<C>();
    println!("CIRCUIT {rel} gates={gates} degree={} zk={}",data.common.degree(),data.common.config.zero_knowledge);""",
)
s = s.replace(
    "for (qi, q) in s.queries.iter().enumerate() {\n                ",
    "for (qi, q) in s.queries.iter().enumerate() {\n                let before_query=Instant::now();\n                ",
)
for end in [
    "                    check_p3(s, p, qi, t, &pi)?;\n                }",
    "                st.check_public_inputs(&pi)?;",
]:
    assert s.count(end) == 1
    s = s.replace(
        end,
        end
        + '\n                println!("ONLINE {rel} {qi} {}",before_query.elapsed().as_secs_f64());',
    )
(up / "examples/online.rs").write_text(s)
env = {**os.environ, "RAYON_NUM_THREADS": "8", "CARGO_TARGET_DIR": str(base / "target")}
subprocess.run(
    [
        "cargo",
        "+nightly",
        "build",
        "--release",
        "--locked",
        "--example",
        "online",
        "--manifest-path",
        up / "Cargo.toml",
    ],
    check=True,
    env=env,
)
binary = base / "target/release/examples/online"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


if "--compile" in sys.argv:
    raise SystemExit(0)
assert (work / "public/spec.json").is_file()
if "--setup" in sys.argv:
    for phase in ("prep", "keys"):
        with (folder / (phase + ".log")).open("x") as f:
            subprocess.run([binary, work, phase], env=env, check=True, stdout=f)
    pins = {
        str(a.relative_to(work)): sha(a)
        for a in sorted([*(work / "keys").glob("*.vk"), *(work / "public").glob("*.json")])
    }
    assert len(pins) >= 4
    (folder / "online-pins.json").write_text(json.dumps(pins, indent=2))
    raise SystemExit(0)

dest = Path(sys.argv[1]).resolve()
old = work
work = dest / "audit"
work.mkdir()
for n in ("private", "public", "keys"):
    (work / n).symlink_to(old / n, target_is_directory=True)
for n in ("metrics", "certificate", "verifier"):
    (work / n).mkdir()
view = work / "verifier"
pins = json.loads((folder / "online-pins.json").read_text())
routes = json.loads((folder / "route.json").read_text())["seconds"]
folder = dest
log = {}
for phase in ["3", "4", "verify"]:
    p = folder / (phase + ".log")
    for n, v in pins.items():
        assert sha(work / n) == v
    if phase == "verify":
        for d in ("certificate", "keys", "public"):
            if not (view / d).exists():
                (view / d).symlink_to(work / d, target_is_directory=True)
    print("Begin", phase, time.ctime(), flush=True)
    begin = time.monotonic()
    with p.open("w") as h:
        child = subprocess.Popen(
            [binary, view if phase == "verify" else work, phase], env=env, stdout=h, stderr=h
        )
        pid, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
        assert child.returncode == 0, (phase, child.returncode, p)
    log[phase] = dict(
        stage_s=time.monotonic() - begin,
        peak_rss_bytes=usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
    )
    (dest / "stages.json").write_text(json.dumps(log, indent=2))
    print(phase, log[phase], flush=True)
accepted = json.loads((view / "accepted.json").read_text())
assert accepted["answers"] == json.loads((work / "private/oracle.json").read_text())
panel = json.loads((root / "data/top100/protocol.json").read_text())["source_query_ids"]
rows = []
for i, q in enumerate(panel):
    files = [f"p3-{i:02}-{t:02}" for t in range(8)] + [f"p4-{i:02}"]
    stats = [json.loads((work / "metrics" / (name + ".json")).read_text()) for name in files]
    for a, name in zip(stats, files):
        assert a["proof_bytes"] == (work / "certificate" / (name + ".proof")).stat().st_size
    stage = [
        float(line.split()[3])
        for phase in ("3", "4")
        for line in (folder / (phase + ".log")).read_text().splitlines()
        if line.startswith("ONLINE " + phase + " " + str(i) + " ")
    ]
    assert len(stage) == 2
    rows.append(
        dict(
            qid=q,
            core_s=sum(a["prove_s"] for a in stats),
            p3_s=sum(a["prove_s"] for a in stats[:8]),
            p4_s=stats[-1]["prove_s"],
            route_s=routes[i],
            task_s=sum(stage) + routes[i],
            size=sum(a["proof_bytes"] for a in stats),
            verify_s=accepted["query_verify_s"][i],
        )
    )
result = dict(
    query_proofs=90,
    construction="trusted, no P1/P2 on 1M",
    mean={k: statistics.mean(row[k] for row in rows) for k in rows[0] if k != "qid"},
    peak_rss_gib=max(log[k]["peak_rss_bytes"] for k in ("3", "4")) / 2**30,
    rows=rows,
    verified=True,
    source=sha(source),
    harness=sha(up / "examples/online.rs"),
)
(folder / "online.json").write_text(json.dumps(result, indent=2))
print(result)

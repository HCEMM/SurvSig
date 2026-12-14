"""Measure real concurrent Streamlit sessions with an isolated Linux test server.

    .venv/bin/python scripts/benchmark_sessions.py --output /tmp/survsig-concurrency.json

Only the test server runs this script as its Streamlit entry point. The wrapper
configures the NE50 demo, skips the landing animation and reports a digest of
the labels returned by the real app. No external URL can be supplied.
"""

import argparse
import asyncio
import hashlib
import json
import os
from pathlib import Path
import socket
from statistics import median
import subprocess
import sys
import tempfile
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
PREFIX = "SURVSIG_BENCH "
TTL = 2


def _server_view():
    import streamlit as st

    started = perf_counter()
    case = int(st.query_params["case"])
    if case == -1:
        # Listing the TTL-backed storage also triggers its lazy expiry.
        from streamlit.runtime import get_instance

        count = len(get_instance()._session_mgr.list_sessions())
        st.text(PREFIX + json.dumps({"sessions": count}))
        return

    if not 0 <= case <= 10:
        raise ValueError("Invalid benchmark case.")
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from app import main
    from survsig_remastered.cluster_session import capture

    state = st.session_state
    if "bench_case" not in state:
        state.update(bench_case=case, _landing_animation_shown=True,
                     active_dataset="George-SCLC", gene_source="Demo",
                     opt_dm="PCA", opt_dm_genes="PCA", pot_clust="K-means",
                     clustering_seed=42 + case, lust_num=2 + case % 3)
    main()
    result = capture()
    labels = result["samples"]["assignments"]
    settings = result["samples"]["settings"]
    if (len(labels) != 81 or len({name for name, _ in labels}) != 81
            or len(result["genes"]["ids"]) != 50 or settings["reduction"] != "PCA"
            or settings["cluster_method"] != "K-means" or settings["cluster_count"] != 2 + case % 3
            or len({label for _, label in labels}) != 2 + case % 3 or result["seed"] != 42 + case):
        raise AssertionError("Unexpected cluster settings or sample assignments.")
    st.text(PREFIX + json.dumps({
        "start": started, "stop": perf_counter(), "case": state.bench_case,
        "work_id": str(state.session_id), "labels": hashlib.sha256(json.dumps(labels).encode()).hexdigest(),
    }))


async def _run(ws, case):
    from streamlit.proto.BackMsg_pb2 import BackMsg
    from streamlit.proto.ForwardMsg_pb2 import ForwardMsg

    msg = BackMsg()
    msg.rerun_script.query_string = f"case={case}"
    started = perf_counter()
    await ws.send(msg.SerializeToString())
    result = None
    session_id = None
    async with asyncio.timeout(180):
        async for message in ws:
            response = ForwardMsg.FromString(message)
            if response.HasField("new_session"):
                session_id = response.new_session.initialize.session_id
            elif response.HasField("delta"):
                element = response.delta.new_element
                if element.HasField("exception") and not element.exception.is_warning:
                    raise RuntimeError(element.exception.message)
                if element.HasField("alert") and element.alert.format == element.alert.ERROR:
                    raise RuntimeError(element.alert.body)
                if element.HasField("text") and element.text.body.startswith(PREFIX):
                    result = json.loads(element.text.body[len(PREFIX):])
            elif response.HasField("script_finished"):
                if response.script_finished != ForwardMsg.FINISHED_SUCCESSFULLY:
                    raise RuntimeError(f"Unsuccessful Streamlit run ({response.script_finished}).")
                if not result or not session_id:
                    raise RuntimeError("Missing server-side benchmark record.")
                return dict(result, session=session_id, elapsed=perf_counter() - started)
    raise RuntimeError("Streamlit closed the connection early.")


def _usage(pid):
    fields = Path(f"/proc/{pid}/stat").read_text().split(") ", 1)[1].split()
    rss = int(fields[21]) * os.sysconf("SC_PAGE_SIZE") / 1024**2
    cpu = (int(fields[11]) + int(fields[12])) / os.sysconf("SC_CLK_TCK")
    return perf_counter(), rss, cpu


async def _phase(pid, sessions, count):
    usage = [_usage(pid)]
    task = asyncio.gather(*(_run(ws, case) for case, ws in enumerate(sessions)))
    while not task.done():
        await asyncio.wait([task], timeout=.1)
        usage.append(_usage(pid))
    clients = await task
    elapsed = usage[-1][0] - usage[0][0]
    cpu = usage[-1][2] - usage[0][2]
    markers = [(r["case"], r["session"], r["work_id"], r["labels"]) for r in clients]
    if ([m[0] for m in markers] != list(range(count))
            or len({m[1] for m in markers}) != count or len({m[2] for m in markers}) != count):
        raise AssertionError("Client identity or result directory collision.")
    overlap = max(sum(r["start"] <= t["start"] < r["stop"] for r in clients) for t in clients)
    return {
        "wall_s": round(elapsed, 3), "median_s": round(median(c["elapsed"] for c in clients), 3),
        "max_s": round(max(r["elapsed"] for r in clients), 3), "overlap": overlap,
        "cpu_s": round(cpu, 3), "cpu_percent": round(100 * cpu / elapsed, 1),
        "cpu_peak_percent": round(max((100 * (b[2] - a[2]) / (b[0] - a[0])
                                        for a, b in zip(usage, usage[1:]) if b[0] - a[0] >= .05), default=0), 1),
        "peak_mib": round(max(p[1] for p in usage), 1), "end_mib": round(usage[-1][1], 1),
    }, markers


async def _measure(server, port, counts):
    from websockets.asyncio.client import connect

    host = f"127.0.0.1:{port}"

    def open_session():
        return connect(f"ws://{host}/_stcore/stream", origin=f"http://{host}",
                       subprotocols=["streamlit"], proxy=None, max_size=32 * 1024**2)

    for _ in range(300):
        if server.poll() is not None:
            raise RuntimeError("Test server exited.")
        try:
            ws = await open_session()
            break
        except OSError:
            await asyncio.sleep(.1)
    else:
        raise TimeoutError("Test server startup timed out.")

    pid = server.pid
    baseline = _usage(pid)[1]
    try:
        # Prime Python imports, plotting libraries and cohort files once for
        # the whole experiment. Every measured client gets a fresh session.
        warmup = await _run(ws, 10)
    finally:
        await ws.close()

    async def expired():
        await asyncio.sleep(TTL + 1)
        async with open_session() as probe:
            info = await _run(probe, -1)
            if info["sessions"] != 1:
                raise RuntimeError("A prior client session is still retained.")
        await asyncio.sleep(.5)
        return round(_usage(pid)[1], 1)

    warm_mib = await expired()
    results = {"ready_mib": round(baseline, 1), "warmup_s": round(warmup["elapsed"], 3),
               "warm_mib": warm_mib, "ttl_s": TTL, "batches": []}
    sessions_seen = set()
    for count in counts:
        starting = _usage(pid)[1]
        connections = await asyncio.gather(*(open_session() for _ in range(count)))
        try:
            first, a = await _phase(pid, connections, count)
            repeat, b = await _phase(pid, connections, count)
            ids = {x[1] for x in a} | {x[2] for x in a}
            if a != b or sessions_seen.intersection(ids):
                raise AssertionError("Unexpected session reuse or changed assignments on repeat.")
            sessions_seen.update(ids)
        finally:
            await asyncio.gather(*(ws.close() for ws in connections))
        row = dict(clients=count, start_mib=round(starting, 1), first=first, repeat=repeat,
                   closed_mib=round(_usage(pid)[1], 1), expired_mib=await expired())
        results["batches"].append(row)
        print(json.dumps(row), flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clients", type=int, nargs="+", choices=range(1, 11), default=[1, 3, 5, 10])
    parser.add_argument("--work-root", type=Path, help="Parent for the temporary, private test directory.")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        port = sock.getsockname()[1]
    with tempfile.TemporaryDirectory(dir=args.work_root, prefix="survsig-sessions-") as work:
        env = dict(os.environ, SURVSIG_BENCH_SERVER="1", SURVSIG_WORK_DIR=work,
                   SURVSIG_COHORT_CACHE_DIR=str(ROOT / ".cohort-cache"),
                   OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
                   NUMBA_NUM_THREADS="1", NUMBA_CACHE_DIR=str(ROOT / ".numba_cache"))
        command = [sys.executable, "-B", "-m", "streamlit", "run", str(Path(__file__).resolve()),
                   "--server.address=127.0.0.1", f"--server.port={port}", "--server.headless=true",
                   "--server.fileWatcherType=none", f"--server.disconnectedSessionTTL={TTL}"]
        server = subprocess.Popen(command, cwd=ROOT, env=env)
        try:
            results = asyncio.run(_measure(server, port, args.clients))
        finally:
            server.terminate()
            try:
                server.wait(timeout=10)
            except subprocess.TimeoutExpired:
                server.kill()
                server.wait()
    if args.output:
        args.output.write_text(json.dumps(results, indent=2) + "\n")
    else:
        print(json.dumps(results, indent=2))


if __name__ == "__main__":
    if os.getenv("SURVSIG_BENCH_SERVER"):
        _server_view()
    else:
        main()

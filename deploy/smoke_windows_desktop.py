"""Verify a staged desktop payload through its embedded Python and public RNA fixture."""

import argparse
import json
import os
from pathlib import Path
from secrets import token_hex
import socket
import subprocess
from time import monotonic, sleep
from urllib.error import URLError
from urllib.request import Request, urlopen


def local_port():
    with socket.socket() as server:
        server.bind(("127.0.0.1", 0))
        return server.getsockname()[1]


def request(port, path, payload=None):
    data = json.dumps(payload).encode() if payload is not None else None
    call = Request(f"http://127.0.0.1:{port}{path}", data=data,
                   headers={"Content-Type": "application/json"} if data is not None else {})
    with urlopen(call, timeout=10) as response:
        return json.loads(response.read())


def wait_for(fetch, condition, deadline, process):
    last = None
    while monotonic() < deadline and process.poll() is None:
        try:
            last = fetch()
        except URLError:
            sleep(0.4)
            continue
        if condition(last):
            return last
        sleep(0.4)
    raise RuntimeError(f"Desktop backend stopped or timed out. Last stage: {last.get('stage') if isinstance(last, dict) else 'starting'}")


def run(stage, scratch):
    python = stage / "runtime" / "python.exe"
    runner = stage / "analysis" / "runner.py"
    runtime = stage / "bio"
    if not python.is_file() or not runner.is_file() or not runtime.is_dir():
        raise ValueError("Expected the staged desktop layout.")
    scratch.mkdir(parents=True, exist_ok=False)
    state = scratch / "state"
    port = local_port()
    marker = token_hex(32)
    env = {**os.environ, "BIOHARNESS_STATE": str(state), "BIOHARNESS_HOST_STATE_ID": marker,
           "MPLCONFIGDIR": str(scratch / "matplotlib"), "NUMBA_CACHE_DIR": str(scratch / "numba")}
    command = [str(python), "-B", "-X", "utf8", "-m", "backend.cli",
               "--port", str(port), "--state", str(state), "--rna-runner", str(runner),
               "--rna-python", str(python)]
    with (scratch / "backend.log").open("xb") as log:
        proc = subprocess.Popen(command, cwd=runtime, env=env,
                                stdout=log, stderr=subprocess.STDOUT,
                                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        try:
            health = wait_for(lambda: request(port, "/api/health"), lambda result: result.get("rna_available"),
                              monotonic() + 35, proc)
            if (health.get("application") != "BioHarness" or not health.get("demo_available")
                    or health.get("host_state_id") != marker):
                raise ValueError("Embedded service did not identify the BioHarness public demo.")
            with urlopen(f"http://127.0.0.1:{port}/", timeout=6) as response:
                html = response.read(1024 * 1024)
            if b"BioHarness" not in html or b"/assets/" not in html:
                raise ValueError("The React build did not load from the embedded backend.")
            initial = request(port, "/api/runs")
            if initial.get("runs") != []:
                raise ValueError("Smoke test needs an empty isolated workbench.")
            job = request(port, "/api/runs/demo", {})
            run_url = f"/api/runs/{job['id']}"
            stop = {"awaiting_approval", "failed"}
            plan = wait_for(lambda: request(port, run_url), lambda row: row["status"] in stop, monotonic() + 100, proc)
            if (plan["stage"], plan["status"]) != ("plan", "awaiting_approval"):
                raise ValueError("Expected an independently reviewed public demo parameter plan.")
            request(port, run_url + "/action", {"action": "approve", "stage": "plan", "note": "公开样例便携测试"})
            review = wait_for(lambda: request(port, run_url), lambda row: row["status"] in stop, monotonic() + 610, proc)
            if (review["stage"], review["status"]) != ("review", "awaiting_approval"):
                failures = [row.get("error", "") for row in review["stages"] if row["status"] == "failed"]
                raise ValueError(f"The scientific worker did not reach the QC checkpoint: {failures}")
            metrics = next(row["result"] for row in review["stages"] if row["id"] == "review")
            expected = {"n_cells_input": 2753, "n_cells_kept": 2680, "n_clusters": 10, "n_unknown": 396}
            observed = {key: metrics.get(key) for key in expected}
            if expected != observed:
                raise ValueError(f"Unexpected public PBMC result: {observed}")
            request(port, run_url + "/action", {"action": "approve", "stage": "review", "note": "公开样例 QC 已核对"})
            final = wait_for(lambda: request(port, run_url), lambda row: row["status"] in {"complete", "failed"},
                             monotonic() + 40, proc)
            if final["status"] != "complete":
                raise ValueError("Approved analysis did not archive.")
            accepted = {item["name"]: item for item in final["artifacts"]}
            for name in ("audit.json", "harness_receipt.json", "bioharness_summary.json"):
                url = f"http://127.0.0.1:{port}{accepted[name]['url']}"
                with urlopen(url, timeout=15) as response:
                    if response.headers.get("Content-Length") == "0" or not response.read(1):
                        raise ValueError(f"Result could not be downloaded: {name}")
            proof = {"health": health, "science": observed, "final_status": final["status"],
                     "artifacts": sorted(accepted), "checked_with_embedded_python": True}
            (scratch / "smoke.json").write_text(json.dumps(proof, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
            return proof
        finally:
            if proc.poll() is None:
                if os.name == "nt":
                    subprocess.run(["taskkill.exe", "/PID", str(proc.pid), "/T", "/F"], check=False,
                                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                else:
                    proc.terminate()
                proc.wait(timeout=15)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, type=Path)
    parser.add_argument("--scratch", required=True, type=Path)
    args = parser.parse_args()
    stage, scratch = args.stage.resolve(), args.scratch.resolve()
    if scratch.is_relative_to(stage):
        raise ValueError("Smoke state must be kept outside the release stage.")
    print(json.dumps(run(stage, scratch), ensure_ascii=False))


if __name__ == "__main__":
    main()

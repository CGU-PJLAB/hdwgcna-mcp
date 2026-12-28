"""Run a single hdWGCNA App step outside the MCP tool request timeout."""

from __future__ import annotations

import json
import os
import sys
import traceback
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable


def write_status(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    data = {**payload, "updated_at": datetime.now(timezone.utc).isoformat()}
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
    os.replace(temporary, path)


def run_job(spec_path: Path, runner: Callable[..., dict[str, Any]] | None = None) -> None:
    spec = json.loads(spec_path.read_text(encoding="utf-8"))
    status_path = Path(spec["status_path"])
    base = {"job_id": spec["job_id"], "step": spec["step"]}
    write_status(status_path, {**base, "status": "running", "pid": os.getpid()})
    try:
        if runner is None:
            from hdwgcna_mcp_app.server import run_hdwgcna_step_impl

            runner = run_hdwgcna_step_impl
        result = runner(
            step=spec["step"],
            output_dir=spec["output_dir"],
            input_rds_path=spec.get("input_rds_path"),
            state_rds_path=spec.get("state_rds_path"),
            parameters=spec["parameters"],
            confirmed=True,
        )
        if result.get("status") != "completed":
            edits = result.get("required_edits") or []
            detail = " ".join(str(item) for item in edits) or str(result.get("status", "unknown status"))
            write_status(status_path, {**base, "status": "failed", "error": detail, "result": result})
            return
        write_status(status_path, {**base, "status": "completed", "result": result})
    except Exception as exc:
        write_status(status_path, {
            **base,
            "status": "failed",
            "error": str(exc)[-2000:],
            "traceback": traceback.format_exc()[-8000:],
        })


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python -m hdwgcna_mcp_app.app_job_worker JOB_SPEC_PATH")
    run_job(Path(sys.argv[1]))


if __name__ == "__main__":
    main()

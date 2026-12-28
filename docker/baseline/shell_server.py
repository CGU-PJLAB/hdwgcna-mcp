"""Expose a generic Docker shell to Goose over MCP stdio."""

import os
import re
import subprocess
from contextlib import suppress
from pathlib import Path
from uuid import uuid4

from fastmcp import FastMCP
from fastmcp.exceptions import ToolError

WORKSPACE = Path(os.environ.get("HDWGCNA_WORKSPACE") or Path(__file__).resolve().parents[3]).expanduser().resolve()
IMAGE = os.environ.get("HDWGCNA_BASELINE_IMAGE", "hdwgcna-baseline:0.1.2")
DATA = WORKSPACE / "singlecell-test" / "data"
OUTPUTS = WORKSPACE / "outputs"
OUTPUT_LIMIT = 12000

server = FastMCP("hdwgcna_docker_baseline")


@server.tool
def docker_shell(command: str, run_id: str, timeout_seconds: int = 900) -> dict:
    """Run a Bash command in the baseline image and return stdout, stderr and exit status.

    The input files are read-only under /data and their original absolute paths.
    The working directory is /output. It is the same folder as the absolute
    workspace path outputs/<run_id> on both the host and inside the container.
    Files persist between calls with the same run_id. Use a different run_id
    for each independent analysis run.
    Write and run your own R scripts with Rscript in the container.
    """
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", run_id):
        raise ToolError("run_id must be 1–64 letters, digits, underscores, or hyphens and start with a letter or digit.")
    if not 1 <= timeout_seconds <= 3600:
        raise ToolError("timeout_seconds must be between 1 and 3600.")
    if not DATA.is_dir():
        raise ToolError(f"Input directory is missing: {DATA}")

    output = OUTPUTS / run_id
    output.mkdir(parents=True, exist_ok=True)
    if output.is_symlink():
        raise ToolError("The run output directory cannot be a symbolic link.")
    container = f"hdwgcna-baseline-{uuid4().hex}"
    args = [
        "docker", "run", "--rm", "--init", "--pull=never",
        "--platform", "linux/arm64", "--name", container,
        "--mount", f"type=bind,src={DATA},dst=/data,readonly",
        "--mount", f"type=bind,src={DATA},dst={DATA},readonly",
        "--mount", f"type=bind,src={output},dst=/output",
        "--mount", f"type=bind,src={output},dst={output}",
        "--workdir", "/output", "--entrypoint", "/bin/bash",
        IMAGE, "-c", command,
    ]
    try:
        result = subprocess.run(args, capture_output=True, timeout=timeout_seconds)
    except FileNotFoundError as exc:
        raise ToolError("The Docker CLI was not found.") from exc
    except subprocess.TimeoutExpired as exc:
        with suppress(OSError, subprocess.TimeoutExpired):
            subprocess.run(
                ["docker", "rm", "-f", container], capture_output=True, timeout=15, check=False
            )
        raise ToolError(f"Command exceeded {timeout_seconds} seconds. Saved files are under {output}.") from exc

    return {
        "exit_code": result.returncode,
        "stdout": result.stdout[-OUTPUT_LIMIT:].decode(errors="replace"),
        "stderr": result.stderr[-OUTPUT_LIMIT:].decode(errors="replace"),
        "output_truncated": max(len(result.stdout), len(result.stderr)) > OUTPUT_LIMIT,
        "host_output_path": str(output),
    }


if __name__ == "__main__":
    server.run(transport="stdio")

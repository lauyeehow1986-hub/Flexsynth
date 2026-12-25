"""FastMCP stdio server (v3) for flexsynth relational schema ordering, auditing, and diagnostics."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

from fastmcp import FastMCP

mcp = FastMCP(
    name="flexsynth-relational-lab",
    instructions=(
        "Tools for auditing flexsynth Star/Fan/Snowflake/Diamond relational DAGs, "
        "running automatic driver=TRUE scoring (score_driver_fks), greedy Miller-Madow CMI "
        "foreign-key & sibling-spoke ordering (order_fks_cmi), full diagnose_relational() "
        "with null calibration, CardinalityShapeSimilarity, C2ST-Agg, oracle-vs-synthetic "
        "error propagation, base-R diagnostic plots, stepwise PASV benchmarking, and CRAN testthat execution."
    ),
)

MCP_DIR = Path(__file__).resolve().parent
BRIDGE_R = MCP_DIR / "r_helpers" / "flexsynth_mcp_bridge.R"
DROPIN_R_DIR = MCP_DIR.parent / "R"
DROPIN_VIG_DIR = MCP_DIR.parent / "vignettes"
SKILLS_TESTS_DIR = MCP_DIR.parent / ".agents" / "skills" / "flexsynth-testthat-builder" / "scripts"


def _log_stderr(msg: str) -> None:
    print(f"[flexsynth-relational-lab] {msg}", file=sys.stderr, flush=True)


def _run_r_bridge(action: str, payload: dict[str, Any], timeout_s: int = 300) -> dict[str, Any]:
    """Execute the R bridge script with a JSON request file and parse its JSON response."""
    r_bin = os.environ.get("FLEXSYNTH_R_BIN", "Rscript")
    if not BRIDGE_R.exists():
        return {"ok": False, "error": f"R bridge script not found at {BRIDGE_R}"}

    payload_with_paths = dict(payload)
    payload_with_paths["_dropin_r_dir"] = str(DROPIN_R_DIR)

    with tempfile.TemporaryDirectory(prefix="flexsynth_mcp_") as tmp:
        req_path = Path(tmp) / "request.json"
        res_path = Path(tmp) / "response.json"
        req_path.write_text(json.dumps({"action": action, "payload": payload_with_paths}), encoding="utf-8")

        cmd = [r_bin, "--vanilla", str(BRIDGE_R), str(req_path), str(res_path)]
        _log_stderr(f"Executing action={action}")
        try:
            proc = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                timeout=timeout_s,
                check=False,
            )
        except FileNotFoundError:
            return {"ok": False, "error": f"Rscript executable not found: {r_bin}"}
        except subprocess.TimeoutExpired:
            return {"ok": False, "error": f"R bridge timed out after {timeout_s}s for action={action}"}

        if proc.stderr.strip():
            _log_stderr(f"R stderr: {proc.stderr.strip()[:800]}")

        if not res_path.exists():
            return {
                "ok": False,
                "error": f"R bridge exited with code {proc.returncode} without producing response JSON.",
                "stdout_tail": proc.stdout[-1000:],
                "stderr_tail": proc.stderr[-1000:],
            }

        try:
            return json.loads(res_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            return {
                "ok": False,
                "error": f"Invalid JSON returned by R bridge: {exc}",
                "raw_tail": res_path.read_text(encoding="utf-8", errors="replace")[-1000:],
            }


@mcp.tool(annotations={"readOnlyHint": True, "idempotentHint": True, "openWorldHint": False})
def inspect_rel_schema_dag(schema_json_path: str, max_enum: int = 24) -> dict[str, Any]:
    """Inspect a flexsynth relational schema DAG, classify topology, and enumerate topological orders."""
    return _run_r_bridge(
        "inspect_dag",
        {"schema_json_path": schema_json_path, "max_enum": int(max_enum)},
    )


@mcp.tool(annotations={"readOnlyHint": True, "idempotentHint": True, "openWorldHint": False})
def score_driver_fks(
    data_rds_path: str,
    schema_json_path: str,
    child_table: str | None = None,
    n_bins: int = 8,
    max_levels: int = 16,
    max_rows: int = 5000,
) -> dict[str, Any]:
    """Score candidate foreign keys to automatically pick driver=TRUE for multi-parent child tables.

    Args:
        data_rds_path: Path to an .rds file holding a named list of real data.frames.
        schema_json_path: Path to JSON schema specification (roles, pk, fks).
        child_table: Optional specific child table name; if omitted, scores all multi-parent child tables.
        n_bins: Max equal-frequency bins for Miller-Madow NMI estimation.
        max_levels: Max categorical levels before rare-level lumping.
        max_rows: Deterministic row cap for fast scoring on large tables.
    """
    return _run_r_bridge(
        "score_driver_fks",
        {
            "data_rds_path": data_rds_path,
            "schema_json_path": schema_json_path,
            "child_table": child_table,
            "n_bins": int(n_bins),
            "max_levels": int(max_levels),
            "max_rows": int(max_rows),
        },
    )


@mcp.tool(annotations={"readOnlyHint": True, "idempotentHint": True, "openWorldHint": False})
def order_fks_cmi(
    data_rds_path: str,
    schema_json_path: str,
    child_table: str | None = None,
    alpha: float = 0.6,
    include_sibling_plans: bool = True,
    n_bins: int = 8,
    max_levels: int = 16,
    max_rows: int = 5000,
) -> dict[str, Any]:
    """Compute greedy Miller-Madow CMI foreign-key orderings and sequential Fan sibling-spoke chains.

    Args:
        data_rds_path: Path to an .rds file holding a named list of real data.frames.
        schema_json_path: Path to JSON schema specification (roles, pk, fks).
        child_table: Optional specific multi-parent child table; if omitted, orders all multi-parent tables.
        alpha: Trade-off in [0, 1] between CMI with child attributes and CMI with remaining FKs.
        include_sibling_plans: If True, also computes CMI-optimal sequential sibling chains for Fan hubs.
        n_bins: Max equal-frequency bins for Miller-Madow CMI estimation.
        max_levels: Max categorical levels retained during CMI estimation.
        max_rows: Deterministic row cap for large tables.
    """
    return _run_r_bridge(
        "order_fks_cmi",
        {
            "data_rds_path": data_rds_path,
            "schema_json_path": schema_json_path,
            "child_table": child_table,
            "alpha": float(alpha),
            "include_sibling_plans": bool(include_sibling_plans),
            "n_bins": int(n_bins),
            "max_levels": int(max_levels),
            "max_rows": int(max_rows),
        },
    )


@mcp.tool(annotations={"readOnlyHint": True, "idempotentHint": True, "openWorldHint": False})
def audit_star_synthesis_orders(
    data_rds_path: str,
    schema_json_path: str,
    orders: list[list[str]] | None = None,
    max_orders: int = 6,
    m: int = 3,
    seed: int = 20261224,
) -> dict[str, Any]:
    """Audit Star/Fan/Snowflake synthesis sensitivity across multiple valid topological table orders."""
    return _run_r_bridge(
        "audit_orders",
        {
            "data_rds_path": data_rds_path,
            "schema_json_path": schema_json_path,
            "orders": orders,
            "max_orders": int(max_orders),
            "m": int(m),
            "seed": int(seed),
        },
        timeout_s=600,
    )


@mcp.tool(annotations={"readOnlyHint": True, "openWorldHint": False})
def run_stepwise_table_addition(
    data_rds_path: str,
    schema_json_path: str,
    order: list[str] | None = None,
    compute_pasv: bool = True,
    n_perm: int = 12,
    m: int = 3,
    seed: int = 20261224,
) -> dict[str, Any]:
    """Run stepwise table addition S_1..S_K and optional DAG-admissible Priority-Aware Shapley (PASV) attribution."""
    return _run_r_bridge(
        "stepwise_addition",
        {
            "data_rds_path": data_rds_path,
            "schema_json_path": schema_json_path,
            "order": order,
            "compute_pasv": bool(compute_pasv),
            "n_perm": int(n_perm),
            "m": int(m),
            "seed": int(seed),
        },
        timeout_s=600,
    )


@mcp.tool(annotations={"destructiveHint": False, "openWorldHint": False})
def run_diagnose_relational(
    real_rds_path: str,
    syn_rds_path: str,
    schema_json_path: str,
    syn_oracle_rds_path: str | None = None,
    auto_oracle: bool = False,
    classifier: str = "auto",
    n_null: int = 50,
    null_mode: str = "permutation",
    k_folds: int = 5,
    max_hops: int = 2,
    plot_output_path: str | None = None,
    seed: int = 20261224,
) -> dict[str, Any]:
    """Run full diagnose_relational() (null-calibrated per-table scores, CardinalityShapeSimilarity, C2ST-Agg, error propagation) and optional base-R plot."""
    return _run_r_bridge(
        "diagnose_relational",
        {
            "real_rds_path": real_rds_path,
            "syn_rds_path": syn_rds_path,
            "schema_json_path": schema_json_path,
            "syn_oracle_rds_path": syn_oracle_rds_path,
            "auto_oracle": bool(auto_oracle),
            "classifier": classifier,
            "n_null": int(n_null),
            "null_mode": null_mode,
            "k_folds": int(k_folds),
            "max_hops": int(max_hops),
            "plot_output_path": plot_output_path,
            "seed": int(seed),
        },
        timeout_s=600,
    )


@mcp.tool(annotations={"readOnlyHint": True, "idempotentHint": True, "openWorldHint": False})
def rank_weak_tables(
    real_rds_path: str,
    syn_rds_path: str,
    schema_json_path: str,
) -> dict[str, Any]:
    """Rank every table from worst to best across fidelity axes and assign bottleneck tags."""
    return _run_r_bridge(
        "rank_weak_tables",
        {
            "real_rds_path": real_rds_path,
            "syn_rds_path": syn_rds_path,
            "schema_json_path": schema_json_path,
        },
    )


@mcp.tool(annotations={"destructiveHint": False, "openWorldHint": False})
def generate_and_run_testthat(
    pkg_path: str,
    test_files: list[str] | None = None,
    install_templates: bool = True,
    install_dropin_r: bool = False,
    install_vignette: bool = False,
    run_cran_check: bool = False,
) -> dict[str, Any]:
    """Copy CRAN-safe testthat suites (and optionally all drop-in R modules) into a flexsynth repo and run testthat / R CMD check."""
    pkg_dir = Path(pkg_path).resolve()
    if not (pkg_dir / "DESCRIPTION").exists():
        return {"ok": False, "error": f"No DESCRIPTION file found in {pkg_dir}"}

    target_dir = pkg_dir / "tests" / "testthat"
    target_dir.mkdir(parents=True, exist_ok=True)

    available = sorted(p.name for p in SKILLS_TESTS_DIR.glob("test-*.R")) if SKILLS_TESTS_DIR.exists() else []
    selected = test_files if test_files else available
    copied_tests: list[str] = []

    if install_templates:
        for fname in selected:
            src = SKILLS_TESTS_DIR / fname
            if src.exists():
                shutil.copy2(src, target_dir / fname)
                copied_tests.append(fname)

    copied_r: list[str] = []
    if install_dropin_r and DROPIN_R_DIR.exists():
        r_dir = pkg_dir / "R"
        r_dir.mkdir(parents=True, exist_ok=True)
        for r_src in sorted(DROPIN_R_DIR.glob("*.R")):
            shutil.copy2(r_src, r_dir / r_src.name)
            copied_r.append(r_src.name)

    res = _run_r_bridge(
        "run_testthat",
        {
            "pkg_path": str(pkg_dir),
            "run_cran_check": bool(run_cran_check),
        },
        timeout_s=600,
    )
    res["installed_templates"] = copied_tests
    copied_vig: list[str] = []
    if install_vignette and DROPIN_VIG_DIR.exists():
        v_dir = pkg_dir / "vignettes"
        v_dir.mkdir(parents=True, exist_ok=True)
        for v_src in sorted(DROPIN_VIG_DIR.glob("*.Rmd")):
            shutil.copy2(v_src, v_dir / v_src.name)
            copied_vig.append(v_src.name)
    res["installed_dropin_r"] = copied_r
    res["installed_vignettes"] = copied_vig
    return res


if __name__ == "__main__":
    mcp.run(transport="stdio")

"""The xspec_utils manifest declares the role of everything each tool returns, and the value of every
code default that shapes a result: each default the manifest declares is the function's own signature
default, read from the source (no XSPEC import), so a call that leaves an argument out records the
value it ran with."""

from __future__ import annotations

import ast
import json
from pathlib import Path

import pytest

from xspec_utils.skills import TOOL_MANIFEST

ROOT = Path(__file__).resolve().parents[2]
ROLES = {"measured", "constant"}
TEXT_ROLES = {"measured", "log"}


def _signature_defaults(module: str, fn: str) -> dict:
    """``{argument: default}`` of ``fn`` in ``module``'s source, a default naming a module-level constant
    read from that constant's literal."""
    tree = ast.parse((ROOT / Path(*module.split("."))).with_suffix(".py").read_text())
    constants = {t.id: node.value for node in tree.body if isinstance(node, ast.Assign)
                 for t in node.targets if isinstance(t, ast.Name)}
    [func] = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == fn]
    args = func.args.args + func.args.kwonlyargs
    defaults = [None] * (len(func.args.args) - len(func.args.defaults)) + func.args.defaults + func.args.kw_defaults
    out = {}
    for arg, node in zip(args, defaults):
        if node is not None:
            node = constants.get(node.id, node) if isinstance(node, ast.Name) else node
            out[arg.arg] = ast.literal_eval(node)
    return out


@pytest.mark.parametrize("tool", sorted(TOOL_MANIFEST))
def test_every_returned_key_and_text_declares_its_role(tool):
    entry = TOOL_MANIFEST[tool]
    returns = entry["returns"]
    properties = entry["args_schema"]["properties"]
    assert isinstance(returns, dict) and returns["$stdout"] in TEXT_ROLES
    has_output = any(p["kind"] == "output" for p in properties.values())
    assert ("$products" in returns) == has_output
    if has_output:
        assert returns["$products"] in TEXT_ROLES
    for pattern, role in returns.items():
        if pattern.startswith("$"):
            continue
        assert pattern.startswith("/") and "" not in pattern[1:].split("/"), pattern
        if isinstance(role, dict):
            assert role["role"] == "echo" and set(role) == {"role", "of"}
            of = [role["of"]] if isinstance(role["of"], str) else role["of"]
            assert of and set(of) <= set(properties), f"{pattern} echoes an undeclared argument"
        else:
            assert role in ROLES, pattern


@pytest.mark.parametrize("tool", sorted(TOOL_MANIFEST))
def test_every_declared_default_is_the_functions_own(tool):
    entry = TOOL_MANIFEST[tool]
    signature = _signature_defaults(entry["module"], entry["fn"])
    for name, prop in entry["args_schema"]["properties"].items():
        if prop["kind"] == "output":
            continue  # the runtime names the file in the call's folder
        assert name in signature or name in entry["args_schema"].get("required", []), f"{name} is no argument"
        if "default" in prop:
            assert json.dumps(prop["default"]) == json.dumps(signature[name]), name
        elif signature.get(name) is not None:
            pytest.fail(f"{tool}: argument {name} defaults to {signature[name]!r} in code; declare that default")


def test_the_session_tools_take_the_load_data_result():
    for tool in ("run_fit", "xspec_status", "plot_fit", "plot_iqu", "fit_tbfeo_hss"):
        schema = TOOL_MANIFEST[f"research_toolkit.xspec_utils.{tool}"]["args_schema"]
        assert schema["properties"]["indices"]["kind"] == "data" and "indices" in schema["required"], tool


def test_group_pha_reads_a_stored_product():
    schema = TOOL_MANIFEST["research_toolkit.xspec_utils.group_pha"]["args_schema"]
    assert schema["properties"]["pha"]["kind"] == "record"
    assert not any(p["kind"] == "path" for p in schema["properties"].values())


def test_nicer_spect_entry_names_the_tool_its_version_and_its_store():
    from xspec_utils.lib import NICER

    entry = TOOL_MANIFEST[NICER.TOOL]
    assert (entry["module"], entry["fn"]) == ("xspec_utils.lib.NICER", "nicer_spect")
    assert entry["writes"] == ["db"] and entry["algorithm_version"] == NICER.ALGORITHM_VERSION == "2"
    schema = entry["args_schema"]
    assert schema["properties"] == {"l2": schema["properties"]["l2"]} and schema["required"] == ["l2"]
    assert schema["properties"]["l2"]["kind"] == "record" and "nicer_l2" in schema["properties"]["l2"]["description"]


def test_nicer_l2_entry_takes_the_download_alone_and_stores_the_level2_product():
    """nicer_l2 stores the NICER team's standard reduction (every nicerl2 setting at its default), so the
    archive download's record is its only argument: a setting of its own would make an analysis product."""
    from xspec_utils.lib import NICER

    entry = TOOL_MANIFEST[NICER.L2_TOOL]
    assert NICER.L2_TOOL == "research_toolkit.xspec_utils.nicer_l2"
    assert (entry["module"], entry["fn"]) == ("xspec_utils.lib.NICER", "nicer_l2")
    assert entry["writes"] == ["db"] and entry["algorithm_version"] == NICER.L2_ALGORITHM_VERSION == "1"
    schema = entry["args_schema"]
    assert schema["properties"] == {"raw": schema["properties"]["raw"]} and schema["required"] == ["raw"]
    assert schema["properties"]["raw"]["kind"] == "record"
    assert "3C50" in schema["description"] and "SCORPEON" in schema["description"]
    assert entry["returns"] == {"$stdout": "log", "/obsid": "measured", "/record": "measured",
                                "/made": "measured", "/files": "measured"}


def test_the_nicer_tools_claims_outlast_their_calls():
    """A production's claim lapsing while its call still runs lets another unit take it over and refuses
    this call's commit: each tool's lease is above its call ceiling, which is above the task's own bound."""
    import yaml

    from xspec_utils.lib import NICER

    ceilings = yaml.safe_load((ROOT / "xspec_utils" / "tool_config.yaml").read_text())["call_timeout_s"]
    assert NICER.LEASE_S > ceilings["nicer_l2"] > NICER.NICERL2_TIMEOUT_S
    assert NICER.LEASE_S > ceilings["nicer_spect"] > NICER.SPECT_TIMEOUT_S

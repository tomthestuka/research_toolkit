"""Every tool reaches the data store only through ``storelib`` and declares it in its manifest entry.

Read from the source (no tool is imported or run): a manifest tool whose function, or a toolkit function
it calls, names ``storelib`` declares the store access (``writes``, ``reads`` or a ``record`` argument), and
a tool declaring one reaches ``storelib``; no ``*_utils`` package imports a store client itself; every
store a manifest names is one the toolkit is used on (``storelib.toolkit_stores``). Only ``acquire``
(fetch raw data, or reuse the stored copy) and ``data_catalog`` (a listing) turn an identifier (an ObsID,
a source name, a date) into a store record: no other tool reaches the ``storelib`` functions that find
stored data without a record (:data:`IDENTIFIER_LOOKUPS`); every other tool takes records.
"""

from __future__ import annotations

import ast
import importlib
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
PACKAGES = sorted(p.name for p in ROOT.glob("*_utils") if (p / "skills" / "__init__.py").is_file())
CLIENTS = ("boto3", "botocore", "s3fs", "fsspec", "psycopg", "psycopg2")
#: The ``storelib`` functions that find stored data without a record: the catalog's connection (SQL by
#: subject, kind, bucket) and a bare S3 client (keys listed by a prefix an identifier names).
IDENTIFIER_LOOKUPS = frozenset({"connect", "client"})
#: The tools that turn an identifier into a store record: the archive download (it stores the
#: observation, or answers with the stored copy through its production's recipe claim) and the catalog
#: listing (navigation, its answer is records).
IDENTIFIER_DOORS = frozenset({"research_toolkit.heasarc_utils.acquire", "research_toolkit.catalog_utils.data_catalog"})


def _module_file(module: str) -> Path | None:
    """The source of a toolkit module named dotted (``xspec_utils.lib.xspec_help``) or bare, as a lib/
    folder on ``sys.path`` names it (``xspec_help``)."""
    dotted = ROOT / Path(*module.split("."))
    if dotted.with_suffix(".py").is_file():
        return dotted.with_suffix(".py")
    bare = [p / "lib" / f"{module}.py" for p in map(ROOT.joinpath, PACKAGES) if (p / "lib" / f"{module}.py").is_file()]
    return bare[0] if len(bare) == 1 else None


def _dotted(node) -> str | None:
    """``a.b.c`` of a Name or an Attribute chain on a Name, else ``None``."""
    parts = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    return ".".join([node.id, *reversed(parts)]) if isinstance(node, ast.Name) else None


class _Module:
    """One module's functions: for each, the ``storelib`` names it uses and the toolkit functions it
    calls or passes on (a callback), however they were imported."""

    def __init__(self, path: Path):
        tree = ast.parse(path.read_text())
        self.aliases: dict[str, str] = {}  # a local name -> the module, or module.function, it names
        package = ".".join(path.relative_to(ROOT).with_suffix("").parts[:-1])
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for a in node.names:
                    self.aliases[a.asname or a.name.split(".")[0]] = a.name if a.asname else a.name.split(".")[0]
            elif isinstance(node, ast.ImportFrom):
                base = node.module or ""
                if node.level:
                    base = ".".join(package.split(".")[:len(package.split(".")) - node.level + 1] + ([base] if base else []))
                for a in node.names:
                    self.aliases[a.asname or a.name] = f"{base}.{a.name}" if base else a.name
        self.functions = {n.name: n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}

    def uses(self, fn: str) -> tuple[set[str], set[tuple[str, str]]]:
        """``(storelib names used, (module, function) edges)``; an edge's module is ``""`` for this one."""
        store, edges = set(), set()
        for node in ast.walk(self.functions[fn]):
            name = _dotted(node) if isinstance(node, (ast.Name, ast.Attribute)) else None
            if name is None:
                continue
            head, _, rest = name.partition(".")
            target = self.aliases.get(head, "") + (f".{rest}" if rest else "") if head in self.aliases else None
            if target is not None and target.split(".")[0] == "storelib":
                if target != "storelib":  # the module's name alone is the head of an attribute seen too
                    store.add(target.split(".")[-1])
            elif target is not None and "." in target:
                module, _, function = target.rpartition(".")
                edges.add((module, function))
            elif head in self.functions and not rest:
                edges.add(("", head))
        return store, edges


def _store_names(module: str, fn: str) -> set[str]:
    """The ``storelib`` names ``fn`` of ``module`` uses, through every toolkit function it reaches."""
    seen, todo, used = set(), [(module, fn)], set()
    while todo:
        module, fn = todo.pop()
        path = _module_file(module)
        if (module, fn) in seen or path is None:
            continue
        seen.add((module, fn))
        parsed = _Module(path)
        if fn not in parsed.functions:
            continue
        store, edges = parsed.uses(fn)
        used |= store
        todo.extend((target or module, name) for target, name in edges)
    return used


def _reaches_storelib(module: str, fn: str) -> bool:
    return bool(_store_names(module, fn) - {"StoreError", "ProductBusy", "ProductRefused"})


ENTRIES = [(package, tool, entry) for package in PACKAGES
           for tool, entry in importlib.import_module(f"{package}.skills").TOOL_MANIFEST.items()]


@pytest.mark.parametrize("package, tool, entry", ENTRIES, ids=[tool for _p, tool, _e in ENTRIES])
def test_a_tool_reaching_the_store_declares_it_and_a_declaration_is_used(package, tool, entry):
    declared = bool(entry.get("writes") or entry.get("reads")) or any(
        prop.get("kind") == "record" for prop in entry["args_schema"]["properties"].values())
    assert _reaches_storelib(entry["module"], entry["fn"]) == declared, (
        f"{tool}: {'declares store access it never uses' if declared else 'reaches storelib undeclared'}")
    # A store write is storelib.produce, and only a tool declaring writes makes one.
    assert ("produce" in _store_names(entry["module"], entry["fn"])) == bool(entry.get("writes")), tool


@pytest.mark.parametrize("package, tool, entry", ENTRIES, ids=[tool for _p, tool, _e in ENTRIES])
def test_only_acquire_and_the_catalog_turn_an_identifier_into_a_record(package, tool, entry):
    found = _store_names(entry["module"], entry["fn"]) & IDENTIFIER_LOOKUPS
    assert tool in IDENTIFIER_DOORS or not found, (
        f"{tool} finds stored data without a record (storelib.{', storelib.'.join(sorted(found))}): take the "
        "record as an argument of kind record; only acquire and data_catalog turn an identifier into a record")


def test_the_identifier_doors_are_manifest_tools():
    """A door renamed or removed would leave the rule above guarding a name no tool holds."""
    assert IDENTIFIER_DOORS <= {tool for _p, tool, _e in ENTRIES}


@pytest.mark.parametrize("package, tool, entry", ENTRIES, ids=[tool for _p, tool, _e in ENTRIES])
def test_every_store_a_manifest_names_is_one_the_toolkit_is_used_on(package, tool, entry):
    import storelib

    named = [*(entry.get("writes") or []), *(entry.get("reads") or [])]
    unknown = [n for n in named if n not in storelib.toolkit_stores()]
    assert not unknown, (f"{tool} names the store(s) {unknown}; the toolkit is used on {list(storelib.toolkit_stores())} "
                         f"(stores: in {storelib.STORES_FILE.name})")


@pytest.mark.parametrize("package", PACKAGES)
def test_no_toolkit_package_opens_a_store_client_of_its_own(package):
    for path in (ROOT / package).rglob("*.py"):
        for node in ast.walk(ast.parse(path.read_text())):
            names = ([a.name for a in node.names] if isinstance(node, ast.Import)
                     else [node.module or ""] if isinstance(node, ast.ImportFrom) else [])
            assert not any(n.split(".")[0] in CLIENTS for n in names), f"{path}: reach the store through storelib"
            # An S3 URL would read the store past storelib (fsspec readers such as astropy's).
            assert not (isinstance(node, ast.Constant) and isinstance(node.value, str)
                        and "s3://" in node.value), f"{path}: read a record through storelib, not an S3 URL"


def test_the_walk_sees_a_store_reached_through_another_module():
    """The check's own guard on today's tools: the session tools reach no store, load_data reaches it
    through a helper of its module, group_pha and the catalog listing directly, acquire's write is a
    production."""
    assert not _reaches_storelib("xspec_utils.skills.session", "run_fit")
    assert _reaches_storelib("xspec_utils.lib.xspec_help", "load_data")
    assert _reaches_storelib("xspec_utils.lib.xspec_help", "group_pha")
    assert not _reaches_storelib("xspec_utils.lib.xspec_help", "group_pha_file")
    assert _reaches_storelib("catalog_utils.lib.catalog_read", "data_catalog")
    assert "produce" in _store_names("heasarc_utils.lib.heasarc_help", "acquire")
    # The catalog listing queries the catalog; the loader and the grouping only stage records.
    assert "connect" in _store_names("catalog_utils.lib.catalog_read", "data_catalog")
    assert not _store_names("xspec_utils.lib.xspec_help", "load_data") & IDENTIFIER_LOOKUPS
    assert not _store_names("xspec_utils.lib.xspec_help", "group_pha") & IDENTIFIER_LOOKUPS


IMPORT_STYLES = {
    "from storelib import stage_in\ndef tool(r):\n    return stage_in(r, '.')\n": True,
    "import storelib as sl\ndef tool(r):\n    return sl.stage_in(r, '.')\n": True,
    "from helper import fetch\ndef tool(r):\n    return fetch(r)\n": True,
    "import helper\ndef tool(r):\n    return helper.fetch(r)\n": True,
    "import helper\ndef tool(r):\n    return list(map(helper.fetch, [r]))\n": True,
    "def _inner(r):\n    import storelib\n    return storelib.read_range(r, 10)\ndef tool(r):\n    return _inner(r)\n": True,
    "import storelib\ndef tool(r):\n    raise storelib.StoreError('no')\n": False,
    "import helper\ndef tool(r):\n    return helper.pure(r)\n": False,
}


@pytest.mark.parametrize("source, reaches", IMPORT_STYLES.items())
def test_the_walk_follows_every_import_style(tmp_path, monkeypatch, source, reaches):
    """The walk on a package of its own: a store reached by any import style, a callback included."""
    package = tmp_path / "probe_utils" / "lib"
    package.mkdir(parents=True)
    (package / "helper.py").write_text("import storelib\ndef fetch(r):\n    return storelib.stage_in(r, '.')\n"
                                       "def pure(r):\n    return r\n")
    (package / "tool.py").write_text(source)
    monkeypatch.setattr(sys.modules[__name__], "ROOT", tmp_path)
    monkeypatch.setattr(sys.modules[__name__], "PACKAGES", ["probe_utils"])
    assert _reaches_storelib("probe_utils.lib.tool", "tool") is reaches


LOOKUP_STYLES = {
    "import storelib\ndef tool(obsid):\n    return storelib.connect().execute('SELECT 1')\n": {"connect"},
    "from storelib import client\ndef tool(obsid):\n    return client().list_object_versions(Bucket='b', Prefix=obsid)\n":
        {"client"},
    "from helper import find\ndef tool(obsid):\n    return find(obsid)\n": {"connect"},
    "import helper\ndef tool(r):\n    return helper.fetch(r)\n": set(),
}


@pytest.mark.parametrize("source, found", LOOKUP_STYLES.items())
def test_the_walk_sees_a_lookup_by_identifier_however_it_is_reached(tmp_path, monkeypatch, source, found):
    """The identifier rule's walk on a package of its own: a catalog query or a bare S3 client, directly
    or through a helper, is seen; staging a record is not a lookup."""
    package = tmp_path / "probe_utils" / "lib"
    package.mkdir(parents=True)
    (package / "helper.py").write_text("import storelib\ndef fetch(r):\n    return storelib.stage_in(r, '.')\n"
                                       "def find(obsid):\n    with storelib.connect() as conn:\n"
                                       "        return conn.execute('SELECT 1', (obsid,)).fetchall()\n")
    (package / "tool.py").write_text(source)
    monkeypatch.setattr(sys.modules[__name__], "ROOT", tmp_path)
    monkeypatch.setattr(sys.modules[__name__], "PACKAGES", ["probe_utils"])
    assert _store_names("probe_utils.lib.tool", "tool") & IDENTIFIER_LOOKUPS == found

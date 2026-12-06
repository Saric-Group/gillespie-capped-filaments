"""The keys of ``cgc_input.json``, defined once in ``input_keys.json``.

The solver embeds the same file at build time (``lib/cmake/CMakeLists.txt``) and refuses inputs that ``validate`` would
refuse. The parameter classes in ``parameters.py`` are tested against it, and the key tables in ``docs/interface.md``
are generated from it.

Command line::

    python -m capped_filaments.input_keys check <cgc_input.json or directory> ...   # validate existing inputs
    python -m capped_filaments.input_keys docs [--write]                            # check / regenerate the docs tables
"""
from __future__ import annotations

import argparse
import json
import numbers
import sys
from functools import lru_cache
from pathlib import Path

SPEC_PATH = Path(__file__).with_name("input_keys.json")
DOCS_PATH = Path(__file__).resolve().parents[2] / "docs" / "interface.md"


@lru_cache(maxsize=1)
def spec() -> dict:
    """The parsed ``input_keys.json`` (read once and cached; do not modify the returned dict)."""
    return json.loads(SPEC_PATH.read_text())


def run_modes() -> list[str]:
    """Names of all run modes, the allowed values of ``run_mode``."""
    return list(spec()["run_modes"])


def mode_keys(run_mode: str) -> dict[str, dict]:
    """All keys of a run mode (common keys, inherited keys, own keys), in that order."""
    modes = spec()["run_modes"]
    if run_mode not in modes:
        raise KeyError(f"unknown run_mode '{run_mode}' (known: {', '.join(modes)})")
    mode = modes[run_mode]
    if "extends" in mode:
        keys = {k: v for k, v in mode_keys(mode["extends"]).items() if k not in mode.get("exclude", [])}
    else:
        keys = dict(spec()["common"])
    keys.update(mode["keys"])
    return keys


def ignored_keys(run_mode: str) -> dict[str, str]:
    """Keys a run mode accepts with a warning but does not use, mapped to the reason."""
    return dict(spec()["run_modes"][run_mode].get("ignored", {}))


def _type_error(key: str, entry: dict, value) -> str | None:
    kind = entry["type"]
    is_bool = isinstance(value, bool)
    if kind == "float":
        ok = isinstance(value, numbers.Real) and not is_bool
    elif kind in ("count", "integer"):
        ok = (isinstance(value, numbers.Integral) and not is_bool) or (
            isinstance(value, float) and value.is_integer())
        if ok and kind == "count" and value < 0:
            return f"'{key}' must be >= 0, got {value}"
    elif kind == "bool":
        ok = is_bool
    elif kind == "string":
        ok = isinstance(value, str)
        if ok and "choices" in entry and value not in entry["choices"]:
            return f"'{key}' must be one of {entry['choices']}, got '{value}'"
    elif kind == "count_list":
        ok = isinstance(value, list) and all(
            isinstance(v, numbers.Integral) and not isinstance(v, bool) and v >= 0 for v in value)
    else:
        raise ValueError(f"input_keys.json: unknown type '{kind}' of '{key}'")
    return None if ok else f"'{key}' must be of type {kind}, got {value!r}"


def validate(config: dict) -> tuple[list[str], list[str]]:
    """Check an input dict like the solver does. Returns (errors, warnings); the solver refuses inputs with errors."""
    errors, warnings = [], []
    run_mode = config.get("run_mode")
    if run_mode not in spec()["run_modes"]:
        return [f"'run_mode' must be one of {run_modes()}, got {run_mode!r}"], []
    keys, ignored = mode_keys(run_mode), ignored_keys(run_mode)
    for key, value in config.items():
        if key in keys:
            message = _type_error(key, keys[key], value)
            if message:
                errors.append(message)
        elif key in ignored:
            warnings.append(f"'{key}' has no effect in run_mode '{run_mode}': {ignored[key]}")
        else:
            errors.append(f"unknown key '{key}' for run_mode '{run_mode}'")
    for key, entry in keys.items():
        if entry.get("required") and key not in config:
            errors.append(f"required key '{key}' is missing")
    return errors, warnings


# ---- docs tables ------------------------------------------------------------------------------------------------------

def _markers(name: str) -> tuple[str, str]:
    return f"<!-- input-keys:{name}:start (generated from input_keys.json, do not edit) -->", f"<!-- input-keys:{name}:end -->"


def _table(keys: dict[str, dict], symbols: bool) -> str:
    header = "| Key | Type | Default | Symbol | Meaning |\n|---|---|---|---|---|" if symbols else \
        "| Key | Type | Default | Meaning |\n|---|---|---|---|"
    rows = [header]
    for key, entry in keys.items():
        default = "**required**" if entry.get("required") else entry.get("default", "")
        meaning = entry["meaning"]
        if "choices" in entry:
            meaning = "one of " + ", ".join(f"`{c}`" for c in entry["choices"]) + "; " + meaning
        cells = [f"`{key}`", entry["type"], default] + ([entry.get("symbol", "")] if symbols else []) + [meaning]
        rows.append("| " + " | ".join(cells) + " |")
    return "\n".join(rows)


def docs_tables() -> dict[str, str]:
    """Markdown for every generated block of docs/interface.md, keyed by block name."""
    common = dict(spec()["common"])
    common["run_mode"] = dict(common["run_mode"], choices=run_modes())
    tables = {"common": _table(common, symbols=False)}
    for run_mode, mode in spec()["run_modes"].items():
        own = mode["keys"]
        text = _table(own, symbols=any("symbol" in e for e in own.values()))
        if "extends" in mode:
            excluded = ", ".join(f"`{k}`" for k in mode.get("exclude", []))
            text = (f"All keys of `{mode['extends']}`" + (f" except {excluded}" if excluded else "") + ", plus:\n\n" + text)
        ignored = mode.get("ignored", {})
        if ignored:
            text += "\n\nAccepted with a warning, no effect in this mode: " + "; ".join(
                f"`{k}` ({why})" for k, why in ignored.items()) + "."
        tables[run_mode] = text
    return tables


def render_docs(text: str) -> str:
    """docs/interface.md text with every generated block replaced by the current tables."""
    for name, table in docs_tables().items():
        start, end = _markers(name)
        if start not in text or end not in text:
            raise ValueError(f"docs/interface.md has no block for '{name}' ({start} ... {end})")
        before, rest = text.split(start, 1)
        _, after = rest.split(end, 1)
        text = f"{before}{start}\n{table}\n{end}{after}"
    return text


def _input_files(paths: list[str]):
    for path in map(Path, paths):
        if path.is_dir():
            yield from sorted(path.rglob("cgc_input.json"))
        else:
            yield path


def main(argv=None) -> int:
    """Command line (see the module docstring); returns the exit code: 1 if an input has errors or the docs are stale."""
    parser = argparse.ArgumentParser(prog="python -m capped_filaments.input_keys", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    check = sub.add_parser("check", help="validate cgc_input.json files (directories are searched recursively)")
    check.add_argument("paths", nargs="+")
    check.add_argument("-q", "--quiet", action="store_true", help="only print files with errors")
    docs = sub.add_parser("docs", help="check that docs/interface.md is up to date")
    docs.add_argument("--write", action="store_true", help="regenerate the tables instead of checking")
    args = parser.parse_args(argv)

    if args.command == "docs":
        current = DOCS_PATH.read_text()
        rendered = render_docs(current)
        if args.write:
            DOCS_PATH.write_text(rendered)
            print(f"wrote {DOCS_PATH}")
            return 0
        if rendered != current:
            print(f"{DOCS_PATH} is out of date: run python -m capped_filaments.input_keys docs --write")
            return 1
        print("docs up to date")
        return 0

    n_files = n_bad = 0
    for path in _input_files(args.paths):
        n_files += 1
        try:
            errors, warnings = validate(json.loads(path.read_text()))
        except json.JSONDecodeError as error:
            errors, warnings = [f"not valid JSON: {error}"], []
        n_bad += bool(errors)
        if errors or (warnings and not args.quiet):
            print(f"{'ERROR' if errors else 'warn '} {path}")
            for message in errors + warnings:
                print(f"      {message}")
    print(f"{n_files} files, {n_bad} with errors")
    return 1 if n_bad else 0


if __name__ == "__main__":
    sys.exit(main())

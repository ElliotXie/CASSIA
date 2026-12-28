"""Every argument an R wrapper passes to Python must exist on the Python side.

The R package calls ``py_cassia$fn(name = value, ...)`` through reticulate, so a
name Python does not accept only fails when a user runs the function. These tests
read the R sources and compare them with the Python signatures; no R needed.
"""

import inspect
import re
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "CASSIA_python"))

import CASSIA  # noqa: E402


def _strip_comments(source):
    return "\n".join(re.sub(r"(^|\s)#.*$", "", line) for line in source.splitlines())


def _balanced(source, start):
    """Text between the parenthesis at *start* and its partner."""
    depth, quote = 0, None
    for i in range(start, len(source)):
        ch = source[i]
        if quote:
            if ch == quote and source[i - 1] != "\\":
                quote = None
        elif ch in "\"'":
            quote = ch
        elif ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth == 0:
                return source[start + 1:i]
    raise ValueError("unbalanced parentheses")


def _split_args(text):
    parts, depth, quote, current = [], 0, None, ""
    for ch in text:
        if quote:
            quote = None if ch == quote else quote
        elif ch in "\"'":
            quote = ch
        elif ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        if ch == "," and depth == 0 and not quote:
            parts.append(current)
            current = ""
        else:
            current += ch
    return [p.strip() for p in parts + [current] if p.strip()]


def _arg_names(text):
    names = []
    for part in _split_args(text):
        match = re.match(r"([A-Za-z_.][\w.]*)\s*=(?!=)", part)
        if match:
            names.append(match.group(1))
    return names


def r_calls():
    calls = []
    for path in sorted((REPO / "CASSIA_R" / "R").glob("*.R")):
        source = _strip_comments(path.read_text(encoding="utf-8"))
        for match in re.finditer(r"py_cassia\$(\w+)\(", source):
            calls.append((path.name, match.group(1), _arg_names(_balanced(source, match.end() - 1))))
    return calls


def r_formals(name):
    for path in (REPO / "CASSIA_R" / "R").glob("*.R"):
        source = _strip_comments(path.read_text(encoding="utf-8"))
        match = re.search(rf"^{name}\s*<-\s*function\(", source, re.M)
        if match:
            formals = {}
            for part in _split_args(_balanced(source, match.end() - 1)):
                key, _, default = part.partition("=")
                formals[key.strip()] = default.strip()
            return formals
    raise AssertionError(f"{name} not found")


@pytest.mark.parametrize("filename,function,names", r_calls())
def test_r_arguments_exist_in_python(filename, function, names):
    target = getattr(CASSIA, function, None)
    assert target is not None, f"{filename}: CASSIA.{function} does not exist"
    if not (inspect.isfunction(target) or inspect.isclass(target)):
        return
    parameters = inspect.signature(target).parameters
    if any(p.kind is p.VAR_KEYWORD for p in parameters.values()):
        return
    unknown = [n for n in names if n not in parameters]
    assert not unknown, f"{filename}: {function}() does not accept {unknown}"


def test_runCASSIA_exposes_fused_boost_arguments():
    formals = r_formals("runCASSIA")
    assert {"mode", "cluster_name", "output_name", "boost_iterations"} <= set(formals)


def test_symphonyCompare_default_preset_is_valid():
    from CASSIA.core.model_settings import get_model_settings

    default = r_formals("symphonyCompare")["model_preset"].strip("\"'")
    assert default in get_model_settings().get_symphony_presets()

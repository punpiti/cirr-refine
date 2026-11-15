#!/usr/bin/env python3
"""Check research-engine AST fingerprints recorded with this source version."""

import ast
import hashlib
import json
from pathlib import Path
import sys


def canonical(node):
    if isinstance(node, ast.AST):
        fields = {}
        for name, value in ast.iter_fields(node):
            if name == "type_params":
                continue
            if name == "body" and isinstance(value, list) and value:
                first = value[0]
                if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                    value = value[1:]
            fields[name] = canonical(value)
        return {"node": type(node).__name__, **fields}
    if isinstance(node, list):
        return [canonical(value) for value in node]
    return node


def fingerprint(node):
    return hashlib.sha256(json.dumps(canonical(node), sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def symbols(source):
    result = {}
    for node in ast.parse(source).body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            result[node.name] = node
        elif isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            result[node.targets[0].id] = node
    return result


def check(package_dir):
    manifest = json.loads((package_dir / "engine_provenance.json").read_text())
    count = 0
    for record in manifest["modules"]:
        current = symbols((package_dir / record["runtime_file"]).read_text())
        for name, expected in record["symbols"].items():
            if name not in current or fingerprint(current[name]) != expected:
                raise AssertionError(f"Research engine differs: {record['runtime_file']}:{name}")
            count += 1
    return count


if __name__ == "__main__":
    package = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "src/cirr_refine"
    print(f"Research engine fingerprints: {check(package)} symbols match.")

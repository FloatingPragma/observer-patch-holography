"""Bind exact historical source texts to their published coordinate system."""

import ast
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
PREFIX = "oph-model-sim/oph_model_sim/"


def reference(name):
    local = HERE / "reference" / (name + ".txt")
    if local.is_file():
        return local
    for parent in HERE.parents:
        other = parent / PREFIX / name
        if other.is_file():
            return other
    raise FileNotFoundError("Missing angular convention " + name)


def arrays():
    class Golden(ast.NodeTransformer):
        def visit_Name(self, node):
            if node.id != "PHI":
                raise ValueError("Unexpected coordinate expression")
            return ast.Constant(2)

    data = {}
    for stmt in ast.parse(reference("boards.py").read_bytes()).body:
        if (
            isinstance(stmt, ast.Assign)
            and len(stmt.targets) == 1
            and isinstance(stmt.targets[0], ast.Name)
        ):
            name = stmt.targets[0].id
            if name in ("BASE_FACES", "BASE_VERTICES"):
                data[name] = [
                    list(row)
                    for row in ast.literal_eval(Golden().visit(stmt.value.args[0]))
                ]
    if set(data) != {"BASE_FACES", "BASE_VERTICES"}:
        raise ValueError("Root cell geometry missing")
    return data


def verify_inputs(data):
    for name in ("boards.py", "bigboard.py"):
        value = hashlib.sha256(reference(name).read_bytes()).hexdigest()
        if value != data["source_sha256"][PREFIX + name]:
            raise ValueError("Angular source binding changed: " + name)
    if arrays() != data["geometric_literals"]:
        raise ValueError("Original base faces or tangent port vectors changed")

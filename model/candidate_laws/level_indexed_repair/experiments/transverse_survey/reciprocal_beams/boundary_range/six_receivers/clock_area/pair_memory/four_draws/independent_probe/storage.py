"""Intern repeated local books and windows without dropping any paid history."""

import gzip
import json


def pack(data):
    local = {}
    windows = {}

    def fold(node):
        if isinstance(node, list):
            return [fold(v) for v in node]
        if not isinstance(node, dict):
            return node
        if node and all(k.isdecimal() and isinstance(v, str) for k, v in node.items()):
            block = tuple(
                (int(k), local.setdefault(v, len(local)))
                for k, v in sorted(node.items())
            )
            return {"window": windows.setdefault(block, len(windows))}
        return {k: fold(v) for k, v in sorted(node.items())}

    entries = fold(data)
    return json.dumps(
        [list(local), list(windows), entries], separators=(",", ":")
    ).encode()


def read_archive(path):
    with gzip.open(path, "rt") as f:
        local, windows, entries = json.load(f)
    books = [{str(h): local[i] for h, i in row} for row in windows]

    def unfold(node):
        if isinstance(node, list):
            return [unfold(v) for v in node]
        if not isinstance(node, dict):
            return node
        if node.keys() == {"window"}:
            return books[node["window"]]
        return {k: unfold(v) for k, v in node.items()}

    return unfold(entries)

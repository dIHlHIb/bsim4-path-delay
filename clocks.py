"""Replay the C++ device checks and export the clock inputs for Lean."""
from fractions import Fraction
from pathlib import Path
import os
import sys
import tempfile

from support import launch
from results import parse, groups
from paths import cases


def ticks(value):
    t = Fraction(value) * (5 * 2**100)
    if t.denominator != 1 or t < 0:
        raise ValueError("time outside tick representation")
    return t.numerator


def pair(a, b):
    return f"⟨{ticks(a)}, {ticks(b)}⟩"


def certificate():
    logs = []
    rows = {}
    with tempfile.TemporaryDirectory() as d:
        for name, batch in zip(("check", "finecheck"), groups()):
            exe = Path(d) / name
            launch([os.environ.get("CXX", "c++"), "-std=c++17", "-O2", "-fno-fast-math",
                    "-ffp-contract=off", "-DLEAN_CLOCKS", "-I.", name + ".cpp", "-o", exe],
                   timeout=90)
            print("Checking", name, len(batch), "files", flush=True)
            log = launch([exe, *batch], timeout=1120)
            logs.append(log)
            start = potential = None
            windows = []
            for line in log.splitlines():
                fields = line.split()
                if line.startswith("START "):
                    assert start is None
                    start = pair(*(Fraction(int(x), 40) for x in fields[1:]))
                if line.startswith("WINDOW "):
                    assert int(fields[1]) == len(windows) + 1
                    windows.append(pair(*map(float.fromhex, fields[2:])))
                if line.startswith("POTENTIAL "):
                    a, b, loss = map(float.fromhex, fields[1:])
                    potential = f"{pair(a,b)}, {ticks(loss)}"
                if line.startswith("PASS "):
                    k, tag, _ = batch[fields[-1]]
                    assert start and potential and len(windows) == k[1] - 1
                    result = pair(*map(float, fields[5:7]))
                    # As in results.py, the finer run supersedes the two original
                    # point certificates for each mixed 10 mV case.
                    rows[k, tag] = ("⟨" + start + ",\n    [ " + ",\n      ".join(windows)
                                    + " ],\n    " + potential + ",\n    " + result + "⟩")
                    start = potential = None
                    windows = []
        parse(logs)
    text = ["import Passage", "", "namespace Delay", "", "def records : List Record := ["]
    parts = []
    for k in cases:
        label = f"⟨{str(k[0]=='mix').lower()}, {k[1]}, {k[2]}⟩"
        parts.append("  ⟨" + label + ",\n   " + ",\n   ".join(rows[k, t] for t in ("box","F","S")) + "⟩")
    text += [",\n".join(parts) + "]", "", "end Delay", ""]
    return "\n".join(text)


if __name__ == "__main__":
    os.chdir(Path(__file__).resolve().parent)
    path = Path("lean/Records.lean")
    data = certificate()
    if sys.argv[1:] == ["--write"]:
        path.write_text(data)
    elif path.read_text() != data:
        sys.exit("Archived clock data differ from the fresh replay")
    print("PASS clock data")

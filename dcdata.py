"""Export the actual DC face enclosures, with exact signed dyadic endpoints."""
from fractions import Fraction
from pathlib import Path
import sys
import tempfile
from support import compile_into, launch


def number(x):
    n = Fraction(float.fromhex(x)) * 2**100
    if n.denominator != 1:
        raise ValueError("DC tick scale is too coarse")
    return n.numerator


def export():
    with tempfile.TemporaryDirectory() as d:
        exe = Path(d) / "dc"
        compile_into("lean/dc.cpp", exe)
        log = launch([exe], timeout=60)
    rows = [dict() for _ in range(7)]
    for line in log.splitlines():
        if line.startswith("FACE "):
            _, i, v, a, b = line.split()
            rows[int(i)][number(v)] = (number(a), number(b))
    low, high = sorted(rows[0])
    out = ["-- Exact voltage and current endpoints in units of 2^(-100).",
           "namespace Delay", "", f"def low : Int := {low}", f"def high : Int := {high}",
           "", "structure DCRow where", "  loMin : Int", "  loMax : Int",
           "  hiMin : Int", "  hiMax : Int", "", "def dcRows : List DCRow := ["]
    for i, row in enumerate(rows):
        if sorted(row) != [low, high]:
            raise ValueError("inconsistent DC face coordinates")
        out.append("  ⟨" + ", ".join(map(str, (*row[low], *row[high]))) +
                   ("⟩," if i < 6 else "⟩]"))
    return "\n".join(out + ["", "end Delay", ""])


if __name__ == "__main__":
    text = export()
    dest = Path("lean/DCData.lean")
    if sys.argv[1:] == ["--write"]:
        dest.write_text(text)
    elif dest.read_text() != text:
        sys.exit("DC face data differ from fresh replay")
    print("PASS DC face data")

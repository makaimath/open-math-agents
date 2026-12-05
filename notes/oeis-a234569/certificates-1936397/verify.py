"""Replay the original A234569 check and the additional witnesses from this directory."""
import gzip
import importlib.util
import json
from pathlib import Path

from cypari import pari


def main():
    here = Path(__file__).resolve().parent
    original = here.parent / "certificates-641419"
    spec = importlib.util.spec_from_file_location("original_verifier", original / "verify.py")
    verifier = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(verifier)
    verifier.main()
    with gzip.open(original / "partition-prime-certificates.json.gz", "rt") as stream:
        x, y = [row[0] for row in json.load(stream)[-2:]]
    archive = here / "additional-certificates.json.gz"
    if archive.is_file():
        with gzip.open(archive, "rt") as stream:
            rows = json.load(stream)
    else:
        # Reconstruct certificates from the three witness indices.
        pari.allocatemem(128 << 20, 1024 << 20, silent=True)
        rows = []
        for z in (874847, 1454239, 1936397):
            cert = pari(f"primecert(numbpart({z-1}))")
            rows.append((z, json.loads(str(cert))))
    if [z for z, cert in rows] != [874847, 1454239, 1936397]:
        raise ValueError("unexpected witness list")
    for z, cert in rows:
        if not y < z < x + y:
            raise ValueError(f"invalid chain extension at {z}")
        if pari(f"isprime({z})") != 1:
            raise ValueError(f"composite index {z}")
        if int(pari(f"numbpart({z-1})")) != cert[0][0]:
            raise ValueError(f"partition value mismatch at {z}")
        if pari.primecertisvalid(cert) != 1:
            raise ValueError(f"invalid certificate at {z}")
        x, y = y, z
    first_possible = int(pari(f"nextprime({x+y})"))
    print(f"Verified {len(rows)} additional witnesses through {y}.")
    print(f"Every required gap with right endpoint below {first_possible} holds.")


if __name__ == "__main__":
    main()

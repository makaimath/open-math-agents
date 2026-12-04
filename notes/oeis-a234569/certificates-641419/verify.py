"""Replay the finite A234569 gap check with Python 3 and cypari."""
import gzip
import json
from pathlib import Path

from cypari import pari


def require(condition, message):
    if not condition:
        raise ValueError(message)


def is_term(p):
    return pari(f"isprime({p}) && isprime(numbpart({p - 1}))") == 1


def main():
    with gzip.open(Path(__file__).with_name("partition-prime-certificates.json.gz"), "rt") as f:
        rows = json.load(f)
    chain = [p for p, cert in rows]
    require(chain == sorted(set(chain)), "witnesses must be strictly increasing")
    require(chain[:6] == [p for p in range(2, 500) if is_term(p)], "incorrect prefix")
    require(chain[-1] == 641419, "incorrect endpoint")
    for p, cert in rows:
        require(pari(f"isprime({p})") == 1, f"composite index {p}")
        n = cert if isinstance(cert, int) else cert[0][0]
        require(pari(f"numbpart({p - 1})") == n, f"incorrect partition number at {p}")
        require(pari.primecertisvalid(cert) == 1, f"invalid certificate at {p}")
    for x, y, z in zip(chain[4:], chain[5:], chain[6:]):
        require(z < x + y, f"gap fails at {z}")
    print(f"Verified {len(chain)} witnesses through {chain[-1]}.")


if __name__ == "__main__":
    main()

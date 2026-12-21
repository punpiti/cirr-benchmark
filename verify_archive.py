"""Verify every file of the extracted archive against SHA256SUMS.txt (standard library only)."""
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def main():
    lines = (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    for line in lines:
        digest, name = line.split("  ", 1)
        h = hashlib.sha256()
        with (ROOT / name).open("rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        if h.hexdigest() != digest:
            raise SystemExit(f"SHA-256 mismatch: {name}")
    print(f"Verified {len(lines)} files")


if __name__ == "__main__":
    main()

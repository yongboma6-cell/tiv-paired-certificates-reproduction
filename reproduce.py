"""Check the bundled BR1 proof and regenerate the paper's selected statistics."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import csv
import json

from tiv_repro import br1_verify, statistics

ROOT = Path(__file__).resolve().parent


def verify_manifest():
    rows = (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    for row in rows:
        digest, filename = row.split("  ", 1)
        actual = sha256((ROOT / filename).read_bytes()).hexdigest()
        if actual != digest:
            raise ValueError(f"SHA-256 mismatch: {filename}")
    return len(rows)


def verify_saved_pair():
    packet = json.loads((ROOT / "data/N040_1.000.json").read_bytes())
    br1_verify.check_identity(packet)
    row = {field: float.fromhex(value) for field, value in packet["input_hex"].items()}
    identity = br1_verify.digest(row)
    with (ROOT / "data/br1-primary.csv").open(encoding="utf-8", newline="") as file:
        matched = [r for r in csv.DictReader(file)
                   if (r["record_id"], float(r["threshold_m"])) == ("N040", 1.0)]
    assert len(matched) == 1 and matched[0]["input_id"] == identity
    assert packet["proxy"]["classification"] == "certified-empty"
    cover, rectangle = br1_verify.verify_pair(packet)
    assert cover["verified"] and rectangle["verified"]
    return {"case": "N040", "threshold_m": 1.0, "input_sha256": identity,
            "proxy": cover, "rectangle": rectangle}


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled. Remove -O or PYTHONOPTIMIZE.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("artifact-results"),
                        help="New directory for regenerated results.")
    args = parser.parse_args()
    count = verify_manifest()
    output = args.output.resolve()
    if output.exists():
        parser.error("Choose a fresh --output directory.")
    proof = verify_saved_pair()
    print(f'{proof["case"]}: verified {proof["proxy"]["rejected_leaves"]} rejection leaves '
          "and three rectangle nodes.")
    output.mkdir(parents=True)
    (output / "verified-pair.json").write_text(
        json.dumps(proof, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n"
    )
    statistics.aggregate(output)
    print(f"PASS: {count} file identities checked. Reports: {output}")


if __name__ == "__main__":
    main()


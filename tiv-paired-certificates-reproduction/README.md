# Paired certificates for vehicle prediction

Minimal reproduction artifact for *Diagnosing Geometric Surrogate-Induced Infeasibility in Vehicle Prediction with Paired Certificates*. The manuscript revision hash and the source hashes of the public data projections are listed in [artifact.json](artifact.json).

## Run

Use Python **3.12**. The only dependencies are NumPy and mpmath.

```bash
python -m pip install -r requirements.txt
python reproduce.py --output artifact-results
```

The command checks the SHA-256 inventory first. Use a new output directory for each run. Keep Python assertions enabled.

## What the output shows

| Report | Reproduced result |
|---|---|
| `verified-pair.json` | For the saved synthetic BR1 input N040 at 1.000 m, the verifier checks the 27-node exclusion tree, including 14 rejecting leaves, and recomputes the clearance bounds for one admissible rectangular witness at all three nodes. |
| `recomputed.json` | The 986 primary records and 154 pointwise-loss conditions (138 excluded, 9 with a different proxy witness, 7 unresolved); the paired cross-model counts and 172/166 witness-transfer counts; saved offline call and time comparisons; the eight native replay pairs and the 24 historical closed-loop pairs. |
| `near-threshold/` | Error-band, classification and transition tables for the 36 registered sources and the 35-source post hoc isolation analysis. The recomputation checks all 1,440 saved node/task labels. |

The proof check recomputes interval residuals and the rectangular support-gap bounds. It uses the declared BR1 model, stored binary64 inputs and three prediction nodes. The other results are reaggregations of archived measurements or classifications. Offline timings are saved measurements. The package runs without MATLAB, CarSim, native simulation or optimization. Full-cohort proof generation and raw simulator replay remain outside its scope.

## Contents and provenance

- `data/N040_1.000.json` contains the complete paired numerical payload. `tiv_repro/br1_*.py` contains the extracted independent verification routines.
- The other files in `data/` retain the fields needed for counts, paired timing and error analysis. `data/c3-call-projection.csv.gz` is read directly by Python. `artifact.json` lists each source identity and projection.
- `SHA256SUMS` covers scripts, dependencies, data and provenance. `artifact-results/` contains local outputs.

For citation, use the manuscript title and the repository release tag. Check the repository for the authors' licensing terms.


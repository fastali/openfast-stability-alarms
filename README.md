# Fixed Nacelle Vibration Alarms for Rotor Imbalance

[Browse the data](https://fastali.github.io/openfast-stability-alarms/) in the browser.

This simulation study tests whether nacelle vibration alarms calibrated on healthy neutral inflow transfer to other atmospheric stability regimes. We used OpenFAST with the NREL 5 MW land-based turbine at 8 and 14 m/s, with 0, 20, and 80 kg added at one blade tip, and emulated a low-cost 10 Hz accelerometer. At 14 m/s in natural TurbSim inflow, the false-positive rate of the pooled RMS alarm rose from 10.0% in neutral inflow to 25.8% in stable inflow. Lateral 1P (the once-per-revolution component) completely separated the healthy and 80 kg scores in 12 of 14 speed–regime cells and nearly separated them in the other two. The pooled lateral 1P alarm still missed 96.7% of 20 kg windows in natural-neutral inflow at 8 m/s. These results describe the simulated cases and sensor emulation, not field detection performance.

## Repository contents

| Path | Contents |
| --- | --- |
| [`src/`](src/) | Simulation matrix, sensor and scoring code, and audit tools for physical-channel archives. |
| [`docker/`](docker/) | Engine and experiment build recipes, plus the pilot-gated main launcher. |
| [`model/`](model/) | Reference turbine inputs, upstream licenses, and file checksums. |
| [`inputs/`](inputs/) | Archived pilot and main manifests, per-case OpenFAST decks, TurbSim inputs, completion records, and engine checksums and package inventories. Paths in these decks are internal to the simulation container. |
| [`results/`](results/) | Frozen window scores, thresholds, alarm counts, paired deltas, inflow summaries, and provenance. |
| [`results/analysis/`](results/analysis/) | Reference analysis tables and four figures in PNG, PDF, and SVG. |
| [`scripts/`](scripts/) | Offline score replay and independent numerical verification. |
| [`tests/`](tests/) | Simulation and signal-processing unit tests. |
| [`data/`](data/) | License notice for study-generated data and results. |

## Browser explorer

Publish the site in `docs/` as-is with GitHub Pages (Settings → Pages → Deploy from a branch → `main` → `/docs`). To preview it locally, run `python -m http.server --directory docs 8000` and open `http://localhost:8000/`. No build or third-party runtime is needed; a loaded explorer works with its in-memory data without further requests. The window page requires a browser with `DecompressionStream` for the gzip file.

If the frozen exports change, run `python scripts/build_site_data.py` to refresh the byte-for-byte copies in `docs/data/` and `docs/figures/`. Verify them with `python -m unittest discover -s tests -p test_site_data.py`; run browser-independent logic tests with `node --test tests/site_logic.test.mjs` (Node 22+).

## Replay the analysis from window scores

Run from the repository root with CPython 3.13. The dependency installation may need a package mirror; the replay needs neither network access nor a simulator. Leave Python assertions enabled.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I scripts/revise_from_scores.py results replay
python -I scripts/verify_revision.py results replay
```

The replay writes eight CSVs, `verification.json`, and four figures to `replay/`. With the pinned environment, compare the numerical files byte-for-byte with the references:

```sh
for ref in results/analysis/*.csv results/analysis/verification.json; do
    cmp "$ref" "replay/${ref##*/}" || exit 1
done
```

The verifier independently checks 996,480 archived test labels in 8,304 rate cells, 5,190 paired regime contrasts, and 112 empirical rank AUCs. The false-positive and false-negative rates use 120 test windows per cell (ten 60-second windows per seed, twelve seeds). The healthy calibration seeds are disjoint from the test seeds. Paired regimes share seed IDs, not identical wind time series. `first_s` in the replay is measured after the 80 s warm-up; a blank value indicates no alarm. The imposed imbalance is present from the start of a faulty simulation.

## Rerun the simulations

The archived engine was built from OpenFAST v4.2.1 commit `2daa99a0f9f573642816d6f52c07a2e3b77a85f1`, including TurbSim and the reference DISCON controller. The turbine decks under `model/` use OpenFAST `r-test` commit `6fda1b18fe6d720fdd47c6b18823b3a755cd004c`. The engine recipe verifies the source archive; the original package and binary inventories are in `inputs/`. The apt package resolution is not locked to a snapshot.

On a Linux machine with Docker, download the pinned source archive into a temporary build context, build the engine, then build the experiment image. The experiment image checks the model assets and runs the unit tests during the build.

```sh
engine_context=$(mktemp -d)
curl -fL --retry 3 \
    https://codeload.github.com/OpenFAST/openfast/tar.gz/2daa99a0f9f573642816d6f52c07a2e3b77a85f1 \
    -o "$engine_context/of.tar.gz"
docker build -f docker/Dockerfile.engine -t openfast-alarm-engine:4.2.1 "$engine_context"
docker build -f docker/Dockerfile -t openfast-alarm-study:4.2.1 .
```

Run the 34-case pilot, then launch the 552-case main matrix. Use a fresh writable data directory. To resume an interrupted run, use the same image, worker count, and data directory; the manifest must match.

```sh
DATA_DIR="$PWD/run-data"
mkdir -p "$DATA_DIR"
docker run --rm --user "$(id -u):$(id -g)" --cpus 4 --memory 16g \
    --pids-limit 128 --network none --read-only --cap-drop ALL \
    --security-opt no-new-privileges \
    --tmpfs /tmp:rw,noexec,nosuid,nodev,size=128m \
    --mount "type=bind,src=$DATA_DIR,dst=/run-data" \
    openfast-alarm-study:4.2.1 pilot --root /run-data/pilot --workers 4
sh docker/launch-main.sh "$DATA_DIR"
```

The main run takes roughly 4 hours on 12 cores (about 300 s per case × 552 cases ÷ 12 workers), excluding the pilot, and produces about 5 GB of output. Use a filesystem with more than 100 GB free at startup because the archived simulation code enforces a 100 GB free-space guard throughout the run. The launcher accepts `WORKERS` and `IMAGE` environment overrides. The independent score replay above uses the frozen public exports; it does not read this new simulation output.

## Raw simulation output

The raw output of all 552 main and 34 pilot runs (TurbSim wind fields, physical time series, per-case logs and completion records) is a single 5.36 GB archive, `openfast-stability-alarms-raw-v1.tar.gz`, hosted on Google Drive:

https://drive.google.com/file/d/11Ds3tMATMKLZhnaJ0g9LR4FR3epAC_gz/view?usp=sharing

SHA-256: `a81fb6a674edf53c74ba8157ab0d2f9e9ea8d8b563136a05314d8b4037534169`

It is licensed under CC BY 4.0, like the other data in this repository. Compiled engine binaries are not included.

## Citation and licenses

Ali Nuri Şeker (2026). *Fixed Nacelle Vibration Alarms for Rotor Imbalance: An OpenFAST Study of Atmospheric Stability*, version 1.0.0. See [`CITATION.cff`](CITATION.cff) for machine-readable metadata.

Study code is [MIT-licensed](LICENSE). Study-generated data and results are licensed under [CC BY 4.0](data/LICENSE-DATA.md). The OpenFAST `r-test` model files in `model/`, upstream TurbSim input, and upstream-derived parts of the archived decks remain under Apache-2.0; see the [OpenFAST license](model/OPENFAST-LICENSE) and [`r-test` license](model/R-TEST-LICENSE).

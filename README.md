# GRETAAnalysis

GRETA SFB data sorting and gamma-ray tracking for mode-2 (multi-crystal) events.

## Build

Requires ROOT and scons. From this directory:

```bash
scons readGreta trackGreta
```

Optional tracking trace to stderr:

```bash
scons TRACK_DEBUG=1 trackGreta
```

On macOS, OpenMP for `trackGreta -j N` needs `brew install libomp`.

## Two-pass workflow

Tracking is always a separate pass. Pass 1 builds coincidences; pass 2 runs CTK tracking.

### Pass 1 — `readGreta`

Reads SFB stream data, groups hits into coincidences, writes tree **`gdata`**:

| Branch  | Type    | Description                             |
|---------|---------|-----------------------------------------|
| `g2Out` | `g2OUT` | Full mode-2 coincidence (pre-Doppler)   |
| `g3Out` | `g3OUT` | Mode-3 crystals in the same coincidence |

```bash
./readGreta -f <datafile> -rootFile out.root
```

Common flags: `-readCal <file>`, `-calibrationRun`, `-hole <1–120>`, `-withHFC`.

### Pass 2 — `trackGreta`

Reads `g2Out` from pass 1, runs CTK tracking, writes `g2Out` and **`tracked`** (`GretaTrackedEvent`).

```bash
./trackGreta -i out.root -o tracked.root \
    -trackingChat tracking/greta_readGreta.chat
```

CTK parameters live in `tracking/greta_readGreta.chat` (used only by `trackGreta`).

For large files, use process parallelism (recommended over `trackGreta -j N`):

```bash
./scripts/trackGretaParallel.sh -j 8 \
    -i out.root -o tracked.root \
    -trackingChat tracking/greta_readGreta.chat
```

## ROOT macros

Load the shared library before reading `g2Out` or `tracked`:

```cpp
.x LoadGretaLibrary.C
```

## Other executables

| Target     | Purpose                                      |
|------------|----------------------------------------------|
| `readGreta` | Pass 1: SFB → coincidences → ROOT           |
| `trackGreta`| Pass 2: CTK tracking on `g2Out`             |
| `GEB_HFC`   | HFC wrapper for compressed input (`-withHFC`); build with `scons GEB_HFC` |


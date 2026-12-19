# GRETAAnalysis

Sort GRETA SFB data into coincidences. Tracking is a separate, optional second pass: if you only want the sorted tree, stop after `readGreta`.

## Sorting

### Build

Requires ROOT and scons. From this directory:

```bash
scons readGreta
```

Compressed input also needs the HFC wrapper:

```bash
scons GEB_HFC
```

`readGreta` reads `crmat.dat` from the working directory (crystal-to-lab rotation).

### Run

```bash
./readGreta -f <datafile> -rootFile out.root
```

| Flag | What it does |
|------|----------------|
| `-f <path>` | Input. A complete filename is read as one file. A prefix that is not itself a file is scanned as `prefix<end>` for end numbers 1–999. |
| `-rootFile <name>` | Output ROOT file. |
| `-readCal <file>` | Load a GRETA calibration file. Without it, nominal gains are used. |
| `-calibrationRun` | Fill calibration histograms only. No `gdata` tree is written. |
| `-hole <1–120>` | One quad. Looks for `prefix<crystal>_<end>` for the four crystals `4*hole` … `4*hole-3`, and keeps only the files that exist. |
| `-withHFC` | Read through `./GEB_HFC -p <file>` instead of opening the file directly. |
| `-coincWindow <ticks>` | Coincidence window in timestamp ticks. Default 50 when the flag is omitted. |

### Coincidence

Hits are grouped in `src/readGretaMultiCrystal.cpp`. The window is `-coincWindow` (default 50 timestamp ticks). A hit stays in the current coincidence when its timestamp is within that window of the coincidence time and is not earlier than that time. A backward timestamp starts a new coincidence.

The tree is filled only when `g2Out` or `g3Out` has at least one crystal. At the end of each input the last coincidence is written, then the file (or HFC pipe) is closed.

### Output

Tree **`gdata`**:

| Branch | Type | Contents |
|--------|------|----------|
| `g2Out` | `g2OUT` | Mode-2 crystals in the coincidence (pre-Doppler). `xtals[].ener[channel]` is `ipmsg.ener/1000` (keV). Channel 36 is the core. |
| `g3Out` | `g3OUT` | Mode-3 crystals in the same coincidence. `ener[]` is the raw filter value; `ccE` / `segE` are the calibrated energies. |

In ROOT the split branch is indexed crystal first, then channel:

```text
g2Out.xtals.ener[crystal][36]
```

`g2Out.xtals.ener[36]` is crystal 36, not the core of crystal 0.

Load the dictionary before drawing `g2Out` or `g3Out`:

```cpp
.x LoadGretaLibrary.C
```

### Mode-2 dump

`scons` also builds `dumpMode2Subtype`, which writes one CSV row per mode-2 record of a chosen routing-header subtype:

```bash
./dumpMode2Subtype <mode2file> <rhSubType> <out.csv>
```

## Tracking

Optional. `readGreta` does not track. Pass 2 reads `g2Out` from the sorted file, runs CTK, and writes a new file.

### Build

```bash
scons trackGreta
```

Trace tracking to stderr with `scons TRACK_DEBUG=1 trackGreta`. On macOS, `trackGreta -j N` needs `brew install libomp`. For more than one worker, the process script below is the one to use.

### Run

```bash
./trackGreta -i out.root -o tracked.root \
    -trackingChat tracking/greta_readGreta.chat
```

CTK parameters are only in the chat file (`tracking/greta_readGreta.chat`). Coincidence grouping stays in `readGreta`.

The input tree is `gdata` (override with `-tree`). The branch must be `g2Out`; an older file with branch `g2` is still accepted. Other flags: `-entryMin`, `-entryMax`, `-j N` (OpenMP threads, default 1), `-queryEntries` (print the entry count and exit).

The output tree keeps the input tree name and has two branches: `g2Out` (`g2OUT`) and `tracked` (`GretaTrackedEvent`). Tracked energies are in keV and positions are in mm.

For a large file, split the entries across processes and merge with `hadd`:

```bash
./scripts/trackGretaParallel.sh -j 8 \
    -i out.root -o tracked.root \
    -trackingChat tracking/greta_readGreta.chat
```

Each worker runs `trackGreta -j 1` on its own entry range.

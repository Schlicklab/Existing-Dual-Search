# Modified dualGraphs script for viral RNA analysis

This folder contains the modified `dualGraphs.py` script used for the viral RNA dual-graph analysis.

`dualGraphs_ILmax5.py` is a copy of the original `dualGraphs.py` script from the `Existing-Dual-Search` repository, with one change in the helix-merging condition inside `changeHelices()`. In this version, neighboring helices separated by interruptions of up to 5 nucleotides are merged. As in the original script, isolated single-base-pair helices are removed.

The script should be run from the main `Existing-Dual-Search` directory so it can access the existing support files, including `ClassesFunctions.py`, the eigenvalue files, and the dual-graph adjacency libraries.

## Test example

A sample CT file is provided as `7SAM.ct`.

From the main `Existing-Dual-Search` directory, run:

```bash
python Jad/dualGraphs_ILmax5.py Jad/7SAM.ct

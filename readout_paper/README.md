<div align="center">
  <h3 align="center">Readout Paper</h3>
  <p align="center">
    Collection of Plots for the SUBMET Readout Paper
  </p>
</div>

## Paper Info
- Submitted to NIM-A
- Arxiv: https://doi.org/10.48550/arXiv.2609.08427

## `dt.C`
- <img src="dt.png" height="600">
- This script draws the timing resolution plot for the SUBMET readout paper. The in-chip dt distributions for 80 pairs were measured, and one of them is presented as a demonstration.
- Running `root -q -b dt.C` generates a plot in PDF/PNG formats.

## `mdt.C`
- <img src="mdt.png" height="600">
- Distribution of Delta t measurements between 80 module pairs.
- Running `root -q -b mdt.C` generates a plot in PDF/PNG formats.

## `waveform.C`
- <img src="waveform.png" height="600">
- A representative waveform of the DAQ.
- Running `root -q -b waveform.C` generates a plot in PDF/PNG formats.

## `mrms.C`
- <img src="mrms.png" height="600">
- Distribution of the mean pedestal RMS of the 160 readout channels.
- Running `root -q -b 'waveform.C("tree_file.root")'` generates a plot in PDF/PNG formats.

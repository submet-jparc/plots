<div align="center">
  <h3 align="center">Plots</h3>
  <p align="center">
    Collection of SUBMET Plots
  </p>
</div>


## `SUBMETStyle.h`
- ROOT-based SUBMET plotting style guide.
- How to use
  1. `#include "SUBMETStyle.h"`
  2. Call `SUBMETStyle::SetSUBMETStyle();` BEFORE creating histograms.
  3. `TCanvas *c = SUBMETStyle::MakeCanvas("c");`
  4. Draw your objects.
  5. `SUBMETStyle::DrawLabels(1.2e21, "Preliminary");`


## <a href="readout_paper">`readout_paper`</a>
- Plots included in the readout paper.

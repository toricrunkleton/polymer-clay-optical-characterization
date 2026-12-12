# polymer-clay-optical-characterization

MATLAB scripts and experimental data associated with a PSYCH 221 project investigating polymer clay as a potential calibration material for oral autofluorescence imaging.

The project includes fluorescence spectroscopy, integrating-sphere UV–Vis measurements, inverse adding-doubling analysis, and Monte Carlo fluorescence transport simulations.

External software dependencies:
MCmatlab (https://github.com/ankrh/MCmatlab) 
& Inverse Adding-Doubling (IAD) (https://github.com/scottprahl/iad) 

The Monte Carlo simulations use assumed values of n = 1.54, g = 0.8, and an effective fluorescence yield of 1%. These parameters were not independently measured for the specimens.

data/ — Processed experimental fluorescence, UV–Vis, and IAD-derived optical-property data.

IAD/ — Input files used for inverse adding-doubling analysis.

MC/ — MATLAB fluorescence transport simulation script and corresponding wavelength-dependent optical-property inputs.

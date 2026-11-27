# SmithLab — RF Impedance Analyzer

**An interactive Python laboratory for impedance matching, transmission-line diagnostics and RF network analysis.**

![Python](https://img.shields.io/badge/Python-3.10%2B-blue) ![NumPy](https://img.shields.io/badge/NumPy-numerical%20analysis-013243) ![Matplotlib](https://img.shields.io/badge/Matplotlib-interactive%20GUI-orange)

![SmithLab dashboard](docs/dashboard.png)

## What it does

A mismatched RF load reflects part of the incident power. SmithLab computes the mismatch, synthesizes an ideal two-element matching network and visualizes how that network transforms the load to the center of the Smith chart.

- Interactive Smith chart with normalized resistance and reactance contours and constant-VSWR circle.
- Reflection coefficient, VSWR, return loss and reflected power percentage.
- Alternative ideal L-network solutions, selectable with one click, with component values in nH or pF.
- Color-coded impedance transformation paths showing each matching element separately.
- Frequency sweep from 0.5 to 1.5 times the design frequency, with a 10 dB return-loss reference.
- CSV export for further analysis in MATLAB, Excel or Python.
- Headless dashboard export and automated numerical tests.

## Quick start

Requires Python 3.10+ and a graphical desktop for interactive mode. No RF hardware is required.

```bash
python -m pip install -r requirements.txt
python smith.py
```

Enter a complex load such as `25+30j`, a positive real reference impedance and frequency in MHz. Press Enter to recalculate. Select solution A or B to compare matching paths. Export writes `smith_sweep.csv` in the working directory.

Custom example and static export:

```bash
python smith.py --load 100-20j --z0 50 --mhz 2450
python smith.py --output dashboard.png
python -m unittest -v
```

## Example: 100 MHz matching

| Parameter | Value |
|---|---:|
| Load | 25 + j30 Ω |
| Reference | 50 Ω |
| Reflection magnitude | 0.4834 |
| VSWR | 2.872 |
| Unmatched return loss | 6.31 dB |
| Reflected power | 23.37% |
| Solution A series capacitor | 318.31 pF |
| Solution A shunt capacitor | 31.83 pF |

For this example the ideal network produces a 50 Ω input at the design frequency. The response graph is capped at 60 dB for readability; the ideal matched point has theoretically infinite return loss.

## Engineering model

With normalized impedance z = ZL/Z0:

- Reflection coefficient: Γ = (z − 1)/(z + 1)
- VSWR = (1 + |Γ|)/(1 − |Γ|)
- Return loss = −20 log10(|Γ|)
- Reflected power fraction = |Γ|²

The synthesis solves for series reactance X and shunt susceptance B. For load resistance r ≤ Z0, a series-first topology uses q = ±√(r(Z0−r)), X = q − Im(ZL), and B = q/(r Z0). For r > Z0 it solves the dual admittance problem. Network order is described from load toward source. Depending on the signs, the elements are capacitors, inductors, or ideal open/short connections.

During a sweep the synthesized component values stay fixed and their reactance/susceptance varies with frequency. The complex load itself is assumed constant. This is a teaching and simulation tool, not a measured VNA or hardware-validated design. It does not model component losses, parasitics, or broadband load behavior. Purely reactive loads cannot be matched to a positive real source by this lossless network.

## Repository structure

```text
smith.py                 # numerical model, visualization and desktop controls
test_smith.py            # numerical regression tests
requirements.txt        # dependencies
docs/dashboard.png       # generated example screenshot
.github/workflows/ci.yml # automated testing on GitHub
```

## Provenance

Based on the supplied AI-assisted Smith chart starter, extended with AI assistance for the dashboard, matching trajectories, sweep, export and regression tests. No upstream repository or license was included in the supplied archive; verify any upstream attribution and licensing before publishing if applicable. Review and reproduce the calculations before presenting this work as your own experience.

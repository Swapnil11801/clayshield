# ClayShield: does clay protect Matlab's safer wells from arsenic?

[![Tests](https://github.com/Swapnil11801/clayshield/actions/workflows/tests.yml/badge.svg)](https://github.com/Swapnil11801/clayshield/actions/workflows/tests.yml)

**In Matlab, Bangladesh, shallow groundwater is high in arsenic and the deeper brown sand is usually safer. Is the clay between them a seal?**
ClayShield simulates thousands of undergrounds that fit five real drill holes and runs groundwater through each one.

🌍 **Live page:** https://swapnil11801.github.io/clayshield/ &nbsp;·&nbsp;
📄 **Research note:** [RESEARCH.md](RESEARCH.md) &nbsp;·&nbsp;
📘 **User manual:** [docs/USER_MANUAL.md](docs/USER_MANUAL.md)

![Two simulated undergrounds around drill hole 1](docs/clayshield.png)

## Results

| Pumping from the brown sand | Clay | Shallow water within 50 years | Arsenic over the limit within 50 years | Within 100 years |
|---|---|---:|---:|---:|
| Hand pumps, as now (14 mm a year) | With gaps | 67% | 2% | 7% |
| Hand pumps, as now (14 mm a year) | Unbroken | 11% | 0% | 0% |
| Irrigation too (143 mm a year) | With gaps | 97% | 15% | 32% |
| Irrigation too (143 mm a year) | Unbroken | 94% | 0% | under 1% |

- **The clay beds do not line up** between drill holes 2 to 12 km apart (agreement 50%, chance 50%).
- **Assuming unbroken clay is too optimistic.** With gaps, shallow water typically arrives about 4 times sooner.
- **The sand does much of the protecting,** because it holds arsenic back.
- **Heavy irrigation pumping from the brown sand is the bigger risk.**

This is a model built on five drill holes. It does not say whether a real well is safe. Always test the water.

## Files

```
data/drill_logs.csv     156 logged beds in five drill holes
data/drill_holes.csv    drill hole locations
src/litho.c, logs.py    fits the clay and sand model to the logs
src/flow.c, model.py    groundwater flow and backward tracking
src/simulate.py         runs all simulations (about 45 minutes on two cores)
src/analyse.py          turns the runs into the published numbers
src/examples.py         saves the slices shown on the page
src/survey.py           arsenic in nearby wells, from the BGS/DPHE national survey
src/build_page.py       writes web/index.html
```

## Run it

Needs Python 3.10 or later, and gcc on Linux or macOS.

```bash
pip install -r requirements.txt
python src/simulate.py          # optional: results/runs.npz is included
python src/analyse.py
python src/build_page.py
python tests/test_clayshield.py
```

## Data and credit

The drill logs were collected for SASMIT (Sustainable Arsenic Mitigation), a project of KTH Royal Institute of Technology, the University
of Dhaka and NGO Forum for Public Health, funded by Sida. They are shared with the permission of my thesis supervisor, Prof. Md. Moklesur
Rahman. If you use the logs, please credit SASMIT. The MIT licence covers the code only.

This follows [BoreCheck](https://github.com/Swapnil11801/borecheck), which tested electrical soundings against the same drill holes.

An AI assistant (Claude) wrote much of the code and the first draft of the text.

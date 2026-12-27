# Does clay protect brown-sand wells from arsenic? A test with five drill holes in Matlab, Bangladesh

Swapnil Ray, December 2026. Not peer reviewed.

## Summary

Models of the Matlab aquifers have used clay as continuous layers. I tested that assumption with five drill logs. Below 15 m, the clay beds
do not match between holes 2 to 12 km apart. I simulated 3,000 undergrounds that fit the logs, kept the 1,173 that agree with Matlab's water budget,
and traced water from brown-sand wells back to the arsenic zone. With hand pumps, shallow water reaches the well within 50 years in 67%
of cases, against 11% with unbroken clay. Arsenic passes 50 µg/L in only 2%, because the sand holds it back. If irrigation also
pumps from the brown sand, the 100-year chance rises from 7% to 32%.

## What is new and what is not

Von Brömssen et al. (2014) modelled the Matlab aquifers with three layers and advised against more high-capacity wells in the low-arsenic sand.
Hoque and Burgess (2020) compared ways to represent uneven clay elsewhere in the Bengal Basin. This note adds a small local test: what the five SASMIT logs say about gaps
in the clay, and how much those gaps matter for brown-sand wells.

## Methods

1. **Clay and sand.** The logs were read in 1.5 m steps. A Gaussian field, cut at zero, gives clay or sand. Its average depends on depth, and it is correlated
   upwards and sideways. All settings were estimated together by Bayesian sampling. The sideways reach could lie between 0.1 and 5 km.
2. **Undergrounds.** Fields of 4 km by 4 km (62.5 m columns) were drawn around each hole, given all five logs.
3. **Flow.** Steady flow was solved from 38.1 m, the depth of the shallowest brown sand, to 91.4 m. The top is held at a constant level, because the shallow aquifer refills each monsoon.
   The natural downward gradient is 0.01. Wells stand every 500 m, and the base is closed to extra flow.
4. **Arrival.** 200 paths were traced back from the drilled well. The well passes 50 µg/L once shallow water makes up 10 to 18% of its flow. Arsenic moves
   more slowly than water by a factor of 10 to 75 (5th to 95th percentile).
5. **Reality test.** Simulations where the measured gradient would drive more than 176 mm of water a year downwards were removed.
   That is all the groundwater pumped in Matlab.

The ranges of all unknowns and their sources are in a table on the [results page](https://swapnil11801.github.io/clayshield/).

## Results

| Pumping from the brown sand | Clay | Shallow water within 50 years | Arsenic over the limit within 50 years | Within 100 years |
|---|---|---:|---:|---:|
| Hand pumps, as now (14 mm a year) | With gaps | 67% | 2% | 7% |
| Hand pumps, as now (14 mm a year) | Unbroken | 11% | 0% | 0% |
| Irrigation too (143 mm a year) | With gaps | 97% | 15% | 32% |
| Irrigation too (143 mm a year) | Unbroken | 94% | 0% | under 1% |

Chance that arsenic passes the limit within 100 years, by drill hole:

| Drill hole | Clay between 38 m and the screen | Hand pumps | Irrigation too |
|---|---:|---:|---:|
| 3 | 20 m | under 1% | 6% |
| 1 | 12 m | 3% | 16% |
| 4 | 6 m | 9% | 53% |
| 2 | 6 m | 11% | 38% |
| 5 | 3 m | 14% | 45% |

The arrival time of arsenic depends most on the clay in the drill hole itself and on how strongly the sand holds arsenic, then on how far clay beds reach sideways.

## Checks

- Travel time through layers and the drop in water level match exact solutions. Mean age times pumping equals the stored water.
- The clay model reproduces the clay share, the number of beds and the thickest beds of the real logs.
- A grid twice as fine changed the median arrival time by 3 to 5% in ten cases. Single cases differed by up to about three times.
- In published tests, 0 of 64 wells in red or off-white sand in Matlab exceeded 50 µg/L. Without sorption the model expects 38% after 20 years of hand pumping.
  With sorption it expects under 1%.
- Allowing water to rise from below lowers the 100-year chance with irrigation to 19%.

How the 100-year chance depends on the reality test:

| Water budget | Simulations kept | Hand pumps | Irrigation too |
|---|---:|---:|---:|
| 176 mm a year (main result) | 1,173 | 7% | 32% |
| 100 mm a year | 742 | 6% | 29% |
| 50 mm a year | 371 | 3% | 27% |
| 25 mm a year | 134 | 2% | 21% |
| No limit | 3,000 | 24% | 47% |

## Limits

- Five holes cannot show how far clay reaches over distances under 2 km. That reach is mostly set by the assumed range.
- Clay can also raise arsenic by releasing organic carbon (Mihajlov et al., 2020). This is not modelled, so the risk may be higher.
- Sorption is linear, the same everywhere, and assumed to last.
- Pumping is steady and evenly spaced. Seasons and dispersion are left out.
- Everything above 38 m is treated as high in arsenic, at one level per simulation.

## Use of AI

An AI assistant (Claude) wrote much of the code and the first draft of the text.

## References

- BGS and DPHE (2001). *Arsenic contamination of groundwater in Bangladesh*. BGS Technical Report WC/00/19.
- *Best Practice Guide on the Control of Arsenic in Drinking Water*, chapter 8 ([KTH copy](https://www.kth.se/polopoly_fs/1.845359.1600688560!/Chapter%208.pdf)).
- Hoque, M. A., and Burgess, W. G. (2020). Representing heterogeneity of fluvio-deltaic aquifers in models of groundwater flow and solute transport: a multi-model investigation in the Bengal Basin. *Journal of Hydrology*, 590, 125507.
- KTH degree project on groundwater flow in Matlab, [DiVA 1604843](https://www.diva-portal.org/smash/get/diva2:1604843/FULLTEXT02.pdf).
- Michael, H. A., and Voss, C. I. (2008). Evaluation of the sustainability of deep groundwater as an arsenic-safe resource in the Bengal Basin. *PNAS*, 105, 8531–8536.
- Mihajlov, I., et al. (2020). Arsenic contamination of Bangladesh aquifers exacerbated by clay layers. *Nature Communications*, 11, 2244.
- Radloff, K. A., et al. (2011). Arsenic migration to deep groundwater in Bangladesh influenced by adsorption and water demand. *Nature Geoscience*.
- von Brömssen, M., et al. (2014). Hydrogeological investigation for assessment of the sustainability of low-arsenic aquifers as a safe drinking water source in regions with high-arsenic groundwater in Matlab, southeastern Bangladesh. *Journal of Hydrology*, 518, 373–392.
- Woodman, N. D., et al. (2019). A partially coupled hydro-mechanical analysis of the Bengal Aquifer System under hydrological loading. *Hydrology and Earth System Sciences*, 23, 2461.

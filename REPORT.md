# When qPCR Triplicates Disagree: Does Dropping One Well Improve Accuracy?

**Marcos Cabral Netto**

## Question and design

Does discarding a discordant well improve recovery of a nominal DNA copy number? We reanalyzed a published MYCN qPCR dilution plate with 94 technical wells at each of four nominal inputs. The one-cycle rule increased absolute error for **88.5% of the 2,726 triplicates it altered at 15 copies**. At 1,500 copies it improved all 1,035 altered triplicates, all containing the same late-crossing well. These are empirical comparisons within one plate.

![Effect of dropping a well and upper-tail error at each replicate count](results/triplicates.png)

## Methods

We used the [protocol committed before computation](PROTOCOL.md). Each concentration contributed 47 calibration wells and 47 evaluation wells. The baseline was the mean fluorescence over cycles 3–10. One fluorescence threshold, defined from calibration traces, yielded a Cq by interpolation between the two cycles surrounding the first upward crossing sustained for a further cycle. A linear calibration of Cq against log₂ nominal copies gave a slope of −1.0303 cycles per doubling. We used that fit to convert aggregate Cq into estimated copy number.

For each concentration we enumerated all 16,215 triplicates and compared mean, median and the mean after omitting the value farthest from the median when the total range exceeded one cycle. We repeated the exclusion rule at 0.5 cycles as a sensitivity check. Error was the log₂ ratio of estimated to nominal copies. Each triplicate was compared to itself under the alternative rules. We evaluated 47 singletons and 50,000 uniformly sampled six-well groups per level for replicate-count sensitivity.

## Data reconciliation

| Source label | Corrected nominal copies | Wells |
| ---: | ---: | ---: |
| 15 | 15,000 | 94 |
| 150 | 1,500 | 94 |
| 1,500 | 150 | 94 |
| 15,000 | 15 | 94 |
| No-template control | 0 | 8 |

All 384 wells had 45 fluorescence measurements. The workbook extraction matched the corrected package data on all 17,280 well/cycle keys. All 376 standards yielded a Cq. Control A1 crossed at cycle 36.76, and the other seven controls did not produce a Cq. A late crossing in a no-template control limits interpretation of the signal's specificity. Physical positions lacked independent confirmation, so the spatial comparison was omitted. [Provenance and source hashes](data/README.md)

![Observed baseline-corrected fluorescence curves and common threshold](results/curves.png)

*Orange curves identify no-template control A1 and the late-crossing nominal 1,500-copy well F9. The dashed line shows the common threshold.*

## Results

| Nominal copies | Altered by one-cycle rule | Improved among altered | Worse among altered | SD of log₂ error, mean → exclusion |
| ---: | ---: | ---: | ---: | ---: |
| 15 | 2,726 | 11.5% | 88.5% | 0.217 → 0.270 |
| 150 | 0 | — | — | 0.094 → 0.094 |
| 1,500 | 1,035 | 100% | 0% | 0.889 → 0.119 |
| 15,000 | 0 | — | — | 0.074 → 0.074 |

At 15 copies, the one-cycle rule increased dispersion *across* triplicate estimates, even though removing an extreme value can narrow the spread of the values retained inside a group. At 1,500 copies the improvement was concentrated on F9, which crossed at cycle 35.96. That one well can occur in exactly 1,035 of the 16,215 groups. At the tighter 0.5-cycle threshold, 75.3% of the altered groups at 1,500 copies instead had higher error. This sensitivity makes the threshold part of the substantive result.

At 15 copies, the 90th percentile absolute error fell from 0.574 to 0.387 to 0.284 log₂ units using one, three and six wells. At 1,500 copies it was 0.339, 0.257 and 1.804. Averaging six samples more often includes F9. That shifts the upper tail even though the median absolute error declines from 0.102 with three wells to 0.083 with six. [Group summaries](results/groups.csv) · [Paired comparisons](results/paired.csv)

At 15 copies the sample SD in log₂ estimated copies was 0.388, compared with 0.373 from a first-order ideal Poisson reference. At 1,500 copies the values were 1.591 and 0.037. The reference describes hypothetical independent molecule allocation. The observed dispersion also reflects variation elsewhere in measurement and analysis. Under the ideal model the probability of a zero-molecule well at 15 nominal copies is about 3.06 × 10⁻⁷. [Reference comparison](results/poisson.csv)

## Verification and interpretation

A standard-library implementation independently reproduced the regression and counts of improved, worsened and unchanged outcomes for all 16,215 triplicates at 15 copies. The [well audit](results/well_audit.csv) retains both copy labels, partition assignment and all measured Cq values.

| MIQE 2.0 reporting item | Evidence available here |
| --- | --- |
| Target, nominal input and technical replicates | Source workbook and reconciliation |
| Threshold, Cq computation and efficiency assumption | Prespecified analysis and fitted calibration |
| No-template controls | Eight observations and one late crossing |
| Independent repeatability runs or detection limit | Unavailable for this dataset |

The combinations overlap and share a single dilution series. The fit and evaluation use distinct wells within that series. Errors in the assigned concentrations can be shared across those partitions. The observed improvements describe a rule applied to this plate. A recommendation for future runs requires evidence across independently prepared runs or standards.

## Sources

- Ruijter JM et al. *Evaluation of qPCR curve analysis methods for reliable biomarker discovery*. Methods (2013). [DOI](https://doi.org/10.1016/j.ymeth.2012.08.011)
- Magno R. *Technical Data Sets by Ruijter et al.* [Dataset documentation](https://rmagno.eu/ruijter/reference/ds_94_4.html)
- Bustin SA et al. *MIQE 2.0*. Clinical Chemistry (2025). [DOI](https://doi.org/10.1093/clinchem/hvaf043)

# If three DNA measurements disagree, should you drop one?

A qPCR instrument watches a fluorescent signal build as it makes copies of DNA. The cycle when the signal crosses a chosen line gives the analyst a way to estimate how much DNA was present at the start. Measuring three wells gives three readings for the same sample.

**One real example.** We selected the changed triplicate closest to the median change in absolute error across all triplicates altered by the one-cycle rule. Its wells were **D22, F4 and N2**, labeled **15 copies**. With all three wells, the estimate was about **14.6 copies**. After dropping the most discordant reading, it was about **18.6 copies**. A lab can use the dilution label to see which estimate came closer in this example.

![Across four amounts of DNA, dropping the most discordant well helped some groups, hurt others, and left many unchanged.](results/triplicates.png)

At 15 copies, most estimates changed by this rule moved farther from the dilution label. At 1,500 copies the same rule helped when one particular late-signaling well was included. **Check the rule with samples of known nominal amount before relying on it.** This example comes from one plate, so the comparison describes what happened in that experiment.

[Example and all changed triplicates](results/altered_triplicates.csv) · [Technical report](REPORT.md)

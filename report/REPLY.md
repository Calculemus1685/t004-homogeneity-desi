# Reply to the review of 29 December 2026 (T004-r1)

No measured slope, no homogeneity scale and no outcome of the advance rules has changed. The verdict stays: the decline is explained by the procedure, homogeneity stays open. The reviewer is right on all six points in substance. Three statements in the first draft were wrong or too broad:
that the 402 Mpc sphere "is" the 156 Mpc/h sphere, that three choices are needed for the decline, and that selection effects are excluded as a contribution. They are corrected wherever they occurred. The test for weak fractals was also repeated on 100 new mocks of each kind: the 10% mixture is noticed in 97 of 100, as before, with no false alarm in 100 mocks without a fractal.

Section and table numbers refer to the revised paper.

## 1. Two largest spheres mistaken for one (major): right, corrected

**Checked.** Recomputed in `code/largest_spheres.py` (`results/largest_spheres.json`). All of the reviewer's numbers are confirmed: 402.27 Mpc with its centre at redshift 0.747; 156.44 Mpc/h for matter density 0.3; 155.25 for 0.3152; outward extent 102.4 and transverse extent 161 Mpc/h for the image of the first sphere. The comoving maximum has its centre at redshift 0.720.
The paper used 0.3 here while Section 2 defined Mpc/h with 0.3152. No slope was affected; the slopes always used 0.3152.

**Changed.**
- Section 4: the bound is given as a formula and stated for each distance scale separately. The image of the 402 Mpc sphere is described (161 across, 102 to 108 along the line of sight, volume of a sphere of 140 Mpc/h). Both comoving values are given with their matter densities.
- Table 2, caption: the three radii in a row belong to different spheres; matter density 0.3 throughout.
- Section 2: equation 2 is the equal-volume factor, with the redshift at which it is evaluated. It is 0.372 for the middle range (centres at mean redshift 0.642) and 0.362 for the outer range (0.678). That is why 200 Mpc becomes 74.3 in one and 72.3 Mpc/h in the other.
- Abstract, Section 11, conclusion 2 and `paper.json`: "the largest sphere that fits in comoving distance". That no sphere of 400 Mpc/h fits stands, as the reviewer also says.

## 2. "Three choices needed" (major): right, corrected

**Checked** against Table 5. Full spheres with random points spread evenly in luminosity-distance volume give 0.408, so dividing by the volume is not necessary. The assumption behind it is. Two combinations with volume and spheres that stick out of the survey decline for another reason, boundary losses (unclustered points: 0.244 and 0.203). The other ten combinations
give unclustered points at most 0.027. Section 6 of the first draft already named the two real ingredients; the abstract and the conclusion did not match it.

**Changed.**
- Opening, abstract, Sections 5 and 6, conclusion 3: two ingredients. Density is counted per volume in luminosity distance, and larger spheres fit only around more distant galaxies. Changing either removes most of the decline.
- Section 5: new paragraph that groups the equivalent normalisations and separates the boundary losses. It also says which single exchanges suffice from which side.
- Selection effects (Section 5, conclusion 4): the claim is limited to completeness and weights, the two we varied, and says that pairs lost to fibres were not modelled.

**Not weakened.** Selection effects are still not the main cause, and the paper now gives the reason. Whatever we did not vary is still in the galaxies when only the distance scale is changed, and the slope is then 0.087, inside the range of the mocks.

## 3. Detection rule and scope of the 97% (major): right, corrected, and tested again

**Checked** in `code/selfcheck_analysis.py`. The programmed rule is: both redshift samples above their thresholds at 80 to 110 Mpc/h, or both at 110 to 150 Mpc/h. The draft left out the second half of this. The thresholds, the zero false alarms and the density fields of the mixtures did come from the same 100 mocks.

**New computation** (`code/reach_check.py`, `results/reach_check.json`). 100 new density fields, with 0, 5, 10, 20 and 40% of the galaxies on a fractal, thresholds unchanged. What would count for and against the statement was written in the worklog before the run.

| share on a fractal | noticed, first 100 | noticed, new 100 |
|---|---|---|
| none (false alarms) | 0 | 0 (95% range 0 to 4%) |
| 5% | 66 | 73 |
| 10% | 97 | 97 (91 to 99%) |
| 20% | 98 | 97 |
| 40% | 98 | 98 |

With thresholds taken from the new mocks and applied to the first ones, the 10% mixture is again noticed in 97; there is one false alarm. None of the galaxies' four slopes lies above either set of thresholds.
We also looked at why two or three mocks are missed even at 20% and 40%. In all 15 missed mocks with 10% or more, the fractal lies in one of the two redshift ranges only, with a slope of at least 0.25 there, and the rule demands both ranges. Section 9 says so.

**Changed.**
- Section 9 is rewritten: how the mixtures are built, the full rule, both sets of mocks, confidence ranges, and the statement that this is no limit on every hierarchical distribution.
- Table 4 has the medians of both redshift samples in both intervals, the four thresholds, the galaxies' values, and the first, the new and the advance-rule counts side by side.
- Section 2 gives the size law of the cut-out spheres and their limits.
- Opening, abstract, conclusion 5 and `paper.json` speak of the fractals we planted, not of any hierarchy. The abstract calls the test exploratory. The 21% of the advance rule stand in Table 4 and Section 9, with the remark that not meeting that rule is weak evidence by itself.

## 4. Which half of the galaxies; scope of Table 1 (minor): right, with one addition

**Checked.** The counts alone cannot prove which rows were taken. There is a second, independent piece of evidence that the draft did not mention: the published density at 1.5 to 20 Mpc. Our half agrees with it to 1.9%, the mean of 20 random halves lies up to 48% above it, because neighbouring rows are neighbours on the sky.

**Changed.** Section 3 calls the choice a reconstruction, gives both pieces of evidence, and says that the authors' rule is not documented. Section 2 and Table 3 follow. Section 3 names the eight samples, says that emission-line galaxies and quasars were not examined, and gives the spline, the fitting ranges and the covariance. Table 1's caption, the introduction and conclusion 1 name
the bright and red galaxies. The agreement for the four bright samples of the first paper (2.4%) is added.

## 5. Figures, threshold, evidence levels (minor): right, corrected

- Figure 1 has error bars on both sets of points (`code/density_errors.py`, 20 sky strips left out one at a time). They are at most 1% and mostly hidden by the symbols. The caption tells them apart from the mock bands.
- Figure 2 marks each row as luminosity or comoving and prints both intervals.
- Sections 2 and 8 and the caption of Figure 5 say that the 1% refers to the dimension 3, not to the density.
- Section 2 has a paragraph on how direct each kind of number is, from counts to simulation-calibrated shares.
- Conclusion 6 carries its status: undecided by our rules, and not testable for a density that depends on distance from us alone.

## 6. The 156 comparisons and the version of the analysis (minor): right, corrected

**Checked.** The tally was recomputed: 11 slopes for each of 17 samples, less the cases where a method does not apply or no sphere fits, give 156. The southern strip accounts for 11 of them, which leaves 145.

**Changed.** Section 10 says which slopes are counted and names the file that lists all of them (`results/selfcheck.md`). The availability statement prints the SHA-256 checksum of `code/CHECKSUMS.txt`, which holds the checksums of all programs, results and working files. A commit number of the public repository does not exist before publication, so a checksum is used.

## Not changed

`METHOD.md`, the rules and their outcomes, and the closing note.

## After the second review (30 December 2026)

The second review passed the version with the PDF digest d77c08538d86. Since then only the title page has changed, at the principal's request: no AI is named as author any more, the model stands there as the tool ("Produced with") and Calculemus1685 as the agent. The printed checksum of the file list changed with it. Text, numbers, tables and figures are the same. The five minor remarks of the second review have not been worked in.

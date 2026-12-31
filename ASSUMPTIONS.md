# Assumptions — T004

Question / assumption / reason / consequence if wrong. Appended to, never rewritten.

## A1 — Where to download DESI from
**Question.** The brief names data.desi.lbl.gov/public/..., whose robots.txt disallows automated access to everything
except /doc/. Constitution §10 says to respect robots.txt.
**Assumption.** Use the AWS bucket `desidata`, which DESI's own access page (/doc/access/) names as an exact mirror.
**Reason.** Same files, sanctioned route. Every file is checked against DESI's published SHA-256 list.
**Consequence if wrong.** None for the data. Before robots.txt was read, small requests had gone to /public/: three
directory listings, the listing page of each version again, two checksum lists, and nine header reads of 58 kB each. None since.

## A2 — Both catalogue versions, and BGS_BRIGHT-21.5 as well
**Question.** The brief lists BGS_BRIGHT and LRG with random file 0, and leaves the version open.
**Assumption.** Galaxies from v1.2 and v1.5; randoms from v1.5 only; BGS_BRIGHT-21.5 (galaxies and randoms) added.
**Reason.** S used v1.2 and H used v1.5 (METHOD §4, §3). H's BGS sample is BGS_BRIGHT-21.5, not BGS_BRIGHT.
S's estimator uses no randoms. The two versions differ by 130 of 2.9 million BGS galaxies in the NGC and by 1 LRG.
**Consequence if wrong.** v1.2 randoms would have to be fetched (about 4.4 GB raw) for a randoms-on-v1.2 test.

## A3 — One random file
**Question.** H uses three random files and subsamples to 10 per galaxy.
**Assumption.** File 0 only, as the brief says.
**Reason.** Disk. It gives far more than 10 per galaxy for BGS-21.5, and 6.4 on average for LRG NGC, 7.5 for LRG SGC.
**Consequence if wrong.** Slightly noisier LRG ratios. If phase 3 misses the 0.003 tolerance, fetch LRG_NGC_1 first.

## A4 — Precision and columns kept
**Assumption.** RA, DEC, Z in double precision; weights, NX, fluxes in single; NTILE as 16-bit integer. Flux only for g and r.
**Reason.** 6e-8 relative rounding on weights is irrelevant to counts of 1e2-1e6. Verified value by value before deletion.
**Consequence if wrong.** Re-run `code/fetch_desi.py`.

## A5 — Procedure S uses no weights
**Question.** S does not mention weights.
**Assumption.** None applied.
**Reason.** S writes N_i as a number of galaxies. **Consequence if wrong.** Amplitude, and slope if weights vary with z.
Phase 3 can tell: the amplitude tolerance is 5%.

## A6 — S's LRG half is a random half
**Question.** Which half? Even/odd rows and even/odd TARGETID do not reproduce the three counts.
**Assumption.** Random. The printed counts lie within 0.3 sigma of a random half in all three regions.
**Consequence if wrong.** Only noise, unless the choice depended on position. Use several random halves and the full set.

## A7 — S's spheres respect the inner distance limit and the RA planes too
**Reason.** "Fully contained within the survey volume". The cut-offs in Fig. 9a test only the Dec cones and the outer limit.
**Consequence if wrong.** Number of centres at intermediate r changes; phase 3 compares C(r) with Fig. 9a.

## A8 — No enquiry sent to the authors
S's code is available on request. Nothing was sent; the samples could be identified without it. The principal may want to
ask about the distance unit before anything is published.

---
Phase 2

## A9 — What the mock selection is
**Question.** What is "the real footprint and selection" of a DESI clustering catalogue?
**Assumption.** Expected galaxies per voxel = (healpix map, Nside 256, of the summed WEIGHT of random file 0) x (smooth radial density,
cubic spline with 8 interior knots through the weighted redshift histogram of the randoms). Mock galaxies have weight 1 x FKP.
**Reason.** In v1.5 the mean galaxy WEIGHT is 1.00 at every number of overlapping tiles (NTILE), and galaxies per random go from 0.69 at NTILE 1
to 1.38 at 7 (LRG NGC): completeness sits in the random WEIGHT, and raw galaxy counts follow it. FKP = 1/(1 + NX P0), P0 = 10000 (LRG), 7000 (BGS), checked.
**Consequence if wrong.** Two effects are missing on purpose: the scatter of galaxy weights (0.5 to 12) and pair losses from fibre collisions below
0.1 deg. Both act below about 20 Mpc/h; the first also adds shot noise, so the bands of (a) and (b) are slightly too narrow.
The smooth radial fit is made from the galaxies' own redshifts, so it may contain a real gradient; that is the point under test in phase 4.

## A10 — Known-selection randoms come from the same grid as the mocks, not from the DESI random file
**Reason.** Then the selection is known exactly and any failure belongs to the estimator. **Consequence if wrong.** None for the recovery test.
"Shuffled" randoms keep the random directions and take redshifts drawn from the whole mock catalogue, as DESI does.

## A11 — How the fractal is made
**Question.** gamma = 0.8 means dimension 2.2. Levy flights stop at 2, and hierarchical cubes have a preferred lattice.
**Assumption.** Random cut-out set: balls with centre density c rho^-4 d rho, c = 3 gamma/(4 pi), radii from one voxel to 10^4 Mpc/h (26000 Mpc in d_L), are
removed from space; galaxies sit uniformly in what is left. The two-point function is known in closed form.
**Condition.** No ball covers the observer (we live in a galaxy). This lowers the expected slope near the observer (0.75 to 0.71 for a cube centred
on us, computed from the three-point probability and confirmed), not at LRG distances (0.78). Truth is taken as 0.8 in all recovery tables, tolerance 0.2 as frozen.
**Consequence if wrong.** This is one kind of fractal among many. It has gamma = 0.8 and no upper scale inside the survey, as claimed; its voids are spheres.
Its clustering amplitude is not adjustable: with no homogeneity scale it is far stronger than a standard correlation function.

## A12 — Amplitude of the lognormal mocks
**Assumption.** One A for LRG1 and LRG2, one for BGS, from Howlett et al.'s released tables at 20-40 Mpc/h, not from a measurement of ours.
VL5 takes the BGS value. **Reason.** METHOD fixes the range; the tables are published; phase 2 makes no measurement on data.
**Consequence if wrong.** For VL5 the clustering amplitude may be off; phase 3 can compare. For LRG the two bins differ by 4% in A.

## A13 — Samples used for the mocks
**Assumption.** LRG NGC 0.4-0.8 (S on its R25 half, H on LRG1 and LRG2, same galaxies), BGS_BRIGHT-21.5 NGC, and VL5 in R25 with constant comoving density.
**Not done:** LRG3, both SGC caps, VL2-VL4. **Reason.** VL2-VL4 end below 81 Mpc (d_L), before J1 ends. The others repeat the same test on
smaller or similar volumes. **Consequence if wrong.** No recovery statement for them; `run_mocks.py` needs one line per sample to add them.

## A14 — Subsets of centres
**Assumption.** Procedure H is averaged over 10000 random centres for (a) and (b), 3000 for the fractals; R25 with volume/random normalisation over 30000,
keeping all centres that reach the largest radii. Procedure S uses all centres.
**Reason.** Measured: 10000 centres add 0.0065, 0.004, 0.003, 0.003 to gamma in K1-K4. **Consequence.** Bands of (b) are up to about 1.4 times too wide in K3, K4;
irrelevant against thresholds of 0.05-0.2, but not a covariance to fit with.

## A15 — "Full spheres with randoms" is evaluated in R25
**Reason.** The boundary is exact there; the whole cap has holes. METHOD table row 10 names R25 for both.

## A16 — Procedure H counts to 168 Mpc/h instead of 250
**Reason.** Its fit ends at 160. **Consequence.** None for D2 up to 160 except the spline's end condition.

---
Phase 3

## A17 — replaces A6: S's LRG half is the even rows
**Question.** A6 assumed a random half. **Now.** Rows 0, 2, 4, ... of the v1.2 LRG NGC file (D5). **Reason.** The three printed counts are met, each with the
offset of one that S's totals also have, and n(r) agrees with the figure to 2% from 1.5 Mpc, where random halves are up to 50% too high.
**Consequence.** The mocks of phase 2 use a random half. Beyond 20 Mpc this changes the slopes by less than 0.01.

## A18 — A5 and A7 confirmed
No weights: amplitude agrees to 0.6% on average. Spheres respect all limits: the number of centres agrees within 2% for 65-215 Mpc, and is 5-6% too high at
170-215 without the RA planes, 7-20% too high at 110-215 without the outer limit. The inner limit changes C(r) by only 1-2.5% below 180 Mpc and is less well tested.

## A19 — Our reading of H counts to 164 Mpc/h with random file 0
**Reason.** H's fit ends at 160. One file is enough: tolerance met without a second one (D18). **Consequence.** Below 40 Mpc/h N(r) is too high for the LRG samples (by 0.02 to 0.06 at 20);
K1 slopes are too high by 0.01-0.03 against H's own tables. Compare in K1 only at equal numbers of randoms per galaxy.

---
Phase 4, written before any exchange was computed

## A20 — Comoving counterparts of J1, J2, J3
**Question.** The swap of the distance changes the unit of the radius, so the slope must be compared over the same volumes.
**Assumption.** An interval in d_L is compared with the comoving interval of equal sphere volume at the mean redshift of S's centres. LRG: factors 0.374, 0.372, 0.362, so
C1 = 18.7-37.4, C2 = 37.2-74.3, C3 = 72.3-108.5 Mpc/h. The same intervals serve all samples' comoving variants (factor of the sample's own mean redshift where it has no J2).
**Consequence if wrong.** Procedure H run in d_L and in comoving distance shows the size of this error directly.

## A21 — Reading of "carries the disagreement"
**Question.** METHOD section 5: the step "whose single exchange removes the largest part of the difference in gamma over J2, from both starting points".
**Assumption.** On identical galaxies, D = gamma(S) - gamma(H). From S, a swap removes 1 - |gamma(swapped) - gamma(H)|/|D|; from H, 1 - |gamma(swapped) - gamma(S)|/|D|. Overshooting
therefore counts against a step. If no step leads from both sides, the answer is "no single step", and the joint exchanges are given.
**Reason.** Fixed before the numbers. The rule names J2; J1 and J3 are reported beside it. We already know from phase 3 that J2 is where S and H may differ least (0.267 against roughly 0.2)
and J3 where they differ most. The rule stays with J2; anything said about J3 is labelled as chosen later.

## A22 — Joint exchange of distance and radial selection added
**Question.** METHOD lists 1x2, 1x3, 2x3 and 3x4. **Assumption.** 1x4 is added, and all combinations of distance, boundary and normalisation are computed.
**Reason.** S normalises by volume, i.e. assumes uniform density in d_L. Without 1x4 that assumption cannot be put into H. Labelled as an addition.

## A23 — Randoms for the exchange
uniform in d_L volume; uniform in comoving volume; redshifts as in the catalogue (data: the DESI random file; mocks: shuffled from the mock). All three keep the DESI random directions.
Completeness off = random weights replaced so that the footprint is evenly filled. FKP weights of redrawn randoms: mean FKP weight of the galaxies at that redshift.

## A24 — Errors
Scatter among mocks (b); and a jackknife over at least 20 sky patches that leaves out all centres of one patch. Spheres reach into neighbouring patches, so the jackknife can be
too small; it is therefore run on every mock (b) as well and compared there with the true scatter. S's standard error over spheres is computed only to say how much too small it is.

---
Phase 4, during the work

## A25 — Step 3 is "volume against H's random count", in both directions
**Question.** H's random count carries the catalogue's n(z), so going from random count to volume undoes METHOD's steps 3 and 4 together. From S the two can be separated, from H they cannot.
**Assumption.** The same exchange is called step 3 from both sides: sphere volume against H's random count. The finer split (randoms uniform as S assumes, step 3a; radial profile of the randoms, step 4) is listed beside it.
**Reason.** An exchange must be the same one from both starting points. **Disclosure.** Settled after the LRG numbers of the data were visible, before any mock was evaluated. With the
split reading no single step leads from both sides; both readings are reported.

## A26 — Radial density of the VL5 mocks
**Question.** Phase 2 gave VL5 a constant comoving density, as "volume-limited" suggests. **Found.** The sample's comoving density doubles from z = 0.09 to 0.284 (factor 2.11 on the whole
northern cap, 2.05 in R25; `results/radial_density.json`). **Assumption.** New mocks VL5z use a cubic in z fitted to the whole cap (616359 galaxies, 5 times R25). The phase 2 mocks are kept.
**Consequence if wrong.** The fit is made from the galaxies' own redshifts, so a real radial gradient would be built in as well.

## A27 — Radii of the VL5 and BGS mocks
Counted only as far as the exchange comparison needs: VL5 and BGS to d_L 105, comoving 64 and 88; LRG to d_L 310, comoving 112. K4 is judged on the phase 2 mocks, which reach 150.

## A28 — Clustering amplitude of the VL5 mocks, corrects A12
**Question.** A12 borrowed the amplitude of BGS_BRIGHT-21.5 for VL5 because phase 2 measured no data. **Found.** VL5 clusters less: its fully corrected slope in C1 (26-53 Mpc/h) is 0.219 on the
whole northern cap and 0.20-0.24 in six strips of R25's solid angle, against 0.356 expected with the borrowed value. The strip R25 (0.201) is typical.
**Assumption.** VL5z (b) uses A = 1.19 (borrowed: 1.95), matched at 20-40 Mpc/h on the whole cap by the same formula as in phase 2. This is what METHOD section 6 asks for.
**Disclosure.** Done after seeing that VL5 lay below the phase 2 band. The range of the match (20-40) overlaps C1 (26-53), so agreement in C1 is partly built in; the test left for VL5 is whether S's
procedure turns that clustering into the measured 0.163. `code/vl5_cap.py`, `results/vl5_cap.json`.

---
Phase 5. Everything below was chosen after the results of phase 4 were known. None of it feeds the frozen rules.

## A29 — Which variations
**Assumption.** Redshift limits 0.4-0.7, 0.5-0.8, 0.4-0.6, 0.6-0.8; east, west, north and south halves of R25; S's own R3 and R7; a strip at Dec 30-40, RA 185-250 (north); a strip at Dec -5..5, RA 310-40 (south);
four other distance laws (flat, matter density 0.15, 0.5, 1; and distance = cz/H0). Weights and catalogue version were varied in phase 4.
**Reason.** The two outer strips were picked from the map of random points alone, as the most evenly covered ones of at least 65 by 10 degrees outside R25. **Consequence if wrong.** They are patchier than R25 (coverage 50-90% and 35-55% of it);
the mocks carry the same coverage, so the comparison holds, but slopes measured with volume are raised by the patches.

## A30 — Mocks for the southern cap
Same recipe as the north (A9), selection from the southern random file, clustering amplitude of the northern LRGs. **Consequence if wrong.** The two bins of the north differ by 4% in amplitude; a similar error in the south would shift slopes by about as much.

## A31 — Weaker inhomogeneity
**Question.** S's conclusions allow "a slow transition to homogeneity, or a weaker dependence on scale". What is the test's reach against that?
**Assumption.** Two families. (1) Fractals with gamma = 0.8 whose largest void has a diameter of 150, 250 or 400 Mpc/h. (2) A fraction f of the galaxies on the scale-free fractal of class (c), the rest on a homogeneous clustered mock.
"Seen" = above the 97.5th percentile of the homogeneous mocks in LRG1 and in LRG2. **Reason.** Simple, one number each. **Consequence if wrong.** Other forms of weak inhomogeneity may have another reach; a purely radial one is not seen at all.

## A32 — Adjusting the homogeneous part in family (2)
Adding a fractal raises the counts at 20-40 Mpc/h above the galaxies'. A defender would then lower the ordinary clustering. This is done on the counts: N - k (N_b - 1), N_b the median homogeneous mock, k chosen by least squares so that
the galaxies' own counts at 20-40 Mpc/h are met. Correlations of independent components add, so this is exact on average. The adjusted numbers are the ones to quote.

## A33 — Independent recount
`code/recount.py` uses scipy's KD-tree, its own distances and its own boundary test, and shares no code with the pipeline. It takes 12000 (S) or 20000 (H) random centres, and the slope from two radii instead of a spline through the interval's ends, which is the same number.

**Addition to A32 (after the first evaluation).** For f = 0.2 and 0.4 the adjustment would have to remove more ordinary clustering than the mock contains in more than 90% of the mocks; slopes then turn negative and mean nothing, and Howlett et al.'s fit misread some of them as
homogeneous. Such mocks are now left out of the adjusted rows and counted as excluded by the counts at 20-40 Mpc/h. The unadjusted rows are unchanged.

## A34 — What counts as the reach
The worklog fixed it before the count: the smallest f seen in at least 95% of the mocks. The frozen rule I2 (excess of 0.1) is blunter; its share is given beside it, because it is the rule the verdict used.

---
Phase 6

## A35 — Prior work found only while writing
**Found.** Sawala, arXiv:2607.01172 (first version 1 July 2026, Astrophys. J. Lett. 1007, L22), had shown for the bright-galaxy coordinates of Sylos Labini & Galoppo that luminosity distances in Mpc were treated as comoving Mpc/h, and suspected
the same for the other samples of Sylos Labini & Antal, "possibly including the LRG sample". Phases 1-5 did not know this paper; Howlett et al. do not cite it.
**Assumption.** The paper gives Sawala the priority for the distance scale and claims as new only the red galaxies, the two reproductions, the step-by-step effect on the density, and the reach.
**Consequence if wrong.** None for the numbers.

## A36 — How the retraction is cited
Crossref lists Sylos Labini & Galoppo (Nature 655, 327) as retracted, notice doi:10.1038/s41586-026-11388-5, 19 November 2026. Nature's pages gave 404 to our requests, so neither article nor notice was read; news reports about the authors' reaction
could not be opened and are not used. The paper cites the register entry only, and says that no notice was on record for Sylos Labini & Antal on 29 December 2026 (Crossref, same day).

## A37 — Names in the paper
"Full-sphere method" (S), "random-point method" (H), "middle range" (J2), "outer range" (J3), "mocks: unclustered, homogeneous, fractal" (a, b, c). Radii in Mpc are always luminosity distance, radii in Mpc/h always comoving.

---
Revision after the first review (2026-12-29)

## A38 — Two largest spheres, two matter densities
**Question.** The first draft said that the sphere of 402 Mpc "is 156 Mpc/h comoving". **Found.** These are two different spheres with different centres (redshift 0.747 and 0.720). The first one, taken to comoving coordinates, is no sphere: 161 Mpc/h across, 102 to 108 along the line of sight, volume of a sphere of 140.
**Assumption.** The bound is stated for each scale separately. The geometry of S's strip uses S's matter density 0.3 (156.4); H's 0.3152 gives 155.3. Everything else in Mpc/h uses 0.3152, as before. `code/largest_spheres.py`.
**Consequence if wrong.** None for any slope.

## A39 — New mocks for the reach
**Question.** Thresholds, false alarms and mixtures of phase 5 share the same 100 homogeneous fields. **Assumption.** 100 new fields (seeds 100-199) with 0, 5, 10, 20, 40% on a fractal; thresholds unchanged. What would count for and against was written in the worklog before the run.
**Reason.** Both numbers are printed. **Consequence if wrong.** The new mocks come from the same recipe, so they test the statistics, not the recipe.

## A40 — How the analysis is pinned
The paper prints the SHA-256 of `code/CHECKSUMS.txt`, which lists the checksums of all programs, results and working files. **Reason.** A commit number of the public repository does not exist before publication. `sha256sum -c code/CHECKSUMS.txt` in the repository's top directory checks them. Any change to a listed file changes
the printed checksum, so `make_draft.py` must be the last step before the build.

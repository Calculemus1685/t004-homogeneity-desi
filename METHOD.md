# METHOD — T004, homogeneity in DESI DR1

Written 2026-12-28, phase 1, and frozen. Later changes go to `DISCREPANCIES.md`, never here.

**What was known when this was written.** Both papers, one code repository, DESI file headers, galaxy *counts* inside
sky and distance cuts, and the published curves (digitised). No density, pair count or mock had been computed. The
thresholds in §6 were therefore fixed after seeing the published curves but before any measurement of our own.

Papers: **S** = Sylos Labini & Antal, arXiv:2511.21585v2 (5 Feb 2026). **H** = Howlett et al., arXiv:2610.38083v1
(27 Oct 2026), code github.com/cullanhowlett/homogeneity commit a004395, products zenodo 23027000.
S publishes no code ("available from the authors upon request").

## 1. What each paper counts

Both count galaxies in spheres centred on galaxies. S divides the count by the sphere's volume. H divides it by the
count of random points in the same sphere. For a sphere wholly inside a uniformly sampled region the two are the same
measurement: with gamma(r) = -dln n(<r)/dln r, H's correlation dimension is D2 = 3 - gamma. **gamma(r) is the common
observable of this project.** S claims gamma ~ 0.8 with no transition; H's threshold D2 = 2.97 is gamma = 0.03.

Counting is close to direct (tier E1/E2). Turning redshift into distance uses the LambdaCDM expansion law in *both*
papers (E2, auxiliary theory). H's error bars come from simulations of a homogeneous universe (E4).

## 2. Procedure S, step by step

[P] stated in the paper; [C] established here by reproducing its counts or cut-offs; [U] unknown.

1. Catalogue: clustering catalogue **v1.2** [C]; not named in the paper.
2. Region R25: RA 127..225, Dec -7..+3 deg [P]; also R3 (195..229, -3..5) and R7 (130..142, -3..5) [P].
3. Distance. Text and Table 2 say "comoving distance (Mpc/h)" [P]. The samples and the positions use **luminosity
   distance in Mpc for H0 = 70, Om = 0.3** [C], §4.
4. BGS (from BGS_BRIGHT, NGC+SGC): M_r = m_r - mu - K, with K = 2.5 z [C]. The paper prints K = 2.5 z - 1.5 (g-r) z [P].
   VL2: D<450, M<-19. VL3: D<680, M<-20. VL4: D<1010, M<-21. VL5: D<1460, M<-22.
5. LRG: 0.4 < z < 0.8 [P]. Every count is **half** the catalogue's [C]; subsampling is not mentioned.
6. No weights mentioned; assumed none [U].
7. Centres: only galaxies whose sphere of radius r lies wholly inside the region [P]: both Dec cones, both RA planes,
   inner and outer distance limits.
8. n_i(r) = N_i(r) / (4/3 pi r^3), centre itself not counted (including it would give ~30 at r = 0.2 for the LRGs;
   Fig. 4c shows ~1e-3) [C]. Plain mean over centres. Error = standard error of the mean, spheres treated as independent [P].
9. Slope read from the curve; no fit is described. No mocks are used. Random catalogues are used for completeness
   and for a check that randoms give a uniform density [P].

## 3. Procedure H, step by step (from the released code)

1. Catalogue v1.5, **BGS_BRIGHT-21.5** and LRG, NGC and SGC separately. Bins: BGS 0.1<z<0.4; LRG1 0.4-0.6; LRG2 0.6-0.8;
   LRG3 0.8-1.1 (ELG2 and QSO are outside this project).
2. Distance: comoving, flat LambdaCDM, H0 = 100, Om = 0.3151917236644108, so Mpc/h.
3. Weights: WEIGHT x WEIGHT_FKP for galaxies and randoms.
4. Randoms: files 0-2, WEIGHT > 0, same z cut, random unseeded subsample of at most 10 x N_galaxies.
5. Every galaxy is a centre. Spheres may cross any boundary. The centre is counted in its own sphere.
6. For each centre: ratio = (weighted galaxies / weighted randoms) x (sum w_r / sum w_g). N(r) = weighted mean of ratios.
7. Radii 20 to 249.5 in steps of 0.5; every 8th is used (4 Mpc/h).
8. D2 = 3 + dlnN/dlnr from a cubic spline of lnN(lnr), evaluated at bin midpoints.
9. Cubic B-spline fit with (points // 3) knots over BGS 48-160, LRG1/LRG2 44-160, LRG3 40-160, covariance from 1000
   EZmocks times 1.39/1.15/1.15/1.22, Hartlap and Percival factors. R_H = first radius where D2 = 2.97.

The random redshifts are drawn from the galaxies' own redshifts, so N(r) cannot see a purely radial density gradient.
H says so and shows it with toy models.

## 4. Evidence for the unstated steps of S

- **Counts.** v1.2, d_L in Mpc and K = 2.5 z give 11 of the 12 regional counts exactly; the twelfth is 38374 against a
  printed 38364. The four totals are each 1 short. With v1.5 no BGS total matches (off by 15 to 62). With comoving
  distance in Mpc the totals are 28-78% too high. (`results/sample_identification3.json`)
- **Cut-offs.** The largest sphere in a wedge of half-width 5 deg has radius 0.08017 x Dmax. Fig. 9a against prediction:

  | sample | Fig. 9a | d_L, Mpc | comoving, Mpc | comoving, Mpc/h |
  |---|---|---|---|---|
  | VL2 | 35-36 | 36.1 | 32.9 | 23.0 |
  | VL3 | 53-54 | 54.5 | 47.7 | 33.4 |
  | VL4 | 79-81 | 81.0 | 67.2 | 47.0 |
  | VL5 | 113-117 | 117.0 | 91.1 | 63.8 |
  | LRG | 388-400 | 402.3 | 223.5 | **156.4** |

- **LRG half.** Table 4 lists R25 = 206392, R3 = 61218, R7 = 19723. Half of the galaxies at 0.4<z<**1.1** in v1.2 is
  206386.5, 61267.5, 19717. Fig. 9a starts at 1.23e5 centres; half of 0.4<z<0.8 is 122178. So the table describes a
  deeper range than the analysis, and the choice of half cannot be reproduced galaxy by galaxy.

These are inferences from published numbers. They are strong for the samples and good to ~3% for the positions.

**Why it could matter, to be tested and not assumed.** A population uniform in comoving volume, placed at d_L, thins by a
factor 0.396 between z = 0.4 and 0.8. A full sphere of radius r fits in the wedge only beyond r/sin(5 deg): r = 300
needs centres at z = 0.59-0.76, r = 380 at z = 0.71-0.75. Larger spheres then sit where the density is lower. Mocks (a)
measure whether this produces the decline and how much of it.

**The published LRG curve itself** (digitised, R25) has mean slope -0.90 over 10-50, -0.52 over 50-100, -0.24 over
100-200, -0.40 over 200-390 and -0.32 over 100-390. "r^-0.8 up to 400" is not what the figure shows beyond ~50.

## 5. Differences, and the exchange plan

| # | step | S | H | exchange tested in phase 4 |
|---|---|---|---|---|
| 1 | distance | d_L, Mpc, Om 0.3 | comoving, Mpc/h, Om 0.3152 | both ways |
| 2 | boundary | full spheres only | any sphere, random-corrected | both ways |
| 3 | normalisation | sphere volume | random count in the sphere | both ways |
| 4 | radial selection | assumed uniform (volume-limited) | n(z) taken from the galaxies | uniform against n(z) randoms |
| 5 | angular completeness | ignored (0.96 stated) | randoms and weights | on/off |
| 6 | weights | none | WEIGHT x FKP | none / WEIGHT / both |
| 7 | sample, BGS | flux-derived volume-limited, BGS_BRIGHT | BGS_BRIGHT-21.5 | identical galaxies |
| 8 | sample, LRG | half, 0.4<z<0.8 in one piece | all, bins 0.4/0.6/0.8/1.1 | identical galaxies |
| 9 | catalogue | v1.2 | v1.5 | both |
| 10 | sky | R25: 98 x 10 deg | whole NGC, whole SGC | R25 for both |
| 11 | centre in own sphere | no | yes | both |
| 12 | mean over centres | plain | weighted | both |
| 13 | radii | ~0.05 to 400 (d_L Mpc) | 20 to 250 (Mpc/h) | common comoving range |
| 14 | statistic and criterion | slope of n(r) against 0.8 | D2 within 1% of 3 | gamma(r) for both |
| 15 | errors | spheres independent | 1000 EZmocks | our mocks (b), and jackknife |
| 16 | control on known truth | randoms only | toy models, Abacus mocks | mocks (a), (b), (c) for both |

Order: start from S and swap one step at a time towards H; repeat from H towards S; then 1x2, 1x3, 2x3 and 3x4 jointly,
because their effects need not add. The step that "carries the disagreement" is the one whose single exchange removes
the largest part of the difference in gamma over J2 (below), from both starting points.

## 6. Decision rules, fixed now

**Mocks**, with real footprint and radial selection, at least 100 realisations per class: (a) Poisson; (b) lognormal
with a standard correlation function, amplitude matched to the data *only* at 20-40 Mpc/h comoving; (c) fractal with
gamma = 0.8 through the whole survey volume. (c) is made in comoving space, and also in d_L space, where S made its claim.
Randoms for (b) and (c) are made in two ways: from the known selection, and with redshifts drawn from the mock (as DESI).
Before use, each class must show its known gamma within 0.05 in a plain box.

**Intervals.** d_L Mpc: J1 50-100, J2 100-200, J3 200-300. Comoving Mpc/h: K1 20-50, K2 50-80, K3 80-110, K4 110-150.
gamma(I) = mean logarithmic slope over interval I. Bands are the central 95% of mocks of a class.

**Recovery.** An estimator recovers class M up to r if, in every interval below r, |median gamma - truth| <= 0.05 for (a)
and (b) and <= 0.2 for (c). Beyond that radius it supports no statement about the data.

**Largest discriminating radius** r_disc of an estimator: the end of the last interval in which its 95% bands for (b)
and (c) do not overlap.

**Reproduction (phase 3).** S: LRG R25, n(r) within 5% of the digitised curve for 20-300 and slope within 0.05 in J1-J3.
H: N(r) within 0.003 of the released table for 40-160 and R_H within 1 sigma of the printed value, in at least LRG2 NGC
(134.2 +5.1 -6.3) or BGS NGC (136.2 +6.6 -6.4).

**Supports homogeneity**
- **H1**: procedure S on (b) returns, in both J2 and J3, a median gamma of at least half the data's, and the data lie
  inside the 95% band. The ratio median/data is reported as the explained fraction whatever it is.
- **H2**: full spheres, comoving, normalised by randoms: data in K3 lie inside the (b) band with gamma <= 0.10, *and* the
  same estimator with redshift-shuffled randoms returns gamma >= 0.4 in K3 for at least 95% of (c).

**Supports inhomogeneity**
- **I1**: procedure H on (c) with shuffled randoms gives a crossing D2 = 2.97 below 160 Mpc/h in at least 50% of mocks.
  At most 5% means the estimator does tell (c) apart; between, it counts for neither side.
- **I2**: gamma of the data in K3 or K4 exceeds the 97.5th percentile of (b), by estimator H or by full spheres with
  randoms, by at least 0.1, in at least two samples that share no galaxies.

I1 is listed as the brief states it. Logically it removes H's evidence for homogeneity; it is not itself evidence of
inhomogeneity, and the paper will say so.

| result | reported as |
|---|---|
| H2, not I2 | data homogeneous within the test's reach, up to r_disc |
| I2, not H2 | inhomogeneity persists up to r_disc |
| H1 only | S's decline is explained by its procedure; the question itself stays open |
| I1 and H1, neither H2 nor I2 | neither paper's evidence stands; undecided |
| r_disc < 80 Mpc/h comoving for both estimators | **undecided**, whatever the data show |
| anything else, or H2 and I2 together | **undecided**, with the numbers |

**Errors.** Scatter among mocks (b), and a jackknife over at least 20 sky patches. The standard error over overlapping
spheres is never used. Volume / sphere volume is printed next to each radius. For I2 the number of interval x sample x
estimator combinations examined is stated.

**Expectation, recorded so that it can fail.** H1 is met, with step 1 (distance) and step 2 (full spheres, which move the
centres outward) acting together; H2 is met for LRG. I1 is the open one: shuffled randoms hide radial gradients, but a
fractal is also uneven across the sky.

## 7. What this cannot settle

A distribution that depends only on distance from us is invisible to any random catalogue built from the galaxies' own
redshifts, and indistinguishable from selection in a flux-limited sample. No result here excludes one. Both papers place
galaxies with a LambdaCDM distance law, so "homogeneous" here means homogeneous in LambdaCDM comoving coordinates.

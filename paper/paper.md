---
title: Does the galaxy density keep falling with distance? Two opposite DESI results, exchanged step by step
field: astrophysics
further_fields: [methodology]
abstract: >
  Sylos Labini & Antal report from Data Release 1 of the Dark Energy Spectroscopic
  Instrument (DESI) that the mean galaxy density around a galaxy falls as \(r^{-0.8}\)
  without any transition to homogeneity up to about \(400\) Mpc/\(h\). Howlett et al.
  find from the same release that all samples become homogeneous near \(94\) to \(143\)
  Mpc/\(h\). We reproduce both measurements and exchange their steps on identical
  galaxies, with \(100\) artificial catalogues of each kind as controls. For the
  luminous red galaxies the first procedure gives a logarithmic slope of
  \(0.413\pm0.027\) between \(200\) and \(300\) Mpc; homogeneous artificial catalogues
  give \(0.376\) (95% range \(0.314\) to \(0.446\)). The decline beyond \(200\) Mpc has
  two sources that act together: the density is taken per volume in luminosity
  distance, where an evenly spread population thins out, and larger spheres fit only
  around more distant galaxies. Comoving distance alone lowers the slope to \(0.087\),
  and the same central galaxies at every radius to \(0.086\). In comoving distance the
  largest sphere that fits has a radius of \(156.4\) Mpc/\(h\), not \(400\). The
  procedure of Howlett et al. recognises fractals, also with random points that borrow
  their redshifts from the galaxies. In an exploratory test we placed 10% of the
  galaxies of artificial catalogues on an independent scale-free fractal; the counts
  gave it away in 97 of \(100\) catalogues, and in 97 of \(100\) made afresh. The
  galaxies show no such sign. By decision rules fixed before the measurement the
  decline is explained, while homogeneity itself is not established: one control
  reached 90% where 95% was required. A density that depends only on distance from us
  remains untested by either method.
keywords: [cosmic homogeneity, DESI, galaxy clustering, luminous red galaxies, conditional density, correlation dimension, luminosity distance, fractal galaxy distribution]
licence: CC BY 4.0
language: en
provenance:
  model: Claude Opus 5.6
  tool: Claude Code
  operator: Alexander Unzicker
  method: >
    Both published procedures were rerun on the same DESI galaxies and exchanged step by
    step, with 100 artificial catalogues of each kind (unclustered, homogeneous and
    clustered, fractal) put through the same code. The mock recipes, tolerances and
    decision rules were written after reading both papers and before any measurement
    (METHOD.md). The variations and the test for weak fractals were designed after the
    main result, its repetition on new mocks after a first review. Automated review by
    OpenAI GPT-6.3 Astra (Codex) of earlier versions, verdicts: reject, then pass. The
    paper was amended afterwards; this version has not been reviewed again.
  human_review: false
reproducibility:
  data:
    - url: https://desidata.s3.amazonaws.com/dr1/survey/catalogs/dr1/LSS/iron/LSScats/
      what: DESI Data Release 1 clustering catalogues v1.2 and v1.5, BGS_BRIGHT, BGS_BRIGHT-21.5 and LRG, both galactic caps, random file 0
    - url: https://doi.org/10.5281/zenodo.23027000
      what: "released scaled counts and simulated catalogues' counts of Howlett et al."
    - url: https://arxiv.org/abs/2511.21585
      what: "Sylos Labini & Antal, source files of version 2: printed counts, Figs. 4c and 9a"
  code:
    - url: https://github.com/Calculemus1685/t004-homogeneity-desi
      what: the analysis code that produced every number and figure here
  environment: Python 3.12.13, numpy 2.5.2, scipy 1.18.0, astropy 8.0.1, healpy 1.20.0, matplotlib 3.11.1, gcc 13.3.0; 12 cores, 31 GB memory
  recompute: >
    Follow the table in code/COMMANDS.md from top to bottom; `python
    code/check_numbers.py .` compares every printed number with results/, `python
    code/make_figures.py .` and `python code/make_draft.py .` rebuild the paper.
ethics: true
---

# In plain words

Two teams used the same public map of galaxies and reached opposite answers to an old question: is matter evenly
spread once the regions compared are large enough? One team reported that the average density around a galaxy keeps falling
out to the largest distances examined. The other reported that it levels off. We repeated both measurements on the same
244,366 galaxies and then exchanged the steps of the two analyses one at a time. Neither team miscounted. The continued
fall comes from the procedure of the first team, not from the galaxies. It used a distance scale on which evenly spread
galaxies appear to thin out, and its largest regions fit only into the far part of the map. Artificial catalogues that are
even on large scales by construction show the same fall. With the distance scale the paper says it used, most of the fall is gone.
Another author had already published that the distances of the bright galaxies in this work were mislabelled; we show what this does to
the result, and that the distance scale produces the fall only together with the way the regions were chosen and their density was computed.
We also planted one kind of endless hierarchy of clusters and voids in the artificial catalogues. Where a tenth of the galaxies belonged to it,
our counts nearly always gave it away; the real galaxies show no such sign. By the strict rules we had fixed beforehand, the general question
still stays open, because one of our control tests narrowly missed its mark.

Sylos Labini & Antal report from Data Release 1 of the Dark Energy Spectroscopic Instrument (DESI) that the mean galaxy density
around a galaxy falls as \(r^{-0.8}\) without any transition to homogeneity up to about \(400\) Mpc/\(h\). Howlett et al. find from
the same release that all samples become homogeneous near \(94\) to \(143\) Mpc/\(h\). We reproduce both measurements and exchange their steps on identical
galaxies, with \(100\) artificial catalogues of each kind as controls. For the luminous red galaxies the first
procedure gives a logarithmic slope of \(0.413\pm0.027\) between \(200\) and \(300\) Mpc; homogeneous artificial catalogues give \(0.376\)
(95% range \(0.314\) to \(0.446\)). The decline beyond \(200\) Mpc has two sources that act together: the density is taken per volume in luminosity distance, where an evenly spread population thins out, and
larger spheres fit only around more distant galaxies. Comoving distance alone lowers the slope to \(0.087\), and the same central galaxies at every radius
to \(0.086\). In comoving distance the largest sphere that fits has a radius of \(156.4\) Mpc/\(h\), not \(400\). The procedure of Howlett et al. recognises
fractals, also with random points that borrow their redshifts from the galaxies. In an exploratory test we placed 10% of the galaxies of artificial catalogues on an independent scale-free fractal; the counts
gave it away in 97 of \(100\) catalogues, and in 97 of \(100\) made afresh. The galaxies show no such sign. By decision rules fixed before the measurement the decline is
explained, while homogeneity itself is not established: one control reached 90% where 95% was required. A density
that depends only on distance from us remains untested by either method.

# 1. One survey, two opposite answers

Count the galaxies inside a sphere around a galaxy, divide by the volume of the sphere, and average over many central galaxies. If galaxies are evenly
spread on large scales, this mean density settles to a constant as the sphere grows. If they form a fractal, a pattern of
clusters and voids that repeats itself on ever larger scales, it keeps falling as a power of the radius \(r\). The public Data Release 1 of DESI [6] allows this test
on millions of galaxies.

Sylos Labini & Antal [1] find a power law \(r^{-0.8}\) “without exhibiting any transition to homogeneity within the survey volume”, `‘up to
\(r\sim400\) Mpc/\(h\)’'. Howlett et al. [2] “find that all tracers clearly transition to homogeneity”, on scales between \(94\) and \(143\) Mpc/\(h\).
They cannot both describe the same galaxies. We ask which step of the analysis makes the difference, and what the galaxies show once it is identified.

#### What was already known.

Howlett et al. did not repeat the other analysis. They suspect that “unmodelled selection effects” are the cause.
Sawala [3] examined a follow-up paper by Sylos Labini & Galoppo [4], whose bright-galaxy coordinates go back to [1]. Sawala concluded that
luminosity distances in Mpc had been treated as comoving distances in Mpc/\(h\), and noted that the same error appears to have been made for the other samples of [1],
“possibly including the LRG sample” (LRG: luminous red galaxies). The publisher's record now lists the follow-up paper as retracted, with a notice dated 19 November 2026 [5]. No such notice was on
record on 29 December 2026 for [1], the paper examined here.

#### What this paper adds.

We had identified the distance scale from the printed counts and radii of [1] before we became aware of Sawala's paper;
the priority is Sawala's. New here are (i) the confirmation for the luminous red galaxies, on which the claim up to \(400\) rests; (ii) a
reproduction of both measurements, for the bright and the luminous red galaxies; (iii) the effect of each step on the density itself, which shows that the distance scale does not act alone;
(iv) a measured answer to the question of what Howlett et al.'s method can and cannot see.

# 2. How the comparison was made

#### Galaxies.

We use the clustering catalogues of DESI Data Release 1, in version 1.2 (used in [1]) and 1.5 (used in [2]). The main sample is the
244,366 luminous red galaxies with redshifts \(0.4\) to \(0.8\) in the strip of [1]: right ascension \(127\) to \(225\) degrees, declination \(-7\) to \(+3\) degrees.
Unless stated otherwise all of them are used, in version 1.5. Reference [1] used half of them; our reconstruction of that half (Section 3) changes the slopes defined below by less than \(0.01\).

#### The full-sphere method.

This is the procedure of [1]. Only galaxies whose sphere of radius \(r\) lies entirely inside the surveyed region serve as centres. The
count is divided by the volume of the sphere. No weights are applied.

#### The random-point method.

This is the procedure of [2]. Every galaxy is a centre, and spheres may stick out of the survey. The count is divided by the count of
random points in the same sphere. The random points fill the surveyed region, and their redshifts are drawn from the galaxies' own redshifts. Galaxies and random points carry
weights that correct for incomplete observation. The central galaxy is counted in its own sphere.

#### The quantity compared.

We compare the logarithmic slope of the mean density \(n(r)\),

\[ \gamma = -\frac{\mathrm d \ln n(r)}{\mathrm d \ln r}, \]

taken between the ends of a stated interval. It is \(0\) for evenly spread galaxies and \(0.8\) for the law claimed in [1]. Howlett et al. quote the correlation dimension \(D_2 = 3-\gamma\) and
call a sample homogeneous from the radius \(R_H\) on at which \(D_2\) comes within 1% of \(3\), that is, \(\gamma\) falls to \(0.03\). The 1% refers to this dimension, not to the density.

#### Two distance scales.

The comoving distance is the standard one for maps: objects that only take part in the cosmic expansion keep it constant. The luminosity distance is
defined by the apparent brightness of a source and exceeds the comoving one by a factor \(1+z\) at redshift \(z\). In this paper, *radii in Mpc are
luminosity-distance radii* (Hubble constant \(70\) km/s/Mpc, matter density \(0.3\), as in [1]), and *radii in Mpc/\(h\) are comoving* (matter density \(0.3152\), as in [2]; \(h\) is the Hubble constant in units of \(100\) km/s/Mpc). Only the geometry of the strip in
Section 4 uses the matter density \(0.3\) for both scales, because it tests the numbers of [1].

The change of scale does not turn spheres into spheres, because it shortens lengths along the line of sight more than lengths across it. Radii on the two scales can therefore be matched by volume only. Around a galaxy at redshift \(z\), a small sphere of radius \(r\) in
luminosity distance has the volume of a comoving sphere of radius \(f r\), with

\[ f(z) = \left(\frac{d_C^2\,\mathrm d d_C/\mathrm d z}{d_L^2\,\mathrm d d_L/\mathrm d z}\right)^{1/3}, \]

where \(d_C\) is the comoving distance in Mpc/\(h\) and \(d_L\) the luminosity distance in Mpc. We take \(f\) at the mean redshift of the galaxies that can be centres in the interval concerned, namely those around which a sphere of the interval's (geometric) mean radius fits. For \(100\) to \(200\) Mpc this is
\(z=0.642\) and \(f=0.372\), which gives \(37.2\) to \(74.3\) Mpc/\(h\), the *middle* range. For \(200\) to \(300\) Mpc the centres lie farther out, \(z=0.678\) and \(f=0.362\), which gives \(72.3\) to \(108.5\) Mpc/\(h\), the *outer* range. This is why \(200\) Mpc appears as
\(74.3\) at the end of one range and as \(72.3\) at the start of the other.

#### How direct the numbers are.

Counts of galaxies in a catalogue are close to observation, although the catalogue itself is the outcome of target selection and redshift fitting. Slopes need more: an expansion law that turns redshift into distance, and a correction for incomplete
observation. Both papers take the law of the standard cosmological model, so “homogeneous” means homogeneous in the coordinates of that model. The scale \(R_H\) also depends on the curve fitted to the counts. Shares of fractals noticed depend on simulated catalogues, whose clustering strength was
adjusted to counts of the same survey.

#### Artificial catalogues (mocks).

Each kind was generated \(100\) times with the real outline, completeness and redshift distribution of the survey, and put through the same code as the galaxies:

- *unclustered*: points without any correlation;
- *homogeneous*: clustered points that are even on large scales. Their correlations follow the linear theory of the standard model [7], in a lognormal density field. One number, the strength of clustering, is fitted to the counts published in [2] between \(20\) and \(40\) Mpc/\(h\), and nowhere else;
- *fractal*: the points that remain when spheres of all sizes are cut out of space at random. The number of spheres with radii between \(\rho\) and \(\rho+\mathrm d\rho\) per unit volume is \((3\gamma/4\pi) \rho^{-4} \mathrm d\rho\) with \(\gamma=0.8\), from \(5\) to \(10^4\) Mpc/\(h\). This gives \(\gamma=0.8\) on all scales inside the survey. We ourselves are never inside a hole.

For speed the slopes of the clustered and unclustered mocks are averaged over at most 30,000 central galaxies (full spheres) or 10,000 (all others); this widens the ranges slightly. Ranges in square brackets contain the central 95% of the mocks. Errors after \(\pm\) come from leaving out one of \(20\) sky strips at a time. On the homogeneous mocks these errors agree with the true
scatter to about 25% in the outer range (scatter divided by error: \(1.25\) and \(0.84\) for the two methods). The error of the mean over spheres, used in [1], takes overlapping spheres as independent; on the mocks the true scatter of the
density is larger by a factor \(4.3\) at \(50\) Mpc and \(15.8\) at \(300\) Mpc. The strip has only \(102\) times the volume of one \(300\) Mpc sphere.

#### Rules fixed in advance.

After reading both papers and their published curves, and before any measurement of our own, we wrote down what would count for and against homogeneity
(Table 3). Everything in Sections 7 and 9 was designed after the main result was known, and the repetition on new mocks in Section 9 after a first review of this paper. These parts can qualify the verdict but do not enter it.

# 3. Both measurements can be repeated

#### Full-sphere method.

We recover the published density of the luminous red galaxies to 1.7% or better at all radii from \(20\) to \(300\) Mpc (crosses in Figure 1). The four bright-galaxy samples of [1] agree to \(2.4\)% from \(1\) Mpc up to the largest radius that still has more than 1,000 central galaxies. On the half
sample of [1] the slopes in the middle and outer range are \(0.267\) and \(0.405\); their figure gives \(0.257\) and \(0.414\). The paper mentions no halving. That half the galaxies were used
follows from the printed numbers of galaxies. Which half is a reconstruction. Taking the first, third, fifth row of the catalogue and so on meets all three regional counts, each one lower than printed, if redshifts up to \(1.1\) are included; the other rows miss
them by up to 100. Neighbouring rows are neighbours on the sky, so this choice also removes close pairs. The published density confirms it independently: between \(1.5\) and \(20\) Mpc our half agrees with it to \(1.9\)%, while the mean of \(20\) random halves lies up to \(48\)% above it. The authors'
own selection rule is not documented.

The published curve does not follow the law stated in the abstract of the same paper. We find \(\gamma=0.777\) between \(1\) and \(10\) Mpc, but \(0.267\) and \(0.405\) in the middle and outer range, and
\(0.326\) from \(100\) to \(360\) Mpc. The conclusions of [1] do say that the exponent beyond \(200\) is uncertain. What needs an explanation is thus not a slope of \(0.8\) but one near \(0.3\) to \(0.4\).

#### Random-point method.

Table 1 compares the homogeneity scales \(R_H\) for eight samples: the bright galaxies (absolute magnitude below \(-21.5\)) and three redshift ranges of the luminous red galaxies, each in the northern and the southern sky. All eight lie within the
published errors. The emission-line galaxies and quasars of [2] were not examined. We followed the recipe of [2]: \(D_2\) midway between radii \(4\) Mpc/\(h\) apart, a cubic spline fitted to it from \(48\) (bright), \(44\) (red, up to redshift \(0.8\)) or \(40\) (red, beyond) to \(160\) Mpc/\(h\), and the covariance of the
1,000 simulated catalogues per sample released with [2].

| galaxies, redshift | sky | \(R_H\) here (Mpc/\(h\)) | \(R_H\) published [2] (Mpc/\(h\)) |
| --- | --- | --- | --- |
| bright, 0.1–0.4 | north | 133.0 | \(136.2^{+6.6}_{-6.4}\) |
| bright, 0.1–0.4 | south | 129.4 | \(126.7^{+12.3}_{-14.3}\) |
| red, 0.4–0.6 | north | 130.0 | \(131.9^{+4.3}_{-8.2}\) |
| red, 0.4–0.6 | south | 136.9 | \(136.4^{+4.2}_{-3.4}\) |
| red, 0.6–0.8 | north | 132.8 | \(134.2^{+5.1}_{-6.3}\) |
| red, 0.6–0.8 | south | 142.4 | \(141.8^{+5.8}_{-5.9}\) |
| red, 0.8–1.1 | north | 132.9 | \(132.5^{+3.1}_{-2.4}\) |
| red, 0.8–1.1 | south | 132.3 | \(131.9^{+6.5}_{-6.7}\) |

**Table 1.** *The homogeneity scale of Howlett et al. is reproduced in all eight bright and red samples. Ours is the best fit; the published value is the centre of the fitted distribution, which can differ from the best fit by a few Mpc/\(h\).*

# 4. The distances in the first paper are luminosity distances

Text and tables of [1] speak of comoving distances in Mpc/\(h\). Its numbers fit luminosity distances in Mpc. Two independent sets of printed numbers show this.

*The counts.* The bright-galaxy samples are defined by a largest distance and a smallest luminosity. With luminosity distance in Mpc we recover \(11\) of the \(12\) printed regional counts
exactly; for the twelfth we find 38,374 where 38,364 is printed, presumably a misprint. The four totals are each larger by one than ours. With comoving distance in Mpc the totals come out too high by
factors of \(1.28\) to \(1.78\).

*The largest spheres.* A strip ten degrees wide that ends at the distance \(D\) holds spheres up to the radius \(D\sin 5^\circ/(1+\sin 5^\circ)\); such a sphere touches both edges of the strip and its far end. Table 2 compares this bound, computed separately on each distance scale,
with the radii at which the published curves end. Only luminosity distance in Mpc fits all five samples.

For the luminous red galaxies the largest sphere in luminosity distance has a radius of \(402.3\) Mpc and its centre at redshift \(0.747\). In comoving coordinates this region is not a sphere: seen from its centre, it extends \(161\) Mpc/\(h\) across the line of sight but only \(102\) to
\(108\) Mpc/\(h\) along it, and it has the volume of a sphere of \(140\) Mpc/\(h\). The largest sphere in comoving distance is a different one, centred at redshift \(0.720\). Its radius is \(156.4\) Mpc/\(h\) for the matter density \(0.3\) of [1] and \(155.3\) Mpc/\(h\) for
the \(0.3152\) of [2]. A sphere of \(400\) Mpc/\(h\) does not fit into this strip.

|  | largest | published | luminosity | comoving, | comoving, |
| --- | --- | --- | --- | --- | --- |
| sample | redshift | curve ends | distance, Mpc | Mpc | Mpc/\(h\) |
| bright galaxies, VL2 | 0.098 | 35–36 | 36.1 | 32.9 | 23.0 |
| bright galaxies, VL3 | 0.144 | 53–54 | 54.5 | 47.7 | 33.4 |
| bright galaxies, VL4 | 0.205 | 79–81 | 81.0 | 67.2 | 47.0 |
| bright galaxies, VL5 | 0.284 | 113–117 | 117.0 | 91.1 | 63.8 |
| luminous red galaxies | 0.800 | 388–400 | 402.3 | 223.5 | 156.4 |

**Table 2.** *The published curves end where luminosity distance in Mpc says they must. Radius of the largest sphere inside the strip, read from Figure 9a of [1] and computed separately for three distance scales. Within a row the three computed radii belong to different spheres with different centres; they are not one sphere in three units. Hubble constant \(70\) km/s/Mpc and matter density \(0.3\) throughout. VL2 to VL5 are the names of the samples in [1]; there is no VL1.*

These are inferences from published numbers. We did not ask the authors.

# 5. Homogeneous catalogues show the same decline

Figure 1 shows both methods on the same galaxies. Up to about \(150\) Mpc they agree. Beyond, the full-sphere density goes on falling, while the random-point density levels off. The homogeneous mocks do the
same: they follow each method along its own branch.

![Figure 1. Homogeneous mocks reproduce both answers, depending only on the method. Mean density of the 244,366 luminous red galaxies (redshift \(0.4\) to \(0.8\)) inside a sphere around a galaxy, divided by its value at \(100\) Mpc. Points: galaxies; their error bars come from leaving out one of \(20\) sky strips at a time and are mostly smaller than the symbols. They vanish at \(100\) Mpc, where all curves are set to \(1\). Bands: 95% of the \(100\) homogeneous mocks under the same method, that is, how much one realisation differs from the next, not the error of the measurement. The squares are placed at the comoving radius of equal volume (upper axis, equation 2 with \(f=0.372\)). The fractal mocks (dotted) keep falling under the random-point method, so that method does not flatten everything. Below \(60\) Mpc the squares lie slightly above their band; see Section 10.](figures/density.png)

In the outer range the full-sphere method gives \(\gamma=0.413\pm0.027\) for the galaxies and \(0.376\) [\(0.314\), \(0.446\)] for the homogeneous mocks. Unclustered points give \(0.321\). The random-point method gives
\(0.068\pm0.006\) for the galaxies and \(0.065\) [\(0.057\), \(0.077\)] for the homogeneous mocks.

Figure 2 exchanges one step at a time; Table 5 in the appendix has all combinations.

![Figure 2. Changing the distance scale or the normalisation removes the decline; weights do not. Slope of the mean density in the outer range for the same galaxies: \(200\) to \(300\) Mpc in luminosity distance or, in the rows marked “com.”, the matching \(72.3\) to \(108.5\) Mpc/\(h\) in comoving distance. Circles start from the full-sphere method, squares from the random-point method; each row changes one step. Grey: 95% of the homogeneous mocks. Dashed ticks: median of the unclustered mocks, whose true slope is zero.](figures/exchange.png)

- *Comoving distance*, which is what the text of [1] states, lowers the full-sphere slope from \(0.413\) to \(0.087\pm0.015\). Homogeneous mocks give \(0.067\) [\(0.039\), \(0.088\)].
- *Random points instead of the volume* lower it to \(0.073\). This is not because the random points copy the galaxies' redshifts: points spread evenly in comoving volume, which know nothing of the galaxies, lower it to \(0.106\), also inside the range of the mocks.
- *Spheres that may cross the boundary* lower it only to \(0.303\), but this variant suffers from a second, different artefact. The parts of a sphere outside the survey contain no galaxies, and larger spheres lose more. Dividing by the full volume then produces a decline on either distance scale: unclustered points give \(0.244\) in luminosity and \(0.203\) in comoving distance. Dividing by random points, which are lost in the same way, removes it. With spheres that may cross the boundary and random points spread evenly in *luminosity*-distance volume, the assumption of the full-sphere method, the slope is \(0.060\).
- *Completeness and weights*, the two selection effects we varied, change the slope by \(0.001\) and \(0.016\). The distance scale changes it by \(0.33\).

From the other side, the random-point method keeps its small slope when only the distance (\(0.063\)) or only the boundary rule (\(0.085\)) is exchanged. With distance scale, boundary rule and normalisation all exchanged it gives \(0.400\), and the full-sphere method \(0.063\): each
method turns into the other. From the full-sphere side a single exchange, of the distance scale or of the normalisation, is enough to remove the decline. From the random-point side no single exchange produces the decline of the full-sphere method; dividing by the volume alone gives \(0.269\), through the boundary losses just described.

#### What the combinations have in common.

Dividing by the volume is not essential. For full spheres, random points spread evenly in luminosity-distance volume do the same thing and give the same decline, \(0.408\). What matters is the assumption behind both, that an even distribution is even in luminosity-distance
volume. Table 5 shows the pattern for unclustered points, where every slope should be zero. Two of the \(14\) combinations combine this assumption with full spheres; they give \(0.318\) and \(0.321\). Two divide by the volume although spheres stick out of the survey; they give \(0.203\) and \(0.244\). The
other ten give at most \(0.027\). The decline published in [1] is of the first kind, and Section 6 shows how it arises.

#### Selection effects.

Howlett et al. suspect “unmodelled selection effects” behind the decline and mean more than the two we varied: target selection and the assignment of fibres, which vary over the sky and with redshift. We did not model pairs lost to neighbouring fibres. But any such effect is still present
in the galaxies when only the distance scale is changed, and the slope is then \(0.087\), inside the range of mocks that contain none beyond completeness and redshift distribution. Remaining selection effects may contribute to the slope at this level; they do not supply the bulk of the decline.

#### The middle range.

Our advance rule named the range \(100\) to \(200\) Mpc for finding a single decisive step. There the two methods differ by only \(0.066\) (\(0.274\pm0.009\) against \(0.207\)). Replacing volume by random points is the only
exchange that leads from both sides, with shares of \(0.78\) and \(0.37\) of the difference. We do not rely on this. How to pair this step was settled after the galaxies' values had been seen, and in the mocks the share from the
random-point side is only \(0.05\). The physical content of this range is also different: in comoving distance the full-sphere slope is still \(0.181\), and homogeneous mocks give \(0.196\). Most of the
decline between \(100\) and \(200\) Mpc is ordinary clustering; the procedure adds the rest.

# 6. Why evenly spread galaxies seem to thin out

![Figure 3. Large spheres sit farther out, where the density per unit of luminosity-distance volume is lower. (a) The density of the luminous red galaxies is nearly constant per comoving volume and falls by more than half per luminosity-distance volume. Arrows: mean redshift of the central galaxies whose \(50\) and \(300\) Mpc spheres fit into the strip. (b) With whatever centres fit at each radius (solid) even random points without any clustering seem to thin out. With the same centres at every radius (dashed) they do not, and the galaxies level off.](figures/mechanism.png)

The decline has two ingredients (Figure 3). Neither produces it alone.

*First*, a population that is even per comoving volume cannot be even per luminosity-distance volume. For the luminous red galaxies the density changes by about 5% per comoving volume between the two ends of the
redshift range; per luminosity-distance volume it falls to \(0.45\) of its value.

*Second*, the central galaxies change with the radius. The survey widens with distance, so large spheres fit only farther out. The mean redshift of the centres rises from \(0.631\) at \(50\) Mpc to
\(0.704\) at \(300\) Mpc, and their number falls from 198,948 to 17,957. Larger spheres are therefore measured where the density, in this coordinate, is lower.

The test is direct and needs no model of clustering. Keep the full-sphere method and the luminosity distance, but use at every radius the same 17,957 galaxies, those whose \(300\) Mpc sphere fits. The slope in the outer
range drops from \(0.413\) to \(0.086\). For random points spread evenly in comoving volume it drops from \(0.289\) to \(0.000\).

Unclustered mocks, with nothing assumed about how galaxies cluster, already account for 80% of the published slope in the outer range and for 32% in the middle range.

# 7. Two checks reported in the first paper

#### Random points.

Reference [1] applied its method to DESI's random catalogues and found them “consistent with those of a uniform distribution”. No curve is shown. We applied the method to DESI's random points for the luminous
red galaxies. In comoving distance they are uniform: \(\gamma={-}0.005\) and \(0.011\) in the middle and outer range. In luminosity distance, the scale that reproduces the paper's figure, they fall with \(0.087\) and
\(0.338\).

#### Redshift limits.

The results are said to “remain reasonably stable” when the redshift limits are varied. In the outer range they are not (Figure 4). With redshifts \(0.6\) to \(0.8\) in place of \(0.4\) to \(0.8\) the slope
drops from \(0.413\) to \(0.105\), and homogeneous mocks cut in the same way give \(0.111\). In the narrower range the centres have less room to move outward. With the same centres at every radius the slope stays between \(0.072\) and \(0.092\)
for all four ranges.

![Figure 4. The decline depends on how far the central galaxies can move outward. Slope of the full-sphere method in the outer range for four choices of the redshift limits. The mocks follow the change. With the same centres at every radius (diamonds) there is little decline in any of them. For \(0.4\) to \(0.7\) the galaxies lie \(0.018\) above the 95% range; see Section 10.](figures/redshift_range.png)

# 8. What the galaxies show

Table 3 gives the outcome of the rules fixed in advance.

| question | condition | found | met |
| --- | --- | --- | --- |
| Does the procedure explain the decline? | Homogeneous mocks give at least half of the galaxies' slope in the middle and outer range, and the galaxies lie inside the 95% range. | Mock median divided by galaxies: \(1.03\) and \(0.94\). Inside both ranges. | yes |
| Are the galaxies homogeneous? | Full spheres, comoving, divided by random points, \(80\) to \(110\) Mpc/\(h\): (i) slope inside the range of the homogeneous mocks and at most \(0.10\); (ii) at least 95% of the fractals keep a slope of \(0.4\) or more. | (i) \(0.074\) [\(0.024\), \(0.081\)], holds. (ii) 76 of 84 usable fractals, 90%, fails. | no |
| Does the random-point method miss fractals? | It calls at least half of the fractals homogeneous below \(160\) Mpc/\(h\). | \(0\) to 1% in three samples. | no |
| Are the galaxies inhomogeneous? | In two samples without common galaxies, the slope exceeds the range of the homogeneous mocks by \(0.1\) or more at \(80\) to \(110\) or \(110\) to \(150\) Mpc/\(h\). | None of 8 comparisons lies above the range at all. | no |

**Table 3.** *The decision rules, written before the measurement, and their outcome. The first holds, the other three fail. For this case the rules prescribe: the decline is explained by the procedure, the question itself stays open. The first row uses the reconstructed half sample of [1].*

**The decline is explained by the procedure. Whether the galaxies are homogeneous stays open by our own rule.** The rule for homogeneity failed on its control, not on the galaxies. In the narrow strip 90% of the fractals stayed recognisable
where 95% was required (statistical range \(82\) to 96%). Few large spheres fit into it, and some fractals leave it nearly empty: \(16\) of the \(100\) gave no slope there at all. We did not relax the rule or
add catalogues afterwards.

Over the whole northern sky the same question has a clearer answer, although no rule had been set for it. The random-point method keeps a slope above \(0.4\) between \(80\) and \(110\) Mpc/\(h\) in all 198 usable fractal
catalogues of two redshift ranges. The galaxies show \(0.060\) and \(0.063\) there, and \(0.029\) and \(0.030\) between \(110\) and \(150\) Mpc/\(h\). This also answers the objection that random points
with borrowed redshifts build homogeneity in: for a fractal they do not. Howlett et al. showed this for a fractal whose voids end at a radius of \(200\) Mpc/\(h\); here the voids have no upper limit within the survey.

#### What \(R_H\) measures.

Homogeneous mocks give \(134.0\) and \(134.5\) Mpc/\(h\) for the two samples of luminous red galaxies up to redshift \(0.8\); the galaxies give \(130.0\) and \(132.8\). The homogeneity scale is the radius at which the slope caused by ordinary clustering of
these galaxies drops below a chosen threshold, \(0.03\) or 1% of the dimension \(3\). It is neither the radius at which the density itself comes within 1% of its mean nor a scale at which something in the distribution ends.

# 9. How weak a fractal could still hide?

The authors of [1] write that “a slow transition to homogeneity, or a weaker dependence on scale—possibly logarithmic—cannot be excluded”. We tested two such forms with the random-point method on the whole northern sky.

#### The planted fractals.

In the first form all galaxies follow a fractal made as in Section 2, but the holes end at a given diameter. In the second a fraction \(p\) of the galaxies follows a fractal without upper limit. Such a mixture is built from two independent density fields, a homogeneous mock and a fractal, each
scaled to the full number of galaxies; the galaxies are drawn from \(1-p\) times the first plus \(p\) times the second. The fractal part is thus a separate population that does not know the clusters of the rest. Other mixtures could be easier or harder to notice.

#### When a fractal counts as noticed.

We compare slopes in two radial intervals, \(80\) to \(110\) and \(110\) to \(150\) Mpc/\(h\), and in two samples without common galaxies, at redshift \(0.4\) to \(0.6\) and \(0.6\) to \(0.8\). The threshold of each of the four slopes is the value that \(2.5\)% of the homogeneous mocks exceed. A fractal is noticed if
*both* samples exceed their thresholds in the first interval, or both do in the second. Thresholds and results are in Table 4.

|  | \(80\)–\(110\) Mpc/\(h\) | \(110\)–\(150\) Mpc/\(h\) | noticed |  |  |  |  |
| --- | --- | --- | --- | --- | --- | --- | --- |
| galaxies on a fractal | \(z<0.6\) | \(z>0.6\) | \(z<0.6\) | \(z>0.6\) | first | new | rule |
| the galaxies themselves | 0.060 | 0.063 | 0.029 | 0.030 | no | no | no |
| threshold | 0.069 | 0.068 | 0.040 | 0.041 |  |  |  |
| none | 0.060 | 0.059 | 0.034 | 0.034 | 0 | 0 | 0 |
| 5% | 0.076 | 0.074 | 0.047 | 0.047 | 66 | 73 | 4 |
| 10% | 0.124 | 0.124 | 0.088 | 0.088 | 97 | 97 | 21 |
| 20% | 0.281 | 0.280 | 0.215 | 0.229 | 98 | 97 | 76 |
| 40% | 0.542 | 0.551 | 0.461 | 0.514 | 98 | 98 | 98 |
| all, up to 150 Mpc/\(h\) | 0.310 | 0.308 | 0.182 | 0.179 | 100 | – | 100 |
| all, up to 250 Mpc/\(h\) | 0.487 | 0.485 | 0.385 | 0.383 | 100 | – | 100 |
| all, up to 400 Mpc/\(h\) | 0.599 | 0.596 | 0.531 | 0.531 | 100 | – | 100 |

**Table 4.** *In our mixtures a fractal carrying a tenth of the galaxies is almost always noticed. Median slopes of \(100\) mocks of each kind in two radial intervals and two redshift samples, and number of mocks out of \(100\) in which the fractal is noticed. “First”: the mocks whose homogeneous members set the thresholds. “New”: \(100\) further mocks with new density fields, judged by the same thresholds. “Rule”: the blunter criterion of Table 3, an excess of \(0.1\), on the first mocks. In the lower part all galaxies follow a fractal whose largest hole has the given diameter; these were not repeated (–).*

![Figure 5. The galaxies follow the homogeneous mocks down to the threshold and stay below every planted fractal drawn. Slope of the mean density against radius, random-point method, luminous red galaxies at redshift \(0.6\) to \(0.8\) in the whole northern sky. Black lines: medians of the mocks with a fractal. The galaxies cross Howlett et al.'s threshold \(\gamma=0.03\) near \(130\) Mpc/\(h\); the smooth fit behind Table 1 puts the crossing at \(132.8\).](figures/reach.png)

#### What is noticed.

A fractal that ends at \(150\), \(250\) or \(400\) Mpc/\(h\) is noticed in all mocks. A mixture with 10% on a scale-free fractal is noticed in 97 of \(100\) (95% confidence range 91 to 99%). All four slopes of the galaxies lie below their thresholds. These numbers were obtained after the main result, and they have a weakness: the same
\(100\) homogeneous mocks set the thresholds, supplied the count of false alarms, which is therefore low by construction, and lent their density fields to the mixtures. We therefore made \(100\) new mocks of each mixture and \(100\) without a fractal, and kept the thresholds. The 10% mixture is noticed in 97 of \(100\) (91 to 99%), and
0 of the \(100\) mocks without a fractal give a false alarm (95% confidence range 0 to 4%).

A few mocks are missed even when 20% or 40% of the galaxies follow a fractal. The reason is the demand that both samples show it. In all 15 missed mocks with 10% or more, the fractal happens to lie in one of the two redshift ranges only. The slope there is at least \(0.25\) between \(80\) and \(110\) Mpc/\(h\); in the other range both slopes stay below their thresholds. The galaxies show no
excess in either range.

A share of 5% is noticed in 66 of the first and 73 of the new mocks. It is not firmly excluded: it shifts the slope by only \(0.015\), and our mocks are accurate to a few thousandths. A defender could weaken the ordinary clustering to make room for the fractal, so that the counts between \(20\) and \(40\) Mpc/\(h\) stay as observed. For 10% this fails in
39 of the first \(100\) mocks, because more clustering would have to go than they contain, and in the other 61 the fractal is still noticed. For 5% the two cases together make up 71 of \(100\).

These figures hold for the mixtures described here. They are not a limit on every distribution in which a tenth of the galaxies is arranged hierarchically.

This test also shows that our advance rule against homogeneity was blunt. It asked for an excess of \(0.1\) and would have caught the 10% mixture in only 21 of \(100\) cases. That the galaxies did not meet that rule is weak evidence by itself; the exploratory test is the sharper one, but it was not fixed in advance.

# 10. Limits of this work

#### A density that depends only on distance from us is not tested.

Random points with redshifts drawn from the galaxies remove it. Howlett et al. say so themselves: they `‘cannot rule out isotropic but inhomogeneous
universes’'. The full-sphere method does not close the gap. The even comoving density of the luminous red galaxies (Figure 3a) looks like evidence, but it is a design goal: the selection cuts were “tuned so that the comoving number density
of the selected sample is close to constant at \(0.4<z<0.8\)” [8].

#### The mocks are simplified.

They have no small-scale non-linear clustering and no pairs lost to neighbouring fibres. In \(22\) of \(117\) comparisons on the main sample (\(39\) combinations of steps, three ranges) the galaxies
lie outside the 95% range. \(14\) of them belong to radii below \(40\) Mpc/\(h\), and none lies above the range by more than \(0.024\) in slope. The comparisons share the same galaxies, so they are not independent. We have not tested what causes them.

#### Variations.

We repeated the comparison for \(16\) other redshift ranges, sky regions and expansion laws (Table 6, chosen after the main result). For each we compared up to \(11\) slopes: the full-sphere method in luminosity distance in the middle and outer range, and three methods in comoving distance (full spheres with volume, full spheres with random points, random-point method) in the middle range, the outer range and \(80\) to \(110\) Mpc/\(h\). Expansion laws
concern only two of the methods, and some regions hold no spheres of the largest radii. Table 6 shows the outer range only; the file results/selfcheck.md lists every comparison counted here. With the main sample included, \(18\) of \(156\) values lie outside the 95% range, \(10\) above and \(8\) below, the largest excess being \(0.026\). Without the southern strip, for which other mocks are needed,
\(16\) of \(145\) are outside; a homogeneous mock has \(9\) in the median, and 16% of the mocks have as many or more. The random-point slope in the outer range stays between \(0.055\) and \(0.074\) in all of them.

#### One correction after a misfit.

In the deepest bright-galaxy sample of [1] the slope between \(50\) and \(100\) Mpc, \(0.163\), first lay below our homogeneous mocks. We had assumed a constant density and borrowed the clustering strength of another sample. The real density rises by a
factor \(2.11\) over the sample. With measured density and clustering the range is \(0.112\) to \(0.319\). This was done after the misfit was seen. The verdict does not use this sample.

#### Other claims not examined.

Reference [1] also argues from the shape of the distribution of counts (a Gumbel instead of a Gaussian form) and from the decay of its variance. We compared only the size of the scatter: from sphere to sphere it is \(0.425\) in the
galaxies and \(0.446\) in the homogeneous mocks at \(100\) Mpc, \(0.252\) and \(0.245\) at \(200\) Mpc. At \(50\) Mpc the galaxies scatter less than the mocks (\(0.636\) against \(0.785\)).

#### One code base.

All mocks and measurements come from our own programs. A second program without shared code gives \(0.407\), \(0.089\) and \(0.067\) for the three main slopes \(0.413\), \(0.087\) and \(0.068\).

# 11. What each side could object

*“The homogeneous mocks assume the very model our result contradicts.”* Three tests do without it. Unclustered points already fall with \(0.321\); comoving distance and fixed centres remove the decline in the galaxies themselves. The clustering model is needed mainly in the middle range.

*“The comoving slope of \(0.087\) is still not zero.”* It is not, and it should not be. The mean density around *galaxies* approaches its limit slowly because galaxies cluster. Homogeneous mocks give \(0.067\) for the same galaxies and spheres. Between \(110\) and \(150\) Mpc/\(h\) the
random-point slope has dropped to \(0.03\).

*“It is only a unit.”* If the text of [1] is right about the distance, its range is wrong: the largest sphere in comoving distance has a radius of \(156.4\) Mpc/\(h\). If the range is right in Mpc, the distance is the luminosity distance and homogeneous points produce the decline. In neither case does a decline up to \(400\) Mpc/\(h\) remain.

*“The verdict is too timid; the data show homogeneity”*, supporters of [2] could say. The numbers of Section 9 point that way for the fractals we planted, and we report them. They were designed after the result, and the rule set beforehand was not met. We state both.

# 12. Conclusion

1. Both published measurements are reproduced for the bright and the luminous red galaxies; the disagreement is not a counting error (*demonstrated*).
2. The distances in [1] are luminosity distances in Mpc, also for the luminous red galaxies. The largest sphere that fits in comoving distance has a radius of \(156.4\) Mpc/\(h\), not \(400\) (*demonstrated* from the printed numbers; first published for the bright galaxies in [3]).
3. The decline of the density beyond \(200\) Mpc is made by the procedure. Two things act together: density is counted per volume in luminosity distance, and larger spheres fit only around more distant galaxies. Changing either one removes most of the decline, and homogeneous catalogues show it as well (*demonstrated*).
4. The method of [2] and its homogeneity scales for eight bright and red samples *hold up*. The method recognises our fractals although its random points borrow the galaxies' redshifts. Selection effects, which [2] suspects behind the other result, are not its main cause: completeness and weights change the slope by less than \(0.02\), and what we did not vary leaves a slope of only \(0.087\) once the distance is comoving.
5. The luminous red galaxies show no sign of the fractals we planted, down to a share of a tenth of the galaxies (*indicated*: the test was designed after the main result, and it covers two forms of fractal, not all).
6. By the rules fixed in advance, homogeneity itself is not established (*undecided*). Whether the density depends on distance from us alone cannot be decided by either method (*not testable* with these data and methods).

# Data and code availability

All code, results, input values and working files (METHOD.md with the rules fixed in advance, ASSUMPTIONS.md, DISCREPANCIES.md) are at
https://github.com/Calculemus1685/t004-homogeneity-desi. The file code/COMMANDS.md lists the commands that reproduce every number; a script compares each number printed here with the result files. The file code/CHECKSUMS.txt pins the version of the analysis used here: it holds the SHA-256 checksum of every program, result file and working file, and its own SHA-256 checksum is

`bc076c44e8e384650311a107a9c7e89864330a7bec09300a452d6f5b2e1babf4`

The DESI catalogues (versions 1.2 and 1.5, random file 0) were
downloaded on 28 December 2026 from DESI's public mirror and checked against the published checksums. The released measurements of [2] are at https://doi.org/10.5281/zenodo.23027000, their code at
https://github.com/cullanhowlett/homogeneity (commit a004395). Reference [1] offers its code on request; we did not request it and worked from the text, the printed counts and the published figures.

# Appendix A. All combinations of the steps

|  |  |  | middle range | outer range |  |  |  |  |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| dist. | spheres | div. by | galaxies | uncl. | homogeneous | galaxies | uncl. | homogeneous |
| lum. | full | volume\(^{ \mathrm a}\) | 0.274\( \pm \)0.009 | 0.086 | 0.273 [0.248, 0.309] | 0.413\( \pm \)0.027 | 0.321 | 0.376 [0.314, 0.446] |
| lum. | full | L | 0.281\( \pm \)0.009 | 0.095 | 0.282 [0.258, 0.317] | 0.408\( \pm \)0.026 | 0.318 | 0.371 [0.312, 0.444] |
| lum. | full | C | 0.201\( \pm \)0.006 | 0.008 | 0.204 [0.180, 0.231] | 0.106\( \pm \)0.018 | 0.027 | 0.085 [0.037, 0.140] |
| lum. | full | G | 0.193\( \pm \)0.006 | 0.001 | 0.197 [0.174, 0.224] | 0.073\( \pm \)0.018 | 0.000 | 0.059 [0.018, 0.103] |
| lum. | any | volume | 0.310\( \pm \)0.008 | 0.129 | 0.320 [0.303, 0.333] | 0.303\( \pm \)0.013 | 0.244 | 0.299 [0.289, 0.311] |
| lum. | any | L | 0.183\( \pm \)0.006 | 0.002 | 0.193 [0.181, 0.206] | 0.060\( \pm \)0.007 | 0.003 | 0.058 [0.049, 0.070] |
| lum. | any | C | 0.189\( \pm \)0.006 | 0.002 | 0.200 [0.188, 0.213] | 0.060\( \pm \)0.006 | 0.002 | 0.060 [0.050, 0.071] |
| lum. | any | G | 0.189\( \pm \)0.006 | 0.002 | 0.199 [0.187, 0.213] | 0.058\( \pm \)0.006 | 0.000 | 0.059 [0.050, 0.069] |
| com. | full | volume | 0.181\( \pm \)0.005 | \(-\)0.005 | 0.196 [0.179, 0.224] | 0.087\( \pm \)0.015 | 0.003 | 0.067 [0.039, 0.088] |
| com. | full | C | 0.193\( \pm \)0.005 | 0.006 | 0.208 [0.189, 0.233] | 0.089\( \pm \)0.015 | 0.004 | 0.067 [0.042, 0.089] |
| com. | full | G | 0.188\( \pm \)0.005 | 0.001 | 0.203 [0.183, 0.228] | 0.079\( \pm \)0.014 | 0.000 | 0.062 [0.040, 0.085] |
| com. | any | volume | 0.299\( \pm \)0.006 | 0.113 | 0.316 [0.301, 0.335] | 0.268\( \pm \)0.010 | 0.203 | 0.264 [0.255, 0.280] |
| com. | any | C | 0.187\( \pm \)0.005 | 0.002 | 0.206 [0.192, 0.224] | 0.065\( \pm \)0.006 | 0.002 | 0.065 [0.056, 0.077] |
| com. | any | G | 0.188\( \pm \)0.005 | 0.002 | 0.204 [0.191, 0.222] | 0.063\( \pm \)0.006 | 0.000 | 0.062 [0.054, 0.074] |
| com. | any | G\(^{ \mathrm b}\) | 0.207\( \pm \)0.005 | 0.017 | 0.217 [0.204, 0.235] | 0.068\( \pm \)0.006 | 0.003 | 0.065 [0.057, 0.077] |

**Table 5.** *Slopes for the 244,366 luminous red galaxies and all combinations of distance scale, boundary rule and normalisation. Middle range: \(100\) to \(200\) Mpc or \(37.2\) to \(74.3\) Mpc/\(h\). Outer range: \(200\) to \(300\) Mpc or \(72.3\) to \(108.5\) Mpc/\(h\). Unclustered mocks: median. Homogeneous mocks: median and 95% range. Distance: luminosity or comoving. “Divided by”: the volume, or random points spread evenly in luminosity-distance volume (L), evenly in comoving volume (C), or with the redshifts of the galaxies (G). \(^{\mathrm a}\) The method of [1]. \(^{\mathrm b}\) The method of [2]: catalogue redshifts, weights, central galaxy counted. “Any” with “volume” has a decline of its own, because spheres stick out of the survey (Section 5).*

# Appendix B. Other regions, redshift ranges and expansion laws

|  | full spheres, luminosity dist. | full spheres, comoving | random-point method |  |  |  |
| --- | --- | --- | --- | --- | --- | --- |
| variation | galaxies | mocks | galaxies | mocks | galaxies | mocks |
| main sample, 0.4–0.8 | 0.413 | 0.377 [0.315, 0.446] | 0.087 | 0.067 [0.036, 0.089] | 0.068 | 0.066 [0.057, 0.078] |
| redshift 0.4–0.7 | 0.439\(^*\) | 0.346 [0.268, 0.421] | 0.081 | 0.050 [0.007, 0.093] | 0.070 | 0.066 [0.056, 0.078] |
| redshift 0.5–0.8 | 0.302 | 0.277 [0.207, 0.355] | 0.074 | 0.068 [0.044, 0.091] | 0.069 | 0.066 [0.056, 0.076] |
| redshift 0.4–0.6 | –\(^{\mathrm{c}}\) |  | 0.150\(^*\) | 0.076 [0.013, 0.124] | 0.071 | 0.066 [0.053, 0.080] |
| redshift 0.6–0.8 | 0.105 | 0.111 [0.071, 0.149] | 0.064 | 0.067 [0.039, 0.099] | 0.069 | 0.067 [0.054, 0.079] |
| western half | 0.425 | 0.371 [0.288, 0.450] | 0.109\(^*\) | 0.060 [0.026, 0.103] | 0.061 | 0.066 [0.053, 0.084] |
| eastern half | 0.397 | 0.373 [0.279, 0.479] | 0.069 | 0.069 [0.031, 0.122] | 0.073 | 0.066 [0.054, 0.077] |
| southern half | –\(^{\mathrm{c}}\) |  | –\(^{\mathrm{c}}\) |  | 0.069 | 0.068 [0.058, 0.080] |
| northern half | –\(^{\mathrm{c}}\) |  | –\(^{\mathrm{c}}\) |  | 0.074 | 0.067 [0.056, 0.080] |
| region R3 of [1] | 0.438 | 0.396 [0.218, 0.669] | 0.127 | 0.106 [\(-\)0.003, 0.204] | 0.063 | 0.065 [0.052, 0.082] |
| region R7 of [1] | 0.225 | 0.429 [0.158, 0.735] | 0.130 | 0.111 [\(-\)0.052, 0.341] | 0.055 | 0.069 [0.046, 0.099] |
| strip, decl. 30–40 | 0.356 | 0.404 [0.324, 0.495] | 0.063 | 0.086 [0.044, 0.141] | 0.064 | 0.068 [0.056, 0.081] |
| southern strip | 0.605 | 0.538 [0.459, 0.631] | 0.206 | 0.212 [0.170, 0.253] | 0.072 | 0.075 [0.064, 0.088] |
| matter density 0.15 | –\(^{\mathrm{d}}\) |  | 0.127 | 0.103 [0.067, 0.134] | 0.068 | 0.065 [0.055, 0.075] |
| matter density 0.5 | –\(^{\mathrm{d}}\) |  | 0.068 | 0.052 [0.024, 0.071] | 0.069 | 0.065 [0.055, 0.077] |
| matter density 1 | –\(^{\mathrm{d}}\) |  | 0.054 | 0.042 [0.023, 0.062] | 0.069 | 0.068 [0.058, 0.079] |
| distance \(=cz/H_0\) | –\(^{\mathrm{d}}\) |  | 0.220 | 0.191 [0.145, 0.230] | 0.067 | 0.063 [0.056, 0.075] |

**Table 6.** *Slopes in the outer range for \(16\) variations of the main sample, each compared with homogeneous mocks cut in the same way (median and 95% range). \(^*\) Outside the range. The mocks of the main sample differ from Table 5 in the last digit, because their central galaxies were drawn anew. \(^{\mathrm c}\) No value: too few or no spheres of the largest radius fit into the region. \(^{\mathrm d}\) Not computed: these rows vary the expansion law of the comoving distance only. The southern strip and the one at declination \(30\) to \(40\) are patchily covered, which raises slopes divided by volume; the mocks carry the same patches. The law \(cz/H_0\) is not a comoving distance, and the full-sphere slope rises for the reason given in Section 6.*

# Closing note

Results in science are never final. The findings reported here depend on the data,
methods and sources available at the date of this paper. Further investigation,
independent repetition and criticism are welcome.

# References

1. F. Sylos Labini and T. Antal, *Large-scale galaxy correlations from the DESI First Data Release*, Astron. Astrophys. **707** (2026) A254. `doi:10.1051/0004-6361/202558271`; `arXiv:2511.21585`. Read in arXiv version 2, which the authors describe as the accepted one; the journal's version was not compared.
2. C. Howlett et al., *The scale of homogeneity in DESI Data Release 1* (2026). `arXiv:2610.38083`, version 1.
3. T. Sawala, *The local galaxy distribution does not violate the cosmological principle*, Astrophys. J. Lett. **1007** (2026) L22. `doi:10.3847/2041-8213/ae908f`; `arXiv:2607.01172`, version 3.
4. F. Sylos Labini and M. Galoppo, *Detection of anisotropic cosmic structures on a gigaparsec scale*, Nature **655** (2026) 327. `doi:10.1038/s41586-026-10702-5`. Not openly accessible to us, not read; described here as in [3]. No number rests on it.
5. Retraction note to [4], `doi:10.1038/s41586-026-11388-5‘. Known to us only from the publisher’s entry in the Crossref register (https://api.crossref.org/works/10.1038/s41586-026-10702-5, read on 29 December 2026); the note itself was not accessible and was not read.
6. DESI Collaboration, *Data Release 1 of the Dark Energy Spectroscopic Instrument* (2025). `arXiv:2503.14745`. Named as the source of the catalogues; no number is taken from the paper.
7. D. J. Eisenstein and W. Hu, *Baryonic features in the matter transfer function*, `arXiv:astro-ph/9709112`.
8. R. Zhou et al., *Target selection and validation of DESI luminous red galaxies*, `arXiv:2208.08515`.

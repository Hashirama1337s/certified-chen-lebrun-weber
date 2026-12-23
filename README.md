# A certified approximation of the Chen-LeBrun-Weber Einstein metric

**The Chen-LeBrun-Weber metric, a solution of Einstein's equations known since 2008 only as an existence theorem, now has an explicit computed version and a proof that the true metric lies within about 5.5 parts in 100 million of it (conditional on cited results).**

![A metric with an address: Since 2008 we knew only that this space exists. Now it is located. 5.5 in 100 million, distance to our computed copy (conditional).](brand/header.svg)

[![DOI 10.5281/zenodo.24188065](brand/doi.svg)](https://doi.org/10.5281/zenodo.24188065) ![Licence: text and data CC BY 4.0, code MIT](brand/licence.svg) [![Moki & Julio lab map](brand/lab.svg)](https://github.com/Hashirama1337s)

Moki & Julio · 2026 · version 1.0.1

**Read** [paper.md](paper.md) · **PDF** [paper.pdf](paper.pdf) · **Re-run** [code/RUN.md](code/RUN.md) (the final certificate and the assembly, seconds) ·
**Check** [data/SHA256SUMS-PROD-met6.txt](data/SHA256SUMS-PROD-met6.txt) and [MANIFEST.sha256](MANIFEST.sha256)

## In plain words

**The question.** Some shapes of space solve Einstein's equations exactly. The Chen-LeBrun-Weber metric is one: a curved four-dimensional space proved to exist in 2008. Nobody can write it down. Can we say, with proof, where it is?

**The analogy.** Hang a picture frame by eye and check it with a spirit level. The bubble sits a hair off centre. If you also know that the bubble moves steadily as the frame tilts, that small offset tells you how far from level you are. Our computed shape is the frame, and the true one is "level".

**The surprise.** You do not have to chase the shape directly. It is a stretched version of a simpler one, which a single function on a pentagon describes. Pin down the function, then stretch.

**What nobody knew.** As far as our dated search found, nobody had certified this metric. Similar spaces had been certified before, and our closing step follows Buttsworth, Hadden, Heyes, Platt and Wiseman (2026).

**Where we are.** Everywhere, the true shape lies within about 5.5 parts in 100 million of our computed one. The proof leans on cited results, one of them a preprint. Of 30 sealed tests, 13 held, 16 failed and 1 was void. Not yet reviewed by a human expert.

**Why it matters.** A shape known only through "it exists" now has an address anyone can check. The next question about it, how many ways it can slide downhill, needs exactly that.

**Magic-trick line.** Nobody can write this space down, and we can still tell you where it is.

**Ceiling line.** The result is conditional on the cited work, and the count of downhill directions is still open.

<details>
<summary><b>The longer story: credits, exact numbers and every miss</b></summary>

**The question.** Some shapes of space solve Einstein's equations exactly. The **Chen-LeBrun-Weber (CLW) metric** is
one: a curved four-dimensional space with no time direction and a built-in curvature constant Λ. Its existence was
proved in 2008, but nobody can write it down. Can we say, with proof, where it is?

**The analogy.** A spirit level on a picture frame. You hang the frame by eye and the bubble sits a hair off centre.
The offset alone is not enough: you also need to know that the bubble moves steadily with the tilt, never jumping.
Offset plus steadiness tells you how far the frame is from level. Our computed shape is the frame, how badly it misses
its equation is the offset, and the true CLW metric is "level". Where the picture breaks: the offset is checked all
over a four-dimensional space, patch by patch, and the steadiness is proved, not assumed: one number, x, must stay
below 1 (it is 0.18).

**The surprise.** You do not have to chase CLW directly. Chen, LeBrun and Weber built it as a point-by-point rescaling
of a simpler kind of shape (an extremal Kähler metric), described by one function on a pentagon. So we pin down that
function, then rescale. Bunch and Donaldson, and later Hall and Murphy, computed these shapes numerically, without proof.

**What nobody knew.** As far as our dated search found (arXiv and Zenodo, to 12 November 2026), nobody had certified
CLW itself; other Einstein metrics with no formula have been (for example a Kähler-Einstein metric on dP3), and our
closing step (a contraction argument) follows Buttsworth, Hadden, Heyes, Platt and Wiseman (2026).

**Where we are.** At every point, the true CLW metric lies within a factor 1 ± 5.504 × 10⁻⁸ of our rescaled computed
one: about 5.5 parts in 100 million. It follows that below 2Λ the space has exactly one vibration mode of the simplest
(scalar) kind. The proof is conditional on cited results, one a preprint (the step that names the metric as CLW).
Every test was sealed (prediction and pass bar hashed) before its run: of 30 settled seals, 13 held, 16 FAILED and 1
was VOID. The misses include the first full assembly (MET4), which did not close: x came out at 1.246, above 1, because
one far-corner bound was loose; the refined recomputation (MET5) closed at x = 0.177, disclosed as a calibrated
recomputation with some checks run before its seal. Two attempts at the harder tensor count did not close either. Checked by the lab's own
referee seats, not peer reviewed; full limits below.

**Why it matters.** A shape known only through an existence theorem now has an address anyone can check, the input
the next open question needs: how many "downhill" directions CLW has.

**Magic-trick line.** A space nobody can write down now has a checkable address: an explicit computed stand-in, plus a proof
that the true shape sits within about 5.5 parts in 100 million of it, everywhere.

**Ceiling line.** Conditional on cited results (one a preprint); the scalar vibration count is settled, but the count
of downhill directions, and any hidden symmetry of free fall, remain open.

</details>

If you want to build on this, re-check the final certificate and assembly in seconds ([code/RUN.md](code/RUN.md),
step 1); the assembly ends with `GATES: 18/18 pass.  VERDICT: ALL GATES HOLD`.

![A pentagon divided into 80 patches, each coloured by a certified bound on how far the computed metric misses its equation; every patch is below 3.81 × 10⁻¹⁷](figures/checked-patch-by-patch.svg)

*The computed metric, checked patch by patch. The space is drawn as a pentagon: each inside point stands for a doughnut surface (2-torus) of points in the 4-dimensional space, so covering the pentagon covers the whole space. The proof splits it into 80 patches; each colour is a certified upper bound on how far the scalar curvature of the computed metric misses the value its equation demands (log scale, lighter = larger). Every patch is below 3.81 × 10⁻¹⁷. From such bounds the proof concludes that the true CLW Einstein metric lies within a factor 1 ± 5.504 × 10⁻⁸ of the rescaled computed one at every point (conditional on the cited results, one of them a preprint).*

## At a glance

- **Certified location.** An explicit polynomial symplectic potential (the Guillemin potential plus a degree-84 correction)
  for the extremal Kähler metric conformal to the Chen-LeBrun-Weber (CLW) Einstein metric on $`\mathbb{CP}^2\#2\overline{\mathbb{CP}^2}`$.
  The true extremal metric lies within $`\|\psi\|_{H^6}\le 7.568\times10^{-10}`$ of it, for every class in the $`a^*`$ ball.
- **Pointwise.** At the critical class, the CLW metric $`h`$ and the rescaled approximant satisfy
  $`(1-d_h)\tilde h\le h\le(1+d_h)\tilde h`$ with $`d_h\le5.504\times10^{-8}`$.
- **Scalar gap (corollary).** Exactly one scalar Laplace eigenvalue in $`(0,2\Lambda)`$:
  $`\lambda_1/\Lambda\le1.948367728`$ and $`\lambda_2/\Lambda\ge2.089704146`$.
- **How.** A Newton-Kantorovich (contraction-mapping) argument for the fourth-order Abreu equation, closed with interval
  (Arb) arithmetic over the whole closed pentagon: $`x=0.177254749606<1`$, 18/18 gates.
- **Conditions.** Computer-assisted, and conditional on the cited inputs listed in Section 7 of the paper. The step that
  names the metric as CLW uses a preprint (Li-Sun). (Correction 2026-11-17: the boundary-condition step formerly listed as
  not fully sourced is sourced; see paper.md Section 7, item 5.)
- **Not new.** The existence of the CLW metric (Chen, LeBrun and Weber, 2008). New: the certified location, the method, and the
  eigenvalue count.
- **Honesty.** Every test was sealed before its run: 30 settled seals, 13 HOLD, 16 FAILED, 1 VOID.

![Two bars against the line x = 1: the certificate at x = 0.1773 passes; a deliberately broken null control at x = 1.7748 fails](figures/the-deciding-test.svg)

*The test that decides the proof. The Newton-Kantorovich argument closes only if one number, x, is below 1. With the certified inputs, x = 0.1773 (pass; 18 of 18 gates hold). In the null control, one input is deliberately raised above its budget (sampled inputs, a dry run): x = 1.7748, and the proof correctly refuses to close.*

![Scorecard of every settled sealed test](scorecard.svg)

## What we do not claim

- The existence of the CLW metric is not new (Chen, LeBrun and Weber, 2008). New: the certified location, the method, and the eigenvalue count.
- The proof is computer-assisted and conditional on the cited inputs listed in Section 7 of the paper.
- The step that names the metric as CLW uses a preprint (Li-Sun). (Correction 2026-11-17: the boundary-condition step formerly listed as not fully sourced is sourced; see paper.md Section 7, item 5.)
- Of 30 settled sealed tests, 16 FAILED and 1 was VOID; all are in the scorecard.
- Review status: the referee reports are internal checks by the lab's own AI-assisted seats, not external peer review.
- Not the first certified non-explicit Einstein metric: others exist (for example the Kähler-Einstein metric on dP3,
  arXiv:2609.32655); see paper.md, Section 2.

## Reproduce and reuse

Commands, expected outputs and run times: [code/RUN.md](code/RUN.md) (the final certificate and the assembly take seconds). Hashes: [data/SHA256SUMS-PROD-met6.txt](data/SHA256SUMS-PROD-met6.txt) and [MANIFEST.sha256](MANIFEST.sha256).

### What is in this repository

- `paper.md`: the paper. `CLAIMS.md`: the source file and line of every number in it. `PRIOR-ART-CERT.md`: the prior-art search.
- `data/`: the certificate (`cert_refined_a1.json`), the assembly result (`result_refined_a1.json`) and its log, the null
  certificate that must fail, the 160 frozen production files (`prodA3/`, `prodB1/`), hash lists, and the BAR-CTRL1
  containment-control counts (`ctrl1/`).
- `code/`: the production, certificate, assembly and control scripts, in the lab's folder layout (`seatE/`, `seatR/`,
  `seatG45/`, `seatB2/`, `seatX/`, `controls/`), with `RUN.md` and `PATCHES.md`.
- `chips/`, `brand/`, `scorecard.svg`: the verdict chips, badges and scorecard.
- `figures/`: the two README figures and `make_figures.py`, which redraws them from shipped files (`CAPTIONS.md`: captions and sources).

## Open doors

What this work leaves open, and what we noticed along the way but did not follow up, for anyone who wants to take the next step.

- **How many downhill directions does the CLW metric have.** As a critical point of the Einstein-Hilbert action, the CLW
  metric has "downhill" directions (negative modes, counted among traceless, divergence-free deformations). Biquard and
  Ozuch (2023) proved there is at least one, Nifa (2026) gives explicit bounds that imply at least two, and numerical work
  by D. Z. Liu (2026) finds exactly two. We found no proof that there are at most two. *Status:* open as far as our dated
  search found (17 November 2026; arXiv, Zenodo, web search and the citers of the key papers: only lower bounds).
  *Start here:* the certified location of the metric in this repository is the input such a count needs; our scalar
  count (paper.md, Section 5) shows the method for scalars; our two attempts at the tensor count did not close and say
  why (paper.md, Appendix A, rows TT0 and TT1P). *Ceiling:* the exact number of downhill directions of a metric that has
  no formula.
- **Hidden symmetry, or chaos.** Some special metrics (Kerr, for example) carry a hidden conserved quantity for free fall,
  a quadratic Killing tensor. On our approximate metric we certified exactly four at two test points, the four that the
  visible symmetries already give (Appendix A, row GEO2). A numerical run on the same approximate metric found most
  sampled free-fall paths chaotic (93.75%), in a test scored FAILED as sealed because a control clause missed (Appendix A,
  row GEO1). Neither is proved for the true metric: carrying the Killing-tensor count over needs a certificate about
  2.5 × 10^5 times tighter, plus control of higher derivatives than the three we have. *Status:* open as far as our dated
  search found (17 November 2026; arXiv, Zenodo and citer lists: no Killing-tensor or chaos statement for this metric).
  *Start here:* paper.md Section 8 (what the transfer needs) and the certificate files in `data/`. *Ceiling:* a proof
  that the geodesics of a non-explicit Einstein metric have, or lack, a hidden symmetry.

## How to cite

```
Moki & Julio (2026). A certified approximation of the Chen-LeBrun-Weber Einstein metric. Version 1.0.1. Zenodo. https://doi.org/10.5281/zenodo.24188065
```

The DOI always resolves to the newest archived version. Version 1.0.1 is 10.5281/zenodo.24318618; version 1.0 is 10.5281/zenodo.24188066. Machine-readable: [CITATION.cff](CITATION.cff).
Text and data: CC BY 4.0 (`LICENSE`). Code in `code/`: MIT (`LICENSE-CODE`).

v1.0.1: adds Open doors and figures; correction dated 2026-11-17 (a boundary-condition caveat withdrawn, see Section 7 item 5); no change to the certified results.

## Related projects

- [certified-page-instanton](https://github.com/Hashirama1337s/certified-page-instanton): the sibling instanton on CP^2 # -CP^2 (Page 1978) has exactly one unstable direction, proved with two replayable certificates (DOI 10.5281/zenodo.24638248); the same count for this metric stays open.
- [certified-evans-coleman](https://github.com/Hashirama1337s/certified-evans-coleman): a certified Evans-Coleman critical solution of radiation collapse, with exactly one growing spherical mode
- [certified-bowen-york-spin](https://github.com/Hashirama1337s/certified-bowen-york-spin): certified spin, mass and horizons of the Bowen-York spinning black-hole family
- [certified-kummer-k3](https://github.com/Hashirama1337s/certified-kummer-k3): a computer-certified closeness bound for the Ricci-flat metric on a Kummer K3 surface, for every bubble size up to 0.03
- [large-d-gregory-laflamme](https://github.com/Hashirama1337s/large-d-gregory-laflamme): the Gregory-Laflamme threshold of a black string as an exact large-dimension series
- [airy-edge-hydrodynamics](https://github.com/Hashirama1337s/airy-edge-hydrodynamics): where the fluid series of a holographic plasma stops working, followed to large dimension
- All projects: [the Moki & Julio lab map](https://github.com/Hashirama1337s)

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*

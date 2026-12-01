# Next sense: taste

*Data and literature check, December 2026. Recommendation: go to taste next, using DANDI 002009.*

## What is available

The whole DANDI catalogue was scanned for gustatory, olfactory and insular data with `neurocodes.data.dandi.search_dandisets`. That search covered dataset metadata only: about 1,000 of the roughly 1,300 dandisets have it.

| Sense | Best candidate | What it contains | Fit |
|---|---|---|---|
| **Taste** | **DANDI 002009**, *Locus coeruleus activation transforms cortical taste representations* (Sciolino, Fan, To; CC-BY-4.0) | 62 NWB files, 1.3 GB in total. Miniscope calcium imaging of mouse gustatory cortex during intraoral tastant delivery. The activity is trial-aligned and noise-normalised: an array of time × trial × neuron, with ΔF/noise traces from CNMF-E, from −5 s to +10 s around delivery at 10 Hz. Trial metadata labels the tastant. In the palatability sessions there are ~100 neurons, 4 tastants (sucrose, NaCl, citric acid, quinine) and 24 trials each, half of them with LC optogenetic stimulation. Other sessions use a sucrose–NaCl mixture series or a sucrose concentration series. | Very good. The stimulus space is small, discrete and labelled, every session has the same structure, and the files are small. |
| Smell | DANDI 000785, *Projection-specific routing of odor information in the olfactory cortex* (Fleischmann lab) | 61 NWB files, 7 GB. Two-photon calcium imaging in piriform cortex, with passive odors and a go/no-go task. | Good alternative. Calcium, odor panels. |
| Smell | DANDI 000167, two-photon piriform cortex during passive odor presentation | 5 NWB files, 1 GB. | Small; good for a first look. |
| Taste, spikes | Katz lab (Brandeis) and Fontanini lab gustatory-cortex ensembles | Spiking data from awake rats and mice, 4 basic tastes. | **Not found on DANDI.** Would need to be requested or found elsewhere. |

None of the DANDI taste or smell candidates is spike-sorted electrophysiology. They are calcium imaging. The pipeline already handles this: `binarize_rates` thresholds any non-negative activity trace against its own peak. For ΔF/noise traces an absolute threshold, for example 2 to 3 noise SDs, is also natural. That would be a one-function addition.

## Why taste is a good next step

- **The stimulus space is a finite set**, here 4 tastants. The receptive field of a neuron is then *the set of tastes it responds to*, and the "true" code can be measured directly from trial-averaged responses. That is exactly the role place fields play in the place-cell validation. So the same check carries over: infer relations from single-trial co-activity, then compare them with the relations implied by the measured tuning.
- **There is a clear biological hypothesis to test.** Gustatory cortex neurons are broadly tuned: about 66% of mouse GC neurons respond to 3–4 tastes (Levitan et al. 2019, [doi:10.1152/jn.00357.2019](https://doi.org/10.1152/jn.00357.2019)). Responses move from coding taste *identity* to coding *palatability* about 0.5 s after delivery (same paper; Lin et al. 2021, [doi:10.7554/eLife.65766](https://doi.org/10.7554/eLife.65766)). Reviews argue for a hedonic rather than taste-quality organisation (Staszko et al. 2020, [doi:10.1177/1535370220909096](https://doi.org/10.1177/1535370220909096)). In code terms, a palatability organisation predicts relations that separate sucrose from the aversive tastes (citric acid, quinine) more cleanly in the late epoch than in the early epoch. Relations of the form "every neuron active for quinine is also active for citric acid" are one such example. These are concrete predictions for the canonical form.
- **There is a within-dataset manipulation.** Trials with LC stimulation can be compared with trials without it, using the same neurons.
- **It looks open.** A quick search (OpenAlex; PubMed via the PubMed connector) found no neural-ideal or receptive-field-code analysis of taste data. That is a bounded search and not a novelty claim.

## Proposed first steps (one student project)

1. Add a loader for 002009's `trial_aligned_calcium_activity` and `trial_metadata`, giving a time × trial × neuron array plus tastant labels.
2. Measure "taste fields": neuron *i* responds to taste *t* if its mean response over 0–2 s exceeds baseline (−2 to 0 s) by a permutation test across trials. The truth code is the set of response patterns over the 4 tastes.
3. Single-trial code: binarise each trial's response window, then run `significant_relations` and compare with the truth code exactly as in `compare_relations`.
4. Do this separately for the early epoch (0–0.5 s) and the late epoch (0.5–2 s). Ask whether the canonical form changes from identity-like to palatability-like.
5. Compare LC-stimulation trials with control trials.

One caution: with only 4 stimuli, the "stimulus space" is 4 points, so questions about convexity and embedding dimension are degenerate. The interesting structure is the intersection pattern of the neurons' taste sets, and how it changes over time and under stimulation. The concentration and mixture sessions give a 1-parameter stimulus space (sucrose concentration, or the sucrose–NaCl ratio). There, convexity on a line, meaning interval receptive fields, is a meaningful test and parallels the linear-track place cells.

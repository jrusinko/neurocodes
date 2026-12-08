# Canonical definitions and notation

One line per object, with the note that defines it exactly. When a note and this file differ, the note wins and this file is corrected. Do not restate a definition in a new note: link it here or to the defining note. Use `python scripts/peek.py section <note> "<heading>"` to read only the defining section.

## Codes and the neural ideal

| Symbol / term | Meaning | Defined in |
|---|---|---|
| $[n]$, $U_i$, $\mu$, $a_i=\mu(U_i)$ | Neurons, receptive fields in stimulus space $X$, occupancy measure, field mass | `docs/theory/statistical-canonical-form.md` §0 |
| atom $A_w$, code $\mathcal C$ | Region where exactly the cells in $w$ have fields; the code is the set of $w$ with $\mu(A_w)>0$ (measure-zero atoms ignored) | same, §0 |
| $f_{\sigma,\tau}$ | Pseudo-monomial $x_\sigma\prod_{j\in\tau}(1-x_j)$; degree $\lvert\sigma\rvert+\lvert\tau\rvert$ | same, §0 |
| RF relation types | Type 1: $\tau=\emptyset$ ($U_\sigma=\emptyset$, disjointness). Type 2: $\sigma,\tau\ne\emptyset$ ($U_\sigma\subseteq\bigcup_\tau U_j$, containment). Type 3: $\sigma=\emptyset$; vacuous when the silent word occurs (Remark 0.2), so `include_type3=False` | same, §0 |
| $J_{\mathcal C}$, $CF$ | Neural ideal and its canonical form (minimal pseudo-monomials in $J_{\mathcal C}$); Curto–Itskov–Veliz-Cuba–Youngs 2013 | same, §0 (cited) |
| mandatory codeword, local obstruction | A face of the code's simplicial complex whose link is not contractible must be a codeword of any convex realisation (such faces are intersections of facets); a local obstruction is a mandatory face missing from the code | `docs/theory/margin-certificates.md`; Curto et al. 2017 (cited) |
| interval code | Realisable by intervals on a line (consecutive-ones property); circle version via Tucker | `docs/theory/interval-codes.md` P1 |
| co-activity complex, Leray number | Simplicial complex of co-active sets with a facet baseline; $d$-Leray bounds the embedding dimension | `docs/theory/embedding-dimension.md` |

## Notions of dimension

Never write a bare "dimension" where two notions could be meant; use one of these names (full table DN1–DN23, relations DR1–DR27, worked examples: `docs/theory/dimension-notions.md`).

| Name | Meaning | Defined in |
|---|---|---|
| number of neurons $n$ | ambient dimension of $\{0,1\}^n$ | `dimension-notions.md` DN1 |
| simplicial dimension | $\dim\Delta(\mathcal C)$ = largest codeword size − 1 (`EstimatedComplex.dimension`) | same, DN3 |
| variety dimension; irreducible / connected components | of $V_K(J_{\mathcal C})$: 0 and $\lvert\mathcal C\rvert$ points over $\mathbb F_2$; over $\mathbb R,\mathbb C$ the largest subcube in $\mathcal C$, the maximal subcubes, the Hamming-graph components (Proposition V) | same, DN4–DN7 |
| Boolean independence number (VC dimension); Boolean rank (channel count); linear rank | most Boolean-independent fields; fewest generators whose unions give every codeword; rank of codewords as vectors | same, DN8–DN10 |
| convex embedding dimension $\mathrm{odim}$ ("embedding dimension") | least $d$ with convex open fields in $\mathbb R^d$; always this, never the intrinsic dimension | same, DN13; framing note §1 |
| Leray number $L(\Delta)$ (Curto–Vera's "Leray dimension"); witness bound | lower bound for $\mathrm{odim}$; its noisy, held-out-confirmed estimate (the report's "dimension bound") | same, DN14, DN20 |
| intrinsic dimension; local dimension | dimension of the covered stimulus region as a manifold; largest Leray number of a vertex link, which estimates it (T2) | `intrinsic-dimension.md` §1 |
| map dimension; population-state dimension; projective dimension | intrinsic dimension of a perceptual space (W10); dimension of the cloud of population vectors; length of a free resolution (W9, not a space) | `dimension-notions.md` DN21–DN23 |

## Noise model and test statistics

| Symbol / term | Meaning | Defined in |
|---|---|---|
| M1 | Bins i.i.d.; given the stimulus, cells fire independently with probability $s_i(x)$ | `statistical-canonical-form.md` §0 |
| $\varepsilon_i$, $\delta_i$ | False-positive rate outside the field, dropout (false-negative) rate inside it (bit-flip noise) | same, §0 |
| $p_i$, $q_f$, $\pi_f$ | Probability cell $i$ is active; violation probability of $f$; its value under independent firing | same, §0 |
| $\kappa_f=q_f/\pi_f$, $\hat\kappa=O_f/\hat E_f$ | Violation ratio (0 for an exact noise-free relation, 1 under independence) and its estimate | same, §0 |
| $r$, $\alpha$ | `max_ratio` (default 0.3) and the tail level (default $10^{-3}$); accept iff $\hat E_f>0$, $O_f\le r\hat E_f$, p-value $\le\alpha$ | same, §0; `pipeline.DEFAULTS` |
| SCF | Statistical canonical form: the minimal accepted relations up to degree $D$ (`max_degree`, default 3) | same, §1 |
| barrier | Containment is lost by the plain test when $\delta_j\ge r(1-p_j)$ (≈ 28% at $r=0.3$) | same, Corollary 3.1 |
| $\tilde\kappa_{ij}=(c_{ij}-\delta_j)/(1-\delta_j-p_j)$ | W2's dropout-corrected ratio; equals the fields' noise-free ratio | `docs/theory/dropout-containment.md` (1.1), D1 |
| episode, thinning spacing $s$, $n_{\text{eff}}$ | Runs of consecutive violating bins; keep every $s$-th bin (default: largest autocorrelation time at $\rho_0=0.1$); effective sample size | `docs/theory/calibration.md` §2 |
| facet baseline | For degree ≥ 3, the expected count if one factor fires independently of the rest; p-value is the maximum over factors | `calibration.md` §2a, T14, P16 |
| $\theta$, $c_f(\theta)$, $\theta^*_\sigma$ | Activity threshold; canonical margin (positive exactly where $f\in CF$ at $\theta$); critical threshold of a Type-1 relation | `docs/theory/persistent-canonical-form.md` D1, §1 |
| $\bar m$, noise floor | Certificate level: an obstruction is real unless the true code has an atom of mass ≤ $\bar m$; floor = $\max_iq_i/\kappa_i$ over the patterns behind $\bar m$, ≈ $\delta\mu+\varepsilon\mu(\emptyset)/(1-\delta)$ for a one-cell obstruction (not $\delta\mu/(1-\delta)$, refuted 4 Dec 2026) | `margin-certificates.md` Theorem D, §5 |

## Data conventions

- Place cells: DANDI 000044 (CA1, 1.6 m linear track; directions "in"/"out" analysed separately unless "both"), DANDI 001958 (same cells across a day), DANDI 000552 (open field). Taste: DANDI 002009 (palatability, mixture and concentration sessions). Data are streamed from the public S3 manifests (`neurocodes.data.dandi`); the DANDI API host is blocked from cloud sessions.
- Laps and trials are segments; bins never cross a segment boundary.
- A results page names the dataset, sessions, test, null and parameters for every number it gives.

## Status vocabulary

Claim labels: see `research/EVIDENCE.md`. Plan checkboxes: `[x]` merged, `[ ]` open; "in review" means an open PR.

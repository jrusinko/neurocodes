# Chapter 12. References: the works this project builds on

*Sources: [`../references.bib`](../references.bib) (the bibliography, one BibTeX entry per work or dataset) and [`../references_check.py`](../references_check.py) (its checker). Every work cited anywhere in the repository on 4 December 2026 is here: theory notes, results pages, the data surveys, the plan, the article and the chapters. Labels as in the [manuscript README](../README.md#status-labels).*

This chapter is the project's annotated bibliography. For each work it gives the reference with a link to the original, a short account of the main results, and how the work connects to this project. It also explains how references are recorded and checked, because a cited theorem is only as good as the match between what the source proves and what we use.

*Worked examples: [`worked_examples.py`](worked_examples.py) `12`; illustrations, not results.*

## 12.0 Definitions

- **Work.** A published or deposited item that the project relies on or mentions: an article, book, thesis, preprint, or dataset. A dataset counts as a work: it has authors, a version and a persistent identifier.
- **Bibliographic record (entry).** The description of one work in [`references.bib`](../references.bib): its type (`@article`, `@book`, `@incollection`, `@inproceedings`, `@phdthesis`, `@misc`), authors, title, year, venue and identifiers. **Definition 12.2 (required fields).** An `@article` needs author, title, journal and year; a `@book` author, title, publisher, year; an `@incollection` or `@inproceedings` author, title, booktitle, year; a `@phdthesis` author, title, school, year; a `@misc` (preprints, theses without a school record, datasets) author, title, year, howpublished.
- **Citation key.** The entry's name, lower-case letters and digits, built as first author's surname + year + one word of the title (`curto2013neural`). Datasets use the archive and number (`dandi000044`).
- **In-text citation.** A pointer from prose to an entry. In the manuscript it is written `[@key]`, or `[@key1; @key2]`, the Pandoc form, so the article can later be typeset with any BibTeX style. Older notes cite by author and year ("Curto et al. 2013"); the checker's `--scan` mode matches those to entries.
- **Persistent identifier.** A name that resolves to the work for as long as the archive exists. **DOI** (Digital Object Identifier): `10.` + registrant + `/` + suffix, resolved at `https://doi.org/`. **arXiv identifier**: `YYMM.NNNNN`, resolved at `https://arxiv.org/abs/`. **DANDI identifier**: a six-digit dandiset number, with a DOI per published version (`10.48324/dandi.000044/0.261106.0236`); the version matters because a dandiset can change.
- **Definition 12.4 (verification status, `x-status`).** *Verified*: the work was found in an authoritative record (OpenAlex, the DANDI API, Figshare) and its authors, title, year and venue or identifier agree with the entry. *Partial*: the work was found, but some detail could not be confirmed or the match is probable rather than certain (the entry's `x-note` says which). *Unverified*: no record was found; the details are those the repository gives, or general knowledge, and must be checked before submission. Verification is about the *record*. It says nothing about whether the work's theorems are correct or apply here.
- **Definition 12.5 (reading depth, `x-read`).** How much of the work the project actually read, as recorded in the notes: *full*, *partial* (named sections), *statement* (the exact statement used, with its hypotheses), *abstract*, *title*, *secondary* (known through another source, such as a survey or nLab), or *not-recorded*. Reading depth limits what a citation can support: a result read only in its abstract cannot carry a proof step.
- **Cited claim.** A row of the [claim register](../claims.md) with evidence tier *cited* (see `research/EVIDENCE.md`). A cited claim needs the exact theorem (number and version) and a check that its hypotheses hold where the project applies it. A **hypothesis check** compares each hypothesis of the source theorem with the setting it is used in: open or closed sets, dimension, independence of bins, every point observed or finitely many.
- **Discrepancy.** A difference between the repository's description of a work and the record found: a different year, a journal version where only a preprint was cited, an unconfirmed attribution. Discrepancies are recorded in `x-note` and listed in §12.9; they are not silently corrected in other workstreams' notes.

## 12.1 How the reference system works

**Files.** [`references.bib`](../references.bib) holds one entry per work, with the standard BibTeX fields plus four project fields: `x-status` (Definition 12.4), `x-checked` (where and when the record was checked, for example an OpenAlex work id), `x-read` (Definition 12.5) and `x-topic` (the section of this chapter), and an optional `x-note`. BibTeX ignores fields it does not know, so the file works unchanged with LaTeX. This chapter holds the human-readable part: one entry per key, marked `<a id="key"></a>`, with a summary and the connection to the project.

**The checker.** `python docs/manuscript/references_check.py` reads files only and contacts no server. It fails (exit 1) if any of the following holds:

1. the BibTeX does not parse, a key is repeated or malformed, or an entry lacks a field Definition 12.2 requires or a project field;
2. an identifier is malformed (DOI, arXiv id, `https://` URL, four-digit year) or a DOI appears twice;
3. `x-status`, `x-read` or `x-topic` has a value outside its list, or a verified or partial entry has no identifier and no OpenAlex record;
4. this chapter lacks an entry for some key, or has an entry for a key that is not in the BibTeX file;
5. an in-text citation `[@key]` anywhere in `docs/` or `README.md` names no entry.

It also has three helper modes: `--summary` (counts by status, reading depth and topic), `--scan` (author–year mentions in the repository, such as "Kalai and Meshulam 2008", that match no entry; advisory, because names and years in prose are matched by pattern) and `--where KEY` (the files and lines that mention an entry; a search aid, so it can include false positives). The test file `tests/test_references.py` runs the checker on the repository and on toy repositories with planted errors, so CI catches a broken bibliography.

**Adding a reference.** (1) Resolve the work: search OpenAlex, PubMed or arXiv by title (names of published works only, never project results, per `AGENTS.md`); for a dataset, read the DANDI API record of a published version. (2) Copy the metadata from the record, never from memory; if nothing resolves, add the entry with `x-status = {unverified}` and say so in `x-note`. (3) Record `x-checked` and, from the note that uses the work, `x-read`. (4) Add the entry to the right section of this chapter: what the work proves or provides, and where the project uses it. (5) Cite it as `[@key]` in new manuscript text. (6) Run the checker. For a cited *theorem* the `nc-citation-verify` skill adds the statement-and-hypotheses check.

## 12.2 Worked examples

> **Worked example 12.A (following one citation from claim to source, and why hypotheses matter).** Claim F3 of the register says: a code is realisable by intervals on a discretised line iff it has the consecutive-ones property, "with an extra condition for open intervals with every point observed". Its source is `rosen2017dimension` (verified; read: statement, Theorem 3.11 among others). The extra condition is the hypothesis that matters. The script checks four small codes (neurons numbered from 0) with `neurocodes.interval`:
>
> | code | line, finitely many points | line, open intervals, every point observed | circle |
> |---|---|---|---|
> | path $\{0\},\{0,1\},\{1\},\{1,2\},\{2\}$ | yes, order $0$–$01$–$1$–$12$–$2$ | yes | yes |
> | ring $\{0,1\},\{1,2\},\{0,2\}$ | no | no | yes |
> | gap $\{0\},\{1\}$ | yes, order $0$–$1$ | **no** | yes |
> | gap plus the empty word $\emptyset,\{0\},\{1\}$ | yes | yes | yes |
>
> *Reading.* The ring fails on a line because each of the three words shares a neuron with both others, so all three pairs would have to be neighbours in a row of three, which has only two neighbouring pairs; on a circle it is three overlapping arcs (Tucker's circular-ones test, `tucker1971circular`). The gap code is the lesson about hypotheses: on a discretised track, two disjoint fields need no gap point to be sampled, so the code is an interval code; with open intervals and every point observed, there is a point between the two fields where neither cell fires, so the empty word must occur. Applying the dense version of the theorem to a track sampled in bins would wrongly reject the gap code. This is why the register entry carries the extra condition and why `interval-codes.md` uses the sparse version for binned data.

> **Worked example 12.B (what the checker catches).** A toy repository has one BibTeX entry, `rosen2017dimension`, typed `@article` but with no journal (it is an arXiv preprint and should be `@misc`); an empty chapter; and a note citing `[@rosen2017dimension; @booth1976pq]`. The checker reports three errors and exits 1:
>
> ```
> ERROR rosen2017dimension (line 1): missing field 'journal'
> ERROR rosen2017dimension: in references.bib but has no entry in 12-references.md
> ERROR docs/note.md:1: citation [@booth1976pq] has no entry in references.bib
> ```
>
> *Reading.* Each error is one of the rules of §12.1: a record that does not fit its type (rule 1), a work with no summary (rule 4), and a citation that points nowhere (rule 5). None of them needs a network: the checker tests that the record is complete and consistent, while whether the work exists is recorded once, by whoever checked it, in `x-status` and `x-checked`.

> **Worked example 12.C (reading a partial match).** Three entries show the three ways a check can end short of "verified". (i) `lang2026linear`: the taste-map note cites "Lang et al. 2026", abstract opened, with no title. OpenAlex returns one 2026 eLife paper by Lang and four co-authors from a gustatory-cortex lab on taste decisions; it is very likely the one meant, but nothing in the repository confirms it, so the status is *partial* and the note says why. (ii) `staszko2020taste`: the record is verified, but the repository describes the paper as arguing for "a hedonic rather than taste-quality organisation", while its abstract describes a review of spatiotemporal taste coding in insular cortex. The citation is real; the *use* is unconfirmed, which is recorded as a discrepancy (§12.9), not fixed here. (iii) `henning1916geschmack`: the note quotes a 1916 abstract of Henning's paper; the paper itself is not in OpenAlex, so the title and journal in the entry are the commonly cited ones and the status is *unverified*.

## 12.3 The bibliography in numbers

At this commit: **106 entries**: 33 on neural codes, 22 on topology and combinatorial geometry, 12 on probability and statistics, 19 neuroscience papers and 20 datasets (`references_check.py --summary`). **94 verified, 6 partial, 6 unverified.** Reading depth, as the notes record it: 4 full (all datasets the project analysed), 21 partial, 13 statement, 25 abstract, 7 title only, 23 secondary, 13 not recorded. So most of the literature has been read at abstract level or through a secondary source: this is a bounded reading, as the notes say, and no sentence in the project claims novelty from it.

Where the project read only a title, or did not record its reading, the **Results** line below is a general description written for this chapter from the record and the abstract where one was available; it is not a checked summary and supports no claim.

How to read an entry below: the reference and its link; *status · read* (Definitions 12.4 and 12.5); **Results**, what the work proves or provides, at the depth the project read it; **Here**, where and how the project uses it.

## 12.4 Neural codes: algebra, convexity and embedding dimension

<a id="curto2013neural"></a>
**Curto, Itskov, Veliz-Cuba, Youngs (2013).** The neural ring: an algebraic tool for analyzing the intrinsic structure of neural codes. *Bull. Math. Biol.* 75(9), 1571–1611. [doi:10.1007/s11538-013-9860-3](https://doi.org/10.1007/s11538-013-9860-3)  
*verified · read: statement (Lemma 4.2).* **Results.** Encodes a binary code $\mathcal C\subseteq\{0,1\}^n$ as the neural ring and the neural ideal $J_{\mathcal C}$, generated by pseudo-monomials $x_\sigma\prod_{j\in\tau}(1-x_j)$. A pseudo-monomial lies in $J_{\mathcal C}$ iff it vanishes on the code (Lemma 4.2), and the minimal ones (the canonical form) read off the receptive-field relations $U_\sigma\subseteq\bigcup_{j\in\tau}U_j$. **Here.** The foundation of the whole project: the noise-tolerant relation scan estimates this canonical form (chapters 1–2; register F1, F7; `statistical-canonical-form.md`).

<a id="curto2017convex"></a>
**Curto, Gross, Jeffries, Morrison, Omar, Rosen, Shiu, Youngs (2017).** What makes a neural code convex? *SIAM J. Appl. Algebra Geom.* 1(1), 222–238. [doi:10.1137/16M1073170](https://doi.org/10.1137/16M1073170); [arXiv:1508.00150](https://arxiv.org/abs/1508.00150)  
*verified · read: statement (Theorem 1.3, Lemma 1.2).* **Results.** Defines local obstructions: a face of the code's simplicial complex that is missing from the code and whose link is not contractible. A convex code has none, so such faces are *mandatory* codewords; only intersections of facets need checking. **Here.** The convexity test of chapter 6 and W4's certificates; the denoising results (Propositions 6–7) show the pipeline can create these obstructions (register F2; `margin-certificates.md`).

<a id="rosen2017dimension"></a>
**Rosen, Zhang (2017).** Convex neural codes in dimension 1. [arXiv:1702.06907](https://arxiv.org/abs/1702.06907)  
*verified · read: statement (Props. 1.5, 1.9, 2.1, 3.8; Cor. 3.2; Thms. 1.6, 3.11).* **Results.** Characterises codes realisable by intervals on a line through the consecutive-ones property, decidable in linear time with PQ-trees, with an extra condition when the intervals are open and every point is observed. **Here.** The exact 1-D test of W5 (`interval-codes.md` P1; register F3; Worked example 12.A). Only the arXiv version was found.

<a id="lienkaemper2017obstructions"></a>
**Lienkaemper, Shiu, Woodstock (2017).** Obstructions to convexity in neural codes. *Adv. Appl. Math.* 85, 31–59. [doi:10.1016/j.aam.2016.11.006](https://doi.org/10.1016/j.aam.2016.11.006)  
*verified · read: partial (Ex. 2.13, Thm. 3.1, Lemma 3.2, Prop. 2.12).* **Results.** Gives a code on five neurons with no local obstruction that is still not convex (Theorem 3.1), using a geometric "sunflower" lemma: if three convex open sets meet and every pairwise intersection equals the triple intersection, any line meeting all three meets the common part. **Here.** Shows that local obstructions are not the whole story; the framing note uses the sunflower lemma for dimension bounds the complex cannot see (`embeddability-framing.md`).

<a id="cruz2019open"></a>
**Cruz, Giusti, Itskov, Kronholm (2019).** On open and closed convex codes. *Discrete Comput. Geom.* 61(2), 247–270. [doi:10.1007/s00454-018-00050-1](https://doi.org/10.1007/s00454-018-00050-1)  
*verified · read: partial (Def. 1.1, Thms. 1.2–1.3).* **Results.** Max-intersection-complete codes with $k$ maximal codewords are both open and closed convex, in dimension at most $\max\{2,k-1\}$ (Theorem 1.2); adding codewords below the maximal ones keeps open convexity and raises the open dimension by at most one (Theorem 1.3). **Here.** Upper bounds on embedding dimension in the math track's framing note (questions T1–T9).

<a id="franke2018binary"></a>
**Franke, Muthiah (2018).** Every binary code can be realized by convex sets. *Adv. Appl. Math.* 99, 83–93. [doi:10.1016/j.aam.2018.04.004](https://doi.org/10.1016/j.aam.2018.04.004)  
*verified · read: title.* **Results.** As the title states: if convex sets need be neither open nor closed, every code is convex. **Here.** Why the project always fixes a topological hypothesis (open fields) before asking about convexity (framing note).

<a id="johnston2022three"></a>
**Johnston, Shiu, Spinner (2022).** Neural codes with three maximal codewords: convexity and minimal embedding dimension. *Involve* 15(2), 333–343. [doi:10.2140/involve.2022.15.333](https://doi.org/10.2140/involve.2022.15.333)  
*verified · read: secondary (via Ahmed et al. 2025).* **Results.** Codes with up to three maximal codewords are convex iff they have no local obstruction, with their minimal embedding dimension. **Here.** One of the classification results in the framing note's table of what is known about embeddability.

<a id="ahmed2025four"></a>
**Ahmed, Crepeau, Flores, Isekenegbe, Perez, Shiu (2025).** Convexity of neural codes with four maximal codewords. [arXiv:2510.20323](https://arxiv.org/abs/2510.20323)  
*verified · read: partial (introduction, Table 1).* **Results.** For codes with four maximal codewords, convexity is characterised for 15 of the 20 possible nerves. **Here.** Framing note: how far exact classification reaches, and why the project works with certificates and bounds instead.

<a id="kunin2023oriented"></a>
**Kunin, Lienkaemper, Rosen (2023).** Oriented matroids and combinatorial neural codes. *Combinatorial Theory* 3(1). [doi:10.5070/C63160427](https://doi.org/10.5070/C63160427); [arXiv:2002.03542](https://arxiv.org/abs/2002.03542)  
*verified · read: abstract.* **Results.** A code is realisable by open polytopes iff it lies below the code of a representable oriented matroid; through Mnëv–Sturmfels universality, deciding convexity is NP-hard and ∃ℝ-hard. **Here.** No exact convexity decision can be fast in general, so W4 certifies specific obstructions rather than deciding convexity.

<a id="bukh2023planar"></a>
**Bukh, Jeffs (2023).** Planar convex codes are decidable. *SIAM J. Discrete Math.* 37(2), 951–963. [doi:10.1137/22M1511187](https://doi.org/10.1137/22M1511187); [arXiv:2207.06290](https://arxiv.org/abs/2207.06290)  
*verified · read: abstract.* **Results.** Every convex code realisable by compact (or open) sets in the plane has a realisation by polygons (or their interiors), with bounds on the number of vertices; hence planar convexity is decidable. **Here.** Dimension 2, the open-field case of W8, is decidable in principle, unlike the general question.

<a id="jeffs2022embedding"></a>
**Jeffs (2022).** Embedding dimension phenomena in intersection complete codes. *Selecta Math.* 28(1), 18. [doi:10.1007/s00029-021-00742-2](https://doi.org/10.1007/s00029-021-00742-2)  
*verified · read: abstract.* **Results.** Uses "sunflowers" of convex sets to give embedding-dimension lower bounds for intersection-complete codes that the code's simplicial complex cannot detect. **Here.** Framing note: Leray-type witnesses (W8) give lower bounds only, and can miss dimension.

<a id="jeffs2023open"></a>
**Jeffs (2024; online 2023).** Open, closed, and non-degenerate embedding dimensions of neural codes. *Discrete Comput. Geom.* 71(2), 764–786. [doi:10.1007/s00454-023-00512-1](https://doi.org/10.1007/s00454-023-00512-1)  
*verified · read: abstract.* **Results.** Compares the minimal dimensions of open, closed and non-degenerate realisations of a code and shows they can differ. **Here.** A reminder that "the dimension of the map" depends on the regularity assumed for fields (framing note).

<a id="jeffs2025covering"></a>
**Jeffs, Trang (2025).** Covering relations in the poset of combinatorial neural codes. [arXiv:2512.04241](https://arxiv.org/abs/2512.04241)  
*verified · read: abstract.* **Results.** Characterises the covering relations in the poset of codes ordered by morphisms. **Here.** Literature background (`theory/research-update-2026-12.md`); a step towards "convex = polytope-convex".

<a id="jeffs2025order"></a>
**Jeffs, Lienkaemper, Youngs (2025).** Order-forcing in neural codes. *Discrete Comput. Geom.* 75(1), 1–23. [doi:10.1007/s00454-025-00760-3](https://doi.org/10.1007/s00454-025-00760-3)  
*verified · read: abstract.* **Results.** Order-forcing detects when some regions of any convex realisation must appear along a line segment between other regions; it yields new non-convex codes without local obstructions. **Here.** A candidate obstruction beyond links for future certificate work (W4).

<a id="ruysdeperez2023wheels"></a>
**Ruys de Perez, Matusevich, Shiu (2023).** Wheels: a new criterion for non-convexity of neural codes. *Adv. Appl. Math.* 150, 102567. [doi:10.1016/j.aam.2023.102567](https://doi.org/10.1016/j.aam.2023.102567)  
*verified · read: title.* **Results.** Introduces "wheels", a combinatorial criterion that rules out convexity. **Here.** Literature background for W4; not used.

<a id="chan2023nondegenerate"></a>
**Chan, Johnston, Lent, Ruys de Perez, Shiu (2023).** Nondegenerate neural codes and obstructions to closed-convexity. *SIAM J. Discrete Math.* 37(1), 114–145. [doi:10.1137/21M1452147](https://doi.org/10.1137/21M1452147)  
*verified · read: abstract.* **Results.** Nondegeneracy captures exactly when taking closures of open realisations (or interiors of closed ones) does not change the code; first general criteria that preclude closed convexity. **Here.** Background on open versus closed fields; place fields estimated from binned data are neither, which the project handles by working with sampled points.

<a id="geraci2026adjoints"></a>
**Geraci, Kunin, Seceleanu (2026).** Adjoints of morphisms of neural codes. [arXiv:2603.10837](https://arxiv.org/abs/2603.10837)  
*verified · read: abstract.* **Results.** Morphisms of codes, written as binary matrices, are parts of Galois connections whose adjoint is Boolean multiplication; this characterises morphisms that factor a Boolean matrix and links codes to Boolean rank. **Here.** W7's Boolean-rank analysis of the taste code (`taste-boolean-structure.md`; open problem 8).

<a id="geraci2026boolean"></a>
**Geraci (2026).** Boolean rank via monomial ideals and neural ideals. Dissertation, University of Nebraska–Lincoln.  
*partial · read: abstract.* **Results.** Relates Boolean matrix factorisation and Boolean rank to biclique covers, monomial ideals and neural ideals. **Here.** Same as the previous entry. OpenAlex holds no DOI or URL for it.

<a id="curto2016leray"></a>
**Curto, Vera (2016).** The Leray dimension of a convex code. [arXiv:1612.07797](https://arxiv.org/abs/1612.07797)  
*verified · read: partial (eqs. (3)–(4), Thm. 1.1, Remark 2.4).* **Results.** Bounds the minimal embedding dimension of a convex code from below by the Leray dimension of its simplicial complex. **Here.** The principle behind W8's Leray witnesses and the dimension estimates of chapter 7.

<a id="curto2008cell"></a>
**Curto, Itskov (2008).** Cell groups reveal structure of stimulus space. *PLoS Comput. Biol.* 4(10), e1000205. [doi:10.1371/journal.pcbi.1000205](https://doi.org/10.1371/journal.pcbi.1000205)  
*verified · read: not recorded.* **Results.** Shows that the groups of co-firing place cells, through the nerve of their fields, carry the topology of the environment, so the stimulus space's shape can be read from spikes without positions. **Here.** The original form of the idea behind the track-topology figure (VIZ) and the loop-recovery theorem T1 of the math track.

<a id="itskov2020hyperplane"></a>
**Itskov, Kunin, Rosen (2020).** Hyperplane neural codes and the polar complex. In *Abel Symposia* 15, 343–369. Springer. [doi:10.1007/978-3-030-43408-3_13](https://doi.org/10.1007/978-3-030-43408-3_13)  
*verified · read: statement (definition of the polar complex).* **Results.** Studies codes cut out by hyperplane arrangements and introduces the polar complex of a code. **Here.** W9 uses the polar complex: the polarized neural ideal plus $\langle x_iy_i\rangle$ is its Stanley–Reisner ideal (`polarized-stability.md` S1).

<a id="gunturkun2020polarization"></a>
**Güntürkün, Jeffries, Sun (2020).** Polarization of neural rings. *J. Algebra Appl.* 19(08), 2050146. [doi:10.1142/S0219498820501467](https://doi.org/10.1142/S0219498820501467)  
*verified · read: statement (Theorem 3.2).* **Results.** Polarizing the canonical form generators gives a squarefree monomial ideal $P(J_{\mathcal C})$ that keeps the code's information (Theorem 3.2). **Here.** W9's object of study.

<a id="kara2026polarized"></a>
**Kara, Lew (2026).** Neural codes via homological invariants of polarized neural ideals. [arXiv:2602.16993](https://arxiv.org/abs/2602.16993)  
*verified · read: statement.* **Results.** Studies projective dimension and regularity of the polarized neural ideal through the polar complex: $\mathrm{reg}\le 2n-1$, with equality iff the code is the cube minus an antipodal pair, and $\mathrm{pdim}\le 2n-3$, with the extremes classified by Hamming-cube geometry. **Here.** W9 asked whether these invariants are stable under noise; they are not (one word can move reg by $n-1$; chapter 10, register F8).

<a id="chau2025homological"></a>
**Chau (2025).** From neural codes to homological invariants: regularity and projective dimension of polarized neural ideals. [arXiv:2511.19043](https://arxiv.org/abs/2511.19043)  
*verified · read: abstract (not used in proofs).* **Results.** Finds all possible values of projective dimension and regularity of polarized neural ideals on $n$ neurons, and characterises linear resolutions for ideals generated in degree $n$. **Here.** Background for W9.

<a id="geller2026betti"></a>
**Geller, R.G., Seceleanu, Youngs (2026).** Betti numbers of inductively pierced codes. [arXiv:2605.24181](https://arxiv.org/abs/2605.24181)  
*verified · read: abstract.* **Results.** Computes Betti numbers of inductively pierced codes via polarization; quadratically generated neural ideals are inductively pierced iff they have regularity 2. **Here.** An example of algebraic invariants detecting geometry; relevant to W9's proposed restricted Betti tables.

<a id="geller2024canonical"></a>
**Geller, R.G. (2024).** Canonical forms of neural ideals. *La Matematica* 3(2), 721–752. [doi:10.1007/s44007-024-00105-1](https://doi.org/10.1007/s44007-024-00105-1)  
*verified · read: abstract.* **Results.** A simple criterion for a neural ideal to be in canonical form and an improved algorithm for computing it. **Here.** Background for `neurocodes.algebra`, which computes exact canonical forms for small codes.

<a id="zheng2024algorithm"></a>
**Zheng, Zhang, Liu (2024).** The algorithm for canonical forms of neural ideals. *Electron. Res. Arch.* 32(5), 3162–3170. [doi:10.3934/era.2024145](https://doi.org/10.3934/era.2024145)  
*verified · read: abstract.* **Results.** An iterative algorithm for canonical forms based on relations between pseudo-monomials. **Here.** As the previous entry.

<a id="gupta2025endomorphisms"></a>
**Gupta, Suhith (2025).** Neural codes and neural ring endomorphisms. *Rocky Mountain J. Math.* 55(4), 997–1022. [doi:10.1216/rmj.2025.55.997](https://doi.org/10.1216/rmj.2025.55.997)  
*verified · read: abstract.* **Results.** Proves, for two classes of codes, the conjecture that open embedding dimension 2 implies convex embedding dimension 2; introduces "doublet maximal" codes, open convex iff max-intersection-complete; studies neural ring homomorphisms. **Here.** Literature background only.

<a id="petersen2018sage"></a>
**Petersen, Youngs, Kruse, Miyata, Garcia, García Puente (2018).** Neural ideals in SageMath. In *Mathematical Software – ICMS 2018*, LNCS, 182–190. Springer. [doi:10.1007/978-3-319-96418-8_22](https://doi.org/10.1007/978-3-319-96418-8_22); [arXiv:1609.09602](https://arxiv.org/abs/1609.09602)  
*verified · read: not recorded (software).* **Results.** A SageMath package for neural ideals, canonical forms and related computations. **Here.** The 2022 pipeline used it; `neurocodes` reimplements what it needs in pure Python (README).

<a id="burns2022probabilistic"></a>
**Burns, Irwansyah (2022).** Efficient, probabilistic analysis of combinatorial neural codes. [arXiv:2210.10492](https://arxiv.org/abs/2210.10492)  
*verified · read: abstract.* **Results.** Brings canonical-form computations from factorial to quadratic time and adds information-geometric hypothesis tests for interactions among up to 10 neurons, applied to simulated place cells and an artificial network. **Here.** The closest work found; it has no noise model and no consistency or error-rate theory, which is the gap W1–W3 address (`theory/research-update-2026-12.md`).

<a id="lienkaemper2022thesis"></a>
**Lienkaemper (2022).** Combinatorial geometry of neural codes, neural data analysis, and neural networks. PhD thesis. [arXiv:2209.07583](https://arxiv.org/abs/2209.07583)  
*verified · read: abstract.* **Results.** Collects order-forcing, the oriented-matroid description of polytope codes, and work on neural data analysis and networks. **Here.** Literature background.

<a id="yerrapati2026ideals"></a>
**Yerrapati, Dixit, Shukla (2026).** Neural ideals and neural codes: an algebraic framework for neural network classification and feature interpretation. [arXiv:2609.30279](https://arxiv.org/abs/2609.30279)  
*verified · read: abstract.* **Results.** Uses neural ideals to describe what hidden layers of classification networks capture, with algorithms and a stabilisation theorem. **Here.** Shows the algebra used outside neuroscience; not used.

<a id="boucher2022thesis"></a>
**Boucher (2022).** Honors thesis, Hobart and William Smith Colleges, with a FASEB J. abstract, and the [Neural-Ideal-Experimental-Pipeline](https://github.com/CBoucher99/Neural-Ideal-Experimental-Pipeline) code.  
*unverified · read: secondary.* **Results.** Computed exact canonical forms from binned place-cell spikes; on real data it returned the full code and no relations. **Here.** The project's starting point; Proposition 5 explains the full-code outcome (chapter 2). The thesis title, the abstract's citation and the repository link were not checked here; a copy is in the project's local folder.

## 12.5 Topology, combinatorial geometry and algorithms

<a id="borsuk1948imbedding"></a>
**Borsuk (1948).** On the imbedding of systems of compacta in simplicial complexes. *Fund. Math.* 35, 217–234. [doi:10.4064/fm-35-1-217-234](https://doi.org/10.4064/fm-35-1-217-234)  
*verified · read: secondary.* **Results.** The nerve theorem: if all nonempty intersections in a finite family of sets are contractible, the union has the homotopy type of the nerve. **Here.** Why the code of convex fields carries the topology of the space they cover (register F5; W8; loop-recovery T1).

<a id="weil1952derham"></a>
**Weil (1952).** Sur les théorèmes de de Rham. *Comment. Math. Helv.* 26, 119–145. [doi:10.1007/BF02564296](https://doi.org/10.1007/BF02564296)  
*verified · read: secondary (via nLab).* **Results.** An early form of the nerve theorem for good covers, in the setting of de Rham's theorems. **Here.** One of the attributions of the nerve theorem in `loop-recovery.md`.

<a id="mccord1967homotopy"></a>
**McCord (1967).** Homotopy type comparison of a space with complexes associated with its open covers. *Proc. AMS* 18(4), 705–708. [doi:10.1090/S0002-9939-1967-0216499-0](https://doi.org/10.1090/S0002-9939-1967-0216499-0)  
*verified · read: secondary (Theorem 2 via nLab).* **Results.** The nerve theorem for open covers in which finite intersections are empty or contractible. **Here.** As Weil.

<a id="hatcher2002algebraic"></a>
**Hatcher (2002).** *Algebraic Topology.* Cambridge University Press. [Author's page (free edition)](https://pi.math.cornell.edu/~hatcher/AT/ATpage.html)  
*partial · read: secondary (Cor. 4G.3 as cited by nLab).* **Results.** The standard textbook; Corollary 4G.3 is the nerve theorem for open covers of paracompact spaces. **Here.** The version T1 applies. Publisher and year were confirmed through a review of the book; the author's page was not opened.

<a id="stone1948paracompactness"></a>
**Stone (1948).** Paracompactness and product spaces. *Bull. AMS* 54(10), 977–982. [doi:10.1090/S0002-9904-1948-09118-2](https://doi.org/10.1090/S0002-9904-1948-09118-2)  
*verified · read: secondary.* **Results.** Every metrizable space is paracompact. **Here.** A hypothesis check in T1: the region covered by fields is metrizable, so the paracompact nerve theorem applies.

<a id="bjorner2003nerves"></a>
**Björner (2003).** Nerves, fibers and homotopy groups. *J. Combin. Theory Ser. A* 102(1), 88–93. [doi:10.1016/S0097-3165(03)00015-3](https://doi.org/10.1016/S0097-3165(03)00015-3)  
*verified · read: statement.* **Results.** Nerve and fibre theorems, including versions where intersections are only highly connected. **Here.** The nerve lemma behind W8's Leray argument.

<a id="wegner1975collapsing"></a>
**Wegner (1975).** d-collapsing and nerves of families of convex sets. *Arch. Math.* 26, 317–321. [doi:10.1007/BF01229745](https://doi.org/10.1007/BF01229745)  
*verified · read: secondary (via Tancer).* **Results.** Nerves of convex sets in $\mathbb R^d$ are $d$-collapsible, hence $d$-Leray: $d$-representable ⊂ $d$-collapsible ⊂ $d$-Leray. **Here.** Leray witnesses bound the dimension of a convex map from below (W8; chapter 7).

<a id="wegner1967thesis"></a>
**Wegner (1967).** Doctoral thesis, Göttingen (title as commonly cited: *Eigenschaften der Nerven homologisch-einfacher Familien im $\mathbb R^n$*).  
*unverified · read: secondary (via Tancer, Thm. 3.1).* **Results.** Every $k$-dimensional complex is the nerve of convex sets in $\mathbb R^{2k+1}$. **Here.** Upper bound in the framing note: a code can always be realised in high enough dimension.

<a id="perelman1985realization"></a>
**Perel'man (1985).** Realization of abstract k-skeleta as k-skeleta of intersections of convex polyhedra in $\mathbb R^{2k-1}$. In *Geometric Questions in the Theory of Functions and Sets*, 129–131.  
*unverified · read: secondary (via Tancer, Thm. 3.1).* **Results.** With Wegner 1967, shows the bound $2k+1$ cannot be lowered. **Here.** As Wegner 1967.

<a id="tancer2013survey"></a>
**Tancer (2013).** Intersection patterns of convex sets via simplicial complexes: a survey. In *Thirty Essays on Geometric Graph Theory*, 521–540. Springer. [doi:10.1007/978-1-4614-0110-0_28](https://doi.org/10.1007/978-1-4614-0110-0_28); [arXiv:1102.0417](https://arxiv.org/abs/1102.0417)  
*verified · read: partial (Thm. 3.1, §§2–4).* **Results.** Surveys $d$-representability, $d$-collapsibility and $d$-Leray complexes, Helly-type theorems and their complexity: the inclusions are strict, recognising $d$-representability is NP-hard for $d\ge2$, the Leray number is computable in polynomial time. **Here.** The main source of the framing note's map of embeddability questions.

<a id="matousek2009gaps"></a>
**Matoušek, Tancer (2009).** Dimension gaps between representability and collapsibility. *Discrete Comput. Geom.* 42(4), 631–639. [doi:10.1007/s00454-008-9091-9](https://doi.org/10.1007/s00454-008-9091-9)  
*verified · read: secondary.* **Results.** Complexes whose collapsibility dimension is far below their representability dimension. **Here.** Why Leray-based estimates are lower bounds only (framing note).

<a id="kalai2008leray"></a>
**Kalai, Meshulam (2008).** Leray numbers of projections and a topological Helly-type theorem. *J. Topology* 1(3), 551–556. [doi:10.1112/jtopol/jtn010](https://doi.org/10.1112/jtopol/jtn010)  
*verified · read: statement (Prop. 3.1).* **Results.** Among other things, a complex is $d$-Leray iff every link has vanishing reduced homology in degrees $\ge d$ (Proposition 3.1). **Here.** `neurocodes.dimension.leray_number` computes through links; check C1 compares it with the definition (W8).

<a id="barany1982helly"></a>
**Bárány, Katchalski, Pach (1982).** Quantitative Helly-type theorems. *Proc. AMS* 86(1), 109–114. [doi:10.1090/S0002-9939-1982-0663877-X](https://doi.org/10.1090/S0002-9939-1982-0663877-X)  
*verified · read: not recorded.* **Results.** Helly-type theorems with volume: if every small subfamily of convex sets has a large common part, so does the whole family. **Here.** Listed in W8's references next to the question whether thresholded complexes (which drop small overlaps) stay $(d+1)$-Leray; the note does not say how it is used.

<a id="csaszar1949polyhedron"></a>
**Császár (1949).** A polyhedron without diagonals. *Acta Sci. Math. (Szeged)* 13, 140–142.  
*unverified · read: not recorded.* **Results.** A polyhedral torus with 7 vertices in which every pair of vertices is joined by an edge; the minimal triangulation of the torus. **Here.** Behind the framing note's conjecture that 7 grid-cell fields are needed to see a torus (T3).

<a id="cohensteiner2007stability"></a>
**Cohen-Steiner, Edelsbrunner, Harer (2007).** Stability of persistence diagrams. *Discrete Comput. Geom.* 37(1), 103–120. [doi:10.1007/s00454-006-1276-5](https://doi.org/10.1007/s00454-006-1276-5)  
*verified · read: statement.* **Results.** The bottleneck distance between persistence diagrams of two functions is at most the sup-norm of their difference. **Here.** W3's persistent canonical form is stable (register F6, chapter 5); the math track's barcode confidence band T4.

<a id="fasy2014confidence"></a>
**Fasy, Lecci, Rinaldo, Wasserman, Balakrishnan, Singh (2014).** Confidence sets for persistence diagrams. *Ann. Statist.* 42(6), 2301–2339. [doi:10.1214/14-AOS1252](https://doi.org/10.1214/14-AOS1252); [arXiv:1303.7117](https://arxiv.org/abs/1303.7117)  
*verified · read: partial (setup, Thm. 2, methods I–IV).* **Results.** From samples of a distribution on a manifold, builds a band around the diagonal of a persistence diagram; points inside it are consistent with noise. Methods include subsampling, concentration bounds and density estimation. **Here.** The model for T4, a confidence band for co-firing barcodes.

<a id="govc2018nerve"></a>
**Govc, Skraba (2018).** An approximate nerve theorem. *Found. Comput. Math.* 18(5), 1245–1297. [doi:10.1007/s10208-017-9368-6](https://doi.org/10.1007/s10208-017-9368-6); [arXiv:1608.06956](https://arxiv.org/abs/1608.06956)  
*verified · read: partial (Thm. 1.2, Result 1.3).* **Results.** If the intersections of a cover are only approximately acyclic ($\varepsilon$-acyclic in persistence), the persistence diagrams of the union and of the nerve are within bottleneck distance $2(Q+1)\varepsilon$. **Here.** How the nerve argument survives fields that are not exactly convex (framing note; loop recovery).

<a id="booth1976pq"></a>
**Booth, Lueker (1976).** Testing for the consecutive ones property, interval graphs, and graph planarity using PQ-tree algorithms. *J. Comput. Syst. Sci.* 13(3), 335–379. [doi:10.1016/S0022-0000(76)80045-1](https://doi.org/10.1016/S0022-0000(76)80045-1)  
*verified · read: secondary.* **Results.** PQ-trees, which store all consecutive-ones orders of a 0/1 matrix and test the property in linear time. **Here.** `neurocodes.interval.interval_tree` (W5; chapter 7).

<a id="booth1975thesis"></a>
**Booth (1975).** *PQ-Tree Algorithms.* PhD thesis, University of California, Berkeley.  
*unverified · read: secondary (via Garey and Johnson).* **Results.** Origin of PQ-trees and of the NP-completeness of the Consecutive Ones Submatrix problem, as attributed in Garey and Johnson. **Here.** Source of register F4 (fewest deletions to an interval code is NP-hard).

<a id="garey1979computers"></a>
**Garey, Johnson (1979).** *Computers and Intractability: A Guide to the Theory of NP-Completeness.* W. H. Freeman.  
*verified · read: statement (problem SR14).* **Results.** The standard catalogue of NP-complete problems; SR14 is Consecutive Ones Submatrix. **Here.** `interval-codes.md` Proposition 2 reduces fewest deletions to SR14 (register F4).

<a id="tucker1971circular"></a>
**Tucker (1971).** Matrix characterizations of circular-arc graphs. *Pacific J. Math.* 39(2), 535–545. [doi:10.2140/pjm.1971.39.535](https://doi.org/10.2140/pjm.1971.39.535)  
*verified · read: secondary.* **Results.** Characterises circular-ones matrices; complementing the rows that have a 1 in a fixed column turns circular-ones into consecutive-ones. **Here.** `is_circular_interval_code`, for circular tracks and head-direction rings (Worked example 12.A).

<a id="hsu2003pc"></a>
**Hsu, McConnell (2003).** PC trees and circular-ones arrangements. *Theor. Comput. Sci.* 296(1), 99–116. [doi:10.1016/S0304-3975(02)00435-8](https://doi.org/10.1016/S0304-3975(02)00435-8)  
*verified · read: secondary.* **Results.** PC-trees, a direct linear-time structure for circular-ones arrangements. **Here.** An alternative to Tucker's reduction, cited in `interval-codes.md`.

## 12.6 Probability and statistics

<a id="hoeffding1956successes"></a>
**Hoeffding (1956).** On the distribution of the number of successes in independent trials. *Ann. Math. Statist.* 27(3), 713–721. [doi:10.1214/aoms/1177728178](https://doi.org/10.1214/aoms/1177728178)  
*verified · read: secondary (Thm. 4).* **Results.** For a sum of independent Bernoulli variables with different success probabilities, the lower tail is bounded by the binomial tail with the average probability, below the mean minus one (Theorem 4). **Here.** A step of T10: the Poisson p-value with plug-in mean is conservative for independent bins (register W1.1; chapter 3). The self-review notes the theorem was taken from secondary statements.

<a id="hoeffding1963inequalities"></a>
**Hoeffding (1963).** Probability inequalities for sums of bounded random variables. *J. Amer. Statist. Assoc.* 58(301), 13–30. [doi:10.1080/01621459.1963.10500830](https://doi.org/10.1080/01621459.1963.10500830)  
*verified · read: secondary.* **Results.** Hoeffding's inequality and the Chernoff-type bound for sums of independent bounded variables. **Here.** Exponential rates in Theorem 1 (consistency of the scan), interval-code recovery (W5) and margin certificates (W4).

<a id="anderson1967binomial"></a>
**Anderson, Samuels (1967).** Some inequalities among binomial and Poisson probabilities. *Proc. Fifth Berkeley Symp. Math. Statist. Probab.*, 1–13.  
*partial · read: secondary.* **Results.** Comparisons between binomial and Poisson tail probabilities, with conditions on the cut-off. **Here.** The fallback route in T10's self-review if Hoeffding's theorem needed positive probabilities; also the source of the open problem 10 wording.

<a id="wagner2011stable"></a>
**Wagner (2011).** Multivariate stable polynomials: theory and applications. *Bull. AMS* 48(1), 53–84. [doi:10.1090/S0273-0979-2010-01321-5](https://doi.org/10.1090/S0273-0979-2010-01321-5)  
*verified · read: statement (§2, Lemma 2.4).* **Results.** A survey of stable polynomials: the Grace–Walsh–Szegő coincidence theorem, and closure of stability under specialisation and diagonalisation (Lemma 2.4). **Here.** Steps (K1)–(K2) of T10 in `calibration.md`.

<a id="borcea2008leeyang"></a>
**Borcea, Brändén (2008).** Lee–Yang problems and the geometry of multivariate polynomials. *Lett. Math. Phys.* 86(1), 53–61. [doi:10.1007/s11005-008-0271-6](https://doi.org/10.1007/s11005-008-0271-6)  
*verified · read: secondary.* **Results.** Characterises linear operators preserving stability; states the Grace–Walsh–Szegő theorem in the form used. **Here.** Second source for (K1) in T10.

<a id="aldous1989poisson"></a>
**Aldous (1989).** *Probability Approximations via the Poisson Clumping Heuristic.* Applied Mathematical Sciences. Springer. [doi:10.1007/978-1-4757-6283-9](https://doi.org/10.1007/978-1-4757-6283-9)  
*verified · read: not recorded.* **Results.** A heuristic: rare events in weakly dependent processes come in clumps whose starts are approximately a Poisson process. **Here.** The conjecture that the episode test of W1 is approximately valid (`calibration.md`); not used as a proof step.

<a id="bickel1981bootstrap"></a>
**Bickel, Freedman (1981).** Some asymptotic theory for the bootstrap. *Ann. Statist.* 9(6), 1196–1217. [doi:10.1214/aos/1176345637](https://doi.org/10.1214/aos/1176345637)  
*verified · read: statement.* **Results.** Consistency of the bootstrap for means under a finite second moment, and for other statistics. **Here.** Validity of W3's lap bootstrap (B1) and of W2's bootstrap standard errors.

<a id="hall1992bootstrap"></a>
**Hall (1992).** *The Bootstrap and Edgeworth Expansion.* Springer Series in Statistics. [doi:10.1007/978-1-4612-4384-7](https://doi.org/10.1007/978-1-4612-4384-7)  
*verified · read: secondary (Ch. 2).* **Results.** The accuracy of bootstrap approximations through Edgeworth expansions. **Here.** Consistency of the bootstrap standard error in W2's dropout-corrected test (`dropout-containment.md`).

<a id="kunsch1989jackknife"></a>
**Künsch (1989).** The jackknife and the bootstrap for general stationary observations. *Ann. Statist.* 17(3), 1217–1241. [doi:10.1214/aos/1176347265](https://doi.org/10.1214/aos/1176347265)  
*verified · read: secondary.* **Results.** The moving-block bootstrap and jackknife for stationary, weakly dependent data. **Here.** W8's block-bootstrap face test (`neurocodes.dimension`), whose guarantee is asymptotic, not finite-sample.

<a id="vandervaart1998asymptotic"></a>
**van der Vaart (1998).** *Asymptotic Statistics.* Cambridge University Press. [doi:10.1017/CBO9780511802256](https://doi.org/10.1017/CBO9780511802256)  
*verified · read: statement (Thm. 23.5, Lemma 21.2).* **Results.** The standard text; Theorem 23.5 is the delta method for the bootstrap, Lemma 21.2 the convergence of quantiles. **Here.** W3's lap bootstrap proof (`persistent-canonical-form.md` §9).

<a id="plackett1954reduction"></a>
**Plackett (1954).** A reduction formula for normal multivariate integrals. *Biometrika* 41(3–4), 351–360. [doi:10.1093/biomet/41.3-4.351](https://doi.org/10.1093/biomet/41.3-4.351)  
*verified · read: secondary.* **Results.** Plackett's identity: the derivative of a multivariate normal orthant probability with respect to a correlation is a density, hence positive. **Here.** W10's S3b: under Gaussian jitter the sign of a noise covariance is the sign of an inner product of field normals (register W10.4; chapter 9).

<a id="amarasingham2015ambiguity"></a>
**Amarasingham, Geman, Harrison (2015).** Ambiguity and nonidentifiability in the statistical analysis of neural codes. *PNAS* 112(20), 6455–6460. [doi:10.1073/pnas.1506400112](https://doi.org/10.1073/pnas.1506400112)  
*verified · read: abstract.* **Results.** Whether an observed spike pattern is "beyond chance" depends on the null model chosen, and different reasonable nulls can disagree on the same data. **Here.** The project's choice of nulls: the shift test's insensitivity to disjointness (`calibration.md`) is an instance of this ambiguity.

## 12.7 Neuroscience

<a id="giusti2015clique"></a>
**Giusti, Pastalkova, Curto, Itskov (2015).** Clique topology reveals intrinsic geometric structure in neural correlations. *PNAS* 112(44), 13455–13460. [doi:10.1073/pnas.1506407112](https://doi.org/10.1073/pnas.1506407112)  
*verified · read: title.* **Results.** The order of pairwise correlations alone, through the topology of its clique complex, distinguishes geometric (low-dimensional) organisation from random structure; applied to hippocampal recordings. **Here.** W10 and VIZ: map geometry from co-firing without positions.

<a id="dabaghian2012topological"></a>
**Dabaghian, Mémoli, Frank, Carlsson (2012).** A topological paradigm for hippocampal spatial map formation using persistent homology. *PLoS Comput. Biol.* 8(8), e1002581. [doi:10.1371/journal.pcbi.1002581](https://doi.org/10.1371/journal.pcbi.1002581)  
*verified · read: title.* **Results.** Persistent homology of simulated place-cell co-firing recovers the topology of the environment, and how fast depends on firing parameters. **Here.** Precedent for the track-topology figure and the loop-recovery theorem.

<a id="chaudhuri2019intrinsic"></a>
**Chaudhuri, Gerçek, Pandey, Peyrache, Fiete (2019).** The intrinsic attractor manifold and population dynamics of a canonical cognitive circuit across waking and sleep. *Nat. Neurosci.* 22(9), 1512–1520. [doi:10.1038/s41593-019-0460-x](https://doi.org/10.1038/s41593-019-0460-x)  
*verified · read: abstract.* **Results.** Head-direction population activity lies on a ring, found without using the measured head direction, and the ring persists in sleep. **Here.** The ring the TOOL and DATA tracks aim to recover from codes (`surveys/head-direction-grid.md`).

<a id="gardner2022toroidal"></a>
**Gardner, Hermansen, Pachitariu, Burak, Baas, Dunn, Moser, Moser (2022).** Toroidal topology of population activity in grid cells. *Nature* 602(7895), 123–128. [doi:10.1038/s41586-021-04268-7](https://doi.org/10.1038/s41586-021-04268-7)  
*verified · read: partial (topology results, methods).* **Results.** Activity of a grid-cell module lies on a torus (Betti numbers 1, 2, 1), found with persistent cohomology, stable across environments and in sleep. **Here.** The known geometry against which a grid-cell analysis would be graded; its data are `gardner2022data`.

<a id="rybakken2019decoding"></a>
**Rybakken, Baas, Dunn (2019).** Decoding of neural data using cohomological feature extraction. *Neural Comput.* 31(1), 68–93. [doi:10.1162/neco_a_01150](https://doi.org/10.1162/neco_a_01150)  
*verified · read: title.* **Results.** Circular coordinates from persistent cohomology decode a circular variable such as head direction from population activity alone. **Here.** Framing note: a point-cloud method to compare with the code-based one.

<a id="morenobote2014information"></a>
**Moreno-Bote, Beck, Kanitscheider, Pitkow, Latham, Pouget (2014).** Information-limiting correlations. *Nat. Neurosci.* 17(10), 1410–1417. [doi:10.1038/nn.3807](https://doi.org/10.1038/nn.3807)  
*verified · read: title.* **Results.** Correlations that mimic a change of stimulus limit the information a population can carry, however large it is. **Here.** Related to W10's reading of noise correlations as map geometry; not re-read.

<a id="waaga2022grid"></a>
**Waaga, Agmon, Normand, Nagelhus, Gardner, Moser, Moser, Burak (2022).** Grid-cell modules remain coordinated when neural activity is dissociated from external sensory cues. *Neuron* 110(11), 1843–1856.e6. [doi:10.1016/j.neuron.2022.03.011](https://doi.org/10.1016/j.neuron.2022.03.011)  
*verified · read: title.* **Results.** Different grid modules keep their relative coordination without external cues. **Here.** Data survey: a possible grid-cell source; where its data live was not established.

<a id="grosmark2016diversity"></a>
**Grosmark, Buzsáki (2016).** Diversity in neural firing dynamics supports both rigid and learned hippocampal sequences. *Science* 351(6280), 1440–1443. [doi:10.1126/science.aad1935](https://doi.org/10.1126/science.aad1935)  
*verified · read: not recorded.* **Results.** In CA1 during learning of a novel track, cells divide into rigid, high-firing ones and plastic, low-firing ones that together support sequences. **Here.** The paper behind DANDI 000044, the project's main place-cell dataset.

<a id="huszar2022preconfigured"></a>
**Huszár, Zhang, Blockus, Buzsáki (2022).** Preconfigured dynamics in the hippocampus are guided by embryonic birthdate and rate of neurogenesis. *Nat. Neurosci.* 25(9), 1201–1212. [doi:10.1038/s41593-022-01138-x](https://doi.org/10.1038/s41593-022-01138-x)  
*verified · read: not recorded.* **Results.** CA1 cells born at the same embryonic time fire together, so co-firing structure exists before experience. **Here.** The paper behind DANDI 000552 (open field and track; W8).

<a id="peyrache2015head"></a>
**Peyrache, Lacroix, Petersen, Buzsáki (2015).** Internally organized mechanisms of the head direction sense. *Nat. Neurosci.* 18(4), 569–575. [doi:10.1038/nn.3968](https://doi.org/10.1038/nn.3968)  
*verified · read: not recorded.* **Results.** Head-direction cells in the anterior thalamus and postsubiculum keep their coordinated structure in sleep, so the representation is internally organised. **Here.** The paper behind DANDI 000056, a ring-ready dataset.

<a id="sargolini2006conjunctive"></a>
**Sargolini, Fyhn, Hafting, McNaughton, Witter, Moser, Moser (2006).** Conjunctive representation of position, direction, and velocity in entorhinal cortex. *Science* 312(5774), 758–762. [doi:10.1126/science.1125572](https://doi.org/10.1126/science.1125572)  
*verified · read: not recorded.* **Results.** Medial entorhinal cortex contains grid cells, head-direction cells and conjunctive grid × direction cells, layered by depth, with firing modulated by speed. **Here.** The paper behind DANDI 000582 (too few cells at once for a torus).

<a id="clark2024task"></a>
**Clark, Nolan (2024).** Task-anchored grid cell firing is selectively associated with successful path integration-dependent behaviour. *eLife* 12, RP89356. [doi:10.7554/eLife.89356.3](https://doi.org/10.7554/eLife.89356.3)  
*verified · read: not recorded.* **Results.** Grid firing can be anchored to the task or can encode distance travelled; anchored firing goes with successful path integration. **Here.** The paper behind DANDI 000943 (no sorted spikes in the files read).

<a id="levitan2019taste"></a>
**Levitan, Lin, Wachutka, Mukherjee, Nelson, Katz (2019).** Single and population coding of taste in the gustatory cortex of awake mice. *J. Neurophysiol.* 122(4), 1342–1356. [doi:10.1152/jn.00357.2019](https://doi.org/10.1152/jn.00357.2019)  
*verified · read: abstract.* **Results.** Mouse gustatory-cortex neurons are broadly tuned (about 66% respond to 3–4 tastes), and responses move from taste identity to palatability. **Here.** The comparison point for W7's taste fields, where 37% of responsive neurons respond to 3–4 tastes (`results/taste.md`; chapter 9).

<a id="lin2021amygdala"></a>
**Lin, Mukherjee, Bernstein, Katz (2021).** Perturbation of amygdala-cortical projections reduces ensemble coherence of palatability coding in gustatory cortex. *eLife* 10, e65766. [doi:10.7554/eLife.65766](https://doi.org/10.7554/eLife.65766)  
*verified · read: abstract.* **Results.** Optogenetic perturbation of basolateral-amygdala input to gustatory cortex disrupts the coherent ensemble switch to palatability coding. **Here.** The identity-then-palatability timing behind W7's early and late epochs (`surveys/taste.md`).

<a id="staszko2020taste"></a>
**Staszko, Boughter, Fletcher (2020).** Taste coding strategies in insular cortex. *Exp. Biol. Med.* 245(5), 448–455. [doi:10.1177/1535370220909096](https://doi.org/10.1177/1535370220909096)  
*verified · read: abstract.* **Results.** A review of spatial and temporal taste coding in insular cortex. **Here.** Cited in `surveys/taste.md` for a hedonic organisation of taste; that reading is not confirmed by the abstract (§12.9).

<a id="kogan2024learning"></a>
**Kogan, Fontanini (2024).** Learning enhances representations of taste-guided decisions in the mouse gustatory insular cortex. *Curr. Biol.* 34(9), 1880–1892.e5. [doi:10.1016/j.cub.2024.03.034](https://doi.org/10.1016/j.cub.2024.03.034)  
*verified · read: abstract.* **Results.** Discrimination learning of overlapping tastes enhances how gustatory cortex represents the decision. **Here.** W10's search: no paper opened there uses noise-correlation signs to bound the dimension of a taste map.

<a id="lang2026linear"></a>
**Lang, Zheng, Blackwell, La Camera, Fontanini (2026).** Linear and categorical coding units in the mouse gustatory cortex drive population dynamics and behavior in taste decision-making. *eLife* 14, RP109313. [doi:10.7554/eLife.109313.3](https://doi.org/10.7554/eLife.109313.3)  
*partial (probable match) · read: abstract.* **Results.** Gustatory-cortex populations represent taste mixtures linearly during sampling and choices categorically before decisions, carried by distinct single-neuron types. **Here.** As Kogan and Fontanini; also relevant to mixture sessions in W10's plan.

<a id="fan2026locus"></a>
**Fan, To, Sciolino (2026).** Locus coeruleus activation transforms cortical taste representations. *Cell Rep.* 45(9), 117990. [doi:10.1016/j.celrep.2026.117990](https://doi.org/10.1016/j.celrep.2026.117990)  
*verified · read: abstract.* **Results.** Phasic locus-coeruleus activation strengthens the link between gustatory-cortex responses and palatability and stretches representations along a palatability axis, shifting all tastants except sucrose towards aversive. **Here.** The paper behind DANDI 002009, the taste dataset of W7 and W10.

<a id="henning1916geschmack"></a>
**Henning (1916).** The taste tetrahedron (*Die Qualitätenreihe des Geschmacks*, as commonly cited).  
*unverified · read: secondary (a 1916 abstract in* Mind*).* **Results.** Places the four taste qualities at the corners of a tetrahedron, with intermediate tastes on its surface. **Here.** W10's S7 (a hollow-sphere taste map) and the historical note of chapter 9.

## 12.8 Datasets

Datasets are cited by their versioned DOI, which pins the exact files analysed. Contents are as recorded in the project's surveys; a dataset the project analysed has *read: full*.

<a id="dandi000044"></a>
**DANDI 000044.** Grosmark, Buzsáki. Diversity in neural firing dynamics supports both rigid and learned hippocampal sequences. Version 0.261106.0236. [doi:10.48324/dandi.000044/0.261106.0236](https://doi.org/10.48324/dandi.000044/0.261106.0236)  
*verified · read: full.* Silicon-probe CA1 recordings of rats on novel 1.6 m linear tracks; also CRCNS hc-11. **Here.** The place-cell pipeline, theory predictions, intervals, certificates and Figure 1 (chapter 8). Its paper is `grosmark2016diversity`.

<a id="dandi000552"></a>
**DANDI 000552.** Huszár, Zhang, Blockus, Buzsáki. Version 0.261113.1035. [doi:10.48324/dandi.000552/0.261113.1035](https://doi.org/10.48324/dandi.000552/0.261113.1035)  
*verified · read: full.* CA1 in mice, open-field sessions, some with a linear track in the same recording. **Here.** W8's embedding dimension, open field against track.

<a id="dandi001958"></a>
**DANDI 001958.** Lee. Lee V1–CA1 project. Version 0.260829.0404. [doi:10.48324/dandi.001958/0.260829.0404](https://doi.org/10.48324/dandi.001958/0.260829.0404)  
*verified · read: full.* CA1 on a W-track over 4–7 run epochs per day with units sorted across the day. **Here.** W6's pooling of laps of the same cells.

<a id="dandi002009"></a>
**DANDI 002009.** Sciolino, Fan, To. Locus coeruleus activation transforms cortical taste representations. Version 0.260928.1442. [doi:10.48324/dandi.002009/0.260928.1442](https://doi.org/10.48324/dandi.002009/0.260928.1442)  
*verified · read: full.* Miniscope calcium imaging of mouse gustatory cortex, four tastants, with LC stimulation. **Here.** W7 and W10 (chapter 9).

<a id="dandi000056"></a>
**DANDI 000056.** Peyrache, Lacroix, Petersen, Buzsáki. Internally organized mechanisms of the head direction sense. Version 0.261106.1949. [doi:10.48324/dandi.000056/0.261106.1949](https://doi.org/10.48324/dandi.000056/0.261106.1949)  
*verified · read: partial (surveyed).* Anterodorsal thalamus and postsubiculum, wake and sleep, with per-cell head-direction labels. **Here.** Ring-ready candidate for the TOOL track.

<a id="dandi000939"></a>
**DANDI 000939.** Duszkiewicz, Skromne Carrasco, Peyrache. Large-scale recordings of head direction cells in mouse postsubiculum. Version 0.261016.2310. [doi:10.48324/dandi.000939/0.261016.2310](https://doi.org/10.48324/dandi.000939/0.261016.2310)  
*verified · read: partial (surveyed).* Postsubiculum in open field and sleep, many head-direction cells per session. **Here.** The first-ranked ring dataset in the data survey.

<a id="dandi000987"></a>
**DANDI 000987.** Mehrotra, Skromne Carrasco, Peyrache. Freely moving mouse retrosplenial cortex recordings. Version 0.261003.2342. [doi:10.48324/dandi.000987/0.261003.2342](https://doi.org/10.48324/dandi.000987/0.261003.2342)  
*verified · read: partial (surveyed).* Retrosplenial cortex, open field and sleep; head direction stored under `acquisition`. **Here.** Motivates the loader fix in the data survey.

<a id="dandi001676"></a>
**DANDI 001676.** Skromne Carrasco, Viejo, Peyrache. Months-long stability of the head-direction system. Version 0.251205.2137. [doi:10.48324/dandi.001676/0.251205.2137](https://doi.org/10.48324/dandi.001676/0.251205.2137)  
*verified · read: partial (surveyed).* One-photon calcium imaging of postsubiculum over weeks. **Here.** Needs a calcium reader (data survey).

<a id="dandi001699"></a>
**DANDI 001699.** Moore, Duszkiewicz, Asiminas, Dudchenko, Peyrache, Wood. Altered developmental profile of the head-direction signal in a rat model of fragile X syndrome. Version 0.260917.2322. [doi:10.48324/dandi.001699/0.260917.2322](https://doi.org/10.48324/dandi.001699/0.260917.2322)  
*verified · read: partial (surveyed).* Rat postsubiculum, two genotypes, cue rotation. **Here.** Ring candidate; compares genotypes.

<a id="dandi000582"></a>
**DANDI 000582.** Sargolini et al. Conjunctive representation of position, direction, and velocity in entorhinal cortex. Version 0.251111.2151. [doi:10.48324/dandi.000582/0.251111.2151](https://doi.org/10.48324/dandi.000582/0.251111.2151)  
*verified · read: partial (surveyed).* Rat medial entorhinal cortex in an open field, 1–19 cells at once. **Here.** Single grid cells only; not enough for a torus.

<a id="dandi001701"></a>
**DANDI 001701.** Aery Jones, Low, Cho, Giocomo. Entorhinal cortex represents task-relevant remote locations independent of CA1. Version 0.261202.2034. [doi:10.48324/dandi.001701/0.261202.2034](https://doi.org/10.48324/dandi.001701/0.261202.2034)  
*verified · read: partial (surveyed).* Neuropixels in entorhinal cortex and hippocampus during an X-maze task. **Here.** Large populations; a torus is not guaranteed in a maze.

<a id="dandi000053"></a>
**DANDI 000053.** Mallory, Hardcastle, Campbell, Attinger, Low, Raymond, Giocomo. Recordings from medial entorhinal cortex during linear track and open exploration. Version 0.210819.0345. [doi:10.48324/dandi.000053/0.210819.0345](https://doi.org/10.48324/dandi.000053/0.210819.0345)  
*verified · read: partial (surveyed).* Tetrodes in the open field and Neuropixels on a virtual track. **Here.** Grid candidate in the survey.

<a id="dandi000943"></a>
**DANDI 000943.** Clark. Clark and Nolan (2024), task-anchored grid cell firing. Version 0.240614.0754. [doi:10.48324/dandi.000943/0.240614.0754](https://doi.org/10.48324/dandi.000943/0.240614.0754)  
*verified · read: partial (surveyed).* Mouse MEC, open field and virtual track; no sorted spikes in the files read. **Here.** Not usable now.

<a id="dandi000785"></a>
**DANDI 000785.** Daste, Pham, Pierré, Fleischmann. Projection-specific routing of odor information in the olfactory cortex. Version 0.260520.1603. [doi:10.48324/dandi.000785/0.260520.1603](https://doi.org/10.48324/dandi.000785/0.260520.1603)  
*verified · read: partial (listed).* Two-photon calcium imaging of piriform cortex with odour panels. **Here.** Candidate for smell (plan item G).

<a id="dandi000167"></a>
**DANDI 000167.** Daste, Pierré, Pham. Two photon calcium imaging of mice piriform cortex under passive odor presentation. Version 0.230720.2001. [doi:10.48324/dandi.000167/0.230720.2001](https://doi.org/10.48324/dandi.000167/0.230720.2001)  
*verified · read: partial (listed).* A small piriform dataset. **Here.** A first look at smell.

<a id="dandi000897"></a>
**DANDI 000897.** Neupane, Fiete, Jazayeri. Mental navigation, NHP entorhinal cortex. Version 0.240605.1710. [doi:10.48324/dandi.000897/0.240605.1710](https://doi.org/10.48324/dandi.000897/0.240605.1710)  
*verified · read: partial (surveyed).* Primate entorhinal cortex during mental navigation among six landmarks; no sorted units in the files read. **Here.** A non-sensory map for later.

<a id="dandi001275"></a>
**DANDI 001275.** Neupane. Mental navigation, primate PPC. Draft version (no DOI). [dandiarchive.org/dandiset/001275](https://dandiarchive.org/dandiset/001275)  
*verified · read: partial (surveyed).* Primate parietal cortex during the same task. **Here.** As 000897.

<a id="grosmark2016hc11"></a>
**CRCNS hc-11.** Grosmark, Long, Buzsáki. Recordings from hippocampal area CA1, PRE, during and POST novel spatial learning. [crcns.org/data-sets/hc/hc-11](https://crcns.org/data-sets/hc/hc-11)  
*partial · read: not recorded.* The same recordings as DANDI 000044. **Here.** Named as the original release in the results pages. The year in the entry is the paper's, not the release date.

<a id="peyrache2015th1"></a>
**CRCNS th-1.** Peyrache, Petersen, Buzsáki. Extracellular recordings from multi-site silicon probes in the anterior thalamus and subicular formation of freely moving mice. [crcns.org/data-sets/thalamus/th-1](https://crcns.org/data-sets/thalamus/th-1)  
*partial · read: not recorded.* **Here.** The data survey thinks DANDI 000056 republishes it; DANDI names the same paper (Peyrache et al. 2015), which supports that but does not prove the files are the same.

<a id="gardner2022data"></a>
**Gardner et al. (2022), dataset.** Toroidal topology of population activity in grid cells. Figshare. [doi:10.6084/m9.figshare.16764508.v6](https://doi.org/10.6084/m9.figshare.16764508.v6)  
*verified · read: not recorded.* **Here.** The one public dataset known to show a torus; the right check for a grid-cell analysis. Format and size not checked.

## 12.9 Discrepancies found while checking

These are records, not corrections: each belongs to the workstream that owns the note.

1. **DANDI 000044's authors.** DANDI names Grosmark and Buzsáki (paper: `grosmark2016diversity`); the docstring of `examples/place_cells_dandi_000044.py` names Huszár et al., the authors of 000552. (Also found by the TOOL thread on 3 December.)
2. **DANDI 000056 and CRCNS th-1.** The data survey calls the match "unverified"; DANDI's record names Peyrache et al. 2015 as the describing paper, the same paper as th-1. Likely the same recordings; file-level identity not checked.
3. **Staszko et al. 2020.** Cited for "a hedonic rather than taste-quality organisation"; its abstract describes a review of spatiotemporal taste coding in insular cortex. The full text was not read.
4. **Journal versions of preprints.** Bukh and Jeffs is published (SIAM J. Discrete Math. 2023); the literature review cites only arXiv. Curto et al. 2017, Kunin et al. 2023, Govc–Skraba, Fasy et al. and Tancer are cited by both, consistently.
5. **Online versus volume years.** OpenAlex dates Cohen-Steiner et al. 2006, Wagner 2010, Jeffs (DCG) 2023, Lienkaemper et al. 2016, Rybakken et al. 2018 and Tancer 2012 (online first); the entries use the volume year and say so where it differs from the repository's.
6. **Imaging method of DANDI 002009.** The article's data table and chapter 9 said "two-photon"; `surveys/taste.md`, the loader's docstring and the dataset's paper (`fan2026locus`) say miniscope imaging. Corrected to "miniscope" in the article and chapter 9 in this change, since both belong to the manuscript.
7. **Unresolved short citations.** "Lang et al. 2026" and "Kogan & Fontanini 2024" have no titles in the repository; the entries are the matches found (the first marked partial).

## 12.10 Mentioned but not catalogued

Three mentions are too incomplete to make an entry without guessing: a 2026 Zenodo preprint by W. Liu on closed convexity (noted as not peer reviewed and not checked), a 2026 SSRN preprint on canonical forms in high dimension, and Mnëv–Sturmfels universality (named only through Kunin et al.). nLab's "nerve theorem" page is a secondary source, not a work. If a note starts to rely on any of these, it gets an entry.

## Exercises

1. Pick a cited claim in [`../claims.md`](../claims.md) (tier *cited*). Find its entry here. Is the reading depth enough to support the claim as used? What would you need to read to move it to *statement*?
2. In Worked example 12.A, add the word $\{0,1\}$ to the gap code. Is the result an interval code on a sampled line? With open intervals and every point observed? Check with `is_interval_code`.
3. `--scan` matches "Surname (Year)" patterns. Write a sentence that cites a real work but that `--scan` would miss, and one that `--scan` flags although it cites nothing. What does this say about making `--scan` blocking?
4. A dataset's DANDI draft changes after an analysis. Which field of the entry tells you what was analysed, and what should a results page record to make the analysis reproducible?

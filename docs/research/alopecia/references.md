# Alopecia research: reference registry

A reference enters the **trusted registry** only after both of the following checks.
Passing the first does not imply passing the second.

1. **Bibliographic verification.** The exact title, author list, journal, year, DOI,
   and PMID/PMCID where they exist, are checked against PubMed or Europe PMC.
2. **Evidence assessment, per use.** For each model mechanism or parameter the reference
   is cited for, it must be checked:
   - whether the publication actually supports that claim;
   - in which species, anatomical site, experimental system and cell or tissue type;
   - with which measurement method;
   - whether it is primary research, a review or a clinical study.

   This is recorded with the citing mechanism, not here, because one paper can be good
   evidence for one claim and inappropriate for another.

Nothing marked *unverified* may set a model parameter or support a mechanism's review.

## Status

| # | Reference | Type | Bibliographic status | Identifiers |
|---|---|---|---|---|
| R1 | Paus R, Cotsarelis G. *The biology of hair follicles.* N Engl J Med 1999. | Review | Unverified | — |
| R2 | Halloy J, Bernard BA, Loussouarn G, Goldbeter A. *Modeling the dynamics of human hair cycles by a follicular automaton.* Proc Natl Acad Sci USA 2000. | Primary (computational and human data) | Unverified | — |
| R3 | Al-Nuaimi Y, Goodfellow M, Paus R, Baier G. *A prototypic mathematical model of the human hair cycle.* J Theor Biol 2012. | Primary (computational) | Unverified | — |
| R4 | Plikus MV et al. *Cyclic dermal BMP signalling regulates stem cell activation during hair regeneration.* Nature 2008. | Primary (mouse) | Unverified | — |
| R5 | Plikus MV et al. *Self-organizing and stochastic behaviors during the regeneration of hair stem cells.* Science 2011. | Primary (mouse, computational) | Unverified | — |
| R6 | Müller-Röver S et al. *A comprehensive guide for the accurate classification of murine hair follicles in distinct hair cycle stages.* J Invest Dermatol 2001. | Methods (mouse) | Unverified | — |
| R7 | Headington JT. *Telogen effluvium: new concepts and review.* Arch Dermatol 1993. | Review (human) | Unverified | — |
| R8 | Gilhar A, Etzioni A, Paus R. *Alopecia areata.* N Engl J Med 2012. | Review (human) | Unverified | — |
| R9 | Xing L et al. *Alopecia areata is driven by cytotoxic T lymphocytes and is reversed by JAK inhibition.* Nat Med 2014. | Primary (mouse mechanism; mouse and human skin molecular data; 3 patients treated with ruxolitinib) | **Verified** 2026-12-09 by the project owner (PubMed) | DOI 10.1038/nm.3645 · PMID 25129481 · PMCID PMC4362521 |
| R10 | Garza LA et al. *Prostaglandin D2 inhibits hair growth and is elevated in bald scalp of men with androgenetic alopecia.* Sci Transl Med 2012. | Primary (human scalp and mouse) | Unverified | — |
| R11 | Harries MJ, Paus R. *The pathogenesis of primary cicatricial alopecias.* Am J Pathol 2010. | Review | Unverified | — |

### Notes from verification

- **R9:** an excellent mechanistic reference, but **not a clinical efficacy trial**. The
  causal mechanism was demonstrated in mouse models; the human treatment evidence is three
  patients. Mechanisms citing it for human efficacy must say so and carry a
  species-transfer annotation.

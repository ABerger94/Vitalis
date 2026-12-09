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
| R1 | Paus R, Cotsarelis G. *The biology of hair follicles.* N Engl J Med 1999;341(7):491–497. | Review | Verified 2026-12-09 (Europe PMC; bibliographic only, by the AI assistant) | DOI 10.1056/NEJM199908123410706 · PMID 10441606 |
| R2 | Halloy J, Bernard BA, Loussouarn G, Goldbeter A. *Modeling the dynamics of human hair cycles by a follicular automaton.* Proc Natl Acad Sci USA 2000;97(15):8328–8333. | Primary (computational and human data) | Verified 2026-12-09 (Europe PMC; bibliographic only, by the AI assistant) | DOI 10.1073/pnas.97.15.8328 · PMID 10899998 · PMCID PMC26947 |
| R3 | Al-Nuaimi Y, Goodfellow M, Paus R, Baier G. *A prototypic mathematical model of the human hair cycle.* J Theor Biol 2012;310:143–159. | Primary (computational) | Verified 2026-12-09 (Europe PMC; bibliographic only, by the AI assistant) | DOI 10.1016/j.jtbi.2012.05.027 · PMID 22677396 |
| R4 | Plikus MV, Mayer JA, de la Cruz D, et al. *Cyclic dermal BMP signalling regulates stem cell activation during hair regeneration.* Nature 2008;451(7176):340–344. | Primary (mouse) | Verified 2026-12-09 (Europe PMC; bibliographic only, by the AI assistant) | DOI 10.1038/nature06457 · PMID 18202659 · PMCID PMC2696201 |
| R5 | Plikus MV, Baker RE, Chen CC, et al. *Self-organizing and stochastic behaviors during the regeneration of hair stem cells.* Science 2011;332(6029):586–589. | Primary (mouse, computational) | Verified 2026-12-09 (Europe PMC; bibliographic only, by the AI assistant) | DOI 10.1126/science.1201647 · PMID 21527712 · PMCID PMC3321266 |
| R6 | Müller-Röver S, Handjiski B, van der Veen C, et al. *A comprehensive guide for the accurate classification of murine hair follicles in distinct hair cycle stages.* J Invest Dermatol 2001;117(1):3–15. | Methods guide (mouse; indexed as a review) | Verified 2026-12-09 (Europe PMC; bibliographic only, by the AI assistant) | DOI 10.1046/j.0022-202x.2001.01377.x · PMID 11442744 |
| R7 | Headington JT. *Telogen effluvium. New concepts and review.* Arch Dermatol 1993;129(3):356–363. | Review (human) | Verified 2026-12-09 (Europe PMC; bibliographic only, by the AI assistant) | DOI 10.1001/archderm.129.3.356 · PMID 8447677 |
| R8 | Gilhar A, Etzioni A, Paus R. *Alopecia areata.* N Engl J Med 2012;366(16):1515–1525. | Review (human) | Verified 2026-12-09 (Europe PMC; bibliographic only, by the AI assistant) | DOI 10.1056/NEJMra1103442 · PMID 22512484 |
| R9 | Xing L, Dai Z, Jabbari A, et al. *Alopecia areata is driven by cytotoxic T lymphocytes and is reversed by JAK inhibition.* Nat Med 2014;20(9):1043–1049. | Primary (mouse mechanism; mouse and human skin molecular data; 3 patients treated with ruxolitinib) | **Verified** 2026-12-09 by the project owner (PubMed) | DOI 10.1038/nm.3645 · PMID 25129481 · PMCID PMC4362521 |
| R10 | Garza LA, Liu Y, Yang Z, et al. *Prostaglandin D2 inhibits hair growth and is elevated in bald scalp of men with androgenetic alopecia.* Sci Transl Med 2012;4(126):126ra34. | Primary (human scalp and mouse) | Verified 2026-12-09 (Europe PMC; bibliographic only, by the AI assistant) | DOI 10.1126/scitranslmed.3003122 · PMID 22440736 · PMCID PMC3319975 |
| R11 | Harries MJ, Paus R. *The pathogenesis of primary cicatricial alopecias.* Am J Pathol 2010;177(5):2152–2162. | Review | Verified 2026-12-09 (Europe PMC; bibliographic only, by the AI assistant) | DOI 10.2353/ajpath.2010.100454 · PMID 20889564 · PMCID PMC2966773 |

### Notes from verification

- **R9:** an excellent mechanistic reference, but **not a clinical efficacy trial**. The
  causal mechanism was demonstrated in mouse models; the human treatment evidence is three
  patients. Mechanisms citing it for human efficacy must say so and carry a
  species-transfer annotation.
- **R1–R8, R10, R11 (2026-12-09):** title, authors, journal, year, volume, pages and
  identifiers matched in Europe PMC by the AI assistant, with the owner's authorization.
  This is the bibliographic check only. No reference has yet been assessed as support for
  any claim; that happens per use, with the citing component.
- **R2:** the same authors published a follow-up (*The follicular automaton model: effect
  of stochasticity and of synchronization of hair cycles.* J Theor Biol 2002;214(3):
  469–479, DOI 10.1006/jtbi.2001.2474, PMID 11846603). It is not in the registry; add it
  only if a component cites it.
- **R6:** PubMed indexes it as a review; it is a staging guide for mouse follicles, useful
  for classification, not for human parameter values.
- **R2, evidence notes (full text read 2026-12-09, owner-supplied PDF):** primary
  human-scalp phototrichogram data (Courtois cohort; 10 men, about 100 follicles each,
  monthly for 144 months), reported as per-phase duration means and spreads for three
  subjects, with catagen merged into telogen. Funded by L'Oréal, whose researchers are
  co-authors. Suitable for calibrating phase durations; its phase-fraction curves come
  from the same follicles and are not independent validation. Details and caveats in
  [follicle-cycle-spec.md](follicle-cycle-spec.md) §3.1.

# Review 19 response

Integrated on 26 November 2026 into `technical_report.qmd`, after the state before this review was committed (906d677) and pushed.

- The fresh export passes the CCIP checks. The Summary is 360 rendered words, the limit.
- The only warning is still that the Discussion runs to 5 pages.
- Next copy for feedback: `technical_report_review_20.docx`. The annotated review 19 is unchanged.

## Tracked changes

All accepted, with these repairs:

- **Summary.**
  - "developed here", "however" and "(<0.02 CPUE)" are added.
  - The closing sentence now ends "… decisions and a strong case for further development". I dropped "build" to stay within 360 words.
- **Discussion.**
  - "recent evidence and crew knowledge organised by habitat", "detections", "Every deferral of a cull dive", "the stage of the outbreak", "earlier tows", "manta tow time", "realised CPUE", "25 voyages of testing", "The connectivity and metapopulation component of the project" and "(or reduce the perceived feasibility)" are added.
  - "and outbreaks suppressed" is added, along with your hedged wording in the strategic-questions paragraph ("may be able to answer", "could compare", "at the finer spatial scales developed in this project").
  - "(~4x increase)" became "about 4 times the 2.1 …", computed inline from the table.
- **Redeployed ghost-dive time (fidelity repair).** "These 8.2 ghost dives would be redeployed elsewhere, more than making up for any missed aggregations" became "the time freed from those ghost dives would be redeployed to search elsewhere, which could more than make up for the aggregations missed; the field trial and season-long recording should test this". The back-test did not measure what redeployed time finds.
- **Deferred sites.** You deleted "a later find may be new growth", which left "would separate these outcomes" with nothing to refer to. The sentence now reads "would measure how often that happens".
- **Figure X.** This now cites the larval-concentration figure (Figure E1).
- **Final outputs.** The retained-comparisons sentence is deleted.

## Comments

| ID | Comment | Response |
|---|---|---|
| c95 | Add the COTS strategic management framework (GBRMPA 2020) | Added: GBRMPA (2020) *Crown-of-thorns starfish strategic management framework*, Townsville. It is cited with Plagányi et al. 2020 and Matthews et al. 2024. The e-library record (handle 11017/3621) was checked. |
| c104, c105 | Placeholders for field-trial results and a brief methods outline (report due 15 January) | New Methods subsection "Field trial of the workflow". It outlines the design: one voyage with at least three follow-up reefs; the A–C zone towed first, then the rest; flagged dives made last; what to record per dive and per tow; the comparisons; and shadow scoring of normal voyages. A new Results section, "Field trial of the proposed workflow", lists what to report. Both carry `[TO WRITE]`/`[TO CONFIRM]` markers. The Discussion now points to the trial Results. |
| c110 | Give appendix tables and figures a prefix | `build_ccip_report.py` now numbers appendix captions by appendix (Table A1, Table B1, Figure C1, Table D2, …) with their own Word SEQ fields. In-text references show the same labels, for example "(Table C5)". Main-body Figures 1–7 and Tables 1–2 keep plain numbers, and the List of Figures/Tables still shows only those. |
| c126 | The irruptions paper | Cited: Stewart et al. 2026a, the reef-level irruption hindcast. |
| c142 | Reusability of the hydrodynamic and connectivity models | New paragraph: the framework could generate six to ten years of fine-scale connectivity networks to study the fifth-wave build-up, carry coral larval biology through the same particle tracks for coupled COTS–coral connectivity, and be applied to other primary-outbreak regions such as the Swain Reefs and the Torres Strait. |
| c149 | Need a place to host | No change; Data Accessibility and Appendix A keep the repository `[TO CONFIRM]`. |
| c152 | Outcomes too dense; tone pass | Outcomes & Impact Pathway is rewritten with `voice.md`: shorter paragraphs, each opening with its claim. The trial design moved to the new Methods placeholder. Outcomes keeps two pages. |
| c167 | Respect the line-spacing changes (References) | The builder now gives every reference entry your setting (6 pt after, 1.15 lines), so it survives each export. |

## Still open

- Field-trial results (after 6–10 January 2027) and the connectivity network figure.
- A repository to host the code and products.
- Copyright owner, back-cover position title, and the JCU and QUT campus cities.

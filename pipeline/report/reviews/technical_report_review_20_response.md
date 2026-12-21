# Review 20 response, with the appendix review

Integrated on 26 November 2026 into `technical_report.qmd`.

- The fresh export passes the CCIP checks: Summary 360 words, Conclusions under 300.
- The only warning is still that the Discussion runs to 5 pages.
- The report fell from 93 to 76 pages. The appendices fell from about 11,500 to about 7,400 words of prose, and now run to 35 pages including figures.
- Next copy for feedback: `technical_report_review_21.docx`.

## Main text (tracked changes and comments)

- **Cover.**
  - Marc Koh is added with affiliations 2 and 4.
  - Affiliation 4 is now Griffith University, and GBRMPA moves to 5, so Isobel Ryan is ⁵.
  - The suggested citation and the cover metadata are updated.
  - **c1:** I have not confirmed the campus; affiliation 4 reads "Griffith University, [TO CONFIRM: campus], Queensland, Australia".
- **Methods.** You deleted the "Cull and surveillance search products" heading and moved its paragraph up into the field-trial section. That paragraph describes the 2027 ranking, so I placed it at the end of the ranking section instead, after "Two safeguards …". **Check** that this is where you want it.
- **Outcomes.** Your edits are in, with grammar fixes:
  - "realistic intended outcomes";
  - "the vehicle for more efficient responses";
  - "open question";
  - the 10–15% targets "seem reasonable given the back-test results";
  - "that underpin the final product";
  - Malu feedback extending the preliminary habitat model into the Cape Grenville sector and Torres Strait reefs;
  - "over subsequent voyages";
  - "at much finer resolution than other modelling frameworks currently offer";
  - "scenarios developed in collaboration with GBRMPA".
- **Conclusions.**
  - Your additions are in: generate habitat predictions, "main tactical result", "season-long recording will be needed", the future-research sentences, larval-connectivity products, and multi-year, coral-coupled and Swains/Torres Strait hydrodynamic extensions.
  - Two sentences were tightened to keep the section under 300 words.
- **c140, c242.** Data Accessibility and Appendix A now give the GitHub URLs:
  - sammatthews990/COTS-Fine-Scale-SDM for the habitat and search pipeline;
  - open-AIMS/COTSMod-Calibration for the population-model calibration;
  - open-AIMS/COTSMod.jl for the model itself.

  Layers are "to be deposited in a data repository with a DOI [TO CONFIRM: e.g. Zenodo …]".
- **c143.** Now reads "generate fine-scale habitat predictions and combine them …".
- **c241.** Output F now reads: delivered for one of the four clusters (far northern GBR around Lizard Island), with the connectivity network in preparation; the other three clusters were not completed.
- **Appendix A.** "Remaining actions for future research projects", with your deletions.
- **c236.** All tables, including appendix tables, now get full borders on export (`build_ccip_report.py`).
- **Long sentences.** Four flagged main-text sentences were split (habitat-model evaluation, mechanisms paragraph, strategic scenarios).

## Appendix review

Each section was judged on whether a reader needs it to check or reproduce something in the main report. Removed text is kept in `technical_report_archived_sections.qmd` and its rendered `.docx`. That document has two parts: (1) sections cut whole; (2) the full original text of every section that was shortened. Nothing is lost, and git history also holds the pre-cut version (commit 906d677 plus review 19 changes).

| Appendix and section | Decision | Reason |
|---|---|---|
| A Outputs, Work Plan, reproducibility | Kept, shortened | The layers table drops the within-reef, first density-aware and recent-CPUE products, which are no longer delivered as options. GitHub links and output F updated. |
| B intro | Kept; evaluation-purpose table archived | It repeated the Evaluation design text. |
| B Data and predictors | Kept, tone pass | Predictor table retained. |
| B Habitat models and mapped layers | Kept, condensed | Hyperparameters, coverage and convergence kept; manta and history layers in one paragraph each. |
| B Cull-site rank | Kept, condensed | The duplicated variable definitions and the November class-history note are removed; the equations and coefficients table stay. |
| B Evaluation design | Kept, condensed | The tow-geometry effort method is archived with its results. |
| B Exploration zones | Kept | Product definition; zone sizes moved here from the archived 2027 classes section. |
| B Limits | Kept, shortened | — |
| C Habitat layers | Kept, shortened | Overview map and Table C1 support the Results AUC. |
| C Recent evidence; Retention and tow effort | Merged as "Cull-site selection" | One figure and two paragraphs. The ≥0.02 tables, the season-by-season table, the site-rule and workflow table and the manta-effort table are archived. The Discussion now cites Table 2 for the site-rule comparison. |
| C Cull history and reefs without recent evidence | **Archived** | The history layer is not used by the recommended product. |
| C Manta surveillance | Kept, shortened | The figure supports the Results claim; the two tables are archived and their key numbers kept in the text. |
| C The 2027 priority classes | **Archived** | Describes within-reef classes, no longer the product; zone sizes moved to B. |
| C Three alternatives to the ranking | **Archived** | Recent CPUE was removed from the main text in review 17. |
| D Definitions, ghost-dive sources, tow zone | Kept, tone pass | They support the Results. |
| D Results under each setting | **Archived** | Its within-reef table is superseded by Table 2 and the density-aware tables. |
| D Density-aware classes and v2 | Merged and condensed | v1 reduced to the share equation and one sentence; v2 keeps reef density, site classes, the layer comparison, the workflow table (now v2 rows only) and the ghost-per-miss figure. The dense-reef (Batt NE) discussion is archived. |
| D Field trial and monitoring | Shortened | The design now lives in the Methods placeholder; the power result, voyage table and adoption targets stay. |
| E Hydrodynamic model | Kept | Your modellers' detail; a duplicated concentration paragraph is removed. |
| E Larval settlement and concentration | Kept, condensed | Both figures retained. |
| E Population model and calibration | Kept, condensed | Six paragraphs became four. |
| E Reefs outside the calibration score | Kept | Verbatim. |
| E Projections | Kept, condensed | — |
| E Planned historical and fifth-wave assessments | **Archived** | The Discussion covers this. |
| E Limits | Kept, shortened | — |

All kept prose was rewritten with `voice.md`: each paragraph opens with its claim, numbers are cut to the headline ones, and pipeline vocabulary is replaced where possible. The writing checker flags no appendix sentences.

## Still open

- Griffith University campus for Marc Koh.
- Data repository and DOI for the layers; release tags for the GitHub repositories.
- Field-trial results and the connectivity network figure.
- Copyright owner, back-cover position title, and the JCU and QUT campus cities.

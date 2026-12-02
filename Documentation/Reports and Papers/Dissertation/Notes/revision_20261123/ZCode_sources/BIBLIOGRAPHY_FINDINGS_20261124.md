# Bibliography check against publisher records — live `thesis.bib`, 2026-11-24 (easteregg2)

Method: every entry of `Documentation/Reports and Papers/Dissertation/Final/thesis.bib` that has a DOI was compared with its Crossref publisher-deposited record (family names, given names, page range, title, year, volume). The file was read only; scripts, cached records, and `compare_result.json` are in `D:\temp\zcode_dissertation_review\session_20261122\bibcheck\`.

**Result: 147 entries carry a DOI; 25 have at least one discrepancy; 2 DOIs do not resolve.** No year mismatches and no misspelled surnames were found. The errors are 24 wrong first names across 15 entries, 6 wrong titles, 4 wrong page ranges, 2 wrong volumes, 4 wrong author lists, and 1 DOI that points to another paper. Every entry the other review flagged is confirmed.

Line numbers refer to `thesis.bib`. "…" omits text identical on both sides.

| bib key | line | field | bib value | publisher value | DOI |
|---|---|---|---|---|---|
| hunt_development_2017 | 2 | volume | `Volume 11 - 2017` | `11` | 10.3389/fnbot.2017.00018 |
| rybak_modelling_2006 | 1171 | pages | 627--639 | 617-639 | 10.1113/jphysiol.2006.118703 |
| rybak_organization_2015 | 1195 | given name | Dougherty, Kevin J. | Dougherty, Kimberly J. | 10.1523/ENEURO.0069-15.2015 |
| akay_degradation_2014 | 1268 | given name | Tourtellotte, William G. | Tourtellotte, Warren G. | 10.1073/pnas.1419045111 |
| akay_relative_2021 | 1341 | title | … An Overview | … Opportunities for Discovery in the Age of Molecular Science | 10.3390/ijms22031467 |
| nourse_sns_2023 | 1364 | given name | Jackson, Axel | Jackson, Clayton | 10.3390/biomimetics8020247 |
| nourse_analyzing_2019 | 1375 | authors | 4 listed, including Hunt, Alexander J. | Nourse, Szczecinski, Haustein, Bockemühl, Büschges, Quinn | 10.1007/978-3-030-24741-6_34 |
| nourse_analyzing_2019 | 1375 | title | … Coordination in Stick Insect | … Coordination in Drosophila | same |
| li_neural_2016 | 1385 | title | … Controls Steering of a Robot | … Controls Walking of a Bipedal Model | 10.1007/978-3-319-42417-0_14 |
| li_neural_2016 | 1385 | given name | Li, Chenhui | Li, Wei | same |
| hilts_dynamic_2019 | 1395 | title | … Similar to Human Test Subjects | … Similar to an Analogous Classical Controller | 10.1109/LCSYS.2018.2871126 |
| wang_myosim_2022 | 1429 | pages | 10410--10417 | 8104-8111 | 10.1109/ICRA46639.2022.9811684 |
| ugurlu2019stable | 1451 | DOI unresolved | 10.1109/TII.2018.2849330 | no record in the DOI system | same |
| winters1990 | 1495 | pages | 63--93 | 69-93 | 10.1007/978-1-4613-9030-5_5 |
| martens_framework_2018 | 1507 | title | A Sensor-Less Torque Control Interface for Pneumatic Muscle Actuators | A Novel Framework for a Systematic Integration of Pneumatic-Muscle-Actuator-Driven Joints into Robotic Systems Via a Torque Control Interface | 10.3390/act7040082 |
| martens_framework_2018 | 1507 | authors | Martens, Martin; Passon, Alexander; Boblan, Ingo | Mirco Martens; Thomas Seel; Johannes Zawatzki; Ivo Boblan | same |
| morton_cerebellar_2006 | 1569 | DOI unresolved | 10.1523/JNEUROSCI.2617-06.2006 | no record in the DOI system | same |
| li_bipedal_2017 | 1645 | given name | Li, Wansheng | Li, Wei | 10.1088/1748-3190/aa8290 |
| cofer_animatlab_2010 | 1667 | DOI resolves to another paper | AnimatLab, Cofer et al., 187(2): 280-288 | Paterson et al., mirror-chamber and elevated-plus-maze tests in mice, 188(1): 62-70 | 10.1016/j.jneumeth.2010.02.005 |
| audet_mads_2006 | 1700 | volume, pages | 16, 988--1015 | 17, 188-217 | 10.1137/040603371 |
| frey_legged_2026 | 1713 | given names | Mattamala, Roi; Osborne, Michael A. | Mattamala, Matías; Osborne, Maike | 10.1126/scirobotics.aee0787 |
| frey_legged_2026 | 1713 | article ID (minor) | aee0787 | eaee0787 | same |
| ha_learning_2025 | 1723 | title | … and future challenges | … and future perspectives | 10.1177/02783649241312698 |
| zhagiparova_recent_2025 | 1731 | given names | Zhagiparova, Altynai; Golubev, Viktor; Kim, Daekyu | Zhagiparova, Aliya; Golubev, Vladimir; Kim, Daewon | 10.3390/act14120582 |
| grummer_multilevel_2024 | 1783 | given name | Jackson, Christian B. | Jackson, Clayton B. | 10.1007/978-3-031-72597-5_26 |
| armstead_design_2025 | 1795 | given names | Armstead, Bryson; Jackson, Christian | Armstead, Benjamin L.; Jackson, Clayton B. | 10.1007/978-3-032-07448-5_6 |
| li_controller_2024 | 1815 | given names | Li, Yinlong; Jiang, Yinlai; Hosoda, Kou | Li, Yiqi; Jiang, Yelin; Hosoda, Koh | 10.3389/frobt.2024.1449721 |
| arreguit_farms_2023 | 1844 | given names | Arreguit, Javier; Tata Ramalingasetty, Shruthi | Arreguit, Jonathan; Tata Ramalingasetty, Shravan | 10.1101/2023.09.25.559130 |
| haeufle_benefit_2018 | 1864 | authors | Haeufle; Schmortte, Benjamin; Geyer; Seyfarth, Andre | Haeufle; Schmortte, Birgit; Geyer; Müller, Roy; Schmitt, Syn | 10.3389/fncom.2018.00080 |
| ichimura_pathological_2019 | 1874 | given name | Yamazaki, Tetsuro | Yamazaki, Tadashi | 10.3389/fnbot.2019.00079 |
| fukuoka_autonomous_2021 | 1884 | authors | Fukuoka, Yasuhiro; Habu, Yasuyuki; Inoue, Ning | Fukuoka, Yasuhiro; Habu, Yasushi; Inoue, Kouta; Ogura, Satoshi; Mori, Yoshikazu | 10.1177/17298814211044936 |

## Entries that need a decision

Four entries carry the DOI, volume, and pages of one paper but the title or author list of another.

- `cofer_animatlab_2010`: DOI `10.1016/j.jneumeth.2010.01.005` matches the entry with no discrepancy.
- `martens_framework_2018`: the bib's title and surnames fit a different real paper by Martens, Passon, and Boblan, "A sensor-less approach of a torque controller for pneumatic muscle actuator driven joints" (ICCAR 2017, pp. 477-482, DOI `10.1109/ICCAR.2017.7942742`).
- `li_neural_2016`, `hilts_dynamic_2019`, `nourse_analyzing_2019`: the bib's titles match nothing in Crossref title searches.
- `ugurlu2019stable`: the nearest real record is `10.1109/TII.2019.2916228`, "Stable Control of Force, Position, and Stiffness for Robot Joints Powered via Pneumatic Muscles", by Ugurlu, Forni, Doppmann, Sariyildiz, and Morimoto, 15(12): 6270-6279.
- `morton_cerebellar_2006`: DOI `10.1523/JNEUROSCI.2622-06.2006` matches the entry's title, authors, volume 26(36), and pages 9107-9116.
- `seth_opensim_2011`: a `@misc` with title, author, and year only; these match `10.1016/j.piutam.2011.04.021` (Procedia IUTAM 2: 212-232, 2011), identified by title search.

The wrong first names sit on correct surnames. They should be copied from the publisher records (cached in `bibcheck\`), not patched from memory.

## Smaller items

- `molkov_mechanisms_2015`: issue 6 in the bib, 5 in the record.
- `hunt_modeling_2017-1`: duplicates `hunt_modeling_2017`.
- `shinohara_mechanisms_2025`: the pages field holds the bioRxiv posting ID.
- Missing pages or volume: `asano_design_2017`, `aksoz_design_2019`, `windhorst_spinal_2022`, `ha_learning_2025`, `armstead_design_2025`, `fukuoka_autonomous_2021`.
- `martens_modeling_2017`: has an erratum, Actuators 7(1): 9.

## Coverage

- 44 of 191 entries have no DOI: 22 have a URL or ISBN and were skipped; 22 have none of the three and could not be checked this way.
- 15 full first names sit in records that deposit initials only, so they could not be confirmed; the other 397 were confirmed.
- 4 entries differed only by how the publisher deposited the name or pages and are not counted.

Any correction must be applied byte-safely (Python with explicit UTF-8), never through a default-encoded shell.

# References

This document lists the scientific literature, statistical models, population datasets, technical format specifications, and open-source resources referenced by **FragalyseQt**.

All bibliographic entries — peer-reviewed articles, monographs, technical reports, standards, and online datasets — are formatted in a single uniform style following **Vancouver (NLM / ICMJE)** conventions.

> **Copyright and Redistribution Note.** Copyrighted third-party publications (journal articles, monographs, and national/international standard documents) are cited below for scientific and technical attribution only; their full texts are **not** redistributed in this repository or in binary packages. Bundled data tables (`src/fragalyseqt/freqtables/`, `src/fragalyseqt/mutationrates/`) are derived from publicly available statistical summaries and peer-reviewed tables as attributed below.

---

## 1. Capillary Electrophoresis Signal Processing, Fragment Sizing, and Artifact Filtering

1. Southern EM. Measurement of DNA length by gel electrophoresis. *Anal Biochem*. 1979;100(2):319-323. doi:10.1016/0003-2697(79)90235-5.

2. Liu H, et al. Joint baseline-correction and denoising for Raman spectra. *Appl Spectrosc*. 2015;69(9):1013-1022.

3. Goor RM, Hoffman D, Riley GR. Novel method for accurately assessing pull-up artifacts in STR analysis. *Forensic Sci Int Genet*. 2021;51:102410. doi:10.1016/j.fsigen.2020.102410.

4. Rousseeuw PJ, Leroy AM. *Robust Regression and Outlier Detection*. New York (NY): John Wiley & Sons; 1987.

5. Goor RM, Neall LF, Hoffman D, Sherry ST. A mathematical approach to the analysis of multiplex DNA profiles. *Bull Math Biol*. 2011;73(8):1909-1931.

---

## 2. Forensic DNA Statistics, Kinship, and Population Structure

6. Fung WK, Hu YQ. *Statistical DNA Forensics: Theory, Methods and Computation*. Chichester (UK): John Wiley & Sons; 2008. Chapter 5, Testing for kinship; p. 79-112.

7. Buckleton J, Triggs CM, Walsh SJ, editors. *Forensic DNA Evidence Interpretation*. Boca Raton (FL): CRC Press; 2005.

8. National Research Council (US), Committee on DNA Forensic Science: An Update. *The Evaluation of Forensic DNA Evidence* [NRC II]. Washington (DC): National Academy Press; 1996.

9. Balding DJ, Nichols RA. DNA profile match probability calculation: how to allow for population stratification, relatedness, database selection and single bands. *Forensic Sci Int*. 1994;64(2-3):125-140. doi:10.1016/0379-0738(94)90222-4.

10. Weir BS, Cockerham CC. Estimating F-statistics for the analysis of population structure. *Evolution*. 1984;38(6):1358-1370. doi:10.1111/j.1558-5646.1984.tb05657.x.

11. Weir BS. *Genetic Data Analysis II: Methods for Discrete Population Genetic Data*. Sunderland (MA): Sinauer Associates; 1996.

12. Wright S. Evolution in Mendelian populations. *Genetics*. 1931;16(2):97-159. doi:10.1093/genetics/16.2.97.

---

## 3. Mutation Models and Mathematical Fallback Estimators

13. Dawid AP, Mortera J, Pascali VL, van Boxel D. Probabilistic expert systems for forensic inference from genetic markers. *Scand J Stat*. 2002;29(4):577-595. doi:10.1111/1467-9469.00307.

14. Kling D, Tillmar A, Egeland T. Familias 3 - Extensions and new functionality. *Forensic Sci Int Genet*. 2014;13:121-127. doi:10.1016/j.fsigen.2014.07.004.

15. Jeffreys H. An invariant form for the prior probability in estimation problems. *Proc R Soc Lond A*. 1946;186(1007):453-461. doi:10.1098/rspa.1946.0056.

16. Ohta T, Kimura M. A model of mutation appropriate to estimate the number of electrophoretically detectable alleles in a finite population. *Genet Res*. 1973;22(2):201-204. doi:10.1017/S0016672300012994.

17. Moran PAP. Wandering distributions and the electrophoretic profile. *Theor Popul Biol*. 1975;8(3):318-330. doi:10.1016/0040-5809(75)90049-0.

18. Ellegren H. Microsatellite mutations in the germline: implications for evolutionary inference. *Trends Genet*. 2000;16(12):551-558. doi:10.1016/S0168-9525(00)02139-9.

---

## 4. Empirical Autosomal STR Mutation Rate Sources

The bundled mutation rate table (`src/fragalyseqt/mutationrates/AABB_2025_Literature_Autosomal_STR.json`, covering 57 autosomal STR loci) combines the 2025 AABB report [19] (36 core loci) with pooled counts from six peer-reviewed germline mutation studies [20–25] (21 supplementary non-CODIS loci).

19. AABB Relationship Testing Accreditation Committee. *2025 Technical Report Summary: Table 7a — Mutation Rates (2022, 2023, 2024, and 2025 Combined)* [Internet]. Bethesda (MD): Association for the Advancement of Blood & Biotherapies (AABB); 2025. Available from: https://www.aabb.org/docs/default-source/default-document-library/accreditation/2025-technical-report-summary.pdf

20. Becker D, Bender K, Edelmann J, Götz F, Henke L, Hering S, et al. New alleles and mutational events at 14 STR loci from different German populations. *Forensic Sci Int Genet*. 2007;1(3-4):232-237. doi:10.1016/j.fsigen.2007.04.001.

21. Dauber EM, Kratzer A, Neuhuber F, Parson W, Klintschar M, Bär W, et al. Germline mutations of STR-alleles include multi-step mutations as defined by sequencing of repeat and flanking regions. *Forensic Sci Int Genet*. 2012;6(3):381-386. doi:10.1016/j.fsigen.2011.07.015.

22. Lu D, Liu Q, Wu W, Zhao H. Mutation analysis of 24 short tandem repeats in Chinese Han population. *Int J Legal Med*. 2012;126(2):331-335. doi:10.1007/s00414-011-0630-1.

23. Turrina S, Ferrian M, Caratti S, De Leo D. Investigator HDplex markers: allele frequencies and mutational events in a North Italian population. *Int J Legal Med*. 2015;129:731-733. doi:10.1007/s00414-014-1079-9.

24. Jin B, Su Q, Luo H, Li Y, Wu J, Yan J, et al. Mutational analysis of 33 autosomal short tandem repeat (STR) loci in southwest Chinese Han population based on trio parentage testing. *Forensic Sci Int Genet*. 2016;23:86-90. doi:10.1016/j.fsigen.2016.03.009.

25. Huang Y, Liu C, Xiao C, Chen X, Han X, Yi S, et al. Mutation analysis of 28 autosomal short tandem repeats in the Chinese Han population. *Mol Biol Rep*. 2021;48(7):5363-5369. doi:10.1007/s11033-021-06522-7.

---

## 5. Population Allele Frequency Databases

26. Bodner M, Bastisch I, Butler JM, Fimmers R, Gill P, Gusmão L, et al. Recommendations of the DNA Commission of the International Society for Forensic Genetics (ISFG) on quality control of autosomal Short Tandem Repeat allele frequency databasing (STRidER). *Forensic Sci Int Genet*. 2016;24:97-102. doi:10.1016/j.fsigen.2016.06.008.

27. Institute of Legal Medicine, Medical University of Innsbruck. *STRidER — Short Tandem Repeat IDentity Electropherogram Resource* [Internet; frequency dataset release 2025-08-06]. Innsbruck (Austria): Medical University of Innsbruck; 2025. Available from: https://strider.online/ (XML release: https://strider.online/frequencies/xml; CSV release: https://strider.online/frequencies/csv).

28. Hill CR, Duewer DL, Kline MC, Coble MD, Butler JM. U.S. population data for 29 autosomal STR loci. *Forensic Sci Int Genet*. 2013;7(3):e82-e83. doi:10.1016/j.fsigen.2012.12.004.

29. Steffen CR, Coble MD, Gettings KB, Vallone PM. Corrigendum to "U.S. population data for 29 autosomal STR loci" [Forensic Sci. Int. Genet. 7 (2013) e82-e83]. *Forensic Sci Int Genet*. 2017;31:e36-e40. doi:10.1016/j.fsigen.2017.08.011.

---

## 6. File Format and Data Exchange Specifications

30. Applied Biosystems. *Applied Biosystems Genetic Analysis Data File Format: ABIF File Format Specification and Sample File Schema* [technical specification]. Foster City (CA): Applied Biosystems; Jul 2006 [revised Sep 2009].

31. Federal Bureau of Investigation (US), CODIS Unit; Science Applications International Corporation (SAIC). *CODIS Interface Specification (CMF 3.2), Revision 9* [technical specification]. Quantico (VA): U.S. Department of Justice, Federal Bureau of Investigation; Aug 18, 2006. Contract No.: DOJ-FBI-2005-C-2431.

32. Federal Bureau of Investigation (US), Laboratory Division, Biometrics Analysis Section, CODIS Unit. *CODIS Rapid Import Common Message Format (Rapid Import CMF), Version 1.0, Revision 16 [Sep 11, 2017] and Revision 17 [Apr 30, 2019]* [technical specification]. Quantico (VA): U.S. Department of Justice, Federal Bureau of Investigation; 2017–2019.

33. International Organization for Standardization; International Electrotechnical Commission. *ISO/IEC 19794-14:2013 — Information technology — Biometric data interchange formats — Part 14: DNA data* [international standard]. Geneva: ISO/IEC; 2013.

34. State Administration for Market Regulation (SAMR); Standardization Administration of the People's Republic of China (SAC). *GB/T 26237.14—2023 — Information technology — Biometric data interchange formats — Part 14: DNA data (信息技术 生物特征识别数据交换格式 第14部分：DNA数据)* [national standard, modified adoption of ISO/IEC 19794-14:2013 (MOD), aligned with GB/T 26237.1—2022]. Beijing: Standards Press of China; 2023.

---

## 7. Open-Source Software, Panel Resources, and Test Datasets

35. National Center for Biotechnology Information (US). *OSIRIS: Open Source Independent Review and Interpretation System* [software, public domain]. Bethesda (MD): National Library of Medicine (US), National Institutes of Health. Available from: https://www.ncbi.nlm.nih.gov/osiris/ and https://github.com/ncbi/osiris

36. Erb D. *pybaselines: A Python library of algorithms for the baseline correction of experimental data* [software, BSD 3-clause]. 2021. (Standalone morphological jBCD port in `src/fragalyseqt/jbcd.py`.)

37. Gettings K. *Forensic DNA Open Dataset (CE-STR Assays: Single Source and Mixture Profiles, Versions 1.3.0, 1.4.0, and 1.4.1)* [dataset]. Gaithersburg (MD): National Institute of Standards and Technology (NIST); 2020. doi:10.18434/M32157. Available from: https://data.nist.gov/od/id/mds2-2157/pdr:v/1.3.0 and https://data.nist.gov/od/id/mds2-2157/pdr:v/1.4.1

38. MLPAinter Project. *MLPAinter* [software, GNU GPL v3]. Available from: https://code.google.com/archive/p/mlpainter/; associated publication: *BMC Bioinformatics*. 2010;11:67. doi:10.1186/1471-2105-11-67. Available from: https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-11-67

---

## 8. Module-to-Reference Traceability

| FragalyseQt Component / Data Asset | Primary References |
|---|---|
| Fragment sizing (Local Southern & Global Southern; `src/fragalyseqt/setvar.py`) | [1] |
| Joint baseline correction and denoising (jBCD; `src/fragalyseqt/jbcd.py`) | [2], [36] |
| Cross-channel pull-up / pull-down filtering and peak-shape guard (`src/fragalyseqt/pullup.py`, `docs/bioinformatics/PULLUP.md`) | [3], [4], [5], [35] |
| Identity RMP / LR and Kinship Index (theta-corrected; `src/fragalyseqt/forensicstats.py`) | [6], [7], [8], [9] |
| Empirical F_{ST} (theta) and isolated-population coancestry estimation (`src/fragalyseqt/forensicstats.py`) | [7], [9], [10], [11], [12] |
| Mutation-aware kinship (stabilized ESMM & mathematical SMM fallback; `src/fragalyseqt/forensicstats.py`, `src/fragalyseqt/mutationdb.py`) | [13], [14], [15], [16], [17], [18] |
| Bundled autosomal STR mutation rates (`src/fragalyseqt/mutationrates/AABB_2025_Literature_Autosomal_STR.json`) | [13], [14], [15], [16], [17], [19–25] |
| Bundled allele frequency tables (`src/fragalyseqt/freqtables/STRidER_2025_*.json`, `src/fragalyseqt/freqtables/NIST_1036_*.json`) | [8], [26], [27], [28], [29] |
| ABIF (`.fsa` / `.hid`) reader (`src/fragalyseqt/fillhid.py`) | [30] |
| XML profile export (CODIS CMF 3.2 / 3.3 / Rapid Import, DDEM v0.9; `src/fragalyseqt/codisexport.py`) & GB/T 26237.14 notes | [31], [32], [33], [34] |
| Public-domain OSIRIS panel XMLs, positive controls, and test run files (`docs/OSIRIS_PANELS/`, `docs/TEST_FILES/`) | [35], [37], [38] |

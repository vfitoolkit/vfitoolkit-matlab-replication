# Replication quantitative summary

This file reports, for each paper in this repository, how close the replicated numbers are to the original numbers. It is meant as one input when setting the traffic lights in the README dashboard.

## Metric

Following Kirkby (2022), [*Quantitative Macroeconomics: Lessons Learned from Fourteen Replications*](https://doi.org/10.1007/s10614-022-10234-w), for every number that appears in both an original table and the corresponding replication table we compute the absolute percentage difference

    d = 100 × |replication − original| / |original|

and then summarise the distribution of d across all tables of the paper (the paper reports the quartiles). Figures are not included.

Conventions used here:
- Only model results are compared. Data/target columns, parameters that are inputs to the replication, standard errors and entries that are identical by construction (normalisations to 1 or 100) are left out.
- Table labels follow the numbering of the original paper ("Text" or "Sec" means numbers the paper gives in its text).
- Entries where the original is exactly zero are dropped (d is undefined). Entries that are near zero in the original can still give very large d, so the mean and the maximum are sensitive to a handful of small numbers; the median and the quartiles are more robust.
- Numbers are as printed (rounded) in the replication pdfs and in the original tables reproduced there, so differences below the last printed digit are not visible.
- The underlying pairs are in [`data/<Paper>.csv`](./data) (columns: table, item, original, replication), the per-paper exclusions are in [`notes.txt`](./notes.txt). The summary can be recomputed from these files using the formula and conventions above.

For the bright-green rule in the README (at least 90% of entries within 10%, worst case within 50%), the relevant columns are *Within 10%* and *Max*.

## Summary by paper

All numbers are percentages.

| Paper | N | Mean | Lower quartile | Median | Upper quartile | Max | Within 10% | Within 30% | Comment |
|---|--:|--:|--:|--:|--:|--:|--:|--:|---|
| [AcemogluShimer2000](../AcemogluShimer2000) | 316 | 5.7 | 0.0 | 0.0 | 1.1 | 398.0 | 96% | 97%  | |
| [Aiyagari1994](../Aiyagari1994) | 62 | 9.9 | 0.9 | 2.3 | 6.9 | 296.9 | 87% | 97%  | |
| [AlvarezVeracierto2001](../AlvarezVeracierto2001) | 233 | 0.8 | 0.0 | 0.2 | 1.2 | 5.3 | 100% | 100% | Mostly indices around 100, so d is small by construction. |
| AuerbachKotlikoff1987 | – | – | – | – | – | – | – | – | No replication pdf in the folder. |
| [Bruggemann2021](../Bruggemann2021) | 90 | 15.9 | 0.1 | 1.1 | 5.3 | 211.3 | 80% | 90%  | |
| [CastanedaDiazGimenezRiosRull2003](../CastanedaDiazGimenezRiosRull2003) | 83 | 12.4 | 3.3 | 6.3 | 19.8 | 47.3 | 64% | 84%  | |
| [ConesaKitaoKrueger2009](../ConesaKitaoKrueger2009) | 53 | 61.2 | 2.6 | 9.3 | 17.6 | 1,191 | 55% | 81%  | |
| [ConesaKrueger1999](../ConesaKrueger1999) | 66 | 19.7 | 0.0 | 2.3 | 22.9 | 84.3 | 58% | 76%  | |
| [DeNardiFrenchJones2010](../DeNardiFrenchJones2010) | 55 | 5.8 | 0.7 | 2.1 | 6.3 | 47.6 | 80% | 96%  | |
| [DiazGimenezPrescottAlvarezFitzgerald1992](../DiazGimenezPrescottAlvarezFitzgerald1992) | 35 | 288.2 | 1.4 | 47.8 | 224.2 | 1,739 | 31% | 43% | Large gaps are the Table 8–9 welfare numbers. |
| [GourioMiao2010](../GourioMiao2010) | 141 | 4.3 | 0.6 | 1.7 | 3.4 | 57.1 | 89% | 97%  | |
| [GuerrieriLorenzoni2017](../GuerrieriLorenzoni2017) | 3 | 32.6 | 13.9 | 27.2 | 48.6 | 70.0 | 33% | 67% | Only 3 calibrated parameters; results are figures. |
| [Guvenen2007](../Guvenen2007) | 20 | 8.4 | 0.0 | 0.8 | 5.2 | 68.6 | 75% | 90% | Includes 4 values read off the paper's figures. |
| [Hansen1985](../Hansen1985) | 22 | 5.3 | 1.6 | 3.7 | 6.0 | 21.3 | 82% | 100%  | |
| [HopenhaynRogerson1993](../HopenhaynRogerson1993) | 88 | 35.3 | 4.4 | 18.7 | 41.5 | 440.0 | 38% | 67%  | |
| [HubbardSkinnerZeldes1994](../HubbardSkinnerZeldes1994) | 140 | 229.1 | 13.2 | 70.8 | 138.6 | 4,900 | 21% | 36% | Many near-zero original entries in Table 2. |
| [Huggett1993](../Huggett1993) | 16 | 13.6 | 0.1 | 1.5 | 12.7 | 69.2 | 75% | 81%  | |
| [Huggett1996](../Huggett1996) | 104 | 60.3 | 4.6 | 15.0 | 56.5 | 460.0 | 38% | 62%  | |
| [HuggettVentura1999](../HuggettVentura1999) | 88 | 33.4 | 1.4 | 7.8 | 16.0 | 656.2 | 55% | 82%  | |
| [HuggettVentura2000](../HuggettVentura2000) | 375 | 25.5 | 2.2 | 4.7 | 8.1 | 1,525 | 80% | 88%  | |
| [HuggettVenturaYaron2006](../HuggettVenturaYaron2006) | 198 | 14.8 | 1.6 | 6.4 | 16.5 | 418.0 | 62% | 90%  | |
| [HuggettVenturaYaron2011](../HuggettVenturaYaron2011) | 81 | 63.5 | 0.8 | 8.0 | 25.6 | 2,967 | 57% | 75%  | |
| [Imrohoroglu1989](../Imrohoroglu1989) | 13 | 51.5 | 0.6 | 27.9 | 74.7 | 298.6 | 46% | 54%  | |
| [ImrohorogluImrohorogluJoines1995](../ImrohorogluImrohorogluJoines1995) | 280 | 10.3 | 0.8 | 2.4 | 10.5 | 150.0 | 74% | 89%  | |
| [Kaplan2012](../Kaplan2012) | 106 | 44.4 | 9.9 | 31.1 | 58.5 | 258.3 | 26% | 50%  | |
| [Kitao2008](../Kitao2008) | 258 | 5.5 | 0.0 | 1.6 | 4.4 | 100.0 | 89% | 95%  | |
| [KulishKentSmith2010](../KulishKentSmith2010) | 85 | 54.7 | 43.1 | 55.2 | 68.8 | 84.0 | 1% | 7% | Replicated tables do not vary with n. |
| LaunWallenius2015 | – | – | – | – | – | – | – | – | No comparable results tables (results are figures). |
| [Olivetti2006](../Olivetti2006) | 14 | 58.3 | 27.8 | 61.1 | 95.0 | 100.0 | 14% | 29% | Model tables only; PSID/Census data tables not counted. |
| [RestucciaRogerson2008](../RestucciaRogerson2008) | 201 | 5.1 | 0.0 | 0.0 | 2.5 | 94.7 | 86% | 95%  | |
| [RestucciaUrrutia2004](../RestucciaUrrutia2004) | 200 | 58.9 | 7.6 | 34.7 | 79.7 | 1,315 | 31% | 44% | Original Table 7 is a poor scan. |
| [StoreslettenTelmerYaron2004](../StoreslettenTelmerYaron2004) | 6 | 2.5 | 1.7 | 2.1 | 2.6 | 5.4 | 100% | 100% | No tables in paper; 6 headline numbers from the text. |
| Tauchen1986 | – | – | – | – | – | – | – | – | No replication pdf in the folder (method paper). |

## Detail by table

### AcemogluShimer2000

316 entries compared; 9 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table2 | 60 | 0.0 | 0.7 | 35.0 |
| Table3 | 60 | 0.1 | 0.6 | 50.0 |
| Table4 | 60 | 0.0 | 0.2 | 11.3 |
| Table5 | 60 | 0.0 | 0.4 | 14.7 |
| Table6 | 66 | 0.3 | 2.0 | 398.0 |
| Sec4.5 | 10 | 8.1 | 34.0 | 44.0 |

Notes: policy inputs (benefit level, duration) excluded; Section 4.5 numbers are those the replication quotes from the paper's text. Original Table 6 No-UI leisure 0.862 is presumably a misprint but is kept.

### Aiyagari1994

62 entries compared; 2 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table1 | 14 | 4.8 | 7.1 | 18.4 |
| Table2 | 48 | 2.1 | 4.3 | 296.9 |

### AlvarezVeracierto2001

233 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table1 | 58 | 0.3 | 1.5 | 4.8 |
| Table2 | 47 | 0.3 | 1.3 | 5.3 |
| Table3 | 47 | 0.4 | 1.4 | 3.4 |
| Table4 | 38 | 0.1 | 0.2 | 3.4 |
| Table5 | 43 | 0.1 | 0.3 | 3.4 |

Notes: entries are mostly indices normalised to 100, so percentage differences are small by construction; the laissez-faire column of index rows (=100 by definition) and the exogenous job-finding rate are excluded.

### Bruggemann2021

90 entries compared; 2 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table3 | 14 | 0.0 | 0.6 | 33.3 |
| Table4 | 24 | 0.3 | 0.7 | 5.5 |
| Table5 | 4 | 23.0 | 23.7 | 24.3 |
| Table6 | 5 | 0.3 | 1.7 | 2.0 |
| Table7 | 10 | 3.9 | 10.3 | 13.5 |
| Table8 | 14 | 4.5 | 153.9 | 211.3 |
| Table9 | 8 | 0.3 | 0.4 | 0.9 |
| Table10 | 9 | 7.7 | 33.3 | 120.9 |
| Text | 2 | 0.3 | 0.3 | 0.3 |

Notes: Data/Target columns excluded; optimal top tax rates (60/57) taken from text.

### CastanedaDiazGimenezRiosRull2003

83 entries compared; 3 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table5 | 4 | 0.4 | 10.6 | 40.4 |
| Table6 | 9 | 5.8 | 15.0 | 20.5 |
| Table7 | 17 | 9.0 | 30.7 | 47.3 |
| Table8 | 18 | 5.6 | 8.0 | 28.6 |
| Table9 | 10 | 3.2 | 22.3 | 33.8 |
| Table13 | 8 | 5.2 | 12.3 | 32.0 |
| Table14 | 17 | 13.3 | 30.5 | 47.2 |

Notes: parameter tables (Tables 3-4) excluded; stationary distribution of Table 5 kept.

### ConesaKitaoKrueger2009

53 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table2 | 6 | 55.7 | 200.2 | 1,191 |
| Table3 | 7 | 117.2 | 261.4 | 625.0 |
| Table5 | 6 | 10.1 | 15.5 | 17.8 |
| Table6 | 32 | 3.2 | 9.5 | 58.3 |
| OptimalTax | 2 | 14.9 | 15.8 | 16.7 |

Notes: benchmark row of Table 6 (normalised to 1) excluded; optimal tax parameters added; replication's own optimum is compared (not the 'at CKK's taxes' column).

### ConesaKrueger1999

66 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table5 | 45 | 0.3 | 21.3 | 84.3 |
| Table6 | 12 | 13.0 | 62.0 | 70.5 |
| Table7 | 9 | 36.8 | 70.6 | 79.7 |

### DeNardiFrenchJones2010

55 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table3 | 18 | 3.0 | 15.3 | 47.6 |
| TableA1 | 8 | 7.4 | 18.3 | 30.2 |
| Table2LifeExp | 29 | 1.8 | 3.6 | 10.2 |

Notes: theta,k excluded (estimation started at DFJ values and did not move; flat objective)

### DiazGimenezPrescottAlvarezFitzgerald1992

35 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table7 | 11 | 0.1 | 0.7 | 2.4 |
| Table8 | 18 | 224.2 | 981.7 | 1,739 |
| Table9 | 6 | 42.9 | 79.4 | 91.8 |

Notes: replication notes that the paper mis-describes the steady-state welfare measure, which likely explains the large Table 8 gaps.

### GourioMiao2010

141 entries compared; 2 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table4 | 7 | 0.2 | 0.7 | 6.1 |
| Table5 | 18 | 3.2 | 6.5 | 24.8 |
| Table6 | 24 | 1.8 | 3.1 | 18.5 |
| Table7 | 18 | 4.9 | 19.4 | 34.5 |
| Table8 | 10 | 0.6 | 1.4 | 11.7 |
| Table9 | 36 | 0.5 | 1.2 | 57.1 |
| Table10 | 28 | 2.1 | 3.0 | 4.7 |

### GuerrieriLorenzoni2017

3 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table1 | 3 | 27.2 | 48.6 | 70.0 |

Notes: only Table 1 (calibrated beta, psi, benefit); B and phi excluded (different units). Paper is mostly figures.

### Guvenen2007

20 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table2 | 15 | 0.6 | 1.6 | 10.0 |
| Text/Fig8 | 3 | 44.8 | 56.7 | 68.6 |
| Text/Fig7 | 1 | 11.5 | 11.5 | 11.5 |
| Text/Fig11 | 1 | 3.0 | 3.0 | 3.0 |

Notes: Table 2 col (1) excluded (parameters). 'Paper' values for consumption-inequality rise are read off the paper's figures, as reported in the replication's Table 3.

### Hansen1985

22 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table1-divisible | 11 | 3.1 | 7.9 | 21.3 |
| Table1-indivisible | 11 | 4.3 | 5.9 | 10.3 |

Notes: US data columns, simulation standard errors and corr(output,output)=1 excluded.

### HopenhaynRogerson1993

88 entries compared; 7 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table2A | 8 | 21.5 | 39.5 | 60.0 |
| Table2B | 33 | 30.0 | 83.3 | 180.0 |
| Table3 | 24 | 12.3 | 19.4 | 70.5 |
| Table4 | 16 | 16.3 | 26.9 | 31.5 |
| Table5 | 7 | 28.2 | 60.0 | 440.0 |

Notes: Table 4 compares rows at different productivity grid points (z differs slightly); first row NaN in replication, excluded.

### HubbardSkinnerZeldes1994

140 entries compared; 13 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table1 | 88 | 27.0 | 101.3 | 757.1 |
| Table2 | 52 | 77.4 | 539.5 | 4,900 |

Notes: Table 3 (Euler-equation regressions) excluded: replication coefficients are 0/NaN. Original certain-lifespan rows are identical across gamma in the published table.

### Huggett1993

16 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table1 | 8 | 1.5 | 6.0 | 47.8 |
| Table2 | 8 | 1.5 | 32.1 | 69.2 |

Notes: original Table 2 r at -2 read as -23.0 (digit illegible in scan)

### Huggett1996

104 entries compared; 8 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table3 | 52 | 14.8 | 56.6 | 363.0 |
| Table4 | 52 | 15.0 | 55.9 | 460.0 |

### HuggettVentura1999

88 entries compared; 2 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| TableIII | 28 | 2.8 | 9.0 | 79.5 |
| TableIV | 28 | 2.0 | 8.7 | 89.0 |
| TableV | 16 | 26.4 | 75.1 | 513.3 |
| TableVI | 16 | 28.4 | 69.0 | 656.2 |

### HuggettVentura2000

375 entries compared; 1 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table4 | 72 | 3.8 | 5.5 | 12.2 |
| Table5 | 64 | 6.6 | 10.7 | 1,000 |
| Table6 | 60 | 6.2 | 11.5 | 1,200 |
| Table7 | 60 | 3.6 | 8.5 | 262.5 |
| Table8 | 59 | 5.2 | 11.2 | 1,525 |
| Table9 | 60 | 3.9 | 6.7 | 63.2 |

### HuggettVenturaYaron2006

198 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table2 | 20 | 20.7 | 26.9 | 42.9 |
| Table3 | 20 | 12.3 | 26.5 | 57.7 |
| Table4-age10 | 35 | 9.5 | 20.0 | 418.0 |
| Table4-age20 | 35 | 8.3 | 11.3 | 21.5 |
| Table5-age10 | 35 | 4.5 | 16.7 | 185.7 |
| Table5-age20 | 35 | 2.3 | 6.2 | 14.4 |
| Table6 | 12 | 0.1 | 0.4 | 41.1 |
| Sec5.1 | 6 | 5.1 | 7.1 | 31.1 |

Notes: Table 6 original is non-parametric case, replication shows parametric case (as presented in the replication). Table 1 parameters excluded.

### HuggettVenturaYaron2011

81 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table1 | 18 | 0.0 | 0.0 | 0.9 |
| Table2 | 7 | 14.7 | 37.3 | 63.4 |
| Table3 | 10 | 20.1 | 34.7 | 49.2 |
| Table4 | 20 | 18.1 | 94.2 | 2,967 |
| Table5 | 6 | 8.1 | 12.3 | 17.4 |
| Table6 | 12 | 19.3 | 41.2 | 52.6 |
| SecV.C | 8 | 9.5 | 11.0 | 13.9 |

Notes: uses the replication's own calibration (main tables), not the appendix tables at HVY2011's published parameters.

### Imrohoroglu1989

13 entries compared; 1 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table1 | 4 | 72.2 | 79.3 | 82.1 |
| Table2 | 9 | 2.2 | 27.9 | 298.6 |

### ImrohorogluImrohorogluJoines1995

280 entries compared; 2 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table1 | 55 | 1.8 | 5.1 | 28.7 |
| Table2 | 62 | 3.2 | 13.8 | 150.0 |
| Table3 | 7 | 51.0 | 68.6 | 123.0 |
| Table4 | 42 | 1.7 | 5.6 | 18.0 |
| Table5 | 72 | 7.5 | 16.9 | 70.9 |
| Table6 | 42 | 1.6 | 2.2 | 8.8 |

Notes: original Table 5 theta=0.5, beta=0.98 K/Q printed 3.616, read as 2.616 (obvious misprint).

### Kaplan2012

106 entries compared; 10 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table1 | 17 | 40.7 | 72.0 | 116.7 |
| Table2 | 32 | 39.9 | 50.6 | 258.3 |
| Table5 | 15 | 39.8 | 58.0 | 100.0 |
| Table6 | 26 | 48.1 | 74.2 | 242.9 |
| Table4wage | 16 | 7.9 | 15.1 | 47.5 |

Notes: E[phi] excluded (different scale); beta compared although K2012 calibrates it and the replication estimates it; measurement-error variances in Tables 5/6 excluded (labels not comparable / original zero).

### Kitao2008

258 entries compared; 6 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table2 | 10 | 2.3 | 3.2 | 5.4 |
| Table3 | 21 | 0.5 | 1.4 | 17.3 |
| Table4 | 8 | 2.6 | 5.3 | 6.4 |
| Table5 | 19 | 3.5 | 4.7 | 11.9 |
| Table6a | 30 | 1.8 | 4.5 | 33.3 |
| Table6b | 33 | 0.1 | 2.3 | 10.3 |
| Table7 | 36 | 0.1 | 0.7 | 66.7 |
| Table8a | 18 | 3.0 | 3.5 | 5.9 |
| Table8b | 12 | 4.2 | 4.7 | 6.2 |
| Table9a | 48 | 1.6 | 6.8 | 100.0 |
| Table9b | 23 | 7.1 | 38.1 | 87.0 |

### KulishKentSmith2010

85 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table4 | 20 | 41.3 | 58.2 | 80.0 |
| Table5 | 25 | 60.8 | 69.4 | 76.6 |
| Table6 | 20 | 48.5 | 54.9 | 63.7 |
| Table7 | 20 | 68.6 | 76.8 | 84.0 |

Notes: replication steady-state tables do not vary with n, and labour-share values are far below original — replication appears not to have converged/implemented these tables.

### Olivetti2006

14 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table3 | 10 | 81.0 | 95.8 | 100.0 |
| Table4 | 4 | 17.3 | 27.8 | 34.0 |

Notes: only the model results of Tables 3 and 4 (main results: reading 2 of the human capital law of motion, at the paper's printed parameters). Data row of Table 3 and data column of Table 4 excluded. The PSID tables (1, A.1, A.2) are data work, not model results, and are not counted.

### RestucciaRogerson2008

201 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table2 | 15 | 3.4 | 10.1 | 20.0 |
| Table3 | 24 | 0.0 | 0.0 | 0.0 |
| Table4 | 28 | 0.0 | 0.0 | 0.0 |
| Table5 | 24 | 0.0 | 2.3 | 5.9 |
| Table6 | 28 | 0.0 | 1.4 | 23.4 |
| Table7 | 30 | 20.3 | 34.9 | 94.7 |
| Table8 | 24 | 0.0 | 1.1 | 7.1 |
| Table9 | 28 | 0.0 | 1.7 | 3.1 |

### RestucciaUrrutia2004

200 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Table1 | 9 | 25.9 | 33.3 | 109.3 |
| Table2 | 6 | 26.2 | 33.1 | 48.8 |
| Table3A | 9 | 39.9 | 50.1 | 65.8 |
| Table3B | 9 | 4.6 | 5.4 | 8.0 |
| Table3C | 7 | 71.9 | 100.0 | 100.0 |
| Table4 | 3 | 100.0 | 707.7 | 1,315 |
| Table5 | 40 | 32.3 | 100.0 | 228.7 |
| Table6 | 40 | 34.2 | 100.0 | 274.5 |
| Table7 | 33 | 20.0 | 62.5 | 180.4 |
| Table8 | 44 | 57.7 | 100.0 | 221.5 |

Notes: original Table 7 is a low-resolution scan; values transcribed with some uncertainty. Replication Table 7 omits the log-earnings correlation row.

### StoreslettenTelmerYaron2004

6 entries compared; 0 entries where the original is exactly zero were dropped.

| Table | N | Median | Upper quartile | Max |
|---|--:|--:|--:|--:|
| Text | 6 | 2.1 | 2.6 | 5.4 |

Notes: paper has no tables; headline numbers quoted in the replication text (from STY2004's text/figures) are used instead. Not strictly comparable with the table-based metric.

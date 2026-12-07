# vfitoolkit-matlab-replication
Codes that use the VFI Toolkit to replicate existing papers. Replication is here considered to mean reproduce all tables and graphs (that are based on model).

Each folder contains a replication of a paper: to use them run the file named after the paper (AuthorsYear.m), it will do everything (calling all the other scripts) and generate all the tables and figures as saved files. 

Each folder also contains a pdf that summarizes all the results with a brief outline of the model equations, the original and replication verions of all tables and figures, and a few comments relating to the replication.

Submissions of codes replicating papers are most welcome.

## Replication dashboard

Quantitative accuracy for each paper (distance between original and replicated table entries) is in [ReplicationQuantitativeSummary.md](./ReplicationQuantitativeSummary.md).

### Key

| | Status | Meaning |
|:-:|---|---|
| ![Bright green](https://img.shields.io/badge/%20-%20%20%20%20-2ECC40?style=flat-square) | **Bright green** | Main economics all replicates, and the numbers are accurate to within 10% on average and 30% in the worst case. |
| ![Dark green](https://img.shields.io/badge/%20-%20%20%20%20-1E7B34?style=flat-square) | **Dark green** | Main economics all replicates, but the numbers are not accurate enough for bright green. |
| ![Pale green](https://img.shields.io/badge/%20-%20%20%20%20-B8E6A7?style=flat-square) | **Pale green** | Main economics all replicates, but some minor finding is overturned. |
| ![Yellow](https://img.shields.io/badge/%20-%20%20%20%20-FFD60A?style=flat-square) | **Yellow** | Replicates, but the welfare numbers are all wrong (likely because the original used a linear-quadratic approximation). |
| ![Orange](https://img.shields.io/badge/%20-%20%20%20%20-FF8C1A?style=flat-square) | **Orange** | The main economic result replicates, but the rest does not. |
| ![Red](https://img.shields.io/badge/%20-%20%20%20%20-E5352B?style=flat-square) | **Red** | The main findings are overturned. |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | **Grey** | Not yet rated. |

### Papers

| | Author(s) | Year | Title | DOI | Comment |
|:-:|---|:-:|---|---|---|
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Acemoglu & Shimer](./AcemogluShimer2000) | 2000 | Productivity Gains from Unemployment Insurance | [10.1016/S0014-2921(00)00035-0](https://doi.org/10.1016/S0014-2921%2800%2900035-0) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Aiyagari](./Aiyagari1994) | 1994 | Uninsured Idiosyncratic Risk and Aggregate Saving | [10.2307/2118417](https://doi.org/10.2307/2118417) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Alvarez & Veracierto](./AlvarezVeracierto2001) | 2001 | Severance Payments in an Economy with Frictions | [10.1016/S0304-3932(01)00058-7](https://doi.org/10.1016/S0304-3932%2801%2900058-7) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Auerbach & Kotlikoff](./AuerbachKotlikoff1987) | 1987 | Dynamic Fiscal Policy | — (book) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Brüggemann](./Bruggemann2021) | 2021 | Higher Taxes at the Top: The Role of Entrepreneurs | [10.1257/mac.20170441](https://doi.org/10.1257/mac.20170441) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Castañeda, Díaz-Giménez & Ríos-Rull](./CastanedaDiazGimenezRiosRull2003) | 2003 | Accounting for the U.S. Earnings and Wealth Inequality | [10.1086/375382](https://doi.org/10.1086/375382) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Conesa, Kitao & Krueger](./ConesaKitaoKrueger2009) | 2009 | Taxing Capital? Not a Bad Idea After All! | [10.1257/aer.99.1.25](https://doi.org/10.1257/aer.99.1.25) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Conesa & Krueger](./ConesaKrueger1999) | 1999 | Social Security Reform with Heterogeneous Agents | [10.1006/redy.1998.0039](https://doi.org/10.1006/redy.1998.0039) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [De Nardi, French & Jones](./DeNardiFrenchJones2010) | 2010 | Why Do the Elderly Save? The Role of Medical Expenses | [10.1086/651674](https://doi.org/10.1086/651674) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Díaz-Giménez, Prescott, Alvarez & Fitzgerald](./DiazGimenezPrescottAlvarezFitzgerald1992) | 1992 | Banking in Computable General Equilibrium Economies | [10.1016/0165-1889(92)90048-J](https://doi.org/10.1016/0165-1889%2892%2990048-J) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Gourio & Miao](./GourioMiao2010) | 2010 | Firm Heterogeneity and the Long-Run Effects of Dividend Tax Reform | [10.1257/mac.2.1.131](https://doi.org/10.1257/mac.2.1.131) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Guerrieri & Lorenzoni](./GuerrieriLorenzoni2017) | 2017 | Credit Crises, Precautionary Savings, and the Liquidity Trap | [10.1093/qje/qjx005](https://doi.org/10.1093/qje/qjx005) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Guvenen](./Guvenen2007) | 2007 | Learning Your Earning: Are Labor Income Shocks Really Very Persistent? | [10.1257/aer.97.3.687](https://doi.org/10.1257/aer.97.3.687) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Hansen](./Hansen1985) | 1985 | Indivisible Labor and the Business Cycle | [10.1016/0304-3932(85)90039-X](https://doi.org/10.1016/0304-3932%2885%2990039-X) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Hopenhayn & Rogerson](./HopenhaynRogerson1993) | 1993 | Job Turnover and Policy Evaluation: A General Equilibrium Analysis | [10.1086/261909](https://doi.org/10.1086/261909) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Hubbard, Skinner & Zeldes](./HubbardSkinnerZeldes1994) | 1994 | The Importance of Precautionary Motives in Explaining Individual and Aggregate Saving | [10.1016/0167-2231(94)90004-3](https://doi.org/10.1016/0167-2231%2894%2990004-3) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Huggett](./Huggett1993) | 1993 | The Risk-Free Rate in Heterogeneous-Agent Incomplete-Insurance Economies | [10.1016/0165-1889(93)90024-M](https://doi.org/10.1016/0165-1889%2893%2990024-M) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Huggett](./Huggett1996) | 1996 | Wealth Distribution in Life-Cycle Economies | [10.1016/S0304-3932(96)01291-3](https://doi.org/10.1016/S0304-3932%2896%2901291-3) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Huggett & Ventura](./HuggettVentura1999) | 1999 | On the Distributional Effects of Social Security Reform | [10.1006/redy.1999.0051](https://doi.org/10.1006/redy.1999.0051) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Huggett & Ventura](./HuggettVentura2000) | 2000 | Understanding Why High Income Households Save More than Low Income Households | [10.1016/S0304-3932(99)00058-6](https://doi.org/10.1016/S0304-3932%2899%2900058-6) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Huggett, Ventura & Yaron](./HuggettVenturaYaron2006) | 2006 | Human Capital and Earnings Distribution Dynamics | [10.1016/j.jmoneco.2005.10.013](https://doi.org/10.1016/j.jmoneco.2005.10.013) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Huggett, Ventura & Yaron](./HuggettVenturaYaron2011) | 2011 | Sources of Lifetime Inequality | [10.1257/aer.101.7.2923](https://doi.org/10.1257/aer.101.7.2923) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [İmrohoroğlu](./Imrohoroglu1989) | 1989 | Cost of Business Cycles with Indivisibilities and Liquidity Constraints | [10.1086/261658](https://doi.org/10.1086/261658) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [İmrohoroğlu, İmrohoroğlu & Joines](./ImrohorogluImrohorogluJoines1995) | 1995 | A Life Cycle Analysis of Social Security | [10.1007/BF01213942](https://doi.org/10.1007/BF01213942) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Kaplan](./Kaplan2012) | 2012 | Inequality and the Life Cycle | [10.3982/QE200](https://doi.org/10.3982/QE200) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Kitao](./Kitao2008) | 2008 | Entrepreneurship, Taxation and Capital Investment | [10.1016/j.red.2007.05.002](https://doi.org/10.1016/j.red.2007.05.002) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Kulish, Kent & Smith](./KulishKentSmith2010) | 2010 | Aging, Retirement, and Savings: A General Equilibrium Analysis | [10.2202/1935-1690.1808](https://doi.org/10.2202/1935-1690.1808) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Laun & Wallenius](./LaunWallenius2015) | 2015 | A Life Cycle Model of Health and Retirement: The Case of Swedish Pension Reform | [10.1016/j.jpubeco.2013.11.002](https://doi.org/10.1016/j.jpubeco.2013.11.002) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Restuccia & Rogerson](./RestucciaRogerson2008) | 2008 | Policy Distortions and Aggregate Productivity with Heterogeneous Establishments | [10.1016/j.red.2008.05.002](https://doi.org/10.1016/j.red.2008.05.002) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Restuccia & Urrutia](./RestucciaUrrutia2004) | 2004 | Intergenerational Persistence of Earnings: The Role of Early and College Education | [10.1257/0002828043052213](https://doi.org/10.1257/0002828043052213) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Storesletten, Telmer & Yaron](./StoreslettenTelmerYaron2004) | 2004 | Consumption and Risk Sharing over the Life Cycle | [10.1016/j.jmoneco.2003.06.005](https://doi.org/10.1016/j.jmoneco.2003.06.005) | |
| ![Grey](https://img.shields.io/badge/%20-%20%20%20%20-C8C8C8?style=flat-square) | [Tauchen](./Tauchen1986) | 1986 | Finite State Markov-Chain Approximations to Univariate and Vector Autoregressions | [10.1016/0165-1765(86)90168-0](https://doi.org/10.1016/0165-1765%2886%2990168-0) | |

% Kaplan2012_CohortMoments
%
% Data side of Kaplan (2012) Appendix I (his Tables 5 and 6): the estimation's target moments and their
% bootstrap covariance when cohort effects, rather than year effects, are allowed for in the first and second
% moments. The first stage has education x cohort dummies (cohort = year - potential experience) in place of
% education x year, and the residual variances and covariances weight each cohort equally within an
% experience cell (his Appendix C.3); CEX consumption and earnings are CPI-deflated first, since cohort dummies
% do not absorb inflation. Implemented by the cohortEffects option of Kaplan2012_PSIDMomentsFromPanel and
% Kaplan2012_CEXMomentsFromPanel. Everything else (samples, initial wealth distribution, the p75-wealth target,
% bootstrap design and seed) is as in the year-effects estimation, so Tables 5-6 differ from Tables 1-2 only
% through the cohort treatment of the targeted moments.
%
% Reads  ./Data/PSIDdata_restrictedsample.mat (PSIDpanel), ./Data/CEXpanel.mat, ./Data/CEXcpi.mat
% Writes ./SavedOutput/Kaplan2012_TargetMoments_PSID_cohort.mat, Kaplan2012_TargetMoments_CEX_cohort.mat,
%        and (via Kaplan2012_BootstrapMoments) Kaplan2012_BootstrapMoments_cohort.mat,
%        Kaplan2012_BootstrapLogMoments_cohort.mat
% CPU only (the bootstrap is ~25 min); needs network access for the bootstrap's FRED CPI pull.

load ./Data/PSIDdata_restrictedsample.mat PSIDpanel
load ./Data/CEXpanel.mat CEXpanel
load ./Data/CEXcpi.mat cpiTable

% Saved under the usual variable names (TargetMoments_PSID, TargetMoments_CEX) so the estimation parts load
% them like the year-effects files; built in structs here so that, run from the driver's part 2, the
% year-effects TargetMoments_PSID/_CEX in the workspace are left alone
cohortTM_PSID = struct(); cohortTM_CEX = struct();
cohortTM_PSID.TargetMoments_PSID = Kaplan2012_PSIDMomentsFromPanel(PSIDpanel, struct('verbose',0,'cohortEffects',1));
cohortTM_CEX.TargetMoments_CEX = Kaplan2012_CEXMomentsFromPanel(CEXpanel, cpiTable, struct('verbose',0,'cohortEffects',1));
save('./SavedOutput/Kaplan2012_TargetMoments_PSID_cohort.mat','-struct','cohortTM_PSID')
save('./SavedOutput/Kaplan2012_TargetMoments_CEX_cohort.mat','-struct','cohortTM_CEX')
fprintf('Kaplan2012_CohortMoments: cohort-effects target moments saved (mean log hours exp 3/38: %.3f/%.3f; var log c exp 3/38: %.4f/%.4f)\n', ...
        cohortTM_PSID.TargetMoments_PSID.AgeConditionalStats.hoursworked.Mean(1), cohortTM_PSID.TargetMoments_PSID.AgeConditionalStats.hoursworked.Mean(36), ...
        cohortTM_CEX.TargetMoments_CEX.AgeConditionalStats.consumption.Variance(1), cohortTM_CEX.TargetMoments_CEX.AgeConditionalStats.consumption.Variance(36))

% Bootstrap covariance of the cohort-effects moments (same draws as the year-effects bootstrap: same seed)
bootcohorteffects = 1;
Kaplan2012_BootstrapMoments
clear bootcohorteffects

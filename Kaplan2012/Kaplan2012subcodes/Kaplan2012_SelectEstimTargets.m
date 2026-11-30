function TargetMomentsEstim = Kaplan2012_SelectEstimTargets(TargetMoments_PSID, TargetMoments_CEX, estimstage, N_j, nquantiles, jlastwork)
% Select Kaplan's GMM target moments out of the full data-moment structs,
% in the exact TargetMoments layout the estimation command takes
% (EstimateLifeCycleModel_PType_MethodOfMoments /
% SetupTargetMoments_FHorz). The full per-survey structs keep everything
% (autocovariances, Lorenz/Gini, descriptives); this picks only the
% estimation targets, with NaN = untargeted cell.
%
% estimstage = 1 : means-only, Kaplan Table 1 column (i), plus the
%                  p75-wealth target that his nested beta-calibration used
%                  (merged Layer-2/3 design) -- 72 targeted cells:
%   AgeConditionalStats.hpos.loghoursworked.Mean   (1 x N_j; cells 1:36)
%       mean log annual hours, conditional on working (hpos restriction;
%       the PSID sample conditions on positive hours, so the data profile
%       -- the log-hours regression profile -- is already
%       conditional-on-working). 36 cells.
%   AgeConditionalStats.AssetsNorm.QuantileCutoffs ((nquantiles+1) x N_j)
%       NaN except the p75 row at the last working age: net worth in
%       multiples of the average annualized wage (Kaplan targetP75K=3.52,
%       here the value measured in OUR PSID sample, Assets_p75ret). 1 cell.
%   CustomModelStats.cons_slope                    (1 x 35)
%       mean log nondurable consumption per adult equivalent, cells 2:36
%       DIFFERENCED from cell 1 (Kaplan targets the slope; the level is
%       not identified separately from units/preference normalizations).
%       The model-side counterpart is produced by
%       Kaplan2012_EstimCustomStats. 35 cells.
%
% estimstage = 2 : adds the VARIANCE blocks -- Kaplan Table 1 column 3 and
%                  Table 2 columns 1-2 ("estimation with second moments",
%                  means+variances per his MatchVarCon/MatchVarHour flags)
%                  -- 72 more cells, CustomModelStats because of the
%                  measurement-error mechanism (model side = model moment
%                  plus the error variance, either estimated as a
%                  parameter or set residually, see
%                  Kaplan2012_EstimCustomStats; data side stays RAW):
%   CustomModelStats.varlogc  (1 x 36)  variance of log consumption by age
%   CustomModelStats.varlogh  (1 x 36)  variance of log hours | working
%
% estimstage = 3 : adds the COVARIANCE blocks -- Kaplan Table 2 columns
%                  3-4 (his MatchCovWageHour/MatchCovConWage/MatchCovConHour
%                  flags) -- 108 more cells:
%   CustomModelStats.covwh    (1 x 36)  cov(log wage, log hours) | working
%                             (PSID; model side gets -err_h: hours error
%                             enters the constructed wage with sign -1)
%   CustomModelStats.covcw    (1 x 36)  cov(log cons, log wage)  (CEX,
%                             within-survey, head's wage; NO adjustment)
%   CustomModelStats.covch    (1 x 36)  cov(log cons, log hours) (CEX,
%                             within-survey; NO adjustment)
%
% The CustomModelStats fields are set in a FIXED order (cons_slope,
% varlogc, varlogh, covwh, covcw, covch) and each stage simply lacks the
% later fields, so every stage's flattened moment vector is the leading
% sub-vector of the next stage's (SetupTargetMoments_FHorz flattens
% AgeConditionalStats before CustomModelStats, and CustomModelStats in
% fieldname order). The bootstrap relies on this (it flattens stage 3 once
% per draw and each stage's covariance is the leading block).
%
% Inputs: the two per-survey TargetMoments structs (as saved in
% SavedOutput/Kaplan2012_TargetMoments_PSID.mat / _CEX.mat, or per bootstrap draw),
% estimstage, N_j (=66), nquantiles (=20, must match
% simoptions.nquantiles at estimation time), jlastwork (=Params.Jr-1=36).

nW = 36; % working-age cells (experience 3:38 -> model ages j=1:36)

TargetMomentsEstim = struct();

%% Native AgeConditionalStats targets
% Mean log annual hours | working. The data profile is the PSID log-hours
% regression profile (population-average via covShift), 1 x N_j with NaN
% beyond the working ages (and at any empty experience cell).
TargetMomentsEstim.AgeConditionalStats.hpos.loghoursworked.Mean = ...
    TargetMoments_PSID.AgeConditionalStats.hoursworked.Mean;

% p75 of net worth (in average-annualized-wage units) at the last working
% age. Shape must match the model-side LifeCycleProfiles output:
% (nquantiles+1) rows (quantile cutoffs incl. min/max) by N_j columns,
% flattened column-major; p75 is row 1+round(0.75*nquantiles).
p75row = 1 + round(0.75*nquantiles);
qc = nan(nquantiles+1, N_j);
qc(p75row, jlastwork) = TargetMoments_PSID.CustomModelStats.Assets_p75ret;
TargetMomentsEstim.AgeConditionalStats.AssetsNorm.QuantileCutoffs = qc;

%% CustomModelStats targets (fixed field order -- see header)
% Consumption slope: CEX mean log consumption profile differenced from
% its first working-age cell. If cell 1 is NaN the whole block goes NaN
% (untargeted) -- the bootstrap's nanShare/reliableMask will flag it.
consMean = TargetMoments_CEX.AgeConditionalStats.consumption.Mean;
TargetMomentsEstim.CustomModelStats.cons_slope = consMean(2:nW) - consMean(1);

if estimstage >= 2
    TargetMomentsEstim.CustomModelStats.varlogc = ...
        TargetMoments_CEX.AgeConditionalStats.consumption.Variance(1:nW);
    TargetMomentsEstim.CustomModelStats.varlogh = ...
        TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(1:nW);
end

if estimstage >= 3
    TargetMomentsEstim.CustomModelStats.covwh = ...
        TargetMoments_PSID.CustomModelStats.wage_hoursworked_cov(1:nW);
    TargetMomentsEstim.CustomModelStats.covcw = ...
        TargetMoments_CEX.CustomModelStats.covcw(1:nW);
    TargetMomentsEstim.CustomModelStats.covch = ...
        TargetMoments_CEX.CustomModelStats.covch(1:nW);
end

end

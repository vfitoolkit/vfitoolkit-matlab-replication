% Kaplan2012_BootstrapMoments
%
% Cluster-bootstrap of the data target moments, producing the covariance
% matrix of the data moments (CoVarMatrixDataMoments input of
% EstimateLifeCycleModel_PType_MethodOfMoments) plus 95% CI bands for the
% figures and CIs for the initial-wealth parameters.
%
% Method (Kaplan 2012 Appendix B, pg 504-505: "bootstrap with 250
% bootstrap repetitions. For moments derived from PSID data, the
% bootstrap is clustered by individual... For moments derived from the
% CEX, the bootstrap is stratified by experience level"):
%   PSID cluster = individual person (approximate person key: 1968
%                  lineage x birth year, as in the alphahat construction),
%                  preserving the within-person dependence the
%                  autocovariance moments use;
%   CEX  draw    = stratified by potential-experience cell: CUs resampled
%                  with replacement within each cell, keeping cell sizes
%                  fixed (no clustering needed, one CU-year per CU).
% A draw is implemented by MULTIPLYING the survey weights by the cluster
% draw counts: every moment (weighted OLS, weighted variances/covs,
% Lorenz/Gini) is weight-based, so the existing moment machinery
% (Kaplan2012_PSIDMomentsFromPanel / Kaplan2012_CEXMomentsFromPanel) is
% reused unchanged. Zero-count rows drop automatically via weight>0 masks.
% PSID and CEX are resampled independently (independent surveys); the
% cross-survey covariance block converges to zero and can be hard-zeroed
% with an option.
%
% Moment vector ordering: each draw's TargetMoments struct is flattened
% with the toolkit's OWN vectorizer (SetupTargetMoments_FHorz) -- the
% same function the estimation command uses -- so the covariance matrix
% rows/columns are guaranteed to align with the estimation's
% targetmomentvec PROVIDED the estimation is given a TargetMoments struct
% of the same shape (the template used here is saved in the output file;
% note it excludes CPS-sourced moments, which are Section-7 descriptives
% rather than GMM targets, and excludes LorenzCurve entries by default,
% see includeLorenz below).
%
% Inputs (cached files; run the moments scripts first):
%   ./Data/PSIDdata_restrictedsample.mat  (PSIDpanel)
%   ./Data/CEXpanel.mat                   (CEXpanel, current screen config)
%
% Outputs:
%   ./SavedOutput/Kaplan2012_BootstrapMoments.mat     covariance of moment LEVELS +
%                                          draws, template, CI bands; plus
%                                          the ESTIMATION-layout versions
%                                          (CoVarMatrixDataMomentsEstim
%                                          etc., in the exact moment order
%                                          of the GMM targets built by
%                                          Kaplan2012_SelectEstimTargets)
%   ./SavedOutput/Kaplan2012_BootstrapLogMoments.mat  covariance of log(moments) over
%                                          the always-positive subset (for
%                                          use with estimoptions.logmoments)
%
% Runtime: ~5-10s per draw (four sparse PSID regressions dominate), so
% B=200 in roughly 20-35 minutes. No GPU needed.

%% Config
B = 250;                    % bootstrap draws (Kaplan: 250 for the CI figures, 39 for the SMM covariance)
bootseed = 20120810;        % rng seed for reproducibility
includeLorenz = 0;          % 1 = include LorenzCurve entries in the moment
                            % vector (adds ~7000 rows and a ~large covar
                            % matrix; only needed if Lorenz curves become
                            % estimation targets). Gini profiles are always
                            % included.
zeroCrossSurveyBlock = 0;   % 1 = hard-zero the PSID x CEX covariance block
                            % (it is exactly zero in population since the
                            % surveys are independent samples)

useSurveyWeights = 0;       % MUST match the moments scripts' setting (0 =
                            % Kaplan-faithful unweighted moments, Appendix
                            % B eq (11); 1 = survey-weighted variant). The
                            % transformation is applied here, BEFORE the
                            % draw multiplicities, and the moment
                            % functions are then called with
                            % useSurveyWeights=1 (weights as-given).

% Cohort effects (Kaplan's Appendix I, his Tables 5 and 6): 1 = every draw's moments use education x cohort
% dummies in the first stage and cohort-equal weights in the residual second moments (the moment functions'
% cohortEffects option), and the outputs go to Kaplan2012_BootstrapMoments_cohort.mat and
% Kaplan2012_BootstrapLogMoments_cohort.mat. Set (as bootcohorteffects) by Kaplan2012_CohortMoments; 0 when
% run on its own or from the driver's dobootstrap.
if ~exist('bootcohorteffects','var'), bootcohorteffects = 0; end
bootsuffix = '';
if bootcohorteffects==1
    bootsuffix = '_cohort';
end

rng(bootseed, 'twister');

%% Load the cached panels (config = whatever the last moments runs used)
load ./Data/PSIDdata_restrictedsample.mat PSIDpanel
load ./Data/CEXpanel.mat CEXpanel

% Original survey weights kept for the initial-wealth fit (that fit is
% survey-weighted regardless -- it validated against Kaplan's Fortran
% values in its weighted form)
psid_origweight = PSIDpanel.weight;
if useSurveyWeights==0
    PSIDpanel.weight = double(PSIDpanel.weight > 0);
    CEXpanel.weight  = double(CEXpanel.weight > 0);
end

% CPI table for the CEX Step-6 deflation: fetch ONCE (never per draw)
cpi_base_year = 2000;
CPI = getFredData('CPIAUCSL', '1980-01-01', '2003-12-31', 'lin', 'a');
cpi_dv   = datevec(CPI.Dates);
cpiTable = [cpi_dv(:,1), CPI.Data / CPI.Data(cpi_dv(:,1) == cpi_base_year)];

% Dummy FnsToEvaluate carrying the five target names (SetupTargetMoments
% only needs the fieldnames/handles to exist, we never evaluate them here)
FnsToEvaluate_boot = struct();
FnsToEvaluate_boot.pretaxearnings = @(h,aprime,a,z) 0;
FnsToEvaluate_boot.hoursworked    = @(h,aprime,a,z) 0;
FnsToEvaluate_boot.wage           = @(h,aprime,a,z) 0;
FnsToEvaluate_boot.Assets         = @(h,aprime,a,z) 0;
FnsToEvaluate_boot.consumption    = @(h,aprime,a,z) 0;

% Moment-function opts: weights are passed AS-GIVEN (useSurveyWeights=1
% here) because the un-weighting transformation, when configured, was
% already applied above -- re-transforming inside the functions would
% destroy the bootstrap draw multiplicities.
quietopts = struct('verbose', 0, 'useSurveyWeights', 1, 'cohortEffects', bootcohorteffects);
% The initial-wealth fit keeps its own (survey-weighted) inputs; its opts
% only silence the printout.
iwpopts = struct('verbose', 0);

%% Cluster / stratum structures
% PSID: cluster by INDIVIDUAL (Kaplan pg 505). Approximate person key =
% 1968 lineage x birth year (same construction as the alphahat person
% key); rows with a missing key become their own singleton clusters.
psid_cid = PSIDpanel.hhidentifier*1e4 + (PSIDpanel.year - PSIDpanel.age_head);
nanrows  = isnan(psid_cid);
psid_cid(nanrows) = max(psid_cid(~nanrows)) + (1:nnz(nanrows))';
[~, ~, psid_clusterIdx] = unique(psid_cid);
nClP = max(psid_clusterIdx);

% CEX: stratified by potential-experience cell (Kaplan pg 505): CUs are
% resampled with replacement WITHIN each experience cell, so cell sizes
% stay fixed across draws. Out-of-range/missing potexp rows form one
% extra stratum (they never enter the moments anyway).
nClC = height(CEXpanel);
cexStrat = CEXpanel.potexp;
cexStrat(~ismember(cexStrat, 3:38)) = 0;   % catch-all stratum
[~, ~, cexStratIdx] = unique(cexStrat);
nStratC = max(cexStratIdx);
cexStratRows = cell(nStratC,1);
for ss = 1:nStratC
    cexStratRows{ss} = find(cexStratIdx==ss);
end

fprintf('Bootstrap: %d PSID individuals (person-clustered), %d CEX CUs in %d experience strata, B=%d draws (seed %d)\n', ...
        nClP, nClC, nStratC, B, bootseed);

%% Point estimate (defines the moment vector layout and NaN pattern)
[TMP0, resW0] = Kaplan2012_PSIDMomentsFromPanel(PSIDpanel, quietopts);
TMC0 = Kaplan2012_CEXMomentsFromPanel(CEXpanel, cpiTable, quietopts);
TM0  = Kaplan2012_MergeTargetMoments(TMP0, TMC0);
if ~includeLorenz
    TM0 = stripLorenz(TM0);
end
[momentvec_point,~,~,~, allstatmomentnames,allstatcummomentsizes,~,~, ...
    acsmomentnames, acscummomentsizes, ~,~, cmsmomentnames, cmscummomentsizes] ...
    = SetupTargetMoments_FHorz(TM0, FnsToEvaluate_boot, 1);
L = length(momentvec_point);
keptMask = ~isnan(momentvec_point);
fprintf('Bootstrap: moment vector length %d (%d non-NaN at point estimate)\n', L, nnz(keptMask));

% Human-readable label per element of the moment vector (the vectorizer
% orders blocks AllStats, then AgeConditionalStats, then CustomModelStats)
momentlabels = buildMomentLabels(L, allstatmomentnames, allstatcummomentsizes, ...
    acsmomentnames, acscummomentsizes, cmsmomentnames, cmscummomentsizes);

% Survey-id marker vector (1=PSID, 2=CEX), same flattening
TMmark = Kaplan2012_MergeTargetMoments(fillConst(TMP0,1), fillConst(TMC0,2));
if ~includeLorenz
    TMmark = stripLorenz(TMmark);
end
surveyid = SetupTargetMoments_FHorz(TMmark, FnsToEvaluate_boot, 1);

%% Estimation-layout flattening (the GMM target subset)
% The estimation (merged Layer-2/3 design) targets a SUBSET of the above
% in its own layout -- see Kaplan2012_SelectEstimTargets. Its restricted
% AgeConditionalStats target (hpos.loghoursworked.Mean) and the
% QuantileCutoffs target need the 6-argument SetupTargetMoments_FHorz
% call (N_j, simoptions carrying the restriction NAME, Names_i).
% Flattening it per draw alongside the full layout gives
% CoVarMatrixDataMomentsEstim in exactly the estimation's moment order.
% The stages nest: stage-1 (means-only) targets flatten to the LEADING LE1
% elements, and stage-2 (+variances) to the leading LE2 elements, of the
% stage-3 (+covariances) vector (AgeConditionalStats come before
% CustomModelStats, and each stage's CustomModelStats fields append after
% the previous stage's); both prefixes are asserted below, so only the
% stage-3 layout is stored and each stage subsets its leading block.
N_j_estim = 66; nq_estim = 20; jlastwork_estim = 36; % must match Kaplan2012.m (N_j, simoptions.nquantiles, Params.Jr-1)
% Dummy handles/restriction: SetupTargetMoments only needs the NAMES
FnsToEvaluate_estimboot = struct();
FnsToEvaluate_estimboot.loghoursworked = @(h,aprime,a,z) 0;
FnsToEvaluate_estimboot.AssetsNorm     = @(h,aprime,a,z) 0;
simoptions_estimboot = struct();
simoptions_estimboot.conditionalrestrictions.hpos = @(h,aprime,a,z) 0;
simoptions_estimboot.nquantiles = nq_estim;
Names_i_estimboot = {'phi1alpha1','phi1alpha2','phi1alpha3','phi1alpha4','phi1alpha5', ...
                     'phi2alpha1','phi2alpha2','phi2alpha3','phi2alpha4','phi2alpha5', ...
                     'phi3alpha1','phi3alpha2','phi3alpha3','phi3alpha4','phi3alpha5'}; % must match Kaplan2012.m

TargetMomentsEstim_template_s3 = Kaplan2012_SelectEstimTargets(TMP0, TMC0, 3, N_j_estim, nq_estim, jlastwork_estim);
TargetMomentsEstim_template_s2 = Kaplan2012_SelectEstimTargets(TMP0, TMC0, 2, N_j_estim, nq_estim, jlastwork_estim);
TargetMomentsEstim_template_s1 = Kaplan2012_SelectEstimTargets(TMP0, TMC0, 1, N_j_estim, nq_estim, jlastwork_estim);
[momentvecEstim_point,~,~,~, ~,~,~,~, acsnamesE, acscumE, ~,~, cmsnamesE, cmscumE] ...
    = SetupTargetMoments_FHorz(TargetMomentsEstim_template_s3, FnsToEvaluate_estimboot, 1, N_j_estim, simoptions_estimboot, Names_i_estimboot);
vecEstim_s2 = SetupTargetMoments_FHorz(TargetMomentsEstim_template_s2, FnsToEvaluate_estimboot, 1, N_j_estim, simoptions_estimboot, Names_i_estimboot);
vecEstim_s1 = SetupTargetMoments_FHorz(TargetMomentsEstim_template_s1, FnsToEvaluate_estimboot, 1, N_j_estim, simoptions_estimboot, Names_i_estimboot);
LE3 = length(momentvecEstim_point);
LE2 = length(vecEstim_s2);
LE1 = length(vecEstim_s1);
sameE1 = (vecEstim_s1==momentvecEstim_point(1:LE1)) | (isnan(vecEstim_s1) & isnan(momentvecEstim_point(1:LE1)));
sameE2 = (vecEstim_s2==momentvecEstim_point(1:LE2)) | (isnan(vecEstim_s2) & isnan(momentvecEstim_point(1:LE2)));
if ~all(sameE1) || ~all(sameE2)
    error('Kaplan2012_BootstrapMoments: a stage''s estimation moment vector is not the leading block of the stage-3 one -- the layout assumption is broken')
end
keptMaskEstim = ~isnan(momentvecEstim_point);
estimmomentlabels = buildMomentLabels(LE3, {}, [], acsnamesE, acscumE, cmsnamesE, cmscumE);
fprintf('Bootstrap: estimation-layout vector has %d elements (%d targeted); stage 1 = leading %d elements (%d targeted); stage 2 = leading %d elements (%d targeted)\n', ...
        LE3, nnz(keptMaskEstim), LE1, nnz(~isnan(vecEstim_s1)), LE2, nnz(~isnan(vecEstim_s2)));

%% Bootstrap loop
momentDraws = nan(L, B);
momentDrawsEstim = nan(LE3, B);
iwpDraws    = nan(11, B);   % [Pk0zero(1x5), Elogpos, Vlogpos, CORRpos, Elogneg, Vlogneg, CORRneg]
% raw profile draws for the figure CI bands (exp cells 3:38 = cols 1:36)
figDraws = struct('consMean',nan(36,B), 'consVar',nan(36,B), ...
                  'hoursMean',nan(36,B), 'hoursVar',nan(36,B));

tstart = tic;
for b = 1:B
    % --- PSID draw: resample individuals, multiply weights by draw counts
    multP = accumarray(randi(nClP, nClP, 1), 1, [nClP, 1]);
    PS = PSIDpanel;
    PS.weight = PSIDpanel.weight .* multP(psid_clusterIdx);
    [TMP, resW] = Kaplan2012_PSIDMomentsFromPanel(PS, quietopts);
    % Initial-wealth fit stays survey-weighted: original weights x draw counts
    PS_iwp = PSIDpanel;
    PS_iwp.weight = psid_origweight .* multP(psid_clusterIdx);
    IWP = Kaplan2012_InitialWealthDist(PS_iwp, resW, iwpopts);

    % --- CEX draw: resample CUs within each experience stratum
    multC = zeros(nClC, 1);
    for ss = 1:nStratC
        rows = cexStratRows{ss};
        ns   = numel(rows);
        multC(rows) = accumarray(randi(ns, ns, 1), 1, [ns, 1]);
    end
    CX = CEXpanel;
    CX.weight = CEXpanel.weight .* multC;
    TMC = Kaplan2012_CEXMomentsFromPanel(CX, cpiTable, quietopts);

    % --- figure-band profiles (before any stripping)
    figDraws.consMean(:,b)  = TMC.AgeConditionalStats.consumption.Mean(1:36)';
    figDraws.consVar(:,b)   = TMC.AgeConditionalStats.consumption.Variance(1:36)';
    figDraws.hoursMean(:,b) = TMP.AgeConditionalStats.hoursworked.Mean(1:36)';
    figDraws.hoursVar(:,b)  = TMP.AgeConditionalStats.hoursworked.Variance(1:36)';

    % --- flatten with the toolkit's vectorizer
    TMb = Kaplan2012_MergeTargetMoments(TMP, TMC);
    if ~includeLorenz
        TMb = stripLorenz(TMb);
    end
    vecb = SetupTargetMoments_FHorz(TMb, FnsToEvaluate_boot, 1);
    if length(vecb) ~= L
        warning('Bootstrap draw %d: moment vector length %d ~= %d; draw skipped', b, length(vecb), L);
        continue
    end
    momentDraws(:,b) = vecb;

    % --- estimation-layout flattening of the same draw
    TMEb = Kaplan2012_SelectEstimTargets(TMP, TMC, 3, N_j_estim, nq_estim, jlastwork_estim);
    vecEb = SetupTargetMoments_FHorz(TMEb, FnsToEvaluate_estimboot, 1, N_j_estim, simoptions_estimboot, Names_i_estimboot);
    if length(vecEb) == LE3
        momentDrawsEstim(:,b) = vecEb;
    else
        warning('Bootstrap draw %d: estimation-layout vector length %d ~= %d; estim draw skipped', b, length(vecEb), LE3);
    end

    iwpDraws(:,b) = [IWP.Pk0zero(:); IWP.Elogk0pos; IWP.Vlogk0pos; IWP.CORRlogk0apos; ...
                     IWP.Elogk0neg; IWP.Vlogk0neg; IWP.CORRlogk0aneg];

    if mod(b,10)==0
        fprintf('Bootstrap: draw %d/%d (%.1f s/draw)\n', b, B, toc(tstart)/b);
    end
end

%% Covariance of moment LEVELS
% Pairwise-complete covariance so per-draw NaNs (a thin experience cell
% occasionally dropping below minObsPerCell) don't destroy whole rows.
D = momentDraws(keptMask, :);
nanShare = mean(isnan(D), 2);
% Fragile moments: cells sitting near the 20-obs minimum at the point
% estimate fall below it in most draws (a bootstrap draw keeps ~63% of
% distinct rows), so their bootstrap variance is unreliable or undefined
% (all-NaN rows give NaN covariance entries). reliableMask flags the
% moments whose covariances rest on (almost) all draws -- restrict the
% estimation targets to these.
reliableMask = nanShare <= 0.05;
if any(~reliableMask)
    warning('Bootstrap: %d of %d moments are NaN in >5%% of draws (max share %.2f) -- excluded by reliableMask; do not target them', ...
            nnz(~reliableMask), numel(reliableMask), max(nanShare));
    keptidx = find(keptMask);
    fragidx = find(~reliableMask);
    for ii = 1:min(numel(fragidx), 40)
        fprintf('  fragile moment (NaN in %3.0f%% of draws): %s\n', ...
                100*nanShare(fragidx(ii)), momentlabels{keptidx(fragidx(ii))});
    end
    if numel(fragidx) > 40
        fprintf('  ... and %d more (see reliableMask / momentlabels in the saved mat)\n', numel(fragidx)-40);
    end
end
CoVarMatrixDataMoments = cov(D', 'partialrows');

surveyid_kept = surveyid(keptMask);
if zeroCrossSurveyBlock
    crossblock = (surveyid_kept==1) & (surveyid_kept'==2);   % PSID rows x CEX cols
    CoVarMatrixDataMoments(crossblock | crossblock') = 0;
end

%% Covariance of the ESTIMATION-layout moments
% Same recipe on the estimation target subset; rows/columns are in the
% estimation command's exact moment order (stage 1 = the leading block,
% see the layout assertion above). Note cons_slope draws difference each
% draw's profile from ITS OWN cell 1, so the slope's sampling covariance
% (including the common cell-1 component) is handled correctly.
DE = momentDrawsEstim(keptMaskEstim, :);
nanShareEstim = mean(isnan(DE), 2);
reliableMaskEstim = nanShareEstim <= 0.05;
if any(~reliableMaskEstim)
    warning('Bootstrap: %d of %d estimation-target moments are NaN in >5%% of draws -- excluded by reliableMaskEstim; do not target them', ...
            nnz(~reliableMaskEstim), numel(reliableMaskEstim));
end
CoVarMatrixDataMomentsEstim = cov(DE', 'partialrows');
% Survey marker on the kept estimation rows (CEX-sourced = cons_slope,
% varlogc and the within-CEX consumption covariances covcw/covch;
% everything else is PSID), for the optional cross-survey zeroing
labelsKeptE = estimmomentlabels(keptMaskEstim);
surveyidEstim = 1 + double(contains(labelsKeptE,'cons_slope') | contains(labelsKeptE,'varlogc') ...
                         | contains(labelsKeptE,'covcw') | contains(labelsKeptE,'covch'));
if zeroCrossSurveyBlock
    crossblockE = (surveyidEstim==1) & (surveyidEstim'==2);
    CoVarMatrixDataMomentsEstim(crossblockE | crossblockE') = 0;
end

% 95% CI bands for the figures (percentiles of the raw profile draws;
% rowprctile is a local helper -- avoids Statistics Toolbox prctile)
FigureCIbands = struct();
FigureCIbands.consMean  = rowprctile(figDraws.consMean,  [2.5 97.5]);
FigureCIbands.consVar   = rowprctile(figDraws.consVar,   [2.5 97.5]);
FigureCIbands.hoursMean = rowprctile(figDraws.hoursMean, [2.5 97.5]);
FigureCIbands.hoursVar  = rowprctile(figDraws.hoursVar,  [2.5 97.5]);

% Initial-wealth parameter CIs
iwpNames = {'Pk0zero1','Pk0zero2','Pk0zero3','Pk0zero4','Pk0zero5', ...
            'Elogk0pos','Vlogk0pos','CORRlogk0apos','Elogk0neg','Vlogk0neg','CORRlogk0aneg'};
InitialWealthParamsCI = rowprctile(iwpDraws, [2.5 97.5]);

TargetMoments_boot_template = TM0;   % the struct SHAPE the estimation must use
save(['./SavedOutput/Kaplan2012_BootstrapMoments',bootsuffix,'.mat'],'CoVarMatrixDataMoments','momentDraws', ...
    'momentvec_point','keptMask','reliableMask','nanShare','momentlabels','surveyid', ...
    'TargetMoments_boot_template', ...
    'CoVarMatrixDataMomentsEstim','momentDrawsEstim','momentvecEstim_point', ...
    'keptMaskEstim','reliableMaskEstim','nanShareEstim','estimmomentlabels','surveyidEstim', ...
    'LE1','LE2','LE3','TargetMomentsEstim_template_s1','TargetMomentsEstim_template_s2','TargetMomentsEstim_template_s3', ...
    'FigureCIbands','figDraws','iwpDraws','iwpNames','InitialWealthParamsCI', ...
    'B','bootseed','includeLorenz','zeroCrossSurveyBlock','useSurveyWeights','bootcohorteffects')

%% Covariance of LOG moments
% For use with estimoptions.logmoments: the toolkit requires
% CoVarMatrixDataMoments to be of the log moments in that case. Only
% moments that are strictly positive at the point estimate AND in every
% draw can be logged (e.g. the normalized mean-log-consumption profile,
% autocovariances, and negative-wealth moments cannot); logvalidMask
% (defined on the kept subset) records which rows of the log covariance
% are usable.
Dlog = log(D);
Dlog(D<=0) = NaN;
logvalidMask = (momentvec_point(keptMask)>0) & all(D>0 | isnan(D), 2) & (mean(isnan(Dlog),2)<1);
CoVarMatrixDataLogMoments = cov(Dlog', 'partialrows');
if zeroCrossSurveyBlock
    CoVarMatrixDataLogMoments(crossblock | crossblock') = 0;
end
save(['./SavedOutput/Kaplan2012_BootstrapLogMoments',bootsuffix,'.mat'],'CoVarMatrixDataLogMoments', ...
    'logvalidMask','momentvec_point','keptMask','reliableMask','nanShare','momentlabels', ...
    'surveyid','TargetMoments_boot_template', ...
    'B','bootseed','includeLorenz','zeroCrossSurveyBlock','useSurveyWeights','bootcohorteffects')

fprintf('Bootstrap: done in %.1f min. Saved SavedOutput/Kaplan2012_BootstrapMoments%s.mat and Kaplan2012_BootstrapLogMoments%s.mat\n', toc(tstart)/60, bootsuffix, bootsuffix);
fprintf('Bootstrap: covariance is %dx%d (levels); %d of those rows usable in the log version\n', ...
        size(CoVarMatrixDataMoments,1), size(CoVarMatrixDataMoments,2), nnz(logvalidMask));


% ====================================================================
%  Local helpers
% ====================================================================

% (struct merging lives in the shared subcode Kaplan2012_MergeTargetMoments,
% also used by Kaplan2012.m)

function TM = stripLorenz(TM)
% Remove LorenzCurve entries (keep Gini) from all groups/variables --
% they add thousands of rows to the moment vector and are not estimation
% targets by default.
grps = fieldnames(TM);
for gg = 1:numel(grps)
    g = grps{gg};
    flds = fieldnames(TM.(g));
    for ff = 1:numel(flds)
        if isstruct(TM.(g).(flds{ff})) && isfield(TM.(g).(flds{ff}), 'LorenzCurve')
            TM.(g).(flds{ff}) = rmfield(TM.(g).(flds{ff}), 'LorenzCurve');
        end
    end
end
end

function labels = buildMomentLabels(L, asNames, asCumSizes, acsNames, acsCumSizes, cmsNames, cmsCumSizes)
% Human-readable label for each element of the flattened moment vector.
% SetupTargetMoments_FHorz orders the blocks AllStats, then
% AgeConditionalStats, then CustomModelStats; within each block the
% *names arrays give one row per moment and *cummomentsizes the
% cumulative element counts. Vector-valued moments (e.g. age profiles)
% get an element index suffix (j=position within the moment).
labels = repmat({'?'}, L, 1);
offset = 0;
blocks = {'AllStats', asNames, asCumSizes; ...
          'ACS',      acsNames, acsCumSizes; ...
          'CMS',      cmsNames, cmsCumSizes};
for bb = 1:size(blocks,1)
    nm = blocks{bb,2}; cs = blocks{bb,3};
    if isempty(nm) || isempty(cs), continue, end
    cs = cs(:)';
    for mm = 1:numel(cs)
        if mm==1, lo = 1; else, lo = cs(mm-1)+1; end
        hi = cs(mm);
        parts = nm(mm,:);
        parts = parts(~cellfun(@(x) isempty(x)||~ischar(x), parts));
        base = [blocks{bb,1}, '.', strjoin(parts, '.')];
        for ee = lo:hi
            if hi > lo
                labels{offset+ee} = sprintf('%s(j=%d)', base, ee-lo+1);
            else
                labels{offset+ee} = base;
            end
        end
    end
    offset = offset + cs(end);
end
end

function P = rowprctile(X, pvec)
% Percentiles along dim 2 with MATLAB's prctile convention (order stats at
% positions 100*(0.5:m-0.5)/m, linear interpolation, clamped tails),
% NaN-omitting. Local implementation to avoid a Statistics Toolbox
% dependency.
n = size(X,1);
P = nan(n, numel(pvec));
for ii = 1:n
    x = sort(X(ii, ~isnan(X(ii,:))));
    m = numel(x);
    if m==0, continue, end
    if m==1, P(ii,:) = x; continue, end
    pos = 100*((0.5:1:m-0.5)/m);
    for pp = 1:numel(pvec)
        if pvec(pp)<=pos(1)
            P(ii,pp) = x(1);
        elseif pvec(pp)>=pos(end)
            P(ii,pp) = x(m);
        else
            P(ii,pp) = interp1(pos, x, pvec(pp), 'linear');
        end
    end
end
end

function TM = fillConst(TM, val)
% Replace every numeric leaf of a TargetMoments struct with a constant
% (used to build the survey-id marker vector).
grps = fieldnames(TM);
for gg = 1:numel(grps)
    g = grps{gg};
    flds = fieldnames(TM.(g));
    for ff = 1:numel(flds)
        if isstruct(TM.(g).(flds{ff}))
            sf = fieldnames(TM.(g).(flds{ff}));
            for ss = 1:numel(sf)
                TM.(g).(flds{ff}).(sf{ss}) = val*ones(size(TM.(g).(flds{ff}).(sf{ss})));
            end
        else
            TM.(g).(flds{ff}) = val*ones(size(TM.(g).(flds{ff})));
        end
    end
end
end

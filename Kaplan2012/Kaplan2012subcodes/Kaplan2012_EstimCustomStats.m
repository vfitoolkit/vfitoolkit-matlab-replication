function CustomStats = Kaplan2012_EstimCustomStats(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions, estimdata, estimstage, MEmode)
% Model-side CustomModelStats for the Kaplan (2012) GMM estimation: the
% target moments that are objective TRANSFORMS rather than statistics the
% toolkit can target natively (see Kaplan2012_SelectEstimTargets for the
% data-side counterparts; field names and sizes must match exactly, the
% estimation objectivefn extracts them by name).
%
% First 17 inputs are the toolkit's CustomModelStats hook signature; the
% last three are closured in by Kaplan2012.m when it builds
% estimoptions.CustomModelStats:
%   estimdata  - struct of RAW data profiles the 'residual' err mechanism
%                needs:
%                  .varlogc (1x36) data variance of log consumption by age
%                  .varlogh (1x36) data variance of log hours | working
%              (only read when estimstage>=2 and MEmode='residual')
%   estimstage - 1 = means-only (cons_slope only); 2 = adds the variance
%                blocks; 3 = adds the covariance blocks
%   MEmode     - how the measurement-error variances enter (stage>=2):
%                'estimated' = sig2c/sig2h are ESTIMATED parameters, read
%                  from Parameters at every evaluation (Kaplan's Table 1
%                  column 3 / Table 2 treatment: his EstimateErrC/H flags;
%                  his sig2y touches no targeted moment -- only the
%                  err_w=err_y+err_h bookkeeping -- so it is not a
%                  parameter here)
%                'residual' = err set residually to the average model-data
%                  variance gap (his fallback when the errs are not
%                  estimated, MomentConditions.f90 L188-213)
%
% Outputs (matching Kaplan2012_SelectEstimTargets):
%   CustomStats.cons_slope (1x35)  model mean log consumption, ages 2:36
%                                  minus age 1 (level absorbed, so model
%                                  consumption units drop out)
%   estimstage>=2:
%   CustomStats.varlogc    (1x36)  model var(log c) by age PLUS err_c
%   CustomStats.varlogh    (1x36)  model var(log hours)|working PLUS err_h
%   estimstage>=3:
%   CustomStats.covwh      (1x36)  model cov(log wage, log hours)|working
%                                  MINUS err_h
%   CustomStats.covcw      (1x36)  model cov(log cons, log wage)|working
%                                  (no adjustment, per Kaplan's wiring)
%   CustomStats.covch      (1x36)  model cov(log cons, log hours)|working
%                                  (no adjustment)
% where err_c/err_h are Parameters.sig2c/Parameters.sig2h ('estimated') or,
% following Kaplan's MomentConditions.f90 (L188-213) ('residual'),
%   err = max( mean_j(dataVar_j) - mean_j(modelVar_j), 0 )
% over the working-age cells with non-NaN data: the variance blocks
% identify the SHAPE of the profiles, the level gap is attributed to
% (nonnegative) classical measurement error, and err_h additionally
% shifts the wage-hours covariance because hours measurement error enters
% the constructed hourly wage with a negative sign (division bias).
% Adding err to the model side against raw data targets is identical to
% Kaplan's model-vs-(data-err) comparison, and keeps the data vector (and
% its bootstrap covariance) fixed.
%
% Cost: one small LifeCycleProfiles call (one or two FnsToEvaluate), plus
% at stage 3 one AgeConditionalStats-CrossSectionCovarCorr call --
% seconds, against the ~2 minute solve chain per evaluation.

nW = 36; % working-age cells

%% Mean log consumption profile -> slope
FnsToEvaluate_cms = struct();
FnsToEvaluate_cms.logcons = FnsToEvaluate.logcons;
simoptions_cms = simoptions;
if estimstage == 1
    % cons_slope needs no restriction; drop hpos so LifeCycleProfiles
    % skips the restricted copies of the stats
    if isfield(simoptions_cms,'conditionalrestrictions')
        simoptions_cms = rmfield(simoptions_cms,'conditionalrestrictions');
    end
    simoptions_cms.whichstats = [1,0,0,0,0,0,0]; % Mean only
else
    FnsToEvaluate_cms.loghoursworked = FnsToEvaluate.loghoursworked;
    simoptions_cms.whichstats = [1,0,1,0,0,0,0]; % Mean and Variance
end
if isfield(simoptions_cms,'whichcombos')
    simoptions_cms = rmfield(simoptions_cms,'whichcombos'); % selector shapes belong to the main FnsToEvaluate set, not this subset
end
ACS_cms = LifeCycleProfiles_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate_cms, Parameters, n_d,n_a,n_z,N_j,Names_i, d_grid,a_grid,z_gridvals_J, simoptions_cms);

meanlogc = gather(ACS_cms.logcons.Mean);
CustomStats.cons_slope = meanlogc(2:nW) - meanlogc(1);

%% Variance blocks with the measurement-error mechanism
if estimstage >= 2
    varlogc_model = gather(ACS_cms.logcons.Variance(1:nW));
    varlogh_model = gather(ACS_cms.hpos.loghoursworked.Variance(1:nW));

    if strcmp(MEmode,'estimated')
        % sig2c/sig2h are estimated parameters (constrained nonnegative by
        % the estimation's constrainpositive): the current guess is read
        % from Parameters every evaluation
        err_c = Parameters.sig2c;
        err_h = Parameters.sig2h;
    else % 'residual'
        maskc = isfinite(estimdata.varlogc);
        err_c = max(mean(estimdata.varlogc(maskc) - varlogc_model(maskc)), 0);
        maskh = isfinite(estimdata.varlogh);
        err_h = max(mean(estimdata.varlogh(maskh) - varlogh_model(maskh)), 0);
    end

    CustomStats.varlogc = varlogc_model + err_c;
    CustomStats.varlogh = varlogh_model + err_h;
end

%% Covariance blocks
if estimstage >= 3
    % cov(log wage, log hours), cov(log cons, log wage), cov(log cons,
    % log hours), all | working, by age. The data moments are within-cell
    % covariances of the RESIDUALIZED logs; residualization demeans within
    % cell, and the model covariances are likewise about the restricted
    % within-age means, so the two are comparable (and any units constant
    % in the logs drops out). One call: field order logcons, logwage,
    % loghoursworked gives all three pairs as
    % <earlier field>.CovarianceWith.<later field>.
    FnsToEvaluate_cov = struct();
    FnsToEvaluate_cov.logcons = FnsToEvaluate.logcons;
    FnsToEvaluate_cov.logwage = FnsToEvaluate.logwage;
    FnsToEvaluate_cov.loghoursworked = FnsToEvaluate.loghoursworked;
    simoptions_cov = simoptions;
    simoptions_cov.conditionalrestrictions = struct('hpos', simoptions.conditionalrestrictions.hpos);
    if isfield(simoptions_cov,'whichcombos')
        simoptions_cov = rmfield(simoptions_cov,'whichcombos');
    end
    ACCS = EvalFnOnAgentDist_AgeConditionalStats_CrossSectionCovarCorr_FHorz_PType(StationaryDist, Policy, FnsToEvaluate_cov, Parameters, n_d,n_a,n_z,N_j,Names_i, d_grid,a_grid,z_gridvals_J, simoptions_cov);
    covwh_model = gather(ACCS.hpos.logwage.CovarianceWith.loghoursworked(1:nW));

    CustomStats.covwh = covwh_model - err_h; % hours error enters the constructed wage with sign -1 (division bias)
    CustomStats.covcw = gather(ACCS.hpos.logcons.CovarianceWith.logwage(1:nW));        % no adjustment (Kaplan's wiring)
    CustomStats.covch = gather(ACCS.hpos.logcons.CovarianceWith.loghoursworked(1:nW)); % no adjustment
end

end

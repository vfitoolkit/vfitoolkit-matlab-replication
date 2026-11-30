function TargetMoments_CEX = Kaplan2012_CEXMomentsFromPanel(CEXpanel, cpiTable, opts)
% Build the CEX-sourced target moments from the CU-year consumption panel
% (Kaplan2012_CEXConsumptionPanel output, already restricted to the
% 1980-2003 survey years). Factored out of Kaplan2012_EmpiricalMoments_CEX
% so the same moment assembly can be run per bootstrap draw
% (Kaplan2012_BootstrapMoments): a CU-level bootstrap draw is implemented
% by multiplying CEXpanel.weight by the CU draw counts, and every moment
% below is weight-based, so nothing else needs to change.
%
% Structure:
%   Step 1  first-stage residual regression on log(nondurable per equiv)
%   Step 2  mean life-cycle profile (experience-dummy coefficients)
%   Step 3  variance profile (within-experience residual variance)
%   (Step 4, consumption autocovariance, not available from CEX alone)
%   Step 5c covariances of residual log consumption with the head's
%           residual log wage and log hours, by experience cell (Kaplan's
%           dataCOVcw / dataCOVch, the Table-2-columns-3-4 targets)
%   Step 6  consumption Lorenz + Gini (age-conditional and pooled), on
%           CPI-deflated levels
%
% Inputs
%   CEXpanel  the panel table (male and female heads; the male-head
%             restriction is applied here)
%   cpiTable  [year, cpi_index] with the index normalized to the base
%             year (pass the FRED CPIAUCSL annual series, fetched ONCE by
%             the caller -- the bootstrap must not hit FRED per draw)
%   opts      optional struct: .verbose (default 1)
%
% NOTE: no CPI deflation is needed (or applied) for the regression-based
% moments in Steps 1-3. Consumption enters NOMINAL: since
% log(nominal c) = log(real c) + log(P_t), the aggregate price level P_t
% is a pure year effect, and the educ x year dummy block absorbs it
% completely. This is Kaplan's own construction. Deflation IS needed for
% the level-based Lorenz/Gini moments in Step 6, which pool dollars
% across 1980-2003.

if nargin<3 || isempty(opts), opts = struct(); end
if ~isfield(opts,'verbose'), opts.verbose = 1; end
if ~isfield(opts,'useSurveyWeights'), opts.useSurveyWeights = 0; end
if ~isfield(opts,'cohortEffects'), opts.cohortEffects = 0; end

% useSurveyWeights = 0 (default, Kaplan-faithful): moments are UNWEIGHTED
% averages (Kaplan's Appendix B eq (11); FINLWT21 is not used in his
% PSID/CEX moment construction). Weight becomes a 0/1 validity indicator.
% useSurveyWeights = 1: FINLWT21-weighted variant (also what the
% bootstrap passes, having pre-transformed weights and multiplied in the
% draw counts itself).
if opts.useSurveyWeights==0
    CEXpanel.weight = double(CEXpanel.weight > 0);
end

TargetMoments_CEX = struct();

% Model-side geometry (must match Kaplan2012.m)
N_j      = 66;
expRange = 3:38;
map      = expRange - 2;                       % exp cell k -> model age j

% Build a struct in the layout Kaplan2012_PSIDResidualRegression expects.
% The panel already provides the year-aware education bucket and the
% head's demographics (male reference person or recovered male spouse).
cexReg = struct();
cexReg.log_ndurable_pe  = CEXpanel.log_ndurable_pe;
cexReg.potentialworkexp = CEXpanel.potexp;
cexReg.year             = CEXpanel.year;
cexReg.weight           = CEXpanel.weight;
cexReg.educbucket       = CEXpanel.educbucket;
cexReg.iswhite          = double(CEXpanel.race_head == 1);
cexReg.iswhite(isnan(CEXpanel.race_head)) = NaN;

% Restrict to male-headed CUs (Kaplan Appendix A.2: male reference person
% or male spouse of a female reference person).
maleMask = (CEXpanel.sex_head == 1);
fn = fieldnames(cexReg);
for kk = 1:numel(fn)
    cexReg.(fn{kk}) = cexReg.(fn{kk})(maleMask);
end
nondurable_pe_vec = CEXpanel.nondurable_pe(maleMask);   % used in Step 6 below

% Cohort effects (Kaplan's Appendix I: his Tables 5 and 6), as in Kaplan2012_PSIDMomentsFromPanel:
% cohortEffects = 1 puts education x COHORT dummies (cohort = year - experience) in the first stage and
% weights each cohort equally within an experience cell in the residual variances and covariances (wSM).
% Consumption and the head's earnings are nominal: year dummies absorb inflation, cohort dummies do not, so
% under cohort effects both are deflated by the CPI first. calYear keeps the calendar year for Step 6.
calYear = cexReg.year;
wSM = cexReg.weight;
logcpiAdj = zeros(size(calYear));
if opts.cohortEffects==1
    [~, cpi_cidx] = ismember(calYear, cpiTable(:,1));
    logcpiAdj = log(cpiTable(cpi_cidx,2));
    cexReg.log_ndurable_pe = cexReg.log_ndurable_pe - logcpiAdj;
    cexReg.year = calYear - cexReg.potentialworkexp;
    [~, ~, cellIdx] = unique(cexReg.potentialworkexp*1e4 + cexReg.year);
    cellWeight = accumarray(cellIdx, cexReg.weight);
    wSM = cexReg.weight ./ cellWeight(cellIdx);
end

if opts.verbose
    fprintf('CEX regression sample: %d CU-years (%d before male-head filter)\n', ...
            sum(maleMask), height(CEXpanel));
end

%% Step 1: first-stage residual regression
% Depvar is already logged (log_ndurable_pe), so tell the helper to skip
% its own log() call. Uses the same experience-dummy + educ x year + race
% design as the PSID regression (weighted by FINLWT21 only when
% useSurveyWeights=1; unweighted in the Kaplan-faithful default).
regOpts = struct('verbose', opts.verbose, 'expRange', expRange, 'logTransform', false);
[meanCons, resCons, ~] = Kaplan2012_PSIDResidualRegression( ...
    cexReg, 'log_ndurable_pe', regOpts);

%% Steps 2-3: mean and variance profiles
mProfile = nan(1, N_j);
mProfile(map) = meanCons;
TargetMoments_CEX.AgeConditionalStats.consumption.Mean = mProfile;

vProfile = nan(1, N_j);
vProfile(map) = variance_by_cell(resCons, cexReg.potentialworkexp, wSM, expRange);
TargetMoments_CEX.AgeConditionalStats.consumption.Variance = vProfile;

%% Step 5c: covariances of consumption with the head's wage and hours
% Kaplan's dataCOVcw and dataCOVch (MomentConditions.f90 MatchCovConWage /
% MatchCovConHour, the targets added in his Table 2 columns 3-4; they
% enter the estimation with NO measurement-error adjustment). These are
% within-CEX covariances: the head's annual hours and earnings are on the
% panel (the sample's 520-5200 hours screen already conditions on working,
% matching the model's h>0 restriction), the wage is earnings/hours, and
% both are residualized with the SAME first-stage design as consumption.
% No CPI deflation for the same reason as Step 1: nominal-vs-real log
% differences are year effects, absorbed by the educ x year dummies.
cexReg.loghours = log(CEXpanel.annualhours_head(maleMask));
wage_head = CEXpanel.earn_head(maleMask) ./ CEXpanel.annualhours_head(maleMask);
wage_head(wage_head <= 0) = NaN;   % nonpositive implied wage cannot be logged (the min-wage screen removes most)
cexReg.logwage = log(wage_head) - logcpiAdj; % deflated only under cohort effects (logcpiAdj = 0 otherwise)
[~, resWageCEX,  ~] = Kaplan2012_PSIDResidualRegression(cexReg, 'logwage',  regOpts);
[~, resHoursCEX, ~] = Kaplan2012_PSIDResidualRegression(cexReg, 'loghours', regOpts);
covcw = nan(1, N_j);
covch = nan(1, N_j);
covcw(map) = cov_by_cell(resCons, resWageCEX,  cexReg.potentialworkexp, wSM, expRange);
covch(map) = cov_by_cell(resCons, resHoursCEX, cexReg.potentialworkexp, wSM, expRange);
TargetMoments_CEX.CustomModelStats.covcw = covcw;
TargetMoments_CEX.CustomModelStats.covch = covch;
% Kaplan's Figure 10 (untargeted): the joint distribution of wages and hours in the CEX, to compare with the
% PSID's -- variance of residual log wage, of residual log hours, and their covariance, by experience
var_logwage_cex = nan(1, N_j);
var_logwage_cex(map) = variance_by_cell(resWageCEX, cexReg.potentialworkexp, wSM, expRange);
var_loghours_cex = nan(1, N_j);
var_loghours_cex(map) = variance_by_cell(resHoursCEX, cexReg.potentialworkexp, wSM, expRange);
cov_wagehours_cex = nan(1, N_j);
cov_wagehours_cex(map) = cov_by_cell(resWageCEX, resHoursCEX, cexReg.potentialworkexp, wSM, expRange);
TargetMoments_CEX.CustomModelStats.logwage_var            = var_logwage_cex;
TargetMoments_CEX.CustomModelStats.loghours_var           = var_loghours_cex;
TargetMoments_CEX.CustomModelStats.logwage_loghours_cov   = cov_wagehours_cex;
if opts.verbose
    fprintf('CEX cross-covariances (step 5c): cov(c,w) avg %.4f, cov(c,h) avg %.4f over exp 3-38\n', ...
            mean(covcw(map),'omitnan'), mean(covch(map),'omitnan'));
end

%% Step 6: consumption inequality (age-conditional and pooled)
% LEVEL of nondurable per equivalent, CPI-deflated (cpiTable from caller).
[~, cpi_yidx] = ismember(calYear, cpiTable(:,1));
real_nondurable_pe_vec = nondurable_pe_vec ./ cpiTable(cpi_yidx,2);

nLorenz = 100;
[lorAge, giniAge] = lorenz_gini_by_cell( ...
    real_nondurable_pe_vec, cexReg.potentialworkexp, cexReg.weight, expRange, nLorenz);

lorNj = nan(nLorenz, N_j);
lorNj(:, map) = lorAge;
giniNj = nan(1, N_j);
giniNj(map) = giniAge;
TargetMoments_CEX.AgeConditionalStats.consumption.LorenzCurve = lorNj;
TargetMoments_CEX.AgeConditionalStats.consumption.Gini        = giniNj;

poolMask = ismember(cexReg.potentialworkexp, expRange) ...
         & ~isnan(real_nondurable_pe_vec) & cexReg.weight > 0;
if nnz(poolMask) >= 200
    [lorPool, giniPool] = weighted_lorenz_gini( ...
        real_nondurable_pe_vec(poolMask), cexReg.weight(poolMask), nLorenz);
    TargetMoments_CEX.AllStats.consumption.LorenzCurve = lorPool;
    TargetMoments_CEX.AllStats.consumption.Gini        = giniPool;
end

if opts.verbose
    fprintf('CEX moments built (steps 1-3, 5c, 6). Consumption autocovariance (step 4) not available from CEX alone.\n');
end

end


% ====================================================================
%  Local helpers
% ====================================================================

function c = cov_by_cell(res1, res2, expVal, weight, expRange)
% Weighted covariance of two residual series within each experience cell.
c = nan(1, numel(expRange));
for kk = 1:numel(expRange)
    mask = expVal == expRange(kk) & ~isnan(res1) & ~isnan(res2) & weight > 0;
    if nnz(mask) < 20, continue, end
    r1 = res1(mask); r2 = res2(mask); w = weight(mask);
    m1 = sum(w .* r1) / sum(w);
    m2 = sum(w .* r2) / sum(w);
    c(kk) = sum(w .* (r1 - m1) .* (r2 - m2)) / sum(w);
end
end

function v = variance_by_cell(resid, expVal, weight, expRange)
% Weighted within-experience-cell residual variance.
v = nan(1, numel(expRange));
for kk = 1:numel(expRange)
    mask = expVal == expRange(kk) & ~isnan(resid) & weight > 0;
    if nnz(mask) < 20, continue, end
    r = resid(mask); w = weight(mask);
    mu = sum(w .* r) / sum(w);
    v(kk) = sum(w .* (r - mu).^2) / sum(w);
end
end

function [lor, gini] = lorenz_gini_by_cell(y, expVal, weight, expRange, nLorenz)
% Age-conditional Lorenz + Gini.
nCells = numel(expRange);
lor  = nan(nLorenz, nCells);
gini = nan(1, nCells);
for kk = 1:nCells
    mask = expVal == expRange(kk) & ~isnan(y) & weight > 0;
    if nnz(mask) < 20, continue, end
    [lor(:, kk), gini(kk)] = weighted_lorenz_gini(y(mask), weight(mask), nLorenz);
end
end

function [lor, gini] = weighted_lorenz_gini(y, w, n)
% Weighted Lorenz curve at n equally-spaced cumulative-population shares
% and the Gini via the trapezoid rule.
[ys, idx] = sort(y(:));
ws = w(idx);
totw = sum(ws);
totx = sum(ys .* ws);
if totw <= 0 || totx == 0
    lor  = nan(n, 1);
    gini = NaN;
    return
end
cumw = cumsum(ws)       / totw;
cumx = cumsum(ys .* ws) / totx;
grid = (1:n)' / n;
lor  = interp1([0; cumw], [0; cumx], grid, 'linear', 'extrap');
gini = 1 - 2 * trapz([0; cumw], [0; cumx]);
end
